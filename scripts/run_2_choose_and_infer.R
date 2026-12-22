###############################################################
# STEP 2 (checking round): choose the final model per feature and
# compute everything the report needs. No candidate is refitted.
#
# Rule (see 'candidates' in the config): full -> red1 -> gls
#   - a model that did not converge is skipped
#   - REML LRT of the simpler vs the current model, p halved (boundary)
#   - random-effect variances checked with intervals() (fn_check_re, column re_check)
#   - p >= cfg$lrt_alpha -> simpler model; otherwise keep the current one, unless its
#     variances are not estimable (then the simpler model anyway)
#   (v3: same process as fn_choose_model_small; details in stat_functions_v3.R)
#
# Part A (seconds to a minute: intervals() per model) prints the chosen models: check them first.
# Part B computes the type III tests, emmeans & contrasts (fn_posthoc + the research
# question functions fn_contrasts and fn_interaction, all in stat_functions_PLA_v3.R), in parallel
# over 3 cores. All df are Satterthwaite (approximate for lme: refits, slower than v2).
# The df are not checked automatically: check them in the tables (res_emm has all das).
# If the post hoc fails for a chosen model, that feature is reported as FAILED
# (no silent switching).
#
# Writes per feature (to cfg$out_dir):
#   stat_<suffix>.rds        chosen model, reason, LRT table (with re_check), type III table,
#                            df method, seed
#   fit_final_<suffix>.rds   the chosen model
#   resid_<suffix>.png       residual plots of the chosen model (per das)
#   res_emm_<suffix>.rds     estimated marginal means per genotype at ALL das (with df)
#   res_contr_<suffix>.rds   each genotype vs BQ400 at cfg$das_keep (mvt), with % of BQ400
#   res_int_<suffix>.rds     change between the cfg$das_interaction das, genotype vs BQ400 (mvt)
#   res_traj_<suffix>.rds    estimated marginal means at the cfg$das_interaction das (plot)
# and for all features together:
#   model_overview.rds       chosen model and status per feature (report / methods section)
#   res_summary.rds          das, feature, contrast, pct_ctrl, p.value of all features
#                            (summary heatmaps: filter on contrast, then fn_plot_results)
###############################################################

library(tidyverse)
library(nlme)
library(emmeans)
library(car)
library(futurize)

options(contrasts = c("contr.sum", "contr.poly"))

source("../4_AnalysisCode/config.R")
source("../4_AnalysisCode/descr_functions.R")
source("../4_AnalysisCode/stat_functions.R")    # generic functions
source("../4_AnalysisCode/stat_functions_PLA.R")   # the post hoc of this project


#################################################
# Analysis image data front                     #
#################################################

front_aggr <- readRDS(file = "../5_Output/PLA_SoW01_frontaggr.rds")
glimpse(front_aggr)

# design columns -> factors with the level order from the config.
# Must be EXACTLY the same as in run_1: emmeans needs the same levels as at fitting time.
front_aggr_stat <- front_aggr %>%
  mutate(across(all_of(names(cfg$levels)),
                ~ factor(.x, levels = cfg$levels[[cur_column()]])))
# a value that is not in cfg$levels (typo, extra space) becomes NA: stop if so
stopifnot(!anyNA(front_aggr_stat[names(cfg$levels)]))

glimpse(front_aggr_stat)

df_stat <- front_aggr_stat %>%
  mutate(
    grid_id = factor(grid_id),
    block_id = factor(block_id),
    das_num = as.numeric(das, units = "days"),
    das_fct = factor(das)) %>%
  # always arrange as follows before model fitting and before using ref_grid
  arrange(number_pot, das_num)

glimpse(df_stat)

# df at the pot level, only as a reference to compare the Satterthwaite df with
# (see fn_df_pot in stat_functions_PLA_v3.R): prints how they are calculated (60 pots - rank 15 = 45)
df_pot <- fn_df_pot(df_stat, verbose = TRUE)

# decide whether to run part A and B after each other, or stop after part A
choose_only <- FALSE   # TRUE: stop after part A (only look at the choices)


# ---- read all candidate fits -------------------------------------------
cand_list <- list()

# test for 1 (s is the suffix, as in the cand_ file names of run_1)
s <- "area"
f <- file.path(cfg$out_dir, paste0("cand_", s, ".rds"))
if (file.exists(f)) cand_list[[s]] <- readRDS(f) else message("no candidates for ", s)

# test for all
for (s in responses$suffix) {
  f <- file.path(cfg$out_dir, paste0("cand_", s, ".rds"))
  if (file.exists(f)) cand_list[[s]] <- readRDS(f) else message("no candidates for ", s)
}


# =============================================================
# PART A: choose the models (fast)
# =============================================================

# Part A doesn't save anything to disk.
# It keeps the chosen models only in memory, in the selections list.
# Each element holds fit, chosen, reason and aic_table, and the overview is printed to the console.

selections <- list()
overview   <- tibble()

# test for 1
s   <- "area"
r   <- responses %>% filter(suffix == s)
sel <- fn_choose_model(cand_list[[s]], cfg$lrt_alpha)
selections[[s]] <- sel
overview <- bind_rows(overview, tibble(feature = r$label, suffix = s,
                                       chosen = sel$chosen, reason = sel$reason))
print(overview, n = Inf)
sel$aic_table     # re_check: "ok", or why the random-effect variances are not estimable

# test for all (start from empty, so the test feature is not listed twice)
selections <- list()
overview   <- tibble()

# The following loop applies the rule (LRT plus the variance check) to every feature. 
for (s in names(cand_list)) {
  r   <- responses %>% filter(suffix == s)
  sel <- fn_choose_model(cand_list[[s]], cfg$lrt_alpha)
  selections[[s]] <- sel
  overview <- bind_rows(overview, tibble(feature = r$label, suffix = s,
                                         chosen = sel$chosen, reason = sel$reason))
}
print(overview, n = Inf)

# manual decisions from the config overrule the rule (names = suffix)
# This loop looks at cfg$model_override in config.R
# run only when I defined some feature there
for (s in intersect(names(cfg$model_override), names(selections))) {
  m <- cfg$model_override[[s]]
  if (!m %in% names(cand_list[[s]]$fits)) stop("override ", s, " = ", m, ": that model did not converge")
  selections[[s]]$fit    <- cand_list[[s]]$fits[[m]]
  selections[[s]]$chosen <- m
  selections[[s]]$reason <- paste0(selections[[s]]$reason, "; manual override -> ", m)
  overview$chosen[overview$suffix == s] <- m
  overview$reason[overview$suffix == s] <- selections[[s]]$reason
}

if (choose_only) stop("choose_only = TRUE: stopped after part A", call. = FALSE)


# =============================================================
# PART B: post hoc contrasts, residual plots
# =============================================================

# Everything for one feature is done by post_one(): residual plot, fn_posthoc() and saving.
# The same function is used for the test of 1 feature and for the parallel run, so what
# works in the test also works on the cores.
#
# What a parallel worker (core) needs, and why it is in post_one:
#   - a worker is a fresh, empty R session: no packages, no functions, no options.
#   - source(stat_files): packages + all functions + ctrl (lmeControl), in the worker's
#     global environment. ctrl must be there whenever the model call is evaluated again
#     (the call says control = ctrl).
#   - options(contrasts = ...): options are not passed on to the workers either.
#   - cfg, responses, df_stat and stat_files are found and sent along by future
#     (they are written in post_one by name).
#   - paths: full paths (normalizePath), so they do not depend on the worker's working folder.
#   - messages and print() output of a worker appear only when that feature is finished.
#   - the approximate Satterthwaite df of lme fits refit the model on the worker
#     (with control = ctrl, hence sourcing stat_files there); fn_posthoc tries up to
#     5 seeds and returns the one that worked (stat_<suffix>.rds: seed).
#
# "FAILED: Satterthwaite df failed for 5 seeds ...": the refits did not converge for any
# seed; nothing is saved for that feature. Give it another candidate in 'fallback'.
# The df themselves are NOT checked: look at them in res_emm / res_contr / res_int.

stat_files  <- normalizePath(c("../4_AnalysisCode/stat_functions.R",     # generic
                              "../4_AnalysisCode/stat_functions_PLA.R"))   # this project
cfg$out_dir <- normalizePath(cfg$out_dir)

post_one <- function(job) {
  for (f in stat_files) source(f)                    # packages, functions and ctrl
  options(contrasts = c("contr.sum", "contr.poly"))

  s   <- job$suffix
  sel <- job$sel
  r   <- responses[responses$suffix == s, ]
  out <- function(name) file.path(cfg$out_dir, paste0(name, "_", s, ".rds"))

  # one feature that fails never stops the run: the reason is returned in 'status'
  tryCatch({
    message(format(Sys.time(), "%H:%M"), "  ", r$resp, " (", sel$chosen, ") ...")

    # residual plot: open the png device FIRST, then build and draw the plot, then close it.
    # fn_resid_plot() (arrangeGrob) needs an open device to lay out the panels; with ggsave()
    # the plot is built before ggsave opens its device, so R opens the default device (a pdf,
    # Rplots.pdf) on the worker and leaves it open -> future warns about it.
    png(file.path(cfg$out_dir, paste0("resid_", s, ".png")),
        width = 10, height = 8, units = "in", res = 300)
    grid::grid.draw(fn_resid_plot(sel$fit, df_stat, title = paste(r$label, "-", sel$chosen)))
    dev.off()

    post <- fn_posthoc(sel$fit, df_stat)

    saveRDS(sel$fit,    out("fit_final"))
    saveRDS(post$emm,   out("res_emm"))
    saveRDS(post$contr, out("res_contr"))
    saveRDS(post$int,   out("res_int"))
    saveRDS(post$traj,  out("res_traj"))
    saveRDS(list(resp      = r,
                 chosen    = sel$chosen,
                 reason    = sel$reason,
                 aic_table = sel$aic_table,
                 type3     = post$type3,
                 df_method = post$df_method,
                 seed      = post$seed),
            out("stat"))
    message(format(Sys.time(), "%H:%M"), "  ", r$resp, " done")
    tibble(suffix = s, status = "done")
  }, error = function(e) {
    message("   FAILED ", r$resp, ": ", conditionMessage(e))
    tibble(suffix = s, status = paste("FAILED:", conditionMessage(e)))
  })
}

# one job per feature: the suffix + only ITS selection, so each worker gets only the
# fits it needs (not the whole selections list)
jobs <- lapply(names(selections), function(s) list(suffix = s, sel = selections[[s]]))
names(jobs) <- names(selections)


# ---- test for 1: run line by line and look at every result ---------------
s   <- "area"
r   <- responses %>% filter(suffix == s)
sel <- selections[[s]]
sel$chosen
sel$aic_table

# residual plots (per das): check them before trusting the p-values
resid_plot <- fn_resid_plot(sel$fit, df_stat, title = paste(r$label, "-", sel$chosen))
grid::grid.newpage(); grid::grid.draw(resid_plot)

# the post hoc analysis: check the column names, the levels and the das
system.time(post <- fn_posthoc(sel$fit, df_stat))   # elapsed = seconds
str(post, max.level = 1)
post$type3
post$emm                      # all das, with df: check the df here
post$contr                    # 5 contrasts x 3 das = 15 rows, readable names (no NA)
count(post$contr, das)
post$int                      # 5 rows: (58 - 42) of each genotype vs that of BQ400
post$traj
post$df_method               # Satterthwaite (gls) or approximate Satterthwaite (lme)
post$seed                    # the seed that worked for the Satterthwaite refits
df_pot                       # pot-level df, for comparison

# the same, as it will run on a core (also saves the files of this feature)
post_one(jobs[[s]])


# ---- all features, in parallel over 3 cores --------------------------------
# (the 4th core stays free for other work)
plan(multisession, workers = 3)

# futurize needs R's own pipe |> (not %>%)
# seed = TRUE: reproducible random numbers per feature (fn_posthoc also sets its own seeds)
# chunk_size = 1: a core takes the next feature as soon as it is free
status <- lapply(jobs, post_one) |>
  futurize(seed = TRUE, chunk_size = 1)

plan(sequential)                   # stop the workers

status   <- bind_rows(status)
overview <- overview %>% select(-any_of("status")) %>% left_join(status, by = "suffix")
saveRDS(overview, file.path(cfg$out_dir, "model_overview.rds"))
print(overview, n = Inf)


# ---- features that failed: run again with another candidate model ----------
# v2 used the pot-level df for lme fits; v3 uses approximate Satterthwaite again, after
# the model choice dropped models with non-estimable random-effect variances.
# Should a feature still fail, give it another candidate here, e.g. c(width = "gls")
# (names = suffix, value = the model to use instead). Not with futurize: post_one() runs
# these few features here, one after the other.
fallback <- c()

for (s in names(fallback)) {
  m   <- fallback[[s]]
  sel <- selections[[s]]
  old <- sel$chosen
  sel$fit    <- cand_list[[s]]$fits[[m]]
  sel$chosen <- m
  sel$reason <- paste0(sel$reason, "; but the post hoc failed for ", old, " -> ", m)
  sel$aic_table$chosen <- sel$aic_table$model == m

  st <- post_one(list(suffix = s, sel = sel))       # saves all files of this feature

  selections[[s]] <- sel
  overview$chosen[overview$suffix == s] <- m
  overview$reason[overview$suffix == s] <- sel$reason
  overview$status[overview$suffix == s] <- st$status
}
saveRDS(overview, file.path(cfg$out_dir, "model_overview.rds"))
print(overview, n = Inf)


# ---- df of all features, to check by hand (no automatic check) --------------
# range of the df per feature and per table; compare with the pot-level df (df_pot)
df_overview <- map_dfr(overview$suffix[overview$status == "done"], function(s) {
  rd <- function(name) readRDS(file.path(cfg$out_dir, paste0(name, "_", s, ".rds")))
  tibble(suffix = s,
         chosen = overview$chosen[overview$suffix == s],
         table  = c("emm", "contr", "int"),
         df_min = c(min(rd("res_emm")$df), min(rd("res_contr")$df), min(rd("res_int")$df)),
         df_max = c(max(rd("res_emm")$df), max(rd("res_contr")$df), max(rd("res_int")$df)))
})
print(df_overview, n = Inf)


# ---- summary for the heatmaps: all features together -----------------------
# overview <- readRDS(file = file.path(cfg$out_dir, "model_overview.rds"))
res_summary <- map_dfr(overview$suffix[overview$status == "done"], function(s) {
  r <- responses %>% filter(suffix == s)
  readRDS(file.path(cfg$out_dir, paste0("res_contr_", s, ".rds"))) %>%
    mutate(feature = r$label, suffix = s) %>%
    select(das, feature, suffix, contrast, pct_ctrl, p.value)
})
saveRDS(res_summary, file.path(cfg$out_dir, "res_summary.rds"))
count(res_summary, contrast)

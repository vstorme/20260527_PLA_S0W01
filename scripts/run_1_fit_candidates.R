###############################################################
# STEP 1 (slow): fit all candidate models (full, red1, gls) for all features.
# Writes cand_<suffix>.rds (all fits + table with AIC, logLik, convergence) to cfg$out_dir.
# Only needed again when the data or the candidate list change.
# Features that already have a cand_ file are skipped (unless refit = TRUE),
# so you can delete one cand_ file to refit only that feature.
###############################################################

library(tidyverse)
library(nlme)
library(emmeans)
library(car)
library(futurize)

source("../4_AnalysisCode/config.R")
source("../4_AnalysisCode/stat_functions.R")
source("../4_AnalysisCode/stat_functions_PLA.R")


# type III tests need sum-to-zero contrasts for meaningful main effects
# (emmeans and the contrasts are not affected by this)
options(contrasts = c("contr.sum", "contr.poly"))



#################################################
# Analysis image data front                     #
#################################################

# load stat data, and create factors if necessary
# stat_functions_corr.R holds the functions for the fruit analysis

front_aggr <- readRDS(file = "../5_Output/PLA_SoW01_frontaggr.rds")
glimpse(front_aggr)

# design columns -> factors with the level order from the config.
# Must be EXACTLY the same as in run_2: emmeans needs the same levels as at fitting time.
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

# the following function fits all 3 candidate models
# the stat models are defined in stat_functions.R
# candidates, is a list object defined in the config file, specifying the 3 models
# this returns the object cand, which is a large list with all fitted models
# it gives the results of each fitted model
# for each response, it saves an rds file cand_resp.rds

# test for 1 variable
#---------------------------------
i <- 1
r         <- responses[i, ]
cand_file <- file.path(cfg$out_dir, paste0("cand_", r$suffix, ".rds"))
message(format(Sys.time(), "%H:%M"), "  fitting candidates for ", r$resp, " ...")

# errors inside the candidates are already caught; this catches anything else,
# so one feature can never stop the whole run
# candidates are the candidates for the random effects only, specified in config.R
# random effect candidates are the same for image parms and manual parms
tryCatch({
  cand <- fn_fit_candidates(df_stat, r$resp, candidates)
  saveRDS(cand, cand_file)
  print(cand$fit_table)
}, error = function(e) message("   FAILED: ", conditionMessage(e)))


# parallel test (use 3 cores, then I can still do other stuff on the one remaining core)
#----------------------------------------------------------------------------------------

plan(multisession, workers = 3)

fit_one <- function(i) {
  source("C:/myWORKHORSE/deploy/data/projects2026/20260527_PLA_SoW01_v2/4_AnalysisCode/stat_functions.R") # this is needed so that each core finds the function
  options(contrasts = c("contr.sum", "contr.poly"))
  r         <- responses[i, ]
  cand_file <- file.path(cfg$out_dir, paste0("cand_", r$suffix, ".rds"))
  message(format(Sys.time(), "%H:%M"), "  fitting candidates for ", r$resp, " ...")
  
  tryCatch({
    cand <- fn_fit_candidates(df_stat, r$resp, candidates)
    saveRDS(cand, cand_file)
    print(cand$fit_table)
    data.frame(resp = r$resp, ok = TRUE,  error = NA_character_)
  }, error = function(e) {
    message("   FAILED: ", conditionMessage(e))
    data.frame(resp = r$resp, ok = FALSE, error = conditionMessage(e))
  })
}

# futurize cannot read magritteR's pipe symbol, use the R built-in |>
status <- lapply(seq_len(nrow(responses)), fit_one) |>
  futurize(seed = TRUE, chunk_size = 1)

status <- do.call(rbind, status)   # one row per response: which ones failed
plan(sequential)                   # stop the workers when you're done

###############################################################
# GENERIC FUNCTIONS (no experiment-specific code in here)
# Requires: tidyverse, nlme, emmeans, car, gt, ggiraph, ggtext, gridExtra
###############################################################

# helper functions for run_1_fit_candidates and run_2_choose_and_infer_v3
# v3: fn_choose_model also checks whether the random-effect variances can be
#     estimated (fn_check_re), same process as fn_choose_model_small

# packages must be loaded here as well if you use futurize
library(tidyverse)
library(nlme)
library(emmeans)
library(car)
library(futurize)


# =============================================================
# 1. MODEL FITTING
# used in all run_1_fit scripts
# =============================================================

# for longitudinal data (small and large pots)
#--------------------------------------------

ctrl <- lmeControl(
  maxIter = 100,
  msMaxIter = 100,
  msMaxEval = 1000,
  niterEM = 50,
  tolerance = 1e-6,
  msVerbose = FALSE
)

# Generic lme fit: AR(1) correlation + heterogeneous variances per das (varIdent).
# bquote() puts the actual formulas into the model call, so emmeans and update()
# can still use the fit after this function has finished.
fn_fit_lme_repeated <- function(df, response, fixed, random, corr_form) {
  fixed_formula <- reformulate(fixed, response = response)
  eval(bquote(
    lme(fixed       = .(fixed_formula),
        random      = .(random),
        correlation = corCAR1(form = .(corr_form)),
        weights     = varIdent(form = ~ 1 | das_fct),
        data        = df,
        method      = "REML",
        control      = ctrl)))
}

# Same model without random effects
fn_fit_gls_repeated <- function(df, response, fixed, corr_form) {
  fixed_formula <- reformulate(fixed, response = response)
  eval(bquote(
    gls(model       = .(fixed_formula),
        correlation = corCAR1(form = .(corr_form)),
        weights     = varIdent(form = ~ 1 | das_fct),
        data        = df,
        method      = "REML")))
}


# ---- STEP 1 (slow): fit all candidates ---------------------------------
# Errors (e.g. no convergence) are caught here, so one failing model never
# stops the run: the reason is written in the 'note' column.
fn_fit_candidates <- function(df, response, candidates) {
  fit_tbl <- tibble(model  = names(candidates),
                    AIC    = NA_real_,
                    logLik = NA_real_,
                    note   = "")
  fits <- list()

  for (i in seq_along(candidates)) {
    m   <- names(candidates)[i]
    fit <- tryCatch(candidates[[i]](df, response), error = function(e) e)

    if (inherits(fit, "error")) {
      fit_tbl$note[i] <- paste("did not converge:", conditionMessage(fit))
      next
    }
    fits[[m]]         <- fit
    fit_tbl$AIC[i]    <- AIC(fit)
    fit_tbl$logLik[i] <- as.numeric(logLik(fit))
  }

  list(fits = fits, fit_table = fit_tbl)
}


# ---- STEP 2 (fast): choose the final model for one feature ------------
# Goes down the candidate list (full -> red1 -> gls):
#   - a model that did not converge is skipped
#   - REML LRT: next model vs current model, anova(simpler, current)
#     p is halved when one variance component is tested (boundary, 0.5 * p)
#   - the random-effect variances of every model are checked with intervals()
#     (fn_check_re): if their confidence limits cannot be estimated, Satterthwaite
#     fails too, so that model is not usable
# Per step, from the current model to the next (simpler) one:
#   - p >= alpha                       -> simpler model, test the next step as usual
#   - p <  alpha, current not estimable -> simpler model anyway ("forced" step)
#   - p <  alpha, current estimable     -> stop, keep the current model
# After a forced step the next step is NOT tested: stop there, unless that model
# is not estimable either (then go on to the next model).
# Same process as fn_choose_model_small (AGR_Tom), without ci_ratio_max.
fn_choose_model <- function(cand, alpha = 0.05) {
  steps <- cand$fit_table$model
  tbl   <- cand$fit_table %>% mutate(test = "", L.Ratio = NA_real_, p.value = NA_real_,
                                     re_check = "")
  ok    <- steps[steps %in% names(cand$fits)]          # converged models, in order
  if (length(ok) == 0) stop("no candidate model converged")
  if (is.null(alpha))  stop("alpha is NULL: is cfg$lrt_alpha set in the config (and the config sourced again)?")

  # random-effect variances of every converged model (NA = ok, or gls without random effects)
  re_problem <- sapply(ok, function(m) fn_check_re(cand$fits[[m]]))
  tbl$re_check[match(ok, tbl$model)] <- ifelse(is.na(re_problem), "ok", re_problem)

  chosen <- ok[1]
  failed <- setdiff(steps, ok)
  log    <- if (length(failed) > 0) paste(failed, "did not converge") else character(0)
  forced <- FALSE      # TRUE: the last step was taken only because the variances were not estimable

  for (m in ok[-1]) {
    not_estimable <- !is.na(re_problem[[chosen]])

    # after a forced step: only go on if this model is not estimable either
    if (forced && !not_estimable) {
      log <- c(log, sprintf("stop at %s: variances estimable, %s not tested", chosen, m))
      break
    }

    lrt     <- anova(cand$fits[[m]], cand$fits[[chosen]])
    df_diff <- abs(diff(lrt$df))
    # anova() only tests when the number of parameters differs
    if (df_diff == 0) stop(m, " and ", chosen, " have the same number of parameters (",
                           lrt$df[1], "): not nested, check the candidate models")
    p <- lrt$`p-value`[2]
    if (df_diff == 1) p <- 0.5 * p                     # boundary correction
    i <- match(m, tbl$model)
    tbl$test[i]    <- paste(m, "vs", chosen)
    tbl$L.Ratio[i] <- lrt$L.Ratio[2]
    tbl$p.value[i] <- p
    
    if (p >= alpha) {
      note   <- if (not_estimable) paste0(" (", chosen, " ", re_problem[[chosen]], ")") else ""
      log    <- c(log, sprintf("%s vs %s: p = %.3g%s -> %s", m, chosen, p, note, m))
      forced <- FALSE
      chosen <- m
    } else if (not_estimable) {
      log    <- c(log, sprintf("%s vs %s: p = %.3g, but %s %s -> %s", m, chosen, p,
                               chosen, re_problem[[chosen]], m))
      forced <- TRUE
      chosen <- m
    } else {
      log    <- c(log, sprintf("%s vs %s: p = %.3g -> keep %s", m, chosen, p, chosen))
      break
    }
  }

  # no simpler model left: say so if the chosen model still has a problem
  if (!is.na(re_problem[[chosen]]))
    log <- c(log, paste("WARNING:", chosen, re_problem[[chosen]], "(no simpler candidate left)"))

  list(fit       = cand$fits[[chosen]],
       chosen    = chosen,
       reason    = paste(log, collapse = "; "),
       aic_table = tbl %>% mutate(chosen = model == chosen) %>%
         select(model, AIC, logLik, test, L.Ratio, p.value, re_check, chosen, note))
}

# Can the random-effect variances of a fit be estimated?
# Uses the confidence limits from intervals(): when nlme cannot compute them
# (non-positive definite approximate covariance of the variance parameters),
# or a limit is NA / Inf, the Satterthwaite df cannot be computed either.
# Returns NA when all is well (or for gls: no random effects), otherwise a short text.
fn_check_re <- function(fit) {
  if (!inherits(fit, "lme")) return(NA_character_)
  iv <- tryCatch(intervals(fit, which = "var-cov")$reStruct, error = function(e) e)
  if (inherits(iv, "error")) return("variances not estimable (intervals failed)")

  bad <- character(0)
  for (g in names(iv)) {                          # one data frame per grouping level
    lims <- as.matrix(iv[[g]][, c("lower", "upper")])
    if (any(!is.finite(lims))) bad <- c(bad, g)
  }
  if (length(bad) == 0) return(NA_character_)
  paste0("CI of the ", paste(bad, collapse = ", "), " SD not estimable")
}

# =============================================================
# 2. INFERENCE
# =============================================================

# The post hoc analysis differs per project: it is in the project file
# (stat_functions_PLA_v3.R for this project: fn_posthoc, fn_contrasts, fn_interaction).


# =============================================================
# 3. ASSUMPTION CHECKS
# used in all run_2_choose_and_infer scripts
# =============================================================

# 4 panels: histogram, residuals vs fitted, QQ plot, residuals per group
# (the last one shows whether the variance differs between groups)
# group: one or more column names of df; default = days after sowing (repeated data)
# for end-point data use e.g. group = c("drought", "temp"), group_lab = "water regime / temperature"
fn_resid_plot <- function(fit, df, title = "",
                          group = "das_fct", group_lab = "days after sowing") {
  res <- data.frame(resid  = residuals(fit, type = "normalized"),
                    fitted = fitted(fit),
                    grp    = interaction(df[group], sep = " / ", drop = TRUE))

  p1 <- ggplot(res, aes(x = resid)) + geom_histogram(bins = 40) +
        labs(x = "scaled residuals")
  p2 <- ggplot(res, aes(x = fitted, y = resid)) + geom_point(alpha = .4) +
        geom_hline(yintercept = 0, colour = "red") +
        labs(x = "predicted mean", y = "scaled residuals")
  p3 <- ggplot(res, aes(sample = resid)) + stat_qq() + stat_qq_line() +
        labs(x = "theoretical quantiles", y = "sample quantiles")
  p4 <- ggplot(res, aes(x = grp, y = resid)) + geom_boxplot() +
        labs(x = group_lab, y = "scaled residuals")

  gridExtra::arrangeGrob(p1, p2, p3, p4, ncol = 2, top = title)
}


# =============================================================
# 4. REPORT: tables and plots
#    (used by the posthoc Rmd; labels come from cfg$labels)
# =============================================================

# type III table; input: post$type3 of fn_posthoc() (effect, df1, df2, F.ratio, p.value)
fn_type3_tbl <- function(type3F_tbl, stat = NULL) {
  out <- type3F_tbl %>%
    gt() %>%
    cols_align(columns = everything(), align = "left") %>%
    cols_label(df1 = "num df", df2 = "den df", F.ratio = "F", p.value = "p-value") %>%
    tab_header(title = md("**Type III tests of fixed effects**")) %>%
    fmt_number(columns = c(df2, F.ratio), decimals = 2) %>%
    fmt_scientific(columns = p.value, decimals = 2)        # "1.23e-04"
  if (!is.null(stat))
    out <- out %>% tab_source_note(source_note = paste0("Model: ", stat$chosen,
                                                        " (chosen by REML LRT: ", stat$reason, ")."))
  out %>%
    tab_source_note(source_note = "Note: When a higher-order interaction is significant, the lower-order terms it contains cannot be interpreted separately (marginality principle).") %>%
    tab_source_note(source_note = paste0("num df, nominator degrees of freedom; den df, denominator degrees of freedom (",
                                         stat$df_method, ").")) %>%
    tab_options(table.width = pct(60), table.font.size = px(13)) 
}

# house style for plots
my_theme <- function(bgcol, wallcol, base = 11) {
  theme_grey(base_size = base) +
    theme(
      plot.background   = element_rect(fill = bgcol,  colour = bgcol),
      panel.background  = element_rect(fill = wallcol, colour = wallcol),
      legend.background = element_rect(fill = bgcol,  colour = bgcol),
      legend.key        = element_rect(fill = bgcol,  colour = bgcol),
      legend.position   = "bottom"
    )
}

# shared layout of the gt tables: striping, significant rows in green, house font
fn_gt_layout <- function(gt_tbl, title, width = 90) {
  gt_tbl %>%
    tab_header(title = md(paste0("**", title, "**"))) %>%
    opt_row_striping() %>%
    tab_style(style = cell_fill(color = "#c7d7b4"),
              locations = cells_body(columns = everything(), rows = p.value < 0.05)) %>%
    tab_options(table.width = pct(width), table.font.size = px(13)) %>%
    opt_table_font(font = list(google_font("Merriweather Sans")))
}


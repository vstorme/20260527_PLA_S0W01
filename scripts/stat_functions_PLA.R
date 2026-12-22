###############################################################
# PROJECT FUNCTIONS: 20260527_PLA_SoW01 (front images, repeated measurements over time)
#
# The post hoc analysis of this experiment. Not generic: write a new file like this one
# for the next project. The generic functions (model fitting, model choice, residual
# plots, report layout) stay in stat_functions_v3.R.
#
# Research question: each genotype vs the control BQ400 at cfg$das_keep, and the change
# during the heat stress (cfg$das_interaction) of each genotype vs that of BQ400.
#
# v3: - df: Satterthwaite for gls AND lme (approximate for lme). The model choice
#       (fn_choose_model in stat_functions_v3.R) now drops models whose random-effect
#       variances cannot be estimated, so Satterthwaite is used again for lme.
#       The pot-level df (fn_df_pot) stay available as a reference to compare with.
#     - no automatic df check (fn_check_df removed): the df are in every output table,
#       to be checked by hand.
#     - the estimated marginal means are kept for ALL das (res_emm); the report table
#       shows cfg$das_keep.
#
# Source AFTER config_v3.R and stat_functions_v3.R (packages are loaded there).
# Requires in the config: cfg$emm (~ genotype | das_fct), cfg$levels / cfg$labels
# (control first), cfg$effect_labels, cfg$das_keep, cfg$das_interaction,
# cfg$df_unit, cfg$df_design (only for fn_df_pot), cfg$pal_genotype.
# Requires gt (report tables).
# Used by run_2_choose_and_infer_v3.R (also on the parallel workers) and the posthoc Rmd.
###############################################################

# =============================================================
# 1. POST HOC ANALYSIS OF ONE FITTED MODEL
# =============================================================

# The post hoc analysis for one fitted model (lme or gls).
# Reference grid, type III tests and the estimated marginal means of cfg$emm; then the
# 2 questions of this experiment: fn_contrasts() and fn_interaction() (section 2).
# Requires in the config: cfg$emm, cfg$levels, cfg$labels, cfg$effect_labels, cfg$das_keep,
# cfg$das_interaction.
#
# Degrees of freedom (df): Satterthwaite, the same way as fn_small_posthoc (AGR_Tom):
#   - gls: exact Satterthwaite (mode = "satterthwaite", no random refits).
#   - lme: approximate Satterthwaite (mode = "appx-satterthwaite"): emmeans refits the
#     model a few times, each time with a little random noise added to the response, on
#     the data stored inside the fit. That is done ONCE here, in ref_grid(); the type III
#     tests, emmeans and contrasts reuse it. set.seed makes the df reproducible. If one
#     refit does not converge, ref_grid() stops with "Unable to estimate Satterthwaite
#     parameters": the next seed (seed + 1, seed + 2, ...) is then tried, at most n_seeds
#     in total. The seed that worked is returned (post$seed), so the result can be
#     reproduced with fn_posthoc(fit, df, seed = post$seed).
#   The refits call the model again with control = ctrl: on a parallel worker ctrl must
#   exist there (it does: post_one sources stat_functions_v3.R).
# The df are NOT checked here: they are in every table (type3 df2, emm, contr, int, traj)
# to be checked by hand. For comparison: the df at pot level, fn_df_pot(df, verbose = TRUE).
#
# Returns a list:
#   type3      type III F-tests of the fixed effects
#   emm        estimated marginal means of cfg$emm, ALL das (the report table filters
#              on cfg$das_keep): kept to check the df
#   contr      the result of fn_contrasts(em)
#   int, traj  the 2 elements of fn_interaction(em)
#   df_method  text for the report: which df were used
#   seed       the seed that worked for the Satterthwaite refits; also set before each
#              question (mvt is simulation based)
fn_posthoc <- function(fit, df, seed = 20261204, n_seeds = 5) {
  # reference grid with Satterthwaite df (exact for gls, approximate for lme)
  if (inherits(fit, "gls")) {
    mode      <- "satterthwaite"
    df_method <- "Satterthwaite"
  } else if (inherits(fit, "lme")) {
    mode      <- "appx-satterthwaite"
    df_method <- "approximate Satterthwaite"
  } else {
    stop("fn_posthoc: only gls and lme fits are supported (got ", class(fit)[1], ")")
  }
  for (k in seq_len(n_seeds)) {
    seed_used <- seed + k - 1
    set.seed(seed_used)
    rg <- tryCatch(ref_grid(fit, data = df, mode = mode), error = function(e) e)
    if (!inherits(rg, "error")) break
    message("   Satterthwaite failed with seed ", seed_used, ": ", conditionMessage(rg))
  }
  if (inherits(rg, "error"))
    stop("Satterthwaite df failed for ", n_seeds, " seeds (", seed, " to ", seed_used, "): ",
         conditionMessage(rg))
  
  # 0. type III F-tests of the fixed effects, from the reference grid
  #    (does not depend on the contrast coding the model was fitted with)
  effect_labels <- c(cfg$effect_labels, das_fct = "days after sowing")
  jt <- as_tibble(joint_tests(rg))     # as_tibble: as.data.frame() keeps the emmeans summary class
  pretty <- sapply(strsplit(as.character(jt$`model term`), ":"), function(p) {
    p <- ifelse(p %in% names(effect_labels), effect_labels[p], p)
    paste(p, collapse = " * ")
  })
  type3 <- tibble(effect = pretty, df1 = jt$df1, df2 = jt$df2,
                  F.ratio = jt$F.ratio, p.value = jt$p.value)
  
  # 1. estimated marginal means (cfg$emm), ALL das, design factors relabelled from the config.
  #    Always kept (also when not shown in the report): useful to check the df.
  em  <- emmeans(rg, cfg$emm)
  emm <- as_tibble(summary(em))
  for (f in intersect(names(cfg$levels), names(emm))) emm[[f]] <- fn_relabel(emm[[f]], f)
  emm <- emm %>%
    mutate(das = factor(as.character(das_fct), levels = levels(em)$das_fct)) %>%
    select(das, any_of(names(cfg$levels)), estimate = emmean, SE, df, lower.CL, upper.CL)

  # 2. the questions of this experiment (section 2)
  set.seed(seed_used)
  contr <- fn_contrasts(em)
  set.seed(seed_used)
  inter <- fn_interaction(em)

  list(type3 = type3, emm = emm, contr = contr, int = inter$int, traj = inter$traj,
       df_method = df_method, seed = seed_used)
}

# =============================================================
# 2. THE RESEARCH QUESTION
# Both functions get 'em', the estimated marginal means of cfg$emm (~ genotype | das_fct)
# for ALL das. fn_posthoc sets the seed just before each call (the mvt adjustment is
# simulation based), so no set.seed is needed in here.
# The control is the first level of cfg$levels$genotype (BQ400).
# =============================================================

# Question 1: each genotype vs the control within each das of cfg$das_keep, mvt over all
# these das together (5 genotypes x 3 das = 15 tests), with the difference as % of the
# control mean at that das (pct_ctrl, for the summary heatmaps).
# Returns: das, contrast, estimate, SE, df, t.ratio, lower.CL, upper.CL, p.value, pct_ctrl
fn_contrasts <- function(em) {
  ctrl <- cfg$levels$genotype[1]
  # after subsetting the grid, ref must be given as a position, not as a name
  em_k  <- em[em@grid$das_fct %in% cfg$das_keep]
  diffs <- contrast(em_k, method = "trt.vs.ctrl",
                    ref = which(levels(em_k)$genotype == ctrl),
                    by = "das_fct", adjust = "none")
  ctrl_means <- as_tibble(summary(em_k)) %>%
    filter(genotype == ctrl) %>%
    transmute(das = as.character(das_fct), ctrl_estimate = emmean)
  
  as_tibble(summary(diffs, by = NULL, adjust = "mvt", infer = TRUE)) %>%
    mutate(das = as.character(das_fct)) %>%
    left_join(ctrl_means, by = "das") %>%
    transmute(das      = factor(das, levels = cfg$das_keep),
              contrast = fn_relabel_vs_ctrl(contrast, "genotype"),
              estimate, SE, df, t.ratio, lower.CL, upper.CL, p.value,
              pct_ctrl = 100 * estimate / ctrl_estimate) %>%
    arrange(das, contrast)
}

# Question 2: the change between the 2 das of cfg$das_interaction (2nd - 1st) per genotype,
# each genotype's change compared with the change of the control, mvt (5 tests).
# Returns a list of 2 tibbles:
#   int   contrast, change, estimate, SE, df, t.ratio, lower.CL, upper.CL, p.value
#   traj  das (numeric), genotype, emmean, SE, df, lower.CL, upper.CL at the 2 das (plot)
fn_interaction <- function(em) {
  ctrl <- cfg$levels$genotype[1]
  d1 <- cfg$das_interaction[1]; d2 <- cfg$das_interaction[2]
  em_t <- emmeans(em, ~ das_fct | genotype)
  lev  <- levels(em_t)$das_fct
  if (!all(c(d1, d2) %in% lev)) stop("cfg$das_interaction must be 2 levels of das_fct")
  
  # weights over all das levels (-1 at d1, +1 at d2), so no subsetting is needed
  change <- contrast(em_t, method = setNames(list(as.numeric(lev == d2) - as.numeric(lev == d1)),
                                             paste(d2, "-", d1)),
                     by = "genotype")
  int_diffs <- contrast(change, method = "trt.vs.ctrl",
                        ref = which(levels(change)$genotype == ctrl),
                        by = NULL, adjust = "none")
  int <- as_tibble(summary(int_diffs, adjust = "mvt", infer = TRUE))
  # the rows follow the genotype order without the control
  others <- setdiff(cfg$levels$genotype, ctrl)
  if (nrow(int) != length(others)) stop("unexpected number of interaction contrasts")
  int <- int %>%
    transmute(contrast = fn_relabel_vs_ctrl(paste(others, "-", ctrl), "genotype"),
              change   = paste(d2, "-", d1),
              estimate, SE, df, t.ratio, lower.CL, upper.CL, p.value)
  
  traj <- as_tibble(summary(em_t)) %>%
    filter(das_fct %in% c(d1, d2)) %>%
    transmute(das      = as.numeric(as.character(das_fct)),
              genotype = fn_relabel(genotype, "genotype"),
              emmean, SE, df, lower.CL, upper.CL)
  
  list(int = int, traj = traj)
}


# =============================================================
# 3. HELPERS
# =============================================================

# codes -> labels of a design factor, from cfg$levels / cfg$labels (same position)
fn_relabel <- function(x, factor_name) {
  codes  <- cfg$levels[[factor_name]]
  labels <- cfg$labels[[factor_name]]
  out <- factor(labels[match(as.character(x), codes)], levels = labels)
  if (anyNA(out)) stop("cannot relabel ", factor_name, ": check cfg$levels / cfg$labels")
  out
}

# "7A - BQ400" (codes) -> "7A - BQ400" (labels); level order = the order in cfg$levels
fn_relabel_vs_ctrl <- function(x, factor_name) {
  codes  <- cfg$levels[[factor_name]]
  labels <- cfg$labels[[factor_name]]
  code_pairs  <- paste(codes[-1],  "-", codes[1])
  label_pairs <- paste(labels[-1], "-", labels[1])
  out <- factor(as.character(x), levels = code_pairs, labels = label_pairs)
  if (anyNA(out)) stop("cannot relabel the contrasts of ", factor_name,
                       ": check cfg$levels / cfg$labels")
  out
}

# ---- degrees of freedom at the pot level (reference only) ------------------
# v3: no longer used in fn_posthoc (Satterthwaite is used for all fits). Kept as a
# benchmark to compare the Satterthwaite df with: fn_df_pot(df_stat, verbose = TRUE).
# The experimental unit is the pot: genotypes are compared between pots, so the df come
# from the number of pots, not from the number of measurements (540 = 60 pots x 9 das).
# This is the error df of the design at pot level, as SAS DDFM=BETWITHIN gives it for
# effects that differ between pots:
#
#   df = number of pots - rank of the pot-level design matrix (cfg$df_design)
#
# For an RCBD with genotype and block (cfg$df_design = ~ genotype + block_id) the rank is
#   1 (intercept) + (genotypes - 1) + (blocks - 1)
# so in this project: df = 60 - [1 + (6 - 1) + (10 - 1)] = 60 - 15 = 45.
# The rank is used instead of the formula because it stays right when the design is
# unbalanced or has empty cells (here H9 is missing in blocks 9 and 10, and 7A and 8C
# occur twice in one block: the formula and the rank still agree, 45).
# Grid is not in the design: each block lies within one grid, so grid adds nothing to
# the rank. For effects within a pot (das, the change 58 - 42) this df is conservative.
#
# To recalculate it for another project: set cfg$df_unit (the column that identifies the
# experimental unit) and cfg$df_design (the treatment and blocking factors that differ
# between those units), and run fn_df_pot(df_stat, verbose = TRUE).
fn_df_pot <- function(df, unit = cfg$df_unit, design = cfg$df_design, verbose = FALSE) {
  vars  <- c(unit, all.vars(design))
  units <- distinct(as.data.frame(df)[vars])        # one row per experimental unit
  if (anyDuplicated(units[[unit]]))
    stop("fn_df_pot: each ", unit, " must have exactly one level of ",
         paste(all.vars(design), collapse = " and "))
  X    <- model.matrix(design, units)
  rank <- qr(X)$rank
  out  <- nrow(units) - rank
  
  if (verbose) {
    n_lev <- sapply(all.vars(design), function(v) n_distinct(units[[v]]))
    message("df at the level of the experimental unit (", unit, "):\n",
            "  number of units (", unit, "): ", nrow(units), "\n",
            paste0("  levels of ", names(n_lev), ": ", n_lev, collapse = "\n"), "\n",
            "  rank of the design ", paste(deparse(design), collapse = ""), ": ", rank,
            "  (balanced and complete: 1 + ", paste0("(", n_lev, " - 1)", collapse = " + "),
            " = ", 1 + sum(n_lev - 1), ")\n",
            "  df = ", nrow(units), " - ", rank, " = ", out)
  }
  out
}


# =============================================================
# 4. REPORT: tables and plots (used by 4_PLA_SoW01_Stat_posthoc_v3.Rmd)
#    Inputs are the files written by run_2_choose_and_infer_v3.R.
#    Layout from stat_functions_v3.R: fn_type3_tbl, fn_gt_layout, my_theme.
# =============================================================

# estimated marginal means (res_emm_<suffix>.rds holds all das)
# das_keep: the das to show (default cfg$das_keep; NULL = all das)
fn_tbl_emm <- function(emm, ndigits, df_method, das_keep = cfg$das_keep) {
  if (!is.null(das_keep)) {
    emm <- emm %>% filter(das %in% das_keep) %>% mutate(das = droplevels(das))
    if (nrow(emm) == 0) stop("none of das_keep (", paste(das_keep, collapse = ", "),
                             ") is a das in the estimated marginal means")
  }
  emm %>%
    select(das, genotype, estimate, SE, df, lower.CL, upper.CL) %>%
    gt() %>%
    cols_label(das      = "days after sowing",
               lower.CL = "lower 95% CL",
               upper.CL = "upper 95% CL") %>%
    cols_align(columns = c(das, genotype), align = "center") %>%
    cols_align(columns = c(estimate, SE, df, lower.CL, upper.CL), align = "right") %>%
    fmt_number(columns = c(estimate, SE, lower.CL, upper.CL), decimals = ndigits) %>%
    fmt_number(columns = df, decimals = 1) %>%
    tab_header(title = md("**Estimated marginal means**")) %>%
    tab_source_note(source_note = paste0("SE, standard error; df, degrees of freedom, ", df_method,
                                         "; CL, confidence limit")) %>%
    opt_row_striping() %>%
    tab_options(table.width = pct(90), table.font.size = px(13)) %>%
    opt_table_font(font = list(google_font("Merriweather Sans")))
}

# each genotype vs the control per das (res_contr_<suffix>.rds)
fn_tbl_contr <- function(contr, ndigits, df_method) {
  ctrl <- cfg$labels$genotype[1]
  contr %>%
    select(das, contrast, estimate, SE, df, lower.CL, upper.CL, p.value, pct_ctrl) %>%
    gt() %>%
    cols_label(das      = "days after sowing",
               lower.CL = "lower 95% CL",
               upper.CL = "upper 95% CL",
               p.value  = "p-value",
               pct_ctrl = html(paste0("% increase/decrease<br>compared to ", ctrl))) %>%
    cols_align(columns = c(das, contrast), align = "center") %>%
    cols_align(columns = c(estimate, SE, df, lower.CL, upper.CL, pct_ctrl), align = "right") %>%
    cols_align(columns = p.value, align = "left") %>%
    fmt_number(columns = c(estimate, SE, lower.CL, upper.CL), decimals = ndigits) %>%
    fmt_number(columns = df, decimals = 1) %>%
    fmt_number(columns = pct_ctrl, decimals = 0) %>%
    fmt_scientific(columns = p.value, decimals = 2) %>%
    tab_source_note(source_note = paste0(
      "P-values and confidence limits are adjusted for ", nrow(contr),
      " tests (all days after sowing together) using the mvt method; SE, standard error; ",
      "df, degrees of freedom (", df_method, "); CL, confidence limit.")) %>%
    fn_gt_layout("Contrast estimates")
}

# interaction: change between the 2 das per genotype vs that of the control (res_int_<suffix>.rds)
fn_tbl_int <- function(int, ndigits, df_method) {
  int %>%
    select(contrast, change, estimate, SE, df, lower.CL, upper.CL, p.value) %>%
    gt() %>%
    cols_label(change   = "change (das)",
               lower.CL = "lower 95% CL",
               upper.CL = "upper 95% CL",
               p.value  = "p-value") %>%
    cols_align(columns = c(contrast, change), align = "center") %>%
    cols_align(columns = c(estimate, SE, df, lower.CL, upper.CL), align = "right") %>%
    cols_align(columns = p.value, align = "left") %>%
    fmt_number(columns = c(estimate, SE, lower.CL, upper.CL), decimals = ndigits) %>%
    fmt_number(columns = df, decimals = 1) %>%
    fmt_scientific(columns = p.value, decimals = 2) %>%
    tab_source_note(source_note = paste0(
      "The estimate is the change of the genotype minus the change of ",
      cfg$labels$genotype[1], ". P-values and confidence limits are adjusted for ",
      nrow(int), " tests using the mvt method. SE, standard error; df, degrees of freedom (", df_method, "); CL, confidence limit.")) %>%
    fn_gt_layout("Contrast estimates")
}

# CI plot of the contrasts vs the control, one panel per das
fn_plot_contr <- function(contr) {
  ggplot(contr, aes(x = estimate, y = contrast)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_errorbar(aes(xmin = lower.CL, xmax = upper.CL), orientation = "y",
                  width = 0.25, linewidth = 2, colour = "slateblue", alpha = 0.35) +
    geom_point(size = 2) +
    facet_wrap(~ das, ncol = 1, strip.position = "right",
               labeller = labeller(das = function(x) paste("DAS", x))) +
    labs(x = "Contrast estimate", y = NULL) +
    theme_bw(base_size = 12) +
    theme(strip.text.y.right = element_text(angle = 0))
}

# estimated marginal means per genotype at the 2 das of cfg$das_interaction
# annotation: e.g. my_annotation (descr_functions.R) to shade the heat stress period
fn_plot_traj <- function(traj, annotation = NULL) {
  d <- range(traj$das)
  ggplot(traj, aes(x = das, y = emmean, group = genotype, colour = genotype)) +
    annotation +
    geom_point(position = position_dodge(width = 1), size = 2) +
    geom_line(position = position_dodge(width = 1)) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.1,
                  position = position_dodge(width = 1)) +
    scale_x_continuous(limits = c(d[1] - 4, d[2] + 4), breaks = seq(d[1] - 4, d[2] + 4, 4)) +
    labs(x = "days after sowing", y = "estimated marginal mean",
         title = paste("Estimated marginal means by genotype at DAS",
                       paste(sort(unique(traj$das)), collapse = " and "))) +
    scale_color_manual(name = "genotype", values = cfg$pal_genotype) +
    my_theme(bgcol = "#d4d4d4", wallcol = "#f0f0f0", base = 11)
}

# CI plot of the interaction contrasts
fn_plot_int <- function(int) {
  ggplot(int, aes(x = estimate, y = contrast)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_errorbar(aes(xmin = lower.CL, xmax = upper.CL), orientation = "y",
                  width = 0.25, linewidth = 2, colour = "slateblue", alpha = 0.35) +
    geom_point(size = 2) +
    labs(x = "Contrast estimate interaction", y = NULL) +
    my_theme(bgcol = "#d4d4d4", wallcol = "#f0f0f0", base = 12)
}

# Summary heatmaps stat results
#--------------------------------

fn_plot_results <- function(df_results, comparison) {
  df_sig <- df_results %>% filter(p.value < 0.05)
  df_sig$p.value <- formatC(df_sig$p.value, format = "e", digits = 2)
  
  bgcol   <- "#d4d4d4"
  wallcol <- "#f0f0f0"
  
  ggplot(df_results, aes(x=das, y=feature, fill=pct_ctrl)) +
    #  add border white colour of line thickness 0.25
    geom_tile(colour="white", linewidth=0.25) +
    ## colour bar centred on zero
    scale_fill_gradient2(
      low       = "steelblue",
      mid       = "white",
      high      = "firebrick",
      midpoint  = 0,
      limits    = c(-15, 15),          # clip outside values
      oob       = squish,              # keep them at the extremes
      breaks    = c(-15, -10, -5, 0, 5, 10, 15),
      labels    = c("≤ -15", "-10", "-5", "0", "5", "10", "≥ 15"),   # ← custom text
      name      = "% change vs BQ400"
    ) +
    geom_text(
      data  = df_sig,
      aes(label = p.value),
      colour = "grey30") +
    labs(title = comparison,
         x = "days after sowing", 
         y = NULL) +
    guides(fill=guide_colourbar(barwidth = 1, barheight = 20, title = "% change")) +
    theme_grey(base_size = 14) +
    theme(
      plot.background   = element_rect(fill = bgcol,  colour = bgcol),
      panel.background  = element_rect(fill = wallcol, colour = wallcol),
      legend.background = element_rect(fill = bgcol,  colour = bgcol),
      legend.key        = element_rect(fill = bgcol,  colour = bgcol),
      # Control axis tick label sizes
      axis.text.y = element_text(size = 14),
      axis.text.x = element_text(size = 14))
}

# result table KW test fruit parms
####################################

fn_kw_test <- function(data, y_var) {
  df_kw <- data %>%
    filter(!is.na({{ y_var }})) %>%
    mutate(.y = {{ y_var }})
  
  p_KW <- kruskal.test(.y ~ genotype, data = df_kw)$p.value
  
  dunn <- PMCMRplus::kwManyOneDunnTest(.y ~ genotype, data = df_kw,
                                       p.adjust.method = "single-step")
  
  p_tab <- tibble(genotype = factor(rownames(dunn$p.value),
                                    levels = levels(df_kw$genotype)),
                  p_value  = dunn$p.value[, 1])
  
  result_tab <- df_kw %>%
    group_by(genotype) %>%
    summarise(n = n(),
              median = median(.y),
              .groups = "drop") %>%
    left_join(p_tab, by = join_by(genotype))
  
  list(p_KW = p_KW, table = result_tab)
}

fn_tbl_kw <- function(result_tab, digits, p_KW) {
  result_tab %>%
    gt() %>%
    cols_align(
      columns = c(genotype),
      align = "center") %>%
    cols_align(
      columns = c(n, median, p_value),
      align = "right") %>%
    fmt_number(columns = c(n), decimals = 0) %>%
    fmt_number(columns = c(median), decimals = digits) %>%
    fmt_number(columns = c(p_value), decimals = 3) %>%
    tab_header(
      title = md("**Kruskal-Wallis Dunn test, comparison with BQ400**")
    ) %>%
    tab_source_note(
      source_note = md(paste0("Overall Kruskal-Wallis test for a difference between genotypes: p = ",
                              formatC(p_KW, format = "f", digits = 4), ". ",
                              "p-values in the table are Dunn tests against BQ400 with a single-step correction."))
    ) %>%
    opt_row_striping() %>%
    tab_style(style = cell_fill(color = "#c7d7b4"),
              locations = cells_body(columns = everything(), rows = p_value < 0.05)) %>%
    tab_options(
      table.width = pct(60), table.font.size = px(13)) %>%
    opt_table_font(
      font = list(google_font("Merriweather Sans")))
}
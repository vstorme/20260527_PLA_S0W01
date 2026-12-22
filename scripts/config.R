###############################################################
# EXPERIMENT CONFIG: 
# This is the ONLY file you edit for a new experiment.
# Everything in stat_functions_v3.R and the run_ scripts is generic.
###############################################################

library(tidyverse)

cfg <- list(
  exp_name = "20260527_PLA_SoW01_IO",
  in_dir   = "../3_InputData",
  out_dir  = "../5_Output",

  # ---- design --------------------------------------------------------
  # reference level first; other levels in the order you want them in tables
  levels = list(
    genotype = c("BQ400" , "7A", "1C", "8C", "11C", "H9")
    ),
  # labels for the report
  labels = list(
    genotype = c("BQ400" , "7A", "1C", "8C", "11C", "H9")
    ),
  
  # names used in the type III table (one entry per model term)
  effect_labels = c(genotype = "genotype"),
  
  # ---- model en emm ---------------------------------------------------------
  fixed = "genotype * das_fct",
  emm = ~ genotype | das_fct)
  


# ---- features to analyse ------------------------------------------
responses <- tribble(
  ~resp,                    ~label,                        ~units,       ~suffix,        ~ndigits,
  "area_avg",               "area",                        "(mm²)",      "area",         0,
  "width_avg",              "width",                       "(mm)",       "width",        1,
  "height_avg",             "height",                      "(mm)",       "height",       1,
  "centroid_y_avg",         "gravitational height",        "(mm)",       "Gheight",      1,
  "anisometry_avg",         "anisometry",                  "",           "anisometry",   3,
  "bulkiness_avg",              "bulkiness",                   "",           "bulkiness",    2,
  "eccentricity_avg",           "eccentricity",                "",           "eccentricity", 3,
  "extent_avg",                 "extent",                      "",           "extent",       3,
  "solidity_avg",               "solidity",                    "",           "solidity",     3,
  "structure_factor_avg",       "structure factor",            "",           "SF",           2,
  "GPI_avg",                    "GPI",                         "(%)",        "GPI",          2,
  "GPI_std_avg",                "SD of GPI",                   "",           "sdGPI",        2,
  "ExGreen_scaled_avg",     "excess green (scaled)",       "",           "ExG",          4,
  "ExGreen_scaled_std_avg", "SD of excess green (scaled)", "",           "sdExG",        4,
  "NGRDI_avg",              "NGRDI",                       "",           "NGRDI",        4
)

# test
# responses <- responses %>% filter(suffix %in% c("area", "width", "anisometry"))


# ---- covariance models (changes per experiment) ---------------------
# All models: AR(1) correlation + heterogeneous variances per das (varIdent).
# Listed from FULL to REDUCED; each next model drops one random effect
# (from the inside out). The model choice (run_2) goes down this list:
#   - a model that did not converge is skipped
#   - REML likelihood ratio test of the next model vs the current one
#     (p halved: variance tested on the boundary)
#   - the random-effect variances are checked (fn_check_re): if their confidence
#     limits cannot be estimated, Satterthwaite fails too
#   - p >= cfg$lrt_alpha -> take the simpler model and test the next one
#   - p <  cfg$lrt_alpha -> keep the current model, unless its variances are not
#     estimable: then take the simpler model anyway (and stop there if that one is fine)
#   (details: fn_choose_model in stat_functions_v3.R)
candidates <- list(
  full = function(df, y) fn_fit_lme_repeated(df, y, cfg$fixed,
                                   random    = ~ 1 | grid_id / block_id,
                                   corr_form = ~ das_num | grid_id / block_id / number_pot),
  red1 = function(df, y) fn_fit_lme_repeated(df, y, cfg$fixed,
                                   random    = ~ 1 | block_id,
                                   corr_form = ~ das_num | block_id / number_pot),
  gls  = function(df, y) fn_fit_gls_repeated(df, y, cfg$fixed,
                                   corr_form = ~ das_num | number_pot)
)

cfg$lrt_alpha <- 0.05

# manual decisions per feature after checking (names = suffix), e.g.
# For example, cfg$model_override <- c(anisometry = "gls", GPI = "red1") 
# forces gls for anisometry and red1 for GPI, whatever the rule chose.
# I will opt for the fall-back as described in run_2 whenever I need to manually choose another model
cfg$model_override <- c()


# ---- post hoc settings (changes per experiment) --------------------
# The analysis itself is in the project file stat_functions_PLA_v3.R
# (fn_posthoc, fn_contrasts, fn_interaction); these are its settings.
# The control is the first level of cfg$levels$genotype (BQ400).

# das at which every genotype is compared with the control (one mvt family over these das);
# the report table of estimated marginal means shows these das as well (NULL = all das);
# res_emm_<suffix>.rds always holds all das
cfg$das_keep        <- c("42", "58", "77")
# start and end of the heat stress: the change (2nd - 1st) per genotype vs that of the control
cfg$das_interaction <- c("42", "58")

# degrees of freedom: Satterthwaite for all fits (exact for gls, approximate for lme),
# not checked automatically: they are in every output table.
# For comparison only, the df at the level of the experimental unit (the pot),
# fn_df_pot in stat_functions_PLA_v3.R:
#   number of pots - rank of the pot-level design (cfg$df_design)
#   here: 60 - [1 + (6 genotypes - 1) + (10 blocks - 1)] = 45
#   (grid adds nothing: each block lies within one grid)
cfg$df_unit   <- "number_pot"            # column that identifies the experimental unit
cfg$df_design <- ~ genotype + block_id   # factors that differ between experimental units

# colours per genotype label in the plots (names = cfg$labels$genotype)
cfg$pal_genotype <- c("BQ400" = "#0072B2", "7A" = "#D55E00", "1C" = "#009E73",
                      "8C" = "#E69F00", "11C" = "#CC79A7", "H9" = "#4D4D4D")

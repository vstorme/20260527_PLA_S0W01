##############
# functions  #
##############

# function for some renaming and creation of new variables
#----------------------------------------------------------
fn_wrangle_front <- function(df) {
  # Clean and transform data
  df_clean <- df %>%
    rename(
      GPI = green_percentage_index_mean,
      GPI_std = green_percentage_index_std,
      ExGreen_scaled = excess_green_norm_mean,
      ExGreen_scaled_std = excess_green_norm_std,
      NGRDI = ngrdi_mean,
      dt = date,
      number_pot = potnumber,
      treatment = treatment_group_name
    ) %>%
    # create new variables
    mutate(
      date = as_date(dt),        
      time = hms::as_hms(dt),
      das = round(difftime(date, as_date(sowing_date), units = "days"), 0)
    ) %>%
    select(date, das, time, sowing_date, number_pot, genotype, treatment, status, 
           area, height, centroid_y, width, centroid_y, 
           anisometry, bulkiness, eccentricity, extent, solidity, structure_factor,
           GPI, GPI_std, ExGreen_scaled, ExGreen_scaled_std, NGRDI)
}

# function to build ranges
#---------------------------------------------------------

fn_ranges_tbl <- function(df) {
  ## 1. keep only numeric trait columns
  front_parms <- df %>%
    select(-number_pot, -das, -time, -sowing_date,
           -genotype, -treatment, -date, -status, -block_id, -grid_id)
  
  ## 2. compute min / max per trait 
  ranges <- data.frame(t(sapply(front_parms, range, na.rm = TRUE)))
  colnames(ranges) <- c("min", "max")
  ranges$feature <- rownames(ranges)
  
  ## 3. friendly feature names
  labels <- c(
    centroid_y       = "gravitational height",
    structure_factor = "structure factor",
    GPI_std          = "SD of GPI",
    ExGreen          = "scaled excessive green",
    ExGreen_std      = "SD of scaled excessive green"
  )
  ranges$feature <- dplyr::recode(ranges$feature, !!!labels)
  
  ## 4. expected limits
  expected_ranges <- data.frame(
    feature      = ranges$feature,
    lower_limit  = c(0 , 0,    0,    0,    1,   1,   0, 0, 0, 0,   0,   0,   -1, 0,  -1),
    upper_limit  = c(NA, 1840, 1840, 1860, Inf, Inf, 1, 1, 1, Inf, 100, Inf,  2, Inf, 1),
    stringsAsFactors = FALSE
  )
  
  ## 5. final table 
  ranges_tbl <- expected_ranges %>%
    inner_join(ranges, by = join_by(feature)) %>%
    mutate(feature = gsub("_", " ", feature))
  
  return(ranges_tbl)
}

# Example use:
# ranges_tbl <- make_ranges_tbl(front_B1_dates)
# print(ranges_tbl)

# function to average all 12 images, NOT taking into account time
fn_avg12 <- function(data, quantvars, baselinecovariates) {
  data %>%
    # group the data by number_pot and das, also some baselinecovariates need to be kept
    # depending on the experiment they might be genotype or treatment, also sowing_date
    group_by(number_pot, das, across({{ baselinecovariates }})) %>%
    # Calculate the requested summary statistic: the average in this case and ungroup
    summarise(
      across({{ quantvars }}, ~ mean(.x, na.rm = TRUE), .names = "{.col}_avg"),
      .groups = "drop"
    ) %>%
    arrange(das, number_pot)
}

# tidy evaluation is used in all functions

# adjustments must be made when the ggplot2 is transformed to a ggplotly object
# autosize with ggplot2 is done by specifying aspect.ratio in theme() and setting knitr chunk option fill=true
# autosize with ggplotly is done with ggplotly argument autosize=TRUE
# issues encountered: 
# dynamic y-axis titles
# duplication of legend with multiple geoms, best option to suppress legend with theme(legend.position = "none")
# ggplotly cannot handle a grouped boxplots, boxes are not placed side by side

##################
# PLOT functions #
##################


# default arguments for all plots in this project
#--------------------------------------------------

default_args <- list(
  bgcol   = "#d4d4d4",
  wallcol = "#f0f0f0",
  ribboncol = "#c8a996",
  # when names are not conform starting with letter,..., then left hand side must also be within quotes"
  pal     = c("BQ400" = "#0072B2", 
              "7A" = "#D55E00",
              "1C" = "#009E73",
              "8C" =  "#E69F00", 
              "11C" = "#CC79A7", 
              "H9" = "#4D4D4D"),
  start_trt = 43,
  end_trt = 61,
  legend_title = "genotype",
  legend_labels = c("BQ400" , "7A", "1C", "8C", "11C", "H9"),
  custom_xaxis_breaks      = seq(28, 77, 7),
  group_vars = rlang::exprs(genotype),
  colour_var = rlang::expr(genotype),
  facet_var  = rlang::expr(genotype),
  # facet_labs are required for the facet_grid specification
  facet_labs = c("BQ400" = "BQ400", 
                 "7A" = "7A",
                 "1C" = "1C",
                 "8C" =  "8C", 
                 "11C" = "11C", 
                 "H9" = "H9"),
  
  # trait specific args
  y_var = rlang::expr(area_avg),                # used in all plots
  y_varname = "area (average of all images)",   # used in all plots, in title
  y_meanplot ="area",                           # used in fn_meanplot
  ylab = expression(paste("area ", (mm^2))),    # used in all plots except fn_meanplot
  ggiraphwidth = 0.65
)

# define recurrent blocks in plots
###################################

#' My house style for plots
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

# manual fill scale (used in boxplots) (ggproto object)
my_fillscale <- with(default_args,
                     scale_fill_manual(
                       name         = legend_title,
                       values       = pal,
                       labels       = legend_labels,
                       na.translate = FALSE
                     ))

# manual color scale (in line plots) (ggproto object)
my_colorscale <- with(default_args,
                      scale_color_manual(
                        name         = legend_title,
                        values       = pal,
                        labels       = legend_labels,
                        na.translate = FALSE))
# removes missing values (otherwise these would be grey)

# optional drought rectangle (only run when start and end_drought are defined)
my_annotation <- with(default_args,
                      annotate(
                       "rect",
                       xmin  = start_trt,
                       xmax  = end_trt,
                       ymin  = -Inf, ymax = Inf,
                       fill  = ribboncol,
                       alpha = 0.20))
# use as p + my_annotation

# optional facet grid, (ggproto object)
my_facetgrid   <- with(default_args,
                       facet_grid(
                         cols     = vars(!!facet_var),
                         labeller = labeller(.cols = as_labeller(facet_labs))
                       ))
# use as p + my_facetgrid if desired



fn_subjectplot <- function(df, args = list()) {
  
  # 1. merge with defaults
  # ------------------------------------------------------------------
  args <- modifyList(default_args, args)
  
  # 2. helpers
  # ------------------------------------------------------------------
  fill_var   <- args$colour_var          # single quosure OR NULL
  facet_var  <- args$facet_var           # single quosure OR NULL
  group_vars <- args$group_vars          # list of quosures
  
  # 3. base data (tooltip text)
  # ------------------------------------------------------------------
  plotinput <- df %>% dplyr::mutate(tooltip = paste0("Pot: ", number_pot))
  
  # 4. create the base ggplot
  # ------------------------------------------------------------------
  subjplot <- ggplot(
    plotinput,
    aes(
      x      = das,
      y      = !!args$y_var,
      group  = number_pot,
      colour = !!fill_var              # <- use helper
    )
  ) +
    scale_x_continuous(breaks = args$custom_xaxis_breaks) +
    geom_line_interactive(aes(tooltip = tooltip),
                          linewidth = 0.6, linetype = "solid") +
    geom_point(size=0.6) 
  
  subjplot <- subjplot + my_annotation
  
  # 7. optional facet (use only when a facet_var is defined)
  # ------------------------------------------------------------------
  subjplot <- subjplot + my_facetgrid
  
  # 8. labels, palette, theme
  # ------------------------------------------------------------------
  subjplot <- subjplot +
    labs(
      title = paste("Line plots of", args$y_varname, "over time"),
      x     = "days after sowing",
      y     = args$ylab
    ) +
    my_colorscale +
    my_theme(args$bgcol, args$wallcol, base=16)
  
  # 9. return a girafe object
  # ------------------------------------------------------------------
  girafe(ggobj = subjplot, width_svg  = 16, height_svg = 9) %>%
    girafe_options(opts_sizing(rescale = TRUE, width = args$ggiraphwidth))
}

# summarise data for plotting group means
##############################################

# This function takes as argument 
# a data frame
# group_vars = exprs(genotype, treatment)
# y_var     = rlang::expr(width_max)

fn_summarise_by_group <- function(df, args = list()) {
  
  args <- modifyList(default_args, args)
  
  # allow single expr too (e.g. expr(treatment))
  if (!is.list(args$group_vars)) {
    args$group_vars <- list(args$group_vars)
  }
  
  result <- df %>%
    dplyr::group_by(das, !!!args$group_vars) %>%
    dplyr::summarise(
      n = sum(!is.na(!!args$y_var)),
      mean = mean(!!args$y_var, na.rm = TRUE),
      sd = sd(!!args$y_var, na.rm = TRUE),
      se = sd / sqrt(n),
      t = qt(0.975, n - 1),
      lower = mean - t * se,
      upper = mean + t * se,
      cv = sd/mean*100,
      .groups = "drop"
    )
}


# Create Grouped Mean Line Plot Function
########################################

# this function requires the libraries ggplot2, ggiraph, lubridate

## 1 ────────────────────────────────────────────────────────────────
## Combine caller-supplied overrides with your experiment defaults
## this functions uses the default args
## - wallcol
## - bgcol
## - ribboncol if start_drought and end_drought are specified
## - custom_xaxis_breaks
## - start_drought if available
## - end_drought if available
## - pal
##
## The following arguments are project dependent
## - group_vars = exprs(genotype, treatment)
## - colour_var = expr(treatment)   # single quosure
## - facet_var  = NULL              # or expr(genotype)
## - pal        = c(T1="#FFD700", T2="#008080", T3="#FF00FF")
## - facet_labs
## - legend_title
## - legend_labels
##
## The following arguments are trait dependent
## - y_var     = rlang::expr(width_max)
## - ylab      = "width (mm)"
## - y_meanplot = "width"
## ------------------------------------------------------------------

fn_meanplot <- function(df, args = list()) {
  
  # 1. merge with defaults
  # ------------------------------------------------------------------
  args <- modifyList(default_args, args)
  
  # 2. helpers
  # ------------------------------------------------------------------
  # allow a single quosure too (e.g. expr(treatment))
  if (!is.list(args$group_vars)) {
    args$group_vars <- list(args$group_vars)
  }
  
  fill_var  <- args$colour_var  # single quosure OR NULL → mapped to colour/legend
  facet_var <- args$facet_var   # single quosure OR NULL → mapped to facet
  
  pd <- position_dodge(width = 1)
  
  # 3. tooltip text
  # ------------------------------------------------------------------
  plotinput <- df %>%
    dplyr::mutate(tooltip = paste0(
      "Average: ", mean, "<br>",
      "Lower 95% CI: ", lower, "<br>",
      "Upper 95% CI: ", upper
    ))
  
  # 4. create the base ggplot
  # ------------------------------------------------------------------
  meanplot <- ggplot(
    plotinput,
    aes(
      x      = das,
      y      = mean,
      colour = factor(!!fill_var),
      group  = interaction(!!!args$group_vars))) +
    geom_line(linewidth = 0.3) +
    geom_errorbar(aes(ymin = lower, ymax = upper),
                  width = 0.2, linewidth = 0.3,
                  position = pd, linetype = 1) +
    geom_point(size = 1, position = pd) +
    scale_x_continuous(breaks = args$custom_xaxis_breaks) 
  
  meanplot <- meanplot + my_annotation
  
  # 5. optional facet (use only when a facet_var is defined)
  # ------------------------------------------------------------------
  meanplot <- meanplot + my_facetgrid
  
  # 6. add labels, palette and theme
  #------------------------------------
  meanplot <- meanplot +
    labs(
      title  = paste("Mean", args$y_meanplot, "over time with 95% CI"),
      x      = "days after sowing",
      y      = args$ylab,
      colour = args$legend_title
    ) +
    my_colorscale +
    my_theme(args$bgcol, args$wallcol, base=16)
  
  # 7. return a girafe object
  # ------------------------------------------------------------------
  girafe(ggobj      = meanplot, width_svg  = 16, height_svg = 9) %>%
    girafe_options(opts_sizing(rescale = TRUE, width = args$ggiraphwidth))
}

fn_descr_gt <- function (digits = 0) {
  descr %>% gt() %>%
    cols_label(
      das = "days after sowing",
      lower = "lower 95% CL",
      upper = "upper 95% CL") %>% # nicer header; can use md() if you need HTML
    cols_align(
      columns = c(das, genotype),
      align = "center") %>%
    cols_align(
      columns = c(n, mean, lower, upper, cv),
      align = "right") %>%
    fmt_number(columns  = c(n, cv), decimals = 0) %>%
    fmt_number(columns  = c(mean, lower, upper), decimals = digits) %>%
    tab_header(
      title = md("**Descriptive statistics**") #md() turns to markdown
    ) %>%
    opt_row_striping() %>%                # zebra stripes like kableExtra
    tab_options(
      table.width = pct(80), table.font.size = px(13)) %>%               # ≈ full_width = FALSE)
    opt_table_font(
      font = list(google_font("Merriweather Sans")))
}

# plots voor block effects
#---------------------------

fn_boxplot_blocks <- function(args = list()) {
  
  # 1. merge with defaults
  # ------------------------------------------------------------------
  args <- modifyList(default_args, args)
  
dodge <- 0.9  
df_block <- front_aggr
df_block$block_id <- factor(df_block$block_id)
df_block$grid_id <- factor(df_block$grid_id)

  
  ggplot(
    data= df_block,
    aes(
      x     = block_id,
      y     = !!args$y_var,
      fill  = grid_id)) +
    geom_boxplot(
      width    = dodge - 0.2,
      position = position_dodge(dodge),
      outlier.shape = NA) +
    geom_jitter(position = position_dodge(dodge),
                alpha = .5, size = .5) +
    scale_y_continuous(breaks = pretty_breaks(n=5)) +
    facet_wrap(~ das, nrow = 3) +
    labs(
      title = paste("Boxplots of", args$y_varname, "by block and time"),
      x     = "days after sowing",
      y     = args$ylab
    ) +
    my_theme(args$bgcol, args$wallcol, base=10)
}
    
# plots for manual measurements
#################################

plot.median <- function(x) {
  m <- median(x)
  c(y = m, ymin = m, ymax = m)
}

plot.mean <- function(x) {
  m <- mean(x)
  c(y = m, ymin = m, ymax = m)
}


fn_dotplot <- function(data, y_var, resp_label, dotsize)  {
  p <- ggplot(data, aes(x = genotype, y = {{ y_var }})) +
    labs(title = resp_label,
         x = NULL,
         y = resp_label)
  p + geom_dotplot(binaxis = 'y',
                   stackdir = 'center',
                   method = "histodot",
                   binwidth = dotsize) +
    stat_summary(aes(colour = "median"), fun.data = "plot.median",
                 geom = "errorbar", width = 0.5, linewidth = 1) +
    stat_summary(aes(colour = "mean"), fun.data = "plot.mean",
                 geom = "errorbar", width = 0.5, linewidth = 1) +
    scale_colour_manual(name = NULL,
                        values = c("mean" = "blue", "median" = "#228b22")) +
    my_theme(bgcol = "#d4d4d4", wallcol = "#f0f0f0", base = 14)
}

fn_descr_fruit <- function(df, y_var) {
  result <- df %>%
    dplyr::group_by(genotype) %>%
    dplyr::summarise(
      n = sum(!is.na({{ y_var }})),
      mean = mean({{ y_var }}, na.rm = TRUE),
      median = median({{ y_var }}, na.rm = TRUE),
      sd = sd({{ y_var }}, na.rm = TRUE),
      se = sd / sqrt(n),
      t = qt(0.975, n - 1),
      lower = mean - t * se,
      upper = mean + t * se,
      cv = sd/mean*100,
      .groups = "drop"
    )
}

fn_tbl_fruit <- function(descr, digits) {
  descr %>% select(genotype, n, median, mean, sd, lower, upper, cv) %>% 
    gt() %>%
    cols_label(
      lower = "lower 95% CL",
      upper = "upper 95% CL") %>% # nicer header; can use md() if you need HTML
    cols_align(
      columns = c(genotype),
      align = "center") %>%
    cols_align(
      columns = c(n, median, mean, sd, lower, upper, cv),
      align = "right") %>%
    fmt_number(columns  = c(n, cv), decimals = 0) %>%# no decimals
    fmt_number(columns  = c(median, mean, sd, lower, upper), decimals = digits) %>%
    tab_header(
      title = md("**Descriptive statistics**") #md() turns to markdown
    ) %>%
    opt_row_striping() %>%                # zebra stripes like kableExtra
    tab_options(
      table.width = pct(60), table.font.size = px(13)) %>%               # ≈ full_width = FALSE)
    opt_table_font(
      font = list(google_font("Merriweather Sans")))
}

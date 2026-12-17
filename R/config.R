# global settings for the whole project
# hours are zero based row numbers and all intervals are start inclusive end exclusive

# data table syntax works in every script even before any data table function is called
suppressPackageStartupMessages(library(data.table))

SEPTR <- list(
  # data folder data demo or data raw
  data_root = Sys.getenv("SEPTR_DATA_ROOT", unset = "data/raw"),
  # run tag keeps demo and real outputs apart
  run_tag = Sys.getenv("SEPTR_RUN_TAG", unset = "real"),

  # length of the observation window in hours
  window_hours = 24L,
  # window ends 6 h before onset so case windows hold no positive labels
  early_gap_hours = 6L,
  # never septic controls per sepsis case
  controls_per_case = 2L,

  # settings for the vital sign trend analyses
  min_observed_for_slope = 12L,
  min_observed_in_six_hours = 2L,
  physiological_vars = c("HR", "MAP", "Resp", "O2Sat", "Temp"),
  core_vars = c("HR", "MAP", "Resp", "O2Sat"),
  h3_features = c("HR_slope", "MAP_slope", "Resp_slope", "O2Sat_slope"),
  clusters_k = 2L,

  # random seed for control sampling
  seed = 20261210L,

  # show plots in the rstudio plots pane as well as saving them
  show_plots = TRUE,
  plot_width_in = 7,
  plot_height_in = 6,
  plot_dpi = 150
)

# h1 informative missingness of lab results
# h0 no not measured indicator is associated with sepsis after adjustment
# h1 at least one not measured indicator is associated with sepsis
SEPTR$h1 <- list(
  # hospital used for h1
  hospital = "A",
  # primary gap has no positive label hours and sensitivity gap runs up to onset
  gaps = c(primary = SEPTR$early_gap_hours, sensitivity = 0L),
  # lab tests whose missingness is tested
  labs = c(
    "BaseExcess", "HCO3", "FiO2", "pH", "PaCO2", "SaO2",           # blood gas
    "AST", "Alkalinephos", "Bilirubin_direct", "Bilirubin_total",  # liver
    "BUN", "Creatinine",                                           # kidney
    "Calcium", "Chloride", "Glucose", "Magnesium", "Phosphate",
    "Potassium",                                                   # chemistry
    "Lactate", "TroponinI",
    "Hct", "Hgb", "WBC", "Platelets",                              # blood count
    "PTT", "Fibrinogen"                                            # coagulation
  ),
  # vital sign means used as adjustment covariates together with age and sex
  adjust_vitals = c("HR", "MAP", "Resp", "Temp", "O2Sat"),
  # a lab is modelled only if its share of unmeasured windows is in this range
  min_prop_missing = 0.02,
  max_prop_missing = 0.98,
  # confidence level for odds ratio intervals
  conf_level = 0.95,
  # multiple testing correction across labs
  p_adjust_method = "BH",
  # q value threshold for highlighting on the forest plot
  alpha = 0.05,
  # summary score odds ratio is per this many unmeasured labs
  score_per_n_labs = 5L,
  # hours a control must stay in the icu after the reference hour
  # 0 in the main analysis and 6 and 12 only as robustness variants
  control_followup_hours = 0L
)

SEPTR$processed_dir <- file.path("data", "processed", SEPTR$run_tag)
SEPTR$output_dir <- file.path("outputs", SEPTR$run_tag)
dir.create(SEPTR$processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(SEPTR$output_dir, recursive = TRUE, showWarnings = FALSE)

# output path for csv and png results
septr_path <- function(...) file.path(SEPTR$output_dir, ...)
# path for intermediate rds files
septr_processed <- function(...) file.path(SEPTR$processed_dir, ...)

# save a ggplot as png and show it when running interactively
septr_save_plot <- function(plot, path,
                            width = SEPTR$plot_width_in,
                            height = SEPTR$plot_height_in,
                            dpi = SEPTR$plot_dpi) {
  ggplot2::ggsave(path, plot, width = width, height = height, dpi = dpi)
  if (isTRUE(SEPTR$show_plots) && interactive()) print(plot)
  invisible(path)
}

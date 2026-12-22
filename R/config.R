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
  cluster_features = c("HR_slope", "MAP_slope", "Resp_slope", "O2Sat_slope"),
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

# h2 timing and frequency of lab measurements
# h0 time since last measurement and measurement frequency add nothing beyond the h1 not measured flags
# h1 they add information about sepsis beyond the h1 flags
SEPTR$h2 <- list(
  # same hospital gaps labs filters and vital adjustment as h1 main
  hospital = SEPTR$h1$hospital,
  gaps = SEPTR$h1$gaps,
  labs = SEPTR$h1$labs,
  adjust_vitals = SEPTR$h1$adjust_vitals,
  min_prop_missing = SEPTR$h1$min_prop_missing,
  max_prop_missing = SEPTR$h1$max_prop_missing,
  # vitals whose recorded hours measure general charting intensity
  monitoring_vitals = c("HR", "MAP", "Resp"),
  # add the charting intensity covariate to the baseline
  adjust_monitoring = TRUE,
  # hours looked back for time since last measurement and Inf means the whole stay
  tsl_lookback_hours = Inf,
  # time since last measurement is capped at this many hours and Inf means no cap
  tsl_cap_hours = Inf,
  # hours at the start and end of the window compared by the trend feature
  trend_hours = 6L,
  # log1p or raw for counts and time since last
  transform = "log1p",
  # count means hours with a measurement and binary means measured at least min_repeats times
  frequency_type = "count",
  min_repeats = 2L,
  # per_lab sums lab hours and draws counts hours with any lab
  summary_type = "per_lab",
  # h1 information in model a indicators per lab or score
  model_a = "indicators",
  # confidence level bh and q threshold as in h1
  conf_level = SEPTR$h1$conf_level,
  p_adjust_method = SEPTR$h1$p_adjust_method,
  alpha = SEPTR$h1$alpha,
  control_followup_hours = SEPTR$h1$control_followup_hours
)

# h3 handling of missing lab values
# question is whether the estimated association of a lab value with sepsis changes with the imputation method
# h0 every strategy gives the same sign and the same bh significance for every lab
# h1 at least one lab changes sign or significance between strategies
SEPTR$h3 <- list(
  # same hospital gaps labs and vital adjustment as h1 main
  hospital = SEPTR$h1$hospital,
  gaps = SEPTR$h1$gaps,
  labs = SEPTR$h1$labs,
  adjust_vitals = SEPTR$h1$adjust_vitals,
  # a lab value is modelled only if it is missing in at most this share of windows
  max_prop_missing = 0.50,
  # value of a lab in the window last mean or worst
  summary = "last",
  # labs modelled on the log scale because they are skewed
  log_labs = c("AST", "Alkalinephos", "Bilirubin_direct", "Bilirubin_total", "BUN",
               "Creatinine", "Glucose", "Lactate", "TroponinI", "WBC", "PTT"),
  # clinical normal value used by normal value imputation locf fallback and worst value
  normal_values = c(BaseExcess = 0, HCO3 = 24, FiO2 = 0.21, pH = 7.40, PaCO2 = 40, SaO2 = 97,
                    AST = 25, Alkalinephos = 80, Bilirubin_direct = 0.2, Bilirubin_total = 0.8,
                    BUN = 14, Creatinine = 0.9, Calcium = 9.4, Chloride = 102, Glucose = 100,
                    Magnesium = 2.0, Phosphate = 3.5, Potassium = 4.2, Lactate = 1.0,
                    TroponinI = 0.01, Hct = 42, Hgb = 14, WBC = 7.5, Platelets = 250, PTT = 30,
                    Fibrinogen = 300),
  # strategies compared and the reference strategy for shifts
  strategies = c("complete_case", "median", "median_indicator", "locf", "normal", "multiple"),
  reference_strategy = "multiple",
  # median imputation uses all windows or controls only
  median_from = "all",
  # hours before the window start that locf may look back and Inf means the whole stay
  locf_lookback_hours = Inf,
  # multiple imputation by chained equations with predictive mean matching
  mi_m = 20L,
  mi_maxit = 10L,
  mi_seed = 20261221L,
  mi_with_outcome = TRUE,
  # cores used to run the imputation chains in parallel and 1 means no parallel run
  mi_cores = max(1L, min(10L, parallel::detectCores() - 2L)),
  # an odds ratio that moves more than this factor from the reference counts as a material shift
  material_ratio = 1.25,
  conf_level = SEPTR$h1$conf_level,
  p_adjust_method = SEPTR$h1$p_adjust_method,
  alpha = SEPTR$h1$alpha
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

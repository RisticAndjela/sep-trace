# SepTrace configuration. All intervals are [start, end), with 0-based row hours.
SEPTR <- list(
  data_root = Sys.getenv("SEPTR_DATA_ROOT", unset = "data/raw"),
  run_tag = Sys.getenv("SEPTR_RUN_TAG", unset = "real"),
  window_hours = 24L,
  early_gap_hours = 6L,
  controls_per_case = 2L,
  min_observed_for_slope = 12L,
  min_observed_in_six_hours = 2L,
  physiological_vars = c("HR", "MAP", "Resp", "O2Sat", "Temp"),
  core_vars = c("HR", "MAP", "Resp", "O2Sat"),
  h3_features = c("HR_slope", "MAP_slope", "Resp_slope", "O2Sat_slope"),
  clusters_k = 2L,
  seed = 20261210L
)

SEPTR$processed_dir <- file.path("data", "processed", SEPTR$run_tag)
SEPTR$output_dir <- file.path("outputs", SEPTR$run_tag)
dir.create(SEPTR$processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(SEPTR$output_dir, recursive = TRUE, showWarnings = FALSE)

# Never mix demo and real outputs.
septr_path <- function(...) file.path(SEPTR$output_dir, ...)
septr_processed <- function(...) file.path(SEPTR$processed_dir, ...)

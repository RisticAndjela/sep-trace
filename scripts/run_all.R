# run from project root and data is not downloaded automatically
# demo
# Sys.setenv(SEPTR_DATA_ROOT = "data/demo", SEPTR_RUN_TAG = "demo")
# source("scripts/run_all.R")
# real
# Sys.setenv(SEPTR_DATA_ROOT = "data/raw", SEPTR_RUN_TAG = "real")
# source("scripts/run_all.R")

steps <- c(
  # path to h1 needs only these three
  "scripts/01_index.R", "scripts/02_windows.R", "scripts/H1_missingness.R",
  # h2 timing and frequency uses the same matched sets as h1
  "scripts/H2_timing.R",
  # h3 imputation strategies uses the same matched sets as h1
  "scripts/H3_imputation.R",
  # older vital sign analyses need 03_features and are not part of h1 h2 or h3
  "scripts/03_features.R", "scripts/H1_trends.R",
  "scripts/vital_variability.R",
  "scripts/vital_clusters.R", "scripts/H4_systems.R",
  "scripts/H5_external_check.R"
)
for (s in steps) {
  message("\n===== ", s, " =====")
  source(s, local = new.env(parent = globalenv()))
}
# robustness reruns need lab values so they are skipped on the demo which has none
if (SEPTR$run_tag != "demo") {
  for (s in c("scripts/H1_robustness.R", "scripts/H2_robustness.R",
              "scripts/H3_robustness.R")) {
    message("\n===== ", s, " =====")
    source(s, local = new.env(parent = globalenv()))
  }
}
message("Finished. See outputs/<run_tag>/. No clinical conclusions are automatic.")

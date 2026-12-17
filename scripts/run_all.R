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
  # older vital sign analyses need 03_features and are not part of h1
  "scripts/03_features.R", "scripts/H1_trends.R",
  "scripts/H2_variability.R",
  "scripts/H3_trajectories.R", "scripts/H4_systems.R",
  "scripts/H5_external_check.R"
)
for (s in steps) {
  message("\n===== ", s, " =====")
  source(s, local = new.env(parent = globalenv()))
}
message("Finished. See outputs/<run_tag>/. No clinical conclusions are automatic.")

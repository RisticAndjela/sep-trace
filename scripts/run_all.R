# Run from SepTrace project root. Does not download datasets automatically.
# DEMO:
# Sys.setenv(SEPTR_DATA_ROOT = "data/demo", SEPTR_RUN_TAG = "demo")
# source("scripts/run_all.R")
# REAL:
# Sys.setenv(SEPTR_DATA_ROOT = "data/raw", SEPTR_RUN_TAG = "real")
# source("scripts/run_all.R")

steps <- c(
  "scripts/01_index.R", "scripts/02_windows.R", "scripts/03_features.R",
  "scripts/H1_trends.R", "scripts/H2_variability.R",
  "scripts/H3_trajectories.R", "scripts/H4_systems.R",
  "scripts/H5_external_check.R"
)
for (s in steps) {
  message("\n===== ", s, " =====")
  source(s, local = new.env(parent = globalenv()))
}
message("Finished. See outputs/<run_tag>/. No clinical conclusions are automatic.")

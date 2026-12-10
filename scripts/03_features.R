source("R/config.R")
source("R/io.R")
source("R/windows.R")
source("R/features.R")

for (gap in c(0L, SEPTR$early_gap_hours)) {
  for (hospital in c("A", "B")) {
    match_file <- septr_processed(paste0("matches_", hospital, "_gap", gap, ".rds"))
    assignments <- readRDS(match_file)
    long <- extract_all_windows(assignments)
    features <- summarise_windows(long)
    # Full long tables are stored as RDS; outputs are excluded from Git.
    saveRDS(long, septr_processed(paste0("long_", hospital, "_gap", gap, ".rds")))
    saveRDS(features, septr_processed(paste0("features_", hospital, "_gap", gap, ".rds")))
    data.table::fwrite(features, septr_path(paste0("03_features_", hospital, "_gap", gap, ".csv")))
    message("Extracted features for hospital ", hospital, " gap=", gap,
            ": ", nrow(features), " windows")
  }
}

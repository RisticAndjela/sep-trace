source("R/config.R")
source("R/io.R")
source("R/windows.R")

index <- readRDS(septr_processed("patient_index.rds"))
for (gap in c(0L, SEPTR$early_gap_hours)) {
  for (hospital in c("A", "B")) {
    m <- match_windows(index, hospital = hospital, gap_hours = gap)
    saveRDS(m, septr_processed(paste0("matches_", hospital, "_gap", gap, ".rds")))
    # Save a non-sensitive, easy-to-inspect list of aligned reference times.
    data.table::fwrite(m[, .(hospital, patient_id, is_case, match_id,
                             reference_hour, window_start, window_end_exclusive)],
                       septr_path(paste0("02_matches_", hospital, "_gap", gap, ".csv")))
  }
}

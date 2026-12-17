# step 2 match each sepsis case with never septic controls and fix one 24 h window per person
# needs scripts 01_index first
# settings window_hours early_gap_hours controls_per_case seed and h1 control_followup_hours in R config

source("R/config.R")
source("R/io.R")
source("R/windows.R")

index <- readRDS(septr_processed("patient_index.rds"))
flow <- list()
for (gap in c(0L, SEPTR$early_gap_hours)) {
  for (hosp_id in c("A", "B")) {
    m <- match_windows(index, hospital = hosp_id, gap_hours = gap,
                       control_followup_hours = SEPTR$h1$control_followup_hours)
    saveRDS(m, septr_processed(paste0("matches_", hosp_id, "_gap", gap, ".rds")))
    # small csv of reference times for inspection
    data.table::fwrite(m[, .(hospital, patient_id, is_case, match_id,
                             reference_hour, window_start, window_end_exclusive)],
                       septr_path(paste0("02_matches_", hosp_id, "_gap", gap, ".csv")))
    flow[[length(flow) + 1]] <- case_flow(index, hosp_id, gap, m)
  }
}

# how many cases were lost at each step and why
flow <- do.call(rbind, flow)
print(flow)
write.csv(flow, septr_path("02_case_flow.csv"), row.names = FALSE)

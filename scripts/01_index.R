source("R/config.R")
source("R/io.R")

index <- build_index(SEPTR$data_root)
saveRDS(index, septr_processed("patient_index.rds"))

counts <- index[, .(
  n_patients = .N,
  positive = sum(case),
  negative = sum(!case),
  proportion_positive = mean(case),
  median_hours = median(n_hours),
  cases_with_observed_onset = sum(case & observed_transition & onset_observed)
), by = hospital]
data.table::fwrite(counts, septr_path("01_hospital_summary.csv"))
print(counts)
message("Saved patient index. This is not a patient-level prediction dataset.")

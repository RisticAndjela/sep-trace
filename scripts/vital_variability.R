# old scaffold vital sign slopes variability and early late change
# not part of the h1 to h5 plan and kept because H5_external_check repeats it on b
# the new h2 timing and frequency of labs is in H2_timing
source("R/config.R")
source("R/analysis.R")
features_A <- readRDS(septr_processed("features_A_gap0.rds"))
run_vital_variability(features_A, "A", septr_path("vital_variability"))
message("vital variability: inspect within match differences in slopes variability and deltas")

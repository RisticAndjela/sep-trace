# old scaffold k means clusters of vital sign slopes among sepsis cases
# not part of the h1 to h5 plan and kept because H5_external_check assigns b to these clusters
# the new h3 imputation analysis is in H3_imputation
source("R/config.R")
source("R/analysis.R")
features_A <- readRDS(septr_processed("features_A_gap0.rds"))
model <- fit_vital_clusters_on_A(features_A, septr_path("vital_clusters"))
message("vital clusters: exploratory patterns and not validated phenotypes")

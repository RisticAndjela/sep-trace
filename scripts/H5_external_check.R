source("R/config.R")
source("R/analysis.R")
long_B <- readRDS(septr_processed("long_B_gap0.rds"))
features_B <- readRDS(septr_processed("features_B_gap0.rds"))

# Predefined analysis on B; do not tune methods according to B results.
run_h1(long_B, "B", septr_path("H5"))
run_h2(features_B, "B", septr_path("H5"))

# Side-by-side exploratory effect-size comparison for A and B.
compare_csv <- function(path_A, path_B, by, value_cols, output) {
  if (!file.exists(path_A) || !file.exists(path_B)) return(invisible(NULL))
  a <- data.table::fread(path_A)
  b <- data.table::fread(path_B)
  if (!all(c(by, value_cols) %in% names(a)) ||
      !all(c(by, value_cols) %in% names(b))) return(invisible(NULL))
  a <- a[, c(by, value_cols), with = FALSE]
  b <- b[, c(by, value_cols), with = FALSE]
  out <- merge(a, b, by = by, suffixes = c("_A", "_B"), all = TRUE)
  data.table::fwrite(out, septr_path("H5", output))
}
compare_csv(
  septr_path("H1", "H1_A_coefficients.csv"),
  septr_path("H5", "H1_B_coefficients.csv"),
  by = c("variable", "term"), value_cols = c("Estimate", "Std. Error"),
  output = "H5_H1_A_vs_B.csv"
)
compare_csv(
  septr_path("H2", "H2_A_matched_differences.csv"),
  septr_path("H5", "H2_B_matched_differences.csv"),
  by = c("variable", "metric"),
  value_cols = c("mean_matched_difference", "confidence_lower", "confidence_upper"),
  output = "H5_H2_A_vs_B.csv"
)
if (file.exists(septr_processed("H4_A_scaling.rds"))) {
  scale_A <- readRDS(septr_processed("H4_A_scaling.rds"))
  run_h4(features_B, "B", septr_path("H5"), scaling = scale_A)
}
if (file.exists(septr_path("H3", "H3_A_reference_clusters.rds"))) {
  cl_A <- readRDS(septr_path("H3", "H3_A_reference_clusters.rds"))
  assign_h3_to_B(features_B, cl_A, septr_path("H5"))
}
message("H5: compare A and B effect sizes, signs, uncertainty and cluster stability.")

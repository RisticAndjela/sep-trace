# Minimal integration tests on the synthetic demo dataset.
# Run from project root: source("tests/test_core.R")
source("R/config.R")
source("R/io.R")
source("R/windows.R")
source("R/features.R")

idx <- build_index("data/demo", hospitals = c("A", "B"))
stopifnot(all(c("A", "B") %in% idx$hospital))
stopifnot(!anyDuplicated(idx$patient_id))
stopifnot(all(idx$n_hours >= 24))

m <- match_windows(idx, "A", gap_hours = 0L, seed = 123)
stopifnot(all(m$window_end_exclusive - m$window_start == 24L))
stopifnot(all(m$window_start >= 0L))
stopifnot(all(m[, .(n_case = sum(is_case == 1L),
                    n_control = sum(is_case == 0L)), by = match_id]$n_case == 1L))
stopifnot(all(m[, .(n_control = sum(is_case == 0L)), by = match_id]$n_control == 2L))
stopifnot(!anyDuplicated(m$patient_id))

w <- extract_all_windows(m)
stopifnot(all(w[, .N, by = patient_id]$N == 24L))
stopifnot(all(w[is_case == 0L]$SepsisLabel == 0L))
f <- summarise_windows(w)
stopifnot(nrow(f) == nrow(m))
stopifnot(all(f$HR_coverage >= 0 & f$HR_coverage <= 1))

# Early window ends at first positive label, so it cannot contain 1 labels.
early <- match_windows(idx, "A", gap_hours = 6L, seed = 123)
ew <- extract_all_windows(early)
stopifnot(all(ew[is_case == 1L]$SepsisLabel == 0L))
message("PASS: sample index, matching, 24h windows, features, 6h early gap")

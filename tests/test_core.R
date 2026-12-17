# tests for every step up to h1 on the synthetic demo data
# run from project root with source tests test_core r
# always uses the demo folder so real results are never overwritten
Sys.setenv(SEPTR_DATA_ROOT = "data/demo", SEPTR_RUN_TAG = "demo")
source("R/config.R")
source("R/io.R")
source("R/windows.R")
source("R/features.R")


# step 1 index
idx <- build_index("data/demo", hospitals = c("A", "B"))
stopifnot(all(c("A", "B") %in% idx$hospital))
stopifnot(!anyDuplicated(idx$patient_id))
# patient id starts with the hospital
stopifnot(all(substr(idx$patient_id, 1, 2) == paste0(idx$hospital, "_")))
# first positive is a zero based row and onset is 6 h later
for (i in which(idx$case)) {
  label <- read_patient(idx$file[i])$SepsisLabel
  fp <- idx$first_positive[i]
  stopifnot(label[fp + 1] == 1, all(label[seq_len(fp)] == 0))
  stopifnot(idx$onset[i] == fp + 6)
  stopifnot(idx$observed_transition[i] == (fp > 0))
}
stopifnot(all(is.na(idx$first_positive[!idx$case])))
# a case whose first row is already positive is not eligible
fake_case <- idx[idx$case, ][1, ]
fake_case$first_positive <- 0L
fake_case$observed_transition <- FALSE
stopifnot(!is_eligible_case(fake_case, 0L, 24L))


# step 2 matching for both gaps
for (gap in c(0L, 6L)) {
  m <- match_windows(idx, "A", gap_hours = gap, seed = 123)
  j <- merge(m, idx[, .(patient_id, case, n_hours, first_positive, index_hospital = hospital)],
             by = "patient_id")
  # same hospital only and each patient used once
  stopifnot(all(j$hospital == "A"), all(j$index_hospital == "A"))
  stopifnot(!anyDuplicated(m$patient_id))
  # one case and two controls per set
  stopifnot(all(m[, sum(is_case == 1L), by = match_id]$V1 == 1L))
  stopifnot(all(m[, sum(is_case == 0L), by = match_id]$V1 == 2L))
  # controls are never septic and still in the icu up to the reference hour
  stopifnot(!any(j$case[j$is_case == 0L]))
  stopifnot(all(j$n_hours[j$is_case == 0L] >= j$reference_hour[j$is_case == 0L]))
  # case reference hour is onset minus gap and the window is the 24 h before it
  stopifnot(all(j[is_case == 1L, reference_hour == first_positive + 6L - gap]))
  stopifnot(all(m$window_end_exclusive == m$reference_hour))
  stopifnot(all(m$window_end_exclusive - m$window_start == 24L), all(m$window_start >= 0L))
  # same seed gives the same matches
  stopifnot(isTRUE(all.equal(m, match_windows(idx, "A", gap_hours = gap, seed = 123))))
  # case flow adds up
  fl <- case_flow(idx, "A", gap, m)
  stopifnot(fl$cases_total == fl$lost_first_row_already_positive + fl$lost_onset_after_record_end +
              fl$lost_window_before_record_start + fl$eligible_cases)
  stopifnot(fl$eligible_cases == fl$matched_cases + fl$lost_not_enough_controls)

  # windows hold exactly 24 rows all before the reference hour
  w <- extract_all_windows(m)
  stopifnot(all(w[, .N, by = patient_id]$N == 24L))
  stopifnot(all(w$relative_hour >= -24L & w$relative_hour < 0L))
  stopifnot(all(w[is_case == 0L]$SepsisLabel == 0L))
  # with gap 6 the case window ends at the first positive label
  if (gap == 6L) stopifnot(all(w[is_case == 1L]$SepsisLabel == 0L))
}


# stricter rule controls stay 6 h after the reference hour
m6 <- match_windows(idx, "A", gap_hours = 6L, seed = 123, control_followup_hours = 6L)
j6 <- merge(m6, idx[, .(patient_id, n_hours)], by = "patient_id")
stopifnot(all(j6[is_case == 0L, n_hours >= reference_hour + 6L]))


# step 3 features used only by the older vital sign analyses
f <- summarise_windows(w)
stopifnot(nrow(f) == nrow(m))
stopifnot(all(f$HR_coverage >= 0 & f$HR_coverage <= 1))


# h1 run the real h1 script on demo matches made by step 2
source("scripts/02_windows.R", local = new.env())
h1 <- new.env()
source("scripts/H1_missingness.R", local = h1)
for (tag in c("A_gap0", "A_gap6")) {
  stopifnot(file.exists(septr_path("H1_missingness", paste0("H1_", tag, "_sample.csv"))))
}

# h1 missingness flag uses window rows only
# made up patient with one lab inside the window and others only outside it
template <- read_patient(idx$file[1])
fake <- template[rep(1, 40), ]
fake$hour <- NULL
for (col in c(SEPTR$h1$labs, SEPTR$h1$adjust_vitals)) fake[[col]] <- NA_real_
fake$SepsisLabel <- 0L
fake$HR <- 80
fake$HR[31] <- 1000           # hour 30 is the reference hour and must be ignored
fake$Lactate[31] <- 2         # measured at the reference hour so not in the window
fake$Lactate[5] <- 2          # measured at hour 4 before the window
fake$FiO2[7] <- 0.4           # measured at hour 6 which is the first window hour
fake$pH[30] <- 7.3            # measured at hour 29 which is the last window hour
fake_file <- file.path(tempdir(), "fake_patient.psv")
data.table::fwrite(fake, fake_file, sep = "|", na = "NaN")
row <- data.frame(file = fake_file, match_id = "x", is_case = 0L, age = 60, gender = 1,
                  reference_hour = 30L, window_start = 6L, window_end_exclusive = 30L)
r <- h1$read_one_window(row)
stopifnot(r$miss_Lactate == 1, r$miss_FiO2 == 0, r$miss_pH == 0, r$miss_Glucose == 1)
stopifnot(r$mean_HR == 80)

# h1 model on simulated matched sets
# lab a not measured raises the odds of being the case and lab b is an exact copy of lab a
set.seed(1)
sim <- data.frame(match_id = rep(1:300, each = 3), is_case = rep(c(1, 0, 0), 300))
sim$miss_a <- rbinom(900, 1, ifelse(sim$is_case == 1, 0.7, 0.3))
sim$miss_b <- sim$miss_a
sim$age <- rnorm(900)
small <- h1$fit_model("age", sim)
big <- h1$fit_model(c("age", "miss_a", "miss_b"), sim)
# odds ratio above 1 means not measured goes with sepsis
stopifnot(exp(coef(big)[["miss_a"]]) > 1)
# the copied lab gets no coefficient and adds no degree of freedom
stopifnot(is.na(coef(big)[["miss_b"]]), h1$likelihood_ratio_test(small, big, "x")$df == 1)

message("PASS: index, matching, 24 h windows, no future rows, features, H1 missingness")

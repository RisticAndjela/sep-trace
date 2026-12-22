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

# h2 run the real h2 script on demo matches
source("R/h2.R")
h2 <- new.env()
source("scripts/H2_timing.R", local = h2)

# h2 timing features use only hours before the reference hour
# same made up patient as above with reference hour 30 and window hours 6 to 29
row$gap_hours <- 6L
person <- h2_read_person(row)
stopifnot(all(unlist(person$lab_hours) < 30))
f2 <- h2_features(list(person), modifyList(SEPTR$h2, list(transform = "raw")))
# lactate at hour 30 is ignored and the last one before is hour 4
stopifnot(f2$miss_Lactate == 1, f2$count_Lactate == 0, f2$tslraw_Lactate == 26)
# fio2 at the first window hour and ph at the last window hour
stopifnot(f2$count_FiO2 == 1, f2$tslraw_FiO2 == 24, f2$trend_FiO2 == -1)
stopifnot(f2$count_pH == 1, f2$tslraw_pH == 1, f2$trend_pH == 1)
# never measured before the reference hour means reference hour plus one
stopifnot(f2$miss_Glucose == 1, f2$tslraw_Glucose == 31)
# blood draw summary uses hours with any lab
f3 <- h2_features(list(person), modifyList(SEPTR$h2, list(transform = "raw", summary_type = "draws")))
stopifnot(f3$sum_freq == 2, f3$sum_tsl == 1)
# lookback limited to the window gives lookback plus one when not seen in it
f4 <- h2_features(list(person), modifyList(SEPTR$h2, list(tsl_lookback_hours = 24)))
stopifnot(f4$tslraw_Lactate == 25, f4$tslraw_FiO2 == 24)
f5 <- h2_features(list(person), modifyList(SEPTR$h2, list(tsl_cap_hours = 20)))
stopifnot(f5$tslraw_Lactate == 20, f5$tslraw_Glucose == 20)
# binary frequency means measured at least min repeats times
f6 <- h2_features(list(person), modifyList(SEPTR$h2, list(frequency_type = "binary")))
stopifnot(f6$freq_FiO2 == 0)
# hr is recorded in all 24 window hours and map and resp never
stopifnot(person$base$vital_hours == 24)

# h2 nested test on simulated matched sets
# frequency raises the odds beyond the not measured flag so the lrt must find it
set.seed(2)
sim2 <- data.frame(match_id = rep(1:400, each = 3), is_case = rep(c(1, 0, 0), 400))
sim2$miss_a <- rbinom(1200, 1, 0.3)
sim2$freq_a <- ifelse(sim2$miss_a == 1, 0, rpois(1200, ifelse(sim2$is_case == 1, 4, 2)) + 1)
sim2$age <- rnorm(1200)
small2 <- h2_fit(c("age", "miss_a"), sim2)
big2 <- h2_fit(c("age", "miss_a", "freq_a"), sim2)
lrt2 <- h2_lrt(small2, big2, "x")
stopifnot(lrt2$df == 1, lrt2$p_value < 0.001, exp(coef(big2)[["freq_a"]]) > 1)


# h3 run the real h3 script on demo matches
source("R/h3.R")
h3 <- new.env()
source("scripts/H3_imputation.R", local = h3)

# h3 lab values use only hours before the reference hour
# same made up patient plus glucose at hours 10 20 25 inside the window and 30 at the reference
fake3 <- fake
fake3$Glucose[c(11, 21, 26)] <- c(100, 300, 150)
fake3$Glucose[31] <- 999
fake3_file <- file.path(tempdir(), "fake_patient_h3.psv")
data.table::fwrite(fake3, fake3_file, sep = "|", na = "NaN")
row3 <- row
row3$file <- fake3_file
person3 <- h3_read_person(row3)
stopifnot(all(person3$values$Glucose$hour < 30), !(999 %in% person3$values$Glucose$value))
v_last <- h3_features(list(person3), modifyList(SEPTR$h3, list(summary = "last")))
v_mean <- h3_features(list(person3), modifyList(SEPTR$h3, list(summary = "mean")))
v_worst <- h3_features(list(person3), modifyList(SEPTR$h3, list(summary = "worst")))
stopifnot(v_last$value_Glucose == 150, abs(v_mean$value_Glucose - 550 / 3) < 1e-9,
          v_worst$value_Glucose == 300)
# lactate is not in the window and locf finds the hour 4 value only with a long enough lookback
stopifnot(is.na(v_last$value_Lactate), v_last$earlier_Lactate == 2)
v_short <- h3_features(list(person3), modifyList(SEPTR$h3, list(locf_lookback_hours = 1)))
stopifnot(is.na(v_short$earlier_Lactate))
stopifnot(v_last$value_FiO2 == 0.4, v_last$value_pH == 7.3)

# h3 strategies on a small made up data set
toy <- data.frame(match_id = rep(1:4, each = 3), is_case = rep(c(1, 0, 0), 4),
                  value_pH = c(7.2, NA, 7.4, 7.3, 7.5, NA, NA, 7.4, 7.45, 7.1, 7.4, 7.35),
                  earlier_pH = c(NA, 7.38, NA, NA, NA, NA, 7.25, NA, NA, NA, NA, NA))
toy <- h3_scale(toy, "pH", SEPTR$h3)
z <- function(x) (x - mean(toy$value_pH, na.rm = TRUE)) / sd(toy$value_pH, na.rm = TRUE)
missing <- is.na(toy$value_pH)
cc <- h3_impute(toy, "pH", "complete_case")[[1]]$x_pH
stopifnot(identical(is.na(cc), missing))
med <- h3_impute(toy, "pH", "median")[[1]]$x_pH
stopifnot(all(abs(med[missing] - median(toy$z_pH, na.rm = TRUE)) < 1e-12))
med_controls <- h3_impute(toy, "pH", "median", modifyList(SEPTR$h3, list(median_from = "controls")))[[1]]$x_pH
stopifnot(all(abs(med_controls[missing] - median(toy$z_pH[toy$is_case == 0], na.rm = TRUE)) < 1e-12))
normal <- h3_impute(toy, "pH", "normal")[[1]]$x_pH
stopifnot(all(abs(normal[missing] - z(7.40)) < 1e-12))
# locf takes the earlier value and falls back to the normal value
locf <- h3_impute(toy, "pH", "locf")[[1]]$x_pH
stopifnot(abs(locf[2] - z(7.38)) < 1e-12, abs(locf[7] - z(7.25)) < 1e-12,
          abs(locf[6] - z(7.40)) < 1e-12)
# observed values are never changed
stopifnot(all(abs(med[!missing] - toy$z_pH[!missing]) < 1e-12))

# h3 rubin pooling of identical data sets gives the single data set estimate
set.seed(3)
sim3 <- data.frame(match_id = rep(1:300, each = 3), is_case = rep(c(1, 0, 0), 300))
sim3$x_a <- rnorm(900, ifelse(sim3$is_case == 1, 0.5, 0))
sim3$age <- rnorm(900)
single <- h3_fit_pooled(list(sim3), c("age", "x_a"), "x_a")
pooled <- h3_fit_pooled(list(sim3, sim3, sim3), c("age", "x_a"), "x_a")
stopifnot(abs(single$log_or - pooled$log_or) < 1e-12, abs(single$se - pooled$se) < 1e-12)
stopifnot(single$odds_ratio > 1, single$p_value < 0.001)
# multiple imputation fills every missing value and keeps observed ones
sim3$value_a <- ifelse(runif(900) < 0.3, NA, sim3$x_a)
sim3$earlier_a <- NA_real_
sim3$gender <- rbinom(900, 1, 0.5)
for (v in SEPTR$h3$adjust_vitals) sim3[[paste0("mean_", v)]] <- rnorm(900)
sim3 <- h3_scale(sim3, "a", modifyList(SEPTR$h3, list(log_labs = character(0),
                                                      normal_values = c(a = 0))))
mi3 <- h3_impute(sim3, "a", "multiple", modifyList(SEPTR$h3, list(mi_m = 3L, mi_maxit = 3L,
                                                                  mi_cores = 1L)))
stopifnot(length(mi3) == 3, !anyNA(mi3[[1]]$x_a),
          all(abs(mi3[[2]]$x_a[!is.na(sim3$z_a)] - sim3$z_a[!is.na(sim3$z_a)]) < 1e-12))

message("PASS: index, matching, 24 h windows, no future rows, features, H1 missingness, H2 timing, H3 imputation")

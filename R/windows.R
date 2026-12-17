# case control matching and 24 h windows
# controls never septic and aligned to the same icu hour as their case
# each patient used once
# hospital a non septic records last at most about 60 h so late onset cases stay unmatched

# true for cases that can get a full window before their reference hour
# label must go from 0 to 1 inside the record and onset minus gap must be at least one window
is_eligible_case <- function(z, gap_hours, window_hours) {
  z$case & z$observed_transition & z$onset_observed &
    !is.na(z$onset) & z$onset >= (window_hours + gap_hours)
}

match_windows <- function(index, hospital, gap_hours = 0L,
                          window_hours = SEPTR$window_hours,
                          controls_per_case = SEPTR$controls_per_case,
                          seed = SEPTR$seed,
                          control_followup_hours = 0L) {
  # reproducible seed per hospital and gap
  set.seed(seed + utf8ToInt(hospital)[1] + gap_hours)
  # local copy because inside data table brackets hospital means the column
  hosp_id <- hospital
  z <- index[index$hospital == hosp_id, ]
  # eligible cases with observed transition and a full window before reference
  pos <- z[is_eligible_case(z, gap_hours, window_hours), ]
  # candidate controls never septic and at least one window long
  neg <- z[!z$case & z$n_hours >= window_hours, ]
  if (!nrow(pos)) stop("No eligible cases in hospital ", hospital)
  if (!nrow(neg)) stop("No eligible controls in hospital ", hospital)

  # random case order so file order does not decide who gets controls
  pos <- pos[sample(seq_len(nrow(pos))), ]
  unused_control_ids <- neg$patient_id
  matches <- list()
  counter <- 0L
  missed_cases <- 0L

  for (i in seq_len(nrow(pos))) {
    case_row <- pos[i, ]
    reference <- as.integer(case_row$onset - gap_hours)
    # unused controls still in the icu at the reference hour plus follow up hours
    eligible <- neg[neg$patient_id %in% unused_control_ids &
                      neg$n_hours >= reference + control_followup_hours, ]
    if (nrow(eligible) < controls_per_case) {
      missed_cases <- missed_cases + 1L
      next
    }
    chosen <- eligible[sample(seq_len(nrow(eligible)), controls_per_case), ]
    unused_control_ids <- setdiff(unused_control_ids, chosen$patient_id)
    group <- data.table::rbindlist(list(case_row, chosen), fill = TRUE)
    # group shares match id and window
    group[, `:=`(
      is_case = as.integer(case),
      match_id = paste0(hosp_id, "_", case_row$patient_id, "_gap", gap_hours),
      reference_hour = reference,
      window_start = reference - window_hours,
      window_end_exclusive = reference,
      gap_hours = gap_hours
    )]
    counter <- counter + 1L
    matches[[counter]] <- group[, .(
      hospital, patient_id, file, age, gender, unit1, unit2,
      is_case, match_id, reference_hour, window_start,
      window_end_exclusive, gap_hours
    )]
  }
  message("Hospital ", hospital, ", gap=", gap_hours,
          ": eligible cases ", nrow(pos), ", matched ", counter,
          ", skipped (not enough controls): ", missed_cases)
  if (!length(matches)) stop("No matched groups for hospital ", hospital)
  result <- data.table::rbindlist(matches)
  stopifnot(all(result$window_start >= 0L))
  result
}

# one row that says how many cases were kept or lost at each matching step
case_flow <- function(index, hospital, gap_hours, matches,
                      window_hours = SEPTR$window_hours) {
  hosp_id <- hospital
  z <- index[index$hospital == hosp_id, ]
  cases <- z[z$case, ]
  eligible <- sum(is_eligible_case(z, gap_hours, window_hours))
  matched <- length(unique(matches$match_id))
  controls <- z[!z$case & z$n_hours >= window_hours, ]
  data.frame(
    hospital = hosp_id,
    gap_hours = gap_hours,
    cases_total = nrow(cases),
    lost_first_row_already_positive = sum(!cases$observed_transition),
    lost_onset_after_record_end = sum(cases$observed_transition & !cases$onset_observed),
    lost_window_before_record_start = sum(cases$observed_transition & cases$onset_observed &
                                                cases$onset < window_hours + gap_hours),
    eligible_cases = eligible,
    matched_cases = matched,
    lost_not_enough_controls = eligible - matched,
    candidate_controls = nrow(controls),
    controls_longest_hours = max(controls$n_hours),
    controls_99th_percentile_hours = unname(quantile(controls$n_hours, 0.99))
  )
}

# vital signs inside the window for one patient
extract_patient_window <- function(assignment, physiological_vars = SEPTR$physiological_vars) {
  stopifnot(nrow(assignment) == 1L)
  d <- read_patient(assignment$file)
  start <- assignment$window_start
  end <- assignment$window_end_exclusive
  w <- d[hour >= start & hour < end, ]
  if (nrow(w) != end - start) stop("Incomplete window: ", assignment$patient_id)
  missing_cols <- setdiff(physiological_vars, names(w))
  if (length(missing_cols)) stop("Missing columns: ", paste(missing_cols, collapse = ", "))
  w <- w[, c("hour", "SepsisLabel", physiological_vars), with = FALSE]
  # hour relative to reference from minus 24 to minus 1
  w[, `:=`(
    relative_hour = hour - end, hospital = assignment$hospital,
    patient_id = assignment$patient_id, match_id = assignment$match_id,
    is_case = assignment$is_case, gap_hours = assignment$gap_hours
  )]
  w[]
}

extract_all_windows <- function(assignments) {
  out <- vector("list", nrow(assignments))
  for (i in seq_len(nrow(assignments))) {
    out[[i]] <- extract_patient_window(assignments[i, ])
    if (i %% 1000L == 0L) message("Extracted ", i, "/", nrow(assignments))
  }
  data.table::rbindlist(out)
}

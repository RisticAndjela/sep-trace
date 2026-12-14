# Case-control windows. Main design: controls never have SepsisLabel=1.
# Alternative risk-set matching with future cases is NOT implemented here.
# In both groups, align by ICU hour and sample [reference - 24, reference).

match_windows <- function(index, hospital, gap_hours = 0L,
                          window_hours = SEPTR$window_hours,
                          controls_per_case = SEPTR$controls_per_case,
                          seed = SEPTR$seed) {
  set.seed(seed + utf8ToInt(hospital)[1] + gap_hours)
  # Local copy: inside data.table's [ ], `hospital` would resolve to the column
  # (always TRUE / the row's own value), not to this function argument.
  hosp_id <- hospital
  z <- index[index$hospital == hosp_id, ]
  pos <- z[z$case & z$observed_transition & z$onset_observed &
             !is.na(z$onset) & z$onset >= (window_hours + gap_hours), ]
  neg <- z[!z$case & z$n_hours >= window_hours, ]
  if (!nrow(pos)) stop("No eligible cases in hospital ", hospital)
  if (!nrow(neg)) stop("No eligible controls in hospital ", hospital)

  # Reproducible, one-use controls. Shuffling cases avoids ordering by filenames.
  pos <- pos[sample(seq_len(nrow(pos))), ]
  unused_control_ids <- neg$patient_id
  matches <- list()
  counter <- 0L
  missed_cases <- 0L

  for (i in seq_len(nrow(pos))) {
    case_row <- pos[i, ]
    reference <- as.integer(case_row$onset - gap_hours)
    eligible <- neg[neg$patient_id %in% unused_control_ids &
                      neg$n_hours >= reference, ]
    if (nrow(eligible) < controls_per_case) {
      missed_cases <- missed_cases + 1L
      next
    }
    chosen <- eligible[sample(seq_len(nrow(eligible)), controls_per_case), ]
    unused_control_ids <- setdiff(unused_control_ids, chosen$patient_id)
    group <- data.table::rbindlist(list(case_row, chosen), fill = TRUE)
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

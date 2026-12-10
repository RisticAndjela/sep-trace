# Patient-level summaries of each observation window.
# No interpolation/imputation at this stage; retain missingness coverage.

safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_sd <- function(x) if (sum(!is.na(x)) < 2L) NA_real_ else sd(x, na.rm = TRUE)

one_feature_set <- function(w, var, min_obs = SEPTR$min_observed_for_slope) {
  y <- w[[var]]
  n <- sum(!is.na(y))
  slope <- NA_real_
  if (n >= min_obs && length(unique(w$relative_hour[!is.na(y)])) >= 2L) {
    slope <- unname(coef(stats::lm(y ~ w$relative_hour))[2])
  }
  first <- y[w$relative_hour >= (-SEPTR$window_hours) &
               w$relative_hour < (-SEPTR$window_hours + 6L)]
  last <- y[w$relative_hour >= (-6L) & w$relative_hour < 0L]
  delta <- if (sum(!is.na(first)) >= SEPTR$min_observed_in_six_hours &&
               sum(!is.na(last)) >= SEPTR$min_observed_in_six_hours) {
    mean(last, na.rm = TRUE) - mean(first, na.rm = TRUE)
  } else NA_real_
  c(mean = safe_mean(y), sd = safe_sd(y), slope = slope,
    delta_last6_first6 = delta, coverage = n / length(y), n = n)
}

summarise_windows <- function(windows) {
  groups <- split(windows, windows$patient_id, drop = TRUE)
  summaries <- lapply(groups, function(w) {
    w <- data.table::as.data.table(w)
    out <- list(
      hospital = w$hospital[1], patient_id = w$patient_id[1],
      match_id = w$match_id[1], is_case = w$is_case[1],
      gap_hours = w$gap_hours[1]
    )
    for (v in SEPTR$physiological_vars) {
      vals <- one_feature_set(w, v)
      for (k in names(vals)) out[[paste(v, k, sep = "_")]] <- as.numeric(vals[[k]])
    }
    data.table::as.data.table(out)
  })
  data.table::rbindlist(summaries, fill = TRUE)
}

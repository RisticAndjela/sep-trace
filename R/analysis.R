# Shared statistical methods for H1-H5.
# This is an exploratory starter pipeline, not a validated clinical model.

# survival::clogit() evaluates strata() and coxph() by name, so the package
# must be attached; with only survival:: the H4 fits silently failed.
suppressPackageStartupMessages(library(survival))

write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(x, path)
  invisible(path)
}

run_h1 <- function(long, hospital, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  hosp_id <- hospital  # avoid data.table resolving `hospital` as the column
  z <- long[long$hospital == hosp_id & long$gap_hours == 0L, ]
  res <- list()
  for (v in SEPTR$core_vars) {
    d <- z[!is.na(z[[v]]), ]
    if (nrow(d) < 20L || length(unique(d$is_case)) < 2L) next
    # Random intercept handles within-patient dependence (starter model).
    form <- stats::as.formula(paste(v, "~ relative_hour * is_case + (1 | patient_id)"))
    fit <- tryCatch(lme4::lmer(form, data = d, REML = FALSE), error = function(e) NULL)
    if (is.null(fit)) next
    cf <- data.table::as.data.table(coef(summary(fit)), keep.rownames = "term")
    cf[, `:=`(variable = v, hospital = hospital, n_rows = nrow(d),
              n_patients = data.table::uniqueN(d$patient_id))]
    res[[v]] <- cf

    # Chart uses hourly medians to reduce influence of extreme observations.
    plot_df <- d[, .(median = median(get(v), na.rm = TRUE)),
                 by = .(relative_hour, is_case)]
    plot_df[, group := ifelse(is_case == 1L, "Sepsis", "Control")]
    plot <- ggplot2::ggplot(plot_df, ggplot2::aes(
      x = relative_hour, y = median, color = group)) +
      ggplot2::geom_line(linewidth = 0.9) +
      ggplot2::geom_point(size = 1) +
      ggplot2::labs(title = paste("H1 |", hospital, "|", v),
                    x = "Hours before reference", y = v, color = NULL) +
      ggplot2::theme_minimal()
    ggplot2::ggsave(file.path(out_dir, paste0("H1_", hospital, "_", v, ".png")),
                    plot = plot, width = 7.5, height = 4.5, dpi = 140)
  }
  result <- if (length(res)) data.table::rbindlist(res, fill = TRUE) else data.table::data.table()
  write_csv(result, file.path(out_dir, paste0("H1_", hospital, "_coefficients.csv")))
  result
}

run_h2 <- function(features, hospital, out_dir) {
  hosp_id <- hospital  # avoid data.table resolving `hospital` as the column
  z <- features[features$hospital == hosp_id & features$gap_hours == 0L, ]
  results <- list()
  counter <- 0L
  for (v in SEPTR$core_vars) {
    for (metric in c("slope", "sd", "delta_last6_first6")) {
      outcome <- paste(v, metric, sep = "_")
      # Matched difference = case metric - average of observed controls in its stratum.
      matched <- z[!is.na(z[[outcome]]), c("match_id", "is_case", outcome), with = FALSE]
      deltas <- matched[, {
        case_values <- get(outcome)[is_case == 1L]
        control_values <- get(outcome)[is_case == 0L]
        if (length(case_values) == 1L && length(control_values) >= 1L) {
          list(difference = case_values - mean(control_values))
        } else list(difference = NA_real_)
      }, by = match_id]
      deltas <- deltas[is.finite(difference)]
      if (nrow(deltas) < 3L) next
      test <- tryCatch(stats::t.test(deltas$difference, mu = 0),
                       error = function(e) NULL)
      if (is.null(test)) next
      counter <- counter + 1L
      results[[counter]] <- data.table::data.table(
        hospital = hospital, variable = v, metric = metric,
        n_matched_sets = nrow(deltas), mean_matched_difference = mean(deltas$difference),
        confidence_lower = unname(test$conf.int[1]),
        confidence_upper = unname(test$conf.int[2]),
        p_value = test$p.value
      )
    }
  }
  result <- if (length(results)) data.table::rbindlist(results, fill = TRUE) else data.table::data.table()
  write_csv(result, file.path(out_dir, paste0("H2_", hospital, "_matched_differences.csv")))
  result
}

fit_h3_on_A <- function(features, out_dir) {
  z <- features[features$hospital == "A" & features$is_case == 1L &
                  features$gap_hours == 0L, ]
  needed <- SEPTR$h3_features
  z <- z[stats::complete.cases(z[, ..needed]), ]
  if (nrow(z) < (SEPTR$clusters_k + 2L)) {
    warning("H3: not enough complete cases to fit clusters")
    return(NULL)
  }
  raw <- as.matrix(z[, ..needed])
  means <- colMeans(raw)
  sds <- apply(raw, 2, sd)
  if (any(!is.finite(sds) | sds == 0)) {
    warning("H3: one or more features have zero/invalid SD")
    return(NULL)
  }
  x <- scale(raw, center = means, scale = sds)
  set.seed(SEPTR$seed)
  model <- stats::kmeans(x, centers = SEPTR$clusters_k, nstart = 20L)
  assignments <- z[, .(hospital, patient_id, match_id)]
  assignments[, cluster := model$cluster]
  write_csv(assignments, file.path(out_dir, "H3_A_clusters.csv"))
  saved <- list(centers = model$centers, means = means, sds = sds, features = needed)
  saveRDS(saved, file.path(out_dir, "H3_A_reference_clusters.rds"))
  saved
}

assign_h3_to_B <- function(features, h3_model, out_dir) {
  if (is.null(h3_model)) return(invisible(NULL))
  z <- features[features$hospital == "B" & features$is_case == 1L &
                  features$gap_hours == 0L, ]
  needed <- h3_model$features
  z <- z[stats::complete.cases(z[, ..needed]), ]
  if (!nrow(z)) return(invisible(NULL))
  x <- sweep(as.matrix(z[, ..needed]), 2, h3_model$means, "-")
  x <- sweep(x, 2, h3_model$sds, "/")
  squared_dist <- vapply(seq_len(nrow(h3_model$centers)), function(k) {
    rowSums(sweep(x, 2, h3_model$centers[k, ], "-")^2)
  }, numeric(nrow(x)))
  if (is.null(dim(squared_dist))) squared_dist <- matrix(squared_dist, ncol = 1)
  z[, cluster := max.col(-squared_dist, ties.method = "first")]
  write_csv(z[, .(hospital, patient_id, cluster)],
            file.path(out_dir, "H3_B_assigned_to_A_clusters.csv"))
  invisible(z)
}

make_h4_data <- function(features, hospital, scaling = NULL) {
  hosp_id <- hospital  # avoid data.table resolving `hospital` as the column
  z <- data.table::copy(features[
    features$hospital == hosp_id & features$gap_hours == 0L, ])
  needed <- c("HR_slope", "MAP_slope", "Resp_slope")
  z <- z[stats::complete.cases(z[, ..needed]), ]
  if (!nrow(z)) return(NULL)
  if (is.null(scaling)) {
    scaling <- list(means = colMeans(z[, ..needed]),
                    sds = vapply(z[, ..needed], sd, numeric(1)))
  }
  if (any(!is.finite(scaling$sds) | scaling$sds == 0)) return(NULL)
  for (v in needed) {
    z[[paste0(v, "_z")]] <- (z[[v]] - scaling$means[v]) / scaling$sds[v]
  }
  # An incomplete matched stratum cannot contribute to conditional regression.
  counts <- z[, .(n_cases = sum(is_case == 1L),
                  n_controls = sum(is_case == 0L)), by = match_id]
  valid <- counts[n_cases == 1L & n_controls >= 1L, match_id]
  z <- z[match_id %in% valid, ]
  if (!nrow(z)) return(NULL)
  list(data = z, scaling = scaling)
}

run_h4 <- function(features, hospital, out_dir, scaling = NULL) {
  prep <- make_h4_data(features, hospital, scaling)
  if (is.null(prep) || data.table::uniqueN(prep$data$match_id) < 5L) {
    warning("H4: fewer than 5 complete matched groups in ", hospital)
    return(NULL)
  }
  d <- prep$data
  base <- tryCatch(survival::clogit(
    is_case ~ HR_slope_z + MAP_slope_z + Resp_slope_z + strata(match_id), data = d),
    error = function(e) NULL)
  inter <- tryCatch(survival::clogit(
    is_case ~ HR_slope_z * Resp_slope_z + MAP_slope_z + strata(match_id), data = d),
    error = function(e) NULL)
  if (is.null(base) || is.null(inter)) {
    warning("H4: conditional logistic regression failed in ", hospital)
    return(NULL)
  }
  ll_base <- as.numeric(logLik(base))
  ll_inter <- as.numeric(logLik(inter))
  chisq <- max(0, 2 * (ll_inter - ll_base))
  p <- stats::pchisq(chisq, df = 1L, lower.tail = FALSE)
  test <- data.table::data.table(
    hospital = hospital, matched_sets = data.table::uniqueN(d$match_id),
    n_rows = nrow(d), likelihood_ratio = chisq, df = 1L, p_value = p
  )
  write_csv(test, file.path(out_dir, paste0("H4_", hospital, "_interaction_test.csv")))
  cf <- data.table::as.data.table(coef(summary(inter)), keep.rownames = "term")
  cf[, hospital := hospital]
  write_csv(cf, file.path(out_dir, paste0("H4_", hospital, "_coefficients.csv")))
  list(test = test, coefficients = cf, scaling = prep$scaling)
}

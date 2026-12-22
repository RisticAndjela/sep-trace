# h3 helpers shared by H3_imputation and H3_robustness
# lab values use only hours before the reference hour
# needs R config R io R h2 for the model helpers and the survival mice and ggplot2 packages

# step 1 read one matched person
# keeps every lab value before the reference hour with its hour and the window vital means
h3_read_person <- function(match_row, settings = SEPTR$h3) {
  labs <- settings$labs
  patient <- read_patient(match_row$file)
  stopifnot(all(c(labs, settings$adjust_vitals) %in% names(patient)))
  reference <- match_row$reference_hour
  start <- match_row$window_start
  stopifnot(match_row$window_end_exclusive == reference)

  # nothing at or after the reference hour is kept
  before <- patient[patient$hour < reference, ]
  stopifnot(nrow(before) == reference, all(before$hour < reference))
  window <- before[before$hour >= start, ]
  stopifnot(nrow(window) == reference - start)

  base <- data.frame(
    match_id = match_row$match_id,
    is_case = match_row$is_case,
    age = match_row$age,
    gender = match_row$gender,
    reference_hour = reference,
    window_start = start,
    max_label = max(window$SepsisLabel)
  )
  for (vital in settings$adjust_vitals) {
    base[[paste0("mean_", vital)]] <- mean(window[[vital]], na.rm = TRUE)
  }
  # measured hours and values per lab over the stay before the reference hour
  values <- list()
  for (lab in labs) {
    measured <- !is.na(before[[lab]])
    values[[lab]] <- list(hour = before$hour[measured], value = before[[lab]][measured])
  }
  list(base = base, values = values)
}

# read every matched person and check labels
h3_read_people <- function(matches, settings = SEPTR$h3) {
  matches <- as.data.frame(matches)
  people <- list()
  for (i in seq_len(nrow(matches))) people[[i]] <- h3_read_person(matches[i, ], settings)
  labels <- sapply(people, function(p) p$base$max_label)
  is_case <- sapply(people, function(p) p$base$is_case)
  # controls never have a positive label and with a gap case windows have none either
  stopifnot(all(labels[is_case == 0] == 0))
  if (all(matches$gap_hours > 0)) stopifnot(all(labels[is_case == 1] == 0))
  people
}


# step 2 lab values

# log scale for skewed labs and identity for the rest
h3_transform <- function(x, lab, settings = SEPTR$h3) {
  if (lab %in% settings$log_labs) log(pmax(x, 0.01)) else x
}

# one number for a lab in the window last mean or worst and na when not measured
# worst is the value farthest from the normal value on the modelling scale
h3_window_value <- function(v, lab, start, settings = SEPTR$h3) {
  keep <- v$hour >= start
  if (!any(keep)) return(NA_real_)
  values <- v$value[keep]
  if (settings$summary == "mean") return(mean(values))
  if (settings$summary == "worst") {
    distance <- abs(h3_transform(values, lab, settings) -
                      h3_transform(settings$normal_values[[lab]], lab, settings))
    return(values[which.max(distance)])
  }
  values[which.max(v$hour[keep])]
}

# last value before the window start inside the locf lookback and na when there is none
h3_locf_value <- function(v, start, settings = SEPTR$h3) {
  keep <- v$hour < start & v$hour >= start - settings$locf_lookback_hours
  if (!any(keep)) return(NA_real_)
  v$value[keep][which.max(v$hour[keep])]
}

# one row per person with raw window value and locf value per lab
h3_features <- function(people, settings = SEPTR$h3) {
  rows <- list()
  for (i in seq_along(people)) {
    p <- people[[i]]
    row <- p$base
    row$max_label <- NULL
    for (lab in settings$labs) {
      v <- p$values[[lab]]
      stopifnot(all(v$hour < row$reference_hour))
      row[[paste0("value_", lab)]] <- h3_window_value(v, lab, row$window_start, settings)
      row[[paste0("earlier_", lab)]] <- h3_locf_value(v, row$window_start, settings)
    }
    rows[[i]] <- row
  }
  as.data.frame(data.table::rbindlist(rows))
}

# step 3 same cleaning as h1 then z scores for covariates
h3_clean <- function(data, settings = SEPTR$h3) {
  covariates <- c("age", "gender", paste0("mean_", settings$adjust_vitals))
  data <- data[complete.cases(data[, covariates]), ]
  cases_per_group <- tapply(data$is_case, data$match_id, sum)
  people_per_group <- tapply(data$is_case, data$match_id, length)
  good_groups <- names(cases_per_group)[cases_per_group == 1 & people_per_group >= 2]
  data <- data[data$match_id %in% good_groups, ]
  for (column in c("age", paste0("mean_", settings$adjust_vitals))) {
    data[[column]] <- as.numeric(scale(data[[column]]))
  }
  data
}

# labs with enough measured windows to be modelled
h3_used_labs <- function(data, settings = SEPTR$h3) {
  share <- sapply(settings$labs, function(lab) mean(is.na(data[[paste0("value_", lab)]])))
  settings$labs[share <= settings$max_prop_missing & share < 1]
}

# z score of a lab on the modelling scale using mean and sd of the measured windows only
# the same scale is used for every strategy so odds ratios are comparable
h3_scale <- function(data, labs, settings = SEPTR$h3) {
  scales <- list()
  for (lab in labs) {
    observed <- h3_transform(data[[paste0("value_", lab)]], lab, settings)
    centre <- mean(observed, na.rm = TRUE)
    spread <- sd(observed, na.rm = TRUE)
    stopifnot(is.finite(spread), spread > 0)
    scales[[lab]] <- c(centre = centre, spread = spread)
    standardise <- function(x) (h3_transform(x, lab, settings) - centre) / spread
    data[[paste0("z_", lab)]] <- standardise(data[[paste0("value_", lab)]])
    data[[paste0("zearlier_", lab)]] <- standardise(data[[paste0("earlier_", lab)]])
    data[[paste0("znormal_", lab)]] <- standardise(settings$normal_values[[lab]])
    data[[paste0("miss_", lab)]] <- as.integer(is.na(data[[paste0("value_", lab)]]))
  }
  attr(data, "scales") <- scales
  data
}


# step 4 missing data strategies
# each returns a list of data sets with column x_lab filled in
# a single imputation gives one data set and multiple imputation gives m
h3_impute <- function(data, labs, strategy, settings = SEPTR$h3) {
  if (strategy == "multiple") return(h3_multiple(data, labs, settings))
  out <- data
  for (lab in labs) {
    z <- data[[paste0("z_", lab)]]
    missing <- is.na(z)
    if (strategy %in% c("median", "median_indicator")) {
      # median from all windows or from controls only and never from cases
      pool <- if (settings$median_from == "controls") z[data$is_case == 0] else z
      z[missing] <- median(pool, na.rm = TRUE)
    } else if (strategy == "locf") {
      # last earlier value in the stay and the normal value when there is none
      earlier <- data[[paste0("zearlier_", lab)]]
      z[missing] <- ifelse(is.na(earlier[missing]), data[[paste0("znormal_", lab)]][missing],
                           earlier[missing])
    } else if (strategy == "normal") {
      z[missing] <- data[[paste0("znormal_", lab)]][missing]
    } else if (strategy != "complete_case") {
      stop("unknown strategy ", strategy)
    }
    out[[paste0("x_", lab)]] <- z
  }
  list(out)
}

# multiple imputation by chained equations with predictive mean matching
# imputation model holds all modelled labs covariates and is_case when mi_with_outcome is true
h3_multiple <- function(data, labs, settings = SEPTR$h3) {
  lab_columns <- paste0("z_", labs)
  predictors <- c(lab_columns, "age", "gender", paste0("mean_", settings$adjust_vitals))
  if (isTRUE(settings$mi_with_outcome)) predictors <- c(predictors, "is_case")
  input <- data[, predictors]
  method <- ifelse(colSums(is.na(input)) > 0, "pmm", "")
  # one chain per imputation with seed mi_seed plus k so the result does not depend on the cores
  one_chain <- function(k, input, method, maxit, seed) {
    imputed <- mice::mice(input, m = 1, maxit = maxit, method = method, seed = seed + k,
                          printFlag = FALSE)
    mice::complete(imputed, 1)
  }
  chains <- seq_len(settings$mi_m)
  cores <- min(settings$mi_cores, settings$mi_m)
  if (cores > 1) {
    cluster <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cluster))
    completed_sets <- parallel::parLapply(cluster, chains, one_chain, input, method,
                                          settings$mi_maxit, settings$mi_seed)
  } else {
    completed_sets <- lapply(chains, one_chain, input, method, settings$mi_maxit, settings$mi_seed)
  }
  out <- list()
  for (k in chains) {
    completed <- completed_sets[[k]]
    stopifnot(!anyNA(completed[, lab_columns]))
    one <- data
    for (lab in labs) one[[paste0("x_", lab)]] <- completed[[paste0("z_", lab)]]
    out[[k]] <- one
  }
  out
}


# step 5 models

# fit one clogit per data set and pool with rubins rules
# with one data set this is the usual wald estimate
h3_fit_pooled <- function(datasets, terms, keep, settings = SEPTR$h3) {
  estimates <- c()
  variances <- c()
  notes <- c()
  rows_used <- NA
  for (k in seq_along(datasets)) {
    d <- datasets[[k]]
    d <- d[complete.cases(d[, terms]), ]
    fit <- h2_fit_safely(terms, d)
    notes <- c(notes, fit$notes)
    # coef and vcov are used because summary also computes the slow concordance
    estimate <- coef(fit$model)[keep]
    covariance <- vcov(fit$model)
    variance <- covariance[cbind(match(keep, rownames(covariance)), match(keep, colnames(covariance)))]
    estimates <- rbind(estimates, estimate)
    variances <- rbind(variances, variance)
    if (k == 1) {
      rows_used <- nrow(d)
      # sets that still hold the case and at least one control
      sets_used <- sum(tapply(d$is_case, d$match_id, function(y) any(y == 1) & any(y == 0)))
    }
  }
  m <- nrow(estimates)
  q_bar <- colMeans(estimates)
  u_bar <- colMeans(variances)
  if (m > 1) {
    b <- apply(estimates, 2, var)
    total <- u_bar + (1 + 1 / m) * b
    # degrees of freedom from rubin 1987
    df <- (m - 1) * (1 + u_bar / ((1 + 1 / m) * b))^2
    crit <- qt(1 - (1 - settings$conf_level) / 2, df)
    p <- 2 * pt(-abs(q_bar / sqrt(total)), df)
  } else {
    total <- u_bar
    crit <- qnorm(1 - (1 - settings$conf_level) / 2)
    p <- 2 * pnorm(-abs(q_bar / sqrt(total)))
  }
  se <- sqrt(total)
  data.frame(term = keep, log_or = q_bar, se = se, odds_ratio = exp(q_bar),
             lower = exp(q_bar - crit * se), upper = exp(q_bar + crit * se), p_value = p,
             rows = rows_used, sets = sets_used,
             notes = paste(unique(notes[nchar(notes) > 0]), collapse = " | "))
}

# all h3 estimates for one cleaned data set
h3_analyse <- function(data, settings = SEPTR$h3) {
  labs <- h3_used_labs(data, settings)
  data <- h3_scale(data, labs, settings)
  baseline <- c("age", "gender", paste0("mean_", settings$adjust_vitals))
  per_lab <- list()
  joint <- list()
  for (strategy in settings$strategies) {
    datasets <- h3_impute(data, labs, strategy, settings)
    # one model per lab baseline plus the lab value
    for (lab in labs) {
      terms <- c(baseline, paste0("x_", lab))
      if (strategy == "median_indicator") terms <- c(terms, paste0("miss_", lab))
      row <- h3_fit_pooled(datasets, terms, paste0("x_", lab), settings)
      row$lab <- lab
      row$strategy <- strategy
      row$missing_share <- mean(data[[paste0("miss_", lab)]])
      per_lab[[length(per_lab) + 1]] <- row
    }
    # all modelled labs together
    terms <- c(baseline, paste0("x_", labs))
    if (strategy == "median_indicator") terms <- c(terms, paste0("miss_", labs))
    rows_complete <- sum(complete.cases(datasets[[1]][, terms]))
    if (rows_complete >= 10 * length(terms)) {
      j <- tryCatch(h3_fit_pooled(datasets, terms, paste0("x_", labs), settings),
                    error = function(e) NULL)
      if (!is.null(j)) {
        j$lab <- labs
        j$strategy <- strategy
        joint[[length(joint) + 1]] <- j
      }
    } else {
      message("joint model skipped for ", strategy, ": only ", rows_complete, " complete rows")
    }
  }
  per_lab <- do.call(rbind, per_lab)
  # bh across labs inside each strategy
  per_lab$q_value <- NA_real_
  for (strategy in settings$strategies) {
    rows <- per_lab$strategy == strategy
    per_lab$q_value[rows] <- p.adjust(per_lab$p_value[rows], method = settings$p_adjust_method)
  }
  per_lab$significant <- per_lab$q_value < settings$alpha
  joint <- if (length(joint)) do.call(rbind, joint) else NULL
  if (!is.null(joint)) {
    joint$q_value <- NA_real_
    for (strategy in unique(joint$strategy)) {
      rows <- joint$strategy == strategy
      joint$q_value[rows] <- p.adjust(joint$p_value[rows], method = settings$p_adjust_method)
    }
    joint$significant <- joint$q_value < settings$alpha
  }
  list(per_lab = per_lab, joint = joint, agreement = h3_agreement(per_lab, settings),
       labs = labs, scales = attr(data, "scales"))
}

# step 6 agreement between strategies per lab
# sign is the direction of a significant odds ratio and none when not significant
h3_agreement <- function(per_lab, settings = SEPTR$h3) {
  rows <- list()
  for (lab in unique(per_lab$lab)) {
    d <- per_lab[per_lab$lab == lab, ]
    reference <- d[d$strategy == settings$reference_strategy, ]
    direction <- ifelse(d$significant, ifelse(d$odds_ratio > 1, "up", "down"), "none")
    ratio_to_reference <- exp(abs(d$log_or - reference$log_or))
    rows[[lab]] <- data.frame(
      lab = lab,
      missing_share = d$missing_share[1],
      reference_or = reference$odds_ratio,
      reference_significant = reference$significant,
      strategies = nrow(d),
      strategies_significant = sum(d$significant),
      significance_changes = length(unique(d$significant)) > 1,
      point_sign_changes = length(unique(sign(d$log_or))) > 1,
      significant_opposite_signs = all(c("up", "down") %in% direction),
      min_or = min(d$odds_ratio),
      max_or = max(d$odds_ratio),
      max_or_ratio = exp(max(d$log_or) - min(d$log_or)),
      max_ratio_to_reference = max(ratio_to_reference),
      most_different_strategy = d$strategy[which.max(ratio_to_reference)],
      material_shifts = sum(ratio_to_reference > settings$material_ratio),
      significant_in = paste(d$strategy[d$significant], collapse = " ")
    )
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(-out$max_or_ratio), ]
}

# one row summary of the agreement table
h3_agreement_summary <- function(agreement) {
  data.frame(
    labs_modelled = nrow(agreement),
    labs_significance_changes = sum(agreement$significance_changes),
    labs_point_sign_changes = sum(agreement$point_sign_changes),
    labs_significant_opposite_signs = sum(agreement$significant_opposite_signs),
    labs_with_material_shift = sum(agreement$material_shifts > 0),
    labs_significant_in_all = sum(agreement$strategies_significant == agreement$strategies),
    labs_significant_in_none = sum(agreement$strategies_significant == 0),
    max_or_ratio = max(agreement$max_or_ratio),
    max_or_ratio_lab = agreement$lab[which.max(agreement$max_or_ratio)],
    median_max_or_ratio = median(agreement$max_or_ratio)
  )
}


# step 7 plots

h3_strategy_labels <- c(complete_case = "Complete case", median = "Median",
                        median_indicator = "Median + indicator", locf = "LOCF",
                        normal = "Normal value", multiple = "Multiple imputation")
h3_strategy_colours <- c("Complete case" = "#1b9e77", "Median" = "#d95f02",
                         "Median + indicator" = "#7570b3", "LOCF" = "#e7298a",
                         "Normal value" = "#66a61e", "Multiple imputation" = "#222222")

# forest plot with strategies side by side and filled points when significant after bh
h3_plot_forest <- function(per_lab, title, settings = SEPTR$h3) {
  d <- per_lab
  d$strategy <- factor(h3_strategy_labels[d$strategy], levels = rev(h3_strategy_labels))
  reference <- d[d$strategy == h3_strategy_labels[[settings$reference_strategy]], ]
  d$lab <- factor(d$lab, levels = reference$lab[order(reference$odds_ratio)])
  d$significance <- ifelse(d$significant, paste("q <", settings$alpha), "not significant")
  # group by strategy so points and intervals are dodged the same way
  ggplot2::ggplot(d, ggplot2::aes(x = odds_ratio, y = lab, colour = strategy, group = strategy)) +
    ggplot2::geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper), width = 0,
                           position = ggplot2::position_dodge(width = 0.75)) +
    ggplot2::geom_point(ggplot2::aes(shape = significance),
                        position = ggplot2::position_dodge(width = 0.75), size = 1.8) +
    ggplot2::scale_shape_manual(values = stats::setNames(c(16, 1), c(paste("q <", settings$alpha),
                                                                     "not significant"))) +
    ggplot2::scale_colour_manual(values = h3_strategy_colours,
                                 breaks = rev(names(h3_strategy_colours))) +
    ggplot2::scale_x_log10() +
    ggplot2::labs(title = title, x = "Odds ratio per 1 SD of the lab value (log scale)",
                  y = NULL, colour = NULL, shape = NULL,
                  caption = "Each lab model: age, sex, mean vital signs and the lab value; filled = significant after BH") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(legend.position = "right")
}

# tile of log odds ratio per lab and strategy with a star when significant
h3_plot_heatmap <- function(per_lab, title, settings = SEPTR$h3) {
  d <- per_lab
  reference <- d[d$strategy == settings$reference_strategy, ]
  d$lab <- factor(d$lab, levels = reference$lab[order(reference$odds_ratio)])
  d$strategy <- factor(h3_strategy_labels[d$strategy], levels = h3_strategy_labels)
  d$label <- paste0(sprintf("%.2f", d$odds_ratio), ifelse(d$significant, "*", ""))
  # colour scale stops at log or 1 so one unstable estimate does not wash out the rest
  limit <- min(max(abs(d$log_or), na.rm = TRUE), 1)
  ggplot2::ggplot(d, ggplot2::aes(x = strategy, y = lab, fill = log_or)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = label), size = 2.8) +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                                  limits = c(-limit, limit), oob = scales::squish,
                                  name = "log OR") +
    ggplot2::labs(title = title, subtitle = "Number is OR per 1 SD; * = significant after BH",
                  x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}

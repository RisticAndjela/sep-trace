# h2 helpers shared by H2_timing and H2_robustness
# timing features use only hours before the reference hour
# needs R config R io and the survival and ggplot2 packages

# step 1 read one matched person
# keeps the hours with a value for every lab before the reference hour and window summaries
h2_read_person <- function(match_row, settings = SEPTR$h2) {
  labs <- settings$labs
  patient <- read_patient(match_row$file)
  # every lab and vital must be a real column or it would look not measured
  stopifnot(all(c(labs, settings$adjust_vitals, settings$monitoring_vitals) %in% names(patient)))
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
  # hours with each monitoring vital recorded summed over the vitals
  base$vital_hours <- sum(sapply(settings$monitoring_vitals,
                                 function(v) sum(!is.na(window[[v]]))))

  # hours with a value per lab over the whole stay before the reference hour
  lab_hours <- list()
  for (lab in labs) lab_hours[[lab]] <- before$hour[!is.na(before[[lab]])]
  # hours with any lab value which are treated as one blood draw
  lab_hours[["any_lab"]] <- sort(unique(unlist(lab_hours[labs])))
  list(base = base, lab_hours = lab_hours)
}

# read every matched person and check labels
h2_read_people <- function(matches, settings = SEPTR$h2) {
  matches <- as.data.frame(matches)
  people <- list()
  for (i in seq_len(nrow(matches))) people[[i]] <- h2_read_person(matches[i, ], settings)
  labels <- sapply(people, function(p) p$base$max_label)
  is_case <- sapply(people, function(p) p$base$is_case)
  # controls never have a positive label and with a gap case windows have none either
  stopifnot(all(labels[is_case == 0] == 0))
  if (all(matches$gap_hours > 0)) stopifnot(all(labels[is_case == 1] == 0))
  people
}


# step 2 timing features for one lab
# hours is the vector of hours with a value and all of them are before the reference hour
lab_timing <- function(hours, reference, start, settings) {
  stopifnot(all(hours < reference))
  in_window <- hours[hours >= start]
  count <- length(in_window)
  # time since last measurement inside the lookback
  lookback_start <- max(0, reference - settings$tsl_lookback_hours)
  seen <- hours[hours >= lookback_start]
  # never seen means one hour more than the lookback reaches
  tsl <- if (length(seen)) reference - max(seen) else min(reference, settings$tsl_lookback_hours) + 1
  tsl <- min(tsl, settings$tsl_cap_hours)
  # trend is measured hours in the last hours of the window minus the first hours
  trend <- sum(in_window >= reference - settings$trend_hours) -
    sum(in_window < start + settings$trend_hours)
  c(count = count, tsl = tsl, trend = trend)
}

# transform used for counts and time since last
h2_transform <- function(x, settings) {
  if (settings$transform == "log1p") log1p(x) else x
}

# step 3 one row per person with h1 flags and h2 timing features
h2_features <- function(people, settings = SEPTR$h2) {
  labs <- settings$labs
  rows <- list()
  for (i in seq_along(people)) {
    p <- people[[i]]
    row <- p$base
    row$max_label <- NULL
    reference <- row$reference_hour
    start <- row$window_start
    counts <- c()
    tsls <- c()
    trends <- c()
    for (lab in labs) {
      timing <- lab_timing(p$lab_hours[[lab]], reference, start, settings)
      counts[lab] <- timing[["count"]]
      tsls[lab] <- timing[["tsl"]]
      trends[lab] <- timing[["trend"]]
      row[[paste0("miss_", lab)]] <- as.integer(timing[["count"]] == 0)
      row[[paste0("freq_", lab)]] <- if (settings$frequency_type == "binary") {
        as.integer(timing[["count"]] >= settings$min_repeats)
      } else {
        h2_transform(timing[["count"]], settings)
      }
      row[[paste0("tsl_", lab)]] <- h2_transform(timing[["tsl"]], settings)
      row[[paste0("trend_", lab)]] <- timing[["trend"]]
      row[[paste0("count_", lab)]] <- timing[["count"]]
      row[[paste0("tslraw_", lab)]] <- timing[["tsl"]]
    }
    # h1 score labs not measured per score step
    row$labs_not_measured <- sum(counts == 0) / SEPTR$h1$score_per_n_labs
    # summaries over all labs
    if (settings$summary_type == "draws") {
      timing <- lab_timing(p$lab_hours[["any_lab"]], reference, start, settings)
      total <- timing[["count"]]
      row$sum_tsl <- h2_transform(timing[["tsl"]], settings)
      row$sum_trend <- timing[["trend"]]
    } else {
      total <- sum(counts)
      row$sum_tsl <- mean(h2_transform(tsls, settings))
      row$sum_trend <- sum(trends)
    }
    row$sum_freq <- if (settings$frequency_type == "binary") {
      sum(counts >= settings$min_repeats)
    } else {
      h2_transform(total, settings)
    }
    rows[[i]] <- row
  }
  do.call(rbind, rows)
}

# baseline covariates for h2
h2_baseline_terms <- function(settings = SEPTR$h2) {
  terms <- c("age", "gender", paste0("mean_", settings$adjust_vitals))
  if (isTRUE(settings$adjust_monitoring)) terms <- c(terms, "vital_hours")
  terms
}

# step 4 same cleaning as h1 then z scores so odds ratios are per one sd
h2_clean <- function(data, settings = SEPTR$h2) {
  covariates <- c("age", "gender", paste0("mean_", settings$adjust_vitals), "vital_hours")
  data <- data[complete.cases(data[, covariates]), ]
  cases_per_group <- tapply(data$is_case, data$match_id, sum)
  people_per_group <- tapply(data$is_case, data$match_id, length)
  good_groups <- names(cases_per_group)[cases_per_group == 1 & people_per_group >= 2]
  data <- data[data$match_id %in% good_groups, ]
  continuous <- c("age", paste0("mean_", settings$adjust_vitals), "vital_hours",
                  "sum_freq", "sum_tsl", "sum_trend", paste0("tsl_", settings$labs),
                  paste0("trend_", settings$labs))
  if (settings$frequency_type != "binary") continuous <- c(continuous, paste0("freq_", settings$labs))
  for (column in continuous) {
    s <- sd(data[[column]])
    # a column with no spread is kept as zero and later dropped as aliased
    data[[column]] <- if (is.na(s) || s == 0) 0 else as.numeric(scale(data[[column]]))
  }
  data
}


# small model helpers same as h1

# conditional logistic regression is_case on the given terms within matched groups
h2_fit <- function(terms, data) {
  formula <- as.formula(paste("is_case ~", paste(terms, collapse = " + "), "+ strata(match_id)"))
  survival::clogit(formula, data = data)
}

# likelihood ratio test with df counted from coefficients that are not aliased
h2_lrt <- function(small, big, name) {
  chi_square <- 2 * (as.numeric(logLik(big)) - as.numeric(logLik(small)))
  df <- sum(!is.na(coef(big))) - sum(!is.na(coef(small)))
  data.frame(test = name, chi_square = chi_square, df = df,
             p_value = if (df > 0) pchisq(chi_square, df, lower.tail = FALSE) else NA_real_)
}

# odds ratio interval and p for one term of a fitted model
h2_term <- function(model, term, settings = SEPTR$h2) {
  if (!(term %in% names(coef(model))) || is.na(coef(model)[[term]])) {
    return(c(odds_ratio = NA, lower = NA, upper = NA, p_value = NA))
  }
  z <- qnorm(1 - (1 - settings$conf_level) / 2)
  table <- summary(model)$coefficients
  estimate <- table[term, "coef"]
  se <- table[term, "se(coef)"]
  c(odds_ratio = exp(estimate), lower = exp(estimate - z * se), upper = exp(estimate + z * se),
    p_value = table[term, "Pr(>|z|)"])
}

# fit and keep warnings such as no convergence instead of stopping
h2_fit_safely <- function(terms, data) {
  notes <- c()
  model <- withCallingHandlers(h2_fit(terms, data), warning = function(w) {
    notes <<- c(notes, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(model = model, notes = paste(unique(notes), collapse = " | "))
}


# step 5 all h2 tests for one cleaned data set
h2_analyse <- function(data, settings = SEPTR$h2) {
  labs <- settings$labs
  share_missing <- sapply(labs, function(lab) mean(data[[paste0("miss_", lab)]]))
  used_labs <- labs[share_missing >= settings$min_prop_missing &
                      share_missing <= settings$max_prop_missing]
  baseline_terms <- h2_baseline_terms(settings)
  h1_terms <- if (settings$model_a == "score") "labs_not_measured" else paste0("miss_", used_labs)
  temporal_terms <- c("sum_freq", "sum_tsl")

  # primary nested test model b against model a
  fits <- list(
    baseline = h2_fit_safely(baseline_terms, data),
    model_a = h2_fit_safely(c(baseline_terms, h1_terms), data),
    model_b = h2_fit_safely(c(baseline_terms, h1_terms, temporal_terms), data),
    # secondary tests
    model_c = h2_fit_safely(c(baseline_terms, h1_terms, temporal_terms, "sum_trend"), data),
    temporal_only = h2_fit_safely(c(baseline_terms, temporal_terms), data),
    joint = h2_fit_safely(c(baseline_terms, paste0("miss_", used_labs),
                            paste0("freq_", used_labs), paste0("tsl_", used_labs)), data),
    model_a_indicators = h2_fit_safely(c(baseline_terms, paste0("miss_", used_labs)), data)
  )
  baseline <- fits$baseline$model
  model_a <- fits$model_a$model
  model_b <- fits$model_b$model
  model_c <- fits$model_c$model
  temporal_only <- fits$temporal_only$model

  tests <- rbind(
    h2_lrt(model_a, model_b, "primary: frequency and time since last beyond h1"),
    h2_lrt(model_b, model_c, "trend beyond model b"),
    h2_lrt(baseline, model_a, "h1 information beyond baseline"),
    h2_lrt(baseline, temporal_only, "frequency and time since last beyond baseline without h1"),
    h2_lrt(fits$model_a_indicators$model, fits$joint$model,
           "all per lab frequency and time since last beyond h1 indicators")
  )
  # warnings such as beta may be infinite for the bigger model of each test
  tests$notes <- c(fits$model_b$notes, fits$model_c$notes, fits$model_a$notes,
                   fits$temporal_only$notes, fits$joint$notes)

  # odds ratios per sd of the summaries in model b and c
  summaries <- rbind(
    data.frame(model = "B", term = "sum_freq", t(h2_term(model_b, "sum_freq", settings))),
    data.frame(model = "B", term = "sum_tsl", t(h2_term(model_b, "sum_tsl", settings))),
    data.frame(model = "C", term = "sum_trend", t(h2_term(model_c, "sum_trend", settings))),
    data.frame(model = "temporal only", term = "sum_freq",
               t(h2_term(temporal_only, "sum_freq", settings))),
    data.frame(model = "temporal only", term = "sum_tsl",
               t(h2_term(temporal_only, "sum_tsl", settings)))
  )

  # per lab models baseline plus not measured flag plus frequency and time since last
  rows <- list()
  for (lab in used_labs) {
    miss <- paste0("miss_", lab)
    freq <- paste0("freq_", lab)
    tsl <- paste0("tsl_", lab)
    small <- h2_fit_safely(c(baseline_terms, miss), data)$model
    big <- h2_fit_safely(c(baseline_terms, miss, freq, tsl), data)
    lrt <- h2_lrt(small, big$model, lab)
    f <- h2_term(big$model, freq, settings)
    t <- h2_term(big$model, tsl, settings)
    m <- h2_term(big$model, miss, settings)
    rows[[lab]] <- data.frame(
      lab = lab,
      not_measured_share = mean(data[[miss]]),
      measured_hours_cases = mean(data[[paste0("count_", lab)]][data$is_case == 1]),
      measured_hours_controls = mean(data[[paste0("count_", lab)]][data$is_case == 0]),
      tsl_hours_median_cases = median(data[[paste0("tslraw_", lab)]][data$is_case == 1]),
      tsl_hours_median_controls = median(data[[paste0("tslraw_", lab)]][data$is_case == 0]),
      lrt_chi_square = lrt$chi_square, lrt_df = lrt$df, lrt_p = lrt$p_value,
      freq_or = f[["odds_ratio"]], freq_lower = f[["lower"]], freq_upper = f[["upper"]],
      freq_p = f[["p_value"]],
      tsl_or = t[["odds_ratio"]], tsl_lower = t[["lower"]], tsl_upper = t[["upper"]],
      tsl_p = t[["p_value"]],
      miss_or = m[["odds_ratio"]], miss_p = m[["p_value"]],
      notes = big$notes
    )
  }
  per_lab <- do.call(rbind, rows)
  # bh across labs separately for the lrt frequency and time since last
  per_lab$lrt_q <- p.adjust(per_lab$lrt_p, method = settings$p_adjust_method)
  per_lab$freq_q <- p.adjust(per_lab$freq_p, method = settings$p_adjust_method)
  per_lab$tsl_q <- p.adjust(per_lab$tsl_p, method = settings$p_adjust_method)
  per_lab <- per_lab[order(per_lab$lrt_p), ]
  rownames(per_lab) <- NULL

  sample_size <- data.frame(
    groups = length(unique(data$match_id)),
    cases = sum(data$is_case == 1),
    controls = sum(data$is_case == 0),
    labs_tested = length(used_labs),
    h1_terms_aliased = paste(sub("miss_", "", h1_terms[is.na(coef(model_a)[h1_terms])]),
                             collapse = " ")
  )
  list(tests = tests, summaries = summaries, per_lab = per_lab, sample = sample_size,
       used_labs = used_labs)
}


# step 6 plots

# odds ratio per sd for one timing feature per lab and red when q is below alpha
h2_plot_forest <- function(per_lab, feature, title, settings = SEPTR$h2) {
  d <- data.frame(lab = per_lab$lab, odds_ratio = per_lab[[paste0(feature, "_or")]],
                  lower = per_lab[[paste0(feature, "_lower")]],
                  upper = per_lab[[paste0(feature, "_upper")]],
                  q = per_lab[[paste0(feature, "_q")]])
  d <- d[!is.na(d$odds_ratio), ]
  d$lab <- factor(d$lab, levels = d$lab[order(d$odds_ratio)])
  d$significant <- ifelse(d$q < settings$alpha, "significant", "not significant")
  x_label <- if (feature == "freq") {
    if (settings$frequency_type == "binary") {
      paste0("Odds ratio for measured at least ", settings$min_repeats, " times (log scale)")
    } else "Odds ratio per 1 SD more hours with a measurement (log scale)"
  } else "Odds ratio per 1 SD longer time since last measurement (log scale)"
  ggplot2::ggplot(d, ggplot2::aes(x = odds_ratio, y = lab, colour = significant)) +
    ggplot2::geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper), width = 0) +
    ggplot2::geom_point() +
    ggplot2::scale_x_log10() +
    ggplot2::scale_colour_manual(values = c("significant" = "#b2182b",
                                            "not significant" = "grey40")) +
    ggplot2::labs(title = title, x = x_label, y = NULL,
                  colour = paste("q <", settings$alpha),
                  caption = "Each lab model: age, sex, mean vitals, vital charting hours, not measured flag, frequency, time since last") +
    ggplot2::theme_minimal(base_size = 11)
}

# mean hours with a measurement in cases and controls
h2_plot_frequency <- function(per_lab, title) {
  order <- per_lab$lab[order(per_lab$measured_hours_controls)]
  long <- rbind(
    data.frame(lab = per_lab$lab, group = "Sepsis (case)", hours = per_lab$measured_hours_cases),
    data.frame(lab = per_lab$lab, group = "No sepsis (control)",
               hours = per_lab$measured_hours_controls)
  )
  long$lab <- factor(long$lab, levels = order)
  ggplot2::ggplot(long, ggplot2::aes(x = hours, y = lab)) +
    ggplot2::geom_line(ggplot2::aes(group = lab), colour = "grey70") +
    ggplot2::geom_point(ggplot2::aes(colour = group), size = 2) +
    ggplot2::scale_colour_manual(values = c("Sepsis (case)" = "#b2182b",
                                            "No sepsis (control)" = "#2166ac")) +
    ggplot2::labs(title = title, x = "Mean hours with a measurement in the window",
                  y = NULL, colour = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "top")
}

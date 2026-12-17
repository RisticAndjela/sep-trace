# h1 informative missingness of lab results
# question is whether a lab that was not measured in the 24 h window tells us something about sepsis
# h0 no not measured indicator is associated with sepsis after adjustment
# h1 at least one not measured indicator is associated with sepsis
# needs scripts 01_index and 02_windows first and does not use 03_features
# it reads each matched window straight from the patient file
# all settings are in R config under SEPTR h1

source("R/config.R")
source("R/io.R")
library(survival)
library(ggplot2)

labs <- SEPTR$h1$labs
vitals <- SEPTR$h1$adjust_vitals
hospital <- SEPTR$h1$hospital
out_dir <- septr_path("H1_missingness")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# step 1 turn one patient window into one row
# miss_lab is 1 when the lab has no value in the window and 0 otherwise
# mean_vital is the average of the measured vital sign values
read_one_window <- function(match_row) {
  patient <- read_patient(match_row$file)
  in_window <- patient$hour >= match_row$window_start &
    patient$hour < match_row$window_end_exclusive
  window <- patient[in_window, ]
  # the window must hold exactly window_hours rows and only rows before the reference hour
  stopifnot(nrow(window) == match_row$window_end_exclusive - match_row$window_start)
  stopifnot(all(window$hour < match_row$reference_hour))
  # every lab and vital must be a real column or it would look not measured
  stopifnot(all(c(labs, vitals) %in% names(window)))

  row <- data.frame(
    match_id = match_row$match_id,
    is_case = match_row$is_case,
    age = match_row$age,
    gender = match_row$gender,
    max_label = max(window$SepsisLabel)
  )
  for (lab in labs) {
    row[[paste0("miss_", lab)]] <- as.integer(all(is.na(window[[lab]])))
  }
  for (vital in vitals) {
    row[[paste0("mean_", vital)]] <- mean(window[[vital]], na.rm = TRUE)
  }
  row
}


# step 2 run the whole analysis for one gap
run_h1 <- function(gap, label) {
  tag <- paste0(hospital, "_gap", gap)
  title <- paste0("H1 | hospital ", hospital, " | gap ", gap, " h (", label, ")")
  message("H1 hospital ", hospital, " gap ", gap)

  # 2a read every matched patient window
  matches <- as.data.frame(readRDS(septr_processed(paste0("matches_", tag, ".rds"))))
  rows <- list()
  for (i in seq_len(nrow(matches))) {
    rows[[i]] <- read_one_window(matches[i, ])
  }
  data <- do.call(rbind, rows)

  # controls never have a positive sepsis label
  stopifnot(all(data$max_label[data$is_case == 0] == 0))
  # with gap 6 no case window may contain a positive sepsis label
  if (gap > 0) stopifnot(all(data$max_label[data$is_case == 1] == 0))
  # sepsis label is used only for these checks and never as a predictor
  data$max_label <- NULL

  # 2b drop patients with missing age sex or vital sign means
  covariates <- c("age", "gender", paste0("mean_", vitals))
  groups_before <- length(unique(data$match_id))
  data <- data[complete.cases(data[, covariates]), ]

  # keep groups that still have one case and at least one control
  cases_per_group <- tapply(data$is_case, data$match_id, sum)
  people_per_group <- tapply(data$is_case, data$match_id, length)
  good_groups <- names(cases_per_group)[cases_per_group == 1 & people_per_group >= 2]
  data <- data[data$match_id %in% good_groups, ]

  # put continuous covariates on the same scale so their odds ratios are per one sd
  for (column in c("age", paste0("mean_", vitals))) {
    data[[column]] <- as.numeric(scale(data[[column]]))
  }

  # 2c describe how often each lab is not measured in cases and controls
  descriptives <- data.frame(lab = labs)
  for (i in seq_along(labs)) {
    miss <- data[[paste0("miss_", labs[i])]]
    descriptives$not_measured_cases[i] <- mean(miss[data$is_case == 1])
    descriptives$not_measured_controls[i] <- mean(miss[data$is_case == 0])
    descriptives$not_measured_all[i] <- mean(miss)
  }

  # only labs that are sometimes measured and sometimes not can be modelled
  descriptives$used <- descriptives$not_measured_all >= SEPTR$h1$min_prop_missing &
    descriptives$not_measured_all <= SEPTR$h1$max_prop_missing
  used_labs <- descriptives$lab[descriptives$used]

  sample_size <- data.frame(
    groups_before = groups_before,
    groups_used = length(unique(data$match_id)),
    cases = sum(data$is_case == 1),
    controls = sum(data$is_case == 0),
    labs_tested = length(used_labs)
  )
  print(sample_size)

  write.csv(descriptives, file.path(out_dir, paste0("H1_", tag, "_descriptives.csv")), row.names = FALSE)
  write.csv(sample_size, file.path(out_dir, paste0("H1_", tag, "_sample.csv")), row.names = FALSE)
  septr_save_plot(plot_not_measured(descriptives, title),
                  file.path(out_dir, paste0("H1_", tag, "_not_measured.png")))

  if (length(used_labs) == 0) {
    warning("no lab varies in this data so no models were fitted")
    return(invisible(NULL))
  }

  # 2d baseline model with only age sex and vital sign means
  # strata means each case is compared only with its own matched controls
  baseline_terms <- c("age", "gender", paste0("mean_", vitals))
  baseline <- fit_model(baseline_terms, data)

  # 2e one model per lab baseline plus that lab
  results <- list()
  for (lab in used_labs) {
    term <- paste0("miss_", lab)
    model <- fit_model(c(baseline_terms, term), data)
    estimate <- summary(model)$coefficients[term, ]
    interval <- exp(confint(model, level = SEPTR$h1$conf_level))[term, ]
    results[[lab]] <- data.frame(
      lab = lab,
      odds_ratio = exp(estimate[["coef"]]),
      lower = interval[[1]],
      upper = interval[[2]],
      p_value = estimate[["Pr(>|z|)"]]
    )
  }
  per_lab <- do.call(rbind, results)
  # correct p values for testing many labs
  per_lab$q_value <- p.adjust(per_lab$p_value, method = SEPTR$h1$p_adjust_method)
  per_lab <- per_lab[order(per_lab$p_value), ]

  # 2f joint test all labs added at once against the baseline
  joint <- fit_model(c(baseline_terms, paste0("miss_", used_labs)), data)

  # only the p value of this test is used because single coefficients here can be unstable
  # 2g summary score number of labs not measured divided by score_per_n_labs
  # counts all labs in the list also the ones not modelled one by one
  miss_columns <- paste0("miss_", labs)
  data$labs_not_measured <- rowSums(data[, miss_columns]) / SEPTR$h1$score_per_n_labs
  score <- fit_model(c(baseline_terms, "labs_not_measured"), data)
  score_row <- summary(score)$coefficients["labs_not_measured", ]

  tests <- rbind(
    likelihood_ratio_test(baseline, joint, "all labs together"),
    likelihood_ratio_test(baseline, score, "number of labs not measured")
  )
  score_interval <- exp(confint(score, level = SEPTR$h1$conf_level))["labs_not_measured", ]
  tests$odds_ratio <- c(NA, exp(score_row[["coef"]]))
  tests$lower <- c(NA, score_interval[[1]])
  tests$upper <- c(NA, score_interval[[2]])
  print(tests)

  write.csv(per_lab, file.path(out_dir, paste0("H1_", tag, "_per_lab.csv")), row.names = FALSE)
  write.csv(tests, file.path(out_dir, paste0("H1_", tag, "_tests.csv")), row.names = FALSE)
  septr_save_plot(plot_forest(per_lab, title),
                  file.path(out_dir, paste0("H1_", tag, "_forest.png")))
}


# small helpers used above

# conditional logistic regression is_case on the given terms within matched groups
fit_model <- function(terms, data) {
  formula <- as.formula(paste("is_case ~", paste(terms, collapse = " + "),
                              "+ strata(match_id)"))
  clogit(formula, data = data)
}

# likelihood ratio test is the bigger model better than the smaller one
likelihood_ratio_test <- function(small, big, name) {
  chi_square <- 2 * (as.numeric(logLik(big)) - as.numeric(logLik(small)))
  # labs that are always measured together give na coefficients and no extra df
  df <- sum(!is.na(coef(big))) - sum(!is.na(coef(small)))
  data.frame(test = name, chi_square = chi_square, df = df,
             p_value = pchisq(chi_square, df, lower.tail = FALSE))
}

# dots show share of windows without the lab for cases in red and controls in blue
plot_not_measured <- function(descriptives, title) {
  order <- descriptives$lab[order(descriptives$not_measured_controls)]
  long <- rbind(
    data.frame(lab = descriptives$lab, group = "Sepsis (case)",
               share = descriptives$not_measured_cases),
    data.frame(lab = descriptives$lab, group = "No sepsis (control)",
               share = descriptives$not_measured_controls)
  )
  long$lab <- factor(long$lab, levels = order)
  ggplot(long, aes(x = share, y = lab)) +
    geom_line(aes(group = lab), colour = "grey70") +
    geom_point(aes(colour = group), size = 2) +
    scale_x_continuous(labels = function(x) paste0(round(100 * x), "%"), limits = c(0, 1)) +
    scale_colour_manual(values = c("Sepsis (case)" = "#b2182b", "No sepsis (control)" = "#2166ac")) +
    labs(title = title, x = "Windows with no measurement in 24 h", y = NULL, colour = NULL) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "top")
}

# odds ratio per lab with interval and red when significant after correction
plot_forest <- function(per_lab, title) {
  per_lab$lab <- factor(per_lab$lab, levels = rev(per_lab$lab[order(per_lab$odds_ratio)]))
  per_lab$significant <- ifelse(per_lab$q_value < SEPTR$h1$alpha, "significant", "not significant")
  ggplot(per_lab, aes(x = odds_ratio, y = lab, colour = significant)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_errorbar(aes(xmin = lower, xmax = upper), width = 0) +
    geom_point() +
    scale_x_log10() +
    scale_colour_manual(values = c("significant" = "#b2182b", "not significant" = "grey40")) +
    labs(title = title, x = "Odds ratio for not measured in 24 h (log scale)",
         y = NULL, colour = paste("q <", SEPTR$h1$alpha),
         caption = "Adjusted for age, sex and mean vital signs") +
    theme_minimal(base_size = 11)
}


# step 3 run the main analysis and the sensitivity analysis
for (label in names(SEPTR$h1$gaps)) {
  run_h1(SEPTR$h1$gaps[[label]], label)
}
message("H1 done and results are in ", out_dir)

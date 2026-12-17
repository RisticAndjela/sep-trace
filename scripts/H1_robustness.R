# h1 robustness check
# runs h1 under a fixed list of reasonable variants decided before looking at results
# every variant is reported so nothing is picked because it looks best
# needs scripts 01_index and H1_missingness settings in R config

source("R/config.R")
source("R/io.R")
source("R/windows.R")
library(survival)
library(ggplot2)

labs <- SEPTR$h1$labs
vitals <- SEPTR$h1$adjust_vitals
hospital <- SEPTR$h1$hospital
out_dir <- septr_path("H1_robustness")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
index <- readRDS(septr_processed("patient_index.rds"))

full_adjustment <- c("age", "gender", paste0("mean_", vitals))

# the variant list
# main is the analysis from H1_missingness and each other row changes one thing
variants <- data.frame(
  name = c("main",
           "gap 0 h", "gap 12 h",
           "window 12 h", "window 36 h",
           "1 control per case", "3 controls per case",
           "controls stay 6 h after reference", "controls stay 12 h after reference",
           "other control sample 1", "other control sample 2",
           "adjust age and sex only",
           "labs 5 to 95 percent missing", "labs 1 to 99 percent missing"),
  gap = c(6, 0, 12, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6),
  window = c(24, 24, 24, 12, 36, 24, 24, 24, 24, 24, 24, 24, 24, 24),
  controls = c(2, 2, 2, 2, 2, 1, 3, 2, 2, 2, 2, 2, 2, 2),
  # hours a control must stay in the icu after the reference hour
  followup = SEPTR$h1$control_followup_hours + c(0, 0, 0, 0, 0, 0, 0, 6, 12, 0, 0, 0, 0, 0),
  seed = SEPTR$seed + c(0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 0, 0, 0),
  adjust = c(rep("full", 11), "age_sex", "full", "full"),
  min_missing = c(rep(0.02, 12), 0.05, 0.01),
  max_missing = c(rep(0.98, 12), 0.95, 0.99)
)


# read one matched window into one row of not measured flags and vital means
read_one_window <- function(match_row) {
  patient <- read_patient(match_row$file)
  window <- patient[patient$hour >= match_row$window_start &
                      patient$hour < match_row$window_end_exclusive, ]
  row <- data.frame(match_id = match_row$match_id, is_case = match_row$is_case,
                    age = match_row$age, gender = match_row$gender)
  for (lab in labs) row[[paste0("miss_", lab)]] <- as.integer(all(is.na(window[[lab]])))
  for (vital in vitals) row[[paste0("mean_", vital)]] <- mean(window[[vital]], na.rm = TRUE)
  row
}

# match patients and read their windows for one design
build_data <- function(gap, window, controls, seed, followup) {
  matches <- as.data.frame(match_windows(index, hospital, gap_hours = as.integer(gap),
                                         window_hours = as.integer(window),
                                         controls_per_case = as.integer(controls),
                                         seed = seed,
                                         control_followup_hours = as.integer(followup)))
  rows <- list()
  for (i in seq_len(nrow(matches))) rows[[i]] <- read_one_window(matches[i, ])
  data <- do.call(rbind, rows)

  # same cleaning as H1_missingness
  data <- data[complete.cases(data[, full_adjustment]), ]
  cases_per_group <- tapply(data$is_case, data$match_id, sum)
  people_per_group <- tapply(data$is_case, data$match_id, length)
  good_groups <- names(cases_per_group)[cases_per_group == 1 & people_per_group >= 2]
  data <- data[data$match_id %in% good_groups, ]
  for (column in c("age", paste0("mean_", vitals))) {
    data[[column]] <- as.numeric(scale(data[[column]]))
  }
  data
}

fit_model <- function(terms, data) {
  clogit(as.formula(paste("is_case ~", paste(terms, collapse = " + "), "+ strata(match_id)")),
         data = data)
}

likelihood_ratio_p <- function(small, big) {
  chi_square <- 2 * (as.numeric(logLik(big)) - as.numeric(logLik(small)))
  df <- sum(!is.na(coef(big))) - sum(!is.na(coef(small)))
  c(chi_square = chi_square, df = df, p = pchisq(chi_square, df, lower.tail = FALSE))
}

# run the three h1 tests for one variant and return one summary row
analyse <- function(data, variant) {
  adjustment <- if (variant$adjust == "age_sex") c("age", "gender") else full_adjustment
  share_missing <- sapply(labs, function(lab) mean(data[[paste0("miss_", lab)]]))
  used_labs <- labs[share_missing >= variant$min_missing & share_missing <= variant$max_missing]

  baseline <- fit_model(adjustment, data)

  # one model per lab
  odds <- c()
  p_values <- c()
  for (lab in used_labs) {
    term <- paste0("miss_", lab)
    model <- fit_model(c(adjustment, term), data)
    odds[lab] <- exp(coef(model)[[term]])
    p_values[lab] <- summary(model)$coefficients[term, "Pr(>|z|)"]
  }
  q_values <- p.adjust(p_values, method = SEPTR$h1$p_adjust_method)
  significant <- q_values < SEPTR$h1$alpha

  # all labs together
  joint <- fit_model(c(adjustment, paste0("miss_", used_labs)), data)
  joint_test <- likelihood_ratio_p(baseline, joint)

  # summary score
  data$labs_not_measured <- rowSums(data[, paste0("miss_", labs)]) / SEPTR$h1$score_per_n_labs
  score <- fit_model(c(adjustment, "labs_not_measured"), data)
  score_interval <- exp(confint(score, level = SEPTR$h1$conf_level))["labs_not_measured", ]

  data.frame(
    variant = variant$name,
    groups = length(unique(data$match_id)),
    cases = sum(data$is_case == 1),
    controls = sum(data$is_case == 0),
    labs_tested = length(used_labs),
    joint_chi_square = joint_test[["chi_square"]],
    joint_df = joint_test[["df"]],
    joint_p = joint_test[["p"]],
    score_odds_ratio = exp(coef(score)[["labs_not_measured"]]),
    score_lower = score_interval[[1]],
    score_upper = score_interval[[2]],
    score_p = summary(score)$coefficients["labs_not_measured", "Pr(>|z|)"],
    labs_significant = sum(significant),
    significant_with_or_below_1 = sum(significant & odds < 1)
  )
}


# run every variant and reuse data when the design is the same
results <- list()
cache <- list()
for (i in seq_len(nrow(variants))) {
  variant <- variants[i, ]
  design <- paste(variant$gap, variant$window, variant$controls, variant$seed, variant$followup)
  message("variant ", i, " of ", nrow(variants), " ", variant$name)
  if (is.null(cache[[design]])) {
    cache[[design]] <- build_data(variant$gap, variant$window, variant$controls, variant$seed,
                                  variant$followup)
  }
  results[[i]] <- analyse(cache[[design]], variant)
}
results <- do.call(rbind, results)
print(results[, c("variant", "groups", "joint_p", "score_odds_ratio", "score_p", "labs_significant")])
write.csv(results, file.path(out_dir, "H1_robustness.csv"), row.names = FALSE)

# one line per variant with the summary score odds ratio and interval
results$variant <- factor(results$variant, levels = rev(variants$name))
plot <- ggplot(results, aes(x = score_odds_ratio, y = variant)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = score_lower, xmax = score_upper), width = 0, colour = "#b2182b") +
  geom_point(colour = "#b2182b") +
  scale_x_log10() +
  labs(title = paste("H1 robustness | hospital", hospital),
       x = paste("Odds ratio per", SEPTR$h1$score_per_n_labs, "labs not measured (log scale)"),
       y = NULL, caption = "Each row changes one choice from the main analysis") +
  theme_minimal(base_size = 11)
septr_save_plot(plot, file.path(out_dir, "H1_robustness.png"))
message("H1 robustness done and results are in ", out_dir)

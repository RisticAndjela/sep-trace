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
  # full window and only hours before the reference hour
  stopifnot(nrow(window) == match_row$window_end_exclusive - match_row$window_start)
  stopifnot(all(window$hour < match_row$reference_hour))
  # controls never septic and case windows clean when the gap is above 0
  stopifnot(max(window$SepsisLabel) == 0 || (match_row$is_case == 1 && match_row$gap_hours == 0))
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

# file friendly name for a variant folder
variant_slug <- function(number, name) {
  sprintf("%02d_%s", number, gsub("[^a-z0-9]+", "_", tolower(name)))
}

# odds ratio per lab with interval and red when significant after correction
# same look as the forest plot of H1_missingness
plot_forest <- function(per_lab, title, caption) {
  per_lab <- per_lab[!is.na(per_lab$odds_ratio), ]
  per_lab$lab <- factor(per_lab$lab, levels = rev(per_lab$lab[order(per_lab$odds_ratio)]))
  per_lab$significant <- ifelse(per_lab$q_value < SEPTR$h1$alpha, "significant", "not significant")
  ggplot(per_lab, aes(x = odds_ratio, y = lab, colour = significant)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_errorbar(aes(xmin = lower, xmax = upper), width = 0) +
    geom_point() +
    scale_x_log10() +
    scale_colour_manual(values = c("significant" = "#b2182b", "not significant" = "grey40")) +
    labs(title = title, x = "Odds ratio for not measured in window (log scale)",
         y = NULL, colour = paste("q <", SEPTR$h1$alpha), caption = caption) +
    theme_minimal(base_size = 11)
}

# run the three h1 tests for one variant
# saves per lab table tests and forest plot in the variant folder and returns one summary row
analyse <- function(data, variant, slug) {
  adjustment <- if (variant$adjust == "age_sex") c("age", "gender") else full_adjustment
  share_missing <- sapply(labs, function(lab) mean(data[[paste0("miss_", lab)]]))
  used_labs <- labs[share_missing >= variant$min_missing & share_missing <= variant$max_missing]

  baseline <- fit_model(adjustment, data)

  # one model per lab
  rows <- list()
  for (lab in used_labs) {
    term <- paste0("miss_", lab)
    model <- fit_model(c(adjustment, term), data)
    interval <- exp(confint(model, level = SEPTR$h1$conf_level))[term, ]
    rows[[lab]] <- data.frame(
      variant = variant$name,
      lab = lab,
      not_measured_cases = mean(data[[term]][data$is_case == 1]),
      not_measured_controls = mean(data[[term]][data$is_case == 0]),
      odds_ratio = exp(coef(model)[[term]]),
      lower = interval[[1]],
      upper = interval[[2]],
      p_value = summary(model)$coefficients[term, "Pr(>|z|)"]
    )
  }
  per_lab <- do.call(rbind, rows)
  per_lab$q_value <- p.adjust(per_lab$p_value, method = SEPTR$h1$p_adjust_method)
  per_lab$significant <- per_lab$q_value < SEPTR$h1$alpha
  per_lab <- per_lab[order(per_lab$p_value), ]

  # all labs together
  joint <- fit_model(c(adjustment, paste0("miss_", used_labs)), data)
  joint_test <- likelihood_ratio_p(baseline, joint)
  # labs whose joint coefficient is na because they copy another lab
  aliased <- used_labs[is.na(coef(joint)[paste0("miss_", used_labs)])]

  # summary score
  data$labs_not_measured <- rowSums(data[, paste0("miss_", labs)]) / SEPTR$h1$score_per_n_labs
  score <- fit_model(c(adjustment, "labs_not_measured"), data)
  score_interval <- exp(confint(score, level = SEPTR$h1$conf_level))["labs_not_measured", ]

  summary_row <- data.frame(
    variant = variant$name,
    slug = slug,
    groups = length(unique(data$match_id)),
    cases = sum(data$is_case == 1),
    controls = sum(data$is_case == 0),
    labs_tested = length(used_labs),
    joint_chi_square = joint_test[["chi_square"]],
    joint_df = joint_test[["df"]],
    joint_p = joint_test[["p"]],
    aliased_labs = paste(aliased, collapse = " "),
    score_odds_ratio = exp(coef(score)[["labs_not_measured"]]),
    score_lower = score_interval[[1]],
    score_upper = score_interval[[2]],
    score_p = summary(score)$coefficients["labs_not_measured", "Pr(>|z|)"],
    labs_significant = sum(per_lab$significant),
    significant_with_or_below_1 = sum(per_lab$significant & per_lab$odds_ratio < 1),
    significant_labs = paste(per_lab$lab[per_lab$significant], collapse = " ")
  )

  # files for this variant
  variant_dir <- file.path(out_dir, slug)
  dir.create(variant_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(per_lab, file.path(variant_dir, "per_lab.csv"), row.names = FALSE)
  write.csv(summary_row, file.path(variant_dir, "tests.csv"), row.names = FALSE)
  caption <- paste0(summary_row$groups, " matched sets | adjusted for ",
                    if (variant$adjust == "age_sex") "age and sex" else "age, sex and mean vital signs",
                    " | BH across ", length(used_labs), " labs")
  septr_save_plot(plot_forest(per_lab, paste("H1 robustness |", variant$name), caption),
                  file.path(variant_dir, "forest.png"))
  list(summary = summary_row, per_lab = per_lab)
}


# run every variant and reuse data when the design is the same
results <- list()
per_lab_all <- list()
cache <- list()
for (i in seq_len(nrow(variants))) {
  variant <- variants[i, ]
  design <- paste(variant$gap, variant$window, variant$controls, variant$seed, variant$followup)
  message("variant ", i, " of ", nrow(variants), " ", variant$name)
  if (is.null(cache[[design]])) {
    cache[[design]] <- build_data(variant$gap, variant$window, variant$controls, variant$seed,
                                  variant$followup)
  }
  out <- analyse(cache[[design]], variant, variant_slug(i, variant$name))
  results[[i]] <- out$summary
  per_lab_all[[i]] <- out$per_lab
}
results <- do.call(rbind, results)
per_lab_all <- do.call(rbind, per_lab_all)
print(results[, c("variant", "groups", "joint_p", "score_odds_ratio", "score_p", "labs_significant")])
write.csv(results, file.path(out_dir, "H1_robustness.csv"), row.names = FALSE)
write.csv(per_lab_all, file.path(out_dir, "H1_robustness_per_lab.csv"), row.names = FALSE)

# one line per variant with the summary score odds ratio and interval
results$variant <- factor(results$variant, levels = rev(variants$name))
score_plot <- ggplot(results, aes(x = score_odds_ratio, y = variant)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = score_lower, xmax = score_upper), width = 0, colour = "#b2182b") +
  geom_point(colour = "#b2182b") +
  scale_x_log10() +
  labs(title = paste("H1 robustness | hospital", hospital),
       x = paste("Odds ratio per", SEPTR$h1$score_per_n_labs, "labs not measured (log scale)"),
       y = NULL, caption = "Each row changes one choice from the main analysis") +
  theme_minimal(base_size = 11)
septr_save_plot(score_plot, file.path(out_dir, "H1_robustness.png"))

# tile per lab and variant showing which labs are significant after bh and in which direction
tiles <- expand.grid(lab = labs, variant = variants$name, stringsAsFactors = FALSE)
key <- paste(per_lab_all$variant, per_lab_all$lab)
found <- match(paste(tiles$variant, tiles$lab), key)
tiles$odds_ratio <- per_lab_all$odds_ratio[found]
tiles$status <- ifelse(is.na(found), "not tested",
                       ifelse(!per_lab_all$significant[found], "not significant",
                              ifelse(per_lab_all$odds_ratio[found] < 1,
                                     "significant OR < 1", "significant OR > 1")))
# labs ordered by how often they are significant
times_significant <- tapply(grepl("^significant", tiles$status), tiles$lab, sum)
tiles$lab <- factor(tiles$lab, levels = names(sort(times_significant)))
tiles$variant <- factor(tiles$variant, levels = variants$name)
tiles$label <- ifelse(is.na(tiles$odds_ratio), "", sprintf("%.2f", tiles$odds_ratio))
tile_plot <- ggplot(tiles, aes(x = variant, y = lab, fill = status)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = label), size = 2.3) +
  scale_fill_manual(values = c("significant OR < 1" = "#6baed6", "significant OR > 1" = "#ef8a62",
                               "not significant" = "grey92", "not tested" = "white")) +
  labs(title = "H1 robustness | labs significant after BH per variant",
       subtitle = "Number in a tile is the odds ratio for not measured",
       x = NULL, y = NULL, fill = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
septr_save_plot(tile_plot, file.path(out_dir, "H1_robustness_labs.png"), width = 11, height = 8)

# both plots in one figure
png(file.path(out_dir, "H1_robustness_combined.png"), width = 11, height = 13, units = "in",
    res = SEPTR$plot_dpi)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1, heights = c(0.38, 0.62))))
print(score_plot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(tile_plot, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
dev.off()
message("H1 robustness done and results are in ", out_dir)

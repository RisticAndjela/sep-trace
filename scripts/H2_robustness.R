# h2 robustness check
# runs h2 under a fixed list of variants decided before looking at results
# every variant changes one choice from the main analysis and every variant is reported
# needs scripts 01_index and the h2 settings in R config

source("R/config.R")
source("R/io.R")
source("R/windows.R")
source("R/h2.R")
library(survival)
library(ggplot2)

main <- SEPTR$h2
hospital <- main$hospital
out_dir <- septr_path("H2_robustness")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
index <- readRDS(septr_processed("patient_index.rds"))

# the variant list
# na means keep the main value
variants <- data.frame(
  name = c("main",
           "gap 0 h", "gap 12 h",
           "window 12 h", "window 36 h",
           "time since last within window", "time since last capped at 48 h",
           "raw counts and hours", "measured at least 2 times",
           "blood draw events",
           "model A with h1 score",
           "no vital charting covariate",
           "1 control per case", "3 controls per case",
           "other control sample 1", "other control sample 2",
           "controls stay 6 h after reference", "controls stay 12 h after reference"),
  gap = c(6, 0, 12, rep(6, 15)),
  window = c(24, 24, 24, 12, 36, rep(24, 13)),
  controls = c(rep(2, 12), 1, 3, rep(2, 4)),
  seed = SEPTR$seed + c(rep(0, 14), 1, 2, 0, 0),
  followup = main$control_followup_hours + c(rep(0, 16), 6, 12),
  tsl_lookback_hours = c(Inf, Inf, Inf, Inf, Inf, 24, rep(Inf, 12)),
  tsl_cap_hours = c(rep(Inf, 6), 48, rep(Inf, 11)),
  transform = c(rep("log1p", 7), "raw", rep("log1p", 10)),
  frequency_type = c(rep("count", 8), "binary", rep("count", 9)),
  summary_type = c(rep("per_lab", 9), "draws", rep("per_lab", 8)),
  model_a = c(rep("indicators", 10), "score", rep("indicators", 7)),
  adjust_monitoring = c(rep(TRUE, 11), FALSE, rep(TRUE, 6)),
  stringsAsFactors = FALSE
)

# file friendly name for a variant folder
variant_slug <- function(number, name) {
  sprintf("%02d_%s", number, gsub("[^a-z0-9]+", "_", tolower(name)))
}

# settings for one variant are the main settings with the changed fields
variant_settings <- function(variant) {
  modifyList(main, list(
    tsl_lookback_hours = variant$tsl_lookback_hours,
    tsl_cap_hours = variant$tsl_cap_hours,
    transform = variant$transform,
    frequency_type = variant$frequency_type,
    summary_type = variant$summary_type,
    model_a = variant$model_a,
    adjust_monitoring = variant$adjust_monitoring
  ))
}

# match patients and read them once for one design
read_design <- function(variant) {
  matches <- match_windows(index, hospital, gap_hours = as.integer(variant$gap),
                           window_hours = as.integer(variant$window),
                           controls_per_case = as.integer(variant$controls),
                           seed = variant$seed,
                           control_followup_hours = as.integer(variant$followup))
  h2_read_people(matches, main)
}


# run every variant and reuse people when the design is the same
results <- list()
per_lab_all <- list()
cache <- list()
for (i in seq_len(nrow(variants))) {
  variant <- variants[i, ]
  slug <- variant_slug(i, variant$name)
  settings <- variant_settings(variant)
  design <- paste(variant$gap, variant$window, variant$controls, variant$seed, variant$followup)
  message("variant ", i, " of ", nrow(variants), " ", variant$name)
  if (is.null(cache[[design]])) cache[[design]] <- read_design(variant)

  data <- h2_clean(h2_features(cache[[design]], settings), settings)
  result <- h2_analyse(data, settings)

  primary <- result$tests[1, ]
  joint <- result$tests[5, ]
  freq <- result$summaries[result$summaries$model == "B" & result$summaries$term == "sum_freq", ]
  tsl <- result$summaries[result$summaries$model == "B" & result$summaries$term == "sum_tsl", ]
  per_lab <- result$per_lab
  significant <- per_lab$lrt_q < settings$alpha
  results[[i]] <- data.frame(
    variant = variant$name,
    slug = slug,
    groups = result$sample$groups,
    cases = result$sample$cases,
    controls = result$sample$controls,
    labs_tested = result$sample$labs_tested,
    primary_chi_square = primary$chi_square,
    primary_df = primary$df,
    primary_p = primary$p_value,
    freq_or = freq$odds_ratio, freq_lower = freq$lower, freq_upper = freq$upper,
    freq_p = freq$p_value,
    tsl_or = tsl$odds_ratio, tsl_lower = tsl$lower, tsl_upper = tsl$upper, tsl_p = tsl$p_value,
    trend_p = result$tests$p_value[2],
    temporal_only_p = result$tests$p_value[4],
    joint_chi_square = joint$chi_square,
    joint_df = joint$df,
    joint_p = joint$p_value,
    joint_notes = joint$notes,
    labs_significant = sum(significant),
    significant_labs = paste(per_lab$lab[significant], collapse = " "),
    freq_significant = paste(per_lab$lab[per_lab$freq_q < settings$alpha & !is.na(per_lab$freq_q)],
                             collapse = " "),
    tsl_significant = paste(per_lab$lab[per_lab$tsl_q < settings$alpha & !is.na(per_lab$tsl_q)],
                            collapse = " ")
  )
  per_lab$variant <- variant$name
  per_lab_all[[i]] <- per_lab

  variant_dir <- file.path(out_dir, slug)
  dir.create(variant_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(per_lab, file.path(variant_dir, "per_lab.csv"), row.names = FALSE)
  write.csv(result$tests, file.path(variant_dir, "tests.csv"), row.names = FALSE)
  write.csv(result$summaries, file.path(variant_dir, "summary_or.csv"), row.names = FALSE)
}
results <- do.call(rbind, results)
per_lab_all <- do.call(rbind, per_lab_all)
print(results[, c("variant", "groups", "primary_chi_square", "primary_df", "primary_p",
                  "joint_p", "labs_significant")])
write.csv(results, file.path(out_dir, "H2_robustness.csv"), row.names = FALSE)
write.csv(per_lab_all, file.path(out_dir, "H2_robustness_per_lab.csv"), row.names = FALSE)


# summary odds ratios per variant for frequency and time since last in model b
long <- rbind(
  data.frame(variant = results$variant, feature = "Total lab frequency (per SD)",
             odds_ratio = results$freq_or, lower = results$freq_lower, upper = results$freq_upper),
  data.frame(variant = results$variant, feature = "Mean time since last (per SD)",
             odds_ratio = results$tsl_or, lower = results$tsl_lower, upper = results$tsl_upper)
)
long$variant <- factor(long$variant, levels = rev(variants$name))
long$feature <- factor(long$feature, levels = c("Total lab frequency (per SD)",
                                                "Mean time since last (per SD)"))
summary_plot <- ggplot(long, aes(x = odds_ratio, y = variant)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0, colour = "#b2182b") +
  geom_point(colour = "#b2182b") +
  scale_x_log10() +
  facet_wrap(~feature) +
  labs(title = paste("H2 robustness | hospital", hospital, "| model B summaries beyond H1"),
       x = "Odds ratio (log scale)", y = NULL,
       caption = paste("Each row changes one choice from the main analysis |",
                       "primary LRT p per variant is in H2_robustness.csv")) +
  theme_minimal(base_size = 11)
septr_save_plot(summary_plot, file.path(out_dir, "H2_robustness.png"), width = 10, height = 7)

# tile per lab and variant for the per lab lrt after bh
# colour shows which timing feature drives it and in which direction
labs <- main$labs
tiles <- expand.grid(lab = labs, variant = variants$name, stringsAsFactors = FALSE)
found <- match(paste(tiles$variant, tiles$lab), paste(per_lab_all$variant, per_lab_all$lab))
p <- per_lab_all[found, ]
tiles$status <- ifelse(is.na(found), "not tested",
                ifelse(p$lrt_q >= main$alpha | is.na(p$lrt_q), "not significant",
                ifelse(abs(log(p$freq_or)) >= abs(log(p$tsl_or)) | is.na(p$tsl_or),
                       ifelse(p$freq_or > 1, "more frequent = sepsis", "less frequent = sepsis"),
                       ifelse(p$tsl_or < 1, "more recent = sepsis", "less recent = sepsis"))))
tiles$label <- ifelse(is.na(found), "", sprintf("%.3f", p$lrt_q))
times_significant <- tapply(!(tiles$status %in% c("not significant", "not tested")), tiles$lab, sum)
tiles$lab <- factor(tiles$lab, levels = names(sort(times_significant)))
tiles$variant <- factor(tiles$variant, levels = variants$name)
tile_plot <- ggplot(tiles, aes(x = variant, y = lab, fill = status)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = label), size = 2.1) +
  scale_fill_manual(values = c("more frequent = sepsis" = "#ef8a62",
                               "less frequent = sepsis" = "#fddbc7",
                               "more recent = sepsis" = "#6baed6",
                               "less recent = sepsis" = "#c6dbef",
                               "not significant" = "grey92", "not tested" = "white")) +
  labs(title = "H2 robustness | per lab frequency and time since last beyond the not measured flag",
       subtitle = "Coloured when BH q < 0.05 for the 2 df test; colour is the larger of the two effects; number is q",
       x = NULL, y = NULL, fill = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
septr_save_plot(tile_plot, file.path(out_dir, "H2_robustness_labs.png"), width = 12, height = 8)

png(file.path(out_dir, "H2_robustness_combined.png"), width = 12, height = 14, units = "in",
    res = SEPTR$plot_dpi)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1, heights = c(0.4, 0.6))))
print(summary_plot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(tile_plot, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
dev.off()
message("H2 robustness done and results are in ", out_dir)

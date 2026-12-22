# h3 robustness check
# runs h3 under a fixed list of variants decided before looking at results
# every variant changes one choice from the main analysis and every variant is reported
# needs scripts 01_index and the h3 settings in R config

source("R/config.R")
source("R/io.R")
source("R/windows.R")
source("R/h2.R")
source("R/h3.R")
library(survival)
library(ggplot2)

main <- SEPTR$h3
hospital <- main$hospital
out_dir <- septr_path("H3_robustness")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
index <- readRDS(septr_processed("patient_index.rds"))

# the variant list
variants <- data.frame(
  name = c("main",
           "mean value in window", "worst value in window",
           "multiple imputation m 50", "multiple imputation other seed",
           "multiple imputation without outcome",
           "median from controls only",
           "labs at most 30 percent missing", "labs at most 70 percent missing",
           "locf looks back 24 h",
           "gap 0 h", "gap 12 h",
           "1 control per case", "3 controls per case",
           "other control sample 1", "other control sample 2",
           "controls stay 12 h after reference"),
  gap = c(rep(6, 10), 0, 12, rep(6, 5)),
  controls = c(rep(2, 12), 1, 3, 2, 2, 2),
  seed = SEPTR$seed + c(rep(0, 14), 1, 2, 0),
  followup = SEPTR$h1$control_followup_hours + c(rep(0, 16), 12),
  summary = c("last", "mean", "worst", rep("last", 14)),
  mi_m = c(main$mi_m, main$mi_m, main$mi_m, 50L, rep(main$mi_m, 13)),
  mi_seed = main$mi_seed + c(0, 0, 0, 0, 1, rep(0, 12)),
  mi_with_outcome = c(rep(TRUE, 5), FALSE, rep(TRUE, 11)),
  median_from = c(rep("all", 6), "controls", rep("all", 10)),
  max_prop_missing = c(rep(main$max_prop_missing, 7), 0.30, 0.70, rep(main$max_prop_missing, 8)),
  locf_lookback_hours = c(rep(main$locf_lookback_hours, 9), 24, rep(main$locf_lookback_hours, 7)),
  stringsAsFactors = FALSE
)

# file friendly name for a variant folder
variant_slug <- function(number, name) {
  sprintf("%02d_%s", number, gsub("[^a-z0-9]+", "_", tolower(name)))
}

# settings for one variant are the main settings with the changed fields
variant_settings <- function(variant) {
  modifyList(main, list(
    summary = variant$summary,
    mi_m = as.integer(variant$mi_m),
    mi_seed = as.integer(variant$mi_seed),
    mi_with_outcome = variant$mi_with_outcome,
    median_from = variant$median_from,
    max_prop_missing = variant$max_prop_missing,
    locf_lookback_hours = variant$locf_lookback_hours
  ))
}

# match patients and read them once for one design
read_design <- function(variant) {
  matches <- match_windows(index, hospital, gap_hours = as.integer(variant$gap),
                           window_hours = SEPTR$window_hours,
                           controls_per_case = as.integer(variant$controls),
                           seed = variant$seed,
                           control_followup_hours = as.integer(variant$followup))
  h3_read_people(matches, main)
}


# run every variant and reuse people when the design is the same
results <- list()
agreement_all <- list()
per_lab_all <- list()
cache <- list()
for (i in seq_len(nrow(variants))) {
  variant <- variants[i, ]
  slug <- variant_slug(i, variant$name)
  settings <- variant_settings(variant)
  design <- paste(variant$gap, variant$controls, variant$seed, variant$followup)
  message("variant ", i, " of ", nrow(variants), " ", variant$name)
  if (is.null(cache[[design]])) cache[[design]] <- read_design(variant)

  data <- h3_clean(h3_features(cache[[design]], settings), settings)
  result <- h3_analyse(data, settings)
  summary_row <- h3_agreement_summary(result$agreement)
  # labs significant per strategy
  counts <- tapply(result$per_lab$significant, result$per_lab$strategy, sum)
  results[[i]] <- cbind(
    data.frame(variant = variant$name, slug = slug,
               groups = length(unique(data$match_id)),
               cases = sum(data$is_case == 1), controls = sum(data$is_case == 0)),
    summary_row,
    as.data.frame(as.list(stats::setNames(as.numeric(counts[main$strategies]),
                                          paste0("significant_", main$strategies)))),
    labs_changing = paste(result$agreement$lab[result$agreement$significance_changes],
                          collapse = " ")
  )
  result$agreement$variant <- variant$name
  result$per_lab$variant <- variant$name
  agreement_all[[i]] <- result$agreement
  per_lab_all[[i]] <- result$per_lab

  variant_dir <- file.path(out_dir, slug)
  dir.create(variant_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(result$per_lab, file.path(variant_dir, "per_lab.csv"), row.names = FALSE)
  write.csv(result$agreement, file.path(variant_dir, "agreement.csv"), row.names = FALSE)
  if (!is.null(result$joint)) {
    write.csv(result$joint, file.path(variant_dir, "joint.csv"), row.names = FALSE)
  }
  title <- paste("H3 robustness |", variant$name)
  septr_save_plot(h3_plot_forest(result$per_lab, title, settings),
                  file.path(variant_dir, "forest.png"), width = 9, height = 11)
  septr_save_plot(h3_plot_heatmap(result$per_lab, title, settings),
                  file.path(variant_dir, "heatmap.png"), width = 8, height = 7)
}
results <- do.call(rbind, results)
agreement_all <- do.call(rbind, agreement_all)
per_lab_all <- do.call(rbind, per_lab_all)
print(results[, c("variant", "groups", "labs_modelled", "labs_significance_changes",
                  "labs_point_sign_changes", "labs_significant_opposite_signs", "max_or_ratio",
                  "max_or_ratio_lab")])
write.csv(results, file.path(out_dir, "H3_robustness.csv"), row.names = FALSE)
write.csv(agreement_all, file.path(out_dir, "H3_robustness_agreement.csv"), row.names = FALSE)
write.csv(per_lab_all, file.path(out_dir, "H3_robustness_per_lab.csv"), row.names = FALSE)


# disagreement counts per variant
long <- rbind(
  data.frame(variant = results$variant, measure = "significance changes",
             labs = results$labs_significance_changes),
  data.frame(variant = results$variant, measure = "point estimate crosses 1",
             labs = results$labs_point_sign_changes),
  data.frame(variant = results$variant, measure = "significant in opposite directions",
             labs = results$labs_significant_opposite_signs),
  data.frame(variant = results$variant,
             measure = paste0("OR moves > ", main$material_ratio, "x from MI"),
             labs = results$labs_with_material_shift)
)
long$variant <- factor(long$variant, levels = rev(variants$name))
count_plot <- ggplot(long, aes(x = labs, y = variant, colour = measure, shape = measure)) +
  geom_point(size = 2.5, position = position_dodge(width = 0.6)) +
  scale_x_continuous(breaks = 0:max(long$labs, 1)) +
  labs(title = paste("H3 robustness | hospital", hospital, "| labs whose result depends on the strategy"),
       x = "Number of labs", y = NULL, colour = NULL, shape = NULL,
       caption = "Each row changes one choice from the main analysis") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")
septr_save_plot(count_plot, file.path(out_dir, "H3_robustness.png"), width = 10, height = 7)

# tile per lab and variant with the largest or ratio between strategies
# outlined when the bh significance differs between strategies
labs <- main$labs
tiles <- expand.grid(lab = labs, variant = variants$name, stringsAsFactors = FALSE)
found <- match(paste(tiles$variant, tiles$lab), paste(agreement_all$variant, agreement_all$lab))
a <- agreement_all[found, ]
tiles$ratio <- a$max_or_ratio
tiles$changes <- !is.na(found) & a$significance_changes
tiles$label <- ifelse(is.na(found), "", paste0(sprintf("%.2f", a$max_or_ratio),
                                              ifelse(tiles$changes, "*", "")))
keep_labs <- unique(agreement_all$lab)
tiles <- tiles[tiles$lab %in% keep_labs, ]
mean_ratio <- tapply(tiles$ratio, tiles$lab, mean, na.rm = TRUE)
tiles$lab <- factor(tiles$lab, levels = names(sort(mean_ratio)))
tiles$variant <- factor(tiles$variant, levels = variants$name)
tile_plot <- ggplot(tiles, aes(x = variant, y = lab, fill = ratio)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = label), size = 2.3) +
  scale_fill_gradient(low = "white", high = "#b2182b", na.value = "white",
                      name = "max OR / min OR") +
  labs(title = "H3 robustness | largest odds ratio ratio between the six strategies",
       subtitle = "* = BH significance differs between strategies; empty = lab not modelled",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
septr_save_plot(tile_plot, file.path(out_dir, "H3_robustness_labs.png"), width = 12, height = 8)

png(file.path(out_dir, "H3_robustness_combined.png"), width = 12, height = 14, units = "in",
    res = SEPTR$plot_dpi)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1, heights = c(0.4, 0.6))))
print(count_plot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(tile_plot, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
dev.off()
message("H3 robustness done and results are in ", out_dir)

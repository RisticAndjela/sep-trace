# h3 handling of missing lab values
# question is whether the estimated association of a lab value with sepsis
# changes when missing values are handled in different ways
# h0 every strategy gives the same sign and the same bh significance for every lab
# h1 at least one lab changes sign or significance between strategies
# needs scripts 01_index and 02_windows first and uses the same matched sets as H1_missingness
# all settings are in R config under SEPTR h3

source("R/config.R")
source("R/io.R")
source("R/h2.R")
source("R/h3.R")
library(survival)
library(ggplot2)

settings <- SEPTR$h3
hospital <- settings$hospital
out_dir <- septr_path("H3")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# run the whole h3 analysis for one gap
run_h3_imputation <- function(gap, label) {
  tag <- paste0(hospital, "_gap", gap)
  title <- paste0("H3 | hospital ", hospital, " | gap ", gap, " h (", label, ")")
  message("H3 hospital ", hospital, " gap ", gap)

  # step 1 read every matched person from the saved h1 matches
  matches <- readRDS(septr_processed(paste0("matches_", tag, ".rds")))
  people <- h3_read_people(matches, settings)

  # step 2 and 3 lab values and cleaning
  data <- h3_features(people, settings)
  groups_before <- length(unique(data$match_id))
  data <- h3_clean(data, settings)
  if (!length(h3_used_labs(data, settings))) {
    warning("no lab is measured often enough so no models were fitted")
    return(invisible(NULL))
  }

  # step 4 to 6 every strategy and their agreement
  result <- h3_analyse(data, settings)
  summary_row <- h3_agreement_summary(result$agreement)
  sample_size <- data.frame(groups_before = groups_before,
                            groups = length(unique(data$match_id)),
                            cases = sum(data$is_case == 1), controls = sum(data$is_case == 0),
                            labs_modelled = length(result$labs),
                            labs = paste(result$labs, collapse = " "))
  print(sample_size)
  print(summary_row)

  write.csv(sample_size, file.path(out_dir, paste0("H3_", tag, "_sample.csv")), row.names = FALSE)
  write.csv(result$per_lab, file.path(out_dir, paste0("H3_", tag, "_per_lab.csv")), row.names = FALSE)
  write.csv(result$agreement, file.path(out_dir, paste0("H3_", tag, "_agreement.csv")),
            row.names = FALSE)
  write.csv(summary_row, file.path(out_dir, paste0("H3_", tag, "_summary.csv")), row.names = FALSE)
  if (!is.null(result$joint)) {
    write.csv(result$joint, file.path(out_dir, paste0("H3_", tag, "_joint.csv")), row.names = FALSE)
    septr_save_plot(h3_plot_heatmap(result$joint, paste(title, "| all labs in one model"), settings),
                    file.path(out_dir, paste0("H3_", tag, "_joint_heatmap.png")), width = 8, height = 7)
  }
  septr_save_plot(h3_plot_forest(result$per_lab, title, settings),
                  file.path(out_dir, paste0("H3_", tag, "_forest.png")), width = 9, height = 11)
  septr_save_plot(h3_plot_heatmap(result$per_lab, title, settings),
                  file.path(out_dir, paste0("H3_", tag, "_heatmap.png")), width = 8, height = 7)
  invisible(result)
}

for (label in names(settings$gaps)) {
  run_h3_imputation(settings$gaps[[label]], label)
}
message("H3 done and results are in ", out_dir)

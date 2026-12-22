# h2 timing and frequency of lab measurements
# question is whether time since the last measurement and how often a lab was measured
# tell us something about sepsis beyond the h1 not measured flags
# h0 model b with frequency and time since last fits no better than model a with the h1 flags
# h1 model b fits better than model a
# needs scripts 01_index and 02_windows first and uses the same matched sets as H1_missingness
# all settings are in R config under SEPTR h2

source("R/config.R")
source("R/io.R")
source("R/h2.R")
library(survival)
library(ggplot2)

settings <- SEPTR$h2
hospital <- settings$hospital
out_dir <- septr_path("H2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# run the whole h2 analysis for one gap
run_h2_timing <- function(gap, label) {
  tag <- paste0(hospital, "_gap", gap)
  title <- paste0("H2 | hospital ", hospital, " | gap ", gap, " h (", label, ")")
  message("H2 hospital ", hospital, " gap ", gap)

  # step 1 read every matched person from the saved h1 matches
  matches <- readRDS(septr_processed(paste0("matches_", tag, ".rds")))
  people <- h2_read_people(matches, settings)

  # step 2 and 3 features and cleaning
  data <- h2_features(people, settings)
  groups_before <- length(unique(data$match_id))
  data <- h2_clean(data, settings)
  if (length(unique(data$match_id)) < 2 || all(sapply(settings$labs, function(lab) {
    share <- mean(data[[paste0("miss_", lab)]])
    share < settings$min_prop_missing || share > settings$max_prop_missing
  }))) {
    warning("no lab varies in this data so no models were fitted")
    return(invisible(NULL))
  }

  # step 4 models
  result <- h2_analyse(data, settings)
  result$sample$groups_before <- groups_before
  print(result$sample)
  print(result$tests[, c("test", "chi_square", "df", "p_value")])
  print(result$summaries)

  write.csv(result$sample, file.path(out_dir, paste0("H2_", tag, "_sample.csv")), row.names = FALSE)
  write.csv(result$tests, file.path(out_dir, paste0("H2_", tag, "_tests.csv")), row.names = FALSE)
  write.csv(result$summaries, file.path(out_dir, paste0("H2_", tag, "_summary_or.csv")),
            row.names = FALSE)
  write.csv(result$per_lab, file.path(out_dir, paste0("H2_", tag, "_per_lab.csv")), row.names = FALSE)

  septr_save_plot(h2_plot_forest(result$per_lab, "freq", paste(title, "| frequency"), settings),
                  file.path(out_dir, paste0("H2_", tag, "_forest_frequency.png")))
  septr_save_plot(h2_plot_forest(result$per_lab, "tsl", paste(title, "| time since last"), settings),
                  file.path(out_dir, paste0("H2_", tag, "_forest_time_since_last.png")))
  septr_save_plot(h2_plot_frequency(result$per_lab, title),
                  file.path(out_dir, paste0("H2_", tag, "_measured_hours.png")))
  invisible(result)
}

for (label in names(settings$gaps)) {
  run_h2_timing(settings$gaps[[label]], label)
}
message("H2 done and results are in ", out_dir)

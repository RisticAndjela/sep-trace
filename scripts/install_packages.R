pkgs <- c("data.table", "ggplot2", "lme4", "survival", "mice")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
message("Ready. Installed/available: ", paste(pkgs, collapse = ", "))

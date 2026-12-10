# Reading and indexing PhysioNet 2019 .psv patient files.
# Patient ID must include hospital: p00001 may exist in both A and B.

read_patient <- function(path, columns = NULL) {
  if (!file.exists(path)) stop("Missing patient file: ", path)
  x <- data.table::fread(
    path, sep = "|", na.strings = c("NaN", "NA", ""),
    select = columns, showProgress = FALSE
  )
  if (!("SepsisLabel" %in% names(x))) stop("Missing SepsisLabel in: ", path)
  x[, hour := seq_len(.N) - 1L]  # Zero-based index of rows, NOT ICULOS.
  x
}

list_hospital_files <- function(data_root, hospital) {
  folder <- file.path(data_root, paste0("training_set", hospital))
  if (!dir.exists(folder)) {
    stop("Cannot find ", folder, ". See data/README.md for folder structure.")
  }
  files <- list.files(folder, pattern = "\\.psv$", recursive = TRUE, full.names = TRUE)
  if (!length(files)) stop("No .psv files in ", folder)
  sort(files)
}

index_one_patient <- function(path, hospital) {
  d <- read_patient(path, columns = c("ICULOS", "SepsisLabel", "Age", "Gender", "Unit1", "Unit2"))
  positive <- which(!is.na(d$SepsisLabel) & d$SepsisLabel == 1L) - 1L
  first_positive <- if (length(positive)) min(positive) else NA_integer_
  # According to PhysioNet, label switches to 1 six hours before clinical onset.
  onset <- if (!is.na(first_positive)) first_positive + 6L else NA_integer_
  observed_transition <- !is.na(first_positive) && first_positive > 0L &&
    !is.na(d$SepsisLabel[first_positive]) &&
    d$SepsisLabel[first_positive] == 0L
  # onset_observed excludes cases whose +6 hours are beyond available rows.
  onset_observed <- !is.na(onset) && onset <= nrow(d)
  take_first <- function(name) {
    if (!(name %in% names(d))) return(NA_real_)
    y <- d[[name]]
    y <- y[!is.na(y)]
    if (length(y)) as.numeric(y[1]) else NA_real_
  }
  data.table::data.table(
    hospital = hospital,
    patient_id = paste0(hospital, "_", tools::file_path_sans_ext(basename(path))),
    file = path,
    n_hours = nrow(d),
    case = length(positive) > 0L,
    first_positive = first_positive,
    onset = onset,
    observed_transition = observed_transition,
    onset_observed = onset_observed,
    age = take_first("Age"),
    gender = take_first("Gender"),
    unit1 = take_first("Unit1"),
    unit2 = take_first("Unit2"),
    iculOS_sequential = if ("ICULOS" %in% names(d)) {
      v <- d$ICULOS
      all(is.na(diff(v)) | diff(v) == 1)
    } else NA
  )
}

build_index <- function(data_root, hospitals = c("A", "B")) {
  index <- list()
  for (hospital in hospitals) {
    paths <- list_hospital_files(data_root, hospital)
    message("Indexing hospital ", hospital, ": ", length(paths), " patient files")
    out <- vector("list", length(paths))
    for (i in seq_along(paths)) {
      out[[i]] <- index_one_patient(paths[i], hospital)
      if (i %% 2500L == 0L) message("  ", i, "/", length(paths))
    }
    index[[hospital]] <- data.table::rbindlist(out)
  }
  res <- data.table::rbindlist(index)
  if (anyDuplicated(res$patient_id)) stop("Duplicate patient_id in index")
  res[]
}

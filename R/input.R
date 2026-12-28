read_diary <- function(folder) {
  file <- file.path(folder, "diary.csv")
  if (!file.exists(file)) stop("Supply diary.csv in ", folder)
  x <- read.csv(file, colClasses = "character", na.strings = c("", "NA"),
                check.names = FALSE, strip.white = TRUE)
  required <- c("patient_id", "date", "count")
  optional <- c("time", "type", "duration", "during_sleep")
  if (!nrow(x) || !all(required %in% names(x)) || anyDuplicated(names(x)) ||
      !all(names(x) %in% c(required, optional))) {
    stop("Check diary headers and rows. Required: patient_id, date, count. Optional: time, type, duration, during_sleep.")
  }
  for (key in setdiff(optional, names(x))) x[[key]] <- NA_character_
  if (anyNA(x$patient_id)) stop("Provide a participant code on every row.")
  dates <- as.Date(x$date, "%Y-%m-%d")
  if (anyNA(dates) || any(format(dates, "%Y-%m-%d") != x$date)) stop("Use valid YYYY-MM-DD dates.")
  if (anyNA(x$count)) stop("Unknown observation. Select a continuous observed interval before analysis.")
  if (any(!grepl("^[0-9]+$", x$count)) || any(as.numeric(x$count) > .Machine$integer.max))
    stop("count must be a nonnegative integer.")
  if (any(!is.na(x$time) & !grepl("^([01][0-9]|2[0-3]):[0-5][0-9]:[0-5][0-9]$", x$time)))
    stop("Use HH:MM:SS or blank for time.")
  if (any(!x$during_sleep %in% c("yes", "no", NA))) stop("during_sleep must be yes, no or blank.")
  duration <- suppressWarnings(as.numeric(x$duration))
  if (any(!is.na(x$duration) & (!is.finite(duration) | duration < 0))) stop("Use nonnegative duration in seconds.")
  x <- as_tibble(x) %>% mutate(date = dates, count = as.integer(count), duration = duration)
  if (any(x$count != 1 & rowSums(!is.na(x[optional])) > 0))
    stop("Use event attributes only on individual event rows (count = 1).")
  days <- x %>% group_by(patient_id, date) %>%
    summarise(invalid = n() > 1 & any(count != 1), events = sum(count), .groups = "drop")
  if (any(days$invalid)) stop("Use one total OR individual event rows per participant-day.")
  windows <- days %>% group_by(patient_id) %>%
    summarise(study_start_date = min(date), study_end_date = max(date),
              panel_total_seizure_events = sum(events), observed = n(), .groups = "drop")
  gaps <- filter(windows, observed != as.integer(study_end_date - study_start_date) + 1)
  if (nrow(gaps)) stop("Unobserved date gap for ", paste(gaps$patient_id, collapse = ", "),
                       ". Restrict follow-up to one continuous verified interval.")
  events <- x %>% uncount(count) %>%
    transmute(patient_id, date, event_date = date, seizure_type = type,
              duration_seconds = duration, during_sleep,
              event_datetime = as.POSIXct(paste(date, coalesce(time, "00:00:00")), tz = "UTC"))
  panel <- days %>% distinct(patient_id, month = floor_date(date, "month")) %>%
    left_join(windows, by = "patient_id")
  list(events = events, windows = windows, panel = panel, days = select(days, -invalid),
       timed = all(!is.na(x$time[x$count > 0])))
}

read_predictors <- function(folder, ids) {
  path <- file.path(folder, "predictors.csv")
  if (!file.exists(path)) return(NULL)
  header <- names(read.csv(path, nrows = 0, check.names = FALSE))
  if (!"patient_id" %in% header || anyDuplicated(header) || !identical(header, make.names(header)))
    stop("Use unique R column names and include patient_id in predictors.csv.")
  x <- read.csv(path, colClasses = c(patient_id = "character"), na.strings = c("", "NA"))
  if (!setequal(x$patient_id, ids) || anyDuplicated(x$patient_id) || ncol(x) < 2)
    stop("Supply one predictors.csv row per diary patient_id and at least one predictor.")
  for (nm in names(x)[-1]) {
    if (is.logical(x[[nm]])) x[[nm]] <- as.integer(x[[nm]])
    if (is.numeric(x[[nm]])) {
      if (any(is.infinite(x[[nm]]))) stop("Infinite predictor: ", nm)
    } else {
      x[[nm]] <- coalesce(as.character(x[[nm]]), "Unknown")
      if (n_distinct(x[[nm]]) < 2) stop("Remove constant categorical predictor: ", nm)
    }
  }
  x
}

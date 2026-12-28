suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(lubridate)
  library(glmnet)
})

all_modules <- c("burden", "classification", "changes", "simulation",
                 "recurrence", "episodicity", "periodicity")

run_analysis <- function(folder = "data", modules = all_modules, mode = c("full", "demo"),
                         output = "output/cohort") {
  mode <- match.arg(mode)
  if (!length(modules) || !all(modules %in% all_modules)) stop("Choose modules from all_modules.")
  if (mode == "demo") message("DEMO: reduced resampling. Do not interpret inferential results.")
  source("config.R", local = TRUE)
  for (file in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(file, local = TRUE)
  if (!length(PENALTIES) || any(PENALTIES <= 0) || !PRIMARY_TAU_DAYS %in% TAU_DAYS ||
      any(TAU_DAYS < 1) || MIN_LAG_DAYS < 1 || MAX_LAG_DAYS < MIN_LAG_DAYS ||
      any(HORIZON_WEEKS < 1) || ROLLING_STEP_DAYS < 1 || INNER_CV_MAX_FOLDS < 3 ||
      anyDuplicated(make.names(c("all", TYPE_SCOPES)))) stop("Check settings in config.R.")
  out <- file.path(output, mode)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_tables <- function(tables, prefix) {
    imap(tables, function(x, key) {
      readr::write_csv(mutate(x, run_mode = mode, .before = 1),
                       file.path(out, paste0(prefix, "_", key, ".csv")), num_threads = 1)
    })
    invisible(NULL)
  }
  file.copy("config.R", file.path(out, "configuration.R"), overwrite = TRUE)
  save_tables(list(settings = tibble(modules = paste(modules, collapse = ","),
    bootstrap = BOOTSTRAP_REPLICATES, simulation = SIMULATION_REPLICATES,
    recurrence = RECURRENCE_REPS, clumps = CLUMP_REPS, acf = ACF_REPS)), "run")
  data <- read_diary(folder)
  if ("periodicity" %in% modules && max(data$windows$observed) <= MIN_LAG_DAYS)
    stop("At least one diary must exceed the minimum lag.")
  save_tables(list(exposure = data$windows), "input")
  types <- intersect(TYPE_SCOPES, unique(data$events$seizure_type))
  scopes <- c(NA_character_, types)
  if (any(modules %in% c("burden", "classification", "simulation"))) {
    for (type in scopes) {
      events <- data$events
      if (!is.na(type)) events <- filter(events, seizure_type == type)
      monthly <- count(events, patient_id, month = floor_date(date, "month"), name = "seizure_count")
      panel <- data$panel
      # For type-specific PAM, include only participants reporting that type.
      if (!is.na(type)) panel <- semi_join(panel, events, by = "patient_id")
      features <- build_feature_table(panel, monthly)
      if (nrow(features) <= 3 || nrow(distinct(select(features, -patient_id))) < 3) {
        if (is.na(type)) stop("PAM requires >3 participants and at least three distinct burden profiles.")
        message("Skipping sparse type clustering: ", type)
        next
      }
      label <- if (is.na(type)) "all" else type
      fit <- cluster_with_pam(features, "pam_k3", label)
      fit$monthly <- build_monthly_rates(panel, monthly)
      save_tables(fit, paste0("burden_", make.names(label)))
      if (is.na(type)) {
        assignments <- fit$assignments
        summary <- assignments %>% group_by(pam_k3) %>%
          summarise(participants = n(), median_rate = median(mean_monthly_seizure_rate),
                    median_iqr = median(iqr_monthly_seizure_rate),
                    median_zero_fraction = median(proportion_zero_seizure_months))
        save_tables(list(summary = summary), "burden")
        plot_burden(assignments, out, mode)
      }
    }
  }
  if (any(!modules %in% c("burden", "classification"))) {
    daily <- list()
    for (type in scopes) {
      label <- if (is.na(type)) "all" else type
      events <- data$events
      if (!is.na(type)) events <- filter(events, seizure_type == type)
      message("Estimating segments: ", label)
      inputs <- build_analysis_inputs(events, data$windows, label)
      primary <- run_change_point_analysis(inputs, PENALTIES[1])
      save_tables(primary, paste0("changes_", make.names(label)))
      daily[[label]] <- build_daily(label, type, primary$segments, data$events, data$windows)
      if (is.na(type)) {
        plot_changes(primary$segments, out, mode)
        if ("changes" %in% modules) {
          for (penalty in PENALTIES[-1]) save_tables(run_change_point_analysis(inputs, penalty),
                                                     paste0("sensitivity_", penalty))
        }
        if ("simulation" %in% modules) {
          refs <- simulate_variation(inputs$weekly_counts, assignments, primary$segments, primary$change_points)
          plot_reference(refs, out, mode)
          save_tables(list(reference = refs), "simulation")
        }
      }
      if (!any(modules %in% c("changes", "episodicity"))) break
    }
    if ("recurrence" %in% modules) {
      recurrence <- test_recurrence(daily$all, data$windows)
      save_tables(list(recurrence = recurrence), "daily")
      plot_recurrence(recurrence, out, mode)
    }
    if ("periodicity" %in% modules) {
      acf <- test_periodicity(daily$all, data$windows)
      save_tables(acf, "daily")
      plot_lags(acf$lags, out, mode)
    }
    if ("episodicity" %in% modules) {
      set.seed(CLUMP_SEED)
      clumps <- imap(daily, ~ test_clumps(.x, data$windows, .y))
      episodes <- adjust_clumps(clumps)
      plot_clumps(episodes, out, mode)
      save_tables(list(episodicity = episodes, clumps = map_dfr(clumps, "observed_clumps")), "daily")
    }
  }
  if ("classification" %in% modules) {
    models <- compare_models(data, assignments, read_predictors(folder, data$windows$patient_id))
    save_tables(models, "classification")
    plot_accuracy(models$performance, out, mode)
  }
  writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
  message("Finished: ", out)
  invisible(out)
}

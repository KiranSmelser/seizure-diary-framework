MODEL_FEATURES <- c(
  "log1p_total_seizures",
  "log1p_seizure_rate_per_28_days",
  "log1p_mean_weekly_seizures",
  "log1p_median_weekly_seizures",
  "log1p_max_weekly_seizures",
  "log1p_sd_weekly_seizures",
  "log1p_iqr_weekly_seizures",
  "proportion_zero_seizure_weeks",
  "first_seizure_day_fraction",
  "last_seizure_day_fraction",
  "log1p_mean_interseizure_interval_days",
  "n_seizure_types",
  "log1p_mean_duration_seconds",
  "log1p_max_duration_seconds",
  "proportion_during_sleep_yes",
  "during_sleep_known_proportion"
)
safe_mean <- function(x, default = 0) {
  x <- x[is.finite(x)]
  if (length(x) == 0) {
    return(default)
  }
  mean(x)
}

safe_max <- function(x, default = 0) {
  x <- x[is.finite(x)]
  if (length(x) == 0) {
    return(default)
  }
  max(x)
}

safe_sd <- function(x, default = 0) {
  x <- x[is.finite(x)]
  if (length(x) < 2) {
    return(default)
  }
  stats::sd(x)
}

make_stratified_foldid <- function(y, max_folds = INNER_CV_MAX_FOLDS) {
  class_counts <- table(y)
  nfolds <- min(max_folds, min(class_counts), length(y))

  if (nfolds < 2) {
    return(NULL)
  }

  foldid <- integer(length(y))
  for (class_level in names(class_counts)) {
    class_indices <- which(y == class_level)
    class_indices <- sample(class_indices, length(class_indices))
    foldid[class_indices] <- rep(seq_len(nfolds), length.out = length(class_indices))
  }

  foldid
}

fit_cv_ridge_multinomial <- function(x, y) {
  foldid <- make_stratified_foldid(y)

  if (is.null(foldid) || max(foldid) < 3) {
    stop("glmnet requires at least three inner folds. Increase training windows per class.", call. = FALSE)
  }

  withCallingHandlers(
    glmnet::cv.glmnet(
      x = x,
      y = y,
      family = "multinomial",
      alpha = RIDGE_ALPHA,
      type.measure = "class",
      foldid = foldid,
      standardize = TRUE
    ),
    warning = function(w) {
      if (grepl("one multinomial or binomial class has fewer than 8", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

multiclass_log_loss <- function(truth, probabilities, cluster_levels) {
  eps <- 1e-15
  truth <- as.character(truth)
  row_index <- seq_along(truth)
  class_index <- match(truth, cluster_levels)
  selected_probabilities <- probabilities[cbind(row_index, class_index)]
  selected_probabilities <- pmin(pmax(selected_probabilities, eps), 1 - eps)
  -mean(log(selected_probabilities))
}

build_metrics <- function(data, cluster_levels) {
  truth <- factor(data$true_pam_k3, levels = cluster_levels)
  predicted <- factor(data$predicted_pam_k3, levels = cluster_levels)
  confusion <- table(truth, predicted)

  recalls <- diag(confusion) / rowSums(confusion)
  precisions <- diag(confusion) / colSums(confusion)
  f1 <- 2 * precisions * recalls / (precisions + recalls)
  f1[!is.finite(f1)] <- 0

  probabilities <- data %>%
    select(all_of(paste0("prob_cluster_", cluster_levels))) %>%
    as.matrix()

  tibble::tibble(
    n_observations = nrow(data),
    n_patients = dplyr::n_distinct(data$patient_id),
    n_clusters = length(cluster_levels),
    min_cluster_n = min(as.integer(table(truth))),
    accuracy = mean(truth == predicted),
    balanced_accuracy = mean(recalls, na.rm = TRUE),
    macro_f1 = mean(f1),
    multiclass_log_loss = multiclass_log_loss(truth, probabilities, cluster_levels),
    majority_class = names(which.max(table(truth))),
    majority_class_accuracy = max(table(truth)) / length(truth)
  )
}

build_auc_table <- function(data, cluster_levels) {
  purrr::map_dfr(
    cluster_levels,
    function(cluster_level) {
      truth_binary <- as.integer(as.character(data$true_pam_k3) == cluster_level)
      probability <- data[[paste0("prob_cluster_", cluster_level)]]

      auc_value <- if (length(unique(truth_binary)) < 2) {
        NA_real_
      } else {
        as.numeric(pROC::auc(pROC::roc(truth_binary, probability, quiet = TRUE)))
      }

      tibble::tibble(
        class = cluster_level,
        one_vs_rest_auc = auc_value
      )
    }
  )
}

add_predicted_class <- function(data, cluster_levels) {
  probability_columns <- paste0("prob_cluster_", cluster_levels)
  probability_matrix <- data %>%
    select(all_of(probability_columns)) %>%
    as.matrix()

  data %>%
    mutate(
      predicted_pam_k3 = cluster_levels[max.col(probability_matrix, ties.method = "first")],
      correct = .data$predicted_pam_k3 == as.character(.data$true_pam_k3)
    )
}

build_window_feature_table <- function(analysis_windows, seizure_events) {
  if (nrow(analysis_windows) == 0) {
    return(tibble())
  }

  week_panel <- analysis_windows %>%
    select("window_id", "patient_id", "horizon_weeks", "window_start_date") %>%
    group_by(.data$window_id, .data$patient_id, .data$horizon_weeks, .data$window_start_date) %>%
    group_modify(~ tibble::tibble(week_index = seq_len(unique(.y$horizon_weeks)))) %>%
    ungroup() %>%
    mutate(
      week_start_date = .data$window_start_date + (.data$week_index - 1L) * 7L,
      week_end_date = .data$week_start_date + 6L
    )

  window_events <- seizure_events %>%
    inner_join(
      analysis_windows %>% select("window_id", "patient_id", "window_start_date", "window_end_date"),
      by = "patient_id",
      relationship = "many-to-many"
    ) %>%
    filter(
      .data$event_date >= .data$window_start_date,
      .data$event_date <= .data$window_end_date
    ) %>%
    mutate(
      days_since_window_start = as.integer(.data$event_date - .data$window_start_date),
      week_index = as.integer(floor(.data$days_since_window_start / 7L) + 1L),
      during_sleep_known = .data$during_sleep %in% c("yes", "no", "true", "false"),
      during_sleep_yes = .data$during_sleep %in% c("yes", "true")
    )

  weekly_counts <- week_panel %>%
    left_join(
      window_events %>%
        count(.data$window_id, .data$week_index, name = "weekly_seizure_count"),
      by = c("window_id", "week_index")
    ) %>%
    mutate(weekly_seizure_count = tidyr::replace_na(.data$weekly_seizure_count, 0L))

  weekly_features <- weekly_counts %>%
    group_by(.data$window_id) %>%
    summarise(
      total_seizures = sum(.data$weekly_seizure_count),
      mean_weekly_seizures = mean(.data$weekly_seizure_count),
      median_weekly_seizures = stats::median(.data$weekly_seizure_count),
      max_weekly_seizures = max(.data$weekly_seizure_count),
      sd_weekly_seizures = safe_sd(.data$weekly_seizure_count),
      iqr_weekly_seizures = stats::IQR(.data$weekly_seizure_count),
      proportion_zero_seizure_weeks = mean(.data$weekly_seizure_count == 0),
      .groups = "drop"
    )

  event_features <- window_events %>%
    arrange(.data$window_id, .data$event_datetime) %>%
    group_by(.data$window_id) %>%
    mutate(
      interseizure_interval_days = as.numeric(
        difftime(.data$event_datetime, lag(.data$event_datetime), units = "days")
      )
    ) %>%
    summarise(
      first_seizure_day = min(.data$days_since_window_start) + 1L,
      last_seizure_day = max(.data$days_since_window_start) + 1L,
      mean_interseizure_interval_days = safe_mean(
        .data$interseizure_interval_days,
        default = as.integer(first(.data$window_end_date - .data$window_start_date + 1L))
      ),
      n_seizure_types = dplyr::n_distinct(.data$seizure_type[!is.na(.data$seizure_type)]),
      mean_duration_seconds = safe_mean(.data$duration_seconds),
      max_duration_seconds = safe_max(.data$duration_seconds),
      proportion_during_sleep_yes = if (sum(.data$during_sleep_known) == 0) {
        0
      } else {
        mean(.data$during_sleep_yes[.data$during_sleep_known])
      },
      during_sleep_known_proportion = mean(.data$during_sleep_known),
      .groups = "drop"
    )

  analysis_windows %>%
    left_join(weekly_features, by = "window_id") %>%
    left_join(event_features, by = "window_id") %>%
    mutate(
      across(
        all_of(c(
          "first_seizure_day",
          "last_seizure_day",
          "mean_interseizure_interval_days",
          "n_seizure_types",
          "mean_duration_seconds",
          "max_duration_seconds",
          "proportion_during_sleep_yes",
          "during_sleep_known_proportion"
        )),
        ~ tidyr::replace_na(.x, 0)
      ),
      first_seizure_day = if_else(.data$total_seizures == 0, .data$horizon_days, .data$first_seizure_day),
      mean_interseizure_interval_days = if_else(
        .data$total_seizures < 2,
        .data$horizon_days,
        .data$mean_interseizure_interval_days
      ),
      seizure_rate_per_28_days = .data$total_seizures / .data$horizon_days * 28,
      first_seizure_day_fraction = .data$first_seizure_day / .data$horizon_days,
      last_seizure_day_fraction = .data$last_seizure_day / .data$horizon_days,
      log1p_total_seizures = log1p(.data$total_seizures),
      log1p_seizure_rate_per_28_days = log1p(.data$seizure_rate_per_28_days),
      log1p_mean_weekly_seizures = log1p(.data$mean_weekly_seizures),
      log1p_median_weekly_seizures = log1p(.data$median_weekly_seizures),
      log1p_max_weekly_seizures = log1p(.data$max_weekly_seizures),
      log1p_sd_weekly_seizures = log1p(.data$sd_weekly_seizures),
      log1p_iqr_weekly_seizures = log1p(.data$iqr_weekly_seizures),
      log1p_mean_interseizure_interval_days = log1p(.data$mean_interseizure_interval_days),
      log1p_mean_duration_seconds = log1p(.data$mean_duration_seconds),
      log1p_max_duration_seconds = log1p(.data$max_duration_seconds)
    )
}

build_windows <- function(patient_windows, seizure_events, cluster_lookup) {
  if (max(patient_windows$observed) < 7 * max(HORIZON_WEEKS))
    stop("Insufficient follow-up for the longest configured horizon.")
  rolling_windows <- purrr::map_dfr(
    HORIZON_WEEKS,
    function(horizon_value) {
      horizon_week_count <- as.integer(horizon_value)
      horizon_days <- as.integer(horizon_week_count * 7L)

      patient_windows %>%
        mutate(
          horizon_weeks = horizon_week_count,
          horizon_days = horizon_days,
          observed_days = as.integer(.data$study_end_date - .data$study_start_date + 1L),
          last_window_start_date = .data$study_end_date - horizon_days + 1L
        ) %>%
        filter(
          .data$observed_days >= horizon_days,
          .data$last_window_start_date >= .data$study_start_date
        ) %>%
        rowwise() %>%
        mutate(
          window_start_date = list(seq(
            from = .data$study_start_date,
            to = .data$last_window_start_date,
            by = paste(ROLLING_STEP_DAYS, "days")
          ))
        ) %>%
        ungroup() %>%
        select(
          "patient_id",
          "horizon_weeks",
          "horizon_days",
          "observed_days",
          "window_start_date"
        ) %>%
        tidyr::unnest("window_start_date") %>%
        group_by(.data$patient_id, .data$horizon_weeks) %>%
        arrange(.data$window_start_date, .by_group = TRUE) %>%
        mutate(
          period_index = row_number(),
          window_end_date = .data$window_start_date + .data$horizon_days - 1L,
          window_id = paste(.data$patient_id, .data$horizon_weeks, .data$period_index, sep = "__")
        ) %>%
        ungroup()
    }
  ) %>%
    select(
      "window_id",
      "patient_id",
      "horizon_weeks",
      "horizon_days",
      "period_index",
      "window_start_date",
      "window_end_date",
      "observed_days"
    ) %>%
    arrange(.data$horizon_weeks, .data$patient_id, .data$period_index)

  rolling_feature_table <- build_window_feature_table(rolling_windows, seizure_events) %>%
    inner_join(cluster_lookup, by = "patient_id") %>%
    arrange(.data$horizon_weeks, .data$patient_id, .data$period_index)

  if (nrow(rolling_feature_table) == 0) {
    stop("No rolling windows were available for the requested horizons.", call. = FALSE)
  }

  rolling_feature_table
}

classify_windows <- function(rolling_feature_table, MODEL_FEATURES, seed) {
  cluster_levels <- as.character(1:3)
  set.seed(seed)
  rolling_prediction_table <- purrr::map_dfr(
    HORIZON_WEEKS,
    function(horizon_weeks) {
      horizon_data <- rolling_feature_table %>%
        filter(.data$horizon_weeks == !!horizon_weeks) %>%
        mutate(pam_k3 = factor(as.character(.data$pam_k3), levels = cluster_levels)) %>%
        arrange(.data$patient_id, .data$period_index)

      if (n_distinct(horizon_data$pam_k3) < length(cluster_levels)) {
        stop("Rolling horizon ", horizon_weeks, " weeks does not contain all cluster classes.", call. = FALSE)
      }

      purrr::map_dfr(
        sort(unique(horizon_data$patient_id)),
        function(test_patient_id) {
          training_data <- horizon_data %>%
            filter(.data$patient_id != test_patient_id)
          test_data <- horizon_data %>%
            filter(.data$patient_id == test_patient_id)

          if (n_distinct(training_data$pam_k3) < length(cluster_levels)) {
            stop(
              "Training data for held-out patient ",
              test_patient_id,
              " at horizon ",
              horizon_weeks,
              " weeks does not contain all cluster classes.",
              call. = FALSE
            )
          }

          x_train <- training_data %>% select(all_of(MODEL_FEATURES)) %>% as.matrix()
          y_train <- factor(as.character(training_data$pam_k3), levels = cluster_levels)
          x_test <- test_data %>% select(all_of(MODEL_FEATURES)) %>% as.matrix()

          cv_fit <- fit_cv_ridge_multinomial(x_train, y_train)
          probability_array <- predict(cv_fit, newx = x_test, s = "lambda.min", type = "response")
          predicted_classes <- dimnames(probability_array)[[2]]
          probability_matrix <- matrix(
            0,
            nrow = nrow(test_data),
            ncol = length(cluster_levels),
            dimnames = list(NULL, cluster_levels)
          )
          probability_matrix[, predicted_classes] <- probability_array[, predicted_classes, 1, drop = FALSE]

          test_data %>%
            transmute(
              horizon_weeks = .data$horizon_weeks,
              window_id = .data$window_id,
              patient_id = .data$patient_id,
              period_index = .data$period_index,
              window_start_date = .data$window_start_date,
              window_end_date = .data$window_end_date,
              true_pam_k3 = as.character(.data$pam_k3),
              lambda_min = as.numeric(cv_fit$lambda.min),
              lambda_1se = as.numeric(cv_fit$lambda.1se)
            ) %>%
            bind_cols(
              as_tibble(probability_matrix, .name_repair = ~ paste0("prob_cluster_", .x))
            ) %>%
            add_predicted_class(cluster_levels)
        }
      )
    }
  )

  probability_columns <- paste0("prob_cluster_", cluster_levels)
  rolling_patient_prediction_table <- rolling_prediction_table %>%
    group_by(.data$horizon_weeks, .data$patient_id, .data$true_pam_k3) %>%
    summarise(
      n_windows = n(),
      first_window_start_date = min(.data$window_start_date),
      last_window_end_date = max(.data$window_end_date),
      across(all_of(probability_columns), mean),
      .groups = "drop"
    ) %>%
    add_predicted_class(cluster_levels) %>%
    arrange(.data$horizon_weeks, .data$patient_id)

  list(windows = rolling_prediction_table, participants = rolling_patient_prediction_table)
}

compare_models <- function(data, assignments, predictors) {
  features <- build_windows(data$windows, data$events, select(assignments, patient_id, pam_k3))
  diary <- MODEL_FEATURES
  if (!data$timed) {
    diary <- setdiff(diary, "log1p_mean_interseizure_interval_days")
    features$log1p_mean_interseizure_interval_days <- features$mean_interseizure_interval_days <- NULL
    message("Incomplete times: omitting the interval feature.")
  }
  models <- list(diary = diary)
  if (!is.null(predictors)) {
    numeric_names <- names(select(predictors, where(is.numeric)))
    targets <- if (is.null(COMBINED_COLUMNS)) numeric_names else COMBINED_COLUMNS
    if (is.null(COMBINED_COLUMNS) && all(TARGETED_REGISTRY_SOURCE_COLUMNS %in% numeric_names)) {
      targets <- REGISTRY_MODEL_FEATURES
    }
    study_set <- identical(targets, REGISTRY_MODEL_FEATURES) && all(TARGETED_REGISTRY_SOURCE_COLUMNS %in% numeric_names)
    if (!study_set && !all(targets %in% numeric_names)) stop("Combined predictors must be numeric columns.")
    clinical <- predictors %>% mutate(across(where(is.numeric), function(x) {
      replace_na(as.numeric(x), if (all(is.na(x))) 0 else median(x, na.rm = TRUE))
    }))
    design <- model.matrix(~ ., select(clinical, -patient_id))[, -1, drop = FALSE]
    colnames(design) <- paste0("clinical_", colnames(design))
    if (ncol(design) < 2) stop("glmnet requires at least two baseline design columns.")
    models$clinical <- colnames(design)
    features <- left_join(features, bind_cols(select(clinical, patient_id), as_tibble(design)), by = "patient_id")
    if (length(targets)) {
      targeted <- if (study_set) prepare_targeted_registry_features(predictors) else predictors
      targeted <- targeted %>% select(patient_id, all_of(targets)) %>%
        mutate(across(all_of(targets), ~ replace_na(.x, 0))) %>%
        rename_with(~ paste0("target_", .x), all_of(targets))
      features <- left_join(features, targeted, by = "patient_id")
      models$combined <- c(diary, names(targeted)[-1])
    }
  }
  results <- imap(models, function(columns, model) {
    message("Classifying windows: ", model)
    classify_windows(features, columns, if (model == "diary") DIARY_SEED else CLINICAL_SEED)
  })
  participants <- map_dfr(results, "participants", .id = "model")
  windows <- map_dfr(results, "windows", .id = "model")
  metrics <- function(x) x %>% group_by(model, horizon_weeks) %>%
    group_modify(~ build_metrics(.x, as.character(1:3))) %>% ungroup()
  list(features = features, predictors = setNames(stack(models), c("feature", "model")), participants = participants, windows = windows,
       performance = metrics(participants), window_metrics = metrics(windows),
       confusion = count(participants, model, horizon_weeks, true_pam_k3, predicted_pam_k3),
       auc = windows %>% group_by(model, horizon_weeks) %>%
         group_modify(~ build_auc_table(.x, as.character(1:3))) %>% ungroup())
}

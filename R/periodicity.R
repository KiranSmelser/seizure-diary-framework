autocorrelation_by_lag <- function(seizure_count, min_lag_days, max_lag_days) {
  seizure_count <- as.numeric(seizure_count)
  n_days <- length(seizure_count)
  max_lag <- min(max_lag_days, n_days - 1L)

  if (max_lag < min_lag_days) {
    return(tibble::tibble(lag_days = integer(), autocorrelation = numeric()))
  }

  lag_sequence <- seq.int(min_lag_days, max_lag)

  centered_counts <- seizure_count - mean(seizure_count, na.rm = TRUE)
  denominator <- sum(centered_counts^2)

  if (!is.finite(denominator) || denominator <= 0) {
    return(tibble::tibble(
      lag_days = lag_sequence,
      autocorrelation = rep(NA_real_, length(lag_sequence))
    ))
  }

  tibble::tibble(
    lag_days = lag_sequence,
    autocorrelation = purrr::map_dbl(.data$lag_days, function(lag_days) {
      numerator <- sum(
        centered_counts[seq_len(n_days - lag_days)] *
          centered_counts[(lag_days + 1L):n_days]
      )
      numerator / denominator
    })
  )
}

strongest_lags <- function(lag_results) {
  finite_lags <- lag_results %>%
    dplyr::filter(is.finite(.data$autocorrelation))

  if (nrow(finite_lags) == 0) {
    return(tibble::tibble(
      strongest_lag_days = NA_integer_,
      strongest_autocorrelation = NA_real_,
      strongest_positive_lag_days = NA_integer_,
      strongest_positive_autocorrelation = NA_real_
    ))
  }

  strongest <- finite_lags %>%
    dplyr::arrange(dplyr::desc(.data$autocorrelation), .data$lag_days) %>%
    dplyr::slice(1L)

  strongest_positive <- finite_lags %>%
    dplyr::filter(.data$autocorrelation > 0) %>%
    dplyr::arrange(dplyr::desc(.data$autocorrelation), .data$lag_days) %>%
    dplyr::slice(1L)

  tibble::tibble(
    strongest_lag_days = strongest$lag_days[[1]],
    strongest_autocorrelation = strongest$autocorrelation[[1]],
    strongest_positive_lag_days = if (nrow(strongest_positive) > 0) strongest_positive$lag_days[[1]] else NA_integer_,
    strongest_positive_autocorrelation = if (nrow(strongest_positive) > 0) strongest_positive$autocorrelation[[1]] else NA_real_
  )
}

max_positive_autocorrelation <- function(seizure_count, min_lag_days, max_lag_days) {
  lag_results <- autocorrelation_by_lag(seizure_count, min_lag_days, max_lag_days)
  positive_values <- lag_results$autocorrelation[
    is.finite(lag_results$autocorrelation) & lag_results$autocorrelation > 0
  ]

  if (length(positive_values) == 0) {
    return(NA_real_)
  }

  max(positive_values)
}

permute_counts_within_segments <- function(seizure_count, segment_id) {
  permuted <- seizure_count
  segment_levels <- unique(segment_id)

  for (segment_value in segment_levels) {
    index <- which(segment_id == segment_value)
    permuted[index] <- sample(seizure_count[index], length(index), replace = FALSE)
  }

  permuted
}

patient_periodicity_test <- function(patient_daily_data) {
  seizure_count <- patient_daily_data$seizure_count
  segment_id <- patient_daily_data$segment_id
  observed_lags <- autocorrelation_by_lag(seizure_count, MIN_LAG_DAYS, MAX_LAG_DAYS)
  observed_strongest <- strongest_lags(observed_lags)

  base_summary <- tibble::tibble(
    observed_days = nrow(patient_daily_data),
    observed_seizure_days = sum(patient_daily_data$seizure_day),
    observed_seizure_events = sum(seizure_count),
    n_segments = dplyr::n_distinct(segment_id),
    segment_sources = paste(sort(unique(patient_daily_data$segment_source)), collapse = ";"),
    min_lag_days = MIN_LAG_DAYS,
    max_lag_days = MAX_LAG_DAYS,
    lags_tested = nrow(observed_lags),
    permutation_replicates = ACF_REPS
  ) %>%
    dplyr::bind_cols(observed_strongest)

  if (sum(seizure_count) == 0) {
    return(base_summary %>%
      dplyr::mutate(
        valid_permutation_replicates = 0L,
        null_max_positive_autocorrelation_mean = NA_real_,
        null_max_positive_autocorrelation_lower_95 = NA_real_,
        null_max_positive_autocorrelation_upper_95 = NA_real_,
        p_value = NA_real_,
        analysis_status = "not_run_no_seizure_events"
      ))
  }

  if (!is.finite(stats::sd(seizure_count)) || stats::sd(seizure_count) == 0) {
    return(base_summary %>%
      dplyr::mutate(
        valid_permutation_replicates = 0L,
        null_max_positive_autocorrelation_mean = NA_real_,
        null_max_positive_autocorrelation_lower_95 = NA_real_,
        null_max_positive_autocorrelation_upper_95 = NA_real_,
        p_value = NA_real_,
        analysis_status = "not_run_no_count_variation"
      ))
  }

  observed_statistic <- observed_strongest$strongest_positive_autocorrelation[[1]]

  if (!is.finite(observed_statistic)) {
    return(base_summary %>%
      dplyr::mutate(
        valid_permutation_replicates = 0L,
        null_max_positive_autocorrelation_mean = NA_real_,
        null_max_positive_autocorrelation_lower_95 = NA_real_,
        null_max_positive_autocorrelation_upper_95 = NA_real_,
        p_value = NA_real_,
        analysis_status = "not_run_no_positive_autocorrelation"
      ))
  }

  null_statistics <- purrr::map_dbl(seq_len(ACF_REPS), function(replicate_id) {
    permuted_counts <- permute_counts_within_segments(seizure_count, segment_id)
    max_positive_autocorrelation(permuted_counts, MIN_LAG_DAYS, MAX_LAG_DAYS)
  })
  valid_null_statistics <- null_statistics[is.finite(null_statistics)]
  valid_count <- length(valid_null_statistics)

  base_summary %>%
    dplyr::mutate(
      valid_permutation_replicates = valid_count,
      null_max_positive_autocorrelation_mean = if (valid_count > 0) mean(valid_null_statistics) else NA_real_,
      null_max_positive_autocorrelation_lower_95 = if (valid_count > 0) as.numeric(stats::quantile(valid_null_statistics, probs = 0.025, names = FALSE)) else NA_real_,
      null_max_positive_autocorrelation_upper_95 = if (valid_count > 0) as.numeric(stats::quantile(valid_null_statistics, probs = 0.975, names = FALSE)) else NA_real_,
      p_value = dplyr::if_else(
        valid_count > 0,
        (1 + sum(valid_null_statistics >= observed_statistic)) / (1 + valid_count),
        NA_real_
      ),
      analysis_status = dplyr::if_else(valid_count > 0, "ok", "not_run_no_valid_permutations")
    )
}


test_periodicity <- function(daily_panel_segmented, patient_windows) {
  set.seed(ACF_SEED)

  patient_results <- daily_panel_segmented %>%
    dplyr::group_by(.data$patient_id) %>%
    dplyr::group_modify(function(patient_data, patient_key) {
      patient_periodicity_test(patient_data)
    }) %>%
    dplyr::ungroup() %>%
    dplyr::left_join(patient_windows, by = "patient_id") %>%
    dplyr::mutate(
      q_value = NA_real_,
      significant = FALSE
    ) %>%
    dplyr::relocate(
      "patient_id",
      "study_start_date",
      "study_end_date",
      "observed_days",
      "observed_seizure_days",
      "observed_seizure_events",
      "n_segments",
      "segment_sources"
    )

  valid_p_values <- is.finite(patient_results$p_value)
  patient_results$q_value[valid_p_values] <- stats::p.adjust(
    patient_results$p_value[valid_p_values],
    method = "BH"
  )
  patient_results$significant <- !is.na(patient_results$q_value) & patient_results$q_value < ALPHA

  lag_results <- daily_panel_segmented %>%
    dplyr::group_by(.data$patient_id) %>%
    dplyr::group_modify(function(patient_data, patient_key) {
      autocorrelation_by_lag(patient_data$seizure_count, MIN_LAG_DAYS, MAX_LAG_DAYS)
    }) %>%
    dplyr::ungroup() %>%
    dplyr::left_join(
      patient_results %>%
        dplyr::select(
          "patient_id",
          "strongest_positive_lag_days",
          "strongest_positive_autocorrelation",
          "p_value",
          "q_value",
          "significant",
          "analysis_status"
        ),
      by = "patient_id"
    ) %>%
    dplyr::mutate(
      selected_strongest_positive_lag = .data$lag_days == .data$strongest_positive_lag_days
    ) %>%
    dplyr::relocate("patient_id", "lag_days", "autocorrelation")

  list(periodicity = patient_results, lags = lag_results)
}

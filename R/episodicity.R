build_clumps <- function(patient_daily_data, tau_days) {
  seizure_days <- patient_daily_data %>%
    dplyr::filter(.data$seizure_count > 0) %>%
    dplyr::arrange(.data$date) %>%
    dplyr::select("date", "seizure_count")

  if (nrow(seizure_days) == 0) {
    return(tibble::tibble(
      tau_days = integer(),
      clump_id = integer(),
      clump_start_date = as.Date(character()),
      clump_end_date = as.Date(character()),
      clump_duration_days = integer(),
      clump_seizure_days = integer(),
      clump_events = integer()
    ))
  }

  starts_new_clump <- c(TRUE, as.integer(diff(seizure_days$date)) > tau_days)

  seizure_days %>%
    dplyr::mutate(clump_id = cumsum(starts_new_clump)) %>%
    dplyr::group_by(.data$clump_id) %>%
    dplyr::summarise(
      tau_days = tau_days,
      clump_start_date = min(.data$date),
      clump_end_date = max(.data$date),
      clump_duration_days = as.integer(.data$clump_end_date - .data$clump_start_date + 1L),
      clump_seizure_days = dplyr::n(),
      clump_events = sum(.data$seizure_count),
      .groups = "drop"
    ) %>%
    dplyr::relocate("tau_days", "clump_id")
}

clump_summary_vector <- function(seizure_count, dates, tau_days) {
  seizure_count <- as.integer(seizure_count)
  seizure_day_index <- which(seizure_count > 0L)
  observed_days <- length(seizure_count)
  total_seizure_events <- sum(seizure_count)
  total_seizure_days <- length(seizure_day_index)

  if (total_seizure_days == 0L) {
    return(c(
      tau_days = tau_days,
      observed_days = observed_days,
      observed_seizure_days = 0,
      observed_seizure_events = 0,
      n_clumps = 0,
      clumps_per_28_days = 0,
      n_multi_event_clumps = 0,
      n_multi_day_clumps = 0,
      max_clump_events = 0,
      median_clump_events = NA_real_,
      mean_clump_events = NA_real_,
      max_clump_seizure_days = 0,
      max_clump_duration_days = 0,
      seizures_in_multi_event_clumps = 0,
      fraction_events_in_multi_event_clumps = NA_real_,
      seizure_days_in_multi_day_clumps = 0,
      fraction_seizure_days_in_multi_day_clumps = NA_real_,
      max_event_concentration = NA_real_,
      median_inter_clump_start_gap_days = NA_real_,
      mean_inter_clump_start_gap_days = NA_real_
    ))
  }

  seizure_dates <- dates[seizure_day_index]
  new_clump_starts <- c(1L, which(as.integer(diff(seizure_dates)) > tau_days) + 1L)
  clump_ends <- c(new_clump_starts[-1L] - 1L, length(seizure_day_index))
  n_clumps <- length(new_clump_starts)

  clump_events <- vapply(seq_len(n_clumps), function(clump_index) {
    start <- new_clump_starts[[clump_index]]
    end <- clump_ends[[clump_index]]
    sum(seizure_count[seizure_day_index[start:end]])
  }, numeric(1))
  clump_seizure_days <- clump_ends - new_clump_starts + 1L
  clump_duration_days <- as.integer(seizure_dates[clump_ends] - seizure_dates[new_clump_starts] + 1L)
  inter_clump_start_gaps <- as.integer(diff(seizure_dates[new_clump_starts]))
  seizures_in_multi_event_clumps <- sum(clump_events[clump_events >= 2L])
  seizure_days_in_multi_day_clumps <- sum(clump_seizure_days[clump_seizure_days >= 2L])

  c(
    tau_days = tau_days,
    observed_days = observed_days,
    observed_seizure_days = total_seizure_days,
    observed_seizure_events = total_seizure_events,
    n_clumps = n_clumps,
    clumps_per_28_days = ifelse(observed_days > 0, STANDARD_MONTH_DAYS * n_clumps / observed_days, NA_real_),
    n_multi_event_clumps = sum(clump_events >= 2L),
    n_multi_day_clumps = sum(clump_seizure_days >= 2L),
    max_clump_events = max(clump_events),
    median_clump_events = stats::median(clump_events),
    mean_clump_events = mean(clump_events),
    max_clump_seizure_days = max(clump_seizure_days),
    max_clump_duration_days = max(clump_duration_days),
    seizures_in_multi_event_clumps = seizures_in_multi_event_clumps,
    fraction_events_in_multi_event_clumps = ifelse(
      total_seizure_events > 0,
      seizures_in_multi_event_clumps / total_seizure_events,
      NA_real_
    ),
    seizure_days_in_multi_day_clumps = seizure_days_in_multi_day_clumps,
    fraction_seizure_days_in_multi_day_clumps = ifelse(
      total_seizure_days > 0,
      seizure_days_in_multi_day_clumps / total_seizure_days,
      NA_real_
    ),
    max_event_concentration = ifelse(
      total_seizure_events > 0,
      max(clump_events) / total_seizure_events,
      NA_real_
    ),
    median_inter_clump_start_gap_days = ifelse(
      length(inter_clump_start_gaps) > 0,
      stats::median(inter_clump_start_gaps),
      NA_real_
    ),
    mean_inter_clump_start_gap_days = ifelse(
      length(inter_clump_start_gaps) > 0,
      mean(inter_clump_start_gaps),
      NA_real_
    )
  )
}

clump_statistics <- function(patient_daily_data, tau_days) {
  tibble::as_tibble_row(clump_summary_vector(
    seizure_count = patient_daily_data$seizure_count,
    dates = patient_daily_data$date,
    tau_days = tau_days
  ))
}

summarise_null_metric <- function(null_values, observed_value) {
  valid_values <- null_values[is.finite(null_values)]
  valid_count <- length(valid_values)

  tibble::tibble(
    valid_permutation_replicates = valid_count,
    null_mean = if (valid_count > 0) mean(valid_values) else NA_real_,
    null_lower_95 = if (valid_count > 0) as.numeric(stats::quantile(valid_values, probs = 0.025, names = FALSE)) else NA_real_,
    null_upper_95 = if (valid_count > 0) as.numeric(stats::quantile(valid_values, probs = 0.975, names = FALSE)) else NA_real_,
    p_value = if (valid_count > 0 && is.finite(observed_value)) {
      (1 + sum(valid_values >= observed_value)) / (1 + valid_count)
    } else {
      NA_real_
    }
  )
}

patient_episodicity_test <- function(patient_daily_data) {
  observed <- purrr::map_dfr(TAU_DAYS, ~ clump_statistics(patient_daily_data, .x))

  base_summary <- observed %>%
    dplyr::mutate(
      n_segments = dplyr::n_distinct(patient_daily_data$segment_id),
      segment_sources = paste(sort(unique(patient_daily_data$segment_source)), collapse = ";"),
      primary_tau = .data$tau_days == PRIMARY_TAU_DAYS,
      permutation_replicates = CLUMP_REPS
    )

  if (sum(patient_daily_data$seizure_count) == 0) {
    return(base_summary %>%
      dplyr::mutate(
        valid_permutation_replicates = 0L,
        null_max_clump_events_mean = NA_real_,
        null_max_clump_events_lower_95 = NA_real_,
        null_max_clump_events_upper_95 = NA_real_,
        p_value_max_clump_events = NA_real_,
        null_fraction_events_in_multi_event_clumps_mean = NA_real_,
        null_fraction_events_in_multi_event_clumps_lower_95 = NA_real_,
        null_fraction_events_in_multi_event_clumps_upper_95 = NA_real_,
        p_value_fraction_events_in_multi_event_clumps = NA_real_,
        null_max_clump_duration_days_mean = NA_real_,
        null_max_clump_duration_days_lower_95 = NA_real_,
        null_max_clump_duration_days_upper_95 = NA_real_,
        p_value_max_clump_duration_days = NA_real_,
        analysis_status = "not_run_no_seizure_events"
      ))
  }

  if (sum(patient_daily_data$seizure_count) < 2L) {
    return(base_summary %>%
      dplyr::mutate(
        valid_permutation_replicates = 0L,
        null_max_clump_events_mean = NA_real_,
        null_max_clump_events_lower_95 = NA_real_,
        null_max_clump_events_upper_95 = NA_real_,
        p_value_max_clump_events = NA_real_,
        null_fraction_events_in_multi_event_clumps_mean = NA_real_,
        null_fraction_events_in_multi_event_clumps_lower_95 = NA_real_,
        null_fraction_events_in_multi_event_clumps_upper_95 = NA_real_,
        p_value_fraction_events_in_multi_event_clumps = NA_real_,
        null_max_clump_duration_days_mean = NA_real_,
        null_max_clump_duration_days_lower_95 = NA_real_,
        null_max_clump_duration_days_upper_95 = NA_real_,
        p_value_max_clump_duration_days = NA_real_,
        analysis_status = "not_run_fewer_than_two_seizure_events"
      ))
  }

  null_max_clump_events <- matrix(NA_real_, nrow = CLUMP_REPS, ncol = length(TAU_DAYS))
  null_fraction_events <- matrix(NA_real_, nrow = CLUMP_REPS, ncol = length(TAU_DAYS))
  null_max_duration <- matrix(NA_real_, nrow = CLUMP_REPS, ncol = length(TAU_DAYS))

  for (replicate_id in seq_len(CLUMP_REPS)) {
    permuted_counts <- permute_counts_within_segments(
      patient_daily_data$seizure_count,
      patient_daily_data$segment_id
    )

    for (tau_index in seq_along(TAU_DAYS)) {
      summary_vector <- clump_summary_vector(
        seizure_count = permuted_counts,
        dates = patient_daily_data$date,
        tau_days = TAU_DAYS[[tau_index]]
      )
      null_max_clump_events[replicate_id, tau_index] <- summary_vector[["max_clump_events"]]
      null_fraction_events[replicate_id, tau_index] <- summary_vector[["fraction_events_in_multi_event_clumps"]]
      null_max_duration[replicate_id, tau_index] <- summary_vector[["max_clump_duration_days"]]
    }
  }

  permutation_summary <- purrr::map_dfr(TAU_DAYS, function(tau_days_value) {
    tau_index <- match(tau_days_value, TAU_DAYS)
    observed_row <- observed %>%
      dplyr::filter(.data$tau_days == tau_days_value)

    max_clump_events_summary <- summarise_null_metric(
      null_max_clump_events[, tau_index],
      observed_row$max_clump_events[[1]]
    )
    fraction_events_summary <- summarise_null_metric(
      null_fraction_events[, tau_index],
      observed_row$fraction_events_in_multi_event_clumps[[1]]
    )
    max_duration_summary <- summarise_null_metric(
      null_max_duration[, tau_index],
      observed_row$max_clump_duration_days[[1]]
    )

    tibble::tibble(
      tau_days = tau_days_value,
      valid_permutation_replicates = max_clump_events_summary$valid_permutation_replicates[[1]],
      null_max_clump_events_mean = max_clump_events_summary$null_mean[[1]],
      null_max_clump_events_lower_95 = max_clump_events_summary$null_lower_95[[1]],
      null_max_clump_events_upper_95 = max_clump_events_summary$null_upper_95[[1]],
      p_value_max_clump_events = max_clump_events_summary$p_value[[1]],
      null_fraction_events_in_multi_event_clumps_mean = fraction_events_summary$null_mean[[1]],
      null_fraction_events_in_multi_event_clumps_lower_95 = fraction_events_summary$null_lower_95[[1]],
      null_fraction_events_in_multi_event_clumps_upper_95 = fraction_events_summary$null_upper_95[[1]],
      p_value_fraction_events_in_multi_event_clumps = fraction_events_summary$p_value[[1]],
      null_max_clump_duration_days_mean = max_duration_summary$null_mean[[1]],
      null_max_clump_duration_days_lower_95 = max_duration_summary$null_lower_95[[1]],
      null_max_clump_duration_days_upper_95 = max_duration_summary$null_upper_95[[1]],
      p_value_max_clump_duration_days = max_duration_summary$p_value[[1]]
    )
  })

  base_summary %>%
    dplyr::left_join(permutation_summary, by = "tau_days") %>%
    dplyr::mutate(analysis_status = "ok")
}

test_clumps <- function(daily_panel_segmented, patient_windows, seizure_scope) {
  patient_results <- daily_panel_segmented %>%
    dplyr::group_by(.data$patient_id) %>%
    dplyr::group_modify(function(patient_data, patient_key) {
      patient_episodicity_test(patient_data)
    }) %>%
    dplyr::ungroup() %>%
    dplyr::left_join(patient_windows, by = "patient_id") %>%
    dplyr::mutate(seizure_scope = .env$seizure_scope) %>%
    dplyr::relocate(
      "seizure_scope",
      "patient_id",
      "study_start_date",
      "study_end_date",
      "tau_days",
      "primary_tau",
      "observed_days",
      "observed_seizure_days",
      "observed_seizure_events",
      "n_segments",
      "segment_sources"
    )

  observed_clumps <- daily_panel_segmented %>%
    dplyr::group_by(.data$patient_id) %>%
    dplyr::group_modify(function(patient_data, patient_key) {
      purrr::map_dfr(TAU_DAYS, ~ build_clumps(patient_data, .x))
    }) %>%
    dplyr::ungroup() %>%
    dplyr::left_join(patient_windows, by = "patient_id") %>%
    dplyr::mutate(seizure_scope = .env$seizure_scope) %>%
    dplyr::relocate(
      "seizure_scope",
      "patient_id",
      "study_start_date",
      "study_end_date",
      "tau_days"
    )

  list(
    patient_results = patient_results,
    observed_clumps = observed_clumps
  )
}

adjust_clumps <- function(scope_results) {
  patient_results <- purrr::map_dfr(scope_results, "patient_results") %>%
    dplyr::group_by(.data$seizure_scope) %>%
    dplyr::mutate(
      q_value_max_clump_events = stats::p.adjust(.data$p_value_max_clump_events, method = "BH"),
      q_value_fraction_events_in_multi_event_clumps = stats::p.adjust(
        .data$p_value_fraction_events_in_multi_event_clumps,
        method = "BH"
      ),
      q_value_max_clump_duration_days = stats::p.adjust(.data$p_value_max_clump_duration_days, method = "BH")
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      significant_max_clump_events = !is.na(.data$q_value_max_clump_events) & .data$q_value_max_clump_events < ALPHA,
      significant_fraction_events_in_multi_event_clumps = !is.na(.data$q_value_fraction_events_in_multi_event_clumps) &
        .data$q_value_fraction_events_in_multi_event_clumps < ALPHA,
      significant_max_clump_duration_days = !is.na(.data$q_value_max_clump_duration_days) &
        .data$q_value_max_clump_duration_days < ALPHA,
      significant_any_episodicity_metric = .data$significant_max_clump_events |
        .data$significant_fraction_events_in_multi_event_clumps |
        .data$significant_max_clump_duration_days

    )
  patient_results
}

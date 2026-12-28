make_post_seizure_exposure <- function(seizure_day, lag_start_days, lag_end_days) {
  exposure <- rep(FALSE, length(seizure_day))
  n_days <- length(seizure_day)

  for (lag_days in seq.int(lag_start_days, lag_end_days)) {
    if (lag_days < n_days) {
      exposure[(lag_days + 1L):n_days] <- exposure[(lag_days + 1L):n_days] | seizure_day[1L:(n_days - lag_days)]
    }
  }

  exposure
}

safe_risk_ratio <- function(exposed_risk, unexposed_risk) {
  dplyr::case_when(
    is.na(exposed_risk) | is.na(unexposed_risk) ~ NA_real_,
    exposed_risk == 0 & unexposed_risk == 0 ~ 1,
    exposed_risk > 0 & unexposed_risk == 0 ~ Inf,
    TRUE ~ exposed_risk / unexposed_risk
  )
}

window_statistic <- function(seizure_day, lag_start_days, lag_end_days) {
  exposure <- make_post_seizure_exposure(seizure_day, lag_start_days, lag_end_days)
  exposed_days <- sum(exposure)
  unexposed_days <- sum(!exposure)
  exposed_seizure_days <- sum(seizure_day & exposure)
  unexposed_seizure_days <- sum(seizure_day & !exposure)
  exposed_risk <- if (exposed_days > 0) exposed_seizure_days / exposed_days else NA_real_
  unexposed_risk <- if (unexposed_days > 0) unexposed_seizure_days / unexposed_days else NA_real_

  tibble::tibble(
    exposed_days = exposed_days,
    unexposed_days = unexposed_days,
    exposed_seizure_days = exposed_seizure_days,
    unexposed_seizure_days = unexposed_seizure_days,
    exposed_risk = exposed_risk,
    unexposed_risk = unexposed_risk,
    risk_difference = exposed_risk - unexposed_risk,
    risk_ratio = safe_risk_ratio(exposed_risk, unexposed_risk)
  )
}

risk_difference_statistic <- function(seizure_day, lag_start_days, lag_end_days) {
  exposure <- make_post_seizure_exposure(seizure_day, lag_start_days, lag_end_days)
  exposed_days <- sum(exposure)
  unexposed_days <- sum(!exposure)

  if (exposed_days == 0 || unexposed_days == 0) {
    return(NA_real_)
  }

  exposed_risk <- sum(seizure_day & exposure) / exposed_days
  unexposed_risk <- sum(seizure_day & !exposure) / unexposed_days
  exposed_risk - unexposed_risk
}

all_window_statistics <- function(seizure_day) {
  POST_SEIZURE_WINDOWS %>%
    dplyr::mutate(
      statistic = purrr::map2(
        .data$lag_start_days,
        .data$lag_end_days,
        ~ window_statistic(seizure_day, .x, .y)
      )
    ) %>%
    tidyr::unnest("statistic")
}

permute_within_segments <- function(seizure_day, segment_id) {
  permuted <- seizure_day
  segment_levels <- unique(segment_id)

  for (segment_value in segment_levels) {
    index <- which(segment_id == segment_value)
    permuted[index] <- sample(seizure_day[index], length(index), replace = FALSE)
  }

  permuted
}

patient_permutation_tests <- function(patient_daily_data) {
  observed <- all_window_statistics(patient_daily_data$seizure_day)
  seizure_day <- patient_daily_data$seizure_day
  segment_id <- patient_daily_data$segment_id

  if (sum(seizure_day) == 0) {
    return(observed %>%
      dplyr::mutate(
        permutation_replicates = RECURRENCE_REPS,
        valid_permutation_replicates = 0L,
        null_risk_difference_mean = NA_real_,
        null_risk_difference_lower_95 = NA_real_,
        null_risk_difference_upper_95 = NA_real_,
        p_value_increased_risk = NA_real_,
        p_value_decreased_risk = NA_real_,
        p_value_two_sided = NA_real_,
        analysis_status = "not_run_no_seizure_days"
      ))
  }

  permutation_risk_differences <- matrix(
    NA_real_,
    nrow = RECURRENCE_REPS,
    ncol = nrow(POST_SEIZURE_WINDOWS),
    dimnames = list(NULL, POST_SEIZURE_WINDOWS$window)
  )

  for (replicate_id in seq_len(RECURRENCE_REPS)) {
    permuted_seizure_day <- permute_within_segments(seizure_day, segment_id)

    for (window_index in seq_len(nrow(POST_SEIZURE_WINDOWS))) {
      permutation_risk_differences[replicate_id, window_index] <- risk_difference_statistic(
        permuted_seizure_day,
        POST_SEIZURE_WINDOWS$lag_start_days[[window_index]],
        POST_SEIZURE_WINDOWS$lag_end_days[[window_index]]
      )
    }
  }

  permutation_summary <- purrr::map_dfr(seq_len(nrow(POST_SEIZURE_WINDOWS)), function(window_index) {
    null_values <- permutation_risk_differences[, window_index]
    valid_values <- null_values[is.finite(null_values)]
    observed_value <- observed$risk_difference[[window_index]]
    valid_count <- length(valid_values)

    tibble::tibble(
      window = POST_SEIZURE_WINDOWS$window[[window_index]],
      valid_permutation_replicates = valid_count,
      null_risk_difference_mean = if (valid_count > 0) mean(valid_values) else NA_real_,
      null_risk_difference_lower_95 = if (valid_count > 0) as.numeric(stats::quantile(valid_values, probs = 0.025, names = FALSE)) else NA_real_,
      null_risk_difference_upper_95 = if (valid_count > 0) as.numeric(stats::quantile(valid_values, probs = 0.975, names = FALSE)) else NA_real_,
      permuted_greater_equal = if (valid_count > 0 && is.finite(observed_value)) sum(valid_values >= observed_value) else NA_integer_,
      permuted_less_equal = if (valid_count > 0 && is.finite(observed_value)) sum(valid_values <= observed_value) else NA_integer_
    )
  })

  observed %>%
    dplyr::left_join(permutation_summary, by = "window") %>%
    dplyr::mutate(
      permutation_replicates = RECURRENCE_REPS,
      p_value_increased_risk = dplyr::if_else(
        is.finite(.data$risk_difference) & .data$valid_permutation_replicates > 0,
        (1 + .data$permuted_greater_equal) / (1 + .data$valid_permutation_replicates),
        NA_real_
      ),
      p_value_decreased_risk = dplyr::if_else(
        is.finite(.data$risk_difference) & .data$valid_permutation_replicates > 0,
        (1 + .data$permuted_less_equal) / (1 + .data$valid_permutation_replicates),
        NA_real_
      ),
      p_value_two_sided = pmin(1, 2 * pmin(.data$p_value_increased_risk, .data$p_value_decreased_risk)),
      analysis_status = dplyr::case_when(
        !is.finite(.data$risk_difference) ~ "not_run_insufficient_exposed_or_unexposed_days",
        .data$valid_permutation_replicates == 0 ~ "not_run_no_valid_permutations",
        TRUE ~ "ok"
      )
    ) %>%
    dplyr::select(-"permuted_greater_equal", -"permuted_less_equal")
}


test_recurrence <- function(daily_panel_segmented, patient_windows) {
  set.seed(RECURRENCE_SEED)

  patient_results <- daily_panel_segmented %>%
    dplyr::group_by(.data$patient_id) %>%
    dplyr::group_modify(function(.x, .y) {
      patient_permutation_tests(.x) %>%
        dplyr::mutate(
          observed_days = nrow(.x),
          observed_seizure_days = sum(.x$seizure_day),
          observed_seizure_events = sum(.x$seizure_count),
          n_segments = dplyr::n_distinct(.x$segment_id),
          segment_sources = paste(sort(unique(.x$segment_source)), collapse = ";")
        )
    }) %>%
    dplyr::ungroup() %>%
    dplyr::left_join(patient_windows %>% dplyr::select("patient_id", "study_start_date", "study_end_date"), by = "patient_id") %>%
    dplyr::mutate(
      q_value = NA_real_,
      significant = FALSE,
      direction = dplyr::case_when(
        is.na(.data$risk_difference) ~ NA_character_,
        .data$risk_difference > 0 ~ "increased",
        .data$risk_difference < 0 ~ "decreased",
        TRUE ~ "no_difference"
      )
    ) %>%
    dplyr::relocate(
      "patient_id",
      "study_start_date",
      "study_end_date",
      "observed_days",
      "observed_seizure_days",
      "observed_seizure_events",
      "n_segments",
      "segment_sources",
      "window",
      "lag_start_days",
      "lag_end_days"
    )

  valid_p_values <- is.finite(patient_results$p_value_two_sided)
  patient_results$q_value[valid_p_values] <- stats::p.adjust(
    patient_results$p_value_two_sided[valid_p_values],
    method = "BH"
  )
  patient_results$significant <- !is.na(patient_results$q_value) & patient_results$q_value < ALPHA

  patient_results
}

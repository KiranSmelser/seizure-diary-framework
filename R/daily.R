build_daily <- function(seizure_scope, seizure_type, segments, seizure_events, patient_windows) {
  scope_events <- seizure_events
  if (!is.na(seizure_type)) {
    scope_events <- scope_events %>%
      dplyr::filter(.data$seizure_type == .env$seizure_type)
  }

  daily_seizure_counts <- scope_events %>%
    dplyr::count(.data$patient_id, date = .data$event_date, name = "seizure_count")

  daily_panel <- patient_windows %>%
    dplyr::mutate(date = purrr::map2(.data$study_start_date, .data$study_end_date, ~ seq(.x, .y, by = "day"))) %>%
    tidyr::unnest("date") %>%
    dplyr::left_join(daily_seizure_counts, by = c("patient_id", "date")) %>%
    tidyr::replace_na(list(seizure_count = 0L)) %>%
    dplyr::mutate(
      seizure_scope = .env$seizure_scope,
      seizure_count = as.integer(.data$seizure_count),
      seizure_day = .data$seizure_count > 0
    ) %>%
    dplyr::relocate("seizure_scope")

  changepoint_segments <- segments %>%
    dplyr::transmute(
      patient_id = as.character(.data$patient_id),
      segment_id = as.integer(.data$segment_id),
      segment_start_date = as.Date(.data$segment_start_date),
      segment_end_date = as.Date(.data$segment_end_date),
      segment_source = "changepoint"
    ) %>%
    dplyr::filter(
      .data$patient_id %in% patient_windows$patient_id,
      !is.na(.data$segment_start_date),
      !is.na(.data$segment_end_date),
      .data$segment_start_date <= .data$segment_end_date
    )

  patients_with_changepoint_segments <- unique(changepoint_segments$patient_id)

  full_window_segments <- patient_windows %>%
    dplyr::filter(!(.data$patient_id %in% patients_with_changepoint_segments)) %>%
    dplyr::transmute(
      patient_id = .data$patient_id,
      segment_id = 1L,
      segment_start_date = .data$study_start_date,
      segment_end_date = .data$study_end_date,
      segment_source = "full_study_window"
    )

  analysis_segments <- dplyr::bind_rows(changepoint_segments, full_window_segments) %>%
    dplyr::inner_join(
      patient_windows %>% dplyr::select("patient_id", "study_start_date", "study_end_date"),
      by = "patient_id"
    ) %>%
    dplyr::mutate(
      segment_start_date = pmax(.data$segment_start_date, .data$study_start_date),
      segment_end_date = pmin(.data$segment_end_date, .data$study_end_date)
    ) %>%
    dplyr::filter(.data$segment_start_date <= .data$segment_end_date) %>%
    dplyr::select(-"study_start_date", -"study_end_date") %>%
    dplyr::arrange(.data$patient_id, .data$segment_start_date, .data$segment_id)

  daily_panel_segmented <- daily_panel %>%
    dplyr::inner_join(analysis_segments, by = "patient_id", relationship = "many-to-many") %>%
    dplyr::filter(.data$date >= .data$segment_start_date, .data$date <= .data$segment_end_date) %>%
    dplyr::arrange(.data$patient_id, .data$date, .data$segment_id) %>%
    dplyr::group_by(.data$patient_id, .data$date) %>%
    dplyr::slice(1L) %>%
    dplyr::ungroup()

  if (nrow(daily_panel_segmented) != nrow(daily_panel)) {
    stop(
      "Daily panel segmentation for ",
      seizure_scope,
      " changed the number of patient-days from ",
      nrow(daily_panel),
      " to ",
      nrow(daily_panel_segmented),
      ". Check changepoint segment coverage.",
      call. = FALSE
    )
  }

  daily_panel_segmented
}

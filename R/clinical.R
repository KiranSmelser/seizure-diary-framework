# Optional original six-feature combined model. No registry export required.
TARGETED_REGISTRY_SOURCE_COLUMNS <- c(
  "age_seizure_onset_months",
  "seizure_type_tonic_clonic_grand_mal",
  "seizure_type_focal_aware_simple_partial_seizure",
  "seizure_type_focal_impaired_awareness_complex_partial_seizure_limbic_psychomotor",
  "dev_skill_sit_unsupported",
  "dev_skill_brush_teeth_with_no_help",
  "dev_skill_name_colors",
  "dev_skill_wash_and_dry_hands",
  "dev_skill_used_a_2_word_combination",
  "dev_skill_spoken_in_phrases",
  "dev_skill_read"
)

REGISTRY_MODEL_FEATURES <- c(
  "registry_tonic_clonic_history",
  "registry_focal_aware_or_impaired",
  "registry_log1p_age_seizure_onset_months",
  "registry_higher_dev_language_adl_score",
  "registry_dev_sit_unsupported",
  "registry_dev_name_colors"
)
row_max_binary <- function(...) {
  values <- cbind(...)
  values <- apply(values, 2, function(x) suppressWarnings(as.numeric(x)))
  row_value <- apply(
    values,
    1,
    function(x) {
      if (all(is.na(x))) {
        return(0)
      }
      max(x, na.rm = TRUE)
    }
  )
  as.numeric(row_value > 0)
}

row_mean_score <- function(...) {
  values <- cbind(...)
  values <- apply(values, 2, function(x) suppressWarnings(as.numeric(x)))
  row_value <- rowMeans(values, na.rm = TRUE)
  row_value[is.nan(row_value)] <- 0
  row_value
}

prepare_targeted_registry_features <- function(registry) {
  onset_months <- suppressWarnings(as.numeric(registry$age_seizure_onset_months))
  onset_fill_value <- stats::median(onset_months[is.finite(onset_months)], na.rm = TRUE)
  if (!is.finite(onset_fill_value)) {
    onset_fill_value <- 0
  }
  onset_months_imputed <- onset_months
  onset_months_imputed[!is.finite(onset_months_imputed)] <- onset_fill_value

  registry %>%
    transmute(
      patient_id = as.character(.data$patient_id),
      registry_tonic_clonic_history = suppressWarnings(as.numeric(.data$seizure_type_tonic_clonic_grand_mal)),
      registry_focal_aware_or_impaired = row_max_binary(
        .data$seizure_type_focal_aware_simple_partial_seizure,
        .data$seizure_type_focal_impaired_awareness_complex_partial_seizure_limbic_psychomotor
      ),
      registry_log1p_age_seizure_onset_months = log1p(onset_months_imputed),
      registry_higher_dev_language_adl_score = row_mean_score(
        .data$dev_skill_brush_teeth_with_no_help,
        .data$dev_skill_name_colors,
        .data$dev_skill_wash_and_dry_hands,
        .data$dev_skill_used_a_2_word_combination,
        .data$dev_skill_spoken_in_phrases,
        .data$dev_skill_read
      ),
      registry_dev_sit_unsupported = suppressWarnings(as.numeric(.data$dev_skill_sit_unsupported)),
      registry_dev_name_colors = suppressWarnings(as.numeric(.data$dev_skill_name_colors))
    ) %>%
    filter(!is.na(.data$patient_id)) %>%
    mutate(
      across(all_of(REGISTRY_MODEL_FEATURES), ~ tidyr::replace_na(suppressWarnings(as.numeric(.x)), 0))
    ) %>%
    distinct(.data$patient_id, .keep_all = TRUE)
}

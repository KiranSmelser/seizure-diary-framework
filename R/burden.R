CLUSTER_COUNT <- 3L
PCA_COMPONENT_COUNT <- 2L
RATE_FEATURES <- c(
  "mean_monthly_seizure_rate",
  "iqr_monthly_seizure_rate"
)
DIRECT_SCALE_FEATURES <- c("proportion_zero_seizure_months")
REQUIRED_COLUMNS <- c("patient_id", RATE_FEATURES, DIRECT_SCALE_FEATURES)
robust_scale <- function(x) {
  center <- stats::median(x, na.rm = TRUE)
  spread <- stats::IQR(x, na.rm = TRUE)

  if (is.na(spread) || spread == 0) {
    spread <- stats::mad(x, center = center, constant = 1, na.rm = TRUE)
  }

  if (is.na(spread) || spread == 0) {
    spread <- 1
  }

  (x - center) / spread
}

check_columns <- function(data, required_columns, data_label) {
  missing_columns <- setdiff(required_columns, names(data))
  if (length(missing_columns) > 0) {
    stop(data_label, " is missing required columns: ", paste(missing_columns, collapse = ", "))
  }
}

build_monthly_rates <- function(patient_month_panel, monthly_counts) {
  patient_month_panel %>%
    left_join(monthly_counts, by = c("patient_id", "month")) %>%
    mutate(
      seizure_count = if_else(is.na(.data$seizure_count), 0, .data$seizure_count),
      next_month_start = as.Date(format(.data$month + 32, "%Y-%m-01")),
      month_end = .data$next_month_start - 1,
      observed_start = as.Date(pmax(.data$study_start_date, .data$month), origin = "1970-01-01"),
      observed_end = as.Date(pmin(.data$study_end_date, .data$month_end), origin = "1970-01-01"),
      observed_days_in_month = pmax(as.integer(.data$observed_end - .data$observed_start + 1), 0L)
    ) %>%
    filter(
      !is.na(.data$patient_id),
      !is.na(.data$month),
      !is.na(.data$study_start_date),
      !is.na(.data$study_end_date),
      !is.na(.data$seizure_count),
      .data$observed_days_in_month > 0
    ) %>%
    mutate(
      monthly_seizure_rate = .data$seizure_count / .data$observed_days_in_month * STANDARD_MONTH_DAYS,
      zero_seizure_month_flag = as.integer(.data$seizure_count == 0)
    )
}

build_feature_table <- function(patient_month_panel, monthly_counts) {
  build_monthly_rates(patient_month_panel, monthly_counts) %>%
    group_by(.data$patient_id) %>%
    summarise(
      mean_monthly_seizure_rate = mean(.data$monthly_seizure_rate),
      iqr_monthly_seizure_rate = stats::IQR(.data$monthly_seizure_rate),
      proportion_zero_seizure_months = mean(.data$zero_seizure_month_flag),
      .groups = "drop"
    )
}

scaled_feature_names <- c(
  paste0(RATE_FEATURES, "_log1p_scaled"),
  paste0(DIRECT_SCALE_FEATURES, "_scaled")
)

relabel_clusters_by_burden <- function(clustering_input, cluster_assignment) {
  cluster_order <- clustering_input %>%
    mutate(original_cluster = as.integer(cluster_assignment)) %>%
    group_by(.data$original_cluster) %>%
    summarise(
      severity_mean_rate = mean(.data$mean_monthly_seizure_rate),
      severity_iqr_rate = mean(.data$iqr_monthly_seizure_rate),
      severity_zero_months = mean(.data$proportion_zero_seizure_months),
      .groups = "drop"
    ) %>%
    arrange(
      desc(.data$severity_mean_rate),
      desc(.data$severity_iqr_rate),
      .data$severity_zero_months,
      .data$original_cluster
    ) %>%
    mutate(relabeled_cluster = row_number())

  cluster_map <- stats::setNames(cluster_order$relabeled_cluster, cluster_order$original_cluster)
  as.integer(cluster_map[as.character(cluster_assignment)])
}

cluster_with_pam <- function(feature_table, assignment_column, data_label) {
  check_columns(feature_table, REQUIRED_COLUMNS, data_label)

  clustering_input <- feature_table %>%
    transmute(
      patient_id = as.character(.data$patient_id),
      across(all_of(RATE_FEATURES), ~ suppressWarnings(as.numeric(.x))),
      across(all_of(DIRECT_SCALE_FEATURES), ~ suppressWarnings(as.numeric(.x)))
    ) %>%
    filter(
      !is.na(.data$patient_id),
      if_all(all_of(c(RATE_FEATURES, DIRECT_SCALE_FEATURES)), ~ !is.na(.x))
    ) %>%
    mutate(
      across(all_of(RATE_FEATURES), log1p, .names = "{.col}_log1p"),
      across(all_of(c(paste0(RATE_FEATURES, "_log1p"), DIRECT_SCALE_FEATURES)), robust_scale, .names = "{.col}_scaled")
    )

  if (nrow(clustering_input) < CLUSTER_COUNT) {
    stop(
      "Not enough patients for requested cluster count in ",
      data_label,
      ". Patients available: ",
      nrow(clustering_input),
      "; requested k: ",
      CLUSTER_COUNT
    )
  }

  pca_input_matrix <- clustering_input %>%
    select(all_of(scaled_feature_names)) %>%
    as.matrix()

  if (any(!is.finite(pca_input_matrix))) {
    stop("Scaled feature matrix contains non-finite values for ", data_label, ".")
  }

  pca_fit <- stats::prcomp(pca_input_matrix, center = FALSE, scale. = FALSE)

  if (ncol(pca_fit$x) < PCA_COMPONENT_COUNT) {
    stop(
      "PCA produced fewer than ",
      PCA_COMPONENT_COUNT,
      " components for ",
      data_label,
      ". Components available: ",
      ncol(pca_fit$x)
    )
  }

  pc_feature_names <- paste0("pc", seq_len(PCA_COMPONENT_COUNT))
  pc_feature_matrix <- pca_fit$x[, seq_len(PCA_COMPONENT_COUNT), drop = FALSE]
  colnames(pc_feature_matrix) <- pc_feature_names

  distance_matrix <- stats::dist(pc_feature_matrix)
  pam_fit <- cluster::pam(pc_feature_matrix, k = CLUSTER_COUNT, metric = "euclidean", stand = FALSE)
  raw_cluster_assignment <- as.integer(pam_fit$clustering)
  relabeled_cluster_assignment <- relabel_clusters_by_burden(clustering_input, raw_cluster_assignment)
  silhouette_widths <- cluster::silhouette(raw_cluster_assignment, distance_matrix)

  assignments <- clustering_input %>%
    select("patient_id", all_of(RATE_FEATURES), all_of(DIRECT_SCALE_FEATURES)) %>%
    mutate(
      "{assignment_column}" := relabeled_cluster_assignment
    )

  list(
    assignments = bind_cols(assignments, as_tibble(pc_feature_matrix)),
    silhouette = tibble::tibble(
      clustering_scope = data_label,
      assignment_column = assignment_column,
      n_patients = nrow(clustering_input),
      n_clusters = CLUSTER_COUNT,
      mean_silhouette_score = mean(silhouette_widths[, "sil_width"])
    )
  )
}

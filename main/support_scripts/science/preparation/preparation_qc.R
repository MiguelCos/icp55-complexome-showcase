validate_fraction_annotation_table <- function(annotation_dt) {
  annotation_dt <- data.table::as.data.table(annotation_dt)
  issues <- list()

  add_issue <- function(severity, code, message, affected = NA_character_, n_rows = NA_integer_) {
    issues[[length(issues) + 1]] <<- data.table::data.table(
      severity = severity,
      code = code,
      message = message,
      affected = as.character(affected),
      n_rows = as.integer(n_rows)
    )
  }

  required_cols <- c("filename", "fraction_number", "condition", "replicate", "sample")
  missing_cols <- setdiff(required_cols, names(annotation_dt))
  if (length(missing_cols) > 0) {
    add_issue("error", "missing_columns", paste("Missing required annotation columns:", paste(missing_cols, collapse = ", ")), n_rows = length(missing_cols))
  }

  if ("filename" %in% names(annotation_dt)) {
    invalid_filename <- annotation_dt[is.na(filename) | !nzchar(trimws(as.character(filename)))]
    if (nrow(invalid_filename) > 0) {
      add_issue("error", "invalid_filename", "Annotation contains missing or blank filenames.", n_rows = nrow(invalid_filename))
    }

    duplicate_filename <- annotation_dt[, .N, by = .(filename)][N > 1]
    if (nrow(duplicate_filename) > 0) {
      add_issue(
        "error",
        "duplicate_filename",
        "Each filename must appear only once in fraction annotation.",
        affected = paste(duplicate_filename$filename, collapse = ";"),
        n_rows = nrow(duplicate_filename)
      )
    }
  }

  if ("fraction_number" %in% names(annotation_dt)) {
    invalid_fraction <- annotation_dt[is.na(fraction_number) | !is.finite(as.numeric(fraction_number)) | as.numeric(fraction_number) <= 0]
    if (nrow(invalid_fraction) > 0) {
      add_issue("error", "invalid_fraction_number", "Fraction numbers must be finite positive values.", n_rows = nrow(invalid_fraction))
    }
  }

  if ("replicate" %in% names(annotation_dt)) {
    invalid_replicate <- annotation_dt[is.na(replicate) | !is.finite(as.numeric(replicate)) | as.numeric(replicate) <= 0]
    if (nrow(invalid_replicate) > 0) {
      add_issue("error", "invalid_replicate", "Replicate values must be finite positive values.", n_rows = nrow(invalid_replicate))
    }
  }

  if (all(c("condition", "replicate", "fraction_number") %in% names(annotation_dt))) {
    duplicate_sample_fraction <- annotation_dt[, .N, by = .(condition, replicate, fraction_number)][N > 1]
    if (nrow(duplicate_sample_fraction) > 0) {
      add_issue(
        "error",
        "duplicate_sample_fraction",
        "Condition/replicate/fraction combinations must be unique.",
        affected = paste(paste(duplicate_sample_fraction$condition, duplicate_sample_fraction$replicate, duplicate_sample_fraction$fraction_number, sep = "|"), collapse = ";"),
        n_rows = nrow(duplicate_sample_fraction)
      )
    }

    gap_summary <- annotation_dt[
      order(condition, replicate, fraction_number),
      .(
        min_fraction = suppressWarnings(min(as.numeric(fraction_number), na.rm = TRUE)),
        max_fraction = suppressWarnings(max(as.numeric(fraction_number), na.rm = TRUE)),
        n_fractions = data.table::uniqueN(as.numeric(fraction_number))
      ),
      by = .(condition, replicate, sample)
    ]

    gap_summary <- gap_summary[is.finite(min_fraction) & is.finite(max_fraction)]
    gap_summary[, expected_n := max_fraction - min_fraction + 1]
    non_consecutive <- gap_summary[expected_n != n_fractions]
    if (nrow(non_consecutive) > 0) {
      add_issue(
        "warning",
        "non_consecutive_fractions",
        "One or more samples contain non-consecutive fraction numbers.",
        affected = paste(non_consecutive$sample, collapse = ";"),
        n_rows = nrow(non_consecutive)
      )
    }
  }

  issue_dt <- if (length(issues) > 0) {
    data.table::rbindlist(issues, use.names = TRUE, fill = TRUE)
  } else {
    data.table::data.table(
      severity = character(),
      code = character(),
      message = character(),
      affected = character(),
      n_rows = integer()
    )
  }

  summary_dt <- data.table::data.table(
    metric = c("n_rows", "n_unique_files", "n_samples", "n_error_issues", "n_warning_issues"),
    value = c(
      nrow(annotation_dt),
      if ("filename" %in% names(annotation_dt)) data.table::uniqueN(annotation_dt$filename) else NA_integer_,
      if ("sample" %in% names(annotation_dt)) data.table::uniqueN(annotation_dt$sample) else NA_integer_,
      sum(issue_dt$severity == "error"),
      sum(issue_dt$severity == "warning")
    )
  )

  list(
    summary = summary_dt,
    issues = issue_dt,
    has_errors = any(issue_dt$severity == "error")
  )
}

assert_valid_annotation <- function(validation, fail_on_error = TRUE) {
  if (isTRUE(fail_on_error) && isTRUE(validation$has_errors)) {
    stop(
      "Annotation validation failed with ",
      sum(validation$issues$severity == "error"),
      " error issue(s). Review the generated annotation QC report before continuing."
    )
  }

  invisible(validation)
}

build_prepared_annotation_coverage <- function(prepared_dt, annotation_dt) {
  annotation_map <- unique(data.table::as.data.table(annotation_dt)[, .(filename, condition, replicate, sample, fraction_number)])
  prepared_summary <- data.table::as.data.table(prepared_dt)[
    , .(
      n_rows = .N,
      n_peptides = data.table::uniqueN(peptide_id),
      n_proteins = data.table::uniqueN(protein_id)
    ),
    by = .(filename)
  ]

  coverage <- merge(annotation_map, prepared_summary, by = "filename", all = TRUE, sort = FALSE)
  coverage[, missing_in_annotation := is.na(sample)]
  coverage[, missing_in_prepared := is.na(n_rows)]
  coverage[]
}

build_prepared_intensity_summary <- function(prepared_dt, annotation_dt, value_col = "Intensity") {
  prepared_annotated <- merge(
    data.table::as.data.table(prepared_dt),
    unique(data.table::as.data.table(annotation_dt)[, .(filename, condition, replicate, sample, fraction_number)]),
    by = "filename",
    all.x = TRUE,
    sort = FALSE
  )

  prepared_annotated <- prepared_annotated[get(value_col) > 0 & is.finite(get(value_col))]
  prepared_annotated[, abundance_log2 := log2(get(value_col) + 1)]
  prepared_annotated[
    , .(
      n_rows = .N,
      n_peptides = data.table::uniqueN(peptide_id),
      median_log2_intensity = stats::median(abundance_log2[is.finite(abundance_log2)], na.rm = TRUE)
    ),
    by = .(condition, replicate, sample, fraction_number, filename)
  ][order(condition, replicate, fraction_number)]
}

plot_prepared_intensity_boxplot <- function(prepared_dt, annotation_dt, value_col = "Intensity", title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package `ggplot2` is required for QC plotting.")
  }

  plot_dt <- merge(
    data.table::as.data.table(prepared_dt),
    unique(data.table::as.data.table(annotation_dt)[, .(filename, condition, replicate, sample, fraction_number)]),
    by = "filename",
    all.x = TRUE,
    sort = FALSE
  )
  plot_dt <- plot_dt[get(value_col) > 0 & is.finite(get(value_col))]
  plot_dt[, abundance_log2 := log2(get(value_col) + 1)]
  plot_dt[, sample_label := paste0("R", replicate)]
  plot_dt[!is.na(condition) & data.table::uniqueN(condition, na.rm = TRUE) > 1, sample_label := paste0(condition, "_", sample_label)]
  plot_dt[, sample_fraction := paste0(sample_label, "|F", sprintf("%03d", as.integer(fraction_number)))]
  plot_dt[, sample_fraction := factor(sample_fraction, levels = unique(sample_fraction))]

  ggplot2::ggplot(plot_dt, ggplot2::aes(x = sample_fraction, y = abundance_log2, fill = condition)) +
    ggplot2::geom_boxplot(outlier.shape = NA, size = 0.3) +
    ggplot2::labs(
      title = title %||% "Prepared intensity distributions",
      x = "sample fraction",
      y = "log2(intensity + 1)"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
      legend.position = "bottom"
    )
}

plot_run_median_trend <- function(prepared_dt, annotation_dt, value_col = "Intensity", title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package `ggplot2` is required for QC plotting.")
  }

  summary_dt <- build_prepared_intensity_summary(prepared_dt, annotation_dt, value_col = value_col)

  ggplot2::ggplot(summary_dt, ggplot2::aes(x = as.numeric(fraction_number), y = median_log2_intensity, color = sample, group = sample)) +
    ggplot2::geom_line(linewidth = 0.5) +
    ggplot2::geom_point(size = 1) +
    ggplot2::labs(
      title = title %||% "Median intensity trend across fractions",
      x = "fraction number",
      y = "median log2(intensity + 1)"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom")
}

annotate_prepared_with_profile <- function(prepared_dt, annotation_dt, value_col = "Intensity") {
  annotation_map <- unique(data.table::as.data.table(annotation_dt)[, .(filename, condition, replicate, sample, fraction_number)])
  annotation_map[, profile_col := paste0(sample, "|", fraction_number)]
  annotation_map <- annotation_map[order(condition, replicate, fraction_number)]
  annotation_map[, profile_index := seq_len(.N)]

  prepared_annotated <- merge(
    data.table::as.data.table(prepared_dt),
    annotation_map,
    by = "filename",
    all.x = TRUE,
    sort = FALSE
  )

  if (prepared_annotated[is.na(profile_col), .N] > 0) {
    stop("Prepared input contains filenames that are missing from the annotation mapping.")
  }
  if (!value_col %in% names(prepared_annotated)) {
    stop("Prepared input is missing value column: ", value_col)
  }

  list(
    data = prepared_annotated,
    profile_map = annotation_map[, .(profile_col, filename, condition, replicate, sample, fraction_number, profile_index)]
  )
}

build_loess_shift_diagnostics <- function(prepared_dt, annotation_dt, value_col = "Intensity", span = 0.1) {
  profile_info <- annotate_prepared_with_profile(prepared_dt, annotation_dt, value_col = value_col)
  prepared_annotated <- profile_info$data
  prepared_annotated[, intensity_for_loess := suppressWarnings(as.numeric(get(value_col)))]
  positive <- prepared_annotated[intensity_for_loess > 0 & is.finite(intensity_for_loess)]

  median_dt <- positive[
    , .(
      n_rows = .N,
      n_peptides = data.table::uniqueN(peptide_id),
      median_log2_intensity = stats::median(log2(intensity_for_loess + 1), na.rm = TRUE)
    ),
    by = profile_col
  ]

  diagnostics <- merge(profile_info$profile_map, median_dt, by = "profile_col", all.x = TRUE, sort = FALSE)
  data.table::setorder(diagnostics, profile_index)
  diagnostics[, loess_pred := NA_real_]
  diagnostics[, shift := NA_real_]

  finite_medians <- is.finite(diagnostics$median_log2_intensity)
  if (sum(finite_medians) >= 4) {
    loess_df <- data.frame(
      profile_index = diagnostics$profile_index[finite_medians],
      median_log2_intensity = diagnostics$median_log2_intensity[finite_medians]
    )
    loess_model <- stats::loess(
      median_log2_intensity ~ profile_index,
      data = loess_df,
      span = span
    )
    diagnostics[
      finite_medians,
      loess_pred := as.numeric(stats::predict(loess_model, newdata = data.frame(profile_index = profile_index)))
    ]
    diagnostics[, shift := median_log2_intensity - loess_pred]
  }

  diagnostics[]
}

plot_loess_shift_diagnostics <- function(shift_dt, title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package `ggplot2` is required for QC plotting.")
  }

  plot_dt <- data.table::as.data.table(shift_dt)
  plot_dt[, sample_label := paste0("R", replicate)]
  plot_dt[!is.na(condition) & data.table::uniqueN(condition, na.rm = TRUE) > 1, sample_label := paste0(condition, "_", sample_label)]
  plot_dt[, sample_fraction := paste0(sample_label, "|F", sprintf("%03d", as.integer(fraction_number)))]
  plot_dt[, sample_fraction := factor(sample_fraction, levels = sample_fraction)]

  ggplot2::ggplot(plot_dt, ggplot2::aes(x = sample_fraction, y = median_log2_intensity, group = 1)) +
    ggplot2::geom_point(size = 1) +
    ggplot2::geom_line(ggplot2::aes(y = loess_pred), color = "red", linewidth = 0.5, na.rm = TRUE) +
    ggplot2::labs(
      title = title %||% "Loess fit to positive-intensity fraction medians",
      x = "sample fraction",
      y = "median log2(intensity + 1)"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))
}

loess_exclusion_suggestion_config <- function(cfg = NULL) {
  if (is.null(cfg)) {
    return(list())
  }
  cfg$manual_fraction_filtering$candidate_suggestions %||%
    cfg$normalization$exclusion_suggestions %||%
    list()
}

suggest_fraction_exclusions_from_loess <- function(shift_dt, annotation_dt = NULL, cfg = NULL) {
  suggestion_cfg <- loess_exclusion_suggestion_config(cfg)
  enabled <- isTRUE(suggestion_cfg$enabled %||% TRUE)
  negative_shift_threshold <- suppressWarnings(as.numeric(suggestion_cfg$negative_shift_threshold %||% -1))
  absolute_shift_threshold <- suppressWarnings(as.numeric(suggestion_cfg$absolute_shift_threshold %||% NA_real_))
  min_positive_features <- suppressWarnings(as.integer(suggestion_cfg$min_positive_features %||% 1L))

  out <- data.table::copy(data.table::as.data.table(shift_dt))
  if (!"shift" %in% names(out)) {
    stop("Loess shift diagnostics must contain a `shift` column.")
  }
  if (!"n_peptides" %in% names(out)) {
    out[, n_peptides := NA_integer_]
  }

  if (!is.null(annotation_dt)) {
    ann <- unique(data.table::as.data.table(annotation_dt)[
      ,
      intersect(
        c("filename", "run_name", "sample_name", "raw_fraction_number", "raw_fraction_id", "standardized_fraction_number", "standardized_fraction_id"),
        names(annotation_dt)
      ),
      with = FALSE
    ])
    if ("filename" %in% names(ann)) {
      out <- merge(out, ann, by = "filename", all.x = TRUE, sort = FALSE)
    }
  }

  out[, suggested_exclusion := FALSE]
  out[, suggestion_reason := NA_character_]

  if (isTRUE(enabled)) {
    low_support <- !is.na(out$n_peptides) & out$n_peptides < min_positive_features

    if (is.finite(negative_shift_threshold)) {
      hit <- is.finite(out$shift) & out$shift <= negative_shift_threshold
      out[hit, suggested_exclusion := TRUE]
      out[hit, suggestion_reason := paste0("loess shift <= ", negative_shift_threshold)]
    }

    if (is.finite(absolute_shift_threshold)) {
      hit <- is.finite(out$shift) & abs(out$shift) >= absolute_shift_threshold
      out[hit & is.na(suggestion_reason), suggestion_reason := paste0("|loess shift| >= ", absolute_shift_threshold)]
      out[hit & !is.na(suggestion_reason), suggestion_reason := paste(suggestion_reason, paste0("|loess shift| >= ", absolute_shift_threshold), sep = "; ")]
      out[hit, suggested_exclusion := TRUE]
    }

    out[low_support & suggested_exclusion == TRUE, suggestion_reason := paste(
      suggestion_reason,
      paste0("low support: fewer than ", min_positive_features, " positive features"),
      sep = "; "
    )]
    out[low_support & suggested_exclusion != TRUE & is.finite(out$shift), suggestion_reason := paste0(
      "below review support: fewer than ",
      min_positive_features,
      " positive features"
    )]
  }

  out[
    suggested_exclusion == TRUE,
    yaml_exclusion := paste0(
      "    - filename: \"", filename, "\"\n",
      "      reason: \"", suggestion_reason, "\""
    )
  ]
  out[
    suggested_exclusion != TRUE,
    yaml_exclusion := NA_character_
  ]

  preferred_cols <- intersect(
    c(
      "suggested_exclusion", "suggestion_reason", "filename", "run_name", "sample_name",
      "condition", "replicate", "sample", "fraction_number", "raw_fraction_number",
      "raw_fraction_id", "standardized_fraction_number", "standardized_fraction_id",
      "median_log2_intensity", "loess_pred", "shift", "n_rows", "n_peptides",
      "yaml_exclusion"
    ),
    names(out)
  )
  data.table::setcolorder(out, c(preferred_cols, setdiff(names(out), preferred_cols)))
  out[order(-as.integer(suggested_exclusion), shift, na.last = TRUE)]
}

build_profile_matrix_from_prepared <- function(prepared_dt, annotation_dt, value_col = "Intensity") {
  annotation_map <- unique(data.table::as.data.table(annotation_dt)[, .(filename, condition, replicate, sample, fraction_number)])
  annotation_map[, profile_col := paste0(sample, "|", fraction_number)]
  annotation_map <- annotation_map[order(condition, replicate, fraction_number)]

  prepared_annotated <- merge(
    data.table::as.data.table(prepared_dt),
    annotation_map,
    by = "filename",
    all.x = TRUE,
    sort = FALSE
  )

  if (prepared_annotated[is.na(profile_col), .N] > 0) {
    stop("Prepared input contains filenames that are missing from the annotation mapping.")
  }

  matrix_dt <- data.table::dcast(
    prepared_annotated,
    protein_id + peptide_id + Sequence ~ profile_col,
    value.var = value_col,
    fun.aggregate = mean,
    fill = 0
  )

  profile_cols <- unique(annotation_map$profile_col)
  missing_cols <- setdiff(profile_cols, names(matrix_dt))
  if (length(missing_cols) > 0) {
    for (missing_col in missing_cols) {
      matrix_dt[, (missing_col) := 0]
    }
  }

  data.table::setcolorder(matrix_dt, c("protein_id", "peptide_id", "Sequence", profile_cols))

  list(matrix = matrix_dt, profile_map = annotation_map[, .(profile_col, filename, condition, replicate, sample, fraction_number)])
}

apply_loess_normalization_matrix <- function(data_matrix, span = 0.1, return_log2 = FALSE) {
  data_matrix <- as.matrix(data_matrix)
  data_matrix[data_matrix == 0] <- NA

  median_values <- apply(data_matrix, 2, stats::median, na.rm = TRUE)
  loess_df <- data.frame(
    slice_n = seq_len(ncol(data_matrix)),
    median_abundance = median_values
  )
  loess_model <- stats::loess(median_abundance ~ slice_n, data = loess_df, span = span)
  loess_pred <- stats::predict(loess_model, newdata = loess_df)
  shift <- median_values - loess_pred
  normalized_data <- sweep(data_matrix, 2, shift, FUN = "-")
  normalized_data[is.na(normalized_data)] <- 0

  if (!isTRUE(return_log2)) {
    normalized_data <- 2^normalized_data - 1
    normalized_data[normalized_data < 0] <- 0
  }

  as.data.frame(normalized_data)
}

normalize_prepared_input_loess <- function(prepared_dt, annotation_dt, span = 0.1) {
  profile_info <- annotate_prepared_with_profile(prepared_dt, annotation_dt, value_col = "Intensity")
  shift_dt <- build_loess_shift_diagnostics(prepared_dt, annotation_dt, value_col = "Intensity", span = span)

  normalized_long <- merge(
    profile_info$data,
    shift_dt[, .(profile_col, loess_pred, loess_shift = shift)],
    by = "profile_col",
    all.x = TRUE,
    sort = FALSE
  )
  normalized_long[, Intensity_raw := suppressWarnings(as.numeric(Intensity))]
  normalized_long[
    Intensity_raw > 0 & is.finite(Intensity_raw) & is.finite(loess_shift),
    Intensity_loess := 2^(log2(Intensity_raw + 1) - loess_shift) - 1
  ]
  normalized_long[
    !(Intensity_raw > 0 & is.finite(Intensity_raw) & is.finite(loess_shift)),
    Intensity_loess := data.table::fifelse(is.finite(Intensity_raw), Intensity_raw, NA_real_)
  ]
  normalized_long[Intensity_loess < 0, Intensity_loess := 0]

  drop_cols <- intersect(c("Intensity", "profile_index"), names(normalized_long))
  normalized_long[, (drop_cols) := NULL]
  front_cols <- intersect(
    c("filename", "condition", "replicate", "sample", "fraction_number", "profile_col", "protein_id", "peptide_id", "Sequence", "Intensity_raw", "Intensity_loess", "loess_pred", "loess_shift"),
    names(normalized_long)
  )
  data.table::setcolorder(
    normalized_long,
    c(front_cols, setdiff(names(normalized_long), front_cols))
  )

  qc_summary <- data.table::rbindlist(list(
    build_prepared_intensity_summary(normalized_long[, .(filename, peptide_id, protein_id, Intensity = Intensity_raw)], annotation_dt, value_col = "Intensity")[, normalization := "raw"],
    build_prepared_intensity_summary(normalized_long[, .(filename, peptide_id, protein_id, Intensity = Intensity_loess)], annotation_dt, value_col = "Intensity")[, normalization := "loess"]
  ), use.names = TRUE, fill = TRUE)

  list(
    normalized_long = normalized_long,
    profile_map = shift_dt,
    qc_summary = qc_summary
  )
}

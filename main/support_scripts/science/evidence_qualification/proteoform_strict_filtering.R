strict_filter_first_col <- function(dt, candidates) {
  hit <- intersect(candidates, names(dt))
  if (length(hit) > 0) hit[[1]] else NULL
}

strict_filter_numeric <- function(dt, candidates, default = NA_real_) {
  col <- strict_filter_first_col(dt, candidates)
  if (is.null(col)) {
    return(rep(default, nrow(dt)))
  }
  suppressWarnings(as.numeric(dt[[col]]))
}

strict_filter_character <- function(dt, candidates, default = NA_character_) {
  col <- strict_filter_first_col(dt, candidates)
  if (is.null(col)) {
    return(rep(default, nrow(dt)))
  }
  as.character(dt[[col]])
}

proteoform_strict_config <- function(cfg) {
  strict_cfg <- cfg$proteoform_calling %||% list()
  scoring <- strict_cfg$scoring %||% list()
  list(
    enabled = isTRUE(strict_cfg$strict_mode %||% FALSE),
    min_proteoform_score = scoring$min_proteoform_score %||% cfg$proteoform$strict_min_proteoform_score %||% NA_real_,
    max_peak_q_value = scoring$max_peak_q_value %||% cfg$proteoform$strict_max_peak_q_value %||% NA_real_,
    min_total_peptides = scoring$min_total_peptides %||% cfg$proteoform$min_peptides_per_cluster %||% 2,
    min_unique_peptides = scoring$min_unique_peptides %||% NA_real_,
    require_unique_or_semi_specific_support = isTRUE(scoring$require_unique_or_semi_specific_support %||% FALSE),
    exclude_single_peptide_proteoforms_by_default = isTRUE(scoring$exclude_single_peptide_proteoforms_by_default %||% FALSE),
    exclude_zero_variance_traces = isTRUE(scoring$exclude_zero_variance_traces %||% TRUE),
    exclude_non_finite_traces = isTRUE(scoring$exclude_non_finite_traces %||% TRUE),
    exclude_decoys = isTRUE(scoring$exclude_decoys %||% TRUE)
  )
}

proteoform_low_peak_count_rescue_config <- function(cfg) {
  strict_cfg <- cfg$proteoform_calling %||% list()
  scoring <- strict_cfg$scoring %||% list()
  rescue <- scoring$low_peak_count_rescue %||% list()
  list(
    enabled = isTRUE(rescue$enabled %||% FALSE),
    max_features_per_protein = rescue$max_features_per_protein %||% 2,
    min_peak_corr = rescue$min_peak_corr %||% 0.5,
    require_finite_coordinates = isTRUE(rescue$require_finite_coordinates %||% TRUE),
    exclude_decoys = isTRUE(rescue$exclude_decoys %||% TRUE)
  )
}

proteoform_feature_rescue_key <- function(dt) {
  dt <- data.table::as.data.table(dt)
  required <- c("protein_id", "apex", "left_pp", "right_pp")
  missing <- setdiff(required, names(dt))
  if (length(missing) > 0) {
    stop("Cannot build proteoform rescue keys. Missing columns: ", paste(missing, collapse = ", "))
  }
  paste(
    as.character(dt[["protein_id"]]),
    as.character(dt[["apex"]]),
    as.character(dt[["left_pp"]]),
    as.character(dt[["right_pp"]]),
    sep = "|"
  )
}

rescue_low_peak_count_proteoform_features <- function(raw_features, scored_features, cfg) {
  raw <- data.table::copy(data.table::as.data.table(raw_features))
  scored <- data.table::copy(data.table::as.data.table(scored_features))
  rescue_cfg <- proteoform_low_peak_count_rescue_config(cfg)

  if (!"feature_rescue_status" %in% names(scored)) {
    scored[, feature_rescue_status := "scoreFeatures"]
  }
  if (!"feature_rescue_reason" %in% names(scored)) {
    scored[, feature_rescue_reason := NA_character_]
  }

  if (nrow(raw) < 1 || nrow(scored) < 1 || !isTRUE(rescue_cfg$enabled)) {
    return(list(
      features = scored,
      rescued = raw[0],
      report = data.table::data.table(
        rescue_step = "low_peak_count_rescue",
        enabled = rescue_cfg$enabled,
        n_rescued_features = 0L,
        n_rescued_proteins = 0L,
        reason = if (isTRUE(rescue_cfg$enabled)) "no raw/scored input rows" else "disabled"
      ),
      config = rescue_cfg
    ))
  }

  raw[, rescue_feature_key := proteoform_feature_rescue_key(.SD)]
  scored[, rescue_feature_key := proteoform_feature_rescue_key(.SD)]
  raw[, n_features_for_protein_before_scoring := .N, by = protein_id]

  candidates <- raw[
    n_features_for_protein_before_scoring <= rescue_cfg$max_features_per_protein &
      !rescue_feature_key %in% scored$rescue_feature_key
  ]

  if (isTRUE(rescue_cfg$exclude_decoys) && nrow(candidates) > 0) {
    candidates <- candidates[
      !grepl("^(DECOY|REV_|REVERSE_)", toupper(as.character(protein_id)))
    ]
  }

  if (isTRUE(rescue_cfg$require_finite_coordinates) && nrow(candidates) > 0) {
    for (col in intersect(c("apex", "left_pp", "right_pp", "area"), names(candidates))) {
      values <- suppressWarnings(as.numeric(candidates[[col]]))
      candidates <- candidates[is.na(values) | is.finite(values)]
    }
  }

  if (is.finite(rescue_cfg$min_peak_corr) && "peak_corr" %in% names(candidates) && nrow(candidates) > 0) {
    peak_corr <- suppressWarnings(as.numeric(candidates[["peak_corr"]]))
    candidates <- candidates[is.na(peak_corr) | peak_corr >= rescue_cfg$min_peak_corr]
  }

  if (nrow(candidates) > 0) {
    candidates[, `:=`(
      feature_rescue_status = "rescued_low_peak_count",
      feature_rescue_reason = paste0(
        "protein has <= ",
        rescue_cfg$max_features_per_protein,
        " raw feature(s); feature absent after scoreFeatures; peak_corr >= ",
        rescue_cfg$min_peak_corr
      )
    )]

    for (col in setdiff(names(scored), names(candidates))) {
      candidates[, (col) := NA]
    }
    for (col in setdiff(names(candidates), names(scored))) {
      scored[, (col) := NA]
    }
    data.table::setcolorder(candidates, names(scored))
    scored <- data.table::rbindlist(list(scored, candidates), fill = TRUE, use.names = TRUE)
  }

  scored[, rescue_feature_key := NULL]
  candidates[, rescue_feature_key := NULL]

  report <- data.table::data.table(
    rescue_step = "low_peak_count_rescue",
    enabled = TRUE,
    max_features_per_protein = rescue_cfg$max_features_per_protein,
    min_peak_corr = rescue_cfg$min_peak_corr,
    n_rescued_features = nrow(candidates),
    n_rescued_proteins = data.table::uniqueN(candidates$protein_id),
    reason = "rescued low peak-count protein features absent after scoreFeatures"
  )

  list(features = scored, rescued = candidates, report = report, config = rescue_cfg)
}

proteoform_filter_report_row <- function(step, before, after, reason = NA_character_) {
  data.table::data.table(
    filter_step = step,
    n_before = as.integer(before),
    n_after = as.integer(after),
    n_removed = as.integer(before - after),
    reason = reason
  )
}

apply_strict_proteoform_feature_filter <- function(features, cfg) {
  dt <- data.table::copy(data.table::as.data.table(features))
  strict <- proteoform_strict_config(cfg)
  if (nrow(dt) < 1) {
    return(list(
      filtered = dt,
      failed = dt,
      report = proteoform_filter_report_row("input_empty", 0, 0),
      qc_summary = data.table::data.table(metric = "strict_filter_enabled", value = strict$enabled),
      thresholds = strict
    ))
  }
  if (!isTRUE(strict$enabled)) {
    report <- proteoform_filter_report_row("strict_filter_disabled", nrow(dt), nrow(dt), "proteoform_calling.strict_mode is false")
    return(list(
      filtered = dt,
      failed = dt[0],
      report = report,
      qc_summary = data.table::data.table(metric = c("strict_filter_enabled", "n_retained"), value = c(FALSE, nrow(dt))),
      thresholds = strict
    ))
  }

  dt[, strict_filter_row_id := seq_len(.N)]
  dt[, strict_filter_fail_reason := NA_character_]
  report <- list()
  report_i <- 1L
  current <- rep(TRUE, nrow(dt))

  add_step <- function(step, pass, reason) {
    before <- sum(current)
    current <<- current & pass
    after <- sum(current)
    report[[report_i]] <<- proteoform_filter_report_row(step, before, after, reason)
    report_i <<- report_i + 1L
    failed_now <- !pass & is.na(dt$strict_filter_fail_reason)
    dt[failed_now, strict_filter_fail_reason := reason]
  }

  report[[report_i]] <- proteoform_filter_report_row("total_candidate_proteoform_features", nrow(dt), nrow(dt))
  report_i <- report_i + 1L

  protein_id <- strict_filter_character(dt, c("protein_id", "Protein", "id"))
  if (isTRUE(strict$exclude_decoys)) {
    pass <- !grepl("^(DECOY|REV_|REVERSE_)", toupper(protein_id))
    add_step("after_decoy_removal", pass, "decoy protein id")
  }

  score <- strict_filter_numeric(dt, c("proteoform_score", "score", "feature_score"))
  if (is.finite(strict$min_proteoform_score)) {
    pass <- is.na(score) | score >= strict$min_proteoform_score
    add_step("after_score_threshold", pass, paste0("proteoform_score < ", strict$min_proteoform_score))
  }

  q_value <- strict_filter_numeric(dt, c("qvalue", "q_value", "q.Value", "proteoform_score_pval_adj", "adj_pval", "FDR"))
  if (is.finite(strict$max_peak_q_value)) {
    pass <- is.na(q_value) | q_value <= strict$max_peak_q_value
    add_step("after_peak_q_value_threshold", pass, paste0("q_value > ", strict$max_peak_q_value))
  }

  n_peptides <- strict_filter_numeric(dt, c("n_peptides", "nPeptides", "n_peptide_ids", "n_features", "n_peps"))
  if (is.finite(strict$min_total_peptides)) {
    pass <- is.na(n_peptides) | n_peptides >= strict$min_total_peptides
    if (isTRUE(strict$exclude_single_peptide_proteoforms_by_default)) {
      pass <- pass & (is.na(n_peptides) | n_peptides > 1)
    }
    add_step("after_min_peptide_count", pass, paste0("insufficient peptide support; threshold=", strict$min_total_peptides))
  }

  unique_peptides <- strict_filter_numeric(dt, c("n_unique_peptides", "nUniquePeptides", "unique_peptides"))
  semi_specific <- strict_filter_numeric(dt, c("entity_n_semi_specific_peptides", "n_semi_specific_peptides", "semi_specific_peptide_count"), default = NA_real_)
  phosphopeptides <- strict_filter_numeric(dt, c('proteoform_n_phosphopeptides', 'entity_n_phosphopeptides', 'n_phosphopeptides'), default = NA_real_)
  if (isTRUE(strict$require_unique_or_semi_specific_support)) {
    pass <- (is.na(unique_peptides) | unique_peptides >= (strict$min_unique_peptides %||% 1)) |
      (is.na(semi_specific) | semi_specific > 0) |
      (!is.na(phosphopeptides) & phosphopeptides > 0)
    add_step("after_unique_or_semi_specific_support", pass, "no unique, semi-specific, or phosphopeptide support")
  }

  finite_cols <- intersect(c("apex", "apex_fraction", "Mass", "Mass.x", "left", "right", "start", "end", "area"), names(dt))
  if (isTRUE(strict$exclude_non_finite_traces) && length(finite_cols) > 0) {
    finite_any <- rep(TRUE, nrow(dt))
    for (col in finite_cols) {
      values <- suppressWarnings(as.numeric(dt[[col]]))
      finite_any <- finite_any & (is.na(values) | is.finite(values))
    }
    add_step("after_non_finite_value_removal", finite_any, "non-finite feature coordinate/intensity value")
  }

  filtered <- dt[current]
  failed <- dt[!current]
  report_dt <- data.table::rbindlist(report, fill = TRUE)
  qc <- data.table::data.table(
    metric = c("strict_filter_enabled", "n_input_features", "n_retained_features", "n_filtered_out_features"),
    value = c(TRUE, nrow(dt), nrow(filtered), nrow(failed))
  )
  filtered[, strict_filter_row_id := NULL]
  failed[, strict_filter_row_id := NULL]
  list(filtered = filtered, failed = failed, report = report_dt, qc_summary = qc, thresholds = strict)
}

write_proteoform_strict_filter_outputs <- function(cfg, strict_result) {
  thresholds_path <- file.path(cfg$reports_dir, "proteoform_thresholds_used.yaml")
  report_path <- file.path(cfg$reports_dir, "proteoform_filtering_report.tsv")
  failed_path <- file.path(cfg$reports_dir, "filtered_out_proteoform_candidates.tsv")
  qc_path <- file.path(cfg$reports_dir, "proteoform_qc_summary.tsv")
  ensure_dir_path(cfg$reports_dir)
  yaml::write_yaml(strict_result$thresholds, thresholds_path)
  data.table::fwrite(strict_result$report, report_path, sep = "\t")
  data.table::fwrite(strict_result$failed, failed_path, sep = "\t")
  data.table::fwrite(strict_result$qc_summary, qc_path, sep = "\t")

  if (!is.null(strict_result$rescue_report)) {
    rescue_report_path <- file.path(cfg$reports_dir, "proteoform_low_peak_count_rescue_report.tsv")
    data.table::fwrite(strict_result$rescue_report, rescue_report_path, sep = "\t")
  }
  if (!is.null(strict_result$rescued_features)) {
    rescued_path <- file.path(cfg$reports_dir, "proteoform_low_peak_count_rescued_features.tsv")
    data.table::fwrite(strict_result$rescued_features, rescued_path, sep = "\t")
  }

  list(
    thresholds_file = normalizePath(thresholds_path, winslash = "/", mustWork = FALSE),
    filtering_report_file = normalizePath(report_path, winslash = "/", mustWork = FALSE),
    filtered_out_file = normalizePath(failed_path, winslash = "/", mustWork = FALSE),
    qc_summary_file = normalizePath(qc_path, winslash = "/", mustWork = FALSE)
  )
}

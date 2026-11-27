fraction_exclusion_artifacts_available <- function(cfg) {
  all(vapply(
    c(
      "fraction_annotation_before_exclusion",
      "fraction_annotation_post_exclusion",
      "fraction_exclusion_report",
      "prepared_input_long_post_exclusion"
    ),
    function(key) !is.null(artifact_file(cfg, key, must_exist = TRUE)),
    logical(1)
  ))
}

stage_apply_fraction_exclusions <- function(cfg, force = FALSE) {
  prepare_outputs <- stage_prepare_data(cfg, force = force)

  cache_state <- stage_cache_is_valid(
    cfg = cfg,
    stage_name = "apply_fraction_exclusions",
    stage_version = "fraction_exclusions_v0.2",
    input_paths = c(prepare_data_input_paths(cfg), stage_cache_manifest_path(cfg, "prepare_data")),
    output_keys = c(
      "fraction_annotation_before_exclusion",
      "fraction_annotation_post_exclusion",
      "fraction_exclusion_report",
      "prepared_input_long_post_exclusion"
    ),
    relevant_config = list(manual_fraction_filtering = cfg$manual_fraction_filtering),
    source_files = file.path(cfg$main_dir, "support_scripts", c("fraction_exclusion.R", "pipeline_stages.R", "cache_manifest.R")),
    force = force
  )

  prepared_dir <- cfg$prepared_dir
  ensure_dir_path(prepared_dir)
  before_file <- file.path(prepared_dir, "fraction_annotation_before_exclusion.tsv")
  after_file <- file.path(prepared_dir, "fraction_annotation_standardized.tsv")
  report_file <- file.path(prepared_dir, "fraction_exclusion_report.tsv")
  prepared_file <- file.path(prepared_dir, "prepared_input_long_post_exclusion.tsv.gz")

  if (isTRUE(cache_state$valid) && fraction_exclusion_artifacts_available(cfg)) {
    log_msg("Using cached apply_fraction_exclusions artifacts; manifest:", cache_state$manifest_path)
    before <- load_rds_artifact(cfg, "fraction_annotation_before_exclusion")
    after <- load_rds_artifact(cfg, "fraction_annotation_post_exclusion")
    report <- load_rds_artifact(cfg, "fraction_exclusion_report")
    prepared_after <- load_rds_artifact(cfg, "prepared_input_long_post_exclusion")
  } else {
    log_msg("apply_fraction_exclusions cache invalidated:", cache_state$reason)
    filtered <- apply_manual_fraction_exclusions_and_renumbering(
      annotation_dt = prepare_outputs$annotation,
      prepared_dt = prepare_outputs$prepared,
      cfg = cfg
    )
    before <- filtered$annotation_before
    after <- filtered$annotation_after
    report <- filtered$exclusion_report
    prepared_after <- filtered$prepared_after

    save_rds_artifact(cfg, "fraction_annotation_before_exclusion", before)
    save_rds_artifact(cfg, "fraction_annotation_post_exclusion", after)
    save_rds_artifact(cfg, "fraction_exclusion_report", report)
    save_rds_artifact(cfg, "prepared_input_long_post_exclusion", prepared_after)
    write_stage_cache_manifest(cfg, cache_state$manifest, cache_state$manifest_path)
  }

  data.table::fwrite(before, before_file, sep = "\t")
  data.table::fwrite(after, after_file, sep = "\t")
  data.table::fwrite(report, report_file, sep = "\t")
  data.table::fwrite(prepared_after, prepared_file, sep = "\t")

  summary <- data.table::data.table(
    metric = c("n_fractions_before", "n_fractions_after", "n_fractions_excluded", "n_prepared_rows_after"),
    value = c(nrow(before), nrow(after), sum(report$excluded, na.rm = TRUE), nrow(prepared_after))
  )
  summary_file <- write_stage_table(cfg, "fraction_exclusion_summary.tsv", summary)

  list(
    annotation_before = before,
    annotation = after,
    prepared = prepared_after,
    exclusion_report = report,
    summary = summary,
    annotation_before_file = before_file,
    annotation_file = after_file,
    exclusion_report_file = report_file,
    prepared_file = prepared_file,
    summary_file = summary_file,
    cache_manifest_file = cache_state$manifest_path
  )
}

stage_cross_run_normalization <- function(cfg, force = FALSE) {
  if (!isTRUE(cfg$normalization$enabled %||% TRUE)) {
    return(list(enabled = FALSE))
  }

  cache_state <- stage_cache_is_valid(
    cfg = cfg,
    stage_name = "cross_run_normalization",
    stage_version = "loess_normalization_v0.2",
    input_paths = c(prepare_data_input_paths(cfg), stage_cache_manifest_path(cfg, "apply_fraction_exclusions")),
    output_keys = c("normalized_input_long", "normalization_qc_summary", "normalization_profile_map"),
    relevant_config = list(
      normalization = cfg$normalization,
      manual_fraction_filtering = cfg$manual_fraction_filtering
    ),
    source_files = file.path(cfg$main_dir, "support_scripts", c("preparation_qc.R", "pipeline_stages.R", "cache_manifest.R")),
    force = force
  )

  if (isTRUE(cache_state$valid) && normalization_artifacts_available(cfg)) {
    log_msg("Using cached cross_run_normalization artifacts; manifest:", cache_state$manifest_path)
    normalized_long <- load_rds_artifact(cfg, "normalized_input_long")
    qc_summary <- load_rds_artifact(cfg, "normalization_qc_summary")
    profile_map <- load_rds_artifact(cfg, "normalization_profile_map")
    annotation_dt <- tryCatch(
      load_rds_artifact(cfg, "fraction_annotation_post_exclusion"),
      error = function(e) NULL
    )
    if (is.null(annotation_dt)) {
      log_msg(
        "Cached normalization artifacts did not include post-exclusion annotation; loading fraction exclusion output.",
        level = "WARN"
      )
      annotation_dt <- stage_apply_fraction_exclusions(cfg, force = force)$annotation
    }

    normalization_dir <- cfg$normalization$output_dir %||% file.path(cfg$output_dir, "normalized")
    if (!grepl("^([A-Za-z]:|/)", normalization_dir)) {
      normalization_dir <- file.path(cfg$root_dir, normalization_dir)
    }
    ensure_dir_path(normalization_dir)

    normalized_file <- file.path(normalization_dir, cfg$normalization$normalized_long_table %||% "diann_normalized_input_long_loess.tsv.gz")
    qc_summary_file <- file.path(normalization_dir, cfg$normalization$qc_summary_table %||% "loess_normalization_qc_summary.tsv")
    profile_map_file <- file.path(normalization_dir, cfg$normalization$profile_map_table %||% "loess_normalization_profile_map.tsv")

    if (!file.exists(normalized_file)) data.table::fwrite(normalized_long, normalized_file, sep = "\t")
    if (!file.exists(qc_summary_file)) data.table::fwrite(qc_summary, qc_summary_file, sep = "\t")
    if (!file.exists(profile_map_file)) data.table::fwrite(profile_map, profile_map_file, sep = "\t")

    return(list(
      normalized = normalized_long,
      qc_summary = qc_summary,
      profile_map = profile_map,
      annotation = annotation_dt,
      normalized_file = normalized_file,
      qc_summary_file = qc_summary_file,
      profile_map_file = profile_map_file
    ))
  } else {
    log_msg("cross_run_normalization cache invalidated:", cache_state$reason)
  }

  prepared_outputs <- stage_apply_fraction_exclusions(cfg, force = force)
  annotation_dt <- prepared_outputs$annotation
  prepared_dt <- prepared_outputs$prepared

  normalized_outputs <- normalize_prepared_input_loess(
    prepared_dt = prepared_dt,
    annotation_dt = annotation_dt,
    span = cfg$normalization$loess_span %||% 0.1
  )

  normalization_dir <- cfg$normalization$output_dir %||% file.path(cfg$output_dir, "normalized")
  if (!grepl("^([A-Za-z]:|/)", normalization_dir)) {
    normalization_dir <- file.path(cfg$root_dir, normalization_dir)
  }
  ensure_dir_path(normalization_dir)

  normalized_file <- file.path(normalization_dir, cfg$normalization$normalized_long_table %||% "diann_normalized_input_long_loess.tsv.gz")
  qc_summary_file <- file.path(normalization_dir, cfg$normalization$qc_summary_table %||% "loess_normalization_qc_summary.tsv")
  profile_map_file <- file.path(normalization_dir, cfg$normalization$profile_map_table %||% "loess_normalization_profile_map.tsv")

  data.table::fwrite(normalized_outputs$normalized_long, normalized_file, sep = "\t")
  data.table::fwrite(normalized_outputs$qc_summary, qc_summary_file, sep = "\t")
  data.table::fwrite(normalized_outputs$profile_map, profile_map_file, sep = "\t")
  save_rds_artifact(cfg, "normalized_input_long", normalized_outputs$normalized_long)
  save_rds_artifact(cfg, "normalization_qc_summary", normalized_outputs$qc_summary)
  save_rds_artifact(cfg, "normalization_profile_map", normalized_outputs$profile_map)
  manifest_path <- write_stage_cache_manifest(cfg, cache_state$manifest, cache_state$manifest_path)

  list(
    normalized = normalized_outputs$normalized_long,
    qc_summary = normalized_outputs$qc_summary,
    profile_map = normalized_outputs$profile_map,
    annotation = annotation_dt,
    normalized_file = normalized_file,
    qc_summary_file = qc_summary_file,
    profile_map_file = profile_map_file,
    cache_manifest_file = manifest_path
  )
}

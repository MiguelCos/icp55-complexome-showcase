required_contract_paths_for_mode_calibrated <- function(cfg) {
  mode <- get_prepare_input_mode(cfg)

  if (identical(mode, "fragpipe_psm")) {
    return(c("fraction_annotation", "fragpipe_psm_tsv", "protein_annotation", "calibration_table", "fasta_file"))
  }

  if (mode %in% c("diann_report_parquet", "diann_report_tsv")) {
    return(c("fraction_annotation", "diann_report_parquet", "protein_annotation", "calibration_table", "fasta_file"))
  }

  c("fraction_annotation", "existing_pcp", "protein_annotation", "calibration_table", "fasta_file")
}

resolve_serialized_artifact_path <- function(cfg, explicit_path = NULL, artifact_key = NULL, fallback_paths = character(0)) {
  override_path <- if (!is.null(artifact_key)) cfg$artifacts$overrides[[artifact_key]] %||% NULL else NULL
  candidates <- c(explicit_path, override_path)

  if (!is.null(artifact_key)) {
    candidates <- c(candidates, artifact_file(cfg, artifact_key))
  }

  candidates <- c(candidates, fallback_paths)
  resolve_first_existing_path(candidates)
}

resolve_ccprofiler_input_table <- function(cfg, force = FALSE) {
  if (isTRUE(cfg$normalization$enabled %||% TRUE)) {
    normalization_outputs <- stage_cross_run_normalization(cfg, force = force)
    normalized_long <- data.table::as.data.table(normalization_outputs$normalized)
    if ("Intensity_loess" %in% names(normalized_long)) {
      return(list(
        input = normalized_long[, .(filename, protein_id, peptide_id, Sequence, Intensity = Intensity_loess)],
        annotation = normalization_outputs$annotation,
        source = "normalized_input_long"
      ))
    }
  }

  prepare_outputs <- stage_apply_fraction_exclusions(cfg, force = force)
  list(
    input = prepare_outputs$prepared[, .(filename, protein_id, peptide_id, Sequence, Intensity)],
    annotation = prepare_outputs$annotation,
    source = "prepared_input_long"
  )
}

summarize_traces_list <- function(traces_list) {
  data.table::data.table(
    sample = names(traces_list),
    n_traces = vapply(traces_list, function(one_sample) nrow(as.data.table(one_sample$traces)), integer(1)),
    n_trace_annotations = vapply(traces_list, function(one_sample) nrow(as.data.table(one_sample$trace_annotation)), integer(1)),
    n_fractions = vapply(traces_list, function(one_sample) length(setdiff(names(as.data.table(one_sample$traces)), "id")), integer(1))
  )
}

summarize_feature_table <- function(feature_table, label) {
  feature_dt <- as.data.table(feature_table)
  data.table::data.table(
    table_name = label,
    n_rows = nrow(feature_dt),
    n_proteins = if ("protein_id" %in% names(feature_dt)) uniqueN(feature_dt$protein_id) else NA_integer_,
    n_entities = if ("entity_id" %in% names(feature_dt)) uniqueN(feature_dt$entity_id) else NA_integer_,
    n_proteoforms = if ("proteoform_id" %in% names(feature_dt)) uniqueN(feature_dt$proteoform_id, na.rm = TRUE) else NA_integer_
  )
}

write_stage_table <- function(cfg, file_name, table) {
  output_path <- file.path(cfg$reports_dir, file_name)
  data.table::fwrite(table, output_path, sep = "\t")
  output_path
}

prepare_data_artifacts_available <- function(cfg) {
  if (isTRUE(cfg$ptm_annotation$enabled %||% TRUE) && is.null(artifact_file(cfg, 'identified_ptms', must_exist = TRUE))) {
    return(FALSE)
  }
  all(vapply(
    c(
      "fraction_annotation_standardized",
      "standardized_search_table",
      "pcp_data_for_ccprofiler",
      "trace_annotation_enriched",
      "prepared_data_bundle",
      "prepared_input_long",
      "sample_inventory"
    ),
    function(key) !is.null(artifact_file(cfg, key, must_exist = TRUE)),
    logical(1)
  ))
}

prepare_data_input_paths <- function(cfg) {
  mode <- get_prepare_input_mode(cfg)
  search_path <- switch(
    mode,
    fragpipe_psm = cfg$paths$fragpipe_psm_tsv,
    diann_report_parquet = get_input_file_config(cfg, "diann_report") %||% cfg$paths$diann_report_parquet,
    diann_report_tsv = get_input_file_config(cfg, "diann_report") %||% cfg$paths$diann_report_tsv,
    existing_pcp = get_input_file_config(cfg, "existing_pcp") %||% cfg$paths$existing_pcp,
    NULL
  )
  protein_filter_list <- protein_filtering_resolve_list_file(cfg)
  unique(c(search_path, cfg$paths$fraction_annotation, cfg$paths$trace_annotation, cfg$paths$fasta_file, protein_filter_list))
}

prepare_data_source_files <- function(cfg) {
  file.path(
    cfg$main_dir,
    "support_scripts",
    c(
      "pipeline_stages.R",
      "search_to_pcp.R",
      "terminer_annotation.R",
      "protein_filtering.R",
      "fraction_exclusion.R",
      "cache_manifest.R",
      "science/preparation/peptide_ptm_policy.R",
      "science/preparation/ptm_annotation.R",
      "proteoform_strict_filtering.R"
    )
  )
}

normalization_artifacts_available <- function(cfg) {
  all(vapply(
    c("normalized_input_long", "normalization_qc_summary", "normalization_profile_map"),
    function(key) !is.null(artifact_file(cfg, key, must_exist = TRUE)),
    logical(1)
  ))
}

stage_contracts_without_focus <- function(cfg, force = FALSE) {
  required_path_names <- required_contract_paths_for_mode(cfg)
  path_status <- data.table::rbindlist(lapply(required_path_names, function(path_name) {
    path_value <- cfg$paths[[path_name]] %||% cfg$input$files[[path_name]]
    if (path_name %in% c("diann_report_parquet", "diann_report_tsv")) {
      path_value <- path_value %||% cfg$input$files$diann_report
    }
    if (identical(path_name, "fragpipe_psm_tsv")) {
      path_value <- path_value %||% cfg$input$files$fragpipe_psm
    }
    data.table::data.table(
      path_name = path_name,
      path = as.character(path_value %||% ""),
      exists = !is.null(path_value) && file.exists(path_value)
    )
  }))

  stage_summary <- data.table::data.table(
    item = c("config_path", "root_dir", "output_dir", "reports_dir", "prepared_dir", "input_mode"),
    value = c(cfg$config_path, cfg$root_dir, cfg$output_dir, cfg$reports_dir, cfg$prepared_dir, get_prepare_input_mode(cfg))
  )

  report_file <- write_stage_table(cfg, "contracts_path_status.tsv", path_status)

  list(summary = stage_summary, path_status = path_status, report_file = report_file)
}

stage_annotation_qc <- function(cfg, force = FALSE) {
  annotation_dt <- build_annotation_table(cfg)
  validation <- validate_fraction_annotation_table(annotation_dt)

  standardized_dt <- read_standardized_search_table(cfg, annotation_dt, verbose = isTRUE(cfg$runtime$verbose))
  standardized_dt <- protein_filtering_apply(standardized_dt, cfg)$data
  prepared_dt <- prepared_long_from_pcp(pcp_from_standardized_search(standardized_dt))
  coverage_dt <- build_prepared_annotation_coverage(prepared_dt, annotation_dt)
  summary_dt <- validation$summary

  coverage_issues <- data.table::data.table(
    metric = c("n_annotation_rows_without_prepared_data", "n_prepared_rows_without_annotation"),
    value = c(sum(coverage_dt$missing_in_prepared, na.rm = TRUE), sum(coverage_dt$missing_in_annotation, na.rm = TRUE))
  )
  summary_dt <- data.table::rbindlist(list(summary_dt, coverage_issues), use.names = TRUE, fill = TRUE)

  issues_file <- write_stage_table(cfg, "annotation_qc_issues.tsv", validation$issues)
  summary_file <- write_stage_table(cfg, "annotation_qc_summary.tsv", summary_dt)
  coverage_file <- write_stage_table(cfg, "annotation_prepared_coverage.tsv", coverage_dt)

  list(
    annotation = annotation_dt,
    prepared = prepared_dt,
    validation = validation,
    coverage = coverage_dt,
    summary = summary_dt,
    issues_file = issues_file,
    summary_file = summary_file,
    coverage_file = coverage_file
  )
}

stage_prepare_data <- function(cfg, force = FALSE) {
  protein_filter_report_file <- file.path(cfg$reports_dir, "protein_filtering_removed.tsv")
  protein_filter_summary_file <- file.path(cfg$reports_dir, "protein_filtering_summary.tsv")
  cache_state <- stage_cache_is_valid(
    cfg = cfg,
    stage_name = "prepare_data",
    stage_version = "prepare_data_v0.5",
    input_paths = prepare_data_input_paths(cfg),
    output_keys = c(
      'identified_ptms',
      "fraction_annotation_standardized",
      "standardized_search_table",
      "pcp_data_for_ccprofiler",
      "trace_annotation_enriched",
      "prepared_data_bundle",
      "prepared_input_long",
      "sample_inventory"
    ),
    relevant_config = list(
      ptm_annotation = cfg$ptm_annotation,
      pool_unimod_ids = cfg$ptm_policy$pool_unimod_ids,
      input = cfg$input,
      paths = cfg$paths,
      conversion = cfg$conversion,
      fragpipe = cfg$fragpipe,
      protein_filtering = cfg$protein_filtering,
      semi_specific_annotation = cfg$semi_specific_annotation
    ),
    source_files = prepare_data_source_files(cfg),
    force = force
  )

  if (isTRUE(cache_state$valid) && prepare_data_artifacts_available(cfg)) {
    log_msg("Using cached prepare_data artifacts; manifest:", cache_state$manifest_path)
    annotation_dt <- load_rds_artifact(cfg, "fraction_annotation_standardized")
    standardized_search_table <- load_rds_artifact(cfg, "standardized_search_table")
    pcp_data <- load_rds_artifact(cfg, "pcp_data_for_ccprofiler")
    trace_annotation <- load_rds_artifact(cfg, "trace_annotation_enriched")
    prepared_bundle <- load_rds_artifact(cfg, "prepared_data_bundle")
    prepared_dt <- load_rds_artifact(cfg, "prepared_input_long")
    sample_inventory <- load_rds_artifact(cfg, "sample_inventory")
    identified_ptms <- load_rds_artifact(cfg, 'identified_ptms')
    identified_ptms_file <- file.path(cfg$prepared_dir, 'identified_ptms.tsv')
    validation <- validate_fraction_annotation_table(annotation_dt)
    coverage_dt <- build_prepared_annotation_coverage(prepared_dt, annotation_dt)
    issues_file <- write_stage_table(cfg, "annotation_qc_issues.tsv", validation$issues)
    summary_file <- write_stage_table(cfg, "annotation_qc_summary.tsv", validation$summary)
    coverage_file <- write_stage_table(cfg, "annotation_prepared_coverage.tsv", coverage_dt)
    annotation_file <- file.path(cfg$prepared_dir, "fraction_annotation_standardized.tsv")
    prepared_file <- file.path(cfg$prepared_dir, "prepared_input_long.tsv.gz")
    standardized_file <- file.path(cfg$prepared_dir, "standardized_search_table.tsv.gz")
    pcp_file <- file.path(cfg$prepared_dir, "pcp_data_for_ccprofiler.tsv")
    trace_annotation_file <- file.path(cfg$prepared_dir, "trace_annotation_enriched.tsv")
    bundle_file <- artifact_file(cfg, "prepared_data_bundle")
    sample_inventory_file <- file.path(cfg$prepared_dir, "sample_inventory.tsv")

    if (!file.exists(annotation_file)) data.table::fwrite(annotation_dt, annotation_file, sep = "\t")
    if (!file.exists(prepared_file)) data.table::fwrite(prepared_dt, prepared_file, sep = "\t")
    if (!file.exists(standardized_file)) data.table::fwrite(standardized_search_table, standardized_file, sep = "\t")
    if (!file.exists(pcp_file)) data.table::fwrite(pcp_data, pcp_file, sep = "\t")
    if (!file.exists(trace_annotation_file)) data.table::fwrite(trace_annotation, trace_annotation_file, sep = "\t")
    if (!file.exists(sample_inventory_file)) data.table::fwrite(sample_inventory, sample_inventory_file, sep = "\t")

    return(list(
      annotation = annotation_dt,
      validation = validation,
      standardized_search_table = standardized_search_table,
      pcp_data = pcp_data,
      trace_annotation = trace_annotation,
      identified_ptms = identified_ptms,
      identified_ptms_file = identified_ptms_file,
      prepared_data_bundle = prepared_bundle,
      prepared = prepared_dt,
      coverage = coverage_dt,
      sample_inventory = sample_inventory,
      annotation_file = annotation_file,
      standardized_file = standardized_file,
      pcp_file = pcp_file,
      trace_annotation_file = trace_annotation_file,
      bundle_file = bundle_file,
      prepared_file = prepared_file,
      sample_inventory_file = sample_inventory_file,
      protein_filter_report_file = if (file.exists(protein_filter_report_file)) protein_filter_report_file else NA_character_,
      protein_filter_summary_file = if (file.exists(protein_filter_summary_file)) protein_filter_summary_file else NA_character_,
      issues_file = issues_file,
      summary_file = summary_file,
      coverage_file = coverage_file
    ))
  } else {
    log_msg("prepare_data cache invalidated:", cache_state$reason)
  }

  annotation_dt <- build_annotation_table(cfg)
  validation <- validate_fraction_annotation_table(annotation_dt)
  issues_file <- write_stage_table(cfg, "annotation_qc_issues.tsv", validation$issues)
  summary_file <- write_stage_table(cfg, "annotation_qc_summary.tsv", validation$summary)
  assert_valid_annotation(
    validation,
    fail_on_error = isTRUE(cfg$annotation_qc$fail_on_error %||% cfg$runtime$fail_fast %||% TRUE)
  )

  standardized_search_table <- read_standardized_search_table(cfg, annotation_dt, verbose = isTRUE(cfg$runtime$verbose))
  protein_filter_result <- protein_filtering_apply(standardized_search_table, cfg)
  standardized_search_table <- protein_filter_result$data
  data.table::fwrite(protein_filter_result$report, protein_filter_report_file, sep = "\t")
  data.table::fwrite(protein_filter_result$summary, protein_filter_summary_file, sep = "\t")
  log_msg(
    "Protein filtering retained",
    protein_filter_result$summary[metric == "retained_proteins", value],
    "of",
    protein_filter_result$summary[metric == "input_proteins", value],
    "proteins."
  )
  standardized_search_table <- enrich_standardized_search_protein_metadata(standardized_search_table, cfg)
  termini_result <- annotate_search_table_with_termini(standardized_search_table, cfg)
  standardized_search_table <- termini_result$data
  ptm_result <- extract_search_ptms(standardized_search_table, cfg = cfg)
  identified_ptms <- ptm_result$ptms
  pooled_ids <- peptide_ptm_policy(cfg)$pool
  if (length(pooled_ids)) {
    membership <- peptide_pool_membership(
      search = standardized_search_table,
      ptms = identified_ptms,
      pool = pooled_ids,
      termini = termini_result$feature_annotation
    )
    standardized_search_table[membership, on = "peptide_feature_id",
      analysis_peptide_id := i.analysis_peptide_id]
  }

  pcp_data <- pcp_from_standardized_search(standardized_search_table)
  prepared_dt <- prepared_long_from_pcp(pcp_data)
  coverage_dt <- build_prepared_annotation_coverage(prepared_dt, annotation_dt)
  coverage_file <- write_stage_table(cfg, "annotation_prepared_coverage.tsv", coverage_dt)

  prepared_dir <- cfg$prepared_dir
  ensure_dir_path(prepared_dir)

  annotation_file <- file.path(prepared_dir, "fraction_annotation_standardized.tsv")
  standardized_file <- file.path(prepared_dir, "standardized_search_table.tsv.gz")
  pcp_file <- file.path(prepared_dir, "pcp_data_for_ccprofiler.tsv")
  trace_annotation_file <- file.path(prepared_dir, "trace_annotation_enriched.tsv")
  prepared_file <- file.path(prepared_dir, "prepared_input_long.tsv.gz")
  sample_inventory_file <- file.path(prepared_dir, "sample_inventory.tsv")

  identified_ptms_file <- file.path(prepared_dir, 'identified_ptms.tsv')
  optional_trace_annotation <- NULL
  if (!is.null(cfg$paths$trace_annotation) && file.exists(cfg$paths$trace_annotation)) {
    optional_trace_annotation <- data.table::fread(cfg$paths$trace_annotation)
  }
  trace_annotation <- trace_annotation_from_search(standardized_search_table, optional_trace_annotation)
  if (!is.null(termini_result$feature_annotation)) {
    term_cols <- setdiff(names(termini_result$feature_annotation), "peptide_feature_id")
    trace_annotation[, (intersect(term_cols, names(trace_annotation))) := NULL]
    trace_annotation <- merge(
      trace_annotation,
      termini_result$feature_annotation,
      by = "peptide_feature_id",
      all.x = TRUE,
      all.y = FALSE,
      sort = FALSE
    )
  }
  trace_annotation <- join_ptms_to_peptides(trace_annotation, identified_ptms)

  sample_inventory <- annotation_dt[, .(
    n_files = uniqueN(filename),
    n_fractions = uniqueN(fraction_number)
  ), by = .(condition, replicate, sample)]

  provenance <- list(
    stage = "prepare_data",
    source_engine = get_prepare_input_mode(cfg),
    termini_annotation = termini_result$provenance,
    created_at = as.character(Sys.time())
  )
  prepared_bundle <- prepare_data_bundle(
    pcp_data = pcp_data,
    trace_annotation = trace_annotation,
    fraction_annotation = annotation_dt,
    standardized_search_table = standardized_search_table,
    config_used = cfg,
    provenance = provenance,
    cache_metadata = cache_state$manifest
  )

  reference_pcp <- cfg$output_contracts$reference_pcp %||% cfg$paths$reference_pcp %||% NULL
  pcp_comparison <- compare_pcp_to_reference(pcp_data, reference_pcp)
  data.table::fwrite(identified_ptms, identified_ptms_file, sep = '\t')
  pcp_comparison_file <- write_stage_table(cfg, "pcp_reference_comparison.tsv", pcp_comparison)

  data.table::fwrite(annotation_dt, annotation_file, sep = "\t")
  data.table::fwrite(standardized_search_table, standardized_file, sep = "\t")
  data.table::fwrite(pcp_data, pcp_file, sep = "\t")
  data.table::fwrite(trace_annotation, trace_annotation_file, sep = "\t")
  data.table::fwrite(prepared_dt, prepared_file, sep = "\t")
  data.table::fwrite(sample_inventory, sample_inventory_file, sep = "\t")
  save_rds_artifact(cfg, "fraction_annotation_standardized", annotation_dt)
  save_rds_artifact(cfg, "standardized_search_table", standardized_search_table)
  save_rds_artifact(cfg, "pcp_data_for_ccprofiler", pcp_data)
  save_rds_artifact(cfg, "trace_annotation_enriched", trace_annotation)
  save_rds_artifact(cfg, "prepared_data_bundle", prepared_bundle)
  save_rds_artifact(cfg, "prepared_input_long", prepared_dt)
  save_rds_artifact(cfg, "sample_inventory", sample_inventory)
  save_rds_artifact(cfg, 'identified_ptms', identified_ptms)
  manifest_path <- write_stage_cache_manifest(cfg, cache_state$manifest, cache_state$manifest_path)

  list(
    annotation = annotation_dt,
    validation = validation,
    standardized_search_table = standardized_search_table,
    pcp_data = pcp_data,
    trace_annotation = trace_annotation,
    identified_ptms = identified_ptms,
    identified_ptms_file = identified_ptms_file,
    prepared_data_bundle = prepared_bundle,
    prepared = prepared_dt,
    coverage = coverage_dt,
    pcp_comparison = pcp_comparison,
    sample_inventory = sample_inventory,
    annotation_file = annotation_file,
    standardized_file = standardized_file,
    pcp_file = pcp_file,
    trace_annotation_file = trace_annotation_file,
    bundle_file = artifact_file(cfg, "prepared_data_bundle"),
    prepared_file = prepared_file,
    sample_inventory_file = sample_inventory_file,
    protein_filter_report_file = protein_filter_report_file,
    protein_filter_summary_file = protein_filter_summary_file,
    pcp_comparison_file = pcp_comparison_file,
    cache_manifest_file = manifest_path,
    issues_file = issues_file,
    summary_file = summary_file,
    coverage_file = coverage_file
  )
}

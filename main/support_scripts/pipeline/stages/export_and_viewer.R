stage_terminal_exports_calibrated <- function(cfg, force = FALSE) {
  cfg <- apply_entity_mode(cfg)

  peptide_path <- resolve_serialized_artifact_path(
    cfg = cfg,
    explicit_path = cfg$paths$peptide_traces_rds %||% NULL,
    artifact_key = "peptide_traces",
    fallback_paths = c(
      file.path(cfg$output_dir, "tracesList_location.rds"),
      file.path(cfg$output_dir, "pepTracesList_filtered.rda"),
      file.path(cfg$output_dir, "traces_list.rds")
    )
  )

  if (is.null(peptide_path)) {
    stop("No peptide traces object found for terminal export stage. Put `tracesList_location.rds` in the configured rds folder or set `artifacts.overrides.peptide_traces`.")
  }

  proteoform_path <- resolve_serialized_artifact_path(
    cfg = cfg,
    explicit_path = cfg$paths$proteoform_traces_rds %||% NULL,
    artifact_key = "proteoform_traces",
    fallback_paths = c(file.path(cfg$output_dir, "prot_traces_list.rds"))
  )
  protein_path <- resolve_serialized_artifact_path(
    cfg = cfg,
    explicit_path = cfg$paths$protein_traces_rds %||% NULL,
    artifact_key = "protein_traces",
    fallback_paths = c(file.path(cfg$output_dir, "protein_traces_list.rds"))
  )

  independent_protein_path <- resolve_serialized_artifact_path(
    cfg = cfg,
    explicit_path = cfg$paths$protein_traces_independent_rds %||% NULL,
    artifact_key = "protein_traces_independent",
    fallback_paths = file.path(cfg$output_dir, "protein_traces_independent.rds")
  )

  protein_abundance_path <- independent_protein_path %||% protein_path

  protein_abundance_source <- if (!is.null(independent_protein_path)) {
    "independent_pre_calling_top_n"
  } else if (!is.null(protein_path)) {
    "legacy_protein_traces"
  } else {
    "legacy_peptide_sum"
  }

  protein_source_description <- switch(
    protein_abundance_source,
    independent_pre_calling_top_n = "independent protein-level top-N quantification before proteoform calling",
    legacy_protein_traces = "legacy protein-traces artifact",
    legacy_peptide_sum = "legacy peptide-sum fallback"
  )

  if (is.null(independent_protein_path)) {
    warning(
      "Independent protein abundance artifact is unavailable. Terminal export uses ",
      protein_source_description,
      ". Provenance is recorded in protein_abundance_source.tsv.",
      call. = FALSE
    )
  }

  cfg$viewer$metadata$comments <- paste_nonempty(
    as.character(cfg$viewer$metadata$comments %||% character(0)),
    paste0("Protein abundance source is ", protein_source_description, ".")
  )

  protein_source_report <- data.table::data.table(
    source = protein_abundance_source,
    artifact = switch(
      protein_abundance_source,
      independent_pre_calling_top_n = "protein_traces_independent",
      legacy_protein_traces = "protein_traces",
      legacy_peptide_sum = "peptide_traces"
    ),
    path = protein_abundance_path %||% peptide_path,
    configured_top_n = cfg$protein_level_quantification$topN %||% cfg$protein_quantification$topN %||% 4,
    quantification_level = "protein_id"
  )

  protein_source_report_file <- write_stage_table(
    cfg,
    "protein_abundance_source.tsv",
    protein_source_report
  )

  protein_features_path <- resolve_serialized_artifact_path(
    cfg = cfg,
    explicit_path = cfg$paths$protein_features_rds %||% NULL,
    artifact_key = "protein_features",
    fallback_paths = c(
      file.path(cfg$output_dir, "proteinFeatures.rds"),
      file.path(cfg$output_dir, "protein_features.rds")
    )
  )
  proteoform_features_path <- resolve_serialized_artifact_path(
    cfg = cfg,
    explicit_path = cfg$paths$proteoform_features_rds %||% NULL,
    artifact_key = "proteoform_features",
    fallback_paths = c(
      file.path(cfg$output_dir, "proteoformSpecificFeatures.rds"),
      file.path(cfg$output_dir, "proteoform_features.rds")
    )
  )

  da_summary_path <- resolve_serialized_artifact_path(
    cfg = cfg,
    explicit_path = cfg$paths$differential_abundance_summary_tsv %||% NULL,
    artifact_key = "differential_abundance_summary",
    fallback_paths = file.path(cfg$output_dir, as.character(cfg$viewer$da_summary_candidates %||% character(0)))
  )

  peptide_traces <- read_serialized_object(peptide_path)
  proteoform_traces <- if (!is.null(proteoform_path)) read_serialized_object(proteoform_path) else NULL
  protein_traces <- if (!is.null(protein_abundance_path)) read_serialized_object(protein_abundance_path) else NULL
  protein_features <- if (!is.null(protein_features_path)) read_serialized_object(protein_features_path) else NULL
  proteoform_features <- if (!is.null(proteoform_features_path)) read_serialized_object(proteoform_features_path) else NULL

  if (isFALSE(cfg$proteoform_calling$enabled)) {
    proteoform_traces <- NULL

    proteoform_features <- NULL
  }

  viewer_outputs <- write_viewer_exports(
    cfg = cfg,
    peptide_traces_list = peptide_traces,
    proteoform_traces_list = proteoform_traces,
    protein_traces_list = protein_traces,
    protein_annotation = cfg$paths$protein_annotation,
    differential_abundance = da_summary_path
  )

  trace_feature_outputs <- write_trace_feature_scaffolds(
    cfg = cfg,
    peptide_traces_list = peptide_traces,
    protein_features = protein_features,
    proteoform_features = proteoform_features
  )

  export_summary <- data.table::data.table(
    output_type = c(
      "peptide_viewer_tsv",
      "peptide_viewer_json",
      "proteoform_viewer_tsv",
      "proteoform_viewer_json",
      "trace_features_protein_proteoform_tsv",
      "trace_features_peptide_tsv",
      "protein_abundance_source"
    ),
    file = c(
      viewer_outputs$peptide$tsv,
      viewer_outputs$peptide$json,
      viewer_outputs$proteoform$tsv,
      viewer_outputs$proteoform$json,
      trace_feature_outputs$protein_proteoform_file,
      trace_feature_outputs$peptide_file,
      protein_source_report_file
    )
  )

  if (!is.null(viewer_outputs$combined)) {
    export_summary <- data.table::rbindlist(
      list(
        export_summary,
        data.table::data.table(
          output_type = c("combined_viewer_tsv", "combined_viewer_json"),
          file = c(viewer_outputs$combined$tsv, viewer_outputs$combined$json)
        )
      ),
      use.names = TRUE,
      fill = TRUE
    )
  }

  report_file <- write_stage_table(cfg, "terminal_exports_summary.tsv", export_summary)

  list(
    viewer = viewer_outputs,
    trace_features = trace_feature_outputs,
    summary = export_summary,
    report_file = report_file,
    protein_abundance_source = protein_abundance_source,
    protein_abundance_source_report = protein_source_report_file
  )
}

data_viewer_compat_config <- function(cfg) {
  if (!is.null(cfg$data_viewer)) return(cfg)
  minimal_cfg <- cfg$minimal_viewer %||% list()
  explorer_cfg <- cfg$explorer_app %||% list()
  old_output <- minimal_cfg$output_dir %||% explorer_cfg$output_dir %||% file.path(cfg$output_dir %||% "data/output", "data_viewer")
  cfg$data_viewer <- list(
    enabled = isTRUE(minimal_cfg$enabled %||% FALSE) || isTRUE(explorer_cfg$enabled %||% FALSE),
    output_dir = file.path(dirname(old_output), "data_viewer"),
    contract_version = data_viewer_contract_version,
    shard_count = 256L,
    input = list(
      profile_tsv = minimal_cfg$input_profile_tsv %||% NULL,
      metadata_json = minimal_cfg$input_metadata_json %||% NULL,
      profile_column_pattern = minimal_cfg$profile_column_pattern %||% "^[^|]+\\|[0-9]+$",
      id_column = minimal_cfg$id_column %||% NULL
    ),
    minimal = list(enabled = isTRUE(minimal_cfg$enabled %||% TRUE), max_network_edges = minimal_cfg$max_network_edges %||% 10000L),
    quant = list(enabled = FALSE),
    extended = list(enabled = isTRUE(explorer_cfg$enabled %||% FALSE)),
    related_viewers = minimal_cfg$related_viewers %||% list(),
    interaction_scoring_dir = minimal_cfg$interaction_scoring_dir %||% NULL
  )
  cfg
}

stage_data_viewer_calibrated <- function(cfg, force = FALSE, targets = c("minimal", "quant", "extended")) {
  cfg <- data_viewer_compat_config(cfg)
  if (!isTRUE(cfg$data_viewer$enabled %||% TRUE)) return(NULL)
  configured_source <- cfg$data_viewer$input$profile_sources
  if (is.null(configured_source) || !length(configured_source)) {
    configured_source <- cfg$data_viewer$input$profile_tsvs
  }
  if (is.null(configured_source) || !length(configured_source)) {
    configured_source <- cfg$data_viewer$input$profile_tsv
  }
  has_explicit_source <- !is.null(configured_source) && length(configured_source)
  source <- if (has_explicit_source) {
    list(
      profile_tsv = configured_source,
      metadata_json = data_viewer_resolve_path(cfg$data_viewer$input$metadata_json %||% NULL, cfg, must_exist = TRUE),
      source_level = "configured"
    )
  } else if (isTRUE(force)) NULL else resolve_minimal_viewer_source(cfg)
  if (!is.null(source) && is.null(source$profile_tsv)) source <- NULL
  terminal_outputs <- NULL
  if (is.null(source)) {
    terminal_outputs <- stage_terminal_exports(cfg, force = force)
    source <- resolve_minimal_viewer_source(cfg, terminal_outputs = terminal_outputs)
  }
  if (is.null(source)) stop("Could not resolve a terminal wide profile export for the data_viewer stage.")
  result <- write_standardized_data_viewer(
    cfg = cfg,
    profile_tsv = source$profile_tsv,
    metadata_json = source$metadata_json,
    targets = targets
  )
  summary <- data.table::data.table(
    output_type = c("data_viewer_landing", "data_viewer_minimal", "data_viewer_quant", "data_viewer_extended", "data_viewer_manifest"),
    file = c(result$index, result$minimal_index %||% NA_character_, result$quant_index %||% NA_character_, result$extended_index %||% NA_character_, result$manifest),
    bootstrap_bytes = result$bootstrap_bytes
  )
  if (!is.null(result$portal_package)) {
    summary <- data.table::rbindlist(list(
      summary,
      data.table::data.table(
        output_type = c("portal_bundle", "portal_zip", "portal_validation_report", "portal_admin_parameters"),
        file = c(
          result$portal_package$output_dir,
          result$portal_package$zip %||% NA_character_,
          result$portal_package$validation_report,
          result$portal_package$admin_parameters
        ),
        bootstrap_bytes = NA_real_
      )
    ), use.names = TRUE, fill = TRUE)
  }
  report_file <- write_stage_table(cfg, "data_viewer_summary.tsv", summary)
  c(result, list(summary = summary, report_file = report_file, terminal_outputs = terminal_outputs))
}

stage_minimal_viewer <- function(cfg, force = FALSE) {
  warning("Pipeline stage 'minimal_viewer' is deprecated; using the static data_viewer minimal target.", call. = FALSE)
  stage_data_viewer(cfg, force = force, targets = "minimal")
}

stage_explorer_app <- function(cfg, force = FALSE) {
  warning("Pipeline stage 'explorer_app' is deprecated; using the static data_viewer extended target. No RDS or Shiny bundle is generated.", call. = FALSE)
  stage_data_viewer(cfg, force = force, targets = "extended")
}

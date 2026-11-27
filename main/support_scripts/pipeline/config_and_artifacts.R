guess_standard_pipeline_main_dir <- function() {
  option_dir <- getOption("standard_pipeline.main_dir", default = NULL)
  candidates <- c(
    option_dir,
    getwd(),
    file.path(getwd(), "main"),
    file.path(getwd(), ".."),
    file.path(getwd(), "..", "main")
  )

  candidates <- unique(candidates[!is.na(candidates) & nzchar(candidates)])

  for (candidate in candidates) {
    normalized <- normalizePath(candidate, winslash = "/", mustWork = FALSE)
    if (file.exists(file.path(normalized, "support_scripts", "pipeline_utils.R"))) {
      return(normalized)
    }
  }

  stop("Could not determine standardized pipeline main directory.")
}

default_artifact_filenames <- function() {
  list(
    standardized_search_table = "standardized_search_table.rds",
    pcp_data_for_ccprofiler = "pcp_data_for_ccprofiler.rds",
    trace_annotation_enriched = "trace_annotation_enriched.rds",
    identified_ptms = "identified_ptms.rds",
    protein_features_uniprot = "protein_features_uniprot.rds",
    peptide_feature_annotation = "peptide_feature_annotation.rds",
    prepared_data_bundle = "prepared_data_bundle.rds",
    fraction_annotation_standardized = "fraction_annotation_standardized.rds",
    fraction_annotation_before_exclusion = "fraction_annotation_before_exclusion.rds",
    fraction_annotation_post_exclusion = "fraction_annotation_post_exclusion.rds",
    fraction_exclusion_report = "fraction_exclusion_report.rds",
    fraction_auto_exclusion_candidates = "fraction_auto_exclusion_candidates.rds",
    prepared_input_long_post_exclusion = "prepared_input_long_post_exclusion.rds",
    prepared_input_long = "prepared_input_long.rds",
    sample_inventory = "sample_inventory.rds",
    normalized_input_long = "normalized_input_long_loess.rds",
    normalization_qc_summary = "loess_normalization_qc_summary.rds",
    normalization_profile_map = "loess_normalization_profile_map.rds",
    mw_calibration_protein_profiles = "mw_calibration_protein_profiles.rds",
    pep_traces_raw_import_only = "pepTracesRaw_import_only.rds",
    pep_traces_raw = "pepTracesRaw.rds",
    design_matrix = "design_matrix.rds",
    calibration = "calibration.rds",
    traces_integrated_iso_pos = "traces_integrated_iso_pos.rds",
    traces_integrated_start_end = "traces_integrated_start_end.rds",
    pep_traces_representative_peps = "pepTracesRepresentativePeps.rds",
    pep_traces_cons_ids = "pepTracesConsIds.rds",
    pep_traces_cons_ids_multi_pep = "pepTracesConsIds_multiPep.rds",
    pep_traces_filtered = "pepTracesList_filtered.rds",
    traces_scored = "traces_scored.rds",
    traces_location = "traces_location.rds",
    peptide_traces = "tracesList_location.rds",
    traces_list_pep_clusters = "traces_list_pepClusters.rds",
    traces_sum_pep_clusters = "traces_sum_pepClusters.rds",
    protein_features = "proteinFeatures.rds",
    proteoform_features = "proteoformFeaturesResolved.rds",
    filtered_proteoform_features = "filteredDataProteoformResolved.rds",
    proteoform_filtering_report = "proteoform_filtering_report.rds",
    filtered_out_proteoform_candidates = "filtered_out_proteoform_candidates.rds",
    proteoform_qc_summary = "proteoform_qc_summary.rds",
    proteoform_traces = "prot_traces_list.rds",
    protein_traces = "protein_traces_list.rds",
    protein_traces_independent = "protein_traces_independent.rds",
    condition_feature_calls = "condition_feature_calls.rds",
    explorer_bundle = "ccprofiler_explorer_bundle.rds",
    differential_feature_vals = "differential_feature_vals.rds",
    differential_feature_vals_filled = "differential_feature_vals_filled.rds",
    differential_peptide_tests = "differential_peptide_tests.rds",
    differential_proteoform_tests = "differential_proteoform_tests.rds",
    differential_protein_tests = "differential_protein_tests.rds",
    manhattan_differential_summary = "manhattan_differential_summary.rds",
    manhattan_pairwise_distances = "manhattan_pairwise_distances.rds",
    differential_abundance_summary = "differential_abundance_summary.tsv"
  )
}

artifact_file <- function(cfg, key, must_exist = FALSE) {
  filename <- cfg$artifacts$filenames[[key]] %||% default_artifact_filenames()[[key]] %||% paste0(key, ".rds")
  path <- file.path(cfg$artifacts$path_abs, filename)

  if (isTRUE(must_exist) && !file.exists(path)) {
    return(NULL)
  }

  normalizePath(path, winslash = "/", mustWork = FALSE)
}

save_rds_artifact <- function(cfg, key, object) {
  path <- artifact_file(cfg, key)
  ensure_dir_path(dirname(path))
  saveRDS(object, path)
  path
}

load_rds_artifact <- function(cfg, key) {
  path <- artifact_file(cfg, key, must_exist = TRUE)

  if (is.null(path)) {
    return(NULL)
  }

  readRDS(path)
}

run_or_load_named_artifact <- function(cfg, key, expr, force = FALSE) {
  artifact_path <- artifact_file(cfg, key)
  scientific_keys <- c(
    "mw_calibration_protein_profiles", "pep_traces_raw_import_only", "calibration", "pep_traces_raw", "traces_integrated_iso_pos",
    "traces_integrated_start_end", "pep_traces_representative_peps",
    "pep_traces_cons_ids", "pep_traces_cons_ids_multi_pep", "pep_traces_filtered",
    "traces_scored", "traces_location", "peptide_traces",
    "traces_list_pep_clusters", "traces_sum_pep_clusters", "protein_features",
    "proteoform_features", "filtered_proteoform_features", "proteoform_traces",
    "protein_traces", "protein_traces_independent", "condition_feature_calls", "differential_feature_vals",
    "differential_feature_vals_filled", "differential_peptide_tests"
  )

  config_path <- paste0(artifact_path, ".config.rds")

  scientific_config <- cfg[intersect(names(cfg), c(
    "proteoform", "proteoform_calling", "proteoform_entity_filter",
    "proteoform_evidence_qc", "feature_finding", "feature_resolution",
    "feature_scoring", "protein_quantification", "protein_level_quantification",
    "condition_feature_calling", "differential_abundance", "mw_calibration",
    "representative_peptide_selection", "ptm_policy", "ptm_annotation"
  ))]

  scientific_config$adapter_version <- 2L

  if (key %in% scientific_keys && !is.null(cfg$main_dir)) {
    support_dir <- file.path(cfg$main_dir, "support_scripts")
    science_sources <- list.files(
      file.path(support_dir, c("science", "pipeline/stages")),
      pattern = "[.]R$",
      full.names = TRUE,
      recursive = TRUE
    )
    # Independently executed cleavage migration reads these conventional outputs.
    # Its code and settings have their own receipt and cannot change the caller.
    cleavage_only <- c("cleavage_migration.R", "cleavage_inventory.R", "cleavage_identification.R", "cleavage_amounts.R",
      "semispecific_peaks.R", "semispecific_network.R", "semispecific_reference_profiles.R",
      "cleavage_feature_evidence.R", "cleavage_evidence_tables.R")
    science_sources <- science_sources[!basename(science_sources) %in% cleavage_only]
    scientific_config$source_md5 <- unname(tools::md5sum(science_sources))
  }

  calibration_path <- cfg$paths$calibration_table %||% character()

  scientific_config$calibration_md5 <- tools::md5sum(calibration_path)

  config_matches <- !key %in% scientific_keys || (
    file.exists(config_path) &&
    identical(readRDS(config_path), scientific_config)
  )

  use_cached_artifact <-
    isTRUE(cfg$cache$enabled) &&
    !isTRUE(force) &&
    !isTRUE(cfg$cache$force_recompute) &&
    file.exists(artifact_path) &&
    config_matches

  if (isTRUE(use_cached_artifact)) {
    log_msg("Using cached artifact:", key, "from", artifact_path)
    return(readRDS(artifact_path))
  }

  object <- eval.parent(substitute(expr))
  if (key %in% scientific_keys && file.exists(config_path)) unlink(config_path)

  saveRDS(object, artifact_path)
  if (key %in% scientific_keys) saveRDS(scientific_config, config_path)

  log_msg("Saved artifact:", key, "to", artifact_path)
  object
}

apply_entity_mode <- function(cfg) {
  enabled <- cfg$proteoform_calling$enabled %||% TRUE

  if (!is.logical(enabled) || length(enabled) != 1L || is.na(enabled)) {
    stop("proteoform_calling.enabled must be true or false.")
  }
  if (enabled) return(cfg)

  cfg$data_viewer$entity_level <- "protein"

  cfg$interaction_scoring$entity_level <- "protein"

  cfg$interaction_scoring$traces_artifact <- "protein_traces"

  cfg$interaction_scoring$network_proteoform_entity_filter$enabled <- FALSE

  cfg$differential_abundance$summary_level <- "protein"

  cfg$viewer$metadata$proteoform$maintitle <- "CCprofiler protein-level complexome export"

  cfg$viewer$metadata$proteoform$comments <- "Protein-level profiles from a run with proteoform calling disabled."

  cfg
}

load_pipeline_config <- function(config_path, template_path = NULL) {
  if (!file.exists(config_path)) {
    stop("Config file not found: ", config_path)
  }

  main_dir <- guess_standard_pipeline_main_dir()
  config_path <- normalizePath(config_path, winslash = "/", mustWork = TRUE)
  config_dir <- dirname(config_path)
  template_path <- template_path %||% file.path(main_dir, "config", "pipeline_config_template.yaml")
  template_cfg <- if (file.exists(template_path)) yaml::read_yaml(template_path) else list()
  user_cfg <- yaml::read_yaml(config_path)
  extends_path <- user_cfg$extends %||% NULL
  if (!is.null(extends_path) && nzchar(as.character(extends_path))) {
    extends_path <- resolve_path_value(as.character(extends_path), config_dir)
    if (!file.exists(extends_path)) {
      stop('Extended config file not found: ', extends_path)
    }
    base_cfg <- yaml::read_yaml(extends_path)
    # An old recipe may already extend the shipped template.
    if (identical(normalizePath(extends_path), normalizePath(template_path, mustWork = FALSE))) {
      base_cfg$ptm_policy$biological_unimod_ids <- NULL
    }
    user_cfg$extends <- NULL
    user_cfg <- merge_recursive(base_cfg, user_cfg)
  }
  cfg <- merge_recursive(template_cfg, user_cfg)
  cfg$ptm_policy$biological_unimod_ids <- user_cfg$ptm_policy$biological_unimod_ids
  peptide_ptm_policy(cfg)

  root_value <- cfg$root_dir %||% "."
  cfg$root_dir <- resolve_path_value(root_value, config_dir)
  cfg$config_path <- config_path
  cfg$config_dir <- config_dir
  cfg$main_dir <- main_dir

  if (!is.null(cfg$paths)) {
    cfg$paths <- lapply(cfg$paths, function(path_value) resolve_path_value(path_value, cfg$root_dir))
  } else {
    cfg$paths <- list()
  }

  if (!is.null(cfg$input$files)) {
    cfg$input$files <- lapply(cfg$input$files, function(path_value) resolve_path_value(path_value, cfg$root_dir))
  }

  cfg$output_dir <- cfg$paths$output_dir %||% resolve_path_value("data/output", cfg$root_dir)
  cfg$reports_dir <- cfg$paths$reports_dir %||% resolve_path_value("reports", cfg$root_dir)
  cfg$prepared_dir <- cfg$paths$prepared_dir %||% file.path(cfg$output_dir, "prepared_inputs")
  cfg$cache$dir <- cfg$cache$dir %||% "cache_rds"
  cfg$cache$path_abs <- resolve_path_value(cfg$cache$dir, cfg$root_dir)
  cfg$cache$force <- isTRUE(cfg$cache$force %||% FALSE)
  cfg$artifacts$filenames <- merge_recursive(default_artifact_filenames(), cfg$artifacts$filenames %||% list())
  cfg$artifacts$dir <- cfg$artifacts$dir %||% file.path(cfg$output_dir, "rds")
  cfg$artifacts$path_abs <- resolve_path_value(cfg$artifacts$dir, cfg$root_dir)
  cfg$artifacts$overrides <- cfg$artifacts$overrides %||% list()

  if (!is.null(cfg$output_contracts$reference_pcp)) {
    cfg$output_contracts$reference_pcp <- resolve_path_value(cfg$output_contracts$reference_pcp, cfg$root_dir)
  }
  if (!is.null(cfg$output_contracts$prepared_artifacts)) {
    cfg$output_contracts$prepared_artifacts <- lapply(
      cfg$output_contracts$prepared_artifacts,
      function(path_value) resolve_path_value(path_value, cfg$root_dir)
    )
  }

  ensure_dir_path(cfg$output_dir)
  ensure_dir_path(cfg$reports_dir)
  ensure_dir_path(cfg$prepared_dir)
  ensure_dir_path(cfg$cache$path_abs)
  ensure_dir_path(cfg$artifacts$path_abs)

  set.seed(cfg$runtime$seed %||% 1)
  apply_entity_mode(cfg)
}

write_parameter_report <- function(cfg) {
  stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  parameter_yaml <- file.path(cfg$reports_dir, paste0("parameter_report_", stamp, ".yaml"))
  session_txt <- file.path(cfg$reports_dir, paste0("session_info_", stamp, ".txt"))
  yaml::write_yaml(cfg, parameter_yaml)
  writeLines(capture.output(sessionInfo()), session_txt)
  invisible(list(parameter_report = parameter_yaml, session_info = session_txt))
}

run_step <- function(step_name, expr) {
  start_time <- Sys.time()
  log_msg("START", step_name)
  out <- tryCatch(
    force(expr),
    error = function(err) {
      log_msg(step_name, conditionMessage(err), level = "ERROR")
      stop(err)
    }
  )
  duration_seconds <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 2)
  log_msg("DONE", step_name, paste0("in ", duration_seconds, " sec"))
  out
}

parse_cli_args <- function(args) {
  out <- list(
    config = NULL,
    stages = NULL,
    force = FALSE,
    write_report = FALSE,
    list_stages = FALSE,
    all = FALSE
  )

  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    if (startsWith(arg, "--config=")) {
      out$config <- sub("^--config=", "", arg)
    } else if (arg == "--config" && i < length(args)) {
      i <- i + 1L
      out$config <- args[[i]]
    } else if (startsWith(arg, "--stages=")) {
      value <- sub("^--stages=", "", arg)
      out$stages <- strsplit(value, ",", fixed = TRUE)[[1]]
    } else if (arg == "--stages" && i < length(args)) {
      i <- i + 1L
      out$stages <- strsplit(args[[i]], ",", fixed = TRUE)[[1]]
    } else if (startsWith(arg, "--stage=")) {
      value <- sub("^--stage=", "", arg)
      out$stages <- strsplit(value, ",", fixed = TRUE)[[1]]
    } else if (arg == "--stage" && i < length(args)) {
      i <- i + 1L
      out$stages <- strsplit(args[[i]], ",", fixed = TRUE)[[1]]
    } else if (arg == "--force") {
      out$force <- TRUE
    } else if (arg == "--all") {
      out$all <- TRUE
      out$stages <- NULL
    } else if (arg == "--write-report") {
      out$write_report <- TRUE
    } else if (arg == "--list-stages") {
      out$list_stages <- TRUE
    }
    i <- i + 1L
  }

  out
}

# Experiment-design decision contract for the standardized complexome pipeline.
#
# This module does not implement a viewer. It classifies the analysis, enables
# the appropriate pipeline modules, and emits a stable handoff contract that
# viewer implementations and external workflow managers can consume.

analysis_focus_contract_version <- "complexome-analysis-focus-v0.2"

analysis_focus_default_config <- function() {
  list(
    mode = "auto",
    strict_minimum_inputs = TRUE,
    required_inputs = list(
      fasta_file = TRUE,
      protein_annotation = TRUE
    ),
    calibration = list(
      mode = "auto"
    ),
    quantitative = list(
      min_conditions = 2L,
      min_replicates_per_condition = 2L,
      enable_ccprofiler_differential = TRUE,
      enable_manhattan = TRUE
    ),
    stage_routing = list(
      enabled = TRUE
    ),
    write_contract = TRUE
  )
}

analysis_focus_cfg <- function(cfg) {
  defaults <- analysis_focus_default_config()
  user <- cfg$analysis_focus %||% list()
  if (exists("merge_recursive", mode = "function")) {
    merge_recursive(defaults, user)
  } else {
    utils::modifyList(defaults, user)
  }
}

analysis_focus_normalize_mode <- function(value) {
  mode <- tolower(trimws(as.character(value %||% "auto")[[1L]]))
  aliases <- c(
    auto = "auto",
    quant = "quantitative",
    quantitative = "quantitative",
    differential = "quantitative",
    network = "network",
    ppi = "network",
    interaction = "network"
  )
  if (!mode %in% names(aliases)) {
    stop("analysis_focus.mode must be one of: auto, quantitative, network.")
  }
  unname(aliases[[mode]])
}

analysis_focus_prepare_mode <- function(cfg) {
  raw_mode <- tolower(as.character(cfg$input$mode %||% "diann_report_parquet")[[1L]])
  if (raw_mode %in% c("fragpipe", "fragpipe_psm", "fragpipe-psm", "psm_tsv", "psm-tsv")) {
    return("fragpipe_psm")
  }
  if (raw_mode %in% c("existing_pcp", "pcp", "prepared_pcp")) {
    return("existing_pcp")
  }
  if (raw_mode %in% c("diann_tsv", "diann-report-tsv", "diann_report_tsv")) {
    return("diann_report_tsv")
  }
  if (raw_mode %in% c("diann", "diann_parquet", "diann-parquet", "diann_report_parquet", "diann-report-parquet")) {
    return("diann_report_parquet")
  }
  raw_mode
}

analysis_focus_path <- function(cfg, key) {
  value <- switch(
    key,
    search_output = {
      mode <- analysis_focus_prepare_mode(cfg)
      if (identical(mode, "fragpipe_psm")) {
        cfg$paths$fragpipe_psm_tsv %||% cfg$input$files$fragpipe_psm
      } else if (identical(mode, "existing_pcp")) {
        cfg$paths$existing_pcp %||% cfg$input$files$existing_pcp
      } else if (identical(mode, "diann_report_tsv")) {
        cfg$paths$diann_report_tsv %||% cfg$input$files$diann_report
      } else {
        cfg$paths$diann_report_parquet %||% cfg$input$files$diann_report
      }
    },
    fraction_annotation = cfg$paths$fraction_annotation,
    fasta_file = cfg$paths$fasta_file %||% cfg$input$files$fasta,
    protein_annotation = cfg$paths$protein_annotation,
    calibration_table = cfg$paths$calibration_table %||% cfg$mw_calibration$calibration_table,
    NULL
  )
  if (is.null(value) || length(value) < 1L || is.na(value[[1L]]) || !nzchar(as.character(value[[1L]]))) {
    return(NULL)
  }
  as.character(value[[1L]])
}

analysis_focus_input_status <- function(cfg) {
  params <- analysis_focus_cfg(cfg)
  strict <- isTRUE(params$strict_minimum_inputs %||% TRUE)
  required <- c(
    search_output = TRUE,
    fraction_annotation = TRUE,
    fasta_file = strict && isTRUE(params$required_inputs$fasta_file %||% TRUE),
    protein_annotation = strict && isTRUE(params$required_inputs$protein_annotation %||% TRUE)
  )
  data.table::rbindlist(lapply(names(required), function(key) {
    path <- analysis_focus_path(cfg, key)
    data.table::data.table(
      input_key = key,
      path = as.character(path %||% ""),
      required = isTRUE(required[[key]]),
      exists = !is.null(path) && file.exists(path)
    )
  }))
}

analysis_focus_design_summary <- function(cfg) {
  path <- analysis_focus_path(cfg, "fraction_annotation")
  empty_conditions <- data.table::data.table(
    condition = character(),
    n_samples = integer(),
    n_replicates = integer(),
    samples = character()
  )
  if (is.null(path) || !file.exists(path)) {
    return(list(
      valid = FALSE,
      issues = "Fraction annotation is unavailable.",
      mapping = data.table::data.table(),
      conditions = empty_conditions,
      n_conditions = 0L,
      min_replicates_per_condition = 0L,
      max_replicates_per_condition = 0L
    ))
  }

  annotation <- data.table::fread(path)
  condition_col <- c("condition", "Condition")[c("condition", "Condition") %in% names(annotation)][1L]
  replicate_col <- c("replicate", "bio_replicate", "Replicate")[c("replicate", "bio_replicate", "Replicate") %in% names(annotation)][1L]
  sample_col <- c("sample", "sample_name", "Sample_name")[c("sample", "sample_name", "Sample_name") %in% names(annotation)][1L]
  issues <- character()
  if (is.na(condition_col)) issues <- c(issues, "Fraction annotation is missing `condition`.")
  if (is.na(replicate_col)) issues <- c(issues, "Fraction annotation is missing `replicate` or `bio_replicate`.")
  if (length(issues)) {
    return(list(
      valid = FALSE,
      issues = issues,
      mapping = data.table::data.table(),
      conditions = empty_conditions,
      n_conditions = 0L,
      min_replicates_per_condition = 0L,
      max_replicates_per_condition = 0L
    ))
  }

  mapping <- unique(annotation[, .(
    condition = trimws(as.character(get(condition_col))),
    replicate = trimws(as.character(get(replicate_col))),
    sample = if (!is.na(sample_col)) trimws(as.character(get(sample_col))) else paste0(
      trimws(as.character(get(condition_col))),
      trimws(as.character(get(replicate_col)))
    )
  )])
  if (any(!nzchar(mapping$condition))) issues <- c(issues, "Condition contains empty values.")
  if (any(!nzchar(mapping$replicate))) issues <- c(issues, "Replicate contains empty values.")
  if (any(!nzchar(mapping$sample))) issues <- c(issues, "Sample contains empty values.")
  ambiguous_samples <- mapping[, .N, by = sample][N > 1L, sample]
  if (length(ambiguous_samples)) {
    issues <- c(issues, paste0("Samples map to multiple condition/replicate combinations: ", paste(ambiguous_samples, collapse = ", ")))
  }

  conditions <- mapping[, .(
    n_samples = data.table::uniqueN(sample),
    n_replicates = data.table::uniqueN(replicate),
    samples = paste(sort(unique(sample)), collapse = ";")
  ), by = condition]
  data.table::setorder(conditions, condition)
  n_conditions <- nrow(conditions)
  min_replicates <- if (n_conditions) min(conditions$n_replicates) else 0L
  max_replicates <- if (n_conditions) max(conditions$n_replicates) else 0L

  list(
    valid = length(issues) < 1L && n_conditions > 0L,
    issues = issues,
    mapping = mapping,
    conditions = conditions,
    n_conditions = as.integer(n_conditions),
    min_replicates_per_condition = as.integer(min_replicates),
    max_replicates_per_condition = as.integer(max_replicates)
  )
}

analysis_focus_contrast <- function(cfg, design) {
  conditions <- as.character(design$conditions$condition)
  numerator <- cfg$differential_abundance$contrast_numerator %||% cfg$conditions$treatment %||% NULL
  denominator <- cfg$differential_abundance$contrast_denominator %||% cfg$conditions$control %||% NULL
  numerator <- if (is.null(numerator)) NULL else as.character(numerator[[1L]])
  denominator <- if (is.null(denominator)) NULL else as.character(denominator[[1L]])
  if (length(conditions) == 2L) {
    if (is.null(denominator) || !denominator %in% conditions) denominator <- conditions[[1L]]
    if (is.null(numerator) || !numerator %in% conditions || identical(numerator, denominator)) {
      numerator <- setdiff(conditions, denominator)[[1L]]
    }
  }
  valid <- length(conditions) < 2L || (
    !is.null(numerator) && !is.null(denominator) &&
      numerator %in% conditions && denominator %in% conditions &&
      !identical(numerator, denominator)
  )
  list(
    valid = valid,
    numerator = numerator,
    denominator = denominator,
    name = if (valid && !is.null(numerator) && !is.null(denominator)) paste0(numerator, "_vs_", denominator) else NULL
  )
}

analysis_focus_expected_outputs <- function(
    focus,
    first_pass = FALSE,
    interaction_enabled = TRUE,
    data_viewer_enabled = TRUE,
    require_peptide_map = FALSE) {
  common <- data.table::data.table(
    output_key = c(
      "analysis_focus_contract",
      "wide_profile_matrix",
      "fraction_peptide_evidence",
      "viewer_metadata",
      "data_viewer_manifest"
    ),
    required = TRUE,
    description = c(
      "Machine-readable analysis decision and handoff contract.",
      "Wide entity-by-fraction profile matrix.",
      "Compact peptide-identification evidence linked to exported profile points.",
      "Profile/viewer metadata JSON.",
      "Validated static-viewer manifest with presentation and capability declarations."
    )
  )
  if (!isTRUE(data_viewer_enabled)) {
    common <- common[output_key != "data_viewer_manifest"]
  }
  first_pass_handoff <- data.table::data.table(
    output_key = "fraction_axis",
    required = TRUE,
    description = "Standardized sample/fraction axis."
  )
  if (isTRUE(first_pass)) {
    common[, pass := "uncalibrated_first_pass"]
    first_pass_handoff[, pass := "uncalibrated_first_pass"]
    return(data.table::rbindlist(list(common, first_pass_handoff), use.names = TRUE))
  }
  network <- data.table::data.table(
    output_key = c(
      "interaction_feature_network_nodes",
      "interaction_feature_network_edges",
      "interaction_candidate_complexes",
      "interaction_scoring_summary"
    ),
    required = isTRUE(interaction_enabled),
    description = c(
      "Condition-qualified network nodes.",
      "Condition-qualified empirical interaction edges.",
      "Empirical candidate-complex groups.",
      "Network construction QC and row counts."
    ),
    pass = "calibrated_final"
  )
  if (identical(focus, "network")) {
    common[, pass := "calibrated_final"]
    network_viewer <- data.table::data.table()
    if (isTRUE(data_viewer_enabled) && isTRUE(require_peptide_map)) {
      network_viewer <- data.table::data.table(
        output_key = "peptide_map",
        required = TRUE,
        description = "Condition-union peptide coordinate map with source-condition provenance.",
        pass = "calibrated_final"
      )
    }
    return(data.table::rbindlist(list(common, network, network_viewer), use.names = TRUE, fill = TRUE))
  }
  quantitative <- data.table::data.table(
    output_key = c(
      "differential_results_long",
      "differential_abundance_summary",
      "manhattan_differential_summary",
      "manhattan_pairwise_distances"
    ),
    required = TRUE,
    description = c(
      "Unified CCprofiler and Manhattan contrast results.",
      "CCprofiler differential-abundance viewer summary.",
      "Manhattan profile-distance contrast summary.",
      "Manhattan within/between-condition pairwise evidence."
    ),
    pass = "calibrated_final"
  )
  common[, pass := "calibrated_final"]
  data.table::rbindlist(list(common, quantitative, network), use.names = TRUE)
}

analysis_focus_decision <- function(cfg) {
  params <- analysis_focus_cfg(cfg)
  requested_mode <- analysis_focus_normalize_mode(params$mode)
  input_status <- analysis_focus_input_status(cfg)
  design <- analysis_focus_design_summary(cfg)
  min_conditions <- as.integer(params$quantitative$min_conditions %||% 2L)
  min_replicates <- as.integer(params$quantitative$min_replicates_per_condition %||% 2L)
  quantitative_eligible <- isTRUE(design$valid) &&
    design$n_conditions >= min_conditions &&
    design$min_replicates_per_condition >= min_replicates

  focus <- if (identical(requested_mode, "auto")) {
    if (quantitative_eligible) "quantitative" else "network"
  } else {
    requested_mode
  }
  contrast <- analysis_focus_contrast(cfg, design)

  calibration_params <- params$calibration %||% list()
  calibration_mode <- tolower(as.character(calibration_params$mode %||% "auto")[[1L]])
  if (!calibration_mode %in% c("auto", "disabled", "required")) {
    stop("analysis_focus.calibration.mode must be auto, disabled, or required.")
  }
  calibration_path <- analysis_focus_path(cfg, "calibration_table")
  calibration_available <- !is.null(calibration_path) && file.exists(calibration_path)
  calibration_enabled <- if (identical(calibration_mode, "disabled")) FALSE else calibration_available
  has_exclusions <- length(cfg$manual_fraction_filtering$exclusions %||% list()) > 0L

  issues <- character()
  missing_inputs <- input_status[required == TRUE & exists == FALSE, input_key]
  if (length(missing_inputs)) {
    issues <- c(issues, paste0("Missing required input(s): ", paste(missing_inputs, collapse = ", ")))
  }
  if (!isTRUE(design$valid)) issues <- c(issues, design$issues)
  if (identical(requested_mode, "quantitative") && !quantitative_eligible) {
    issues <- c(
      issues,
      paste0(
        "Quantitative focus requires at least ", min_conditions,
        " conditions and ", min_replicates,
        " replicates per condition."
      )
    )
  }
  if (identical(focus, "quantitative") && design$n_conditions > 2L && !isTRUE(contrast$valid)) {
    issues <- c(issues, "A quantitative design with more than two conditions requires an explicit numerator and denominator.")
  }
  if (identical(calibration_mode, "required") && !calibration_available) {
    issues <- c(issues, "Calibration is required but the calibration table is unavailable.")
  }
  issues <- unique(issues[nzchar(issues)])
  runnable <- length(issues) < 1L

  modules <- list(
    ccprofiler_differential = identical(focus, "quantitative") &&
      isTRUE(params$quantitative$enable_ccprofiler_differential %||% TRUE),
    manhattan_differential = identical(focus, "quantitative") &&
      isTRUE(params$quantitative$enable_manhattan %||% TRUE),
    # Network focus is a routed analysis mode, so its defining network stage is
    # enabled even when a minimal template leaves the generic module disabled.
    empirical_network = identical(focus, "network") ||
      isTRUE(cfg$interaction_scoring$enabled %||% TRUE),
    condition_feature_calling = design$n_conditions > 1L,
    network_profile_scope = if (design$n_conditions > 1L) "condition_mean_profiles" else "experiment_mean_profile",
    network_multicondition_peptide_map = identical(focus, "network") && design$n_conditions > 1L
  )
  viewer_focus <- if (!calibration_enabled) "calibration" else focus
  reason <- if (identical(focus, "quantitative")) {
    paste0(
      "At least ", min_conditions, " conditions and ", min_replicates,
      " replicates per condition are present."
    )
  } else if (design$n_conditions > 1L) {
    "Replicate depth is insufficient for differential analysis; build empirical networks independently per condition."
  } else {
    "The experiment does not define a quantitative contrast; build an empirical interaction network."
  }

  list(
    contract_version = analysis_focus_contract_version,
    runnable = runnable,
    issues = issues,
    input_status = input_status,
    design = design,
    calibration = list(
      mode = calibration_mode,
      available = calibration_available,
      enabled = calibration_enabled,
      table = calibration_path,
      pass = if (calibration_enabled) "calibrated_final" else "uncalibrated_first_pass",
      has_exclusion_list = has_exclusions,
      apply_fraction_exclusions = calibration_enabled && has_exclusions
    ),
    analysis = list(
      requested_focus = requested_mode,
      focus = focus,
      quantitative_eligible = quantitative_eligible,
      reason = reason,
      contrast = contrast
    ),
    modules = modules,
    viewer = list(
      focus = viewer_focus,
      final_focus = focus,
      presentation_contract = paste0(viewer_focus, "-focus-v0.2"),
      require_peptide_map = isTRUE(modules$network_multicondition_peptide_map)
    ),
    expected_outputs = analysis_focus_expected_outputs(
      focus,
      first_pass = !calibration_enabled,
      interaction_enabled = isTRUE(modules$empirical_network),
      data_viewer_enabled = isTRUE(cfg$data_viewer$enabled %||% TRUE),
      require_peptide_map = isTRUE(modules$network_multicondition_peptide_map)
    )
  )
}

analysis_focus_apply_config <- function(cfg, decision = analysis_focus_decision(cfg)) {
  cfg$analysis_focus <- cfg$analysis_focus %||% list()
  cfg$analysis_focus$resolved_decision <- decision
  cfg$analysis_focus$resolved_focus <- decision$analysis$focus

  cfg$mw_calibration <- cfg$mw_calibration %||% list()
  cfg$mw_calibration$enabled <- isTRUE(decision$calibration$enabled)
  cfg$mw_calibration$require_calibration_table <- isTRUE(decision$calibration$enabled)
  if (!is.null(decision$calibration$table)) {
    cfg$mw_calibration$calibration_table <- decision$calibration$table
    cfg$paths$calibration_table <- decision$calibration$table
  }

  cfg$manual_fraction_filtering <- cfg$manual_fraction_filtering %||% list()
  cfg$manual_fraction_filtering$enabled <- isTRUE(decision$calibration$apply_fraction_exclusions)
  if (isTRUE(decision$calibration$apply_fraction_exclusions)) {
    cfg$manual_fraction_filtering$apply_manual_exclusions <- TRUE
  }

  quantitative <- identical(decision$analysis$focus, "quantitative")
  cfg$differential_abundance <- cfg$differential_abundance %||% list()
  cfg$differential_abundance$enabled <- quantitative && isTRUE(decision$modules$ccprofiler_differential)
  cfg$differential_abundance$contrast_numerator <- decision$analysis$contrast$numerator
  cfg$differential_abundance$contrast_denominator <- decision$analysis$contrast$denominator
  cfg$differential_abundance$manhattan <- cfg$differential_abundance$manhattan %||% list()
  cfg$differential_abundance$manhattan$enabled <- quantitative && isTRUE(decision$modules$manhattan_differential)
  cfg$differential_abundance$manhattan$contrast_numerator <- decision$analysis$contrast$numerator
  cfg$differential_abundance$manhattan$contrast_denominator <- decision$analysis$contrast$denominator

  cfg$condition_feature_calling <- cfg$condition_feature_calling %||% list()
  cfg$condition_feature_calling$enabled <- isTRUE(decision$modules$condition_feature_calling)
  cfg$interaction_scoring <- cfg$interaction_scoring %||% list()
  cfg$interaction_scoring$enabled <- isTRUE(decision$modules$empirical_network)
  cfg$interaction_scoring$profile_scope <- decision$modules$network_profile_scope

  cfg$viewer <- cfg$viewer %||% list()
  cfg$viewer$merge_differential_abundance <- quantitative
  cfg$data_viewer <- cfg$data_viewer %||% list()
  cfg$data_viewer$analysis_focus <- list(
    contract_version = decision$contract_version,
    focus = decision$viewer$focus,
    final_focus = decision$viewer$final_focus,
    presentation_contract = decision$viewer$presentation_contract,
    quantitative_contrast = decision$analysis$contrast,
    network_profile_scope = decision$modules$network_profile_scope,
    require_peptide_map = isTRUE(decision$viewer$require_peptide_map)
  )
  if (exists("apply_entity_mode", mode = "function")) cfg <- apply_entity_mode(cfg)
  cfg
}

analysis_focus_route_stages <- function(stages, decision, enabled = TRUE) {
  selected <- unique(as.character(stages))
  if (!isTRUE(enabled)) return(selected)
  viewer_only <- length(selected) > 0L && all(selected %in% c(
    "data_viewer", "minimal_viewer", "explorer_app"
  ))

  if ("contracts" %in% selected && !"analysis_decision" %in% selected) {
    selected <- append(selected, "analysis_decision", after = match("contracts", selected))
  }
  if (!identical(decision$analysis$focus, "quantitative")) {
    selected <- setdiff(selected, "differential_abundance")
  } else if (!viewer_only && isTRUE(decision$modules$ccprofiler_differential) && !"differential_abundance" %in% selected) {
    selected <- c(selected, "differential_abundance")
  }
  if (!viewer_only && isTRUE(decision$modules$empirical_network) && !"interaction_scoring" %in% selected) {
    selected <- c(selected, "interaction_scoring")
  }

  canonical <- c(
    "contracts", "analysis_decision", "annotation_qc", "prepare_data",
    "apply_fraction_exclusions", "cross_run_normalization", "trace_processing",
    "proteoform_calling", "differential_abundance", "interaction_scoring", "cleavage_migration",
    "terminal_exports", "data_viewer", "minimal_viewer", "explorer_app"
  )
  c(intersect(canonical, selected), setdiff(selected, canonical))
}

analysis_focus_write_contract <- function(cfg, decision = analysis_focus_decision(cfg)) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Package `jsonlite` is required for the analysis-focus contract.")
  }
  dir.create(cfg$reports_dir, recursive = TRUE, showWarnings = FALSE)
  paths <- list(
    json = file.path(cfg$reports_dir, "analysis_focus_contract.json"),
    inputs_tsv = file.path(cfg$reports_dir, "analysis_focus_inputs.tsv"),
    design_tsv = file.path(cfg$reports_dir, "analysis_focus_design.tsv"),
    outputs_tsv = file.path(cfg$reports_dir, "analysis_focus_expected_outputs.tsv")
  )
  serializable <- decision
  serializable$design$mapping <- NULL
  jsonlite::write_json(
    serializable,
    paths$json,
    pretty = TRUE,
    auto_unbox = TRUE,
    null = "null",
    na = "null",
    digits = NA
  )
  data.table::fwrite(decision$input_status, paths$inputs_tsv, sep = "\t")
  data.table::fwrite(decision$design$conditions, paths$design_tsv, sep = "\t")
  data.table::fwrite(decision$expected_outputs, paths$outputs_tsv, sep = "\t")
  paths
}

analysis_focus_stop_if_invalid <- function(decision) {
  if (!isTRUE(decision$runnable)) {
    stop(
      "Pipeline input/design contract is not runnable: ",
      paste(decision$issues, collapse = " | "),
      call. = FALSE
    )
  }
  invisible(decision)
}

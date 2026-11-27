# Calibration-aware first-pass support. This file is sourced after the core
# stage definitions so the wrappers below are the public stage functions.

mw_calibration_status <- function(cfg) {
  params <- cfg$mw_calibration %||% list()
  requested <- isTRUE(params$enabled %||% FALSE)
  table_path <- params$calibration_table %||% cfg$paths$calibration_table %||% NULL
  if (!is.null(table_path) && !grepl("^([A-Za-z]:|/)", as.character(table_path))) {
    table_path <- resolve_path_value(as.character(table_path), cfg$root_dir)
  }
  available <- requested && !is.null(table_path) && file.exists(table_path)
  if (requested && !available && isTRUE(params$require_calibration_table %||% FALSE)) {
    stop("MW calibration is enabled and require_calibration_table is true, but the calibration table is unavailable: ", table_path %||% "<not configured>")
  }
  list(
    enabled = requested,
    available = available,
    status = if (available) "available" else if (requested) "requested_but_unavailable" else "disabled",
    calibration_table = table_path,
    skip_mw_dependent_steps = isTRUE(params$skip_mw_dependent_steps_without_calibration %||% TRUE)
  )
}

mw_calibration_profile_paths <- function(cfg) {
  profile_name <- cfg$mw_calibration$profile_table %||% "mw_calibration_protein_fraction_profiles.tsv.gz"
  profile_file <- if (grepl("^([A-Za-z]:|/)", as.character(profile_name))) {
    normalizePath(profile_name, winslash = "/", mustWork = FALSE)
  } else {
    normalizePath(file.path(cfg$output_dir, profile_name), winslash = "/", mustWork = FALSE)
  }
  stem <- sub("\\.tsv(\\.gz)?$", "", profile_file, ignore.case = TRUE)
  list(
    profile_file = profile_file,
    metadata_file = paste0(stem, "_metadata.json"),
    fraction_axis_file = paste0(stem, "_fraction_axis.tsv"),
    peptide_evidence_file = paste0(stem, "_peptide_evidence.tsv.gz")
  )
}

build_uncalibrated_protein_profiles <- function(ccprofiler_input, annotation_dt) {
  input_dt <- data.table::copy(data.table::as.data.table(ccprofiler_input))
  annotation <- data.table::copy(data.table::as.data.table(annotation_dt))
  intensity_col <- c("Intensity", "intensity")[c("Intensity", "intensity") %in% names(input_dt)][1]
  if (is.na(intensity_col) || is.null(intensity_col)) stop("First-pass profile generation requires an Intensity column.")
  required <- c("filename", "protein_id", "peptide_id")
  missing <- setdiff(required, names(input_dt))
  if (length(missing)) stop("First-pass profile generation is missing: ", paste(missing, collapse = ", "))
  if (!"sample" %in% names(annotation)) annotation[, sample := paste0(condition, replicate)]
  annotation[is.na(sample) | !nzchar(as.character(sample)), sample := paste0(condition, replicate)]
  fraction_col <- if ("standardized_fraction_number" %in% names(annotation)) "standardized_fraction_number" else "fraction_number"
  axis <- unique(annotation[, .(
    filename,
    sample = as.character(sample),
    condition = as.character(condition),
    replicate = suppressWarnings(as.integer(replicate)),
    fraction_order = suppressWarnings(as.integer(get(fraction_col))),
    original_fraction = if ("raw_fraction_number" %in% names(annotation)) as.character(raw_fraction_number) else as.character(fraction_number)
  )])
  if (any(!is.finite(axis$fraction_order))) stop("First-pass profile generation requires finite fraction numbers.")
  data.table::setorder(axis, condition, replicate, fraction_order, filename)
  axis[, profile_column := paste0(sample, "|", fraction_order)]
  if (anyDuplicated(axis$profile_column)) stop("First-pass profile columns are not unique; inspect sample/fraction annotation.")
  values <- input_dt[, .(
    protein_id = as.character(protein_id),
    peptide_id = as.character(peptide_id),
    peptide_sequence = if ("Sequence" %in% names(input_dt)) as.character(Sequence) else as.character(peptide_id),
    intensity = suppressWarnings(as.numeric(get(intensity_col)))
  ), by = filename]
  values <- merge(values, axis[, .(filename, profile_column)], by = "filename", all.x = TRUE, sort = FALSE)
  values <- values[is.finite(intensity) & !is.na(profile_column)]
  protein_long <- values[, .(intensity = sum(intensity, na.rm = TRUE)), by = .(protein_id, profile_column)]
  profiles <- data.table::dcast(protein_long, protein_id ~ profile_column, value.var = "intensity", fill = 0)
  profile_columns <- axis$profile_column
  for (column in setdiff(profile_columns, names(profiles))) profiles[, (column) := 0]
  profiles[, `:=`(entity_id = protein_id, entity_type = "protein")]
  data.table::setcolorder(profiles, c("entity_id", "entity_type", "protein_id", profile_columns))
  evidence <- values[, .(
    profile_id = protein_id,
    profile_column,
    peptide_id,
    modified_sequence = peptide_id,
    peptide_sequence,
    intensity
  )]
  list(profiles = profiles, fraction_axis = axis[, .(profile_column, sample, condition, replicate, fraction_order, original_fraction)], peptide_evidence = evidence)
}

write_uncalibrated_profile_exports <- function(first_pass, cfg, calibration) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Package `jsonlite` is required to write first-pass viewer metadata.")
  paths <- mw_calibration_profile_paths(cfg)
  ensure_dir_path(dirname(paths$profile_file))
  data.table::fwrite(first_pass$profiles, paths$profile_file, sep = "\t")
  data.table::fwrite(first_pass$fraction_axis, paths$fraction_axis_file, sep = "\t")
  data.table::fwrite(first_pass$peptide_evidence, paths$peptide_evidence_file, sep = "\t")
  metadata <- list(
    MAINTITLE = paste0(cfg$project$name %||% cfg$project$id %||% "Complexome project", " — uncalibrated protein profiles"),
    File = basename(paths$profile_file),
    SPECIES = as.character(cfg$project$species %||% "not specified"),
    VERSION = as.character(cfg$project$version %||% cfg$version %||% "v0.1"),
    COMMENTS = "First-pass protein-wide profiles for MW-calibration anchor selection. MW-dependent proteoform processing was not run.",
    MW_CALIBRATION = calibration,
    N_PROTEINS = nrow(first_pass$profiles),
    N_PROFILE_COLUMNS = nrow(first_pass$fraction_axis)
  )
  jsonlite::write_json(metadata, paths$metadata_file, pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null")
  c(paths, list(metadata = metadata))
}

required_contract_paths_for_mode <- function(cfg) {
  mode <- get_prepare_input_mode(cfg)
  input_paths <- if (identical(mode, "fragpipe_psm")) {
    c("fraction_annotation", "fragpipe_psm_tsv")
  } else if (mode %in% c("diann_report_parquet", "diann_report_tsv")) {
    c("fraction_annotation", "diann_report_parquet")
  } else {
    c("fraction_annotation", "existing_pcp")
  }
  calibration <- mw_calibration_status(cfg)
  if (isTRUE(calibration$enabled)) c(input_paths, "calibration_table", "fasta_file") else input_paths
}

stage_trace_processing <- function(cfg, force = FALSE) {
  calibration <- mw_calibration_status(cfg)
  if (isTRUE(calibration$available)) {
    assert_calibrated_trace_input_shape(cfg, force = force)
    return(stage_trace_processing_calibrated(cfg, force = force))
  }
  require_pkgs("data.table")
  input_bundle <- resolve_ccprofiler_input_table(cfg, force = force)
  first_pass <- run_or_load_named_artifact(
    cfg,
    "mw_calibration_protein_profiles",
    build_uncalibrated_protein_profiles(input_bundle$input, input_bundle$annotation),
    force = force
  )
  paths <- write_uncalibrated_profile_exports(first_pass, cfg, calibration)
  summary <- data.table::data.table(
    table_name = "uncalibrated_protein_profiles",
    n_rows = nrow(first_pass$profiles),
    n_proteins = data.table::uniqueN(first_pass$profiles$protein_id),
    n_entities = nrow(first_pass$profiles),
    n_proteoforms = NA_integer_
  )
  report_file <- write_stage_table(cfg, "trace_processing_summary.tsv", summary)
  list(
    complete = FALSE,
    skipped_mw_dependent_steps = TRUE,
    input_source = input_bundle$source,
    mw_calibration = calibration,
    protein_profiles = first_pass$profiles,
    fraction_axis = first_pass$fraction_axis,
    peptide_evidence = first_pass$peptide_evidence,
    mw_profile_file = paths$profile_file,
    mw_metadata_file = paths$metadata_file,
    mw_fraction_axis_file = paths$fraction_axis_file,
    mw_peptide_evidence_file = paths$peptide_evidence_file,
    summary = summary,
    report_file = report_file
  )
}

stage_proteoform_calling <- function(cfg, force = FALSE) {
  trace_outputs <- stage_trace_processing(cfg, force = force)
  if (!isTRUE(trace_outputs$complete %||% TRUE)) {
    return(list(complete = FALSE, skipped = TRUE, reason = "MW calibration is unavailable; proteoform calling is deferred to the calibrated second pass.", trace_processing = trace_outputs))
  }
  stage_proteoform_calling_calibrated(cfg, force = force)
}

stage_terminal_exports <- function(cfg, force = FALSE) {
  trace_outputs <- stage_trace_processing(cfg, force = force)
  if (!isTRUE(trace_outputs$complete %||% TRUE)) {
    summary <- data.table::data.table(
      output_type = c("uncalibrated_protein_profile_tsv", "uncalibrated_profile_metadata_json", "uncalibrated_fraction_axis_tsv", "uncalibrated_peptide_evidence_tsv"),
      file = c(trace_outputs$mw_profile_file, trace_outputs$mw_metadata_file, trace_outputs$mw_fraction_axis_file, trace_outputs$mw_peptide_evidence_file)
    )
    report_file <- write_stage_table(cfg, "terminal_exports_summary.tsv", summary)
    return(list(complete = FALSE, viewer = list(protein = list(tsv = trace_outputs$mw_profile_file, json = trace_outputs$mw_metadata_file)), summary = summary, report_file = report_file, trace_processing = trace_outputs))
  }
  stage_terminal_exports_calibrated(cfg, force = force)
}

stage_data_viewer <- function(cfg, force = FALSE, targets = c("minimal", "quant", "extended")) {
  viewer_cfg <- data_viewer_compat_config(cfg)
  viewer_input <- viewer_cfg$data_viewer$input %||% list()
  configured_source <- viewer_input$profile_sources
  if (is.null(configured_source) || !length(configured_source)) {
    configured_source <- viewer_input$profile_tsvs
  }
  if (is.null(configured_source) || !length(configured_source)) {
    configured_source <- viewer_input$profile_tsv
  }
  has_explicit_viewer_source <- !is.null(configured_source) && length(configured_source)
  calibration <- mw_calibration_status(cfg)
  if (!has_explicit_viewer_source && !isTRUE(calibration$available)) {
    trace_outputs <- stage_trace_processing(cfg, force = force)
    if (!isTRUE(trace_outputs$complete %||% TRUE)) {
      cfg <- viewer_cfg
      cfg$data_viewer$input$profile_tsv <- trace_outputs$mw_profile_file
      cfg$data_viewer$input$metadata_json <- trace_outputs$mw_metadata_file
      cfg$data_viewer$input$fraction_axis_tsv <- trace_outputs$mw_fraction_axis_file
      cfg$data_viewer$input$fraction_peptide_evidence_tsv <- trace_outputs$mw_peptide_evidence_file
    }
  }
  stage_data_viewer_calibrated(cfg, force = force, targets = targets)
}

stage_differential_abundance <- function(cfg, force = FALSE) {
  if (!isTRUE((cfg$differential_abundance %||% list())$enabled %||% FALSE)) return(stage_differential_abundance_calibrated(cfg, force = force))
  trace_outputs <- stage_trace_processing(cfg, force = force)
  if (!isTRUE(trace_outputs$complete %||% TRUE)) return(list(enabled = FALSE, skipped = TRUE, reason = "Differential abundance is deferred to the calibrated second pass."))
  stage_differential_abundance_calibrated(cfg, force = force)
}

stage_interaction_scoring <- function(cfg, force = FALSE) {
  if (!isTRUE((cfg$interaction_scoring %||% list())$enabled %||% FALSE)) return(stage_interaction_scoring_calibrated(cfg, force = force))
  trace_outputs <- stage_trace_processing(cfg, force = force)
  if (!isTRUE(trace_outputs$complete %||% TRUE)) return(list(enabled = FALSE, skipped = TRUE, reason = "Interaction scoring is deferred to the calibrated second pass."))
  stage_interaction_scoring_calibrated(cfg, force = force)
}
# CCprofiler's residual-intensity diagnostics use a fixed LOESS span of 0.15.
# Very short fraction series (for example a deliberately small benchmark after
# a manual exclusion) cannot support that model. Retain all ordinary fraction
# annotations and mark only unavailable residual diagnostics as missing.
update_traces_fraction_safe <- function(traces) {
  update_one <- function(one_trace) {
    tryCatch(
      CCprofiler::updateTraces(one_trace),
      error = function(err) {
        if (!grepl("span is too small", conditionMessage(err), fixed = TRUE)) stop(err)
        get_ccprofiler <- function(name) getFromNamespace(name, "CCprofiler")
        out <- get_ccprofiler("annotateFractionMissingValues")(one_trace)
        out <- get_ccprofiler("annotateFractionIdCounts")(out)
        out <- get_ccprofiler("annotateFractionIntensity")(out)
        n_fractions <- nrow(out$fraction_annotation)
        out$fraction_annotation$loessResiduals <- rep(NA_real_, n_fractions)
        out$fraction_annotation$loessResidualsIdCounts <- rep(NA_real_, n_fractions)
        get_ccprofiler(".tracesTest")(out)
        out
      }
    )
  }

  if (inherits(traces, "tracesList")) {
    out <- lapply(traces, update_one)
    names(out) <- names(traces)
    class(out) <- class(traces)
    return(out)
  }
  update_one(traces)
}

impute_missing_values_safe <- function(traces, method = "spline") {
  impute_one <- function(one_trace) {
    if (!any(is.na(CCprofiler::getIntensityMatrix(one_trace)))) return(one_trace)
    CCprofiler::imputeMissingVals(one_trace, method = method)
  }

  if (inherits(traces, "tracesList")) {
    out <- lapply(traces, impute_one)
    names(out) <- names(traces)
    class(out) <- class(traces)
    return(out)
  }
  impute_one(traces)
}
assert_calibrated_trace_input_shape <- function(cfg, force = FALSE) {
  params <- cfg$mw_calibration %||% list()
  minimum <- suppressWarnings(as.integer(params$min_fractions_for_final_processing %||% 7L))
  if (!is.finite(minimum) || minimum < 3L) minimum <- 7L

  input_bundle <- resolve_ccprofiler_input_table(cfg, force = force)
  annotation <- data.table::as.data.table(input_bundle$annotation)
  if (!all(c("sample", "fraction_number") %in% names(annotation))) {
    stop("Calibrated trace processing requires sample and fraction_number annotations.")
  }
  axes <- annotation[, .(fractions = list(sort(unique(as.integer(fraction_number))))), by = sample]
  too_short <- axes[lengths(fractions) < minimum, as.character(sample)]
  if (length(too_short)) stop("Calibrated trace processing requires at least ", minimum, " retained fractions per sample; too short: ", paste(too_short, collapse = ", "), ". Use the first-pass viewer or revise the exclusion list.")
  native_conditions <- isTRUE(cfg$condition_feature_calling$enabled) &&
    !isTRUE(cfg$differential_abundance$enabled)

  groups <- if (native_conditions) split(annotation$sample, annotation$condition) else list(annotation$sample)

  for (samples in groups) {
    selected_axes <- axes[sample %in% samples]

    reference_axis <- selected_axes$fractions[[1L]]

    unaligned <- selected_axes[!vapply(fractions, identical, logical(1), reference_axis), as.character(sample)]

    if (length(unaligned)) stop("Calibrated trace processing requires identical standardized fraction axes within an aggregation group; unaligned: ", paste(unaligned, collapse = ", "), ". Align exclusions before the second pass.")
  }
  invisible(TRUE)
}

integrate_replicates_safe <- function(traces, design_matrix, integrate_within, repPepCorr_cutoff) {
  design <- data.table::as.data.table(design_matrix)

  groups <- unique(as.character(design[[integrate_within]]))

  out <- lapply(groups, function(group) {
    samples <- design[get(integrate_within) == group, Sample_name]

    selected <- traces[samples]

    class(selected) <- "tracesList"

    assert_matching_native_axes(selected)

    if (length(selected) == 1L) return(data.table::copy(selected[[1L]]))

    tryCatch(
      {
        integrated <- CCprofiler::integrateReplicates(
          selected,
          design_matrix = design[Sample_name %in% samples],
          integrate_within = integrate_within,
          repPepCorr_cutoff = repPepCorr_cutoff
        )

        # CCprofiler returns a named list even for this single condition.
        integrated[[group]]
      },
      error = function(err) {
        if (!grepl("columns listed in `by` are missing from y: [id]", conditionMessage(err), fixed = TRUE)) stop(err)
        log_msg("CCprofiler replicate-correlation aggregation is unavailable; integrating replicates by condition without RepPepCorr filtering.", level = "WARN")
        CCprofiler::integrateTraceIntensities(
          selected,
          aggr_fun = "mean"
        )
      }
    )
  })

  names(out) <- groups

  if (length(out) == 1L) return(out[[1L]])

  class(out) <- "tracesList"

  out
}
calculate_proteoform_score_safe <- function(traces) {
  scorer <- CCprofiler::calculateProteoformScore

  implementation <- deparse(body(scorer))

  assignment <- grep("res <- sapply(", implementation, fixed = TRUE)

  if (length(assignment) == 1L) {
    # sapply simplifies homogeneous results to a matrix and loses protein keys.
    # Keep the package's statistic and proteome-wide BH correction verbatim.
    implementation[[assignment]] <- sub(
      "res <- sapply(",
      "res <- lapply(",
      implementation[[assignment]],
      fixed = TRUE
    )

    insertion <- grep("traces$trace_annotation$proteoform_score <-", implementation, fixed = TRUE)[[1L]]

    implementation <- append(
      implementation,
      "names(res) <- names(traces$geneCorrMatrices)",
      after = insertion - 1L
    )

    body(scorer) <- parse(text = implementation)[[1L]]
  }

  scorer(traces)
}

prepared_contract_version <- function() {
  "prepared-data-v0.2"
}

standardized_search_required_columns <- function() {
  c(
    "source_engine", "source_file", "raw_file", "run_name", "lane", "condition", "replicate",
    "raw_fraction_id", "standardized_fraction_id", "fraction_order", "protein_id",
    "protein_accession", "gene_name", "peptide_sequence", "modified_sequence",
    "peptide_id", "peptide_feature_id", "charge", "intensity", "q_value",
    "posterior_error_probability", "confidence"
  )
}

trace_annotation_required_columns <- function() {
  c(
    "trace_id", "peptide_feature_id", "peptide_id", "protein_id", "protein_accession",
    "gene_name", "peptide_sequence", "modified_sequence",
    terminer_annotation_columns()
  )
}

get_input_file_config <- function(cfg, key) {
  cfg$input$files[[key]] %||% cfg$paths[[key]] %||% NULL
}

read_diann_report_table <- function(cfg, mode, annotation_dt = NULL) {
  path <- get_input_file_config(cfg, "diann_report") %||% cfg$paths$diann_report_parquet
  if (is.null(path) || !file.exists(path)) {
    stop("DIA-NN report file not found: ", path)
  }

  if (identical(mode, "diann_report_parquet")) {
    if (!requireNamespace("arrow", quietly = TRUE)) {
      stop("Package `arrow` is required to read DIA-NN report.parquet input.")
    }
    if (!requireNamespace('dplyr', quietly = TRUE)) {
      stop('Package dplyr is required for condition-filtered DIA-NN parquet import.')
    }
    dataset <- arrow::open_dataset(path)
    available_cols <- dataset$schema$names
    selected_cols <- diann_report_selected_columns(cfg, available_cols)
    query <- dataset

    if (!is.null(annotation_dt) && nrow(data.table::as.data.table(annotation_dt)) > 0 && 'Run' %in% available_cols) {
      annotation_runs <- unique(as.character(data.table::as.data.table(annotation_dt)$filename))
      annotation_runs <- annotation_runs[!is.na(annotation_runs) & nzchar(annotation_runs)]
      if (length(annotation_runs) < 1) {
        stop('The fraction annotation has no non-empty filename values for DIA-NN import.')
      }
      query <- dplyr::filter(query, .data$Run %in% annotation_runs)
      log_msg('DIA-NN parquet import restricted to', length(annotation_runs), 'fraction-annotation runs before collection.')
    }

    if ('Decoy' %in% available_cols) {
      query <- dplyr::filter(query, .data$Decoy == 0L)
    }
    q_col <- cfg$conversion$q_value_column %||% 'Q.Value'
    q_max <- suppressWarnings(as.numeric(cfg$conversion$q_value_max %||% 0.05))
    if (q_col %in% available_cols && is.finite(q_max)) {
      query <- dplyr::filter(query, .data[[q_col]] <= q_max)
    }
    if ('Protein.Ids' %in% available_cols) {
      query <- dplyr::filter(query, !grepl(';', .data$Protein.Ids, fixed = TRUE))
    }

    query <- dplyr::select(query, tidyselect::all_of(selected_cols))
    return(data.table::as.data.table(dplyr::collect(query)))
  }

  available_cols <- names(data.table::fread(path, nrows = 0))
  selected_cols <- diann_report_selected_columns(cfg, available_cols)
  data.table::fread(path, select = selected_cols)
}

read_existing_pcp_table <- function(cfg) {
  path <- get_input_file_config(cfg, "existing_pcp") %||% cfg$paths$existing_pcp
  if (is.null(path) || !file.exists(path)) {
    stop("existing_pcp input file not found: ", path)
  }

  data.table::fread(path)
}

diann_report_selected_columns <- function(cfg, available_cols) {
  intensity_col <- cfg$conversion$intensity_column %||% "Precursor.Quantity"
  q_col <- cfg$conversion$q_value_column %||% "Q.Value"
  requested <- unique(c(
    "Run", "Modified.Sequence", "Stripped.Sequence", "Precursor.Charge",
    "Protein.Ids", intensity_col, q_col, cfg$conversion$pep_column %||% "PEP",
    "Decoy", "Genes", "Protein.Names", "Protein.Group"
  ))
  requested[requested %in% available_cols]
}

standardize_diann_report <- function(report_dt, cfg, mode, annotation_dt, verbose = TRUE) {
  intensity_col <- cfg$conversion$intensity_column %||% "Precursor.Quantity"
  q_col <- cfg$conversion$q_value_column %||% "Q.Value"
  required <- c("Run", "Modified.Sequence", "Stripped.Sequence", "Precursor.Charge", "Protein.Ids", intensity_col, q_col)
  missing_cols <- setdiff(required, names(report_dt))

  if (length(missing_cols) > 0) {
    stop("DIA-NN report missing required columns for scaffolded importer: ", paste(missing_cols, collapse = ", "))
  }

  dt <- data.table::copy(report_dt)
  dt[, source_engine := if (identical(mode, "diann_report_tsv")) "DIA-NN TSV" else "DIA-NN parquet"]
  dt[, source_file := normalizePath(get_input_file_config(cfg, "diann_report") %||% cfg$paths$diann_report_parquet, winslash = "/", mustWork = FALSE)]
  dt[, raw_file := as.character(Run)]
  dt[, run_name := normalize_run_name(Run, suffix = cfg$conversion$filename_suffix %||% "_converted")]
  dt[, protein_id := normalize_protein_id(vapply(strsplit(as.character(Protein.Ids), ";", fixed = TRUE), function(parts) parts[[1]], character(1)))]
  dt[, protein_id_original := as.character(Protein.Ids)]
  dt[, protein_accession := protein_id]
  dt[, gene_name := if ("Genes" %in% names(dt)) as.character(Genes) else NA_character_]
  dt[, peptide_sequence := as.character(Stripped.Sequence)]
  dt[, modified_sequence := as.character(Modified.Sequence)]
  dt[, peptide_id := modified_sequence]
  dt[, peptide_feature_id := paste(protein_id, peptide_id, sep = "|")]
  dt[, charge := suppressWarnings(as.integer(Precursor.Charge))]
  dt[, intensity := suppressWarnings(as.numeric(get(intensity_col)))]
  dt[, q_value := suppressWarnings(as.numeric(get(q_col)))]
  pep_col <- cfg$conversion$pep_column %||% "PEP"
  dt[, posterior_error_probability := if (pep_col %in% names(dt)) {
    suppressWarnings(as.numeric(get(pep_col)))
  } else NA_real_]
  dt[, confidence := NA_real_]

  if ("Decoy" %in% names(dt)) {
    dt <- dt[as.integer(Decoy) == 0L]
  }
  dt <- dt[!grepl(";", as.character(Protein.Ids), fixed = TRUE)]
  dt <- dt[!is.na(q_value) & is.finite(q_value) & q_value <= (cfg$conversion$q_value_max %||% 0.05)]
  dt <- dt[!is.na(intensity) & is.finite(intensity) & intensity >= 0]

  dt <- merge_fraction_annotation_into_search(dt, annotation_dt)

  if (isTRUE(verbose)) {
    log_msg("DIA-NN standardized search rows:", nrow(dt), "| peptide features:", data.table::uniqueN(dt$peptide_feature_id))
  }

  ensure_standardized_search_columns(dt)
}

standardize_fragpipe_psm <- function(psm_dt, cfg, annotation_dt, verbose = TRUE) {

  spectrum_col <- cfg$fragpipe$spectrum_column %||% "Spectrum"
  protein_id_col <- cfg$fragpipe$protein_id_column %||% "Protein ID"
  modified_peptide_col <- cfg$fragpipe$modified_peptide_column %||% "Modified Peptide"
  sequence_col <- cfg$fragpipe$sequence_column %||% "Peptide"
  intensity_col <- cfg$fragpipe$intensity_column %||% "Intensity"
  q_col <- cfg$fragpipe$q_value_column %||% "Qvalue"
  probability_col <- cfg$fragpipe$probability_column %||% "Probability"
  unique_col <- cfg$fragpipe$unique_column %||% "Is Unique"
  contaminant_col <- cfg$fragpipe$contaminant_column %||% "Is Contaminant"
  decoy_col <- cfg$fragpipe$decoy_column %||% "Is Decoy"

  required <- c(spectrum_col, protein_id_col, sequence_col, intensity_col)
  missing_cols <- setdiff(required, names(psm_dt))
  if (length(missing_cols) > 0) {
    stop("FragPipe PSM TSV missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  dt <- data.table::copy(psm_dt)
  protein_original <- as.character(dt[[protein_id_col]])
  sequence_vals <- as.character(dt[[sequence_col]])
  modified_vals <- if (modified_peptide_col %in% names(dt)) as.character(dt[[modified_peptide_col]]) else sequence_vals
  modified_vals[is.na(modified_vals) | !nzchar(modified_vals)] <- sequence_vals[is.na(modified_vals) | !nzchar(modified_vals)]

  dt[, source_engine := "FragPipe"]
  dt[, source_file := normalizePath(cfg$paths$fragpipe_psm_tsv, winslash = "/", mustWork = FALSE)]
  dt[, raw_file := as.character(get(spectrum_col))]
  dt[, run_name := normalize_fragpipe_filename(get(spectrum_col), cfg)]
  dt[, protein_id_original := protein_original]
  dt[, protein_id := normalize_protein_id(vapply(strsplit(protein_original, ";", fixed = TRUE), function(parts) parts[[1]], character(1)))]
  dt[, protein_accession := protein_id]
  dt[, gene_name := if ("Gene" %in% names(dt)) as.character(Gene) else NA_character_]
  dt[, peptide_sequence := sequence_vals]
  dt[, modified_sequence := modified_vals]
  dt[, peptide_id := modified_sequence]
  dt[, peptide_feature_id := paste(protein_id, peptide_id, sep = "|")]
  dt[, charge := if ("Charge" %in% names(dt)) suppressWarnings(as.integer(Charge)) else NA_integer_]
  dt[, intensity := suppressWarnings(as.numeric(get(intensity_col)))]
  dt[, q_value := if (q_col %in% names(dt)) suppressWarnings(as.numeric(get(q_col))) else NA_real_]
  pep_col <- cfg$fragpipe$pep_column %||% "Posterior Error Probability"
  dt[, posterior_error_probability := if (pep_col %in% names(dt)) {
    suppressWarnings(as.numeric(get(pep_col)))
  } else NA_real_]
  dt[, confidence := if (probability_col %in% names(dt)) suppressWarnings(as.numeric(get(probability_col))) else NA_real_]
  dt[, number_of_enzymatic_termini := if ("Number of Enzymatic Termini" %in% names(dt)) suppressWarnings(as.integer(`Number of Enzymatic Termini`)) else NA_integer_]
  dt[, assigned_modifications := if ("Assigned Modifications" %in% names(dt)) as.character(`Assigned Modifications`) else NA_character_]

  unique_peptides_before <- data.table::uniqueN(dt$peptide_id)

  if (isTRUE(cfg$fragpipe$use_unique_only %||% TRUE) && unique_col %in% names(dt)) {
    dt <- dt[coerce_flag_column(get(unique_col)) %in% TRUE]
  }
  if (isTRUE(cfg$fragpipe$drop_decoys %||% TRUE) && decoy_col %in% names(dt)) {
    dt <- dt[coerce_flag_column(get(decoy_col)) %in% FALSE]
  }
  if (isTRUE(cfg$fragpipe$drop_contaminants %||% TRUE) && contaminant_col %in% names(dt)) {
    dt <- dt[coerce_flag_column(get(contaminant_col)) %in% FALSE]
  }
  if (q_col %in% names(dt)) {
    dt <- dt[!is.na(q_value) & is.finite(q_value) & q_value <= (cfg$fragpipe$q_value_max %||% 0.01)]
  }
  if (probability_col %in% names(dt)) {
    dt <- dt[!is.na(confidence) & is.finite(confidence) & confidence >= (cfg$fragpipe$probability_min %||% 0.9)]
  }

  dt <- dt[
    !is.na(run_name) & nzchar(run_name) &
      !is.na(protein_id) & nzchar(protein_id) &
      !is.na(peptide_id) & nzchar(peptide_id) &
      !is.na(peptide_sequence) & nzchar(peptide_sequence) &
      !is.na(intensity) & is.finite(intensity) & intensity > 0
  ]

  if (!is.null(cfg$ptm_policy$biological_unimod_ids) || length(cfg$ptm_policy$pool_unimod_ids)) {
    # Some exports reuse the same Modified Peptide for distinct assigned chemistry.
    # Keep those PSMs distinguishable before the per-file intensity sum.
    assignments <- unique(dt[, .(protein_id, peptide_id, assigned_modifications)])
    assignments[, ambiguous := data.table::uniqueN(assigned_modifications, na.rm = FALSE) > 1L,
      by = .(protein_id, peptide_id)]
    disambiguated <- assignments[ambiguous & !is.na(assigned_modifications) & nzchar(assigned_modifications)]
    if (nrow(disambiguated)) {
      dt[disambiguated, on = .(protein_id, peptide_id, assigned_modifications),
        peptide_id := paste0(i.peptide_id, "{", i.assigned_modifications, "}")]
      dt[, peptide_feature_id := paste(protein_id, peptide_id, sep = "|")]
    }
  }

  dt <- dt[, .(
    source_engine = first(source_engine),
    source_file = first(source_file),
    raw_file = first(run_name),
    run_name = first(run_name),
    protein_accession = first(protein_accession),
    gene_name = {
      vals <- gene_name[!is.na(gene_name) & nzchar(gene_name)]
      if (length(vals) < 1) NA_character_ else vals[[1]]
    },
    peptide_sequence = first(peptide_sequence),
    modified_sequence = first(modified_sequence),
    peptide_feature_id = first(peptide_feature_id),
    charge = {
      vals <- charge[!is.na(charge)]
      if (length(vals) < 1) NA_integer_ else vals[[1]]
    },
    intensity = sum(intensity, na.rm = TRUE),
    q_value = {
      vals <- q_value[!is.na(q_value) & is.finite(q_value)]
      if (length(vals) < 1) NA_real_ else min(vals)
    },
    posterior_error_probability = {
      values <- posterior_error_probability[is.finite(posterior_error_probability)]
      if (length(values)) min(values) else NA_real_
    },
    confidence = {
      vals <- confidence[!is.na(confidence) & is.finite(confidence)]
      if (length(vals) < 1) NA_real_ else max(vals)
    },
    protein_id_original = first(protein_id_original),
    number_of_enzymatic_termini = {
      vals <- number_of_enzymatic_termini[!is.na(number_of_enzymatic_termini)]
      if (length(vals) < 1) NA_integer_ else vals[[1]]
    },
    assigned_modifications = {
      vals <- assigned_modifications[!is.na(assigned_modifications) & nzchar(assigned_modifications)]
      if (length(vals) < 1) NA_character_ else vals[[1]]
    }
  ), by = .(filename = run_name, protein_id, peptide_id)]

  dt <- merge_fraction_annotation_into_search(dt, annotation_dt, filename_col = "filename")

  if (isTRUE(verbose)) {
    log_msg(
      "FragPipe standardized search rows:", nrow(dt),
      "| unique modified peptides before filters =", unique_peptides_before,
      "| kept peptide features =", data.table::uniqueN(dt$peptide_feature_id)
    )
  }

  ensure_standardized_search_columns(dt)
}

standardize_existing_pcp <- function(pcp_dt, cfg, annotation_dt, verbose = TRUE) {
  pcp_cfg <- cfg$existing_pcp %||% list()
  protein_col <- pcp_cfg$protein_id_column %||% "protein_id"
  peptide_col <- pcp_cfg$peptide_id_column %||% "peptide_id"
  filename_col <- pcp_cfg$filename_column %||% "filename"
  intensity_col <- pcp_cfg$intensity_column %||% "intensity"
  sequence_col <- pcp_cfg$peptide_sequence_column %||% NULL
  if (!intensity_col %in% names(pcp_dt) && identical(intensity_col, "intensity") && "Intensity" %in% names(pcp_dt)) {
    intensity_col <- "Intensity"
  }

  required <- c(
    protein_id = protein_col,
    peptide_id = peptide_col,
    filename = filename_col,
    intensity = intensity_col
  )
  missing_cols <- required[!required %in% names(pcp_dt)]
  if (length(missing_cols) > 0) {
    stop(
      "existing_pcp input is missing required columns after applying column mapping: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  dt <- data.table::copy(pcp_dt)
  dt[, protein_id := as.character(get(protein_col))]
  dt[, protein_id_original := protein_id]
  dt[, peptide_id := as.character(get(peptide_col))]
  dt[, filename := as.character(get(filename_col))]
  dt[, intensity := suppressWarnings(as.numeric(get(intensity_col)))]
  dt[, source_engine := "existing_pcp"]
  dt[, source_file := normalizePath(get_input_file_config(cfg, "existing_pcp") %||% cfg$paths$existing_pcp, winslash = "/", mustWork = FALSE)]
  dt[, raw_file := as.character(filename)]
  dt[, run_name := as.character(filename)]
  dt[, protein_id := normalize_protein_id(protein_id)]
  dt[, protein_accession := protein_id]
  dt[, gene_name := NA_character_]
  dt[, peptide_sequence := if (!is.null(sequence_col) && sequence_col %in% names(dt)) as.character(get(sequence_col)) else strip_peptide_modifications(peptide_id)]
  dt[, modified_sequence := as.character(peptide_id)]
  dt[, peptide_feature_id := paste(protein_id, peptide_id, sep = "|")]
  dt[, charge := NA_integer_]
  # Existing-PCP confidence is metadata supplied by that table. Keep it
  # separate from the conventional q_value field used in the PCP contract.
  reported <- c(
    search_id_q_value = pcp_cfg$q_value_column %||% "q_value",
    search_id_pep = pcp_cfg$pep_column %||% "posterior_error_probability",
    search_id_confidence = pcp_cfg$confidence_column %||% "confidence"
  )
  for (name in names(reported)) {
    column <- reported[[name]]
    if (column %in% names(pcp_dt)) dt[, (name) := suppressWarnings(as.numeric(pcp_dt[[column]]))]
  }
  dt[, q_value := NA_real_]
  dt[, posterior_error_probability := NA_real_]
  dt[, confidence := NA_real_]
  dt <- merge_fraction_annotation_into_search(dt, annotation_dt, filename_col = "filename")

  if (isTRUE(verbose)) {
    log_msg("Existing PCP standardized search rows:", nrow(dt), "| peptide features:", data.table::uniqueN(dt$peptide_feature_id))
  }

  ensure_standardized_search_columns(dt)
}

merge_fraction_annotation_into_search <- function(search_dt, annotation_dt, filename_col = "run_name") {
  ann <- standardize_fraction_annotation_contract(annotation_dt)
  ann_keep <- ann[, .(
    filename,
    condition,
    replicate,
    sample,
    run_name_annotation = run_name,
    lane = if ("lane" %in% names(ann)) lane else NA_character_,
    raw_fraction_id,
    standardized_fraction_id,
    fraction_order = standardized_fraction_number
  )]

  dt <- data.table::copy(search_dt)
  if (identical(filename_col, "filename")) {
    dt[, filename := as.character(filename)]
  } else {
    dt[, filename := as.character(run_name)]
  }

  dt <- merge(dt, ann_keep, by = "filename", all.x = TRUE, all.y = FALSE, sort = FALSE)
  dt[, run_name := data.table::fcoalesce(as.character(run_name_annotation), as.character(run_name), as.character(filename))]
  dt[, run_name_annotation := NULL]
  dt[]
}

ensure_standardized_search_columns <- function(dt) {
  out <- data.table::copy(dt)
  required <- standardized_search_required_columns()
  for (col in setdiff(required, names(out))) {
    out[, (col) := NA]
  }
  safe_extra <- intersect(
    c(
      "filename",
      "sample",
      "protein_id_original",
      "number_of_enzymatic_termini",
      "assigned_modifications"
    ),
    names(out)
  )
  safe_extra <- c(safe_extra, grep("^search_", names(out), value = TRUE))
  keep_cols <- unique(c(required, safe_extra))
  out <- out[, ..keep_cols]
  data.table::setcolorder(out, c(required, setdiff(names(out), required)))
  out <- collapse_standardized_search_table(out)
  out[]
}

collapse_standardized_search_table <- function(dt) {
  key_cols <- intersect(c("filename", "protein_id", "peptide_id"), names(dt))
  if (length(key_cols) < 3) {
    return(dt)
  }

  if (anyDuplicated(dt[, ..key_cols]) == 0L) {
    return(dt)
  }

  first_value <- function(x, default = NA) {
    x <- x[!is.na(x)]
    if (is.character(x)) x <- x[nzchar(x)]
    if (length(x) < 1) return(default)
    x[[1]]
  }

  optional_defaults <- list(
    sample = NA_character_,
    protein_id_original = NA_character_,
    number_of_enzymatic_termini = NA_integer_,
    assigned_modifications = NA_character_
  )
  for (col in names(optional_defaults)) {
    if (!col %in% names(dt)) {
      dt[, (col) := optional_defaults[[col]]]
    }
  }

  out <- dt[, .(
    source_engine = first_value(source_engine, NA_character_),
    source_file = first_value(source_file, NA_character_),
    raw_file = first_value(raw_file, NA_character_),
    run_name = first_value(run_name, NA_character_),
    lane = first_value(lane, NA_character_),
    condition = first_value(condition, NA_character_),
    replicate = first_value(replicate, NA_integer_),
    raw_fraction_id = first_value(raw_fraction_id, NA_character_),
    standardized_fraction_id = first_value(standardized_fraction_id, NA_character_),
    fraction_order = first_value(fraction_order, NA_integer_),
    protein_accession = first_value(protein_accession, NA_character_),
    gene_name = first_value(gene_name, NA_character_),
    peptide_sequence = first_value(peptide_sequence, NA_character_),
    modified_sequence = first_value(modified_sequence, NA_character_),
    peptide_feature_id = first_value(peptide_feature_id, NA_character_),
    charge = first_value(charge, NA_integer_),
    posterior_error_probability = {
      vals <- posterior_error_probability[!is.na(posterior_error_probability) & is.finite(posterior_error_probability)]
      if (length(vals) < 1) NA_real_ else min(vals)
    },
    confidence = {
      vals <- confidence[!is.na(confidence) & is.finite(confidence)]
      if (length(vals) < 1) NA_real_ else max(vals)
    },
    sample = first_value(sample, NA_character_),
    protein_id_original = first_value(protein_id_original, NA_character_),
    number_of_enzymatic_termini = first_value(number_of_enzymatic_termini, NA_integer_),
    assigned_modifications = first_value(assigned_modifications, NA_character_),
    intensity = sum(intensity, na.rm = TRUE),
    q_value = {
      vals <- q_value[!is.na(q_value) & is.finite(q_value)]
      if (length(vals) < 1) NA_real_ else min(vals)
    }
  ), by = key_cols]

  for (column in intersect(c("search_id_q_value", "search_id_pep", "search_id_confidence"), names(dt))) {
    summary <- dt[is.finite(get(column)), .(value = if (column == "search_id_confidence") {
      max(get(column))
    } else min(get(column))), by = key_cols]
    out[summary, on = key_cols, (column) := i.value]
  }
  data.table::setcolorder(out, c(intersect(standardized_search_required_columns(), names(out)), setdiff(names(out), standardized_search_required_columns())))
  out[]
}

read_standardized_search_table <- function(cfg, annotation_dt, verbose = TRUE) {
  mode <- get_prepare_input_mode(cfg)

  if (identical(mode, "fragpipe_psm")) {
    return(standardize_fragpipe_psm(read_fragpipe_psm(cfg), cfg, annotation_dt, verbose = verbose))
  }

  if (mode %in% c("diann_report_parquet", "diann_report_tsv")) {
    return(standardize_diann_report(read_diann_report_table(cfg, mode, annotation_dt = annotation_dt), cfg, mode, annotation_dt, verbose = verbose))
  }

  if (identical(mode, "existing_pcp")) {
    return(standardize_existing_pcp(read_existing_pcp_table(cfg), cfg, annotation_dt, verbose = verbose))
  }

  stop("Unsupported input.mode: ", mode)
}

pcp_from_standardized_search <- function(standardized_dt) {
  dt <- data.table::copy(standardized_dt)
  if ("analysis_peptide_id" %in% names(dt)) dt[, peptide_id := analysis_peptide_id]
  dt <- dt[!is.na(intensity) & is.finite(intensity)]
  dt[, .(
    intensity = sum(intensity, na.rm = TRUE),
    Sequence = {
      vals <- peptide_sequence[!is.na(peptide_sequence) & nzchar(peptide_sequence)]
      if (length(vals) < 1) NA_character_ else vals[[1]]
    },
    q_value = {
      vals <- q_value[!is.na(q_value) & is.finite(q_value)]
      if (length(vals) < 1) NA_real_ else min(vals)
    }
  ), by = .(protein_id, peptide_id, filename)]
}

prepared_long_from_pcp <- function(pcp_dt) {
  pcp <- data.table::copy(pcp_dt)
  pcp[, .(
    filename,
    protein_id,
    peptide_id,
    Sequence,
    Intensity = intensity,
    q_value
  )]
}

trace_annotation_from_search <- function(annotated_search_dt, optional_trace_annotation = NULL) {
  dt <- data.table::copy(annotated_search_dt)
  base_cols <- intersect(
    c("peptide_feature_id", "peptide_id", "protein_id", "protein_accession", "gene_name", "peptide_sequence", "modified_sequence"),
    names(dt)
  )
  ann <- unique(dt[, ..base_cols], by = "peptide_feature_id")

  ann[, trace_id := peptide_feature_id]
  for (col in setdiff(trace_annotation_required_columns(), names(ann))) {
    ann[, (col) := NA]
  }

  if (!is.null(optional_trace_annotation) && nrow(optional_trace_annotation) > 0) {
    opt <- normalize_optional_trace_annotation(optional_trace_annotation)
    if ("peptide_feature_id" %in% names(opt)) {
      ann <- merge(
        ann,
        unique(opt, by = "peptide_feature_id"),
        by = "peptide_feature_id",
        all.x = TRUE,
        all.y = FALSE,
        sort = FALSE,
        suffixes = c("", "_source")
      )
    } else if (all(c("protein_id", "peptide_id") %in% names(opt))) {
      ann <- merge(
        ann,
        unique(opt, by = c("protein_id", "peptide_id")),
        by = c("protein_id", "peptide_id"),
        all.x = TRUE,
        all.y = FALSE,
        sort = FALSE,
        suffixes = c("", "_source")
      )
    } else if ("protein_id" %in% names(opt)) {
      ann <- merge(
        ann,
        unique(opt, by = "protein_id"),
        by = "protein_id",
        all.x = TRUE,
        all.y = FALSE,
        sort = FALSE,
        suffixes = c("", "_source")
      )
    }
  }

  data.table::setcolorder(ann, c(trace_annotation_required_columns(), setdiff(names(ann), trace_annotation_required_columns())))
  ann[]
}

normalize_optional_trace_annotation <- function(optional_trace_annotation) {
  opt <- data.table::copy(data.table::as.data.table(optional_trace_annotation))
  if (!"protein_id" %in% names(opt)) {
    if ("Entry" %in% names(opt)) {
      opt[, protein_id := Entry]
    } else if ("protein" %in% names(opt)) {
      opt[, protein_id := protein]
    }
  }
  if ("protein_id" %in% names(opt)) {
    opt[, protein_id := normalize_protein_id(protein_id)]
  }
  if (!"peptide_id" %in% names(opt)) {
    if ("nterm_modif_peptide" %in% names(opt)) {
      opt[, peptide_id := nterm_modif_peptide]
    }
  }
  if (!"peptide_feature_id" %in% names(opt) && all(c("protein_id", "peptide_id") %in% names(opt))) {
    opt[, peptide_feature_id := paste(protein_id, peptide_id, sep = "|")]
  }
  opt[]
}

prepare_data_bundle <- function(pcp_data,
                                trace_annotation,
                                fraction_annotation,
                                standardized_search_table,
                                config_used,
                                provenance,
                                cache_metadata = NULL) {
  list(
    pcp_data = pcp_data,
    trace_annotation = trace_annotation,
    fraction_annotation = fraction_annotation,
    standardized_search_table = standardized_search_table,
    config_used = config_used,
    provenance = provenance,
    contract_version = prepared_contract_version(),
    cache = cache_metadata
  )
}

compare_pcp_to_reference <- function(generated_pcp, reference_path) {
  if (is.null(reference_path) || !file.exists(reference_path)) {
    return(data.table::data.table(metric = "reference_pcp_available", generated = NA, reference = FALSE))
  }

  ref <- data.table::fread(reference_path)
  gen <- data.table::copy(generated_pcp)
  intensity_col <- if ("intensity" %in% names(ref)) "intensity" else if ("Intensity" %in% names(ref)) "Intensity" else NA_character_

  data.table::rbindlist(list(
    data.table::data.table(metric = "n_rows", generated = nrow(gen), reference = nrow(ref)),
    data.table::data.table(metric = "n_peptides", generated = data.table::uniqueN(gen$peptide_id), reference = data.table::uniqueN(ref$peptide_id)),
    data.table::data.table(metric = "n_fractions", generated = data.table::uniqueN(gen$filename), reference = data.table::uniqueN(ref$filename)),
    data.table::data.table(metric = "missing_expected_columns", generated = paste(setdiff(names(ref), names(gen)), collapse = ";"), reference = ""),
    data.table::data.table(metric = "extra_columns", generated = paste(setdiff(names(gen), names(ref)), collapse = ";"), reference = ""),
    data.table::data.table(metric = "total_intensity", generated = sum(gen$intensity, na.rm = TRUE), reference = if (!is.na(intensity_col)) sum(ref[[intensity_col]], na.rm = TRUE) else NA_real_)
  ), fill = TRUE, use.names = TRUE)
}

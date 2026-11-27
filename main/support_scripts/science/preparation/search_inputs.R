enrich_standardized_search_protein_metadata <- function(search_table, cfg) {
  out <- data.table::copy(data.table::as.data.table(search_table))
  annotation_path <- cfg$paths$protein_annotation %||% NULL
  if (is.null(annotation_path) || !file.exists(annotation_path)) {
    return(out[])
  }

  protein_annotation <- load_protein_annotation(annotation_path)
  if (is.null(protein_annotation) || nrow(protein_annotation) < 1L) {
    return(out[])
  }

  if (!"protein_id" %in% names(out)) {
    return(out[])
  }
  if (!"gene_name" %in% names(out)) {
    out[, gene_name := NA_character_]
  }

  accession_source <- if ("protein_accession" %in% names(out)) {
    as.character(out$protein_accession)
  } else {
    as.character(out$protein_id)
  }
  missing_accession <- is.na(accession_source) | !nzchar(trimws(accession_source))
  accession_source[missing_accession] <- as.character(out$protein_id[missing_accession])
  out[, .protein_annotation_accession := parse_accession(accession_source)]

  out[
    protein_annotation,
    on = .(.protein_annotation_accession = accession),
    `:=`(
      .annotation_gene_name = as.character(i.gene_symbol)
    )
  ]
  out[
    ,
    gene_name := {
      current <- as.character(gene_name)
      current[is.na(current) | !nzchar(trimws(current))] <- NA_character_
      data.table::fcoalesce(current, .annotation_gene_name)
    }
  ]
  out[, c(".protein_annotation_accession", ".annotation_gene_name") := NULL]
  out[]
}

normalize_run_name <- function(x, suffix = "_converted") {
  y <- basename(x)
  y <- gsub("\\.gz$", "", y, ignore.case = TRUE)
  y <- gsub("\\.mzML$|\\.mzXML$|\\.raw$|\\.d$", "", y, ignore.case = TRUE)
  y <- gsub("\\.wiff$|\\.scan$", "", y, ignore.case = TRUE)
  if (!is.null(suffix) && nzchar(suffix)) y <- paste0(y, suffix)
  y
}

normalize_protein_id <- function(x) {
  y <- as.character(x)
  y <- trimws(y)
  y <- gsub("^1/", "", y)
  y <- gsub("^DECOY_", "", y)
  y <- gsub(".*\\|([^|]+)\\|.*", "\\1", y)
  y
}

get_prepare_input_mode <- function(cfg) {
  mode <- tolower(as.character(cfg$input$mode %||% "diann_report_parquet"))

  if (mode %in% c("diann", "diann_parquet", "diann-parquet", "diann_report_parquet", "diann-report-parquet")) {
    return("diann_report_parquet")
  }

  if (mode %in% c("diann_tsv", "diann-report-tsv", "diann_report_tsv")) {
    return("diann_report_tsv")
  }

  if (mode %in% c("fragpipe", "fragpipe_psm", "fragpipe-psm", "psm_tsv", "psm-tsv")) {
    return("fragpipe_psm")
  }

  if (mode %in% c("existing_pcp", "pcp", "prepared_pcp")) {
    return("existing_pcp")
  }

  stop("Unsupported input.mode: ", mode)
}

coerce_flag_column <- function(x) {
  if (is.logical(x)) {
    return(x)
  }

  x_chr <- trimws(tolower(as.character(x)))
  out <- rep(NA, length(x_chr))
  out[x_chr %in% c("true", "t", "1", "yes")] <- TRUE
  out[x_chr %in% c("false", "f", "0", "no")] <- FALSE
  out
}

normalize_fragpipe_filename <- function(x, cfg) {
  raw_name <- vapply(
    strsplit(as.character(x), ".", fixed = TRUE),
    function(parts) parts[[1]],
    character(1)
  )

  pattern <- cfg$fragpipe$filename_extract_regex %||% "(?<=\\)_)\\S+?(?=_FPD)"
  match_pos <- regexpr(pattern, raw_name, perl = TRUE)
  matched <- regmatches(raw_name, match_pos)
  out <- raw_name
  valid_matches <- !is.na(match_pos) & (match_pos > 0L) & nzchar(matched)
  out[valid_matches] <- matched[valid_matches]

  suffix <- cfg$fragpipe$filename_suffix %||% ""
  if (nzchar(suffix)) {
    out <- paste0(out, suffix)
  }

  out
}

read_fragpipe_psm <- function(cfg) {
  path <- cfg$paths$fragpipe_psm_tsv
  if (is.null(path) || !file.exists(path)) {
    stop("FragPipe PSM TSV not found: ", path)
  }

  data.table::fread(path)
}

build_annotation_table <- function(cfg) {
  if (!is.null(cfg$paths$fraction_annotation) && file.exists(cfg$paths$fraction_annotation)) {
    annotation_dt <- read_required_tsv(
      cfg$paths$fraction_annotation,
      c("filename", "fraction_number", "condition", "replicate"),
      "fraction_annotation"
    )
  } else {
    stop("Standardized pipeline currently requires `paths$fraction_annotation`.")
  }

  annotation_dt[, replicate := as.integer(replicate)]
  include_conditions <- as.character(unlist(cfg$conversion$include_conditions %||% character(), use.names = FALSE))
  include_conditions <- include_conditions[!is.na(include_conditions) & nzchar(include_conditions)]
  if (length(include_conditions) > 0) {
    available_conditions <- unique(as.character(annotation_dt$condition))
    missing_conditions <- setdiff(include_conditions, available_conditions)
    if (length(missing_conditions) > 0) {
      stop(
        'Configured conversion.include_conditions value(s) are absent from the fraction annotation: ',
        paste(missing_conditions, collapse = ', ')
      )
    }
    annotation_dt <- annotation_dt[as.character(condition) %in% include_conditions]
    log_msg(
      'Fraction annotation restricted to condition(s):',
      paste(include_conditions, collapse = ','),
      '| rows:', nrow(annotation_dt)
    )
  }
  annotation_dt[, sample := paste0(condition, replicate)]
  standardize_fraction_annotation_contract(annotation_dt)
}

read_diann <- function(cfg) {
  if (!requireNamespace("arrow", quietly = TRUE)) {
    stop("Package `arrow` is required to read DIA-NN parquet input.")
  }

  path <- cfg$paths$diann_report_parquet
  if (is.null(path) || !file.exists(path)) {
    stop("DIA-NN report not found: ", path)
  }

  intensity_col <- cfg$conversion$intensity_column %||% "Precursor.Quantity"
  q_col <- cfg$conversion$q_value_column %||% "Q.Value"
  required_cols <- c(
    "Run", "Modified.Sequence", "Stripped.Sequence", "Precursor.Charge",
    "Precursor.Mz", "Protein.Ids", "RT", "Decoy", intensity_col, q_col
  )

  available_cols <- names(arrow::read_parquet(path, as_data_frame = FALSE))
  selected_cols <- intersect(required_cols, available_cols)
  missing_cols <- setdiff(required_cols, selected_cols)

  if (length(missing_cols) > 0) {
    stop("DIA-NN report missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  as.data.table(arrow::read_parquet(path, col_select = selected_cols))
}

prepare_diann_for_import <- function(diann_dt, cfg, verbose = TRUE) {
  required <- c("Run", "Modified.Sequence", "Stripped.Sequence", "Precursor.Charge", "Precursor.Mz", "Protein.Ids", "RT", "Decoy")
  missing_cols <- setdiff(required, names(diann_dt))

  if (length(missing_cols) > 0) {
    stop("DIA-NN report missing columns: ", paste(missing_cols, collapse = ", "))
  }

  intensity_col <- cfg$conversion$intensity_column %||% "Precursor.Quantity"
  q_col <- cfg$conversion$q_value_column %||% "Q.Value"

  if (!intensity_col %in% names(diann_dt)) {
    stop("Configured intensity column not found in DIA-NN file: ", intensity_col)
  }

  if (!q_col %in% names(diann_dt)) {
    stop("Configured q-value column not found in DIA-NN file: ", q_col)
  }

  dt <- copy(diann_dt)
  dt <- dt[, .SD, .SDcols = c("Run", "Modified.Sequence", "Stripped.Sequence", "Protein.Ids", "Decoy", intensity_col, q_col)]
  dt[, filename := normalize_run_name(Run, suffix = cfg$conversion$filename_suffix %||% "_converted")]
  dt[, protein_id := normalize_protein_id(tstrsplit(Protein.Ids, ";", fixed = TRUE, keep = 1L))]
  dt[, protein_id_count := fifelse(grepl(";", as.character(Protein.Ids), fixed = TRUE), 2L, 1L)]
  dt[, peptide_id := as.character(Modified.Sequence)]
  dt[, Intensity := suppressWarnings(as.numeric(.SD[[1]])), .SDcols = intensity_col]
  dt[, q_value := suppressWarnings(as.numeric(.SD[[1]])), .SDcols = q_col]

  unique_peptides_before <- uniqueN(dt$peptide_id)
  non_unique_peptides <- uniqueN(dt[protein_id_count > 1L]$peptide_id)

  dt <- dt[as.integer(Decoy) == 0L]
  dt <- dt[protein_id_count == 1L]
  dt <- dt[!is.na(q_value) & is.finite(q_value)]
  dt <- dt[q_value <= (cfg$conversion$q_value_max %||% 0.05)]
  dt <- dt[!is.na(Intensity) & is.finite(Intensity) & Intensity >= 0]

  if (isTRUE(verbose)) {
    log_msg(
      "DIA-NN importer peptides:",
      "unique modified peptides =", unique_peptides_before,
      "| kept =", uniqueN(dt$peptide_id),
      "| excluded non-unique protein mappings =", non_unique_peptides
    )
  }

  dt[, .(
    filename,
    protein_id,
    peptide_id,
    Sequence = as.character(Stripped.Sequence),
    Intensity,
    q_value
  )]
}

prepare_fragpipe_psm_for_import <- function(psm_dt, cfg, verbose = TRUE) {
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

  dt <- copy(psm_dt)
  raw_protein_ids <- as.character(dt[[protein_id_col]])
  sequence_vals <- as.character(dt[[sequence_col]])
  modified_vals <- if (modified_peptide_col %in% names(dt)) as.character(dt[[modified_peptide_col]]) else sequence_vals
  modified_vals[is.na(modified_vals) | !nzchar(modified_vals)] <- sequence_vals[is.na(modified_vals) | !nzchar(modified_vals)]

  dt[, filename := normalize_fragpipe_filename(get(spectrum_col), cfg)]
  dt[, protein_id_original := raw_protein_ids]
  dt[, protein_id := normalize_protein_id(vapply(strsplit(raw_protein_ids, ";", fixed = TRUE), function(parts) parts[[1]], character(1)))]
  dt[, peptide_id := modified_vals]
  dt[, Sequence := sequence_vals]
  dt[, Intensity := suppressWarnings(as.numeric(get(intensity_col)))]
  if (q_col %in% names(dt)) {
    dt[, q_value := suppressWarnings(as.numeric(get(q_col)))]
  } else {
    dt[, q_value := NA_real_]
  }

  unique_peptides_before <- uniqueN(dt$peptide_id)
  multi_mapping_peptides <- uniqueN(dt[grepl(";", protein_id_original, fixed = TRUE)]$peptide_id)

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
    dt <- dt[!is.na(q_value) & is.finite(q_value)]
    dt <- dt[q_value <= (cfg$fragpipe$q_value_max %||% 0.01)]
  }

  if (probability_col %in% names(dt)) {
    dt[, fragpipe_probability := suppressWarnings(as.numeric(get(probability_col)))]
    dt <- dt[!is.na(fragpipe_probability) & is.finite(fragpipe_probability)]
    dt <- dt[fragpipe_probability >= (cfg$fragpipe$probability_min %||% 0.9)]
  }

  dt <- dt[
    !is.na(filename) & nzchar(filename) &
      !is.na(protein_id) & nzchar(protein_id) &
      !is.na(peptide_id) & nzchar(peptide_id) &
      !is.na(Sequence) & nzchar(Sequence) &
      !is.na(Intensity) & is.finite(Intensity) & Intensity > 0
  ]

  prepared_dt <- dt[, .(
    Sequence = as.character(Sequence[1]),
    Intensity = sum(Intensity, na.rm = TRUE),
    q_value = {
      valid_q <- q_value[!is.na(q_value) & is.finite(q_value)]
      if (length(valid_q) < 1) NA_real_ else min(valid_q)
    }
  ), by = .(filename, protein_id, peptide_id)]

  if (isTRUE(verbose)) {
    log_msg(
      "FragPipe importer peptides:",
      "unique modified peptides =", unique_peptides_before,
      "| kept =", uniqueN(prepared_dt$peptide_id),
      "| collapsed multi-protein mappings =", multi_mapping_peptides
    )
  }

  prepared_dt[]
}

prepare_input_for_import <- function(cfg, verbose = TRUE) {
  mode <- get_prepare_input_mode(cfg)

  if (identical(mode, "fragpipe_psm")) {
    psm_dt <- read_fragpipe_psm(cfg)
    return(prepare_fragpipe_psm_for_import(psm_dt, cfg, verbose = verbose))
  }

  diann_dt <- read_diann(cfg)
  prepare_diann_for_import(diann_dt, cfg, verbose = verbose)
}

read_optional_trace_annotation <- function(cfg) {
  enriched_path <- artifact_file(cfg, "trace_annotation_enriched", must_exist = TRUE)
  if (!is.null(enriched_path)) {
    trace_annotation <- normalize_optional_trace_annotation(readRDS(enriched_path))
    key_cols <- intersect(c("protein_id", "peptide_id", "peptide_feature_id"), names(trace_annotation))
    return(unique(trace_annotation, by = key_cols))
  }

  path <- cfg$paths$trace_annotation %||% NULL
  if (is.null(path) || !file.exists(path)) {
    return(NULL)
  }

  trace_annotation <- normalize_optional_trace_annotation(data.table::fread(path))
  if (!"protein_id" %in% names(trace_annotation)) {
    log_msg("Skipping optional trace annotation merge because no protein_id, Entry, or protein column was found.", level = "WARN")
    return(NULL)
  }

  key_cols <- intersect(c("protein_id", "peptide_id", "peptide_feature_id"), names(trace_annotation))
  unique(trace_annotation, by = key_cols)
}

annotate_traces_with_optional_metadata <- function(traces_list, trace_annotation) {
  if (is.null(trace_annotation)) {
    return(traces_list)
  }

  trace_annotation <- data.table::as.data.table(trace_annotation)
  if ("protein_id" %in% names(trace_annotation)) {
    trace_annotation[, protein_id := normalize_protein_id(protein_id)]
  }

  out <- lapply(names(traces_list), function(sample_name) {
    sample_traces <- traces_list[[sample_name]]
    trace_dt <- data.table::as.data.table(sample_traces$trace_annotation)
    trace_dt[, .row_id_optional_metadata := seq_len(.N)]
    if ("protein_id" %in% names(trace_dt)) {
      trace_dt[, protein_id := normalize_protein_id(protein_id)]
    }

    if (all(c("protein_id", "id") %in% names(trace_dt)) && "peptide_id" %in% names(trace_annotation)) {
      meta <- data.table::copy(trace_annotation)
      meta[, id := as.character(peptide_id)]
      meta[, protein_id := as.character(protein_id)]
      meta[, id := as.character(id)]
      meta <- unique(meta, by = c("protein_id", "id"))
      sample_traces$trace_annotation <- merge(
        trace_dt,
        meta,
        by = c("protein_id", "id"),
        all.x = TRUE,
        all.y = FALSE,
        sort = FALSE
      )
    } else {
      meta <- unique(trace_annotation, by = "protein_id")
      sample_traces$trace_annotation <- merge(
        trace_dt,
        meta,
        by = "protein_id",
        all.x = TRUE,
        all.y = FALSE,
        sort = FALSE
      )
    }
    data.table::setorder(sample_traces$trace_annotation, .row_id_optional_metadata)
    sample_traces$trace_annotation[, .row_id_optional_metadata := NULL]
    sample_traces
  })

  names(out) <- names(traces_list)
  class(out) <- "tracesList"
  out
}

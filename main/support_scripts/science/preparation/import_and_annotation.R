import_from_diann_single_sample <- function(data, annotation_table, verbose = TRUE) {
  ann <- unique(data.table::copy(annotation_table[, .(filename, fraction_number)]))
  data.table::setorder(ann, fraction_number)

  dt <- data.table::copy(data)
  dt <- dt[filename %in% ann$filename]
  dt <- merge(dt, ann, by = "filename", all.x = TRUE, all.y = FALSE, sort = FALSE)

  traces_wide <- data.table::dcast(
    dt,
    protein_id + peptide_id ~ fraction_number,
    value.var = "Intensity",
    fun.aggregate = mean,
    fill = 0
  )

  frac_ids <- sort(unique(ann$fraction_number))
  existing_frac_cols <- suppressWarnings(as.integer(setdiff(names(traces_wide), c("protein_id", "peptide_id"))))
  missing_frac_cols <- as.character(setdiff(frac_ids, existing_frac_cols))

  if (length(missing_frac_cols) > 0) {
    for (missing_col in missing_frac_cols) {
      traces_wide[, (missing_col) := 0]
    }
  }

  ordered_frac_cols <- as.character(sort(as.integer(setdiff(names(traces_wide), c("protein_id", "peptide_id")))))
  data.table::setcolorder(traces_wide, c("protein_id", "peptide_id", ordered_frac_cols))

  traces_annotation <- unique(traces_wide[, .(id = peptide_id, protein_id = protein_id)])

  traces <- data.table::copy(traces_wide)
  traces[, id := peptide_id]
  traces[, peptide_id := NULL]
  traces[, protein_id := NULL]
  data.table::setcolorder(traces, c(ordered_frac_cols, "id"))

  fraction_annotation <- ann[, .(filename, id = as.integer(fraction_number))]
  data.table::setorder(fraction_annotation, id)

  result <- list(
    traces = traces,
    trace_type = "peptide",
    trace_annotation = traces_annotation,
    fraction_annotation = fraction_annotation
  )

  if (isTRUE(verbose)) {
    log_msg(
      "Imported sample with",
      nrow(traces_annotation),
      "peptides across",
      max(length(ordered_frac_cols), 0L),
      "fractions."
    )
  }

  class(result) <- "traces"
  data.table::setorder(result$trace_annotation, id)
  data.table::setorder(result$traces, id)
  if (requireNamespace("CCprofiler", quietly = TRUE)) {
    CCprofiler:::.tracesTest(result, "peptide")
  }
  result
}

import_multiple_conditions_from_diann_safe <- function(data, annotation_table, verbose = TRUE) {
  samples <- unique(annotation_table$sample)

  traces_list <- lapply(samples, function(sample_name) {
    target_sample <- as.character(sample_name)
    ann_sub <- annotation_table[as.character(get("sample")) == target_sample]
    import_from_diann_single_sample(
      data = data,
      annotation_table = ann_sub,
      verbose = verbose
    )
  })

  names(traces_list) <- samples
  class(traces_list) <- "tracesList"

  if (requireNamespace("CCprofiler", quietly = TRUE)) {
    CCprofiler:::.tracesListTest(traces_list, type = "peptide")
  }

  traces_list
}

create_design_matrix <- function(annotation_table) {
  unique(annotation_table[, .(
    Sample_name = sample,
    Sample = sample,
    Condition = condition,
    Replicate = replicate
  )])
}

sanitize_protein_ids_in_traces <- function(traces_list) {
  out <- lapply(names(traces_list), function(sample_name) {
    sample_traces <- traces_list[[sample_name]]
    trace_annotation <- data.table::as.data.table(sample_traces$trace_annotation)

    if (!"protein_id" %in% names(trace_annotation)) {
      fallback_col <- c("Entry", ".trace_id_norm")[c("Entry", ".trace_id_norm") %in% names(trace_annotation)][1]
      if (is.na(fallback_col) || is.null(fallback_col)) {
        stop("No protein identifier column found in trace_annotation for sample: ", sample_name)
      }
      trace_annotation[, protein_id := get(fallback_col)]
      sample_traces$trace_annotation <- trace_annotation
    }

    valid_ids <- trace_annotation[
      !is.na(protein_id) & nzchar(as.character(protein_id)) & !is.na(id) & nzchar(as.character(id)),
      id
    ]

    subset(sample_traces, trace_subset_ids = unique(valid_ids))
  })

  names(out) <- names(traces_list)
  class(out) <- "tracesList"
  out
}

strip_peptide_modifications <- function(x) {
  y <- as.character(x)
  y <- gsub("\\(UniMod:[0-9]+\\)", "", y)
  y <- gsub("\\[[^][]+\\]", "", y)
  y
}

annotate_peptide_sequences_safe <- function(traces, fasta_file) {
  require_pkgs(c("Biostrings", "seqinr"))

  fasta <- Biostrings::readAAStringSet(fasta_file)
  names(fasta) <- gsub(".*\\|([^|]+)\\|.*", "\\1", names(fasta))

  get_start <- function(peptide_sequence, protein_id) {
    if (is.na(peptide_sequence) || !nzchar(peptide_sequence)) {
      return(NA_real_)
    }

    if (length(protein_id) == 0 || is.na(protein_id) || !nzchar(as.character(protein_id))) {
      return(NA_real_)
    }

    protein_id <- as.character(protein_id)
    if (!(protein_id %in% names(fasta))) {
      return(NA_real_)
    }

    positions <- seqinr::words.pos(peptide_sequence, Biostrings::toString(fasta[protein_id]))
    if (length(positions) < 1) {
      return(NA_real_)
    }

    as.numeric(positions[1])
  }

  annotate_one <- function(one_trace) {
    trace_annotation <- data.table::as.data.table(one_trace$trace_annotation)
    # Older traces may have a modified feature ID as their only sequence field.
    mapping_sequence <- strip_peptide_modifications(trace_annotation$id)

    if ("peptide_sequence" %in% names(trace_annotation)) {
      peptide_sequence <- trimws(as.character(trace_annotation$peptide_sequence))

      has_sequence <- !is.na(peptide_sequence) & nzchar(peptide_sequence)

      mapping_sequence[has_sequence] <- strip_peptide_modifications(peptide_sequence[has_sequence])
    }

    trace_annotation[, PeptidePositionStart := vapply(
      seq_len(.N),
      function(i) get_start(mapping_sequence[[i]], protein_id[[i]]),
      numeric(1)
    )]

    trace_annotation[, PeptidePositionEnd := PeptidePositionStart + nchar(mapping_sequence) - 1]
    one_trace$trace_annotation <- trace_annotation
    one_trace
  }

  if (inherits(traces, "tracesList")) {
    out <- lapply(traces, annotate_one)
    class(out) <- "tracesList"
    return(out)
  }

  annotate_one(traces)
}

representative_peptide_selection_cfg <- function(cfg) {
  params <- cfg$representative_peptide_selection %||% list()
  list(
    biological_unimod_ids = peptide_ptm_policy(cfg)$interest,
    mode = as.character(params$mode %||% "ccprofiler"),
    topN = as.integer(params$topN %||% 1L),
    protect_semi_specific_peptides = isTRUE(params$protect_semi_specific_peptides %||% TRUE),
    protect_modified_peptides = isTRUE(params$protect_modified_peptides %||% FALSE),
    protect_identified_ptms = isTRUE(params$protect_identified_ptms %||% TRUE),
    protect_processing_annotations = isTRUE(params$protect_processing_annotations %||% TRUE)
  )
}

representative_truthy <- function(x) {
  if (is.logical(x)) {
    return(x %in% TRUE)
  }
  tolower(trimws(as.character(x))) %in% c("true", "t", "yes", "y", "1")
}

representative_nonempty <- function(x) {
  value <- trimws(as.character(x))
  !is.na(value) & nzchar(value) & !tolower(value) %in% c("none", "n", "na", "unknown", "false", "0")
}

representative_first_existing <- function(dt, cols, default = NA_character_) {
  cols <- intersect(cols, names(dt))
  if (length(cols) < 1) {
    return(rep(default, nrow(dt)))
  }
  out <- dt[[cols[[1]]]]
  if (length(cols) > 1) {
    for (col in cols[-1]) {
      missing <- is.na(out) | !nzchar(as.character(out))
      out[missing] <- dt[[col]][missing]
    }
  }
  out
}

representative_assign_overlap_components <- function(start, end) {
  start <- suppressWarnings(as.numeric(start))
  end <- suppressWarnings(as.numeric(end))
  out <- rep(NA_integer_, length(start))
  finite <- is.finite(start) & is.finite(end)
  if (!any(finite)) {
    return(seq_along(start))
  }

  out[!finite] <- seq_len(sum(!finite))
  finite_idx <- which(finite)
  ord <- finite_idx[order(start[finite_idx], end[finite_idx])]
  comp <- 0L
  current_end <- -Inf
  for (idx in ord) {
    if (comp == 0L || start[[idx]] > current_end) {
      comp <- comp + 1L
      current_end <- end[[idx]]
    } else {
      current_end <- max(current_end, end[[idx]], na.rm = TRUE)
    }
    out[[idx]] <- comp
  }
  out
}

biology_aware_representative_peptide_selection <- function(traces,
                                                           topN = 1,
                                                           start = "PeptidePositionStart",
                                                           end = "PeptidePositionEnd",
                                                           protect_semi_specific_peptides = TRUE,
                                                           protect_modified_peptides = TRUE,
                                                           protect_identified_ptms = TRUE,
                                                           protect_processing_annotations = TRUE,
                                                           verbose = TRUE,
                                                           biological_unimod_ids = NULL) {
  if (inherits(traces, "tracesList")) {
    out <- lapply(traces, biology_aware_representative_peptide_selection,
      topN = topN,
      start = start,
      end = end,
      protect_semi_specific_peptides = protect_semi_specific_peptides,
      protect_modified_peptides = protect_modified_peptides,
      protect_identified_ptms = protect_identified_ptms,
      protect_processing_annotations = protect_processing_annotations,
      biological_unimod_ids = biological_unimod_ids,
      verbose = verbose
    )
    names(out) <- names(traces)
    class(out) <- "tracesList"
    return(out)
  }

  if (!start %in% names(traces$trace_annotation)) {
    stop("Cannot perform representative peptide selection. Missing start column: ", start)
  }
  if (!end %in% names(traces$trace_annotation)) {
    stop("Cannot perform representative peptide selection. Missing end column: ", end)
  }

  topN <- as.integer(topN %||% 1L)
  if (!is.finite(topN) || topN < 1L) {
    topN <- 1L
  }

  ann <- data.table::copy(data.table::as.data.table(traces$trace_annotation))
  if (!"protein_id" %in% names(ann) || !"id" %in% names(ann)) {
    stop("Representative peptide selection requires trace_annotation columns `protein_id` and `id`.")
  }
  ann[, representative_row_id := seq_len(.N)]
  ann[, representative_start := suppressWarnings(as.numeric(get(start)))]
  ann[, representative_end := suppressWarnings(as.numeric(get(end)))]

  fraction_cols <- setdiff(names(traces$traces), "id")
  intensity_dt <- data.table::copy(data.table::as.data.table(traces$traces))
  if (length(fraction_cols) > 0) {
    intensity_dt[, representative_total_intensity := rowSums(.SD, na.rm = TRUE), .SDcols = fraction_cols]
    intensity_lookup <- intensity_dt[, .(id = as.character(id), representative_total_intensity)]
    ann <- merge(ann, intensity_lookup, by = "id", all.x = TRUE, sort = FALSE)
  } else {
    ann[, representative_total_intensity := NA_real_]
  }
  ann[!is.finite(representative_total_intensity), representative_total_intensity := 0]

  specificity <- tolower(as.character(representative_first_existing(
    ann,
    c("cleavage_specificity_class", "terminer_specificity"),
    default = ""
  )))
  semi_side <- tolower(as.character(representative_first_existing(ann, "semi_specific_side", default = "")))
  is_semi <- representative_truthy(representative_first_existing(ann, "is_semi_specific", default = FALSE)) |
    grepl("semi", specificity, fixed = TRUE) |
    (representative_nonempty(semi_side) & !semi_side %in% c("none", "unknown"))

  modified_sequence <- as.character(representative_first_existing(
    ann,
    c("modified_sequence", "terminer_modified_sequence", "modified_sequence_input", "id"),
    default = NA_character_
  ))
  peptide_sequence <- as.character(representative_first_existing(
    ann,
    c("peptide_sequence", "Sequence", "terminer_peptide"),
    default = NA_character_
  ))
  modified_clean <- strip_peptide_modifications(modified_sequence)
  peptide_clean <- strip_peptide_modifications(peptide_sequence)
  has_modified_sequence <- !is.na(modified_sequence) & nzchar(modified_sequence) &
    (modified_sequence != peptide_sequence | modified_clean != peptide_clean)

  identified_ptm_text <- representative_first_existing(
    ann,
    c("identified_ptm_summary", "identified_modification", "identified_modification_sites", "ptm_summary"),
    default = NA_character_
  )
  has_identified_ptm <- representative_truthy(representative_first_existing(ann, "has_identified_ptm", default = FALSE)) |
    representative_nonempty(identified_ptm_text)

  processing_text <- representative_first_existing(
    ann,
    c(
      "terminer_feature_type", "n_terminal_feature", "inferred_neo_n_terminus",
      "inferred_neo_c_terminus", if (is.null(biological_unimod_ids)) "terminer_formylation_context"
    ),
    default = NA_character_
  )
  processing_text <- tolower(trimws(as.character(processing_text)))
  has_processing_context <- representative_nonempty(processing_text) &
    !processing_text %in% c("not_canonical", "specific", "tryptic", "p1")
  for (col in c("terminer_signal_peptide_overlap", "terminer_transit_peptide_overlap", "terminer_propeptide_overlap")) {
    if (col %in% names(ann)) {
      has_processing_context <- has_processing_context | representative_truthy(ann[[col]])
    }
  }

  ann[, representative_protected := FALSE]
  ann[, representative_protection_reason := "canonical_overlap_collapsible"]
  if (isTRUE(protect_semi_specific_peptides)) {
    ann[is_semi, `:=`(
      representative_protected = TRUE,
      representative_protection_reason = "semi_specific_peptide"
    )]
  }
  if (!is.null(biological_unimod_ids)) {
    observed_ids <- representative_first_existing(ann, "identified_unimod_ids")
    selected_ptm <- has_interest_ptm(observed_ids, biological_unimod_ids)

    ann[selected_ptm & !representative_protected, `:=`(
      representative_protected = TRUE,
      representative_protection_reason = "biological_ptm"
    )]
    protect_modified_peptides <- FALSE
    protect_identified_ptms <- FALSE
  }
  if (isTRUE(protect_modified_peptides)) {
    ann[has_modified_sequence & !representative_protected, `:=`(
      representative_protected = TRUE,
      representative_protection_reason = "modified_peptide"
    )]
  }
  if (isTRUE(protect_identified_ptms)) {
    ann[has_identified_ptm & !representative_protected, `:=`(
      representative_protected = TRUE,
      representative_protection_reason = "identified_ptm_peptide"
    )]
  }
  if (isTRUE(protect_processing_annotations)) {
    ann[has_processing_context & !representative_protected, `:=`(
      representative_protected = TRUE,
      representative_protection_reason = "processing_context_peptide"
    )]
  }

  ann[, representative_collapse_key := data.table::fifelse(
    representative_protected,
    paste0("protected__", representative_row_id),
    "canonical_unmodified_tryptic"
  )]
  ann[, representative_overlap_component := representative_assign_overlap_components(
    representative_start,
    representative_end
  ), by = .(protein_id, representative_collapse_key)]

  ann[, representative_rank := rank(
    -representative_total_intensity,
    ties.method = "first"
  ), by = .(protein_id, representative_collapse_key, representative_overlap_component)]
  ann[, representative_topN_kept := representative_rank <= topN]
  selected_ids <- unique(as.character(ann[representative_topN_kept %in% TRUE]$id))
  selected_ids <- selected_ids[!is.na(selected_ids) & nzchar(selected_ids)]
  if (length(selected_ids) < 1) {
    stop("Biology-aware representative peptide selection retained no peptides.")
  }

  if (isTRUE(verbose)) {
    log_msg(
      "Biology-aware representative peptide selection retained",
      length(selected_ids),
      "of",
      data.table::uniqueN(as.character(ann$id)),
      "peptide traces; protected",
      sum(ann$representative_protected, na.rm = TRUE),
      "peptide rows from overlap collapse."
    )
  }

  out <- subset(traces, trace_subset_ids = selected_ids)
  selection_cols <- c(
    "protein_id", "id", "representative_protected", "representative_protection_reason",
    "representative_collapse_key", "representative_overlap_component",
    "representative_total_intensity", "representative_rank", "representative_topN_kept"
  )
  selection_ann <- unique(ann[, selection_cols, with = FALSE], by = c("protein_id", "id"))
  out$trace_annotation <- merge(
    data.table::as.data.table(out$trace_annotation),
    selection_ann,
    by = c("protein_id", "id"),
    all.x = TRUE,
    sort = FALSE
  )
  out <- update_traces_fraction_safe(out)
  out
}

summarize_alternative_peptide_sequences_safe <- function(traces,
                                                         topN = 1,
                                                         start = "PeptidePositionStart",
                                                         end = "PeptidePositionEnd",
                                                         verbose = TRUE,
                                                         mode = "ccprofiler",
                                                         protect_semi_specific_peptides = TRUE,
                                                         protect_modified_peptides = FALSE,
                                                         protect_identified_ptms = TRUE,
                                                         protect_processing_annotations = TRUE,
                                                         biological_unimod_ids = NULL) {
  mode <- as.character(mode %||% "ccprofiler")
  if (identical(mode, "biology_aware")) {
    return(biology_aware_representative_peptide_selection(
      traces,
      topN = topN,
      start = start,
      end = end,
      protect_semi_specific_peptides = protect_semi_specific_peptides,
      protect_modified_peptides = protect_modified_peptides,
      protect_identified_ptms = protect_identified_ptms,
      protect_processing_annotations = protect_processing_annotations,
      biological_unimod_ids = biological_unimod_ids,
      verbose = verbose
    ))
  }

  if (inherits(traces, "tracesList")) {
    summarize_one <- getFromNamespace("summarizeAlternativePeptideSequences.traces", "CCprofiler")
    out <- lapply(traces, function(one_trace) {
      summarize_one(
        one_trace,
        topN = topN,
        start = start,
        end = end,
        verbose = verbose
      )
    })
    names(out) <- names(traces)
    class(out) <- "tracesList"
    return(out)
  }

  CCprofiler::summarizeAlternativePeptideSequences(
    traces,
    topN = topN,
    start = start,
    end = end,
    verbose = verbose
  )
}

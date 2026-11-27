# Evidence qualification is downstream of COPF and upstream of feature calling.
# It does not change peptide inclusion, clustering, scores, or BH correction.

proteoform_evidence_qc_cfg <- function(cfg) {
  params <- utils::modifyList(
    list(
      mode = "off",
      min_measured_fractions = 3L,
      max_imputed_signal_fraction = 0.5,
      min_distinct_sequences = 2L,
      min_pairwise_correlation = 0.7,
      min_joint_measured_fractions = 3L,
      min_terminal_sequences = 2L,
      biological_unimod_ids = c(21L),
      require_sequence_evidence = TRUE
    ),
    cfg$proteoform_evidence_qc %||% list()
  )

  interest <- peptide_ptm_policy(cfg)$interest
  params$use_identified_ids <- !is.null(interest)
  if (!is.null(interest)) params$biological_unimod_ids <- interest

  params$mode <- match.arg(
    params$mode,
    c("off", "report_only", "enforce")
  )

  for (name in c("min_measured_fractions", "min_distinct_sequences", "min_joint_measured_fractions", "min_terminal_sequences")) {
    value <- params[[name]]

    if (length(value) != 1L || !is.finite(value) || value < 2L || value != as.integer(value)) {
      stop("proteoform_evidence_qc$", name, " must be an integer >= 2.")
    }
  }

  if (!is.finite(params$max_imputed_signal_fraction) || params$max_imputed_signal_fraction < 0 ||
      params$max_imputed_signal_fraction > 1 || !is.finite(params$min_pairwise_correlation) ||
      abs(params$min_pairwise_correlation) > 1) {
    stop("Invalid proteoform evidence signal or correlation threshold.")
  }

  params
}

evidence_annotation_column <- function(annotation, candidates, default = NA_character_) {
  column <- intersect(candidates, names(annotation))

  if (!length(column)) {
    return(rep(default, nrow(annotation)))
  }

  annotation[[column[[1L]]]]
}

evidence_sequence_annotation <- function(annotation) {
  out <- data.table::copy(annotation)

  out[, evidence_sequence := as.character(evidence_annotation_column(
    out,
    c("peptide_sequence", "Sequence")
  ))]

  out[, evidence_start := suppressWarnings(as.integer(evidence_annotation_column(
    out,
    c("peptide_start_in_protein", "PeptidePositionStart")
  ))) ]

  out[, evidence_end := suppressWarnings(as.integer(evidence_annotation_column(
    out,
    c("peptide_end_in_protein", "PeptidePositionEnd")
  ))) ]

  out[, evidence_side := as.character(evidence_annotation_column(
    out,
    c("semi_specific_side"),
    default = "unknown"
  ))]

  out[, evidence_modified := as.character(evidence_annotation_column(
    out,
    c("modified_sequence", "peptide_id", "id")
  ))]

  out
}

# Maximum number of non-overlapping intervals, not a count of precursor IDs.
evidence_independent_regions <- function(peptides) {
  intervals <- unique(peptides[
    is.finite(evidence_start) & is.finite(evidence_end),
    .(evidence_start, evidence_end)
  ])

  data.table::setorder(intervals, evidence_end, evidence_start)

  last_end <- -Inf

  count <- 0L

  for (row in seq_len(nrow(intervals))) {
    if (intervals$evidence_start[[row]] > last_end) {
      count <- count + 1L

      last_end <- intervals$evidence_end[[row]]
    }
  }

  count
}

evidence_marker_support <- function(peptides, other, params) {
  mapped <- peptides[
    is.finite(evidence_start) & is.finite(evidence_end) & evidence_end >= evidence_start
  ]

  other <- other[
    is.finite(evidence_start) & is.finite(evidence_end) & evidence_end >= evidence_start
  ]

  exclusive <- vapply(seq_len(nrow(mapped)), function(index) {
    positions <- seq.int(mapped$evidence_start[[index]], mapped$evidence_end[[index]])

    covered <- vapply(positions, function(position) {
      any(other$evidence_start <= position & other$evidence_end >= position)
    }, logical(1))

    nrow(other) > 0L && any(!covered)
  }, logical(1))

  # A recurrent non-enzymatic boundary must occur in different sequences and
  # have a spanning peptide in the other group in this same condition.
  terminal <- data.table::rbindlist(lapply(c("N_terminal", "C_terminal"), function(side) {
    column <- if (side == "N_terminal") "evidence_start" else "evidence_end"

    candidates <- mapped[evidence_side == side]

    if (!nrow(candidates)) {
      return(NULL)
    }

    counts <- candidates[, .(n_sequences = data.table::uniqueN(evidence_sequence)), by = column]

    counts <- counts[n_sequences >= params$min_terminal_sequences]

    counts[, spanned := vapply(get(column), function(position) {
      any(other$evidence_start < position & other$evidence_end > position)
    }, logical(1))]

    counts[spanned == TRUE]
  }), fill = TRUE)

  # Only explicit site-bearing modified sequences with a counterpart of the
  # same sequence qualify. Oxidation/alkylation are excluded by the allow-list.
  ptm_sequences <- character()

  for (modification in as.integer(params$biological_unimod_ids)) {
    token <- paste0("(UniMod:", modification, ")")

    for (index in seq_len(nrow(peptides))) {
      counterpart <- other[evidence_sequence == peptides$evidence_sequence[[index]]]

      if (isTRUE(params$use_identified_ids)) {
        state <- has_interest_ptm(peptides$identified_unimod_ids[index], modification)
        other_state <- has_interest_ptm(counterpart$identified_unimod_ids, modification)
      } else {
        state <- grepl(token, peptides$evidence_modified[[index]], fixed = TRUE)
        other_state <- grepl(token, counterpart$evidence_modified, fixed = TRUE)
      }

      if (length(state) && nrow(counterpart) && any(other_state != state)) {
        ptm_sequences <- c(ptm_sequences, peptides$evidence_sequence[[index]])
      }
    }
  }

  list(
    n_exclusive_sequences = data.table::uniqueN(mapped$evidence_sequence[exclusive]),
    n_recurrent_terminal_boundaries = nrow(terminal),
    n_paired_ptm_sequences = length(unique(ptm_sequences))
  )
}

evidence_measured_support <- function(native, measured, params) {
  annotation <- evidence_sequence_annotation(native$trace_annotation)

  profiles <- as.matrix(native$traces[, setdiff(names(native$traces), "id"), with = FALSE])

  rownames(profiles) <- as.character(native$traces$id)

  columns <- colnames(profiles)

  observed <- matrix(
    FALSE,
    nrow = nrow(profiles),
    ncol = ncol(profiles),
    dimnames = dimnames(profiles)
  )

  known <- !is.null(measured)

  if (known) {
    source <- measured$traces

    matched <- match(rownames(profiles), as.character(source$id))

    shared_columns <- intersect(columns, names(source))

    values <- as.matrix(source[matched, shared_columns, with = FALSE])

    observed[, shared_columns] <- is.finite(values) & values > 0
  }

  index <- match(as.character(annotation$id), rownames(profiles))

  signal <- pmax(profiles[index, , drop = FALSE], 0)

  mask <- observed[index, , drop = FALSE]

  annotation[, measured_fractions := rowSums(mask)]

  annotation[, imputed_signal_fraction := rowSums(signal * !mask, na.rm = TRUE) /
    rowSums(signal, na.rm = TRUE)]

  annotation[, measured_support_known := known]

  annotation[, eligible := known & measured_fractions >= params$min_measured_fractions &
    is.finite(imputed_signal_fraction) & imputed_signal_fraction <= params$max_imputed_signal_fraction &
    !is.na(evidence_sequence) & nzchar(evidence_sequence)]

  list(annotation = annotation, profiles = profiles, observed = observed)
}

evidence_group_coherence <- function(peptides, support, params) {
  # Select one trace per unmodified sequence so charge/modification variants
  # cannot multiply the same sequence's vote in the coherence statistic.
  peptides <- peptides[order(-measured_fractions, imputed_signal_fraction, id)]

  peptides <- peptides[!duplicated(evidence_sequence)]

  if (nrow(peptides) < 2L) {
    return(NA_real_)
  }

  # Subset the native matrix once. Repeated character indexing of the full
  # proteome for every peptide pair made the same statistic unnecessarily slow.
  profiles <- support$profiles[as.character(peptides$id), , drop = FALSE]

  observed <- support$observed[as.character(peptides$id), , drop = FALSE]

  profiles[!observed] <- NA_real_

  shared_measurements <- tcrossprod(observed * 1L)

  correlation_matrix <- suppressWarnings(stats::cor(
    t(profiles),
    use = "pairwise.complete.obs"
  ))

  correlations <- correlation_matrix[
    upper.tri(correlation_matrix) & shared_measurements >= params$min_joint_measured_fractions
  ]

  if (!any(is.finite(correlations))) {
    return(NA_real_)
  }

  stats::median(correlations[is.finite(correlations)])
}

apply_proteoform_evidence_qc <- function(traces_list, cfg, measured_traces = NULL, conditions = NULL) {
  params <- proteoform_evidence_qc_cfg(cfg)

  if (params$mode == "off") {
    return(list(traces = traces_list, groups = data.table::data.table(),
      conditions = data.table::data.table(), peptides = data.table::data.table(), config = params))
  }

  if (!inherits(traces_list, "tracesList")) {
    stop("Evidence QC requires native tracesList objects with condition labels.")
  }

  if (is.null(names(traces_list)) || any(!nzchar(names(traces_list)))) {
    stop("Evidence QC requires named native samples.")
  }

  if (is.null(conditions)) {
    conditions <- stats::setNames(names(traces_list), names(traces_list))
  }

  if (any(is.na(conditions[names(traces_list)]))) {
    stop("Evidence QC is missing a condition for a native sample.")
  }

  reports <- vector("list", length(traces_list))

  peptides <- vector("list", length(traces_list))

  for (index in seq_along(traces_list)) {
    sample <- names(traces_list)[[index]]

    support <- evidence_measured_support(
      native = traces_list[[index]],
      measured = measured_traces[[sample]],
      params = params
    )

    annotation <- support$annotation

    annotation[, candidate_proteoform_id := as.character(proteoform_id)]

    candidates <- unique(annotation[
      candidate_proteoform_id != protein_id & !grepl("_0$", candidate_proteoform_id),
      .(protein_id, candidate_proteoform_id)
    ])

    reports[[index]] <- data.table::rbindlist(lapply(seq_len(nrow(candidates)), function(row) {
      protein <- candidates$protein_id[[row]]

      group <- candidates$candidate_proteoform_id[[row]]

      group_peptides <- annotation[candidate_proteoform_id == group & eligible == TRUE]

      other <- annotation[protein_id == protein & candidate_proteoform_id != group & eligible == TRUE]

      markers <- evidence_marker_support(group_peptides, other, params)

      coherence <- evidence_group_coherence(group_peptides, support, params)

      regions <- evidence_independent_regions(group_peptides)

      distinct <- data.table::uniqueN(group_peptides$evidence_sequence)

      has_marker <- markers$n_exclusive_sequences > 0L ||
        markers$n_recurrent_terminal_boundaries > 0L || markers$n_paired_ptm_sequences > 0L

      independent <- regions >= 2L || markers$n_recurrent_terminal_boundaries > 0L ||
        markers$n_paired_ptm_sequences >= 2L

      qualified <- distinct >= params$min_distinct_sequences && independent &&
        is.finite(coherence) && coherence >= params$min_pairwise_correlation &&
        (!isTRUE(params$require_sequence_evidence) || has_marker)

      reason <- if (!all(annotation$measured_support_known)) {
        "measured_support_unavailable"
      } else if (distinct < params$min_distinct_sequences) {
        "too_few_measured_sequences"
      } else if (!independent) {
        "overlapping_digestion_variants_without_independent_support"
      } else if (!is.finite(coherence) || coherence < params$min_pairwise_correlation) {
        "insufficient_measured_profile_coherence"
      } else if (isTRUE(params$require_sequence_evidence) && !has_marker) {
        "no_group_distinguishing_sequence_or_qualified_terminal_ptm_evidence"
      } else {
        "qualified_peptide_group_candidate"
      }

      data.table::as.data.table(c(
        list(sample = sample, condition = unname(conditions[[sample]]), protein_id = protein,
          candidate_proteoform_id = group, measured_sequences = distinct,
          independent_regions = regions, median_measured_correlation = coherence,
          condition_supported = qualified, reason = reason),
        markers
      ))
    }), fill = TRUE)

    annotation[, `:=`(sample = sample, condition = unname(conditions[[sample]]))]

    peptides[[index]] <- annotation[, .(sample, condition, protein_id, id, candidate_proteoform_id,
      evidence_sequence, evidence_start, evidence_end, measured_fractions,
      imputed_signal_fraction, measured_support_known, eligible)]
  }

  condition_report <- data.table::rbindlist(reports, fill = TRUE)

  if (!nrow(condition_report)) {
    return(list(traces = traces_list, groups = data.table::data.table(),
      conditions = condition_report, peptides = data.table::rbindlist(peptides), config = params))
  }

  groups <- condition_report[, .(
    group_supported = any(condition_supported),
    supported_conditions = paste(sort(unique(condition[condition_supported])), collapse = ";")
  ), by = .(protein_id, candidate_proteoform_id)]

  groups[, partition_supported := all(group_supported) & .N >= 2L, by = protein_id]

  groups[, evidence_status := data.table::fifelse(partition_supported,
    "qualified_peptide_group_candidate", "exploratory_peptide_group")]

  groups[, primary_proteoform_id := data.table::fifelse(
    params$mode == "enforce" & !partition_supported,
    protein_id,
    candidate_proteoform_id
  )]

  output <- lapply(traces_list, function(native) {
    native$trace_annotation <- evidence_apply_membership(native$trace_annotation, groups)

    native
  })

  class(output) <- "tracesList"

  list(traces = output, groups = groups, conditions = condition_report,
    peptides = data.table::rbindlist(peptides), config = params)
}

evidence_apply_membership <- function(annotation, groups) {
  if (!nrow(groups)) {
    return(annotation)
  }

  annotation <- data.table::copy(annotation)

  annotation[, candidate_proteoform_id := as.character(proteoform_id)]

  matched <- match(annotation$candidate_proteoform_id, groups$candidate_proteoform_id)

  annotation[, evidence_status := groups$evidence_status[matched]]

  annotation[is.na(evidence_status), evidence_status := "protein_level"]

  annotation[!is.na(matched), proteoform_id := groups$primary_proteoform_id[matched[!is.na(matched)]]]

  collapsed <- annotation$candidate_proteoform_id != annotation$proteoform_id

  # Exporters and networks also consume count metadata. Keep these consistent
  # with the primary IDs while retaining the old evidence in the sidecars.
  count_columns <- intersect(
    c("n_proteoforms", "protein_n_quantifiable_proteoforms", "protein_n_quantifiable_proteoforms_after_filter"),
    names(annotation)
  )

  for (column in count_columns) {
    data.table::set(annotation, i = which(collapsed), j = column, value = 0L)
  }

  for (column in intersect(c("protein_quantifiable_proteoform_ids", "protein_quantifiable_proteoform_ids_after_filter"), names(annotation))) {
    data.table::set(annotation, i = which(collapsed), j = column, value = "")
  }

  annotation
}

write_proteoform_evidence_qc <- function(result, cfg) {
  if (result$config$mode == "off") {
    return(invisible(result))
  }

  for (name in c("groups", "conditions", "peptides")) {
    write_stage_table(
      cfg,
      paste0("proteoform_evidence_", name, ".tsv"),
      result[[name]]
    )
  }

  yaml::write_yaml(
    result$config,
    file.path(cfg$reports_dir, "proteoform_evidence_thresholds.yaml")
  )

  invisible(result)
}

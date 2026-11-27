quantify_protein_traces <- function(traces, cfg) {
  quantify_traces_list_topn_by_level(
    traces = traces,
    topN = cfg$protein_level_quantification$topN %||% cfg$protein_quantification$topN %||% 4,
    keep_less = cfg$protein_level_quantification$keep_less %||% cfg$protein_quantification$keep_less %||% TRUE,
    rm_decoys = cfg$protein_level_quantification$rm_decoys %||% cfg$protein_quantification$rm_decoys %||% TRUE,
    quantLevel = "protein_id",
    topN_selection_level = "protein_id",
    verbose = cfg$protein_level_quantification$verbose %||% cfg$protein_quantification$verbose %||% TRUE
  )
}


quantify_traces_list_topn_by_level <- function(
    traces,
    topN = 4,
    keep_less = TRUE,
    rm_decoys = TRUE,
    use_sibPepCorr = FALSE,
    use_repPepCorr = FALSE,
    full_intersect_only = FALSE,
    quantLevel = "proteoform_id",
    topN_selection_level = quantLevel,
    verbose = TRUE) {
  # For a single trace set, CCprofiler performs the native top-N selection.
  if (!inherits(traces, "tracesList")) {
    return(CCprofiler::proteinQuantification(
      traces,
      topN = topN,
      keep_less = keep_less,
      rm_decoys = rm_decoys,
      use_sibPepCorr = use_sibPepCorr,
      use_repPepCorr = use_repPepCorr,
      full_intersect_only = full_intersect_only,
      quantLevel = quantLevel,
      verbose = verbose
    ))
  }

  topN_selection_level <- topN_selection_level %||% quantLevel

  matching_axes <- length(unique(vapply(
    traces,
    function(one) paste(names(one$traces), collapse = "|"),
    character(1)
  ))) == 1L

  if (matching_axes && (identical(topN_selection_level, "protein_id") || identical(quantLevel, "protein_id"))) {
    return(CCprofiler::proteinQuantification(
      traces,
      topN = topN,
      keep_less = keep_less,
      rm_decoys = rm_decoys,
      use_sibPepCorr = use_sibPepCorr,
      use_repPepCorr = use_repPepCorr,
      full_intersect_only = full_intersect_only,
      quantLevel = quantLevel,
      verbose = verbose
    ))
  }

  eligible_peptide_traces <- traces

  if (isTRUE(rm_decoys)) {
    eligible_peptide_traces <- lapply(eligible_peptide_traces, remove_decoy_trace_rows)

    names(eligible_peptide_traces) <- names(traces)

    class(eligible_peptide_traces) <- "tracesList"
  }

  if (isTRUE(full_intersect_only)) {
    intersect_ids <- Reduce(
      intersect,
      lapply(eligible_peptide_traces, function(one_trace) as.character(one_trace$traces$id))
    )
    eligible_peptide_traces <- subset(eligible_peptide_traces, trace_subset_ids = intersect_ids)
  }

  example_annotation <- data.table::as.data.table(eligible_peptide_traces[[1]]$trace_annotation)
  if (!topN_selection_level %in% names(example_annotation)) {
    stop("topN_selection_level column not found in trace_annotation: ", topN_selection_level)
  }

  if (!quantLevel %in% names(example_annotation)) {
    stop("quantLevel column not found in trace_annotation: ", quantLevel)
  }

  # Preserve the existing bypass of shared ranking for topN above 100.
  if (topN > 100) {
    selected_peptide_traces <- eligible_peptide_traces
  } else {
    traces_integrated <- combine_discovery_traces(eligible_peptide_traces)

    integrated_annotation <- data.table::as.data.table(traces_integrated$trace_annotation)

    integrated_peptide_profiles <- data.table::as.data.table(traces_integrated$traces)

    if (!topN_selection_level %in% names(integrated_annotation)) {
      stop("topN_selection_level column not found after trace integration: ", topN_selection_level)
    }

    if (!"id" %in% names(integrated_annotation)) {
      stop("Integrated trace annotation is missing peptide `id`.")
    }

    if (!"id" %in% names(integrated_peptide_profiles)) {
      stop("Integrated trace profile table is missing peptide `id`.")
    }

    profile_cols <- setdiff(names(integrated_peptide_profiles), "id")
    peptide_table <- data.table::data.table(
      selection_group = as.character(integrated_annotation[[topN_selection_level]]),
      peptide_id = as.character(integrated_annotation$id)
    )
    peptide_table <- data.table::data.table(peptide_table, integrated_peptide_profiles[, profile_cols, with = FALSE])
    peptide_table <- peptide_table[!is.na(selection_group) & nzchar(selection_group)]
    peptide_table <- peptide_table[!is.na(peptide_id) & nzchar(peptide_id)]

    peptide_intensities <- data.table::melt(
      peptide_table,
      id.vars = c("selection_group", "peptide_id"),
      variable.name = "fraction_number",
      value.name = "intensity",
      variable.factor = FALSE
    )
    peptide_intensities[, intensity := suppressWarnings(as.numeric(intensity))]

    # Rank within each selection group over all discovery fractions.
    # Equal totals keep their original order.
    peptide_rank <- peptide_intensities[, .(
      peptide_intensity = sum(intensity, na.rm = TRUE)
    ), by = .(selection_group, peptide_id)]

    peptide_rank[, peptide_rank := rank(-peptide_intensity, ties.method = "first"), by = selection_group]

    selected_peptides <- unique(peptide_rank[peptide_rank <= topN]$peptide_id)
    if (length(selected_peptides) < 1) {
      stop("No peptides passed topN selection by ", topN_selection_level, ".")
    }

    if (isTRUE(verbose)) {
      message(
        "Selected ", length(selected_peptides), " peptide traces by topN = ", topN,
        " within ", data.table::uniqueN(peptide_rank$selection_group), " ",
        topN_selection_level, " groups before ", quantLevel, " quantification."
      )
    }

    selected_peptide_traces <- subset(
      eligible_peptide_traces,
      trace_subset_ids = selected_peptides
    )
  }

  abundance_traces <- lapply(selected_peptide_traces, function(one_trace) {
    CCprofiler::proteinQuantification(
      one_trace,
      topN = topN,
      keep_less = keep_less,
      rm_decoys = rm_decoys,
      use_sibPepCorr = use_sibPepCorr,
      use_repPepCorr = use_repPepCorr,
      full_intersect_only = FALSE,
      quantLevel = quantLevel,
      verbose = verbose
    )
  })

  names(abundance_traces) <- names(selected_peptide_traces)

  class(abundance_traces) <- "tracesList"

  abundance_traces
}

remove_decoy_trace_rows <- function(traces) {
  if (!"trace_annotation" %in% names(traces) || !"traces" %in% names(traces)) {
    return(traces)
  }

  ann <- data.table::as.data.table(traces$trace_annotation)
  if (!"protein_id" %in% names(ann)) {
    return(traces)
  }

  decoy_idx <- grep("^DECOY", as.character(ann$protein_id))
  if (length(decoy_idx) < 1) {
    return(traces)
  }

  traces$trace_annotation <- ann[-decoy_idx]
  traces$traces <- data.table::as.data.table(traces$traces)[-decoy_idx]
  traces
}

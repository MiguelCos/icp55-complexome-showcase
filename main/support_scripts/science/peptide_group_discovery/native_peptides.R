build_representative_peptide_traces <- function(pep_traces_raw, traces_integrated_start_end) {
  representative_traces <- subset(
    pep_traces_raw,
    trace_subset_ids = unique(traces_integrated_start_end$traces$id)
  )

  first_trace_name <- names(representative_traces)[1]
  common_names <- names(representative_traces[[first_trace_name]]$trace_annotation)[
    names(representative_traces[[first_trace_name]]$trace_annotation) %in%
      names(traces_integrated_start_end$trace_annotation)
  ]

  for (sample_name in names(representative_traces)) {
    representative_traces[[sample_name]]$trace_annotation <- merge(
      representative_traces[[sample_name]]$trace_annotation,
      traces_integrated_start_end$trace_annotation,
      by = common_names,
      all.x = TRUE,
      all.y = FALSE,
      sort = FALSE
    )
  }

  valid_pep_ids <- traces_integrated_start_end$trace_annotation[!is.na(PeptidePositionStart)]$id
  subset(representative_traces, trace_subset_ids = valid_pep_ids)
}

build_filtered_peptide_traces <- function(pep_traces_representative_peps) {
  pep_traces_mv <- CCprofiler::findMissingValues(
    pep_traces_representative_peps,
    bound_left = 1,
    bound_right = 1,
    consider_borders = TRUE
  )
  pep_traces_imp <- impute_missing_values_safe(pep_traces_mv, method = "spline")

  # A stretch must occur inside a native lane, never across condition borders.
  native_stretches <- lapply(pep_traces_imp, function(one) {
    CCprofiler::filterConsecutiveIdStretches(
      one,
      min_stretch_length = 3,
      remove_empty = TRUE
    )
  })

  class(native_stretches) <- "tracesList"

  pep_traces_cons_ids <- combine_discovery_traces(native_stretches)

  zero_var <- apply(CCprofiler::getIntensityMatrix(pep_traces_cons_ids), 1, var) > 0
  pep_traces_zero_var <- subset(pep_traces_cons_ids, trace_subset_ids = names(zero_var[zero_var]))
  pep_traces_cons_ids_multi_pep <- CCprofiler::filterSinglePeptideHits(pep_traces_zero_var)

  valid_peptides <- unique(pep_traces_cons_ids_multi_pep$trace_annotation$id)
  pep_traces_filtered <- lapply(pep_traces_imp, function(one_sample) {
    subset(one_sample, trace_subset_ids = valid_peptides)
  })
  class(pep_traces_filtered) <- "tracesList"
  pep_traces_filtered <- update_traces_fraction_safe(pep_traces_filtered)

  list(
    pep_traces_cons_ids = pep_traces_cons_ids,
    pep_traces_cons_ids_multi_pep = pep_traces_cons_ids_multi_pep,
    pep_traces_filtered = pep_traces_filtered
  )
}

build_peptide_traces_with_proteoform_annotations <- function(pep_traces_filtered, traces_location) {
  final_peptide_set <- unique(traces_location$trace_annotation$id)
  peptide_subset <- subset(pep_traces_filtered, trace_subset_ids = final_peptide_set)

  out <- lapply(peptide_subset, function(one_sample) {
    one_sample$trace_annotation <- one_sample$trace_annotation[, .(protein_id, id)]
    one_sample$trace_annotation <- merge(
      one_sample$trace_annotation,
      traces_location$trace_annotation,
      by = c("protein_id", "id"),
      sort = FALSE,
      all.x = TRUE,
      all.y = FALSE
    )
    one_sample
  })

  class(out) <- "tracesList"
  update_traces_fraction_safe(out)
}

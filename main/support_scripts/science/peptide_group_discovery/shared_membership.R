# This axis is only used for shared peptide discovery and intensity ranking.
# Native traces retain their own fraction annotations and MW calibration.
combine_discovery_traces <- function(traces_list) {
  if (length(traces_list) == 1L) return(data.table::copy(traces_list[[1L]]))

  annotation <- data.table::rbindlist(
    lapply(traces_list, function(one) one$trace_annotation),
    use.names = TRUE,
    fill = TRUE
  )

  annotation <- unique(annotation, by = "id")

  discovery <- lapply(traces_list, function(one) {
    one <- data.table::copy(one)

    one$trace_annotation <- annotation[match(one$traces$id, id)]

    one
  })

  class(discovery) <- "tracesList"

  combined <- CCprofiler::combineTracesMutiCond(discovery)

  combined$trace_annotation <- annotation[match(combined$traces$id, id)]

  combined
}

assert_matching_native_axes <- function(traces_list) {
  axes <- lapply(traces_list, function(one) one$fraction_annotation)

  reference <- axes[[1L]]

  for (axis in axes) {
    if (!identical(as.character(axis$id), as.character(reference$id))) {
      stop("Replicates within a condition must have matching native fraction axes.")
    }
    if ("molecular_weight" %in% names(reference) &&
        !isTRUE(all.equal(axis$molecular_weight, reference$molecular_weight))) {
      stop("Replicates within a condition must have matching MW calibration.")
    }
  }
  invisible(TRUE)
}

remove_outlier_peptides <- function(traces) {
  outlier_ids <- traces$trace_annotation[(n_proteoforms == 2) & (cluster == 100)]$id
  keep_ids <- traces$trace_annotation$id[!traces$trace_annotation$id %in% outlier_ids]
  subset(traces, trace_subset_ids = keep_ids)
}

filter_proteoforms_by_threshold <- function(traces, score_threshold = 0.1, adj_pval_cutoff = 0.1) {
  non_proteoform_proteins_score <- traces$trace_annotation[(n_proteoforms == 2) & (proteoform_score < score_threshold)]$protein_id
  non_proteoform_proteins_qval <- traces$trace_annotation[(n_proteoforms == 2) & (proteoform_score_pval_adj > adj_pval_cutoff)]$protein_id
  non_proteoform_proteins <- unique(c(non_proteoform_proteins_score, non_proteoform_proteins_qval))

  traces$trace_annotation[, n_proteoforms := ifelse(protein_id %in% non_proteoform_proteins, 0, n_proteoforms)]
  traces$trace_annotation[, proteoform_id := ifelse(n_proteoforms == 0, protein_id, proteoform_id)]
  traces
}

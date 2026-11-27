proteoform_entity_filter_cfg <- function(cfg) {
  params <- utils::modifyList(
    list(
      enabled = TRUE,
      min_relative_intensity_fraction = 0.01,
      min_total_intensity = NA_real_,
      min_peptides = 2L,
      rescue_low_abundance_if_semi_specific = FALSE,
      min_semi_specific_peptides_for_rescue = 2L,
      rescue_low_abundance_if_phosphorylated = TRUE,
      min_phosphopeptides_for_rescue = 1L,
      collapse_strategy = "collapse_protein_if_fewer_than_two_quantifiable",
      write_report = TRUE
    ),
    cfg$proteoform_entity_filter %||% list()
  )
  interest <- peptide_ptm_policy(cfg)$interest
  if (!is.null(interest) && !"21" %in% interest) {
    params$rescue_low_abundance_if_phosphorylated <- FALSE
  }
  params
}

proteoform_entity_is_semi_specific <- function(ann) {
  ann <- data.table::as.data.table(ann)
  out <- rep(FALSE, nrow(ann))
  if ("is_semi_specific" %in% names(ann)) {
    out <- out | tolower(as.character(ann$is_semi_specific)) %in% c("true", "1", "yes")
  }
  if ("cleavage_specificity_class" %in% names(ann)) {
    out <- out | grepl("semi", tolower(as.character(ann$cleavage_specificity_class)), fixed = TRUE)
  }
  if ("semi_specific_side" %in% names(ann)) {
    side <- tolower(as.character(ann$semi_specific_side))
    out <- out | (!is.na(side) & nzchar(side) & !side %in% c("none", "unknown"))
  }
  out
}

proteoform_entity_is_phosphorylated <- function(ann) {
  ann <- data.table::as.data.table(ann)
  out <- rep(FALSE, nrow(ann))
  if ('has_phosphorylation' %in% names(ann)) {
    out <- out | representative_truthy(ann$has_phosphorylation)
  }
  for (col in intersect(c('identified_ptm_summary', 'modified_sequence', 'peptide_id'), names(ann))) {
    out <- out | grepl('phosph|unimod:21', as.character(ann[[col]]), ignore.case = TRUE)
  }
  out
}

proteoform_entity_collapse_unique <- function(x, sep = ";") {
  x <- sort(unique(as.character(x)))
  x <- x[!is.na(x) & nzchar(x)]
  paste(x, collapse = sep)
}

proteoform_entity_filter_one_trace <- function(traces, cfg = list(), sample_name = "sample") {
  params <- proteoform_entity_filter_cfg(cfg)
  ann <- data.table::as.data.table(traces$trace_annotation)
  trace_dt <- data.table::as.data.table(traces$traces)

  if (!isTRUE(params$enabled) || nrow(ann) < 1 || nrow(trace_dt) < 1 ||
      !"protein_id" %in% names(ann) || !"id" %in% names(ann) || !"id" %in% names(trace_dt)) {
    return(list(traces = traces, report = data.table::data.table(), summary = data.table::data.table()))
  }

  if (!"proteoform_id" %in% names(ann)) {
    ann[, proteoform_id := as.character(protein_id)]
  }

  ann[, .row_id_for_relevance := seq_len(.N)]
  ann[, protein_id := as.character(protein_id)]
  ann[, proteoform_id := as.character(proteoform_id)]
  ann[, proteoform_id_original := as.character(proteoform_id)]
  ann[is.na(proteoform_id_original) | !nzchar(proteoform_id_original), proteoform_id_original := protein_id]

  profile_cols <- setdiff(names(trace_dt), "id")
  if (length(profile_cols) < 1) {
    ann[, `:=`(
      proteoform_relevance_class = "protein_level",
      proteoform_relevance_action = "kept_no_profile_columns",
      proteoform_relevance_reason = "no_profile_columns_available",
      proteoform_intensity_fraction = NA_real_,
      proteoform_total_intensity = NA_real_,
      protein_total_intensity = NA_real_,
      proteoform_n_peptides = NA_integer_,
      proteoform_n_semi_specific_peptides = NA_integer_,
      proteoform_n_phosphopeptides = NA_integer_,
      protein_n_candidate_proteoforms = NA_integer_,
      protein_n_quantifiable_proteoforms = NA_integer_,
      protein_quantifiable_proteoform_ids = NA_character_,
      protein_has_low_abundance_proteoform = FALSE
    )]
    ann[, .row_id_for_relevance := NULL]
    traces$trace_annotation <- ann
    return(list(traces = traces, report = data.table::data.table(), summary = data.table::data.table()))
  }

  profile_matrix <- as.matrix(trace_dt[, profile_cols, with = FALSE])
  suppressWarnings(storage.mode(profile_matrix) <- "numeric")
  trace_row_totals <- rowSums(profile_matrix, na.rm = TRUE)
  if (nrow(trace_dt) == nrow(ann) && identical(as.character(trace_dt$id), as.character(ann$id))) {
    ann[, peptide_total_intensity := trace_row_totals]
  } else {
    trace_totals <- data.table::data.table(
      id = as.character(trace_dt$id),
      peptide_total_intensity = trace_row_totals
    )
    trace_totals <- trace_totals[, .(
      peptide_total_intensity = {
        value <- peptide_total_intensity
        value <- value[is.finite(value)]
        if (length(value) < 1) NA_real_ else max(value, na.rm = TRUE)
      }
    ), by = id]
    idx <- match(as.character(ann$id), trace_totals$id)
    ann[, peptide_total_intensity := trace_totals$peptide_total_intensity[idx]]
  }
  ann[is.na(peptide_total_intensity), peptide_total_intensity := 0]
  ann[, is_semi_specific_for_relevance := proteoform_entity_is_semi_specific(.SD)]
  ann[, is_phosphorylated_for_relevance := proteoform_entity_is_phosphorylated(.SD)]
  ann[, proteoform_is_candidate := proteoform_id_original != protein_id & !grepl("_0$", proteoform_id_original)]

  stats <- ann[, .(
    proteoform_total_intensity = sum(peptide_total_intensity, na.rm = TRUE),
    proteoform_n_peptides = data.table::uniqueN(id),
    proteoform_n_semi_specific_peptides = data.table::uniqueN(id[is_semi_specific_for_relevance %in% TRUE]),
    proteoform_n_phosphopeptides = data.table::uniqueN(id[is_phosphorylated_for_relevance %in% TRUE])
  ), by = .(protein_id, proteoform_id_original)]

  stats[, proteoform_is_candidate := proteoform_id_original != protein_id & !grepl("_0$", proteoform_id_original)]
  stats[, protein_total_intensity := sum(proteoform_total_intensity, na.rm = TRUE), by = protein_id]
  stats[, proteoform_intensity_fraction := data.table::fifelse(
    is.finite(protein_total_intensity) & protein_total_intensity > 0,
    proteoform_total_intensity / protein_total_intensity,
    NA_real_
  )]

  min_relative <- as.numeric(params$min_relative_intensity_fraction %||% 0.01)
  min_total <- suppressWarnings(as.numeric(params$min_total_intensity %||% NA_real_))
  min_peptides <- as.integer(params$min_peptides %||% 2L)
  min_semi_rescue <- as.integer(params$min_semi_specific_peptides_for_rescue %||% 2L)
  min_phospho_rescue <- as.integer(params$min_phosphopeptides_for_rescue %||% 1L)

  stats[, passes_relative_intensity := !proteoform_is_candidate |
    (is.finite(proteoform_intensity_fraction) & proteoform_intensity_fraction >= min_relative)]
  stats[, passes_total_intensity := !proteoform_is_candidate |
    (!is.finite(min_total) | proteoform_total_intensity >= min_total)]
  stats[, passes_peptide_count := !proteoform_is_candidate | proteoform_n_peptides >= min_peptides]
  stats[, passes_semi_specific_rescue := isTRUE(params$rescue_low_abundance_if_semi_specific) &
    proteoform_is_candidate &
    proteoform_n_semi_specific_peptides >= min_semi_rescue]
  stats[, passes_phosphopeptide_rescue := isTRUE(params$rescue_low_abundance_if_phosphorylated) &
    proteoform_is_candidate &
    proteoform_n_phosphopeptides >= min_phospho_rescue]
  stats[, proteoform_quantifiable_before_collapse := proteoform_is_candidate &
    ((passes_relative_intensity & passes_total_intensity & passes_peptide_count) |
       passes_semi_specific_rescue | passes_phosphopeptide_rescue)]

  protein_status <- stats[, .(
    protein_n_candidate_proteoforms = sum(proteoform_is_candidate, na.rm = TRUE),
    protein_n_quantifiable_proteoforms = sum(proteoform_quantifiable_before_collapse, na.rm = TRUE),
    protein_quantifiable_proteoform_ids = proteoform_entity_collapse_unique(proteoform_id_original[proteoform_quantifiable_before_collapse]),
    protein_has_low_abundance_proteoform = any(proteoform_is_candidate & !proteoform_quantifiable_before_collapse, na.rm = TRUE)
  ), by = protein_id]

  stats <- merge(stats, protein_status, by = "protein_id", all.x = TRUE, sort = FALSE)
  stats[, collapse_due_low_abundance := proteoform_is_candidate & !proteoform_quantifiable_before_collapse]
  stats[, collapse_due_fewer_than_two_quantifiable := proteoform_is_candidate &
    proteoform_quantifiable_before_collapse &
    protein_n_quantifiable_proteoforms < 2]

  strategy <- as.character(params$collapse_strategy %||% "collapse_protein_if_fewer_than_two_quantifiable")
  stats[, proteoform_should_collapse := FALSE]
  if (identical(strategy, "collapse_low_abundance_only")) {
    stats[, proteoform_should_collapse := collapse_due_low_abundance]
  } else if (identical(strategy, "keep_quantifiable_even_if_single")) {
    stats[, proteoform_should_collapse := collapse_due_low_abundance]
  } else {
    stats[, proteoform_should_collapse := collapse_due_low_abundance | collapse_due_fewer_than_two_quantifiable]
  }

  stats[, proteoform_relevance_class := data.table::fcase(
    !proteoform_is_candidate, "protein_level",
    collapse_due_low_abundance, "low_abundance_proteoform_evidence",
    proteoform_should_collapse, "collapsed_to_parent_protein",
    proteoform_quantifiable_before_collapse, "quantifiable_proteoform",
    default = "low_abundance_proteoform_evidence"
  )]
  stats[, proteoform_relevance_action := data.table::fcase(
    !proteoform_is_candidate, "keep_as_protein_level",
    collapse_due_low_abundance, "collapse_to_parent_low_abundance",
    proteoform_should_collapse, "collapse_to_parent_fewer_than_two_quantifiable",
    default = "keep_as_quantifiable_proteoform"
  )]
  stats[, proteoform_relevance_reason := data.table::fcase(
    !proteoform_is_candidate, "not_a_candidate_proteoform",
    collapse_due_low_abundance & !passes_relative_intensity, "below_relative_intensity_threshold",
    collapse_due_low_abundance & !passes_total_intensity, "below_total_intensity_threshold",
    collapse_due_low_abundance & !passes_peptide_count, "below_min_peptide_count",
    proteoform_should_collapse, "protein_has_fewer_than_two_quantifiable_proteoforms",
    default = "passes_entity_relevance_filter"
  )]

  ann <- merge(
    ann,
    stats[, .(
      protein_id,
      proteoform_id_original,
      proteoform_relevance_class,
      proteoform_relevance_action,
      proteoform_relevance_reason,
      proteoform_intensity_fraction,
      proteoform_total_intensity,
      protein_total_intensity,
      proteoform_n_peptides,
      proteoform_n_semi_specific_peptides,
      proteoform_n_phosphopeptides,
      proteoform_quantifiable_before_collapse,
      protein_n_candidate_proteoforms,
      protein_n_quantifiable_proteoforms,
      protein_quantifiable_proteoform_ids,
      protein_has_low_abundance_proteoform,
      proteoform_should_collapse
    )],
    by = c("protein_id", "proteoform_id_original"),
    all.x = TRUE,
    sort = FALSE
  )

  ann[proteoform_should_collapse %in% TRUE, proteoform_id := protein_id]
  ann[, proteoform_should_collapse := NULL]
  ann[is.na(proteoform_relevance_class), proteoform_relevance_class := "protein_level"]
  ann[is.na(proteoform_relevance_action), proteoform_relevance_action := "keep_as_protein_level"]
  ann[is.na(proteoform_relevance_reason), proteoform_relevance_reason := "not_a_candidate_proteoform"]

  final_counts <- ann[proteoform_id != protein_id & !grepl("_0$", proteoform_id), .(
    protein_n_quantifiable_proteoforms_after_filter = data.table::uniqueN(proteoform_id),
    protein_quantifiable_proteoform_ids_after_filter = proteoform_entity_collapse_unique(proteoform_id)
  ), by = protein_id]
  ann <- merge(ann, final_counts, by = "protein_id", all.x = TRUE, sort = FALSE)
  ann[is.na(protein_n_quantifiable_proteoforms_after_filter), protein_n_quantifiable_proteoforms_after_filter := 0L]
  ann[is.na(protein_quantifiable_proteoform_ids_after_filter), protein_quantifiable_proteoform_ids_after_filter := ""]

  if ("n_proteoforms" %in% names(ann)) {
    ann[, n_proteoforms := data.table::fifelse(
      proteoform_id != protein_id & !grepl("_0$", proteoform_id),
      as.integer(protein_n_quantifiable_proteoforms_after_filter),
      0L
    )]
  }

  data.table::setorder(ann, .row_id_for_relevance)
  ann[, c(".row_id_for_relevance", "peptide_total_intensity", "is_semi_specific_for_relevance", "is_phosphorylated_for_relevance", "proteoform_is_candidate") := NULL]
  traces$trace_annotation <- ann

  report <- stats[, .(
    sample = sample_name,
    protein_id,
    proteoform_id_original,
    proteoform_is_candidate,
    proteoform_relevance_class,
    proteoform_relevance_action,
    proteoform_relevance_reason,
    proteoform_intensity_fraction,
    proteoform_total_intensity,
    protein_total_intensity,
    proteoform_n_peptides,
      proteoform_n_semi_specific_peptides,
      proteoform_n_phosphopeptides,
      proteoform_quantifiable_before_collapse,
    protein_n_candidate_proteoforms,
    protein_n_quantifiable_proteoforms,
    protein_quantifiable_proteoform_ids,
    protein_has_low_abundance_proteoform,
    min_relative_intensity_fraction = min_relative,
    min_total_intensity = min_total,
    min_peptides = min_peptides,
    collapse_strategy = strategy
  )]

  summary <- report[, .(
    n_proteins = data.table::uniqueN(protein_id),
    n_candidate_proteoforms = sum(proteoform_is_candidate, na.rm = TRUE),
    n_quantifiable_proteoforms_before_collapse = sum(proteoform_quantifiable_before_collapse, na.rm = TRUE),
    n_quantifiable_proteoforms_after_filter = data.table::uniqueN(proteoform_id_original[
      proteoform_relevance_class == "quantifiable_proteoform"
    ]),
    n_low_abundance_proteoforms = sum(proteoform_relevance_class == "low_abundance_proteoform_evidence", na.rm = TRUE),
    n_collapsed_quantifiable_singletons = sum(proteoform_relevance_class == "collapsed_to_parent_protein", na.rm = TRUE),
    n_proteins_with_two_or_more_quantifiable = data.table::uniqueN(protein_id[protein_n_quantifiable_proteoforms >= 2])
  ), by = sample]

  list(traces = traces, report = report, summary = summary)
}

apply_proteoform_entity_relevance_filter <- function(traces_list, cfg = list()) {
  if (!inherits(traces_list, "tracesList")) {
    traces_list <- structure(list(sample = traces_list), class = "tracesList")
  }

  sample_names <- names(traces_list)
  if (is.null(sample_names) || any(!nzchar(sample_names))) {
    sample_names <- paste0("sample_", seq_along(traces_list))
  }

  filtered <- vector("list", length(traces_list))
  reports <- vector("list", length(traces_list))
  summaries <- vector("list", length(traces_list))
  for (i in seq_along(traces_list)) {
    one <- proteoform_entity_filter_one_trace(traces_list[[i]], cfg, sample_names[[i]])
    filtered[[i]] <- one$traces
    reports[[i]] <- one$report
    summaries[[i]] <- one$summary
  }
  names(filtered) <- names(traces_list)
  class(filtered) <- "tracesList"

  list(
    traces = filtered,
    report = data.table::rbindlist(reports, fill = TRUE),
    summary = data.table::rbindlist(summaries, fill = TRUE),
    config = proteoform_entity_filter_cfg(cfg)
  )
}

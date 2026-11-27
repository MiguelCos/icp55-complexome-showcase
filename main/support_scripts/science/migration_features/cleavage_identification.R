# Keep identification evidence keyed to the original peptide before PTM pooling.
# Search adapters can collapse several retained spectra/precursors per file.
# Their extrema are descriptive metadata; they are not peptide-level FDR tests.
cleavage_identification <- function(inventory, search, annotation, design, cfg) {
  keys <- c("protein_id", "peptide_id")
  search <- data.table::as.data.table(search)[filename %in% design$filename]
  analysis <- if ("analysis_peptide_id" %in% names(search)) search$analysis_peptide_id else search$peptide_id
  analysis <- data.table::fcoalesce(as.character(analysis), as.character(search$peptide_id))

  map <- unique(data.table::data.table(protein_id = search$protein_id,
    source_peptide_id = search$peptide_id, peptide_id = analysis, source_engine = search$source_engine))
  description <- map[, .(source_peptide_ids = paste(sort(unique(source_peptide_id)), collapse = ";"),
    n_source_peptides = data.table::uniqueN(source_peptide_id),
    id_score_source = paste(sort(unique(source_engine)), collapse = ";")), by = keys]

  for (field in c("source_peptide_ids", "n_source_peptides", "id_score_source")) {
    inventory[description, on = keys, (field) := get(paste0("i.", field))]
  }

  # One evidence row per supplied metric on a native source-peptide/file row.
  rows <- list()
  append_metric <- function(column, metric, vendor_field, scope, engine_rows) {
    if (!column %in% names(search)) return()
    idx <- which(engine_rows & is.finite(search[[column]]))
    if (!length(idx)) return()
    rows[[length(rows) + 1L]] <<- data.table::data.table(
      protein_id = search$protein_id[idx], peptide_id = analysis[idx],
      source_peptide_id = search$peptide_id[idx], source_engine = search$source_engine[idx],
      source_file = search$source_file[idx], filename = search$filename[idx],
      source_field = vendor_field, source_scope = scope, metric = metric, value = search[[column]][idx]
    )
  }

  frag <- search$source_engine %in% "FragPipe"
  dia <- grepl("^DIA-NN", search$source_engine)
  pcp <- search$source_engine %in% "existing_pcp"
  frag_scope <- "retained FragPipe PSMs summarized within source peptide and file"
  dia_scope <- "retained DIA-NN precursor rows summarized within source peptide and file"
  pcp_scope <- "supplied PCP row summarized within source peptide and file; original search level unspecified"

  append_metric("q_value", "q_value", cfg$fragpipe$q_value_column %||% "Qvalue", frag_scope, frag)
  append_metric("confidence", "probability", cfg$fragpipe$probability_column %||% "Probability", frag_scope, frag)
  append_metric("posterior_error_probability", "pep", cfg$fragpipe$pep_column %||% "Posterior Error Probability", frag_scope, frag)
  append_metric("q_value", "q_value", cfg$conversion$q_value_column %||% "Q.Value", dia_scope, dia)
  append_metric("posterior_error_probability", "pep", cfg$conversion$pep_column %||% "PEP", dia_scope, dia)
  append_metric("search_id_q_value", "q_value", cfg$existing_pcp$q_value_column %||% "q_value", pcp_scope, pcp)
  append_metric("search_id_pep", "pep", cfg$existing_pcp$pep_column %||% "posterior_error_probability", pcp_scope, pcp)
  append_metric("search_id_confidence", "confidence", cfg$existing_pcp$confidence_column %||% "confidence", pcp_scope, pcp)

  # Optional external trace annotations sometimes supply a peptide or PSM metric
  # separately. Preserve that stated level; do not substitute peak or DA q values.
  annotation_fields <- c(psm_q_value = "q_value", peptide_q_value = "q_value", precursor_q_value = "q_value",
    posterior_error_probability = "pep", psm_probability = "probability", identification_confidence = "confidence")
  for (field in intersect(names(annotation_fields), names(annotation))) {
    values <- suppressWarnings(as.numeric(annotation[[field]]))
    active <- which(is.finite(values))
    if (!length(active)) next
    ann <- unique(data.table::data.table(
      protein_id = annotation$protein_id[active], source_peptide_id = annotation$peptide_id[active],
      value = values[active], metric = annotation_fields[[field]], source_field = field,
      source_scope = "supplied native peptide trace annotation", filename = NA_character_,
      source_file = cfg$paths$trace_annotation %||% "trace_annotation_enriched"
    ))
    rows[[length(rows) + 1L]] <- merge(ann, map, by = c("protein_id", "source_peptide_id"))
  }

  empty <- data.table::data.table(protein_id = character(), peptide_id = character(), source_peptide_id = character(),
    source_engine = character(), source_file = character(), filename = character(), source_field = character(),
    source_scope = character(), metric = character(), value = numeric())
  scores <- data.table::rbindlist(c(list(empty), rows), use.names = TRUE)
  scores <- scores[inventory[, ..keys], on = keys, nomatch = NULL]

  inventory[, `:=`(id_score_scope = NA_character_, id_q_value_min = NA_real_, id_pep_min = NA_real_, id_probability_max = NA_real_,
    id_confidence_max = NA_real_, id_scored_rows = 0L, id_score_status = "identification score unavailable")]
  if (nrow(scores)) {
    observations <- unique(scores[, .(protein_id, peptide_id, source_peptide_id, filename, source_file, source_scope)])
    counts <- observations[, .(n = .N, scope = paste(sort(unique(source_scope)), collapse = "; ")), by = keys]
    inventory[counts, on = keys, `:=`(id_scored_rows = i.n, id_score_scope = i.scope, id_score_status = "source score supplied")]
    metrics <- c(q_value = "id_q_value_min", pep = "id_pep_min", probability = "id_probability_max", confidence = "id_confidence_max")
    for (kind in intersect(names(metrics), unique(scores$metric))) {
      summaries <- scores[metric == kind, .(summary = if (kind %in% c("probability", "confidence")) max(value) else min(value)), by = keys]
      inventory[summaries, on = keys, (metrics[[kind]]) := i.summary]
    }
  }
  list(inventory = inventory[], scores = scores[])
}

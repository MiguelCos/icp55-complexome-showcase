#!/usr/bin/env Rscript

required_packages <- c("shiny", "data.table", "ggplot2", "DT")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  cat("explorer_modified_peptide_evidence_skipped missing packages:", paste(missing_packages, collapse = ","), "\n")
  quit(save = "no", status = 0)
}

app_env <- new.env(parent = globalenv())
sys.source(file.path("main", "apps", "ccprofiler_explorer", "app.R"), envir = app_env)

peptides <- data.table::data.table(
  peptide_id = c("QQYS(UniMod:21)IQAK", "AAAA"),
  peptide_sequence = c("QQYSIQAK", "AAAA"),
  modified_sequence = c("QQYSIQAK", "AAAA"),
  raw_search_intensity_sum = c(100, 50),
  normalized_loess_intensity_sum = c(10, 5),
  ccprofiler_trace_intensity_sum = c(8, 4),
  raw_q_value_min = c(0.001, 0.002),
  identified_ptm_summary = c("Phospho S4", NA_character_)
)

display <- app_env$profile_click_evidence_display(peptides)
phospho <- display[grepl("UniMod:21", modified_sequence, fixed = TRUE)]
if (nrow(phospho) != 1L || phospho$modified_sequence != "QQYS(UniMod:21)IQAK") {
  stop("Explorer fraction evidence did not retain the search-modified peptide label.")
}

plot_data <- app_env$profile_click_evidence_plot_data(peptides)
if (!any(plot_data$modified_sequence == "QQYS(UniMod:21)IQAK")) {
  stop("Explorer fraction-evidence plot data did not retain the modified peptide label.")
}

cat("explorer_modified_peptide_evidence_ok\n")

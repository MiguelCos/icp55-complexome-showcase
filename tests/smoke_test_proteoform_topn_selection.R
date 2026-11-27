suppressPackageStartupMessages({
  library(data.table)
  library(CCprofiler)
})

main_dir <- normalizePath(file.path(getwd(), "main"), winslash = "/", mustWork = TRUE)
source(file.path(main_dir, "support_scripts", "pipeline_utils.R"), local = FALSE)

make_toy_traces <- function(sample_name) {
  trace_ids <- c("pf1_pep_a", "pf1_pep_b", "pf2_pep_a", "pf2_pep_b", "pf2_pep_c", "pf2_pep_d")
  trace_dt <- data.table(
    `1` = c(10, 8, 100, 90, 80, 70),
    `2` = c(12, 9, 110, 95, 85, 75),
    `3` = c(9, 7, 105, 92, 82, 72),
    id = trace_ids
  )
  trace_annotation <- data.table(
    id = trace_ids,
    protein_id = "P1",
    proteoform_id = c("P1_1", "P1_1", "P1_2", "P1_2", "P1_2", "P1_2")
  )
  fraction_annotation <- data.table(
    filename = paste0(sample_name, "_F", 1:3),
    id = 1:3
  )
  one <- list(
    traces = trace_dt,
    trace_type = "peptide",
    trace_annotation = trace_annotation,
    fraction_annotation = fraction_annotation
  )
  class(one) <- "traces"
  one
}

toy <- list(sample_a = make_toy_traces("sample_a"))
class(toy) <- "tracesList"

quantified <- quantify_traces_list_topn_by_level(
  toy,
  topN = 2,
  keep_less = TRUE,
  rm_decoys = TRUE,
  quantLevel = "proteoform_id",
  topN_selection_level = "proteoform_id",
  verbose = FALSE
)

ann <- as.data.table(quantified$sample_a$trace_annotation)
observed <- sort(as.character(ann$proteoform_id))
expected <- c("P1_1", "P1_2")

if (!identical(observed, expected)) {
  stop(
    "Expected topN selection to retain both proteoforms. Observed: ",
    paste(observed, collapse = ", ")
  )
}

pf1_peptides <- ann[proteoform_id == "P1_1", quant_peptides_used]
if (!grepl("pf1_pep_a", pf1_peptides, fixed = TRUE) || !grepl("pf1_pep_b", pf1_peptides, fixed = TRUE)) {
  stop("Expected P1_1 quantification to use its own top peptides.")
}

cat("proteoform topN selection smoke test passed\n")

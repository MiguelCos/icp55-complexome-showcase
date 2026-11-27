suppressPackageStartupMessages({
  library(data.table)
})

main_dir <- normalizePath(file.path(getwd(), "main"), winslash = "/", mustWork = TRUE)
source(file.path(main_dir, "support_scripts", "pipeline_utils.R"), local = FALSE)

toy_traces <- data.table(
  id = c("p1_low_a", "p1_low_b", "p1_high_a", "p1_high_b", "p2_a1", "p2_a2", "p2_b1", "p2_b2"),
  `1` = c(0.1, 0.1, 100, 90, 60, 55, 70, 65),
  `2` = c(0.2, 0.1, 110, 95, 62, 57, 72, 66),
  `3` = c(0.1, 0.1, 105, 92, 59, 54, 71, 67)
)

toy_ann <- data.table(
  id = toy_traces$id,
  protein_id = c(rep("P1", 4), rep("P2", 4)),
  proteoform_id = c("P1_1", "P1_1", "P1_2", "P1_2", "P2_1", "P2_1", "P2_2", "P2_2"),
  peptide_sequence = toy_traces$id,
  is_semi_specific = FALSE,
  n_proteoforms = 2L
)

one <- list(
  traces = toy_traces,
  trace_annotation = toy_ann,
  fraction_annotation = data.table(id = 1:3)
)
class(one) <- "traces"
toy_list <- list(sample_a = one)
class(toy_list) <- "tracesList"

cfg <- list(
  proteoform_entity_filter = list(
    enabled = TRUE,
    min_relative_intensity_fraction = 0.01,
    min_peptides = 2L,
    rescue_low_abundance_if_semi_specific = FALSE,
    collapse_strategy = "collapse_protein_if_fewer_than_two_quantifiable",
    write_report = FALSE
  )
)

filtered <- apply_proteoform_entity_relevance_filter(toy_list, cfg)
ann <- as.data.table(filtered$traces$sample_a$trace_annotation)
report <- as.data.table(filtered$report)

p1_final_ids <- sort(unique(as.character(ann[protein_id == "P1"]$proteoform_id)))
if (!identical(p1_final_ids, "P1")) {
  stop("Expected P1 low/singleton proteoform evidence to collapse to protein-level. Observed: ", paste(p1_final_ids, collapse = ", "))
}

p1_low_class <- report[protein_id == "P1" & proteoform_id_original == "P1_1", unique(proteoform_relevance_class)]
if (!identical(p1_low_class, "low_abundance_proteoform_evidence")) {
  stop("Expected P1_1 to be labeled low_abundance_proteoform_evidence.")
}

p1_high_class <- report[protein_id == "P1" & proteoform_id_original == "P1_2", unique(proteoform_relevance_class)]
if (!identical(p1_high_class, "collapsed_to_parent_protein")) {
  stop("Expected P1_2 to collapse because fewer than two quantifiable proteoforms remain.")
}

p2_final_ids <- sort(unique(as.character(ann[protein_id == "P2"]$proteoform_id)))
if (!identical(p2_final_ids, c("P2_1", "P2_2"))) {
  stop("Expected P2 proteoforms to remain resolved. Observed: ", paste(p2_final_ids, collapse = ", "))
}

p2_classes <- sort(unique(report[protein_id == "P2"]$proteoform_relevance_class))
if (!identical(p2_classes, "quantifiable_proteoform")) {
  stop("Expected P2 proteoforms to be quantifiable_proteoform.")
}

cat("proteoform entity relevance filter smoke test passed\n")

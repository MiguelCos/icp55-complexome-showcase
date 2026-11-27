suppressPackageStartupMessages({
  library(data.table)
})

support_dir <- file.path("main", "support_scripts")

source(file.path(support_dir, "pipeline_utils.R"))
source(file.path(support_dir, "science", "networks", "interaction_feature_scoring.R"))

tmp_dir <- tempdir()

go_file <- file.path(tmp_dir, "toy_go_annotations.tsv")

reference_file <- file.path(tmp_dir, "toy_expected_complexes.tsv")

fwrite(
  data.table(
    protein_id = c("P1", "P2", "P3"),
    gene_name = c("a", "b", "c"),
    go_annotation = c("GO:0000001", "GO:0000001", "GO:0000002")
  ),
  go_file,
  sep = "\t"
)

fwrite(
  data.table(
    complex_id = c("ref_1", "ref_1", "ref_2", "ref_2"),
    complex_name = c("Reference AB", "Reference AB", "Reference AC", "Reference AC"),
    protein_id = c("P1", "P2", "P1", "P3"),
    gene_name = c("a", "b", "a", "c")
  ),
  reference_file,
  sep = "\t"
)

toy_complexes <- list(
  summary = data.table(
    complex_id = c("cand_ab", "cand_ac", "cand_ad"),
    n_entities = 2L,
    n_edges = 1L
  ),
  members = data.table(
    complex_id = rep(c("cand_ab", "cand_ac", "cand_ad"), each = 2L),
    entity_id = c("P1", "P2", "P1", "P3", "P1", "P4"),
    protein_id = c("P1", "P2", "P1", "P3", "P1", "P4"),
    gene_name = c("a", "b", "a", "c", "a", "d"),
    complex_calling_mode = "connected_component"
  ),
  edges = data.table(
    complex_id = c("cand_ab", "cand_ac", "cand_ad"),
    entity_id_a = "P1",
    entity_id_b = c("P2", "P3", "P4")
  )
)

cfg <- list(root_dir = tmp_dir, config_dir = tmp_dir, main_dir = tmp_dir)

# Primary candidate assignments and edges survive each optional QC outcome.
check_primary_complexes <- function(result, input = toy_complexes) {
  primary_summary <- result$summary[, names(input$summary), with = FALSE]

  primary_members <- result$members[, names(input$members), with = FALSE]

  stopifnot(
    fsetequal(primary_summary, input$summary),
    fsetequal(primary_members, input$members),
    nrow(primary_members) == nrow(input$members),
    identical(result$edges, input$edges)
  )
}

# The runtime and the published template both require explicit GO opt-in.
template <- yaml::read_yaml(file.path("main", "config", "pipeline_config_template.yaml"))

default_qc <- interaction_cfg(cfg)$candidate_complex_grouping$biological_qc

template_qc <- template$interaction_scoring$candidate_complex_grouping$biological_qc

stopifnot(
  identical(default_qc$go_semantic_similarity$enabled, FALSE),
  identical(template_qc$go_semantic_similarity$enabled, FALSE)
)

default_qc$go_semantic_similarity$annotation_file <- go_file

default_qc$known_complex_overlap$reference_file <- reference_file

default_result <- interaction_apply_complex_biological_qc(toy_complexes, default_qc, cfg)

check_primary_complexes(default_result)
stopifnot(
  identical(nrow(default_result$go_similarity), 0L),
  identical(nrow(default_result$go_filtered_summary), 0L),
  identical(nrow(default_result$go_filtered_members), 0L),
  default_result$summary[complex_id == "cand_ab", known_complex_best_jaccard] == 1
)

# An explicit request without an annotation file leaves GO unavailable.
qc_params <- list(
  enabled = TRUE,
  go_semantic_similarity = list(
    enabled = TRUE,
    method = "go_term_jaccard",
    threshold = 0.8,
    min_annotated_members = 2L,
    annotation_file = go_file,
    id_column = "protein_id",
    gene_column = "gene_name",
    go_columns = "go_annotation",
    use_go_ancestors_if_available = FALSE
  ),
  known_complex_overlap = list(
    enabled = TRUE,
    reference_file = reference_file,
    min_reference_members = 2L,
    min_jaccard_to_flag = 0.2,
    top_n_per_complex = 3L
  )
)

missing_qc <- qc_params

missing_qc$go_semantic_similarity$annotation_file <- file.path(tmp_dir, "absent_annotations.tsv")

# An explicit annotation path takes precedence over a usable project table.
project_cfg <- cfg

project_cfg$paths$protein_annotation <- go_file

missing_result <- interaction_apply_complex_biological_qc(toy_complexes, missing_qc, project_cfg)

check_primary_complexes(missing_result)
stopifnot(
  identical(unique(missing_result$summary$go_similarity_status), "missing_go_annotation_file"),
  identical(unique(missing_result$members$go_member_qc_action), "go_not_available"),
  identical(nrow(missing_result$go_similarity), 0L),
  identical(nrow(missing_result$go_filtered_summary), 0L),
  identical(nrow(missing_result$go_filtered_members), 0L)
)

# AB shares its only GO term; AC has disjoint terms; AD has one annotated member.
out <- interaction_apply_complex_biological_qc(toy_complexes, qc_params, cfg)

check_primary_complexes(out)
stopifnot(
  nrow(out$go_similarity) == 2L,
  identical(out$go_similarity[complex_id == "cand_ab", go_similarity], 1),
  identical(out$go_similarity[complex_id == "cand_ac", go_similarity], 0),
  identical(out$summary[complex_id == "cand_ab", go_qc_action], "pass_go_similarity"),
  identical(out$summary[complex_id == "cand_ac", go_qc_action], "review_low_go_similarity"),
  all(out$members[complex_id == "cand_ac", go_member_qc_action] == "exclude_low_go_similarity"),
  identical(out$summary[complex_id == "cand_ad", go_similarity_status], "insufficient_annotated_members"),
  identical(out$members[complex_id == "cand_ad" & entity_id == "P1", go_member_qc_action], "insufficient_member_similarity"),
  identical(out$members[complex_id == "cand_ad" & entity_id == "P4", go_member_qc_action], "go_not_available"),
  identical(out$go_filtered_summary$parent_complex_id, "cand_ab"),
  identical(out$go_filtered_summary$n_entities, 2L),
  setequal(out$go_filtered_members$entity_id, c("P1", "P2")),
  nrow(out$known_complex_overlap) >= 2L,
  out$summary[complex_id == "cand_ab", known_complex_best_jaccard] == 1
)

# With no GO file selected, the project protein annotation supplies the same terms.
project_qc <- qc_params

project_qc$go_semantic_similarity$annotation_file <- NULL

project_result <- interaction_apply_complex_biological_qc(toy_complexes, project_qc, project_cfg)

stopifnot(
  fsetequal(project_result$go_similarity, out$go_similarity),
  identical(project_result$go_filtered_summary$parent_complex_id, "cand_ab")
)

# A GOSemSim request without an organism database can still return the primary groups.
semantic_qc <- project_qc

semantic_qc$go_semantic_similarity$method <- "gosemsim"

semantic_qc$go_semantic_similarity$fallback_to_go_term_jaccard <- FALSE

semantic_result <- interaction_apply_complex_biological_qc(toy_complexes, semantic_qc, project_cfg)

unavailable_status <- if (requireNamespace("GOSemSim", quietly = TRUE)) {
  "missing_orgdb_package_config"
} else {
  "gosemsim_not_installed"
}

check_primary_complexes(semantic_result)
stopifnot(
  identical(unique(semantic_result$summary$go_similarity_status), unavailable_status),
  identical(unique(semantic_result$members$go_member_qc_action), "go_not_available"),
  identical(nrow(semantic_result$go_similarity), 0L),
  identical(nrow(semantic_result$go_filtered_summary), 0L)
)

# A dataset with no scorable pairs also has no GO-filtered group.
sparse_complexes <- lapply(toy_complexes, function(table) table[complex_id == "cand_ad"])

sparse_result <- interaction_apply_complex_biological_qc(sparse_complexes, qc_params, cfg)

check_primary_complexes(sparse_result, sparse_complexes)
stopifnot(
  identical(sparse_result$summary$go_similarity_status, "insufficient_annotated_members"),
  identical(nrow(sparse_result$go_similarity), 0L),
  identical(nrow(sparse_result$go_filtered_summary), 0L),
  identical(nrow(sparse_result$go_filtered_members), 0L),
  identical(sparse_result$members[entity_id == "P1", go_member_qc_action], "insufficient_member_similarity")
)

# Missing gene names must not link P3 to annotations for another accession.
accession_file <- file.path(tmp_dir, "toy_go_accessions.tsv")

fwrite(
  data.table(
    protein_id = c("P1", "P2"),
    go_annotation = c("GO:0000001", "GO:0000002")
  ),
  accession_file,
  sep = "\t"
)

accession_complexes <- lapply(toy_complexes, function(table) table[complex_id == "cand_ac"])

accession_complexes$members[, gene_name := NA_character_]

accession_qc <- qc_params

accession_qc$go_semantic_similarity$annotation_file <- accession_file

accession_result <- interaction_apply_complex_biological_qc(accession_complexes, accession_qc, cfg)

check_primary_complexes(accession_result, accession_complexes)
stopifnot(
  identical(accession_result$summary$go_n_annotated_members, 1L),
  identical(accession_result$summary$go_similarity_status, "insufficient_annotated_members"),
  identical(accession_result$members[protein_id == "P1", go_member_qc_action], "insufficient_member_similarity"),
  identical(accession_result$members[protein_id == "P3", go_member_qc_action], "go_not_available"),
  identical(nrow(accession_result$go_similarity), 0L),
  identical(nrow(accession_result$go_filtered_summary), 0L)
)

cat("smoke_test_interaction_complex_biological_qc: ok\n")

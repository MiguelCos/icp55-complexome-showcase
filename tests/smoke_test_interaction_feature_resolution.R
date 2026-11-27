suppressPackageStartupMessages({
  library(data.table)
})

script_file <- tryCatch(sys.frame(1)$ofile, error = function(...) NULL)
if (is.null(script_file) || !nzchar(as.character(script_file))) {
  script_file <- file.path("tests", "smoke_test_interaction_feature_resolution.R")
}
repo_root <- normalizePath(file.path(dirname(script_file), ".."), winslash = "/", mustWork = FALSE)
if (!file.exists(file.path(repo_root, "main", "support_scripts", "interaction_feature_scoring.R"))) {
  repo_root <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}
source(file.path(repo_root, "main", "support_scripts", "interaction_feature_scoring.R"))

toy_features <- data.table(
  protein_id = c("P1", "P2", "P3"),
  proteoform_ids = c("P1_1", "P2_1;P2_2", "P3"),
  apex = c(5, 5, 7),
  left_pp = c(4, 4, 6),
  right_pp = c(6, 6, 8),
  area = c(100, 120, 80),
  peak_corr = c(0.9, 0.8, 0.7)
)

toy_mw <- data.table(
  protein_id = c("P1", "P2", "P3"),
  gene_name = c("gene1", "gene2", "gene3"),
  protein_name = c("protein 1", "protein 2", "protein 3"),
  monomer_mw_kda = c(10, 20, 30)
)

feature_table <- interaction_feature_table(
  toy_features,
  monomer_mw = toy_mw,
  entity_metadata = data.table(),
  entity_level = "proteoform",
  exclude_decoys = TRUE,
  proteoform_feature_handling = list(
    shared_feature_policy = "collapse_to_protein",
    allow_shared_feature_splitting = FALSE,
    keep_shared_features_as_protein_evidence = TRUE
  )
)

stopifnot(nrow(feature_table) == 3)
stopifnot(feature_table[protein_id == "P1", entity_id] == "P1_1")
stopifnot(feature_table[protein_id == "P1", feature_resolution_class] == "proteoform_specific_feature")
stopifnot(feature_table[protein_id == "P2", entity_id] == "P2")
stopifnot(feature_table[protein_id == "P2", entity_profile_id] == "P2")
stopifnot(feature_table[protein_id == "P2", feature_resolution_class] == "shared_proteoform_feature")
stopifnot(feature_table[protein_id == "P3", feature_resolution_class] == "protein_feature")

toy_traces <- structure(
  list(
    sample = list(
      traces = data.table(
        id = c("P1_1", "P2_1", "P2_2", "P3"),
        `1` = c(0, 0, 0, 0),
        `2` = c(1, 2, 1, 0),
        `3` = c(4, 5, 3, 1),
        `4` = c(9, 8, 6, 3),
        `5` = c(12, 10, 8, 5),
        `6` = c(9, 8, 6, 3),
        `7` = c(4, 5, 3, 10),
        `8` = c(1, 2, 1, 8),
        `9` = c(0, 0, 0, 4)
      ),
      trace_annotation = data.table(
        id = c("P1_1", "P2_1", "P2_2", "P3"),
        protein_id = c("P1", "P2", "P2", "P3"),
        proteoform_id = c("P1_1", "P2_1", "P2_2", "P3")
      )
    )
  ),
  class = "tracesList"
)

profiles <- interaction_profiles_from_traces(
  toy_traces,
  entity_level = "proteoform",
  sample_aggregation = "mean",
  include_protein_profiles = TRUE
)

stopifnot(all(c("P1_1", "P2", "P2_1", "P2_2", "P3") %in% rownames(profiles$matrix)))

pairs <- interaction_candidate_pairs(
  feature_dt = feature_table,
  profile_matrix = profiles$matrix,
  fractions = profiles$fractions,
  peak_tolerance_slices = 2,
  correlation_window_slices = 2,
  exclude_same_protein = TRUE,
  weights = list(peak_position = 0.5, local_correlation = 0.5),
  global_profile_correlation = list(enabled = FALSE)
)

stopifnot(nrow(pairs) > 0)
stopifnot("edge_resolution_class" %in% names(pairs))
stopifnot(any(pairs$has_shared_proteoform_feature %in% TRUE))
stopifnot(any(pairs$is_proteoform_specific_edge %in% TRUE))

cat("interaction feature-resolution smoke test passed\n")

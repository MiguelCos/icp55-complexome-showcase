#!/usr/bin/env Rscript
source("main/support_scripts/pipeline_utils.R")

source("main/support_scripts/interaction_feature_scoring.R")

directory <- tempfile("protein_network_support_")

dir.create(directory)

features <- data.table(
  protein_id = c("P1", "P2"),
  apex = c(4, 4),
  left_pp = c(2, 2),
  right_pp = c(6, 6),
  area = c(20, 40),
  peak_corr = c(0.9, 0.9)
)

profiles <- structure(
  list(sample = list(
    traces = data.table(
      id = c("P1", "P2"),
      `1` = c(1, 2),
      `2` = c(2, 4),
      `3` = c(4, 8),
      `4` = c(8, 16),
      `5` = c(4, 8),
      `6` = c(2, 4),
      `7` = c(1, 2)
    ),
    trace_annotation = data.table(
      id = c("P1", "P2"),
      protein_id = c("P1", "P2")
    ),
    fraction_annotation = data.table(
      id = 1:7,
      molecular_weight = seq(700, 100, -100)
    )
  )),
  class = "tracesList"
)

peptide_support <- structure(
  list(sample = list(
    trace_annotation = data.table(
      id = c("a", "b", "c", "d", "e"),
      peptide_id = c("a", "b", "c", "d", "e"),
      protein_id = c("P1", "P1", "P2", "P2", "P2")
    )
  )),
  class = "tracesList"
)

saveRDS(features, file.path(directory, "features.rds"))

saveRDS(profiles, file.path(directory, "profiles.rds"))

saveRDS(peptide_support, file.path(directory, "support.rds"))

saveRDS(data.table(protein_id = c("P1", "P2"), Mass = c(10000, 20000)), file.path(directory, "annotation.rds"))

params <- interaction_default_config()

params$entity_level <- "protein"

params$feature_rds <- file.path(directory, "features.rds")

params$traces_rds <- file.path(directory, "profiles.rds")

params$trace_annotation_rds <- file.path(directory, "annotation.rds")

params$peptide_support_traces_rds <- file.path(directory, "support.rds")

params$candidate_complex_grouping$enabled <- FALSE

params$candidate_complex_grouping$hub_neighborhoods$enabled <- FALSE

params$candidate_complex_grouping$go_semantic_similarity$enabled <- FALSE

params$low_peptide_profile_rescue$enabled <- FALSE

result <- run_interaction_feature_scoring(
  cfg = list(root_dir = getwd()),
  params = params,
  write_outputs = FALSE
)

stopifnot(
  result$feature_table[protein_id == "P1"]$entity_n_peptides == 2L,
  result$feature_table[protein_id == "P2"]$entity_n_peptides == 3L,
  all(result$feature_table$entity_id == result$feature_table$protein_id),
  nrow(result$pair_scores) == 1L
)

# Two distinct feature pairs can share parents and the same average apex.
overlapping <- features[c(1L, 1L, 2L, 2L)]

overlapping[, apex := c(3, 4, 4, 5)]

saveRDS(overlapping, params$feature_rds)

overlapping_result <- run_interaction_feature_scoring(
  cfg = list(root_dir = getwd()),
  params = params,
  write_outputs = FALSE
)

stopifnot(
  nrow(overlapping_result$pair_scores) == 4L,
  !anyDuplicated(overlapping_result$pair_scores$pair_id)
)

saveRDS(overlapping[4:1], params$feature_rds)

reordered_result <- run_interaction_feature_scoring(
  cfg = list(root_dir = getwd()),
  params = params,
  write_outputs = FALSE
)

stopifnot(setequal(
  overlapping_result$pair_scores$pair_id,
  reordered_result$pair_scores$pair_id
))

cat("protein_network_native_support_smoke_ok\n")

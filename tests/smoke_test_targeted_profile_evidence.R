#!/usr/bin/env Rscript

# Reuse the small abundance fixture so the evidence is checked against a real
# independent-protein export, including a colliding unsplit proteoform alias.
arguments <- commandArgs(trailingOnly = TRUE)

repository <- normalizePath(
  if (length(arguments)) arguments[[1L]] else getwd(),
  winslash = "/",
  mustWork = TRUE
)

source(file.path(repository, "tests/smoke_test_protein_abundance_rebuild.R"))

source(file.path(repository, "scripts/build_targeted_profile_evidence.R"))

profile_path <- file.path(project, "target_profiles.tsv")

profile_copy <- data.table::fread(result$profile_source$path)

unsplit <- data.table::copy(profile_copy[feature_type == "protein"])

unsplit[, feature_type := "proteoform"]

data.table::fwrite(
  data.table::rbindlist(list(profile_copy, unsplit)),
  profile_path,
  sep = "\t"
)

parent_result <- result

parent_result$profile_source$path <- profile_path

jsonlite::write_json(
  parent_result,
  file.path(project, "parent_result.json"),
  auto_unbox = TRUE,
  pretty = TRUE
)

normalized_source <- data.table::data.table(
  profile_col = rep(c("lane1|1", "lane1|2"), each = 6L),
  condition = "toy",
  protein_id = "P1",
  peptide_id = rep(c("pep1", "pep2", "pep3", "pep4", "pep0", "pep2"), 2L),
  Sequence = rep(c("A", "B", "C", "D", "X", "B"), 2L),
  Intensity_raw = c(100, 90, 50, 40, 900, 10, 50, 45, 25, 20, 450, 5),
  Intensity_loess = c(100, 90, 50, 40, 900, 10, 50, 45, 25, 20, 450, 5),
  q_value = rep(c(0.00123, 0.02, 0.03, 0.04, 0.00001, 0.005), 2L)
)

normalized_path <- file.path(project, "normalized.tsv.gz")

normalized_connection <- gzfile(normalized_path, open = "wt")

write.table(
  normalized_source,
  normalized_connection,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

close(normalized_connection)

map <- data.table::data.table(
  protein_id = "P1",
  peptide_id = c("pep2", "pep3", "pep4"),
  proteoform_id = c("P1_1", "P1_2", "P1_2"),
  peptide_sequence = c("B", "C", "D"),
  modified_sequence = c("B", "C", "D")
)

data.table::fwrite(map, file.path(project, "map.tsv"), sep = "\t")

evidence_recipe <- list(
  run_id = "toy_evidence_20261110_r1",
  project_root = ".",
  output_dir = "output/toy_evidence_20261110_r1",
  parent_result_json = "parent_result.json",
  normalized_long_tsv_gz = "normalized.tsv.gz",
  pre_call_peptides_rds = "pre.rds",
  post_call_peptides_rds = "post.rds",
  peptide_map_tsv = "map.tsv",
  target_proteins = c("P1"),
  condition = "toy"
)

evidence_recipe_path <- file.path(project, "evidence_recipe.yaml")

yaml::write_yaml(evidence_recipe, evidence_recipe_path)

evidence_result <- build_targeted_profile_evidence(evidence_recipe_path, repository)

point_stats <- data.table::fread(evidence_result$profile_point_stats_tsv)

peptide_evidence <- data.table::fread(evidence_result$fraction_peptide_evidence_tsv)

evidence_provenance <- jsonlite::read_json(
  file.path(project, evidence_recipe$output_dir, "reports/run_provenance.json")
)

stopifnot(
  point_stats[profile_id == "P1" & profile_col == "lane1|1", raw_intensity] == 290,
  point_stats[profile_id == "P1_1" & profile_col == "lane1|1", raw_intensity] == 100,
  all(!peptide_evidence$peptide_id %in% "pep0"),
  "pep1" %in% peptide_evidence[profile_id == "P1", peptide_id],
  !"pep1" %in% peptide_evidence[profile_id %in% c("P1_1", "P1_2"), peptide_id],
  peptide_evidence[profile_id == "P1_1" & profile_index == 1 & peptide_id == "pep2", q_value] == 0.005,
  peptide_evidence[profile_id == "P1" & profile_index == 1 & peptide_id == "pep1", q_value] == 0.00123,
  !anyDuplicated(peptide_evidence[, .(profile_id, profile_index, peptide_id)]),
  identical(evidence_provenance$status, "complete"),
  identical(evidence_provenance$parent_entity_mapping$P1, "protein::P1"),
  profile_copy[feature_type == "protein", `lane1|1`] == 190
)

normalized_source[1L, condition := "other_condition"]

other_condition_path <- file.path(project, "other_condition.tsv.gz")

other_condition_connection <- gzfile(other_condition_path, open = "wt")

write.table(
  normalized_source,
  other_condition_connection,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

close(other_condition_connection)

evidence_recipe$run_id <- "toy_evidence_other_condition"

evidence_recipe$output_dir <- "output/toy_evidence_other_condition"

evidence_recipe$normalized_long_tsv_gz <- "other_condition.tsv.gz"

yaml::write_yaml(evidence_recipe, evidence_recipe_path)

other_condition_rejected <- tryCatch({
  build_targeted_profile_evidence(evidence_recipe_path, repository)

  FALSE
}, error = function(error) grepl("different condition", conditionMessage(error), fixed = TRUE))

stopifnot(other_condition_rejected)

cat("targeted_profile_evidence_smoke_ok\n")

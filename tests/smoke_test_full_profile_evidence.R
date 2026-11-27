#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = TRUE)

repository <- normalizePath(
  if (length(arguments)) arguments[[1L]] else getwd(),
  winslash = "/",
  mustWork = TRUE
)
options(standard_pipeline.main_dir = file.path(repository, "main"))
source(file.path(repository, "scripts/build_full_profile_evidence.R"))
source(file.path(repository, "data_viewer/R/portal_exporter.R"))
library(data.table)

project <- tempfile("full_profile_evidence_test_")
dir.create(project)
dir.create(file.path(project, "old"))

profile <- data.table(
  Viewer_ID = c("P1", "P1", "P1_1", "P1_2", "pep1", "pep2", "pep3"),
  feature_type = c("protein", "proteoform", "proteoform", "proteoform", rep("peptide", 3)),
  protein_id = "P1",
  peptide_id = c(rep("", 4), "pep1", "pep2", "pep3"),
  proteoform_id = c("", "P1", "P1_1", "P1_2", "P1_0", "P1_1", "P1_2"),
  `lane1|1` = c(190, 140, 90, 50, 100, 90, 50),
  `lane1|2` = c(95, 70, 45, 25, 50, 45, 25)
)
fwrite(
  profile,
  file.path(project, "profiles.tsv"),
  sep = "\t"
)
jsonlite::write_json(
  list(
    run_id = "toy_parent",
    profile_source = list(
      path = "profiles.tsv",
      condition = "toy"
    )
  ),
  file.path(project, "parent.json"),
  auto_unbox = TRUE
)

saved <- list(
  lane1 = list(
    traces = data.table(id = c("pep1", "pep2", "pep3"), `1` = c(100, 90, 50)),
    trace_annotation = data.table(
      id = c("pep1", "pep2", "pep3", "pep0"),
      protein_id = "P1",
      peptide_sequence = c("A", "B", "C", "X"),
      modified_sequence = c("A(UniMod:21)", "B", "C", "X")
    )
  )
)

class(saved) <- "tracesList"
saveRDS(
  saved,
  file.path(project, "pre.rds")
)

independent <- saved

independent[[1L]]$traces <- data.table(
  id = "P1",
  `1` = 190,
  `2` = 95
)
saveRDS(
  independent,
  file.path(project, "independent.rds")
)

normalized <- data.table(
  profile_col = rep(c("lane1|1", "lane1|2"), each = 5),
  condition = "toy",
  protein_id = "P1",
  peptide_id = rep(c("pep1", "pep2", "pep2", "pep3", "pep0"), 2),
  Sequence = rep(c("A", "B", "B", "C", "X"), 2),
  Intensity_raw = c(100, 90, 10, 50, 900, 50, 45, 5, 25, 450),
  Intensity_loess = c(110, 99, 11, 55, 990, 55, 49.5, 5.5, 27.5, 495),
  q_value = rep(c(0.00123, 0.02, 0.005, 0.03, 0.00001), 2)
)

connection <- gzfile(
  file.path(project, "normalized.tsv.gz"),
  "wt"
)
write.table(
  normalized,
  connection,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
close(connection)

map <- data.table(
  protein_id = "P1",
  peptide_id = c("pep2", "pep3"),
  proteoform_id = c("P1_1", "P1_2"),
  peptide_sequence = c("B", "C"),
  modified_sequence = c("B", "C")
)
fwrite(
  map,
  file.path(project, "map.tsv"),
  sep = "\t"
)

old_stats <- data.table(
  profile_id = c("P1", "P1_1", "P1_2", "pep1", "removed"),
  profile_column = "lane1|1",
  n_identified_peptides = c(99L, 1L, 1L, 1L, 1L),
  raw_intensity = c(999, 20, 30, 17, 5),
  normalized_intensity = c(999, 22, 33, 18.7, 5),
  entity_key = c("protein::P1", "proteoform::P1_1", "proteoform::P1_2", "peptide::pep1", "peptide::removed")
)

old_evidence <- data.table(
  profile_id = c("P1", "P1_1", "P1_2", "removed"),
  profile_index = 1L,
  peptide_id = c("pep0", "pep2", "pep3", "pep0"),
  peptide_sequence = c("X", "B", "C", "X"),
  modified_sequence = c("X", "B", "C", "X"),
  raw_intensity = c(999, 20, 30, 5),
  normalized_intensity = c(999, 22, 33, 5),
  q_value = c(0.9, 0.031, 0.041, 0.9),
  profile_column = "lane1|1",
  entity_key = c("protein::P1", "proteoform::P1_1", "proteoform::P1_2", "proteoform::removed")
)
arrow::write_parquet(
  old_stats,
  file.path(project, "old/stats.parquet")
)
arrow::write_parquet(
  old_evidence,
  file.path(project, "old/evidence.parquet")
)
jsonlite::write_json(
  list(
    canonical_tables = list(
      profile_point_stats = "stats.parquet",
      fraction_peptide_evidence = "evidence.parquet"
    )
  ),
  file.path(project, "old/viewer_manifest.json"),
  auto_unbox = TRUE
)

recipe <- list(
  run_id = "toy_full_evidence",
  project_root = ".",
  output_dir = "output/toy_full_evidence",
  source_viewer = "old",
  bucket_count = 2L,
  chunk_size = 2L,
  diagnostic_proteins = "P1",
  lanes = list(
    list(
      condition = "toy",
      parent_result_json = "parent.json",
      pre_call_peptides_rds = "pre.rds",
      protein_traces_independent_rds = "independent.rds",
      normalized_long_tsv_gz = "normalized.tsv.gz",
      peptide_map_tsv = "map.tsv"
    )
  )
)

recipe_path <- file.path(
  project,
  "recipe.yaml"
)
yaml::write_yaml(
  recipe,
  recipe_path
)

result <- build_full_profile_evidence(
  recipe_path,
  repository
)

stats <- fread(result$profile_point_stats_tsv)

evidence <- fread(result$fraction_peptide_evidence_tsv)

receipt <- jsonlite::read_json(file.path(project, recipe$output_dir, "reports/run_provenance.json"))
stopifnot(
  stats[profile_id == "P1" & profile_col == "lane1|1", raw_intensity] == 250,
  stats[profile_id == "P1" & profile_col == "lane1|1", profile_intensity] == 190,
  all(stats[profile_id == "P1", entity_key] == "protein::P1"),
  stats[profile_id == "P1_1", raw_intensity] == 20,
  stats[profile_id == "pep1", raw_intensity] == 17,
  evidence[profile_id == "P1" & profile_index == 1 & peptide_id == "pep2", raw_intensity] == 100,
  evidence[profile_id == "P1" & profile_index == 1 & peptide_id == "pep2", q_value] == 0.005,
  evidence[profile_id == "P1" & profile_index == 1 & peptide_id == "pep1", modified_sequence] == "A(UniMod:21)",
  evidence[profile_id == "P1_1", raw_intensity] == 20,
  evidence[profile_id == "P1_1", q_value] == 0.031,
  !any(evidence$peptide_id == "pep0"),
  !any(stats$profile_id == "removed"),
  !anyDuplicated(stats[, .(profile_id, profile_col)]),
  !anyDuplicated(evidence[, .(profile_id, profile_index, peptide_id)]),
  identical(receipt$status, "complete"),
  identical(receipt$lanes$toy$n_supported_parents, 1L),
  length(receipt$lanes$toy$retained_groups_without_evidence) == 0L,
  !dir.exists(receipt$lanes$toy$scratch_directory)
)

portal_profiles <- copy(profile[feature_type != "proteoform" | Viewer_ID != "P1"])
portal_profiles[, Viewer_ID := paste0(feature_type, "::", Viewer_ID)]

portal_stats <- data_viewer_portal_prepare_point_stats(
  stats,
  portal_profiles,
  c("lane1|1", "lane1|2")
)
stopifnot(portal_stats[profile_id == "protein::P1" & profile_col == "lane1|1", profile_intensity] == 190)

collision <- tryCatch(
  { build_full_profile_evidence(recipe_path, repository); FALSE },
  error = function(error) grepl("fresh project output", conditionMessage(error), fixed = TRUE)
)
stopifnot(collision)

bad_source <- copy(normalized)
bad_source[1L, condition := "other"]

connection <- gzfile(
  file.path(project, "wrong_condition.tsv.gz"),
  "wt"
)
write.table(
  bad_source,
  connection,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
close(connection)

recipe$run_id <- "toy_full_evidence_wrong_condition"

recipe$output_dir <- "output/toy_full_evidence_wrong_condition"

recipe$lanes[[1L]]$normalized_long_tsv_gz <- "wrong_condition.tsv.gz"
yaml::write_yaml(
  recipe,
  recipe_path
)

rejected <- tryCatch(
  { build_full_profile_evidence(recipe_path, repository); FALSE },
  error = function(error) grepl("different condition", conditionMessage(error), fixed = TRUE)
)

failed <- jsonlite::read_json(file.path(project, recipe$output_dir, "reports/run_provenance.json"))
stopifnot(
  rejected,
  identical(failed$status, "failed"),
  !dir.exists(file.path(project, recipe$output_dir, "artifacts")),
  !dir.exists(failed$active_scratch_directory)
)
cat("full_profile_evidence_smoke_ok\n")

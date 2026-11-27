#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = TRUE)

repository <- normalizePath(
  if (length(arguments)) arguments[[1L]] else getwd(),
  winslash = "/",
  mustWork = TRUE
)

source(file.path(repository, "scripts/rebuild_protein_abundance_from_intermediates.R"))

required <- c("CCprofiler", "data.table", "digest", "jsonlite", "readr", "yaml")

missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing)) {
  stop("Protein abundance rebuild test requires: ", paste(missing, collapse = ", "))
}

project <- tempfile("protein_abundance_rebuild_")

dir.create(project)

make_lane <- function(ids, values, forms) {
  one <- list(
    traces = data.table::data.table(`1` = values, `2` = values / 2, id = ids),
    trace_type = "peptide",
    trace_annotation = data.table::data.table(
      id = ids,
      protein_id = "P1",
      proteoform_id = forms
    ),
    fraction_annotation = data.table::data.table(
      filename = c("lane1_F1", "lane1_F2"),
      id = 1:2,
      mw = c(1000, 100)
    )
  )

  class(one) <- "traces"

  lane <- list(lane1 = one)

  class(lane) <- "tracesList"

  lane
}

pre <- make_lane(
  c("pep1", "pep2", "pep3", "pep4"),
  c(100, 90, 50, 40),
  c("P1_1", "P1_1", "P1_2", "P1_2")
)

post <- make_lane(
  c("pep2", "pep3", "pep4"),
  c(90, 50, 40),
  c("P1_1", "P1_2", "P1_2")
)

forms <- make_lane(c("P1_1", "P1_2"), c(90, 50), c("P1_1", "P1_2"))

pre[[1]]$fraction_annotation[, intensitySum := c(280, 140)]

post[[1]]$fraction_annotation[, intensitySum := c(180, 90)]

forms[[1]]$fraction_annotation[, intensitySum := c(180, 90)]

saveRDS(pre, file.path(project, "pre.rds"))

saveRDS(post, file.path(project, "post.rds"))

saveRDS(forms, file.path(project, "forms.rds"))

yaml::write_yaml(
  list(
    root_dir = ".",
    project = list(id = "toy", name = "Toy", species = "Test"),
    viewer = list(prefix = "toy"),
    runtime = list(seed = 1)
  ),
  file.path(project, "pipeline.yaml")
)

recipe <- list(
  run_id = "toy_20261110_r1",
  project_root = ".",
  output_dir = "output/toy_20261110_r1",
  source_config = "pipeline.yaml",
  pre_call_peptides_rds = "pre.rds",
  post_call_peptides_rds = "post.rds",
  proteoform_traces_rds = "forms.rds",
  condition = "toy",
  parent_run_id = "toy_parent",
  quantification = list(topN = 2, keep_less = TRUE, rm_decoys = TRUE)
)

recipe_path <- file.path(project, "recipe.yaml")

yaml::write_yaml(recipe, recipe_path)

result <- rebuild_protein_abundance(recipe_path, repository)

independent <- readRDS(result$artifacts$protein_traces_independent)

post_calling <- readRDS(result$artifacts$protein_traces)

profiles <- data.table::fread(result$profile_source$path)

metadata <- jsonlite::read_json(result$profile_source$metadata_json)

stopifnot(
  identical(as.numeric(independent[[1]]$traces[["1"]]), 190),
  identical(as.numeric(post_calling[[1]]$traces[["1"]]), 140),
  isTRUE(all.equal(
    as.data.frame(independent[[1]]$fraction_annotation),
    as.data.frame(pre[[1]]$fraction_annotation),
    check.attributes = FALSE
  )),
  profiles[feature_type == "protein", `lane1|1`] == 190,
  identical(sort(profiles[feature_type == "proteoform", Viewer_ID]), c("P1_1", "P1_2")),
  identical(
    digest::digest(file = file.path(project, "forms.rds"), algo = "sha256"),
    digest::digest(file = result$artifacts$proteoform_traces, algo = "sha256")
  ),
  grepl("independent pre-calling", metadata$COMMENTS, fixed = TRUE)
)

reports <- file.path(project, recipe$output_dir, "reports")

provenance <- jsonlite::read_json(file.path(reports, "run_provenance.json"))

manifest <- jsonlite::read_json(file.path(reports, "run_artifact_manifest.json"))

warning_artifact <- Filter(
  function(artifact) identical(artifact$relative_path, "reports/warnings.txt"),
  manifest$artifacts
)[[1L]]

stopifnot(
  identical(provenance$status, "complete"),
  identical(provenance$viewer_peptide_source$recipe_key, "post_call_peptides_rds"),
  provenance$n_viewer_peptides == 3L,
  grepl("legacy recipe fallback", metadata$COMMENTS, fixed = TRUE),
  identical(manifest$status, "complete"),
  length(provenance$inputs) >= 5,
  length(manifest$artifacts) >= 10,
  provenance$warning_count >= 1L,
  identical(provenance$runtime$pid, Sys.getpid()),
  length(readLines(file.path(reports, "warnings.txt"))) == provenance$warning_count,
  identical(
    warning_artifact$sha256,
    digest::digest(file = file.path(reports, "warnings.txt"), algo = "sha256")
  ),
  file.info(file.path(reports, "warnings.txt"))$size > 0,
  file.exists(file.path(reports, "source_snapshot/scripts/rebuild_protein_abundance_from_intermediates.R"))
)

collision <- tryCatch({
  rebuild_protein_abundance(recipe_path, repository)

  FALSE
}, error = function(error) grepl("fresh project directory", conditionMessage(error), fixed = TRUE))

stopifnot(collision)

saveRDS(pre, file.path(project, "viewer_peptides.rds"))

full_recipe <- recipe

full_recipe$run_id <- "toy_20261110_full_viewer_peptides"

full_recipe$output_dir <- "output/toy_20261110_full_viewer_peptides"

full_recipe$viewer_peptides_rds <- "viewer_peptides.rds"

full_recipe_path <- file.path(project, "full_recipe.yaml")

yaml::write_yaml(full_recipe, full_recipe_path)

full_result <- rebuild_protein_abundance(full_recipe_path, repository)

full_profiles <- data.table::fread(full_result$profile_source$path)

full_metadata <- jsonlite::read_json(full_result$profile_source$metadata_json)

full_provenance <- jsonlite::read_json(
  file.path(project, full_recipe$output_dir, "reports/run_provenance.json")
)

viewer_input_receipt <- Filter(
  function(input) endsWith(input$path, "/viewer_peptides.rds"),
  full_provenance$inputs
)[[1L]]

stopifnot(
  identical(sort(full_profiles[feature_type == "peptide", Viewer_ID]), c("pep1", "pep2", "pep3", "pep4")),
  !"pep1" %in% profiles[feature_type == "peptide", Viewer_ID],
  full_profiles[feature_type == "peptide" & Viewer_ID == "pep1", `lane1|1`] == 100,
  full_profiles[feature_type == "protein", `lane1|1`] == 190,
  identical(readRDS(full_result$artifacts$protein_traces_independent), independent),
  identical(readRDS(full_result$artifacts$protein_traces), post_calling),
  identical(full_provenance$viewer_peptide_source$recipe_key, "viewer_peptides_rds"),
  full_provenance$n_viewer_peptides == 4L,
  identical(
    viewer_input_receipt$sha256,
    digest::digest(file = file.path(project, "viewer_peptides.rds"), algo = "sha256")
  ),
  grepl("explicit saved viewer peptide pool", full_metadata$COMMENTS, fixed = TRUE)
)

recipe$run_id <- "toy_20261110_wrong_calibration"

recipe$output_dir <- "output/toy_20261110_wrong_calibration"

wrong_calibration <- data.table::copy(forms)

wrong_calibration[[1]]$fraction_annotation[, mw := c(999, 100)]

saveRDS(wrong_calibration, file.path(project, "wrong_calibration.rds"))

recipe$proteoform_traces_rds <- "wrong_calibration.rds"

yaml::write_yaml(recipe, recipe_path)

calibration_rejected <- tryCatch({
  rebuild_protein_abundance(recipe_path, repository)

  FALSE
}, error = function(error) grepl("same lane axis", conditionMessage(error), fixed = TRUE))

stopifnot(calibration_rejected)

full_recipe$run_id <- "toy_20261110_wrong_viewer_axis"

full_recipe$output_dir <- "output/toy_20261110_wrong_viewer_axis"

full_recipe$viewer_peptides_rds <- "wrong_calibration.rds"

yaml::write_yaml(full_recipe, full_recipe_path)

viewer_axis_rejected <- tryCatch({
  rebuild_protein_abundance(full_recipe_path, repository)

  FALSE
}, error = function(error) grepl("same lane axis", conditionMessage(error), fixed = TRUE))

stopifnot(viewer_axis_rejected)

recipe$run_id <- "toy_20261110_failed"

recipe$output_dir <- "output/toy_20261110_failed"

recipe$proteoform_traces_rds <- "forms.rds"

saveRDS(list(), file.path(project, "bad.rds"))

recipe$pre_call_peptides_rds <- "bad.rds"

yaml::write_yaml(recipe, recipe_path)

failed <- tryCatch({
  rebuild_protein_abundance(recipe_path, repository)

  FALSE
}, error = function(error) TRUE)

failed_provenance <- jsonlite::read_json(
  file.path(project, recipe$output_dir, "reports/run_provenance.json")
)

stopifnot(
  failed,
  identical(failed_provenance$status, "failed"),
  !dir.exists(file.path(project, recipe$output_dir, "artifacts"))
)

cat("protein_abundance_rebuild_smoke_ok\n")

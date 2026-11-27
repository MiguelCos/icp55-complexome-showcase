#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
if (!file.exists(file.path(repo_root, "main", "support_scripts", "differential_abundance.R"))) {
  repo_root <- normalizePath(file.path(getwd(), ".."), winslash = "/", mustWork = FALSE)
}
support_dir <- file.path(repo_root, "main", "support_scripts")

assign("%||%", function(x, y) if (is.null(x)) y else x, envir = .GlobalEnv)
source(file.path(support_dir, "differential_abundance.R"), local = FALSE)

core_columns <- c(
  "method", "entity_level", "entity_id", "protein_id", "proteoform_id",
  "feature_id", "apex", "contrast", "p_value", "adjusted_p_value", "q_value",
  "effect_name", "effect_value", "log2fc", "profile_area_log2FC",
  "manhattan_mean_between", "manhattan_mean_within", "manhattan_delta",
  "manhattan_ratio", "manhattan_log2_ratio", "test_status", "is_exploratory"
)

peptide_tests_mock <- data.table(
  id = "pep_A",
  feature_id = "P1",
  apex = 12,
  pVal = 0.01,
  pBHadj = 0.02,
  qVal = 0.03,
  log2FC = 1.25,
  testOrder = "ICP55.vs.WT",
  source_note = "peptide-extra"
)
proteoform_tests_mock <- data.table(
  feature_id = "P1",
  proteoform_id = "P1_pf1",
  apex = 13,
  pVal = 0.04,
  pBHadj = 0.08,
  qVal = 0.09,
  medianLog2FC = -1.5,
  testOrder = "ICP55.vs.WT",
  source_note = "proteoform-extra"
)
protein_tests_mock <- data.table(
  feature_id = "P1",
  apex = 14,
  pVal = 0.05,
  pBHadj = 0.10,
  qVal = 0.11,
  medianLog2FC = 0.75,
  testOrder = "ICP55.vs.WT",
  source_note = "protein-extra"
)

manhattan_summary_mock <- data.table(
  differential_level = c("peptide", "proteoform", "protein"),
  entity_id = c("pep_A", "P1_pf1", "P1"),
  protein_id = "P1",
  method = "manhattan",
  contrast = "ICP55.vs.WT",
  mean_distance_between = c(0.8, 0.7, 0.6),
  mean_distance_within = c(0.2, 0.2, 0.3),
  distance_delta = c(0.6, 0.5, 0.3),
  distance_ratio = c(4, 3.5, 2),
  log2_distance_ratio = log2(c(4, 3.5, 2)),
  profile_area_log2FC = c(1.1, -0.8, 0.4),
  p_value = c(0.001, 0.01, 0.02),
  p_adjusted = c(0.003, 0.015, 0.02),
  status = "ok",
  source_shape_note = c("pep-shape", "pf-shape", "protein-shape")
)
manhattan_distances_mock <- data.table(
  differential_level = "peptide",
  entity_id = "pep_A",
  protein_id = "P1",
  method = "manhattan",
  contrast = "ICP55.vs.WT",
  pair_id = "between|ICP55_1|WT_1",
  pair_class = "between",
  condition_a = "ICP55",
  sample_a = "ICP55_1",
  condition_b = "WT",
  sample_b = "WT_1",
  distance = 0.8
)

params <- list(
  contrast_numerator = "ICP55",
  contrast_denominator = "WT"
)
mapped <- differential_results_long(
  peptide_tests_mock,
  proteoform_tests_mock,
  protein_tests_mock,
  manhattan_summary_mock,
  params
)

stopifnot(identical(names(mapped)[seq_along(core_columns)], core_columns))
stopifnot(nrow(mapped) == 6L)
stopifnot(all(mapped[method == "ccprofiler", is_exploratory] == FALSE))
stopifnot(all(mapped[method == "manhattan", is_exploratory] == TRUE))
stopifnot(mapped[method == "ccprofiler" & entity_level == "peptide", entity_id] == "pep_A")
stopifnot(mapped[method == "ccprofiler" & entity_level == "peptide", protein_id] == "P1")
stopifnot(mapped[method == "ccprofiler" & entity_level == "proteoform", proteoform_id] == "P1_pf1")
stopifnot(mapped[method == "ccprofiler" & entity_level == "protein", entity_id] == "P1")
stopifnot(mapped[method == "ccprofiler" & entity_level == "peptide", effect_name] == "log2FC")
stopifnot(mapped[method == "ccprofiler" & entity_level == "proteoform", effect_name] == "medianLog2FC")
stopifnot(mapped[method == "ccprofiler" & entity_level == "protein", log2fc] == 0.75)
stopifnot(mapped[method == "manhattan" & entity_level == "peptide", effect_name] ==
            "manhattan_log2_distance_ratio")
stopifnot(is.na(mapped[method == "manhattan" & entity_level == "peptide", log2fc]))
stopifnot(mapped[method == "manhattan" & entity_level == "peptide", profile_area_log2FC] == 1.1)
stopifnot(mapped[method == "manhattan" & entity_level == "peptide", manhattan_ratio] == 4)
stopifnot(is.na(mapped[method == "manhattan" & entity_level == "peptide", q_value]))
stopifnot("source_note" %in% names(mapped))
stopifnot("source_shape_note" %in% names(mapped))

# Run the complete differential stage with local mocks. This validates artifact
# dispatch and output bookkeeping without loading CCprofiler or project data.
test_dir <- tempfile("differential_stage_mock_")
dir.create(test_dir, recursive = TRUE)
artifact_dir <- file.path(test_dir, "artifacts")
report_dir <- file.path(test_dir, "reports")
dir.create(artifact_dir)
dir.create(report_dir)

objects <- list(
  peptide_traces = list(marker = "peptide"),
  filtered_proteoform_features = data.table(feature_id = "P1"),
  design_matrix = data.table(
    Sample_name = c(paste0("WT_", 1:4), paste0("ICP55_", 1:4)),
    Condition = rep(c("WT", "ICP55"), each = 4),
    Replicate = rep(1:4, 2)
  ),
  proteoform_traces = list(marker = "proteoform"),
  protein_traces = list(marker = "protein")
)
saved_artifacts <- new.env(parent = emptyenv())
dispatch_capture <- new.env(parent = emptyenv())

differential_abundance_cfg <- function(cfg) cfg$mock_params
differential_required_artifact_path <- function(cfg, key, label) key
read_serialized_object <- function(path) objects[[path]]
run_or_load_named_artifact <- function(cfg, key, expr, force = FALSE) expr
ensure_dir_path <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}
artifact_file <- function(cfg, key, must_exist = FALSE) {
  file.path(artifact_dir, paste0(key, if (key == "differential_abundance_summary") ".tsv" else ".rds"))
}
save_rds_artifact <- function(cfg, key, object) {
  assign(key, object, envir = saved_artifacts)
  path <- artifact_file(cfg, key)
  saveRDS(object, path)
  path
}
write_stage_table <- function(cfg, filename, table) {
  path <- file.path(report_dir, filename)
  fwrite(as.data.table(table), path, sep = "\t")
  path
}
log_msg <- function(...) invisible(NULL)
differential_write_volcanoes <- function(...) character()
manhattan_differential_cfg <- function(cfg) list(enabled = TRUE)
run_manhattan_differential_from_config <- function(cfg, profiles, design_matrix, ...) {
  dispatch_capture$profile_names <- names(profiles)
  dispatch_capture$profiles <- profiles
  dispatch_capture$design <- design_matrix
  list(
    enabled = TRUE,
    summary = copy(manhattan_summary_mock),
    distances = copy(manhattan_distances_mock)
  )
}
differential_load_functions <- function(params, design_matrix) {
  list(
    extractFeatureVals = function(traces, features, design_matrix, ...) {
      data.table(
        Condition = c("WT", "ICP55"),
        id = "pep_A",
        feature_id = "P1",
        intensity = c(10, 12)
      )
    },
    fillFeatureVals = function(featureVals, ...) featureVals,
    testDifferentialExpression = function(featureVals, ...) copy(peptide_tests_mock),
    aggregatePeptideTestsToProteoform = function(tests) copy(proteoform_tests_mock),
    aggregatePeptideTests = function(tests) copy(protein_tests_mock),
    plotVolcano = NULL
  )
}

cfg <- list(
  mock_params = list(
    enabled = TRUE,
    output_dir = file.path(test_dir, "differential_abundance"),
    function_file = NULL,
    extract = "subunits_detected",
    imputeZero = TRUE,
    fill_values = FALSE,
    compare_between = "Condition",
    measuredOnly = FALSE,
    contrast_numerator = "ICP55",
    contrast_denominator = "WT",
    reverse_log2fc = FALSE,
    normalize_contrast_direction = TRUE,
    summary_level = "proteoform",
    p_adjust_cutoff = 0.05,
    log2fc_cutoff = 1,
    write_volcano_plots = FALSE,
    verbose = FALSE
  )
)

stage_result <- run_differential_abundance_analysis(cfg, force = TRUE)
stopifnot(identical(dispatch_capture$profile_names, c("peptide", "proteoform", "protein")))
stopifnot(identical(dispatch_capture$profiles$peptide$marker, "peptide"))
stopifnot(identical(dispatch_capture$profiles$proteoform$marker, "proteoform"))
stopifnot(identical(dispatch_capture$profiles$protein$marker, "protein"))
stopifnot(exists("manhattan_differential_summary", envir = saved_artifacts, inherits = FALSE))
stopifnot(exists("manhattan_pairwise_distances", envir = saved_artifacts, inherits = FALSE))
stopifnot(nrow(stage_result$differential_results_long) == 6L)
stopifnot(nrow(stage_result$viewer_summary) == 1L)
stopifnot(all(file.exists(stage_result$files[nzchar(stage_result$files)])))
stopifnot(any(basename(stage_result$files) == "differential_results_long.tsv"))
stopifnot(any(basename(stage_result$files) == "manhattan_differential_summary.tsv"))
stopifnot(any(basename(stage_result$files) == "manhattan_pairwise_distances.tsv.gz"))
stopifnot(all(c(
  "manhattan_summary_rds",
  "manhattan_pairwise_distances_rds",
  "manhattan_summary_tsv",
  "manhattan_pairwise_distances_tsv",
  "differential_results_long"
) %in% stage_result$stage_summary$output_type))

stage_lines <- readLines(file.path(support_dir, "pipeline_stages.R"), warn = FALSE)
manhattan_source <- grep("manhattan_differential.R", stage_lines, fixed = TRUE)
differential_source <- grep("differential_abundance.R", stage_lines, fixed = TRUE)
stopifnot(length(manhattan_source) == 1L)
stopifnot(length(differential_source) == 1L)
stopifnot(manhattan_source + 1L == differential_source)

cfg$proteoform_calling <- list(enabled = FALSE)

cfg$mock_params$summary_level <- "protein"

run_manhattan_differential_from_config <- function(cfg, profiles, design_matrix, ...) {
  stopifnot(identical(names(profiles), c("peptide", "protein")))

  list(
    enabled = TRUE,
    summary = copy(manhattan_summary_mock[differential_level != "proteoform"]),
    distances = copy(manhattan_distances_mock)
  )
}

protein_result <- run_differential_abundance_analysis(cfg, force = TRUE)

stopifnot(
  nrow(protein_result$differential_results_long) == 4L,
  !"proteoform" %in% protein_result$differential_results_long$entity_level
)

cat("Unified differential-results and mocked stage smoke test passed\n")

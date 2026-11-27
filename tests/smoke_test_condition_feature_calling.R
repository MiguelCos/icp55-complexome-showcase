suppressPackageStartupMessages({
  library(data.table)
  library(CCprofiler)
})

script_file <- tryCatch(sys.frame(1)$ofile, error = function(...) NULL)
if (is.null(script_file) || !nzchar(as.character(script_file))) {
  script_file <- file.path("tests", "smoke_test_condition_feature_calling.R")
}
repo_root <- normalizePath(file.path(dirname(script_file), ".."), winslash = "/", mustWork = FALSE)
if (!file.exists(file.path(repo_root, "main", "support_scripts", "condition_feature_calling.R"))) {
  repo_root <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}
source(file.path(repo_root, "main", "support_scripts", "condition_feature_calling.R"))

make_toy_trace <- function(sample_name, scale) {
  ids <- c("pep_a", "pep_b")
  one <- list(
    traces = data.table(
      `1` = scale * c(1, 2),
      `2` = scale * c(2, 3),
      `3` = scale * c(1, 2),
      id = ids
    ),
    trace_type = "peptide",
    trace_annotation = data.table(
      id = ids,
      protein_id = "P1",
      proteoform_id = c("P1_1", "P1_2")
    ),
    fraction_annotation = data.table(
      filename = paste0(sample_name, "_F", 1:3),
      id = 1:3
    )
  )
  class(one) <- "traces"
  one
}

toy_traces <- list(
  WT_1 = make_toy_trace("WT_1", 1),
  WT_2 = make_toy_trace("WT_2", 3),
  ICP55_1 = make_toy_trace("ICP55_1", 10),
  ICP55_2 = make_toy_trace("ICP55_2", 14)
)
class(toy_traces) <- "tracesList"

toy_design <- data.table(
  Sample = names(toy_traces),
  Condition = c("WT", "WT", "ICP55", "ICP55"),
  Replicate = c(1L, 2L, 1L, 2L)
)

fake_functions <- list(
  integrateTraceIntensities = CCprofiler::integrateTraceIntensities,
  findProteinFeatures = function(traces, corr_cutoff, ...) {
    mat <- CCprofiler::getIntensityMatrix(traces)
    data.table(
      protein_id = "P1",
      protein_name = "P1",
      subunits_annotated = "pep_a;pep_b",
      n_subunits_annotated = 2L,
      subunits_detected = "pep_a;pep_b",
      n_subunits_detected = 2L,
      completeness = 1,
      left_pp = 1,
      right_pp = 3,
      apex = 2,
      area = sum(mat),
      peak_corr = corr_cutoff
    )
  },
  resolveProteoformSpecificFeatures = function(features, traces, minProteoformIntensityRatio, ...) {
    out <- copy(features)
    out[, `:=`(
      proteoform_ids = "P1_1;P1_2",
      n_proteoform_ids = 2L,
      intensity_ratio_threshold = minProteoformIntensityRatio
    )]
    out
  },
  scoreFeatures = function(features, FDR, plot = TRUE, ...) {
    out <- copy(features)
    out[, `:=`(qvalue = FDR / 2, score_plot_requested = plot)]
    out
  }
)

toy_cfg <- list(
  condition_feature_calling = list(
    sample_column = "Sample",
    condition_column = "Condition"
  ),
  runtime = list(n_cores = 1L),
  feature_finding = list(
    corr_cutoff = 0.8,
    parallelized = FALSE,
    useRandomDecoyModel = FALSE
  ),
  feature_resolution = list(minProteoformIntensityRatio = 0.2),
  feature_scoring = list(FDR = 0.1, PDF = FALSE)
)

calls <- call_ccprofiler_features_by_condition(
  traces_list = toy_traces,
  design_matrix = toy_design,
  cfg = toy_cfg,
  functions = fake_functions,
  conditions = c("WT", "ICP55", "EMPTY")
)

stopifnot(inherits(calls, "conditionFeatureCalls"))
stopifnot(identical(calls$conditions, c("WT", "ICP55", "EMPTY")))
stopifnot(calls$summary[condition == "WT", n_samples] == 2L)
stopifnot(calls$summary[condition == "ICP55", n_samples] == 2L)
stopifnot(calls$summary[condition == "EMPTY", status] == "no_samples")
stopifnot(nrow(calls$filtered_proteoform_features) == 2L)
stopifnot(all(calls$filtered_proteoform_features$proteoform_ids == "P1_1;P1_2"))
stopifnot(all(!calls$filtered_proteoform_features$score_plot_requested))

wt_mean <- CCprofiler::getIntensityMatrix(calls$by_condition$WT$condition_mean_trace)
icp55_mean <- CCprofiler::getIntensityMatrix(calls$by_condition$ICP55$condition_mean_trace)
stopifnot(isTRUE(all.equal(unname(wt_mean), unname((
  CCprofiler::getIntensityMatrix(toy_traces$WT_1) +
    CCprofiler::getIntensityMatrix(toy_traces$WT_2)
) / 2))))
stopifnot(isTRUE(all.equal(unname(icp55_mean), unname((
  CCprofiler::getIntensityMatrix(toy_traces$ICP55_1) +
    CCprofiler::getIntensityMatrix(toy_traces$ICP55_2)
) / 2))))

feature_output_dir <- tempfile("condition_feature_outputs_")
feature_paths <- write_condition_feature_calling_outputs(calls, feature_output_dir)
stopifnot(all(file.exists(unlist(feature_paths, use.names = FALSE))))

fake_interaction_runner <- function(cfg, features, traces, trace_annotation, params) {
  stopifnot(length(traces) == 2L)
  nodes <- data.table(
    feature_entity_id = c("feature_a||P1_1", "feature_b||P2_1"),
    entity_id = c("P1_1", "P2_1"),
    protein_id = c("P1", "P2"),
    apex = c(2, 2)
  )
  edges <- data.table(
    feature_entity_id = "feature_a||P1_1",
    feature_entity_id_b = "feature_b||P2_1",
    entity_id = "P1_1",
    entity_id_b = "P2_1",
    interaction_score = 0.9
  )
  complexes <- list(
    summary = data.table(complex_id = "cc_001", n_entities = 2L),
    members = data.table(
      complex_id = "cc_001",
      feature_entity_id = c("feature_a||P1_1", "feature_b||P2_1"),
      entity_id = c("P1_1", "P2_1")
    ),
    edges = data.table(
      complex_id = "cc_001",
      feature_entity_id = "feature_a||P1_1",
      feature_entity_id_b = "feature_b||P2_1"
    )
  )
  list(feature_table = nodes, pair_scores = edges, candidate_complexes = complexes)
}

interaction_output_dir <- tempfile("condition_interaction_outputs_")
networks <- run_condition_stratified_interaction_scoring(
  cfg = toy_cfg,
  condition_features = calls,
  traces_list = toy_traces,
  design_matrix = toy_design,
  trace_annotation = data.table(protein_id = c("P1", "P2")),
  params = list(output_dir = interaction_output_dir),
  write_outputs = TRUE,
  output_dir = interaction_output_dir,
  interaction_runner = fake_interaction_runner
)

stopifnot(inherits(networks, "conditionInteractionScoring"))
stopifnot(nrow(networks$pair_scores) == 2L)
stopifnot(setequal(networks$pair_scores$condition, c("WT", "ICP55")))
stopifnot(all(startsWith(networks$pair_scores$source_node_id, paste0(networks$pair_scores$condition, "||"))))
stopifnot(all(startsWith(networks$pair_scores$target_node_id, paste0(networks$pair_scores$condition, "||"))))
stopifnot(!any(networks$pair_scores$source_node_id == networks$pair_scores$target_node_id))
stopifnot(uniqueN(networks$nodes$node_id) == nrow(networks$nodes))
stopifnot(uniqueN(networks$candidate_complexes$summary$complex_id) == 2L)
stopifnot(all(networks$candidate_complexes$summary$complex_id_raw == "cc_001"))
stopifnot(networks$summary[condition == "EMPTY", status] == "no_samples")
stopifnot(all(file.exists(unlist(networks$output_paths, use.names = FALSE))))

source(file.path(repo_root, "main", "support_scripts", "interaction_feature_scoring.R"))
actual_params <- interaction_default_config()
actual_params$low_peptide_profile_rescue$enabled <- FALSE
actual_params$candidate_complex_grouping$enabled <- FALSE
actual_params$network_proteoform_entity_filter$enabled <- FALSE
actual_networks <- run_condition_stratified_interaction_scoring(
  cfg = toy_cfg,
  condition_features = calls,
  traces_list = toy_traces,
  design_matrix = toy_design,
  trace_annotation = data.table(
    protein_id = "P1",
    gene_name = "gene1",
    monomer_mw_kda = 10
  ),
  params = actual_params,
  write_outputs = FALSE
)
stopifnot(all(actual_networks$summary[condition != "EMPTY", status] == "ok"))
stopifnot(actual_networks$summary[condition == "EMPTY", status] == "no_samples")

cat("condition feature-calling and stratified-network smoke test passed\n")

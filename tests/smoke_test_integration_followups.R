#!/usr/bin/env Rscript
# Exercise the public stages with frozen synthetic inputs and fresh namespaces.
#!/usr/bin/env Rscript

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"))) {
  repo_root <- normalizePath(file.path(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE)), ".."), winslash = "/", mustWork = TRUE)
}
options(standard_pipeline.main_dir = file.path(repo_root, "main"))
source(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"), local = FALSE)

scratch <- Sys.getenv("COMPLEXOME_INTEGRATION_TEST_ROOT", unset = tempfile("complexome_followups_"))

if (dir.exists(scratch)) stop("The integration fixture requires a fresh output directory.")
input_dir <- file.path(scratch, "input")
dir.create(input_dir, recursive = TRUE)

samples <- data.table::data.table(
  sample = c("CTRL1", "CTRL2", "TRT1", "TRT2"),
  condition = c("CTRL", "CTRL", "TRT", "TRT"),
  replicate = c(1L, 2L, 1L, 2L),
  scale = c(1, 1.05, 0.95, 1.1)
)
annotation <- samples[, .(fraction_number = seq_len(8L)), by = .(sample, condition, replicate, scale)]
annotation[, filename := sprintf("%s_F%02d", sample, fraction_number)]
annotation[, c("run_name", "sample_name") := .(sample, sample)]
annotation_file <- file.path(input_dir, "fraction_annotation.tsv")
data.table::fwrite(annotation[, .(filename, run_name, sample_name, sample, condition, replicate, fraction_number)], annotation_file, sep = "\t")

peptides <- data.table::data.table(
  protein_id = c(rep("P001", 4), rep("P002", 4)),
  peptide_id = c("ACDEF", "GHIKL", "KLMNP", "TVWYA", "MNPQR", "STVWY", "FGHIK", "ACDLM"),
  peptide_sequence = c("ACDEF", "GHIKL", "KLMNP", "TVWYA", "MNPQR", "STVWY", "FGHIK", "ACDLM"),
  peak = c(3, 3, 5, 5, 5, 5, 7, 7),
  multiplier = c(1, 0.65, 0.8, 0.55, 1, 0.7, 0.85, 0.6)
)
quant <- annotation[, .(filename, fraction_number, scale, merge_key = 1L)]
peptides[, merge_key := 1L]
quant <- merge(quant, peptides, by = "merge_key", allow.cartesian = TRUE)
quant[, merge_key := NULL]
quant[, intensity := pmax(1, round(1200 * scale * multiplier * exp(-0.5 * ((fraction_number - peak) / 1.25)^2)))]
pcp_file <- file.path(input_dir, "existing_pcp.tsv")
data.table::fwrite(quant[, .(protein_id, peptide_id, filename, intensity, peptide_sequence)], pcp_file, sep = "\t")

fasta_file <- file.path(input_dir, "proteins.fasta")
writeLines(c(
  ">sp|P001|KIN1_SYNTH Synthetic kinase-like protein", "MACDEFQQQGHIKLQQQKLMNPQQQTVWYAQQQ",
  ">sp|P002|COMP2_SYNTH Synthetic complex subunit", "MMNPQRQQQSTVWYQQQFGHIKQQQACDLMQQQ"
), fasta_file)
calibration_file <- file.path(input_dir, "calibration_table.tsv")
data.table::fwrite(data.table::data.table(std_elu_fractions = c(1L, 8L), std_weights_kDa = c(660, 66)), calibration_file, sep = "\t")

config_file <- file.path(scratch, "second_pass_execution.yaml")
yaml::write_yaml(list(
  extends = file.path(repo_root, "main", "config", "pipeline_config_template.yaml"),
  root_dir = scratch,
  project = list(id = "calibrated_execution_fixture", name = "Calibrated execution fixture", species = "synthetic", version = "v0.1"),
  input = list(mode = "existing_pcp", files = list(existing_pcp = pcp_file)),
  paths = list(
    fraction_annotation = annotation_file,
    existing_pcp = pcp_file,
    calibration_table = calibration_file,
    fasta_file = fasta_file,
    output_dir = "output",
    reports_dir = "reports",
    prepared_dir = "output/prepared_inputs"
  ),
  cache = list(enabled = FALSE, dir = "cache"),
  artifacts = list(dir = "rds"),
  semi_specific_annotation = list(enabled = FALSE, allow_missing_terminer = TRUE, fasta_required = FALSE),
  ptm_annotation = list(enabled = FALSE),
  normalization = list(enabled = FALSE),
  manual_fraction_filtering = list(
    enabled = TRUE,
    apply_manual_exclusions = TRUE,
    candidate_suggestions = list(enabled = FALSE),
    exclusions = list(list(raw_fraction_number = 4, reason = "fixture low-quality fraction")),
    renumbering = list(enabled = TRUE, strategy = "contiguous_within_run")
  ),
  mw_calibration = list(
    enabled = TRUE,
    calibration_table = calibration_file,
    require_calibration_table = TRUE,
    min_fractions_for_final_processing = 7L,
    skip_mw_dependent_steps_without_calibration = TRUE
  ),
  differential_abundance = list(enabled = FALSE),
  interaction_scoring = list(enabled = FALSE),
  conditions = list(control = "CTRL", treatment = "TRT")
), config_file)


library(data.table)

singleton_annotation <- annotation[sample %in% c("CTRL1", "TRT1") &
  !(sample == "TRT1" & fraction_number == 8L)]

singleton_input <- quant[filename %in% singleton_annotation$filename]

data.table::fwrite(
  singleton_annotation[, .(filename, run_name, sample_name, sample, condition, replicate, fraction_number)],
  annotation_file,
  sep = "\t"
)

data.table::fwrite(
  singleton_input[, .(protein_id, peptide_id, filename, intensity, peptide_sequence)],
  pcp_file,
  sep = "\t"
)

anchors <- data.table(
  condition = c("CTRL", "CTRL", "TRT", "TRT"),
  std_elu_fractions = c(1L, 8L, 1L, 7L),
  std_weights_kDa = c(660, 66, 880, 88)
)

fwrite(anchors, calibration_file, sep = "\t")

base_config <- yaml::read_yaml(config_file)

base_config$manual_fraction_filtering <- list(enabled = FALSE)

base_config$condition_feature_calling <- list(enabled = TRUE)

base_config$feature_finding <- list(
  parallelized = FALSE,
  window_size = 5L,
  smoothing_length = 5L,
  nups = 2L,
  ndowns = 2L
)

base_config$data_viewer <- list(
  shard_count = 2L,
  portal_package = list(
    enabled = TRUE,
    taxonomy_id = 1L,
    create_zip = TRUE
  )
)

base_config$interaction_scoring <- list(
  enabled = TRUE,
  low_peptide_profile_rescue = list(enabled = FALSE),
  candidate_complex_grouping = list(enabled = FALSE),
  network_proteoform_entity_filter = list(enabled = FALSE)
)

results <- list()

for (mode in c("off", "report_only", "enforce", "protein")) {
  user_config <- base_config

  user_config$root_dir <- file.path(scratch, mode)

  user_config$proteoform_calling <- list(enabled = mode != "protein")

  user_config$proteoform_evidence_qc <- list(mode = if (mode == "protein") "off" else mode)

  yaml::write_yaml(user_config, config_file)

  cfg <- load_pipeline_config(config_file)

  result <- stage_proteoform_calling(cfg, force = TRUE)

  stopifnot(
    file.exists(result$protein_traces_independent_file),
    identical(names(result$protein_traces_independent), c("CTRL1", "TRT1")),
    all(c("protein_traces", "protein_traces_independent") %in% result$summary$table_name)
  )

  retained <- load_rds_artifact(cfg, "peptide_traces")

  stopifnot(
    identical(names(retained), c("CTRL1", "TRT1")),
    nrow(retained$CTRL1$fraction_annotation) == 8L,
    nrow(retained$TRT1$fraction_annotation) == 7L,
    all(is.finite(retained$TRT1$fraction_annotation$molecular_weight)),
    !isTRUE(all.equal(
      retained$CTRL1$fraction_annotation$molecular_weight[1:7],
      retained$TRT1$fraction_annotation$molecular_weight
    )),
    identical(result$condition_feature_calls$summary$n_samples, c(1L, 1L))
  )

  if (mode == "protein") {
    stopifnot(
      is.null(result$proteoform_traces),
      all(retained$CTRL1$trace_annotation$proteoform_id == retained$CTRL1$trace_annotation$protein_id),
      !"proteoform_score" %in% names(retained$CTRL1$trace_annotation)
    )
  }

  # Eight synthetic peptides cannot estimate a proteome-wide target-decoy FDR.
  # Use explicitly labelled feature fixtures to exercise real edge scoring and
  # export separately from the native detector/scorer checks above.
  network_calls <- result$condition_feature_calls

  for (condition in network_calls$conditions) {
    fixed_features <- copy(network_calls$by_condition[[condition]]$proteoform_features)

    fixed_features <- fixed_features[!grepl("DECOY", protein_id)]

    fixed_features[, `:=`(qvalue = 0.01, feature_detection_class = "synthetic_test_fixture")]

    network_calls$by_condition[[condition]]$filtered_proteoform_features <- fixed_features
  }

  save_rds_artifact(cfg, "condition_feature_calls", network_calls)

  network <- stage_interaction_scoring(cfg)

  stopifnot(
    all(network$summary$status == "ok"),
    nrow(network$pair_scores) > 0L
  )

  result$matched_network <- network

  exported <- stage_terminal_exports(cfg)

  map_path <- file.path(cfg$root_dir, "data/output/trace_features/ccprofiler_trace_features_peptide.tsv")

  map <- fread(map_path)

  stopifnot(setequal(map$condition, c("CTRL", "TRT")))

  standardized_map <- minimal_viewer_standardize_peptide_map(map_path)

  stopifnot(setequal(standardized_map$condition, c("CTRL", "TRT")))

  viewer <- stage_data_viewer(cfg, targets = "minimal")

  manifest_path <- file.path(cfg$root_dir, "data/output/data_viewer/viewer_manifest.json")

  manifest <- jsonlite::read_json(manifest_path, simplifyVector = TRUE)

  fractions <- as.data.table(arrow::read_parquet(file.path(dirname(manifest_path), "canonical/fractions.parquet")))

  for (sample_name in names(retained)) {
    stopifnot(isTRUE(all.equal(
      fractions[sample == sample_name, calibrated_mw],
      retained[[sample_name]]$fraction_annotation$molecular_weight
    )))
  }

  if (mode == "protein") stopifnot(manifest$presentation$entity_level == "protein")

  results[[mode]] <- result
}

stopifnot(isTRUE(all.equal(
  lapply(results$off$protein_traces, `[[`, "traces"),
  lapply(results$report_only$protein_traces, `[[`, "traces"),
  check.attributes = FALSE
)))

independent_reference <- lapply(results$off$protein_traces_independent, `[[`, "traces")

for (mode in c("report_only", "enforce", "protein")) {
  stopifnot(isTRUE(all.equal(
    independent_reference,
    lapply(results[[mode]]$protein_traces_independent, `[[`, "traces"),
    check.attributes = FALSE
  )))
}

comparison_columns <- c("source_node_id", "target_node_id", "interaction_score")

stopifnot(isTRUE(all.equal(
  results$off$matched_network$pair_scores[, ..comparison_columns],
  results$report_only$matched_network$pair_scores[, ..comparison_columns]
)))

protein_edges <- results$protein$matched_network$pair_scores

stopifnot(
  all(protein_edges$entity_id == protein_edges$protein_id),
  all(protein_edges$entity_id_b == protein_edges$protein_id_b)
)

# The native detector closure carries settings through serialization.
finder <- configured_feature_finder(list(feature_finding = list(nups = 2L, ndowns = 2L)))

finder <- unserialize(serialize(finder, NULL))

complex_finder <- environment(finder)$findComplexFeatures

runner <- environment(complex_finder)$runSlidingWindow

detector <- environment(environment(runner)$findComplexFeaturesPP)$findpeaks

shape <- c(0, 1, 4, 1, 0)

stopifnot(
  identical(configured_feature_finder(), CCprofiler::findProteinFeatures),
  nrow(detector(shape)) == 1L,
  is.null(get("findpeaks", asNamespace("CCprofiler"))(shape, nups = 3L, ndowns = 3L))
)

finder_arguments <- list(
  traces = retained$CTRL1,
  window_size = 5L,
  smoothing_length = 5L,
  useRandomDecoyModel = FALSE,
  parallelized = FALSE,
  n_cores = 1L
)

serial_features <- do.call(finder, finder_arguments)

finder_arguments$parallelized <- TRUE

finder_arguments$n_cores <- 2L

parallel_features <- do.call(finder, finder_arguments)

setorder(serial_features, protein_id, apex, left_pp, right_pp)

setorder(parallel_features, protein_id, apex, left_pp, right_pp)

stopifnot(isTRUE(all.equal(serial_features, parallel_features)))

cat("integration_followups_smoke_ok\n")

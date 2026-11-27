#!/usr/bin/env Rscript

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"))) {
  repo_root <- normalizePath(file.path(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE)), ".."), winslash = "/", mustWork = TRUE)
}
options(standard_pipeline.main_dir = file.path(repo_root, "main"))
source(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"), local = FALSE)

fixture <- file.path(repo_root, "tests", "fixtures", "v0_1_contract_benchmark")
scratch <- tempfile("complexome_first_pass_")
dir.create(scratch, recursive = TRUE)
on.exit(unlink(scratch, recursive = TRUE, force = TRUE), add = TRUE)

cfg <- list(
  config_path = file.path(scratch, "first_pass.yaml"),
  root_dir = scratch,
  output_dir = file.path(scratch, "output"),
  reports_dir = file.path(scratch, "reports"),
  prepared_dir = file.path(scratch, "output", "prepared_inputs"),
  project = list(id = "first_pass_fixture", name = "First-pass fixture", species = "synthetic", version = "v0.1"),
  runtime = list(seed = 101, n_cores = 1, fail_fast = TRUE, verbose = FALSE),
  cache = list(enabled = FALSE, path_abs = file.path(scratch, "cache"), force = FALSE, force_recompute = FALSE),
  artifacts = list(path_abs = file.path(scratch, "rds"), filenames = default_artifact_filenames(), overrides = list()),
  input = list(mode = "existing_pcp", files = list(existing_pcp = file.path(fixture, "input", "existing_pcp.tsv"))),
  paths = list(
    fraction_annotation = file.path(fixture, "input", "fraction_annotation.tsv"),
    existing_pcp = file.path(fixture, "input", "existing_pcp.tsv"),
    fasta_file = file.path(fixture, "input", "proteins.fasta"),
    protein_annotation = file.path(fixture, "input", "protein_annotation.tsv")
  ),
  existing_pcp = list(protein_id_column = "protein_id", peptide_id_column = "peptide_id", filename_column = "filename", intensity_column = "intensity", peptide_sequence_column = "peptide_sequence"),
  conversion = list(include_conditions = NULL),
  semi_specific_annotation = list(enabled = FALSE, allow_missing_terminer = TRUE, fasta_required = FALSE),
  ptm_annotation = list(enabled = FALSE),
  annotation_qc = list(fail_on_error = TRUE),
  manual_fraction_filtering = list(enabled = FALSE, exclusions = list()),
  normalization = list(enabled = FALSE),
  mw_calibration = list(enabled = FALSE, require_calibration_table = FALSE, skip_mw_dependent_steps_without_calibration = TRUE, profile_table = "first_pass_protein_profiles.tsv.gz"),
  differential_abundance = list(enabled = FALSE),
  interaction_scoring = list(enabled = FALSE),
  conditions = list(control = "CTRL", treatment = "TRT"),
  data_viewer = list(
    enabled = TRUE,
    output_dir = file.path(scratch, "output", "data_viewer"),
    shard_count = 8L,
    auto_sidecars = FALSE,
    input = list(profile_column_pattern = "^[^|]+\\|[0-9]+$"),
    minimal = list(enabled = TRUE),
    extended = list(enabled = FALSE)
  )
)
lapply(c(cfg$output_dir, cfg$reports_dir, cfg$prepared_dir, cfg$cache$path_abs, cfg$artifacts$path_abs), ensure_dir_path)

stages <- c("contracts", "annotation_qc", "prepare_data", "apply_fraction_exclusions", "cross_run_normalization", "trace_processing", "proteoform_calling", "terminal_exports", "data_viewer")
result <- run_standardized_pipeline(cfg, stages = stages, force = TRUE)

stopifnot(
  all(result$contracts$path_status$exists),
  identical(result$trace_processing$complete, FALSE),
  isTRUE(result$trace_processing$skipped_mw_dependent_steps),
  file.exists(result$trace_processing$mw_profile_file),
  file.exists(result$trace_processing$mw_metadata_file),
  file.exists(result$trace_processing$mw_fraction_axis_file),
  file.exists(result$trace_processing$mw_peptide_evidence_file),
  identical(result$proteoform_calling$skipped, TRUE),
  identical(result$terminal_exports$complete, FALSE),
  file.exists(result$data_viewer$manifest),
  file.exists(result$data_viewer$minimal_index)
)

profiles <- data.table::fread(result$trace_processing$mw_profile_file)
axis <- data.table::fread(result$trace_processing$mw_fraction_axis_file)
evidence <- data.table::fread(result$trace_processing$mw_peptide_evidence_file)
stopifnot(
  nrow(profiles) == 2L,
  length(grep("^[^|]+\\|[0-9]+$", names(profiles), value = TRUE)) == 16L,
  nrow(axis) == 16L,
  nrow(evidence) == 64L,
  !anyDuplicated(evidence[, .(profile_id, profile_column, peptide_id)])
)

final_cfg <- cfg
final_cfg$mw_calibration <- list(
  enabled = TRUE,
  calibration_table = file.path(fixture, "input", "calibration_table.tsv"),
  require_calibration_table = TRUE,
  skip_mw_dependent_steps_without_calibration = TRUE
)
final_cfg$paths$calibration_table <- file.path(fixture, "input", "calibration_table.tsv")
final_cfg$paths$fasta_file <- file.path(fixture, "input", "proteins.fasta")
final_cfg$paths$protein_annotation <- file.path(fixture, "input", "protein_annotation.tsv")
final_cfg$manual_fraction_filtering <- list(
  enabled = TRUE,
  apply_manual_exclusions = TRUE,
  exclusions = list(list(filename = "CTRL1_F04", reason = "fixture low-quality fraction")),
  candidate_suggestions = list(enabled = FALSE),
  renumbering = list(enabled = TRUE, strategy = "contiguous_within_run")
)
final_contracts <- stage_contracts(final_cfg)
final_exclusions <- stage_apply_fraction_exclusions(final_cfg, force = TRUE)
final_calibration <- prepare_calibration_table(final_cfg, annotation_dt = final_exclusions$annotation)
stopifnot(
  all(final_contracts$path_status$exists),
  any(final_exclusions$exclusion_report$excluded),
  all(final_exclusions$exclusion_report[excluded == TRUE, filename] == "CTRL1_F04"),
  nrow(final_calibration) >= 2L
)

cat("calibration_first_pass_smoke_ok\n")

#!/usr/bin/env Rscript

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"))) {
  repo_root <- normalizePath(file.path(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE)), ".."), winslash = "/", mustWork = TRUE)
}
options(standard_pipeline.main_dir = file.path(repo_root, "main"))
source(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"), local = FALSE)

fixture <- file.path(repo_root, "tests", "fixtures", "v0_1_contract_benchmark")
scratch <- tempfile("complexome_second_pass_")
dir.create(scratch, recursive = TRUE)
on.exit(unlink(scratch, recursive = TRUE, force = TRUE), add = TRUE)

config_file <- file.path(scratch, "second_pass.yaml")
yaml::write_yaml(list(
  extends = file.path(repo_root, "main", "config", "pipeline_config_template.yaml"),
  root_dir = scratch,
  project = list(id = "second_pass_fixture", name = "Second-pass fixture", species = "synthetic", version = "v0.1"),
  input = list(mode = "existing_pcp", files = list(existing_pcp = file.path(fixture, "input", "existing_pcp.tsv"))),
  paths = list(
    fraction_annotation = file.path(fixture, "input", "fraction_annotation.tsv"),
    existing_pcp = file.path(fixture, "input", "existing_pcp.tsv"),
    calibration_table = file.path(fixture, "input", "calibration_table.tsv"),
    fasta_file = file.path(fixture, "input", "proteins.fasta"),
    output_dir = "output",
    reports_dir = "reports",
    prepared_dir = "output/prepared_inputs"
  ),
  cache = list(enabled = FALSE, dir = "cache"),
  artifacts = list(dir = "rds"),
  semi_specific_annotation = list(enabled = FALSE, allow_missing_terminer = TRUE, fasta_required = FALSE),
  ptm_annotation = list(enabled = FALSE),
  normalization = list(enabled = FALSE),
  manual_fraction_filtering = list(enabled = TRUE, apply_manual_exclusions = TRUE, candidate_suggestions = list(enabled = FALSE), exclusions = list(list(raw_fraction_number = 3, reason = "fixture low-quality fraction")), renumbering = list(enabled = TRUE, strategy = "contiguous_within_run")),
  mw_calibration = list(enabled = TRUE, calibration_table = file.path(fixture, "input", "calibration_table.tsv"), require_calibration_table = TRUE, skip_mw_dependent_steps_without_calibration = TRUE),
  differential_abundance = list(enabled = FALSE),
  interaction_scoring = list(enabled = FALSE),
  conditions = list(control = "CTRL", treatment = "TRT")
), config_file)

cfg <- load_pipeline_config(config_file)
trace_error <- tryCatch({
  stage_trace_processing(cfg, force = TRUE)
  NULL
}, error = conditionMessage)
stopifnot(is.character(trace_error), grepl("requires at least 7 retained fractions", trace_error, fixed = TRUE))
cat("calibrated_second_pass_preflight_smoke_ok\n")

#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_file <- if (length(file_arg)) sub("^--file=", "", file_arg[[1L]]) else "tests/smoke_test_analysis_focus_decision.R"
repo_root <- normalizePath(file.path(dirname(script_file), ".."), winslash = "/", mustWork = TRUE)
source(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"))

fixture_root <- file.path(repo_root, "tests", "fixtures", "analysis_focus")

check_decision <- function(scenario) {
  scenario_dir <- file.path(fixture_root, scenario)
  cfg <- load_pipeline_config(file.path(scenario_dir, "benchmark_config.yaml"))
  decision <- analysis_focus_decision(cfg)
  expected <- jsonlite::fromJSON(file.path(scenario_dir, "expected_decision.json"))

  stopifnot(
    identical(decision$contract_version, expected$contract_version),
    identical(isTRUE(decision$runnable), isTRUE(expected$runnable)),
    decision$design$n_conditions == expected$n_conditions,
    decision$design$min_replicates_per_condition == expected$min_replicates_per_condition,
    identical(decision$analysis$focus, expected$focus),
    identical(decision$calibration$pass, expected$calibration_pass),
    identical(isTRUE(decision$calibration$apply_fraction_exclusions), isTRUE(expected$apply_fraction_exclusions)),
    identical(isTRUE(decision$modules$ccprofiler_differential), isTRUE(expected$ccprofiler_differential)),
    identical(isTRUE(decision$modules$manhattan_differential), isTRUE(expected$manhattan_differential)),
    identical(isTRUE(decision$modules$empirical_network), isTRUE(expected$empirical_network)),
    identical(decision$modules$network_profile_scope, expected$network_profile_scope),
    identical(isTRUE(decision$modules$network_multicondition_peptide_map), isTRUE(expected$require_peptide_map)),
    identical(isTRUE(decision$viewer$require_peptide_map), isTRUE(expected$require_peptide_map)),
    identical(decision$viewer$focus, expected$viewer_focus)
  )
  list(cfg = cfg, decision = decision)
}

quantitative <- check_decision("quantitative_2x2")
network <- check_decision("network_2x1")

quant_cfg <- analysis_focus_apply_config(quantitative$cfg, quantitative$decision)
stopifnot(
  isTRUE(quant_cfg$differential_abundance$enabled),
  isTRUE(quant_cfg$differential_abundance$manhattan$enabled),
  isTRUE(quant_cfg$condition_feature_calling$enabled),
  isTRUE(quant_cfg$interaction_scoring$enabled),
  identical(quant_cfg$interaction_scoring$profile_scope, "condition_mean_profiles"),
  identical(quant_cfg$data_viewer$analysis_focus$focus, "quantitative"),
  !isTRUE(quant_cfg$data_viewer$analysis_focus$require_peptide_map)
)
quant_stages <- analysis_focus_route_stages(
  c("contracts", "prepare_data", "trace_processing", "proteoform_calling", "terminal_exports", "data_viewer"),
  quantitative$decision
)
stopifnot(
  identical(
    quant_stages,
    c(
      "contracts", "analysis_decision", "prepare_data", "trace_processing",
      "proteoform_calling", "differential_abundance", "interaction_scoring",
      "terminal_exports", "data_viewer"
    )
  )
)

network_cfg <- analysis_focus_apply_config(network$cfg, network$decision)
stopifnot(
  !isTRUE(network_cfg$differential_abundance$enabled),
  !isTRUE(network_cfg$differential_abundance$manhattan$enabled),
  isTRUE(network_cfg$condition_feature_calling$enabled),
  isTRUE(network_cfg$interaction_scoring$enabled),
  identical(network_cfg$data_viewer$analysis_focus$focus, "network"),
  isTRUE(network_cfg$data_viewer$analysis_focus$require_peptide_map),
  "peptide_map" %in% network$decision$expected_outputs$output_key,
  isTRUE(network$decision$expected_outputs[output_key == "peptide_map", required][[1L]])
)
network_stages <- analysis_focus_route_stages(
  c("contracts", "prepare_data", "proteoform_calling", "differential_abundance", "terminal_exports", "data_viewer"),
  network$decision
)
stopifnot(
  !"differential_abundance" %in% network_stages,
  "interaction_scoring" %in% network_stages,
  identical(analysis_focus_route_stages("data_viewer", network$decision), "data_viewer")
)

uncalibrated_cfg <- quantitative$cfg
missing_calibration <- file.path(tempdir(), "analysis_focus_missing_calibration.tsv")
uncalibrated_cfg$paths$calibration_table <- missing_calibration
uncalibrated_cfg$mw_calibration$calibration_table <- missing_calibration
uncalibrated <- analysis_focus_decision(uncalibrated_cfg)
uncalibrated_applied <- analysis_focus_apply_config(uncalibrated_cfg, uncalibrated)
stopifnot(
  isTRUE(uncalibrated$runnable),
  identical(uncalibrated$analysis$focus, "quantitative"),
  identical(uncalibrated$calibration$pass, "uncalibrated_first_pass"),
  identical(uncalibrated$viewer$focus, "calibration"),
  identical(uncalibrated$viewer$final_focus, "quantitative"),
  !isTRUE(uncalibrated$calibration$apply_fraction_exclusions),
  !isTRUE(uncalibrated_applied$mw_calibration$enabled),
  !isTRUE(uncalibrated_applied$manual_fraction_filtering$enabled),
  all(uncalibrated$expected_outputs$pass == "uncalibrated_first_pass"),
  !any(uncalibrated$expected_outputs$output_key == "differential_results_long")
)

invalid_cfg <- quantitative$cfg
invalid_cfg$paths$fasta_file <- file.path(tempdir(), "analysis_focus_missing.fasta")
invalid <- analysis_focus_decision(invalid_cfg)
stopifnot(
  !isTRUE(invalid$runnable),
  any(grepl("fasta_file", invalid$issues, fixed = TRUE))
)

scratch <- tempfile("analysis_focus_contract_")
dir.create(scratch, recursive = TRUE)
on.exit(unlink(scratch, recursive = TRUE, force = TRUE), add = TRUE)
contract_cfg <- quant_cfg
contract_cfg$reports_dir <- scratch
contract_paths <- analysis_focus_write_contract(contract_cfg, quantitative$decision)
stopifnot(
  all(file.exists(unlist(contract_paths, use.names = FALSE))),
  all(c(
    "wide_profile_matrix",
    "fraction_peptide_evidence",
    "differential_results_long",
    "manhattan_differential_summary",
    "interaction_feature_network_edges"
  ) %in% quantitative$decision$expected_outputs$output_key)
)

registry <- standardized_pipeline_stage_registry()
stopifnot("analysis_decision" %in% names(registry))

cat("analysis_focus_decision_smoke_ok\n")

#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_file <- if (length(file_arg)) {
  sub("^--file=", "", file_arg[[1L]])
} else {
  "tests/smoke_test_pipeline_manager_handoff.R"
}
repo_root <- normalizePath(
  file.path(dirname(script_file), ".."),
  winslash = "/",
  mustWork = TRUE
)

contract_path <- file.path(
  repo_root,
  "docs",
  "contracts",
  "pipeline_manager_handoff_v0_1.json"
)
handoff_path <- file.path(repo_root, "docs", "PIPELINE_MANAGER_HANDOFF_V0_1.md")
stopifnot(file.exists(contract_path), file.exists(handoff_path))

contract <- jsonlite::read_json(contract_path, simplifyVector = FALSE)
stopifnot(
  identical(contract$contract_version, "v0.1"),
  identical(contract$status, "authoritative"),
  identical(contract$analysis_focus_contract_version, "complexome-analysis-focus-v0.2"),
  isTRUE(contract$decision_rules$network_viewer$empirical_network_required),
  isTRUE(contract$decision_rules$network_viewer$multi_condition_peptide_map_required),
  identical(contract$decision_rules$network_viewer$peptide_map_union, "exact_records_with_source_conditions"),
  identical(contract$decision_rules$network_viewer$differential_results_implied, FALSE),
  identical(contract$viewer_contract_version, "complexome-viewer-v1"),
  identical(unlist(contract$viewer$allowed_public_modes), c("minimal", "quant")),
  identical(unlist(contract$viewer$forbidden_public_modes), "extended"),
  identical(contract$public_rds_contract, FALSE),
  identical(contract$concise_config_may_list_intermediate_rds_files, FALSE)
)

mandatory_keys <- vapply(contract$mandatory_inputs, `[[`, character(1), "key")
stopifnot(identical(
  mandatory_keys,
  c("search_output", "fraction_annotation", "fasta_file", "protein_annotation")
))

expected_stages <- c(
  "contracts",
  "analysis_decision",
  "annotation_qc",
  "prepare_data",
  "apply_fraction_exclusions",
  "cross_run_normalization",
  "trace_processing",
  "proteoform_calling",
  "differential_abundance",
  "interaction_scoring",
  "terminal_exports",
  "data_viewer"
)
stopifnot(identical(unlist(contract$stage_order), expected_stages))

templates <- c(
  file.path(repo_root, "main", "config", "pipeline_config_template.yaml"),
  file.path(repo_root, "main", "config", "pipeline_config_minimal_template.yaml")
)
for (template in templates) {
  cfg <- yaml::read_yaml(template)
  stopifnot(
    isTRUE(cfg$data_viewer$minimal$enabled),
    isTRUE(cfg$data_viewer$quant$enabled),
    identical(cfg$data_viewer$extended$enabled, FALSE),
    identical(names(cfg$artifacts), "dir")
  )
}

benchmark_acceptance_path <- file.path(
  repo_root,
  "tests",
  "fixtures",
  "v0_1_contract_benchmark",
  "release_v0_1",
  "acceptance.json"
)
benchmark <- jsonlite::read_json(benchmark_acceptance_path, simplifyVector = TRUE)
declared <- contract$benchmark$assertions
for (key in names(declared)) {
  stopifnot(isTRUE(all.equal(unname(benchmark[[key]]), unname(declared[[key]]))))
}

referenced_paths <- c(
  contract$entry_point$script,
  contract$benchmark$config,
  contract$benchmark$acceptance,
  contract$benchmark$test,
  vapply(contract$decision_fixtures, `[[`, character(1), "path"),
  unique(unlist(lapply(contract$stages, `[[`, "primary_code"), use.names = FALSE))
)
stopifnot(all(file.exists(file.path(repo_root, referenced_paths))))

handoff <- paste(readLines(handoff_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
stopifnot(
  grepl("uncalibrated_first_pass", handoff, fixed = TRUE),
  grepl("calibrated_final", handoff, fixed = TRUE),
  grepl("MUST NOT package `extended_viewer/`", handoff, fixed = TRUE),
  grepl("2406.5", handoff, fixed = TRUE)
)

cat("pipeline_manager_handoff_smoke_ok\n")

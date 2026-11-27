#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else file.path("test_project_folders", "test_aw001_fragpipe", "pipeline_config_aw001_fragpipe.yaml")

script_arg <- commandArgs(trailingOnly = FALSE)
script_arg <- script_arg[grepl("^--file=", script_arg)]
script_file <- if (length(script_arg) > 0) normalizePath(sub("^--file=", "", script_arg[[1]]), winslash = "/", mustWork = TRUE) else NA_character_
repo_dir <- if (!is.na(script_file)) dirname(dirname(script_file)) else getwd()
main_dir <- normalizePath(file.path(repo_dir, "main"), winslash = "/", mustWork = FALSE)

options(standard_pipeline.main_dir = main_dir)
source(file.path(main_dir, "support_scripts", "pipeline_stages.R"))

stopifnot(file.exists(config_path))
cfg <- load_pipeline_config(config_path)

message("[1/7] Config loaded")
stopifnot(is.list(cfg), !is.null(cfg$input$mode))

message("[2/7] FragPipe PSM import produces standardized_search_table")
prepare <- stage_prepare_data(cfg, force = TRUE)
stopifnot(nrow(prepare$standardized_search_table) > 0)

message("[3/7] PCP conversion produces non-empty pcp_data_for_ccprofiler")
stopifnot(nrow(prepare$pcp_data) > 0, all(c("protein_id", "peptide_id", "filename", "intensity") %in% names(prepare$pcp_data)))

message("[4/7] trace_annotation_enriched has required columns")
missing_trace_cols <- setdiff(trace_annotation_required_columns(), names(prepare$trace_annotation))
stopifnot(length(missing_trace_cols) == 0)

message("[5/7] Manual exclusion changes fraction table")
cfg_excl <- cfg
first_fraction <- prepare$annotation[1]
cfg_excl$manual_fraction_filtering$enabled <- TRUE
cfg_excl$manual_fraction_filtering$exclusions <- list(list(
  filename = first_fraction$filename[[1]],
  reason = "smoke test exclusion"
))
filtered <- apply_manual_fraction_exclusions_and_renumbering(prepare$annotation, prepare$prepared, cfg_excl)
stopifnot(nrow(filtered$annotation_after) == nrow(prepare$annotation) - 1L)

message("[6/7] existing_pcp mode reads generated PCP")
cfg_pcp <- cfg
cfg_pcp$input$mode <- "existing_pcp"
cfg_pcp$paths$existing_pcp <- prepare$pcp_file
cfg_pcp$input$files$existing_pcp <- prepare$pcp_file
pcp_search <- read_standardized_search_table(cfg_pcp, prepare$annotation, verbose = FALSE)
stopifnot(nrow(pcp_search) > 0)

message("[7/7] Cache invalidates when relevant config changes")
cache_state <- stage_cache_is_valid(
  cfg = cfg,
  stage_name = "prepare_data",
  stage_version = "prepare_data_v0.2",
  input_paths = prepare_data_input_paths(cfg),
  output_keys = c(
    "fraction_annotation_standardized",
    "standardized_search_table",
    "pcp_data_for_ccprofiler",
    "trace_annotation_enriched",
    "prepared_data_bundle",
    "prepared_input_long",
    "sample_inventory"
  ),
  relevant_config = list(input = list(mode = "changed_for_smoke_test")),
  source_files = prepare_data_source_files(cfg),
  force = FALSE
)
stopifnot(!isTRUE(cache_state$valid))

message("V0.2 smoke tests passed")

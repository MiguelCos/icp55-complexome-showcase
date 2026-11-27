#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_file <- if (length(file_arg)) sub("^--file=", "", file_arg[[1L]]) else "tests/smoke_test_artifact_config_defaults.R"
repo_root <- normalizePath(file.path(dirname(script_file), ".."), winslash = "/", mustWork = TRUE)
source(file.path(repo_root, "main", "support_scripts", "pipeline_utils.R"))

templates <- c(
  full = file.path(repo_root, "main", "config", "pipeline_config_template.yaml"),
  minimal = file.path(repo_root, "main", "config", "pipeline_config_minimal_template.yaml")
)

for (template_name in names(templates)) {
  raw <- yaml::read_yaml(templates[[template_name]])
  stopifnot(
    identical(names(raw$artifacts), "dir"),
    is.character(raw$artifacts$dir),
    nzchar(raw$artifacts$dir)
  )

  cfg <- load_pipeline_config(templates[[template_name]])
  stopifnot(
    identical(cfg$artifacts$filenames$standardized_search_table, "standardized_search_table.rds"),
    identical(cfg$artifacts$filenames$peptide_traces, "tracesList_location.rds"),
    identical(cfg$artifacts$filenames$differential_abundance_summary, "differential_abundance_summary.tsv"),
    grepl("standardized_search_table[.]rds$", artifact_file(cfg, "standardized_search_table")),
    grepl("tracesList_location[.]rds$", artifact_file(cfg, "peptide_traces"))
  )
}

cat("artifact_config_defaults_smoke_ok\n")

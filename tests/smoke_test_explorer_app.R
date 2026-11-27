#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) > 0) {
  args[[1]]
} else {
  file.path("test_project_folders", "test_aw001_fragpipe", "pipeline_config_aw001_fragpipe.yaml")
}

main_dir <- normalizePath(file.path(getwd(), "main"), winslash = "/", mustWork = TRUE)
options(standard_pipeline.main_dir = main_dir)
source(file.path(main_dir, "support_scripts", "pipeline_stages.R"), local = FALSE)

cfg <- load_pipeline_config(config_path)
result <- build_ccprofiler_explorer_bundle(cfg)
validate_ccprofiler_explorer_bundle(result$bundle)

required_tables <- c("protein", "proteoform", "peptide")
for (level in required_tables) {
  tbl <- data.table::as.data.table(result$bundle$profiles[[level]])
  if (nrow(tbl) < 1) {
    stop("Explorer profile table is empty: ", level)
  }
}

if (nrow(data.table::as.data.table(result$bundle$peptide_map)) < 1) {
  stop("Explorer peptide map is empty.")
}

cat("explorer_app_smoke_ok\n")
cat("bundle_file:", result$bundle_file, "\n")

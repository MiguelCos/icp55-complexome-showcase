# Build the viewer from the finished conventional analysis in a fresh directory.
# Arguments: archived R5 runtime, completed R5 run, new output directory.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Supply runtime, scientific run and new viewer directory.")
runtime <- normalizePath(args[1], winslash = "/")
parent <- normalizePath(args[2], winslash = "/")
if (dir.exists(args[3]) || !dir.create(args[3], recursive = TRUE)) stop("Use a fresh viewer directory.")
derived <- normalizePath(args[3], winslash = "/")
main <- file.path(runtime, "main")
options(standard_pipeline.main_dir = main)
source(file.path(main, "support_scripts", "pipeline_stages.R"))

reports <- file.path(parent, "reports")
parameters <- list.files(reports, "^parameter_report_.*[.]yaml$", full.names = TRUE)
if (length(parameters) != 1L) stop("Expected one parameter report in a fresh scientific run.")
decision <- jsonlite::read_json(file.path(reports, "analysis_focus_contract.json"))
cfg <- analysis_focus_apply_config(yaml::read_yaml(parameters), decision)
cfg$main_dir <- main

# Use the same terminal tables and the 4,000-edge display limit as the successful R5v1 export.
terminal <- data.table::fread(file.path(reports, "terminal_exports_summary.tsv"))
one_output <- function(role) {
  path <- terminal$file[terminal$output_type == role]
  stopifnot(length(path) == 1L, file.exists(path))
  path
}
cfg$data_viewer$input$profile_tsv <- one_output("combined_viewer_tsv")
cfg$data_viewer$input$metadata_json <- one_output("combined_viewer_json")
cfg$data_viewer$input$interaction_edges_tsv <- file.path(
  parent, "data", "output", "interaction_scoring", "interaction_feature_network_edges.tsv"
)
cfg$data_viewer$minimal$max_network_edges <- 4000L
cfg$data_viewer$output_dir <- file.path(derived, "data_viewer")
cfg$data_viewer$portal_package$output_dir <- file.path(derived, "portal_bundle")
cfg$cache$enabled <- FALSE
cfg$cache$dir <- cfg$cache$path_abs <- file.path(derived, "cache")
cfg$paths$reports_dir <- cfg$reports_dir <- file.path(derived, "reports")
cfg$steps$run <- "data_viewer"
dir.create(cfg$reports_dir)
result <- stage_data_viewer_calibrated(cfg, targets = c("minimal", "quant"))
stopifnot(file.exists(result$manifest))
cat("Viewer:", result$manifest, "\n")

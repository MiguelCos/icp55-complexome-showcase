#!/usr/bin/env Rscript

script_args <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", script_args[grepl("^--file=", script_args)][1L])
if (is.na(script_file) || !nzchar(script_file)) script_file <- file.path(getwd(), "scripts", "package_portal_viewer.R")
repo_root <- dirname(dirname(normalizePath(script_file, winslash = "/", mustWork = TRUE)))
main_dir <- file.path(repo_root, "main")
options(standard_pipeline.main_dir = main_dir)
source(file.path(main_dir, "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(main_dir, "support_scripts", "data_viewer.R"), local = FALSE)

usage <- paste(
  "Package an existing complexome-viewer-v1 canonical bundle for portal transfer.",
  "",
  "Usage:",
  "  Rscript scripts/package_portal_viewer.R --bundle PATH --output PATH --mode network|quantitative [--config PATH] [--no-zip]",
  sep = "\n"
)

args <- commandArgs(trailingOnly = TRUE)
value <- function(name) {
  prefix <- paste0("--", name, "=")
  inline <- args[startsWith(args, prefix)]
  if (length(inline)) return(sub(prefix, "", inline[[1L]], fixed = TRUE))
  index <- match(paste0("--", name), args)
  if (!is.na(index) && index < length(args)) return(args[[index + 1L]])
  NULL
}
if (any(args %in% c("--help", "-h"))) {
  cat(usage, "\n")
  quit(save = "no", status = 0L)
}
bundle <- value("bundle")
output <- value("output")
mode <- value("mode")
config <- value("config")
if (is.null(bundle) || is.null(output) || is.null(mode)) stop(usage, call. = FALSE)

cfg <- if (!is.null(config)) load_pipeline_config(config) else list(root_dir = getwd(), project = list())
portal_cfg <- cfg$data_viewer$portal_package %||% list()
result <- write_complexome_portal_package_from_bundle(
  bundle_dir = bundle,
  output_dir = output,
  dataset_mode = mode,
  cfg = cfg,
  portal_cfg = portal_cfg,
  create_zip = !"--no-zip" %in% args
)
cat(jsonlite::toJSON(result, auto_unbox = TRUE, pretty = TRUE, null = "null"), "\n")

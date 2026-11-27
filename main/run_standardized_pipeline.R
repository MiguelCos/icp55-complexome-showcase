#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
script_arg <- script_arg[grepl("^--file=", script_arg)]
script_file <- if (length(script_arg) > 0) {
  normalizePath(sub("^--file=", "", script_arg[[1]]), winslash = "/", mustWork = TRUE)
} else {
  NA_character_
}

if (is.na(script_file)) {
  script_file <- tryCatch(normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE), error = function(e) NA_character_)
}

if (is.na(script_file)) {
  script_file <- normalizePath(file.path(getwd(), "main", "run_standardized_pipeline.R"), winslash = "/", mustWork = FALSE)
}

main_dir <- dirname(script_file)
options(standard_pipeline.main_dir = main_dir)

source(file.path(main_dir, "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(main_dir, "support_scripts", "pipeline_stages.R"), local = FALSE)

args <- parse_cli_args(commandArgs(trailingOnly = TRUE))

if (isTRUE(args$list_stages)) {
  print(list_standardized_pipeline_stages())
  quit(save = "no", status = 0)
}

config_path <- args$config %||% file.path(main_dir, "config", "pipeline_config_template.yaml")
cfg <- load_pipeline_config(config_path)

if (isTRUE(args$write_report)) {
  write_parameter_report(cfg)
}

results <- run_standardized_pipeline(cfg, stages = args$stages, force = isTRUE(args$force))
print(names(results))
# Run the public R API from a source checkout or the archived R5 runtime.
# Rscript --vanilla scripts/run_native.R RUNTIME_DIRECTORY --config CONFIG [--validate]
arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) < 2L) stop("Supply a runtime directory followed by CLI arguments.")
runtime <- normalizePath(arguments[1], winslash = "/", mustWork = TRUE)
stopifnot(file.exists(file.path(runtime, "main", "run_standardized_pipeline.R")))
Sys.setenv(COMPLEXOME_PIPELINE_ROOT = runtime)
for (file in list.files(file.path(runtime, "R"), pattern = "[.]R$", full.names = TRUE)) {
  sys.source(file, envir = .GlobalEnv)
}
status <- complexome_cli(arguments[-1])
quit(save = "no", status = as.integer(status))

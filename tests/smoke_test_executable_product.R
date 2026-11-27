#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
script_arg <- script_arg[grepl("^--file=", script_arg)]
script_file <- normalizePath(
  sub("^--file=", "", script_arg[[1L]]),
  winslash = "/",
  mustWork = TRUE
)
repo_root <- normalizePath(
  file.path(dirname(script_file), ".."),
  winslash = "/"
)

if (!requireNamespace("devtools", quietly = TRUE)) {
  stop("Package `devtools` is required for executable-product smoke testing.")
}
devtools::load_all(repo_root, quiet = TRUE)

example_project <- file.path(
  repo_root,
  "examples-repository",
  "projects",
  "synthetic-first-pass"
)
config <- file.path(example_project, "pipeline_config.yaml")
validation <- complexProteoformTerminomics::complexome_validate_config(
  config,
  project_dir = example_project
)
stopifnot(isTRUE(validation$valid))

stages <- complexProteoformTerminomics::complexome_list_stages()
stopifnot(
  identical(stages$stage[[1L]], "contracts"),
  identical(tail(stages$stage, 1L), "data_viewer")
)

ps_runner <- file.path(repo_root, "bin", "complexome-run.ps1")
ps_output <- system2(
  "powershell.exe",
  c(
    "-NoProfile",
    "-ExecutionPolicy",
    "Bypass",
    "-File", shQuote(ps_runner),
    "-Project", shQuote(example_project),
    "-Config", "pipeline_config.yaml",
    "-DryRun"
  ),
  stdout = TRUE,
  stderr = TRUE
)
stopifnot(
  any(grepl("docker run", ps_output, fixed = TRUE)),
  any(grepl("/work/pipeline_config.yaml", ps_output, fixed = TRUE))
)

dockerfile <- readLines(file.path(repo_root, "Dockerfile"))
stopifnot(
  any(grepl("rocker/r-ver:4.4.3", dockerfile, fixed = TRUE)),
  any(grepl("renv::restore", dockerfile, fixed = TRUE))
)

lock <- renv::lockfile_read(file.path(repo_root, "renv.lock"))
stopifnot(
  identical(lock$R$Version, "4.4.3"),
  identical(
    lock$Packages$CCprofiler$RemoteSha,
    "31a304359f425f0d947827cea2a510ead7e18150"
  ),
  identical(
    lock$Packages$TermineR$RemoteSha,
    "ab2f5724137491d9af605678d4c3b94940b783a9"
  )
)

message("executable_product_smoke_ok")


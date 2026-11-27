.complexome_write_run_provenance <- function(
    validation,
    path,
    status,
    started_at,
    finished_at = NULL,
    command = NULL,
    exit_status = NULL,
    error = NULL,
    runtime_root = NULL) {
  resolved <- validation$resolved
  input_records <- lapply(names(resolved$input_paths), function(key) {
    input_path <- resolved$input_paths[[key]]
    if (is.null(input_path) || !file.exists(input_path) || dir.exists(input_path)) {
      return(NULL)
    }
    list(
      semantic_key = key,
      path = .complexome_relative_path(input_path, resolved$project_root),
      size_bytes = unname(file.info(input_path)$size),
      sha256 = .complexome_hash_file(input_path)
    )
  })
  input_records <- Filter(Negate(is.null), input_records)
  provenance <- list(
    schema_version = "complexome-run-provenance-v1",
    product_version = complexome_version(),
    status = status,
    started_at = started_at,
    finished_at = finished_at,
    exit_status = exit_status,
    error = error,
    command = command,
    config = .complexome_relative_path(
      resolved$config_path,
      resolved$project_root
    ),
    config_sha256 = .complexome_hash_file(resolved$config_path),
    project_id = .complexome_null_coalesce(
      resolved$config$project$id,
      basename(resolved$project_root)
    ),
    runtime = list(
      root = runtime_root,
      git_commit = if (is.null(runtime_root)) NA_character_ else .complexome_git_commit(runtime_root),
      packages = .complexome_package_versions()
    ),
    inputs = input_records
  )
  .complexome_write_json(provenance, path)
}

.complexome_copy_resolved_report <- function(reports_dir) {
  reports <- list.files(
    reports_dir,
    pattern = "^parameter_report_[0-9]{8}_[0-9]{6}\\.yaml$",
    full.names = TRUE
  )
  if (!length(reports)) return(NULL)
  latest <- reports[[which.max(file.info(reports)$mtime)]]
  stable <- file.path(reports_dir, "resolved_pipeline_config.yaml")
  if (!file.copy(latest, stable, overwrite = TRUE)) return(NULL)
  normalizePath(stable, winslash = "/", mustWork = TRUE)
}

.complexome_stop_invalid <- function(validation) {
  if (!isTRUE(validation$valid)) {
    stop(
      paste(c("Pipeline project validation failed:", validation$errors), collapse = "\n- "),
      call. = FALSE
    )
  }
  invisible(validation)
}

#' Execute the complexome pipeline through its stable CLI boundary
#'
#' The scientific runtime is deliberately run in a child R process. This keeps
#' its legacy sourced functions private and gives callers reliable process exit
#' semantics.
#'
#' @param config Pipeline YAML configuration.
#' @param stages Optional canonical stages. `NULL` follows YAML routing.
#' @param force Recompute requested stages.
#' @param write_report Write the resolved parameter and R session report.
#' @param runtime_root Optional repository/runtime root.
#' @param project_dir Optional project boundary for safe write validation.
#' @param validate Validate public input and output-path contracts first.
#' @param rscript Rscript executable.
#' @return A `complexome_run` object. A non-zero child exit raises an error
#'   after recording provenance and the artifact manifest.
#' @export
complexome_run <- function(
    config,
    stages = NULL,
    force = FALSE,
    write_report = TRUE,
    runtime_root = NULL,
    project_dir = NULL,
    validate = TRUE,
    rscript = file.path(R.home("bin"), "Rscript")) {
  validation <- complexome_validate_config(
    config,
    project_dir = project_dir,
    require_inputs = validate,
    enforce_project_boundary = TRUE
  )
  .complexome_stop_invalid(validation)
  resolved <- validation$resolved
  runtime_root <- complexome_runtime_root(runtime_root)
  script <- file.path(runtime_root, "main", "run_standardized_pipeline.R")
  reports_dir <- resolved$output_paths$reports_dir
  dir.create(reports_dir, recursive = TRUE, showWarnings = FALSE)
  provenance_path <- file.path(reports_dir, "run_provenance.json")

  args <- c(script, paste0("--config=", resolved$config_path))
  if (!is.null(stages) && length(stages)) {
    unknown <- setdiff(stages, .complexome_stages)
    if (length(unknown)) {
      stop("Unknown pipeline stages: ", paste(unknown, collapse = ", "), call. = FALSE)
    }
    args <- c(args, paste0("--stages=", paste(stages, collapse = ",")))
  }
  if (isTRUE(force)) args <- c(args, "--force")
  if (isTRUE(write_report)) args <- c(args, "--write-report")

  shell_args <- vapply(args, shQuote, character(1))
  started_at <- .complexome_now()
  display_command <- paste(c(shQuote(rscript), shell_args), collapse = " ")
  .complexome_write_run_provenance(
    validation,
    provenance_path,
    status = "running",
    started_at = started_at,
    command = display_command,
    runtime_root = runtime_root
  )

  executor <- getOption("complexProteoformTerminomics.executor", getOption("complexomePipeline.executor", system2))
  raw_status <- tryCatch(
    executor(rscript, shell_args, stdout = "", stderr = ""),
    error = function(e) structure(127L, error = conditionMessage(e))
  )
  child_error <- attr(raw_status, "error")
  status <- if (is.null(raw_status)) 0L else as.integer(raw_status)
  completed <- identical(status, 0L)
  final_status <- if (completed) "complete" else "failed"

  if (completed && isTRUE(write_report)) {
    .complexome_copy_resolved_report(reports_dir)
  }
  .complexome_write_run_provenance(
    validation,
    provenance_path,
    status = final_status,
    started_at = started_at,
    finished_at = .complexome_now(),
    command = display_command,
    exit_status = status,
    error = child_error,
    runtime_root = runtime_root
  )
  manifest_path <- complexome_artifact_manifest(
    resolved$config_path,
    status = final_status
  )

  result <- list(
    status = final_status,
    exit_status = status,
    config = resolved$config_path,
    runtime_root = runtime_root,
    provenance = provenance_path,
    artifact_manifest = manifest_path
  )
  class(result) <- "complexome_run"
  if (!completed) {
    condition <- simpleError(paste0(
      "complexProteoformTerminomics exited with status ", status,
      ". Provenance: ", provenance_path
    ))
    attr(condition, "run") <- result
    stop(condition)
  }
  result
}

#' Build or rebuild the static viewer from a configured project
#'
#' @inheritParams complexome_run
#' @export
complexome_build_viewer <- function(
    config,
    force = FALSE,
    write_report = TRUE,
    runtime_root = NULL,
    project_dir = NULL,
    validate = TRUE,
    rscript = file.path(R.home("bin"), "Rscript")) {
  complexome_run(
    config = config,
    stages = c("terminal_exports", "data_viewer"),
    force = force,
    write_report = write_report,
    runtime_root = runtime_root,
    project_dir = project_dir,
    validate = validate,
    rscript = rscript
  )
}

#' @export
print.complexome_run <- function(x, ...) {
  cat(
    "complexProteoformTerminomics run:", x$status,
    "\nExit status:", x$exit_status,
    "\nArtifact manifest:", x$artifact_manifest,
    "\n"
  )
  invisible(x)
}


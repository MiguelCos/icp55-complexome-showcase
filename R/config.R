.complexome_merge_recursive <- function(x, y) {
  if (is.null(x)) return(y)
  if (is.null(y)) return(x)
  if (!is.list(x) || !is.list(y)) return(y)

  x_names <- names(x)
  y_names <- names(y)
  x_named <- length(x) == 0L || (!is.null(x_names) && all(nzchar(x_names)))
  y_named <- length(y) == 0L || (!is.null(y_names) && all(nzchar(y_names)))
  if (!x_named || !y_named) return(y)

  output <- x
  for (key in names(y)) {
    output[[key]] <- .complexome_merge_recursive(output[[key]], y[[key]])
  }
  output
}

.complexome_read_config_tree <- function(config_path, seen = character()) {
  config_path <- .complexome_normalize_path(config_path, must_work = TRUE)
  if (config_path %in% seen) {
    stop("Circular YAML `extends` chain at: ", config_path, call. = FALSE)
  }
  cfg <- yaml::read_yaml(config_path)
  if (is.null(cfg)) cfg <- list()
  extends <- cfg$extends
  cfg$extends <- NULL
  if (is.null(extends) || !length(extends) || !nzchar(as.character(extends[[1L]]))) {
    return(cfg)
  }
  base_path <- .complexome_normalize_path(
    as.character(extends[[1L]]),
    dirname(config_path),
    must_work = TRUE
  )
  base <- .complexome_read_config_tree(base_path, c(seen, config_path))
  .complexome_merge_recursive(base, cfg)
}

.complexome_path_within <- function(path, root) {
  path <- tolower(gsub("\\\\", "/", .complexome_normalize_path(path)))
  root <- tolower(gsub("\\\\", "/", .complexome_normalize_path(root)))
  identical(path, root) || startsWith(path, paste0(sub("/+$", "", root), "/"))
}

.complexome_first_path <- function(...) {
  values <- list(...)
  for (value in values) {
    if (!is.null(value) && length(value) && !is.na(value[[1L]]) &&
        nzchar(as.character(value[[1L]]))) {
      return(as.character(value[[1L]]))
    }
  }
  NULL
}

.complexome_resolve_declared_path <- function(path, root) {
  if (is.null(path)) return(NULL)
  .complexome_normalize_path(path, root)
}

#' Resolve the public YAML project configuration
#'
#' This resolves the YAML `extends` chain and public path fields without
#' loading RDS objects or running scientific stages.
#'
#' @param config Path to a pipeline YAML configuration.
#' @return A list with the merged configuration and normalized public paths.
#' @export
complexome_resolve_config <- function(config) {
  config_path <- .complexome_normalize_path(config, must_work = TRUE)
  cfg <- .complexome_read_config_tree(config_path)
  config_dir <- dirname(config_path)
  root <- .complexome_normalize_path(
    .complexome_null_coalesce(cfg$root_dir, "."),
    config_dir
  )

  mode <- as.character(.complexome_null_coalesce(cfg$input$mode, ""))
  input_path <- switch(
    mode,
    fragpipe_psm = .complexome_first_path(
      cfg$input$files$fragpipe_psm,
      cfg$paths$fragpipe_psm_tsv
    ),
    diann_report_parquet = .complexome_first_path(
      cfg$input$files$diann_report,
      cfg$paths$diann_report_parquet
    ),
    diann_report_tsv = .complexome_first_path(
      cfg$input$files$diann_report,
      cfg$paths$diann_report_tsv
    ),
    existing_pcp = .complexome_first_path(
      cfg$input$files$existing_pcp,
      cfg$paths$existing_pcp
    ),
    NULL
  )

  input_paths <- list(
    search_output = .complexome_resolve_declared_path(input_path, root),
    fraction_annotation = .complexome_resolve_declared_path(
      cfg$paths$fraction_annotation,
      root
    ),
    fasta = .complexome_resolve_declared_path(
      .complexome_first_path(cfg$paths$fasta_file, cfg$input$files$fasta),
      root
    ),
    protein_annotation = .complexome_resolve_declared_path(
      cfg$paths$protein_annotation,
      root
    ),
    calibration_table = .complexome_resolve_declared_path(
      .complexome_first_path(
        cfg$paths$calibration_table,
        cfg$mw_calibration$calibration_table
      ),
      root
    )
  )

  output_paths <- list(
    output_dir = .complexome_resolve_declared_path(
      .complexome_null_coalesce(cfg$paths$output_dir, "data/output"),
      root
    ),
    reports_dir = .complexome_resolve_declared_path(
      .complexome_null_coalesce(cfg$paths$reports_dir, "reports"),
      root
    ),
    prepared_dir = .complexome_resolve_declared_path(
      .complexome_null_coalesce(
        cfg$paths$prepared_dir,
        file.path(.complexome_null_coalesce(cfg$paths$output_dir, "data/output"), "prepared_inputs")
      ),
      root
    ),
    cache_dir = .complexome_resolve_declared_path(
      .complexome_null_coalesce(cfg$cache$dir, "cache_rds"),
      root
    ),
    artifacts_dir = .complexome_resolve_declared_path(
      .complexome_null_coalesce(cfg$artifacts$dir, "rds"),
      root
    ),
    data_viewer_dir = .complexome_resolve_declared_path(
      .complexome_null_coalesce(
        cfg$data_viewer$output_dir,
        file.path(.complexome_null_coalesce(cfg$paths$output_dir, "data/output"), "data_viewer")
      ),
      root
    ),
    portal_bundle_dir = .complexome_resolve_declared_path(
      .complexome_null_coalesce(
        cfg$data_viewer$portal_package$output_dir,
        file.path(.complexome_null_coalesce(cfg$paths$output_dir, "data/output"), "portal_bundle")
      ),
      root
    )
  )

  list(
    config = cfg,
    config_path = config_path,
    config_dir = config_dir,
    project_root = root,
    mode = mode,
    input_paths = input_paths,
    output_paths = output_paths
  )
}

#' Validate a pipeline project without executing scientific stages
#'
#' @param config Path to the pipeline YAML configuration.
#' @param project_dir Optional mounted project boundary. Defaults to the
#'   resolved `root_dir`.
#' @param require_inputs Require all four mandatory v0.1 inputs.
#' @param enforce_project_boundary Require configured output, cache, artifact,
#'   report, and viewer paths to remain within `project_dir`.
#' @return A `complexome_validation` object.
#' @export
complexome_validate_config <- function(
    config,
    project_dir = NULL,
    require_inputs = TRUE,
    enforce_project_boundary = TRUE) {
  resolved <- tryCatch(
    complexome_resolve_config(config),
    error = function(e) e
  )
  if (inherits(resolved, "error")) {
    result <- list(
      valid = FALSE,
      errors = conditionMessage(resolved),
      warnings = character(),
      resolved = NULL
    )
    class(result) <- "complexome_validation"
    return(result)
  }

  errors <- character()
  warnings <- character()
  allowed_modes <- c(
    "fragpipe_psm",
    "diann_report_parquet",
    "diann_report_tsv",
    "existing_pcp"
  )
  if (!resolved$mode %in% allowed_modes) {
    errors <- c(
      errors,
      paste0(
        "Unsupported input.mode `", resolved$mode,
        "`; expected one of: ", paste(allowed_modes, collapse = ", "), "."
      )
    )
  }

  mandatory <- resolved$input_paths[c(
    "search_output",
    "fraction_annotation",
    "fasta",
    "protein_annotation"
  )]
  if (isTRUE(require_inputs)) {
    for (key in names(mandatory)) {
      path <- mandatory[[key]]
      if (is.null(path)) {
        errors <- c(errors, paste0("Missing configured path for `", key, "`."))
      } else if (!file.exists(path) || dir.exists(path)) {
        errors <- c(errors, paste0("Required input `", key, "` is not a file: ", path))
      }
    }
  }

  if (!is.null(resolved$input_paths$calibration_table) &&
      !file.exists(resolved$input_paths$calibration_table)) {
    warnings <- c(
      warnings,
      paste0(
        "Calibration table is absent; auto routing will use the uncalibrated first pass: ",
        resolved$input_paths$calibration_table
      )
    )
  }

  boundary <- .complexome_normalize_path(
    .complexome_null_coalesce(project_dir, resolved$project_root)
  )
  if (isTRUE(enforce_project_boundary)) {
    if (!.complexome_path_within(resolved$config_path, boundary)) {
      errors <- c(errors, "The YAML config is outside the mounted project boundary.")
    }
    for (key in names(resolved$output_paths)) {
      path <- resolved$output_paths[[key]]
      if (!is.null(path) && !.complexome_path_within(path, boundary)) {
        errors <- c(
          errors,
          paste0("Write target `", key, "` is outside the project boundary: ", path)
        )
      }
    }
  }

  result <- list(
    valid = !length(errors),
    errors = unique(errors),
    warnings = unique(warnings),
    resolved = resolved,
    project_boundary = boundary
  )
  class(result) <- "complexome_validation"
  result
}

#' @export
print.complexome_validation <- function(x, ...) {
  cat(if (isTRUE(x$valid)) "Valid complexome project\n" else "Invalid complexome project\n")
  if (length(x$errors)) {
    cat("Errors:\n", paste0("- ", x$errors, collapse = "\n"), "\n", sep = "")
  }
  if (length(x$warnings)) {
    cat("Warnings:\n", paste0("- ", x$warnings, collapse = "\n"), "\n", sep = "")
  }
  invisible(x)
}

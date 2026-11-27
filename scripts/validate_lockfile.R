validate_lockfile_dependencies <- function(lockfile = "renv.lock") {
  if (!requireNamespace("renv", quietly = TRUE)) {
    stop("The renv package is required to validate the lockfile.", call. = FALSE)
  }
  if (!file.exists(lockfile)) {
    stop("Lockfile does not exist: ", lockfile, call. = FALSE)
  }

  lock <- renv::lockfile_read(lockfile)
  packages <- lock$Packages
  if (!is.list(packages) || is.null(names(packages)) || !length(packages)) {
    stop("Lockfile has no named package records: ", lockfile, call. = FALSE)
  }

  expected_r <- "4.4.3"
  expected_bioconductor <- "3.19"
  actual_r <- as.character(lock$R$Version %||% "")
  actual_bioconductor <- as.character(lock$Bioconductor$Version %||% "")
  if (!identical(actual_r, expected_r)) {
    stop("Lockfile R version is ", actual_r, "; expected ", expected_r, ".", call. = FALSE)
  }
  if (!identical(actual_bioconductor, expected_bioconductor)) {
    stop(
      "Lockfile Bioconductor version is ", actual_bioconductor,
      "; expected ", expected_bioconductor, ".",
      call. = FALSE
    )
  }

  required <- c(
    "AnnotationDbi", "arrow", "Biostrings", "CCprofiler", "data.table",
    "digest", "dplyr", "foreach", "ggplot2", "glmnet",
    "GOSemSim", "here", "igraph", "janitor", "jsonlite", "minpack.lm",
    "OmaDB", "ranger", "readr", "seqinr", "TermineR", "tidyselect", "yaml"
  )
  missing <- setdiff(required, names(packages))
  if (length(missing)) {
    stop(
      "Lockfile is missing required runtime packages: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  invalid_records <- names(packages)[vapply(
    packages,
    function(record) {
      !is.list(record) ||
        is.null(record$Package) || !nzchar(as.character(record$Package)) ||
        is.null(record$Version) || !nzchar(as.character(record$Version)) ||
        is.null(record$Source) || !nzchar(as.character(record$Source))
    },
    logical(1)
  )]
  if (length(invalid_records)) {
    stop(
      "Lockfile contains incomplete package records: ",
      paste(invalid_records, collapse = ", "),
      call. = FALSE
    )
  }

  expected_shas <- c(
    CCprofiler = "31a304359f425f0d947827cea2a510ead7e18150",
    TermineR = "ab2f5724137491d9af605678d4c3b94940b783a9"
  )
  mismatched_pins <- names(expected_shas)[vapply(
    names(expected_shas),
    function(package) {
      record <- packages[[package]]
      actual <- as.character(record$RemoteSha %||% record$RemoteRef %||% "")
      !identical(actual, unname(expected_shas[[package]]))
    },
    logical(1)
  )]
  if (length(mismatched_pins)) {
    stop(
      "Lockfile has unexpected upstream Git pins for: ",
      paste(mismatched_pins, collapse = ", "),
      call. = FALSE
    )
  }

  message(
    "Validated ", length(packages), " locked packages for R ", actual_r,
    " / Bioconductor ", actual_bioconductor, "."
  )
  invisible(TRUE)
}

`%||%` <- function(x, y) {
  if (is.null(x) || !length(x) || is.na(x[[1L]]) || !nzchar(as.character(x[[1L]]))) y else x
}

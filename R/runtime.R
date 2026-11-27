.complexome_is_runtime_root <- function(path) {
  is.character(path) &&
    length(path) == 1L &&
    nzchar(path) &&
    file.exists(file.path(path, "main", "run_standardized_pipeline.R"))
}

.complexome_normalize_path <- function(path, base = getwd(), must_work = FALSE) {
  if (is.null(path) || !length(path) || is.na(path[[1L]]) || !nzchar(path[[1L]])) {
    return(NULL)
  }
  path <- path[[1L]]
  is_absolute <- grepl("^([A-Za-z]:[\\\\/]|/|\\\\\\\\)", path)
  candidate <- if (is_absolute) path else file.path(base, path)
  normalizePath(candidate, winslash = "/", mustWork = must_work)
}

#' Locate the private scientific pipeline runtime
#'
#' The product package owns the public interface while the existing scientific
#' stages remain a private, versioned runtime for the v0.1 executable release.
#' Discovery checks an explicit argument, the
#' `COMPLEXOME_PIPELINE_ROOT` environment variable, an R option, the installed
#' package runtime directory, and nearby source-tree directories.
#'
#' @param root Optional explicit runtime repository root.
#' @param must_work Fail when no compatible runtime can be found.
#' @return A normalized runtime root, or `NULL` when `must_work = FALSE`.
#' @export
complexome_runtime_root <- function(root = NULL, must_work = TRUE) {
  package_runtime <- system.file("runtime", package = "complexProteoformTerminomics")
  candidates <- unique(Filter(
    function(x) !is.null(x) && length(x) == 1L && !is.na(x) && nzchar(x),
    list(
      root,
      Sys.getenv("COMPLEXOME_PIPELINE_ROOT", unset = ""),
      getOption("complexProteoformTerminomics.runtime_root", NULL),
      getOption("complexomePipeline.runtime_root", NULL),
      package_runtime,
      getwd(),
      dirname(getwd()),
      file.path(getwd(), "..", "..")
    )
  ))

  for (candidate in candidates) {
    candidate <- .complexome_normalize_path(candidate)
    if (.complexome_is_runtime_root(candidate)) {
      return(candidate)
    }
  }

  if (isTRUE(must_work)) {
    stop(
      "Could not find the complexProteoformTerminomics runtime. Set ",
      "COMPLEXOME_PIPELINE_ROOT to the repository root or pass `runtime_root`.",
      call. = FALSE
    )
  }
  NULL
}


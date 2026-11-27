`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

log_msg <- function(..., level = "INFO") {
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  message(sprintf("[%s] [%s] %s", ts, level, paste(..., collapse = " ")))
}

ensure_dir_path <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }

  invisible(path)
}

merge_recursive <- function(x, y) {
  if (is.null(x)) {
    return(y)
  }

  if (is.null(y)) {
    return(x)
  }

  if (!is.list(x) || !is.list(y)) {
    return(y)
  }

  x_names <- names(x)
  y_names <- names(y)
  x_is_named <- length(x) == 0L || (!is.null(x_names) && all(nzchar(x_names)))
  y_is_named <- length(y) == 0L || (!is.null(y_names) && all(nzchar(y_names)))

  if (!x_is_named || !y_is_named) {
    return(y)
  }

  names_union <- union(names(x), names(y))
  out <- vector("list", length(names_union))
  names(out) <- names_union

  for (name in names_union) {
    out[[name]] <- merge_recursive(x[[name]], y[[name]])
  }

  out
}

resolve_path_value <- function(path_value, base_dir) {
  if (is.null(path_value)) {
    return(NULL)
  }

  if (!is.character(path_value) || length(path_value) != 1) {
    return(path_value)
  }

  if (!nzchar(path_value)) {
    return(path_value)
  }

  if (grepl("^([A-Za-z]:|/)", path_value)) {
    return(normalizePath(path_value, winslash = "/", mustWork = FALSE))
  }

  normalizePath(file.path(base_dir, path_value), winslash = "/", mustWork = FALSE)
}

require_pkgs <- function(pkgs) {
  missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    stop(
      "Missing required packages: ",
      paste(missing_pkgs, collapse = ", "),
      ". Install them before running the pipeline."
    )
  }
}

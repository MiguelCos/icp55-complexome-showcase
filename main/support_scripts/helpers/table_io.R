read_required_tsv <- function(path, required_cols, label) {
  if (is.null(path) || !file.exists(path)) {
    stop(label, " file not found: ", path)
  }

  dt <- data.table::fread(path)
  missing_cols <- setdiff(required_cols, names(dt))

  if (length(missing_cols) > 0) {
    stop(label, " is missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  dt
}

read_serialized_object <- function(path) {
  if (is.null(path) || !file.exists(path)) {
    stop("Serialized object not found: ", path)
  }

  extension <- tolower(tools::file_ext(path))

  if (extension == "rds") {
    return(readRDS(path))
  }

  if (extension %in% c("rda", "rdata")) {
    env <- new.env(parent = emptyenv())
    object_names <- load(path, envir = env)
    if (length(object_names) < 1) {
      stop("No objects found in serialized file: ", path)
    }
    return(env[[object_names[[1]]]])
  }

  stop("Unsupported serialized object format: ", path)
}

resolve_first_existing_path <- function(candidates) {
  candidates <- candidates[!is.na(candidates) & nzchar(candidates)]
  for (candidate in unique(candidates)) {
    if (file.exists(candidate)) {
      return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
    }
  }
  NULL
}

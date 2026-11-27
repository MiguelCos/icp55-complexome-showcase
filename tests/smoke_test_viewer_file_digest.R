source("main/support_scripts/pipeline_utils.R")

source("data_viewer/R/exporter.R")

check_file_digest <- function() {
  fixtures <- c(
    tempfile(fileext = ".bin"),
    tempfile(fileext = ".empty")
  )

  on.exit(unlink(fixtures), add = TRUE)

  payload <- as.raw(c(rep(0:255, 8192), 13, 10, 10, 13, 0))

  writeBin(payload, fixtures[[1L]])

  writeBin(raw(), fixtures[[2L]])

  verify <- function(path, hash_function = data_viewer_file_digest) {
    bytes <- readBin(
      path,
      what = "raw",
      n = file.info(path)$size
    )

    for (algorithm in c("sha256", "md5")) {
      expected <- digest::digest(
        bytes,
        algo = algorithm,
        serialize = FALSE
      )

      actual <- hash_function(
        path,
        algo = algorithm
      )

      encoded <- jsonlite::toJSON(
        list(hash = actual),
        auto_unbox = TRUE
      )

      stopifnot(
        identical(actual, expected),
        identical(class(actual), "character"),
        identical(jsonlite::fromJSON(encoded)$hash, expected)
      )
    }
  }

  for (path in c(fixtures, commandArgs(trailingOnly = TRUE))) {
    stopifnot(file.exists(path))

    verify(path)
  }

  native_hash <- data_viewer_file_digest

  environment(native_hash) <- list2env(
    list(requireNamespace = function(...) FALSE),
    parent = environment(data_viewer_file_digest)
  )

  for (path in fixtures) verify(path, native_hash)

  check_native_copy_fallback <- function() {
    namespace <- asNamespace("digest")

    original_digest <- get("digest", envir = namespace)

    restore_digest <- function() {
      unlockBinding("digest", namespace)

      assign("digest", original_digest, envir = namespace)

      lockBinding("digest", namespace)
    }

    on.exit(restore_digest(), add = TRUE)

    unlockBinding("digest", namespace)

    assign(
      "digest",
      function(..., file = FALSE) {
        if (identical(file, fixtures[[1L]])) stop("Simulated native path access failure.")

        original_digest(..., file = file)
      },
      envir = namespace
    )

    lockBinding("digest", namespace)

    temporary_paths <- character()

    copy_hash <- data_viewer_file_digest

    environment(copy_hash) <- list2env(
      list(
        requireNamespace = function(...) FALSE,
        tempfile = function(...) {
          path <- base::tempfile(...)

          temporary_paths <<- c(temporary_paths, path)

          path
        }
      ),
      parent = environment(data_viewer_file_digest)
    )

    verify(fixtures[[1L]], copy_hash)

    stopifnot(
      length(temporary_paths) == 2L,
      !any(file.exists(temporary_paths)),
      file.exists(fixtures[[1L]])
    )
  }

  check_native_copy_fallback()
}

check_file_digest()

cat("PASS: bounded viewer hashes preserve exact binary and empty-file SHA-256/MD5, JSON strings and native fallback cleanup.\n")

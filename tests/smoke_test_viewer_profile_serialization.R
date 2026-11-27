#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = TRUE)

repository <- normalizePath(
  if (length(arguments)) arguments[[1L]] else getwd(),
  winslash = "/",
  mustWork = TRUE
)

source(file.path(repository, "main/support_scripts/pipeline_utils.R"))

source(file.path(repository, "data_viewer/R/legacy_minimal_adapter.R"))

source(file.path(repository, "data_viewer/R/exporter.R"))

check_profiles <- function(row_count, column_count) {
  special_values <- c(
    NA_real_, NaN, Inf, -Inf, 0, -0, .Machine$double.xmin,
    .Machine$double.xmax, pi, 1e-15, 1e15, 0.1234567890123456
  )

  profiles <- data.table::data.table(
    entity_id = paste0("P", seq_len(row_count)),
    entity_type = rep("protein", row_count),
    protein_id = paste0("P", seq_len(row_count))
  )

  if (!row_count) {
    profiles <- profiles[0L]
  }

  for (column_index in seq_len(column_count)) {
    column_values <- rep(special_values, length.out = row_count + column_index)

    profiles[, (paste0("lane1|", column_index)) := tail(column_values, row_count)]
  }

  # Also exercise numeric coercion through the normal entry point.
  if (column_count > 1L) {
    profiles[, `lane1|2` := as.character(`lane1|2`)]
  }

  normalized <- data_viewer_normalize_profiles(
    profiles,
    cfg = list(root_dir = repository),
    profile_pattern = "^[^|]+\\|[1-9][0-9]*$",
    id_column = "entity_id",
    fasta_annotation = data.table::data.table()
  )

  values <- normalized$canonical[, normalized$profile_columns, with = FALSE]

  expected <- lapply(seq_len(nrow(values)), function(index) {
    unname(as.numeric(unlist(values[index], use.names = FALSE)))
  })

  expected_browser <- data.table::copy(normalized$browser)

  expected_browser[, values := list(expected)]

  stopifnot(
    identical(normalized$browser, expected_browser),
    identical(normalized$browser$values, expected),
    is.list(normalized$browser$values),
    all(vapply(normalized$browser$values, typeof, character(1)) == "double"),
    all(vapply(normalized$browser$values, is.null, logical(1)) == FALSE),
    all(vapply(normalized$browser$values, function(row) is.null(names(row)), logical(1)))
  )

  if (row_count > 1L) {
    legacy_browser <- data.table::copy(normalized$browser)

    legacy_browser[, values := expected]

    stopifnot(identical(normalized$browser, legacy_browser))
  }

  columnar_payload <- data_viewer_columnar_payload(normalized$browser)

  serialized <- jsonlite::toJSON(
    columnar_payload,
    auto_unbox = TRUE,
    null = "null",
    na = "null",
    digits = NA
  )

  if (column_count > 1L) {
    legacy_payload <- columnar_payload

    legacy_payload$data[[match("values", names(normalized$browser))]] <- I(unname(expected))

    legacy_serialized <- jsonlite::toJSON(
      legacy_payload,
      auto_unbox = TRUE,
      null = "null",
      na = "null",
      digits = NA
    )

    stopifnot(identical(serialized, legacy_serialized))
  }

  payload <- jsonlite::fromJSON(
    serialized,
    simplifyVector = FALSE
  )

  json_values <- payload$data[[match("values", unlist(payload$columns))]]

  stopifnot(
    is.list(json_values),
    length(json_values) == row_count,
    all(vapply(json_values, is.list, logical(1))),
    all(lengths(json_values) == column_count)
  )

  for (row_index in seq_len(row_count)) {
    expected_json_row <- jsonlite::fromJSON(
      jsonlite::toJSON(
        I(expected[[row_index]]),
        auto_unbox = TRUE,
        null = "null",
        na = "null",
        digits = NA
      ),
      simplifyVector = FALSE
    )

    stopifnot(identical(json_values[[row_index]], expected_json_row))
  }
}

check_profiles(37L, 479L)

check_profiles(0L, 479L)

check_profiles(1L, 479L)

check_profiles(37L, 1L)

check_profiles(0L, 1L)

check_profiles(1L, 1L)

cat("viewer_profile_serialization_smoke_ok\n")

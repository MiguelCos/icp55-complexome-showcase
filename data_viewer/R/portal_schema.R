# Runtime support for the versioned portal-transfer data dictionary.

data_viewer_portal_schema_root <- function() {
  main_dir <- getOption("standard_pipeline.main_dir", default = file.path(getwd(), "main"))
  candidates <- c(
    file.path(dirname(main_dir), "data_viewer", "schema"),
    file.path(getwd(), "data_viewer", "schema"),
    file.path(dirname(getwd()), "data_viewer", "schema")
  )
  found <- candidates[dir.exists(candidates)][1L]
  if (is.na(found)) stop("Could not locate the portal data-schema directory.", call. = FALSE)
  normalizePath(found, winslash = "/", mustWork = TRUE)
}

data_viewer_portal_dictionary_path <- function() {
  file.path(data_viewer_portal_schema_root(), "portal_data_dictionary_v1.0.0.json")
}

data_viewer_portal_load_dictionary <- function(path = data_viewer_portal_dictionary_path()) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Loading the portal data dictionary requires the R package jsonlite.", call. = FALSE)
  }
  dictionary <- jsonlite::read_json(path, simplifyVector = FALSE)
  if (!identical(as.character(dictionary$contract_version %||% ""), data_viewer_portal_contract_version)) {
    stop("Portal data-dictionary contract_version does not match the exporter.", call. = FALSE)
  }
  version <- as.character(dictionary$dictionary_version %||% "")
  if (!grepl("^[1-9][0-9]*\\.[0-9]+\\.[0-9]+$", version)) {
    stop("Portal data dictionary has an invalid dictionary_version.", call. = FALSE)
  }
  required_artifacts <- c(
    "metadata", "profiles", "network_edges", "network_nodes",
    "differential_abundance", "profile_differential", "peptide_map",
    "profile_point_stats", "sample_annotations", "profile_peptide_evidence"
  )
  absent <- setdiff(required_artifacts, names(dictionary$artifacts %||% list()))
  if (length(absent)) {
    stop("Portal data dictionary is missing artifacts: ", paste(absent, collapse = ", "), call. = FALSE)
  }
  attr(dictionary, "path") <- normalizePath(path, winslash = "/", mustWork = TRUE)
  dictionary
}

data_viewer_portal_dictionary_identity <- function(dictionary = data_viewer_portal_load_dictionary()) {
  path <- attr(dictionary, "path") %||% data_viewer_portal_dictionary_path()
  list(
    id = as.character(dictionary$`$id` %||% ""),
    version = as.character(dictionary$dictionary_version),
    sha256 = data_viewer_portal_dictionary_sha256(path)
  )
}

data_viewer_portal_normalize_line_endings <- function(payload) {
  byte_values <- as.integer(payload)
  next_byte_is_lf <- c(byte_values[-1L] == 10L, FALSE)
  remove_cr_before_lf <- byte_values == 13L & next_byte_is_lf
  byte_values[byte_values == 13L] <- 10L
  as.raw(byte_values[!remove_cr_before_lf])
}

data_viewer_portal_dictionary_sha256 <- function(path) {
  size <- file.info(path)$size
  payload <- readBin(path, what = "raw", n = size)
  canonical <- data_viewer_portal_normalize_line_endings(payload)
  paste0("sha256:", digest::digest(canonical, algo = "sha256", serialize = FALSE))
}

data_viewer_portal_artifact_spec <- function(dictionary, artifact) {
  spec <- dictionary$artifacts[[artifact]]
  if (is.null(spec)) stop("Unknown portal data artifact: ", artifact, call. = FALSE)
  spec
}

data_viewer_portal_schema_strings <- function(value) {
  as.character(unlist(value %||% list(), use.names = FALSE))
}

data_viewer_portal_field_required <- function(spec, mode) {
  modes <- data_viewer_portal_schema_strings(spec$required_modes)
  isTRUE(spec$required) || mode %in% modes
}

data_viewer_portal_required_columns <- function(dictionary, artifact, mode) {
  columns <- data_viewer_portal_artifact_spec(dictionary, artifact)$columns %||% list()
  names(columns)[vapply(columns, data_viewer_portal_field_required, logical(1), mode = mode)]
}

data_viewer_portal_columns_by_type <- function(dictionary, artifact, type) {
  columns <- data_viewer_portal_artifact_spec(dictionary, artifact)$columns %||% list()
  names(columns)[vapply(
    columns,
    function(spec) identical(as.character(spec$type %||% ""), type),
    logical(1)
  )]
}

data_viewer_portal_artifact_required <- function(dictionary, artifact, mode) {
  presence <- data_viewer_portal_artifact_spec(dictionary, artifact)$presence %||% list()
  isTRUE(presence$always) || mode %in% data_viewer_portal_schema_strings(presence$required_modes)
}

data_viewer_portal_artifact_path <- function(dictionary, artifact) {
  as.character(data_viewer_portal_artifact_spec(dictionary, artifact)[["path"]] %||% "")
}

data_viewer_portal_schema_missing <- function(value, type = "string") {
  missing <- is.na(value)
  if (identical(type, "string")) missing <- missing | !nzchar(trimws(as.character(value)))
  missing
}

data_viewer_portal_schema_validate_values <- function(value, spec, label) {
  batch_size <- 100000L
  if (length(value) > batch_size) {
    errors <- character()
    for (start in seq.int(1L, length(value), by = batch_size)) {
      end <- min(start + batch_size - 1L, length(value))
      errors <- unique(c(errors, data_viewer_portal_schema_validate_values(value[start:end], spec, label)))
    }
    return(errors)
  }
  type <- as.character(spec$type %||% "string")
  missing <- data_viewer_portal_schema_missing(value, type)
  errors <- character()
  if (!isTRUE(spec$nullable) && any(missing)) {
    errors <- c(errors, paste0(label, " contains missing values but is not nullable."))
  }
  present <- !missing
  if (!any(present)) return(errors)
  original <- value[present]
  comparable <- original
  if (type %in% c("number", "integer")) {
    comparable <- suppressWarnings(as.numeric(as.character(original)))
    invalid <- !is.finite(comparable)
    if (identical(type, "integer")) invalid <- invalid | comparable != floor(comparable)
    if (any(invalid)) {
      errors <- c(errors, paste0(label, " contains values that are not valid ", type, "s."))
      comparable <- comparable[!invalid]
    }
  } else if (identical(type, "boolean")) {
    comparable <- if (is.logical(original)) {
      ifelse(original, "true", "false")
    } else {
      as.character(original)
    }
    invalid <- !comparable %in% c("true", "false")
    if (any(invalid)) errors <- c(errors, paste0(label, " contains values other than lowercase true/false."))
    comparable <- comparable[!invalid]
  } else if (identical(type, "string")) {
    comparable <- as.character(original)
  }
  if (!length(comparable)) return(errors)
  if (!is.null(spec$fixed_value)) {
    fixed <- as.character(unlist(spec$fixed_value, use.names = FALSE)[[1L]])
    if (any(as.character(comparable) != fixed)) errors <- c(errors, paste0(label, " does not use its fixed value."))
  }
  allowed <- unlist(spec$allowed_values %||% list(), use.names = FALSE)
  if (length(allowed) && any(!as.character(comparable) %in% as.character(allowed))) {
    errors <- c(errors, paste0(label, " contains values outside its allowed set."))
  }
  pattern <- as.character(spec$pattern %||% "")
  if (nzchar(pattern) && any(!grepl(pattern, as.character(comparable), perl = TRUE))) {
    errors <- c(errors, paste0(label, " contains values that do not match ", pattern, "."))
  }
  min_length <- suppressWarnings(as.integer(spec$min_length %||% NA_integer_))
  if (identical(type, "string") && is.finite(min_length) && any(nchar(as.character(comparable), type = "chars") < min_length)) {
    errors <- c(errors, paste0(label, " contains values shorter than ", min_length, " characters."))
  }
  if (type %in% c("number", "integer")) {
    minimum <- suppressWarnings(as.numeric(spec$minimum %||% NA_real_))
    maximum <- suppressWarnings(as.numeric(spec$maximum %||% NA_real_))
    exclusive_minimum <- suppressWarnings(as.numeric(spec$exclusive_minimum %||% NA_real_))
    if (is.finite(minimum) && any(comparable < minimum)) errors <- c(errors, paste0(label, " contains values below ", minimum, "."))
    if (is.finite(maximum) && any(comparable > maximum)) errors <- c(errors, paste0(label, " contains values above ", maximum, "."))
    if (is.finite(exclusive_minimum) && any(comparable <= exclusive_minimum)) errors <- c(errors, paste0(label, " contains values at or below ", exclusive_minimum, "."))
  }
  unique(errors)
}

data_viewer_portal_schema_key <- function(dt, columns) {
  if (!length(columns) || length(setdiff(columns, names(dt)))) return(character())
  values <- lapply(columns, function(column) {
    value <- as.character(dt[[column]])
    value[is.na(value)] <- ""
    value
  })
  do.call(paste, c(values, sep = "\r"))
}

data_viewer_portal_validate_table_schema <- function(
    table,
    artifact,
    dictionary,
    mode,
    profile_columns = character(),
    require_nonempty = NULL) {
  if (!data.table::is.data.table(table)) table <- data.table::as.data.table(table)
  spec <- data_viewer_portal_artifact_spec(dictionary, artifact)
  errors <- character()
  required <- data_viewer_portal_required_columns(dictionary, artifact, mode)
  absent <- setdiff(required, names(table))
  if (length(absent)) {
    errors <- c(errors, paste0(artifact, " is missing columns: ", paste(absent, collapse = ", ")))
    return(list(valid = FALSE, errors = errors, warnings = character()))
  }
  if (is.null(require_nonempty)) require_nonempty <- data_viewer_portal_artifact_required(dictionary, artifact, mode)
  minimum <- suppressWarnings(as.integer(spec$row_cardinality$minimum_when_present %||% 1L))
  if (isTRUE(require_nonempty) && nrow(table) < minimum) {
    message <- if (identical(minimum, 1L)) {
      paste0(artifact, " must contain at least one data row.")
    } else {
      paste0(artifact, " must contain at least ", minimum, " data rows.")
    }
    errors <- c(errors, message)
  }
  columns <- spec$columns %||% list()
  for (column in intersect(names(columns), names(table))) {
    errors <- c(errors, data_viewer_portal_schema_validate_values(table[[column]], columns[[column]], paste0(artifact, ".", column)))
  }
  dynamic <- spec$dynamic_columns %||% list()
  if (length(dynamic)) {
    dynamic_spec <- dynamic[[1L]]
    actual <- intersect(profile_columns, names(table))
    if (length(actual) < as.integer(dynamic_spec$min_occurs %||% 1L) || !identical(actual, profile_columns)) {
      errors <- c(errors, paste0(artifact, " does not contain all declared dynamic profile columns in order."))
    } else {
      for (column in actual) {
        errors <- c(errors, data_viewer_portal_schema_validate_values(table[[column]], dynamic_spec, paste0(artifact, ".", column)))
      }
    }
  }
  key_sets <- c(list(spec$primary_key %||% list()), spec$unique_keys %||% list())
  for (key in key_sets) {
    key <- data_viewer_portal_schema_strings(key)
    if (!length(key)) next
    if (length(setdiff(key, names(table)))) next
    missing_key <- Reduce(`|`, lapply(key, function(column) data_viewer_portal_schema_missing(table[[column]], "string")))
    if (any(missing_key)) errors <- c(errors, paste0(artifact, " key (", paste(key, collapse = ", "), ") contains missing values."))
    if (anyDuplicated(table, by = key)) errors <- c(errors, paste0(artifact, " key (", paste(key, collapse = ", "), ") is not unique."))
  }
  list(valid = !length(errors), errors = unique(errors), warnings = character())
}

data_viewer_portal_conform_table <- function(table, artifact, dictionary, copy_table = TRUE) {
  if (!data.table::is.data.table(table)) table <- data.table::as.data.table(table)
  if (copy_table) table <- data.table::copy(table)
  if (!nrow(table)) return(table)
  columns <- data_viewer_portal_artifact_spec(dictionary, artifact)$columns %||% list()
  for (column in intersect(names(columns), names(table))) {
    if (!identical(as.character(columns[[column]]$type %||% ""), "boolean")) next
    raw <- tolower(trimws(as.character(table[[column]])))
    raw[is.na(table[[column]]) | !nzchar(raw)] <- NA_character_
    raw[raw %in% c("1", "yes", "y")] <- "true"
    raw[raw %in% c("0", "no", "n")] <- "false"
    data.table::set(table, j = column, value = raw)
  }
  table
}

data_viewer_portal_json_native_type_valid <- function(value, type) {
  if (length(value) != 1L) return(FALSE)
  switch(
    type,
    string = is.character(value),
    integer = (is.integer(value) || (is.numeric(value) && !is.logical(value))) &&
      (is.na(value) || (is.finite(value) && value == floor(value))),
    number = (is.integer(value) || (is.numeric(value) && !is.logical(value))) &&
      (is.na(value) || is.finite(value)),
    boolean = is.logical(value),
    FALSE
  )
}

data_viewer_portal_json_date_time_valid <- function(value) {
  if (length(value) != 1L || is.na(value)) return(FALSE)
  value <- as.character(value)
  shape <- grepl(
    paste0(
      "^[0-9]{4}-(0[1-9]|1[0-2])-(0[1-9]|[12][0-9]|3[01])[Tt]",
      "([01][0-9]|2[0-3]):[0-5][0-9]:([0-5][0-9]|60)",
      "(\\.[0-9]+)?([Zz]|[+-]([01][0-9]|2[0-3]):[0-5][0-9])$"
    ),
    value,
    perl = TRUE
  )
  if (!shape) return(FALSE)
  date_text <- substr(value, 1L, 10L)
  parsed <- tryCatch(as.Date(date_text), error = function(error) as.Date(NA))
  !is.na(parsed) && identical(format(parsed, "%Y-%m-%d"), date_text)
}

data_viewer_portal_validate_json_value <- function(item, spec, mode, label) {
  if (is.null(item)) {
    if (isTRUE(spec$nullable)) return(character())
    return(paste0(label, " must not be null."))
  }
  type <- as.character(spec$type %||% "string")
  errors <- character()
  if (identical(type, "object")) {
    object_like <- is.list(item) && !is.null(names(item)) && all(nzchar(names(item)))
    if (!object_like) {
      errors <- c(errors, paste0(label, " must be an object."))
    } else {
      errors <- c(errors, data_viewer_portal_validate_json_fields(item, spec$fields %||% list(), mode, label))
    }
  } else if (identical(type, "array")) {
    array_like <- is.list(item) && is.null(names(item))
    if (!array_like) {
      errors <- c(errors, paste0(label, " must be an array."))
    } else {
      minimum <- suppressWarnings(as.integer(spec$min_items %||% 0L))
      if (length(item) < minimum) errors <- c(errors, paste0(label, " must contain at least ", minimum, " item(s)."))
      if (isTRUE(spec$unique_items) && anyDuplicated(vapply(item, jsonlite::toJSON, character(1), auto_unbox = TRUE, null = "null"))) {
        errors <- c(errors, paste0(label, " must contain unique items."))
      }
      item_spec <- spec$items %||% list(type = "string", nullable = TRUE, required = FALSE)
      for (index in seq_along(item)) {
        errors <- c(
          errors,
          data_viewer_portal_validate_json_value(item[[index]], item_spec, mode, paste0(label, "[", index, "]"))
        )
      }
    }
  } else if (!data_viewer_portal_json_native_type_valid(item, type)) {
    errors <- c(errors, paste0(label, " must be a JSON ", type, "."))
  } else {
    errors <- c(errors, data_viewer_portal_schema_validate_values(item, spec, label))
    format <- as.character(spec$format %||% "")
    if (identical(format, "date-time") && !data_viewer_portal_json_date_time_valid(item)) {
      errors <- c(errors, paste0(label, " must use RFC 3339 date-time format."))
    }
  }
  unique(errors)
}

data_viewer_portal_validate_json_fields <- function(value, fields, mode, prefix) {
  errors <- character()
  for (name in names(fields)) {
    spec <- fields[[name]]
    required <- data_viewer_portal_field_required(spec, mode)
    present <- is.list(value) && name %in% names(value)
    label <- paste0(prefix, ".", name)
    if (required && !present) {
      errors <- c(errors, paste0(label, " is required."))
      next
    }
    if (!present) next
    errors <- c(errors, data_viewer_portal_validate_json_value(value[[name]], spec, mode, label))
  }
  unique(errors)
}

data_viewer_portal_validate_metadata_schema <- function(metadata, dictionary, mode) {
  spec <- data_viewer_portal_artifact_spec(dictionary, "metadata")
  errors <- data_viewer_portal_validate_json_fields(metadata, spec$fields %||% list(), mode, "metadata")
  list(valid = !length(errors), errors = errors, warnings = character())
}

data_viewer_portal_validate_foreign_keys <- function(
    tables,
    dictionary,
    artifact = NULL,
    profile_columns = character()) {
  artifacts <- artifact %||% names(tables)
  errors <- character()
  warnings <- character()
  for (source_name in intersect(artifacts, names(dictionary$artifacts))) {
    if (identical(as.character(dictionary$artifacts[[source_name]]$format), "json")) next
    source <- tables[[source_name]]
    if (is.null(source) || !nrow(source)) next
    if (!data.table::is.data.table(source)) source <- data.table::as.data.table(source)
    rules <- dictionary$artifacts[[source_name]]$foreign_keys %||% list()
    for (rule in rules) {
      source_columns <- data_viewer_portal_schema_strings(rule$columns)
      target_name <- as.character(rule$references$artifact %||% "")
      target_columns <- data_viewer_portal_schema_strings(rule$references$columns)
      target <- tables[[target_name]]
      dynamic_target <- identical(target_name, "profiles") && identical(target_columns, "@dynamic_profile_columns")
      metadata_contrast_target <- identical(target_name, "metadata") &&
        identical(target_columns, "quantitative_analysis.contrasts[].contrast_id")
      target_available <- if (dynamic_target) {
        length(profile_columns) > 0L
      } else if (metadata_contrast_target) {
        is.list(target) && length(target$quantitative_analysis$contrasts %||% list()) > 0L
      } else {
        !is.null(target) && inherits(target, c("data.frame", "data.table")) && nrow(target) > 0L
      }
      if (!target_available) {
        if (!identical(as.character(rule$match), "when_target_present")) {
          message <- paste0(source_name, " foreign key target ", target_name, " is unavailable.")
          if (identical(as.character(rule$level), "must")) errors <- c(errors, message) else warnings <- c(warnings, message)
        }
        next
      }
      if (length(source_columns) != length(target_columns) || length(setdiff(source_columns, names(source))) ||
          (!dynamic_target && !metadata_contrast_target && length(setdiff(target_columns, names(target))))) {
        errors <- c(errors, paste0(source_name, " has an invalid dictionary foreign-key declaration."))
        next
      }
      source_key <- data_viewer_portal_schema_key(source, source_columns)
      match_mode <- as.character(rule$match)
      target_key <- if (dynamic_target) {
        if (identical(match_mode, "prefix")) {
          unique(sub("\\|[^|]+$", "", profile_columns, perl = TRUE))
        } else {
          unique(profile_columns)
        }
      } else if (metadata_contrast_target) {
        unique(vapply(
          target$quantitative_analysis$contrasts,
          function(item) as.character(item$contrast_id %||% ""),
          character(1)
        ))
      } else {
        unique(data_viewer_portal_schema_key(target, target_columns))
      }
      considered <- rep(TRUE, nrow(source))
      if (match_mode %in% c("all_nonempty", "when_target_present")) {
        considered <- !Reduce(`|`, lapply(source_columns, function(column) data_viewer_portal_schema_missing(source[[column]], "string")))
      }
      unresolved <- considered & !source_key %in% target_key
      if (any(unresolved)) {
        message <- paste0(sum(unresolved), " ", source_name, " row(s) violate foreign key to ", target_name, ".")
        if (identical(as.character(rule$level), "must")) errors <- c(errors, message) else warnings <- c(warnings, message)
      }
    }
  }
  list(valid = !length(errors), errors = unique(errors), warnings = unique(warnings))
}

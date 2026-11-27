# Canonical R exporter for the static complexome data viewer.
#
# The legacy adapter prepares sidecars for projects that still expose the
# historical standalone-minimal-viewer sources. Load it here so this file also
# works when sourced directly outside the pipeline wrapper.
if (!exists("minimal_viewer_standardize_peptide_map", mode = "function")) {
  .data_viewer_exporter_root <- dirname(normalizePath(
    getOption("standard_pipeline.main_dir", default = file.path(getwd(), "main")),
    winslash = "/", mustWork = FALSE
  ))
  source(file.path(.data_viewer_exporter_root, "data_viewer", "R", "legacy_minimal_adapter.R"), local = FALSE)
  rm(.data_viewer_exporter_root)
}

if (!exists("data_viewer_cleavage_files", mode = "function")) {
  .data_viewer_root <- dirname(normalizePath(
    getOption("standard_pipeline.main_dir", default = file.path(getwd(), "main")),
    winslash = "/", mustWork = FALSE
  ))
  source(file.path(.data_viewer_root, "data_viewer", "R", "cleavage_evidence.R"), local = FALSE)
  rm(.data_viewer_root)
}

data_viewer_contract_version <- "complexome-viewer-v1"

# Hash binary bytes incrementally so large evidence files stay memory-bounded.
# Optional OpenSSL connections support Windows/UNC paths that fail native checks.
data_viewer_file_digest <- function(file, algo = "sha256", serialize = FALSE) {
  if (algo %in% c("sha256", "md5") && requireNamespace("openssl", quietly = TRUE)) {
    connection <- base::file(
      file,
      open = "rb"
    )

    on.exit(close(connection), add = TRUE)

    hash_function <- getExportedValue(
      "openssl",
      algo
    )

    return(paste0(hash_function(connection)))
  }

  tryCatch(
    digest::digest(
      file = file,
      algo = algo,
      serialize = FALSE
    ),
    error = function(error) {
      temporary <- tempfile("complexome-hash-")

      on.exit(unlink(temporary), add = TRUE)

      copied <- file.copy(
        from = file,
        to = temporary,
        overwrite = FALSE,
        copy.mode = FALSE
      )

      if (!copied) stop(error)

      digest::digest(
        file = temporary,
        algo = algo,
        serialize = FALSE
      )
    }
  )
}

data_viewer_truthy <- function(x) {
  x %in% TRUE | tolower(data_viewer_character(x)) %in% c("true", "yes", "y", "1")
}

data_viewer_config <- function(cfg) {
  cfg$data_viewer %||% list()
}

# Profile matrices and their evidence joins remain in source fraction order.
# This declaration controls only the coordinate used to render profiles.
data_viewer_profile_x_axis_errors <- function(profile_x_axis, required = FALSE) {
  if (is.null(profile_x_axis)) {
    return(if (isTRUE(required)) "Viewer presentation.profile_x_axis is required." else character())
  }
  if (!is.list(profile_x_axis)) return("Viewer presentation.profile_x_axis must be an object.")

  scalar_character <- function(value) {
    value <- data_viewer_character(value)
    if (length(value) == 1L) value[[1L]] else ""
  }
  errors <- character()
  if (!identical(scalar_character(profile_x_axis$display_direction), "high_mw_left")) {
    errors <- c(errors, "Viewer presentation.profile_x_axis.display_direction must be high_mw_left.")
  }
  if (!identical(scalar_character(profile_x_axis$source_coordinate), "fraction_order")) {
    errors <- c(errors, "Viewer presentation.profile_x_axis.source_coordinate must be fraction_order.")
  }
  if (!identical(scalar_character(profile_x_axis$derived_coordinate), "calibrated_mw_kda")) {
    errors <- c(errors, "Viewer presentation.profile_x_axis.derived_coordinate must be calibrated_mw_kda.")
  }
  calibration_scope <- scalar_character(profile_x_axis$calibration_scope %||% "profile_column")
  if (!identical(calibration_scope, "profile_column")) {
    errors <- c(errors, "Viewer presentation.profile_x_axis.calibration_scope must be profile_column.")
  }
  if (!identical(scalar_character(profile_x_axis$behavior_when_mw_unavailable), "increasing_fraction_left_to_right")) {
    errors <- c(errors, "Viewer presentation.profile_x_axis.behavior_when_mw_unavailable must be increasing_fraction_left_to_right.")
  }
  if (!is.logical(profile_x_axis$mirror_profiles) || length(profile_x_axis$mirror_profiles) != 1L || is.na(profile_x_axis$mirror_profiles)) {
    errors <- c(errors, "Viewer presentation.profile_x_axis.mirror_profiles must be a non-missing boolean.")
  }
  errors
}

data_viewer_profile_x_axis <- function(cfg) {
  configured <- data_viewer_config(cfg)$presentation$profile_x_axis %||% list()
  profile_x_axis <- list(
    display_direction = as.character(configured$display_direction %||% "high_mw_left"),
    source_coordinate = as.character(configured$source_coordinate %||% "fraction_order"),
    derived_coordinate = as.character(configured$derived_coordinate %||% "calibrated_mw_kda"),
    calibration_scope = as.character(configured$calibration_scope %||% "profile_column"),
    behavior_when_mw_unavailable = as.character(configured$behavior_when_mw_unavailable %||% "increasing_fraction_left_to_right"),
    mirror_profiles = isTRUE(configured$mirror_profiles %||% FALSE)
  )
  errors <- data_viewer_profile_x_axis_errors(profile_x_axis, required = TRUE)
  if (length(errors)) stop(paste(errors, collapse = "\n"), call. = FALSE)
  profile_x_axis
}

data_viewer_resolve_path <- function(path, cfg, must_exist = FALSE) {
  if (is.null(path) || !length(path) || is.na(path[[1]]) || !nzchar(as.character(path[[1]]))) return(NULL)
  resolved <- resolve_path_value(as.character(path[[1]]), cfg$root_dir %||% cfg$config_dir %||% getwd())
  if (isTRUE(must_exist) && !file.exists(resolved)) return(NULL)
  resolved
}

data_viewer_output_dir <- function(cfg) {
  viewer_cfg <- data_viewer_config(cfg)
  configured <- viewer_cfg$output_dir %||% file.path(cfg$output_dir %||% "data/output", cfg$project$id %||% "project", "data_viewer")
  data_viewer_resolve_path(configured, cfg)
}

data_viewer_scaffold_dir <- function() {
  main_dir <- getOption("standard_pipeline.main_dir", default = file.path(getwd(), "main"))
  candidates <- c(
    file.path(dirname(main_dir), "data_viewer"),
    file.path(getwd(), "data_viewer"),
    file.path(dirname(getwd()), "data_viewer")
  )
  found <- candidates[dir.exists(candidates)][1]
  if (is.na(found)) stop("Could not locate the root data_viewer scaffold.")
  normalizePath(found, winslash = "/", mustWork = TRUE)
}

data_viewer_first_column <- function(dt, candidates, default = NULL) {
  hit <- candidates[candidates %in% names(dt)][1]
  if (is.na(hit)) default else hit
}

data_viewer_character <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

data_viewer_hash_bucket <- function(value, bucket_count) {
  vapply(data_viewer_character(value), function(item) {
    bytes <- as.integer(charToRaw(enc2utf8(item)))
    as.integer(sum(bytes) %% bucket_count)
  }, integer(1))
}

data_viewer_entity_key <- function(entity_type, entity_id) {
  paste0(data_viewer_character(entity_type), "::", data_viewer_character(entity_id))
}

data_viewer_profile_columns <- function(dt, pattern) {
  grep(pattern, names(dt), value = TRUE, perl = TRUE)
}

# Resolve one or many configured source files while retaining an optional
# condition declaration. This is required when condition-level tables share a
# generic filename and therefore cannot be safely classified from the path.
data_viewer_input_path_specs <- function(value, cfg, source_label = "Viewer source") {
  if (is.null(value) || !length(value)) return(list())
  entries <- if (is.list(value) && "path" %in% names(value)) list(value) else as.list(value)
  entry_names <- names(entries) %||% rep("", length(entries))
  specs <- lapply(seq_along(entries), function(index) {
    entry <- entries[[index]]
    entry_name <- entry_names[[index]] %||% ""
    path <- if (is.list(entry)) entry$path %||% entry$file %||% NULL else entry
    condition <- if (is.list(entry)) entry$condition %||% entry$group %||% entry_name else entry_name
    path <- data_viewer_character(path)
    condition <- data_viewer_character(condition)
    if (length(path) != 1L || !nzchar(path)) {
      stop(source_label, " entries must contain one non-empty `path`.", call. = FALSE)
    }
    resolved <- data_viewer_resolve_path(path, cfg, must_exist = TRUE)
    if (is.null(resolved)) {
      stop(source_label, " file is unavailable: ", path, call. = FALSE)
    }
    list(path = resolved, condition = if (length(condition)) condition[[1L]] else "")
  })
  specs
}

data_viewer_profile_source_specs <- function(profile_tsv, cfg) {
  if (is.null(profile_tsv) || !length(profile_tsv)) return(list())
  single_object <- is.list(profile_tsv) && any(c("path", "file", "profile_tsv") %in% names(profile_tsv))
  entries <- if (single_object) list(profile_tsv) else as.list(profile_tsv)
  entry_names <- names(entries) %||% rep("", length(entries))
  specs <- lapply(seq_along(entries), function(index) {
    entry <- entries[[index]]
    entry_name <- entry_names[[index]] %||% ""
    path_value <- if (is.list(entry)) entry$path %||% entry$file %||% entry$profile_tsv %||% NULL else entry
    condition <- if (is.list(entry)) entry$condition %||% entry$group %||% entry_name else entry_name
    metadata_value <- if (is.list(entry)) entry$metadata_json %||% entry$metadata %||% NULL else NULL
    path_value <- data_viewer_character(path_value)
    condition <- data_viewer_character(condition)
    if (length(path_value) != 1L || !nzchar(path_value)) {
      stop("Viewer profile source entries must contain one non-empty `path`.", call. = FALSE)
    }
    path <- data_viewer_resolve_path(path_value, cfg, must_exist = TRUE)
    if (is.null(path)) stop("Viewer profile source file is unavailable: ", path_value, call. = FALSE)
    metadata_json <- NULL
    if (!is.null(metadata_value)) {
      metadata_value <- data_viewer_character(metadata_value)
      if (length(metadata_value) != 1L || !nzchar(metadata_value)) {
        stop("Viewer profile source `metadata_json` must be one non-empty path.", call. = FALSE)
      }
      metadata_json <- data_viewer_resolve_path(metadata_value, cfg, must_exist = TRUE)
      if (is.null(metadata_json)) {
        stop("Viewer profile source metadata is unavailable: ", metadata_value, call. = FALSE)
      }
    }
    list(
      path = path,
      condition = if (length(condition)) condition[[1L]] else "",
      metadata_json = metadata_json
    )
  })
  paths <- vapply(specs, `[[`, character(1), "path")
  if (anyDuplicated(paths)) stop("Viewer profile source paths must be unique.", call. = FALSE)
  specs
}

data_viewer_profile_source_paths <- function(profile_tsv, cfg) {
  specs <- data_viewer_profile_source_specs(profile_tsv, cfg)
  vapply(specs, `[[`, character(1), "path")
}

# Return the exact expected-MW value associated with each source profile
# column. Independent BN lanes may have different fraction counts and
# calibrations, so values are keyed by profile_column rather than recycled by
# fraction_order across sources.
data_viewer_source_profile_mw <- function(source_specs, profile_pattern) {
  if (!length(source_specs)) return(setNames(numeric(), character()))
  has_metadata <- vapply(source_specs, function(spec) !is.null(spec$metadata_json), logical(1))
  if (!any(has_metadata)) return(setNames(numeric(), character()))
  if (!all(has_metadata)) {
    stop("Every profile source must declare `metadata_json` when per-source calibration metadata is used.", call. = FALSE)
  }
  axes <- data.table::rbindlist(lapply(seq_along(source_specs), function(index) {
    spec <- source_specs[[index]]
    header <- data.table::fread(spec$path, nrows = 0L, showProgress = FALSE)
    profile_columns <- data_viewer_profile_columns(header, profile_pattern)
    if (!length(profile_columns)) {
      stop("Viewer profile source has no profile columns matching `", profile_pattern, "`: ", basename(spec$path), call. = FALSE)
    }
    metadata <- jsonlite::read_json(spec$metadata_json, simplifyVector = FALSE)
    mw <- suppressWarnings(as.numeric(unlist(metadata$MW %||% numeric(), use.names = FALSE)))
    if (length(mw) != length(profile_columns)) {
      stop(
        "Viewer profile source metadata MW length does not match its profile-column count: ",
        basename(spec$metadata_json), " (", length(mw), " MW values for ", length(profile_columns), " columns).",
        call. = FALSE
      )
    }
    if (any(!is.finite(mw)) || any(mw <= 0)) {
      stop("Viewer profile source metadata MW values must be finite and positive: ", basename(spec$metadata_json), call. = FALSE)
    }
    data.table::data.table(
      profile_column = profile_columns,
      calibrated_mw = mw,
      source_index = index
    )
  }), use.names = TRUE)
  conflicts <- axes[, .(mw_range = max(calibrated_mw) - min(calibrated_mw)), by = profile_column][mw_range > 1e-9]
  if (nrow(conflicts)) {
    stop("Conflicting per-source MW values were declared for profile column: ", conflicts$profile_column[[1L]], call. = FALSE)
  }
  axis <- unique(axes[, .(profile_column, calibrated_mw)], by = "profile_column")
  stats::setNames(axis$calibrated_mw, axis$profile_column)
}

data_viewer_first_populated <- function(value) {
  if (is.character(value)) {
    use <- which(!is.na(value) & nzchar(trimws(value)))
  } else {
    use <- which(!is.na(value))
  }
  if (length(use)) value[[use[[1L]]]] else value[[1L]]
}

data_viewer_sample_assignment_rows <- function(table, profile_pattern, key_columns) {
  type_column <- data_viewer_first_column(
    table,
    c("entity_type", "feature_type", "level")
  )

  if (is.null(type_column)) return(data.table::data.table())

  peptide_rows <- which(tolower(data_viewer_character(table[[type_column]])) == "peptide")

  if (!length(peptide_rows)) return(data.table::data.table())

  sample_names <- unique(
    sub(
      "\\|[^|]+$",
      "",
      data_viewer_profile_columns(
        table,
        profile_pattern
      )
    )
  )

  group_column <- data_viewer_first_column(
    table,
    c("proteoform_id", "Proteoform_ID")
  )

  group_ids <- if (is.null(group_column)) rep("", length(peptide_rows)) else data_viewer_character(table[[group_column]][peptide_rows])

  if ("Accession" %in% names(table)) {
    parent_ids <- rep(
      "",
      length(peptide_rows)
    )

    for (column in intersect(
      c("protein_id", "Uniprot_ID", "Protein.Group", "Protein", "Accession"),
      names(table)
    )) {
      missing <- which(!nzchar(parent_ids))

      if (!length(missing)) break

      parent_ids[missing] <- data_viewer_character(table[[column]][peptide_rows[missing]])
    }

    legacy_ids <- data_viewer_character(table$Accession[peptide_rows])

    use_legacy <- !nzchar(group_ids) & nzchar(legacy_ids) & legacy_ids != parent_ids

    group_ids[use_legacy] <- legacy_ids[use_legacy]
  }

  map_strings <- if ("proteoform_ids_by_sample" %in% names(table)) {
    data_viewer_character(table$proteoform_ids_by_sample[peptide_rows])
  } else rep("", length(peptide_rows))

  supplied_maps <- unique(map_strings[nzchar(map_strings)])

  parsed_maps <- lapply(
    supplied_maps,
    function(value) {
      parsed <- tryCatch(
        jsonlite::fromJSON(
          value,
          simplifyVector = FALSE
        ),
        error = function(error) NULL
      )

      valid_values <- is.list(parsed) && all(
        vapply(
          parsed,
          function(id) {
            is.character(id) && length(id) == 1L && !is.na(id)
          },
          logical(1)
        )
      )

      if (!grepl("^\\s*\\{", value) || !valid_values ||
          anyDuplicated(names(parsed)) || any(!nzchar(names(parsed)))) {
        stop(
          "proteoform_ids_by_sample must be a JSON object mapping sample names to group-ID strings.",
          call. = FALSE
        )
      }

      parsed
    }
  )

  map_index <- match(
    map_strings,
    supplied_maps
  )

  data.table::rbindlist(
    lapply(
      sample_names,
      function(sample_name) {
        assignments <- table[
          peptide_rows,
          ..key_columns
        ]

        sample_ids <- group_ids

        mapped_rows <- which(!is.na(map_index))

        if (length(mapped_rows)) {
          supplied_ids <- vapply(
            parsed_maps,
            function(mapping) mapping[[sample_name]] %||% NA_character_,
            character(1)
          )

          sample_ids[mapped_rows] <- supplied_ids[map_index[mapped_rows]]
        }

        assignments[
          ,
          `:=`(
            sample = sample_name,
            sample_proteoform_id = sample_ids
          )
        ]

        assignments
      }
    ),
    use.names = TRUE
  )
}

# Merge independent condition-level wide profile tables without changing their
# profile-column order or overwriting any intensity values. The stable identity
# is feature_type plus the configured viewer identifier whenever both exist.
data_viewer_read_profile_sources <- function(paths, profile_pattern, id_column = NULL) {
  if (!length(paths)) stop("No viewer profile source tables were supplied.", call. = FALSE)
  tables <- lapply(paths, data.table::fread)
  if (length(tables) == 1L) return(tables[[1L]])

  selected_id <- id_column %||% data_viewer_first_column(
    tables[[1L]],
    c("entity_id", "Viewer_ID", "profile_id", "proteoform_id", "peptide_id", "protein_id", "Accession", "Uniprot_ID")
  )
  if (is.null(selected_id) || !selected_id %in% names(tables[[1L]])) {
    stop("Multi-source viewer export requires a shared identifier column.", call. = FALSE)
  }
  if (!all(vapply(tables, function(table) selected_id %in% names(table), logical(1)))) {
    stop("Every multi-source viewer profile table must contain `", selected_id, "`.", call. = FALSE)
  }
  use_feature_type <- all(vapply(tables, function(table) "feature_type" %in% names(table), logical(1)))
  key_columns <- c(if (use_feature_type) "feature_type", selected_id)

  assignment_rows <- data.table::rbindlist(
    lapply(
      tables,
      data_viewer_sample_assignment_rows,
      profile_pattern = profile_pattern,
      key_columns = key_columns
    ),
    use.names = TRUE
  )

  assignment_maps <- data.table::data.table()

  if (nrow(assignment_rows)) {
    assignment_rows <- unique(assignment_rows)

    sample_keys <- c(
      key_columns,
      "sample"
    )

    conflicts <- assignment_rows[
      ,
      .(
        group_count = data.table::uniqueN(
          sample_proteoform_id,
          na.rm = TRUE
        )
      ),
      by = sample_keys
    ][group_count > 1L]

    if (nrow(conflicts)) {
      stop(
        "Conflicting peptide-group assignments for sample ",
        conflicts$sample[[1L]],
        " and entity ",
        conflicts[[selected_id]][[1L]],
        ".",
        call. = FALSE
      )
    }

    assignment_rows[
      ,
      has_assignment := any(!is.na(sample_proteoform_id)),
      by = sample_keys
    ]

    assignment_rows <- assignment_rows[!has_assignment | !is.na(sample_proteoform_id)]

    assignment_maps <- assignment_rows[
      ,
      {
        known <- !is.na(sample_proteoform_id)

        mapping <- if (any(known)) as.character(
          jsonlite::toJSON(
            stats::setNames(
              as.list(sample_proteoform_id[known]),
              sample[known]
            ),
            auto_unbox = TRUE
          )
        ) else "{}"

        list(proteoform_ids_by_sample = mapping)
      },
      by = key_columns
    ]
  }

  rm(assignment_rows)

  profile_columns <- unique(unlist(lapply(tables, data_viewer_profile_columns, pattern = profile_pattern), use.names = FALSE))
  if (!length(profile_columns)) stop("Multi-source viewer export has no profile columns matching: ", profile_pattern, call. = FALSE)
  annotation_columns <- setdiff(names(tables[[1L]]), profile_columns)

  indexed <- lapply(seq_along(tables), function(source_index) {
    table <- tables[[source_index]]
    missing_profiles <- setdiff(profile_columns, names(table))
    for (column in missing_profiles) table[, (column) := NA_real_]
    keys <- do.call(paste, c(table[, ..key_columns], sep = "\r"))
    if (anyDuplicated(keys)) {
      stop("Multi-source viewer profile table has duplicate identity rows: ", basename(paths[[source_index]]), call. = FALSE)
    }
    table[, `:=`(.viewer_source_order = source_index, .viewer_row_order = seq_len(.N))]
    table
  })
  all_rows <- data.table::rbindlist(indexed, use.names = TRUE, fill = TRUE)

  condition_column <- data_viewer_first_column(
    all_rows,
    c("condition", "Condition")
  )

  condition_conflicts <- data.table::data.table()

  if (!is.null(condition_column)) {
    condition_rows <- all_rows[
      ,
      c(key_columns, condition_column),
      with = FALSE
    ]

    condition_rows[
      ,
      (condition_column) := data_viewer_character(get(condition_column))
    ]

    condition_conflicts <- unique(condition_rows)[
      ,
      .N,
      by = key_columns
    ][N > 1L]
  }

  # The combined table owns the imported values from this point onward.
  # Release the source tables before allocating the grouped wide output.
  rm(indexed, tables)
  value_columns <- setdiff(
    names(all_rows),
    c(
      key_columns,
      ".viewer_source_order",
      ".viewer_row_order",
      if (nrow(assignment_maps)) "proteoform_ids_by_sample"
    )
  )
  combined <- all_rows[, c(
    list(
      .viewer_source_order = min(.viewer_source_order),
      .viewer_row_order = min(.viewer_row_order)
    ),
    lapply(.SD, data_viewer_first_populated)
  ), by = key_columns, .SDcols = value_columns]
  if (nrow(assignment_maps)) {
    combined[, proteoform_ids_by_sample := ""]

    combined[
      assignment_maps,
      on = key_columns,
      proteoform_ids_by_sample := i.proteoform_ids_by_sample
    ]
  }

  if (nrow(condition_conflicts)) {
    combined[
      condition_conflicts,
      on = key_columns,
      (condition_column) := ""
    ]
  }

  data.table::setorder(combined, .viewer_source_order, .viewer_row_order)
  combined[, c(".viewer_source_order", ".viewer_row_order") := NULL]
  ordered_columns <- unique(c(annotation_columns, setdiff(names(combined), c(annotation_columns, profile_columns)), profile_columns))
  data.table::setcolorder(combined, ordered_columns[ordered_columns %in% names(combined)])
  combined
}

data_viewer_monomeric_mw_kda <- function(sequence) {
  residue_mass <- c(
    A = 71.0788, R = 156.1875, N = 114.1038, D = 115.0886, C = 103.1388,
    E = 129.1155, Q = 128.1307, G = 57.0519, H = 137.1411, I = 113.1594,
    L = 113.1594, K = 128.1741, M = 131.1926, F = 147.1766, P = 97.1167,
    S = 87.0782, T = 101.1051, W = 186.2132, Y = 163.1760, V = 99.1326,
    U = 150.0388, O = 237.3018
  )
  sequence <- toupper(gsub("\\s+", "", data_viewer_character(sequence), perl = TRUE))
  vapply(sequence, function(value) {
    if (!nzchar(value)) return(NA_real_)
    residues <- strsplit(value, "", fixed = TRUE)[[1L]]
    if (any(!residues %in% names(residue_mass))) return(NA_real_)
    (sum(unname(residue_mass[residues])) + 18.0153) / 1000
  }, numeric(1))
}

data_viewer_fasta_path <- function(cfg) {
  viewer_input <- data_viewer_config(cfg)$input %||% list()
  candidates <- c(
    viewer_input$protein_fasta %||% NULL,
    cfg$paths$fasta_file %||% NULL,
    cfg$input$files$fasta %||% NULL
  )
  fasta_path <- NULL
  for (candidate in candidates) {
    resolved <- data_viewer_resolve_path(candidate, cfg, must_exist = TRUE)
    if (!is.null(resolved)) {
      fasta_path <- resolved
      break
    }
  }
  fasta_path
}

data_viewer_parse_fasta_annotation <- function(fasta_path) {
  if (is.null(fasta_path) || !file.exists(fasta_path)) return(data.table::data.table())
  connection <- if (grepl("\\.gz$", fasta_path, ignore.case = TRUE)) gzfile(fasta_path, "rt") else file(fasta_path, "rt")
  on.exit(close(connection), add = TRUE)
  lines <- readLines(connection, warn = FALSE)
  header_rows <- which(startsWith(lines, ">"))
  if (!length(header_rows)) return(data.table::data.table())

  records <- lapply(seq_along(header_rows), function(index) {
    start <- header_rows[[index]]
    end <- if (index == length(header_rows)) length(lines) else header_rows[[index + 1L]] - 1L
    sequence <- toupper(gsub("\\s+", "", paste0(lines[seq.int(start + 1L, end)], collapse = ""), perl = TRUE))
    if (!nzchar(sequence)) return(NULL)

    header <- trimws(sub("^>", "", lines[[start]]))
    primary <- strsplit(trimws(header), "\\s+", perl = TRUE)[[1L]][[1L]]
    primary_parts <- strsplit(primary, "|", fixed = TRUE)[[1L]]
    uniprot_style <- length(primary_parts) >= 3L && tolower(primary_parts[[1L]]) %in% c("sp", "tr")
    protein_id <- if (uniprot_style) primary_parts[[2L]] else primary
    uniprot_entry_name <- if (uniprot_style) primary_parts[[3L]] else ""

    header_annotation <- trimws(substring(header, nchar(primary) + 1L))
    protein_name <- trimws(sub("\\s+(?:OS|OX|GN|PE|SV)=.*$", "", header_annotation, perl = TRUE))
    gene_match <- regexec("(?:^|\\s)GN=([^\\s]+)", header_annotation, perl = TRUE)
    gene_parts <- regmatches(header_annotation, gene_match)[[1L]]
    gene_name <- if (length(gene_parts) >= 2L) gene_parts[[2L]] else ""
    identifiers <- unique(c(primary, protein_id, uniprot_entry_name, primary_parts))
    identifiers <- identifiers[nzchar(identifiers) & !tolower(identifiers) %in% c("sp", "tr")]

    data.table::data.table(
      protein_id = protein_id,
      uniprot_entry_name = uniprot_entry_name,
      gene_name = gene_name,
      protein_name = protein_name,
      protein_length = nchar(sequence, type = "chars"),
      predicted_mw_kda = data_viewer_monomeric_mw_kda(sequence),
      sequence = sequence,
      fasta_header = header,
      identifiers = list(identifiers)
    )
  })
  annotation <- data.table::rbindlist(records, use.names = TRUE, fill = TRUE)
  if (!nrow(annotation)) return(annotation)
  unique(annotation, by = "protein_id")
}

data_viewer_fasta_annotation <- function(cfg) {
  data_viewer_parse_fasta_annotation(data_viewer_fasta_path(cfg))
}

data_viewer_fasta_identifier_index <- function(annotation) {
  if (!nrow(annotation) || !"identifiers" %in% names(annotation)) return(setNames(integer(), character()))
  identifiers <- unlist(annotation$identifiers, use.names = FALSE)
  record_index <- rep(seq_len(nrow(annotation)), lengths(annotation$identifiers))
  keep <- nzchar(identifiers) & !duplicated(identifiers)
  stats::setNames(record_index[keep], identifiers[keep])
}

data_viewer_fasta_sequence_lookup <- function(cfg, annotation = NULL) {
  annotation <- annotation %||% data_viewer_fasta_annotation(cfg)
  record_index <- data_viewer_fasta_identifier_index(annotation)
  if (!length(record_index)) return(setNames(character(), character()))
  stats::setNames(annotation$sequence[unname(record_index)], names(record_index))
}

data_viewer_fasta_monomeric_mw_lookup <- function(cfg, annotation = NULL) {
  annotation <- annotation %||% data_viewer_fasta_annotation(cfg)
  record_index <- data_viewer_fasta_identifier_index(annotation)
  if (!length(record_index)) return(setNames(numeric(), character()))
  masses <- stats::setNames(annotation$predicted_mw_kda[unname(record_index)], names(record_index))
  masses[is.finite(masses)]
}

data_viewer_fill_protein_annotation <- function(identity, cfg, annotation = NULL) {
  annotation <- annotation %||% data_viewer_fasta_annotation(cfg)
  record_lookup <- data_viewer_fasta_identifier_index(annotation)
  if (!length(record_lookup)) return(identity)

  record_index <- unname(record_lookup[match(identity$protein_id, names(record_lookup))])
  matched <- !is.na(record_index)
  if (!any(matched)) return(identity)

  gene_name <- data_viewer_character(annotation$gene_name[record_index])
  protein_name <- data_viewer_character(annotation$protein_name[record_index])
  predicted_mw_kda <- annotation$predicted_mw_kda[record_index]
  missing_gene <- !nzchar(trimws(data_viewer_character(identity$gene_name)))
  missing_name <- !nzchar(trimws(data_viewer_character(identity$protein_name)))
  missing_mw <- !is.finite(identity$predicted_mw_kda)
  fill_gene <- matched & missing_gene & nzchar(gene_name)
  fill_name <- matched & missing_name & nzchar(protein_name)
  fill_mw <- matched & missing_mw & is.finite(predicted_mw_kda)
  identity$gene_name[fill_gene] <- gene_name[fill_gene]
  identity$protein_name[fill_name] <- protein_name[fill_name]
  identity$predicted_mw_kda[fill_mw] <- predicted_mw_kda[fill_mw]
  identity
}

data_viewer_fill_monomeric_mw <- function(identity, cfg, annotation = NULL) {
  data_viewer_fill_protein_annotation(identity, cfg, annotation = annotation)
}

data_viewer_fill_peptide_protein_length <- function(peptides, cfg, annotation = NULL) {
  if (!nrow(peptides)) return(peptides)
  if (!"protein_length" %in% names(peptides)) peptides[, protein_length := NA_integer_]
  peptides[, protein_length := suppressWarnings(as.integer(protein_length))]
  missing <- is.na(peptides$protein_length) | peptides$protein_length < 1L
  if (!any(missing)) return(peptides)
  lookup <- data_viewer_fasta_sequence_lookup(cfg, annotation = annotation)
  if (!length(lookup)) return(peptides)
  calculated <- nchar(unname(lookup[match(peptides$protein_id, names(lookup))]), type = "chars")
  calculated[!is.finite(calculated) | calculated < 1L] <- NA_integer_
  use <- missing & !is.na(calculated)
  peptides$protein_length[use] <- as.integer(calculated[use])
  peptides
}

data_viewer_normalize_profiles <- function(dt, cfg, profile_pattern, id_column = NULL, fasta_annotation = NULL) {
  profile_cols <- data_viewer_profile_columns(dt, profile_pattern)
  if (!length(profile_cols)) stop("Viewer profile input has no columns matching: ", profile_pattern)

  id_col <- id_column %||% data_viewer_first_column(dt, c("entity_id", "Viewer_ID", "profile_id", "proteoform_id", "peptide_id", "protein_id", "Accession", "Uniprot_ID"))
  if (is.null(id_col)) stop("Viewer profile input requires an entity identifier column.")
  type_col <- data_viewer_first_column(dt, c("entity_type", "feature_type", "level"))
  explicit_protein_col <- data_viewer_first_column(dt, "protein_id")
  protein_col <- explicit_protein_col %||% data_viewer_first_column(dt, c("Accession", "Uniprot_ID", "Protein.Group", "Protein"))
  gene_col <- data_viewer_first_column(dt, c("gene_name", "Gene", "Genes", "gene"))
  name_col <- data_viewer_first_column(dt, c("protein_name", "Protein name", "Protein.Name"))
  proteoform_col <- data_viewer_first_column(dt, c("proteoform_id", "Proteoform_ID"))
  peptide_col <- data_viewer_first_column(dt, c("peptide_id", "modified_sequence", "Modified.Sequence", "Modified sequence"))
  mw_col <- data_viewer_first_column(dt, c("predicted_mw_kda", "Pred. Protein MW [kDa]", "monomer_mw_kda"))
  specificity_col <- data_viewer_first_column(dt, c("cleavage_specificity_class", "terminer_specificity"))
  semi_col <- data_viewer_first_column(dt, c("is_semi_specific", "semi_specificity"))
  semi_side_col <- data_viewer_first_column(dt, c("semi_specific_side"))
  terminer_col <- data_viewer_first_column(dt, c("terminer_feature_type", "processing_feature_source", "protein_feature_context"))
  condition_col <- data_viewer_first_column(dt, c("condition", "Condition"))

  identity <- data.table::data.table(
    entity_id = data_viewer_character(dt[[id_col]]),
    entity_type = if (is.null(type_col)) "protein" else tolower(data_viewer_character(dt[[type_col]])),
    protein_id = if (is.null(protein_col)) data_viewer_character(dt[[id_col]]) else data_viewer_character(dt[[protein_col]]),
    gene_name = if (is.null(gene_col)) "" else data_viewer_character(dt[[gene_col]]),
    protein_name = if (is.null(name_col)) "" else data_viewer_character(dt[[name_col]]),
    proteoform_id = if (is.null(proteoform_col)) "" else data_viewer_character(dt[[proteoform_col]]),
    peptide_id = if (is.null(peptide_col)) "" else data_viewer_character(dt[[peptide_col]]),
    predicted_mw_kda = if (is.null(mw_col)) NA_real_ else suppressWarnings(as.numeric(dt[[mw_col]])),
    cleavage_specificity_class = if (is.null(specificity_col)) "" else data_viewer_character(dt[[specificity_col]]),
    is_semi_specific = if (is.null(semi_col)) FALSE else data_viewer_truthy(dt[[semi_col]]),
    semi_specific_side = if (is.null(semi_side_col)) "" else data_viewer_character(dt[[semi_side_col]]),
    terminer_feature_type = if (is.null(terminer_col)) "" else data_viewer_character(dt[[terminer_col]]),
    condition = if (is.null(condition_col)) "" else data_viewer_character(dt[[condition_col]])
  )
  identity[!nzchar(entity_type), entity_type := "protein"]
  if ("proteoform_ids_by_sample" %in% names(dt)) {
    identity[
      ,
      proteoform_ids_by_sample := data_viewer_character(dt$proteoform_ids_by_sample)
    ]
  }

  identity[!entity_type %in% c("protein", "proteoform", "peptide"), entity_type := "protein"]
  # Backward compatibility for legacy combined viewer tables, where peptide
  # Accession was a proteoform ID and Uniprot_ID retained the parent protein.
  if (is.null(explicit_protein_col) && all(c("Accession", "Uniprot_ID") %in% names(dt))) {
    legacy_uniprot <- data_viewer_character(dt[["Uniprot_ID"]])
    legacy_rows <- which(identity$entity_type == "peptide" & nzchar(legacy_uniprot))
    if (length(legacy_rows)) identity[legacy_rows, protein_id := legacy_uniprot[legacy_rows]]
  }

  # Identifier columns can exist globally while individual rows are missing.
  # Fill those rows from type-appropriate source columns before ever falling
  # back to entity_id (which would turn proteoforms into fake proteins).
  fill_missing_protein <- function(row_mask, candidates) {
    for (column in candidates[candidates %in% names(dt)]) {
      values <- data_viewer_character(dt[[column]])
      rows <- which(row_mask & !nzchar(identity$protein_id) & nzchar(values))
      if (length(rows)) identity[rows, protein_id := values[rows]]
    }
  }
  peptide_rows <- identity$entity_type == "peptide"
  fill_missing_protein(
    peptide_rows,
    c("Uniprot_ID", "Protein.Group", "Protein", "Accession")
  )
  fill_missing_protein(
    !peptide_rows,
    c("Accession", "Uniprot_ID", "Protein.Group", "Protein")
  )

  if ("Accession" %in% names(dt)) {
    legacy_accession <- data_viewer_character(dt[["Accession"]])
    legacy_rows <- which(
      identity$entity_type == "peptide" &
        !nzchar(identity$proteoform_id) &
        nzchar(legacy_accession) &
        legacy_accession != identity$protein_id
    )
    if (length(legacy_rows)) identity[legacy_rows, proteoform_id := legacy_accession[legacy_rows]]
  }
  identity[!nzchar(protein_id), protein_id := entity_id]
  identity[entity_type == "proteoform" & !nzchar(proteoform_id), proteoform_id := entity_id]
  identity[entity_type == "peptide" & !nzchar(peptide_id), peptide_id := entity_id]
  identity <- data_viewer_fill_protein_annotation(identity, cfg, annotation = fasta_annotation)
  normalized_semi_side <- tolower(trimws(identity$semi_specific_side))
  informative_semi_side <- nzchar(normalized_semi_side) &
    !normalized_semi_side %in% c("none", "unknown", "false", "0", "na", "n/a")
  identity[
    entity_type == "peptide" &
      (grepl("semi", tolower(cleavage_specificity_class), fixed = TRUE) |
        informative_semi_side),
    is_semi_specific := TRUE
  ]
  identity[, entity_key := data_viewer_entity_key(entity_type, entity_id)]

  values <- dt[, ..profile_cols]
  for (column in profile_cols) data.table::set(values, j = column, value = suppressWarnings(as.numeric(values[[column]])))
  canonical <- cbind(identity, values)
  browser <- data.table::copy(identity)
  row_values <- if (nrow(values)) unname(as.list(data.table::transpose(values))) else list()
  browser[, values := list(row_values)]
  list(canonical = canonical, browser = browser, profile_columns = profile_cols, id_column = id_col)
}

data_viewer_fraction_token <- function(x) {
  raw <- data_viewer_character(x)
  numeric_token <- gsub("[^0-9.-]", "", raw)
  numeric_value <- suppressWarnings(as.numeric(numeric_token))
  ifelse(is.finite(numeric_value), format(numeric_value, scientific = FALSE, trim = TRUE), tolower(raw))
}

data_viewer_condition_levels <- function(cfg) {
  values <- unname(unlist(cfg$conditions %||% list(), use.names = FALSE))
  unique(data_viewer_character(values)[nzchar(data_viewer_character(values))])
}

data_viewer_infer_condition <- function(sample, cfg) {
  sample <- data_viewer_character(sample)
  configured <- data_viewer_condition_levels(cfg)
  vapply(sample, function(value) {
    if (length(configured)) {
      hits <- configured[
        startsWith(tolower(value), tolower(configured)) |
          vapply(configured, function(candidate) {
            grepl(paste0("(^|[^A-Za-z0-9])", candidate, "([^A-Za-z0-9]|$)"), value, ignore.case = TRUE, perl = TRUE)
          }, logical(1))
      ]
      if (length(hits)) return(hits[[which.max(nchar(hits))]])
    }
    inferred <- sub("(?i)(?:[_ .-]*rep(?:licate)?[_ .-]*)?[0-9]+$", "", value, perl = TRUE)
    if (nzchar(inferred) && !identical(inferred, value)) inferred else value
  }, character(1))
}

data_viewer_infer_replicate <- function(sample, cfg = list()) {
  sample <- data_viewer_character(sample)
  configured <- data_viewer_condition_levels(cfg)
  vapply(sample, function(value) {
    explicit <- regmatches(value, regexpr("(?i)rep(?:licate)?[_ .-]*[0-9]+$", value, perl = TRUE))
    matched <- explicit
    if (!length(matched) || !nzchar(matched)) {
      condition <- configured[startsWith(tolower(value), tolower(configured))]
      if (length(condition)) {
        condition <- condition[[which.max(nchar(condition))]]
        remainder <- substring(value, nchar(condition) + 1L)
        matched <- regmatches(remainder, regexpr("[0-9]+$", remainder, perl = TRUE))
      }
    }
    if (!length(matched) || !nzchar(matched)) {
      matched <- regmatches(value, regexpr("[0-9]+$", value, perl = TRUE))
    }
    number <- suppressWarnings(as.integer(gsub("[^0-9]", "", matched)))
    if (length(number) && is.finite(number)) number[[1]] else 1L
  }, integer(1))
}

data_viewer_fractions <- function(profile_columns, cfg, metadata = NULL, profile_mw = NULL) {
  split <- strsplit(profile_columns, "|", fixed = TRUE)
  fractions <- data.table::data.table(
    sample = vapply(split, function(x) if (length(x) > 1) paste(x[-length(x)], collapse = "|") else "sample", character(1)),
    condition = "",
    replicate = NA_integer_,
    fraction_order = seq_along(profile_columns),
    original_fraction = vapply(split, function(x) tail(x, 1), character(1)),
    profile_column = profile_columns,
    calibrated_mw = NA_real_
  )

  viewer_cfg <- data_viewer_config(cfg)
  input_cfg <- viewer_cfg$input %||% list()
  axis_candidates <- c(
    input_cfg$fraction_axis_tsv %||% NULL,
    input_cfg$fraction_annotation_tsv %||% NULL,
    cfg$output_contracts$prepared_artifacts$fraction_annotation_standardized %||% NULL,
    cfg$paths$fraction_annotation %||% NULL
  )
  axis_path <- NULL
  for (candidate in axis_candidates) {
    resolved <- data_viewer_resolve_path(candidate, cfg, must_exist = TRUE)
    if (!is.null(resolved)) {
      axis_path <- resolved
      break
    }
  }

  if (!is.null(axis_path)) {
    axis <- data.table::fread(axis_path)
    profile_col <- data_viewer_first_column(axis, c("profile_column", "profile_col"))
    sample_col <- data_viewer_first_column(axis, c("sample", "sample_name", "run_name", "Sample"))
    fraction_col <- data_viewer_first_column(axis, c(
      "fraction_order", "standardized_fraction_number", "fraction_number",
      "raw_fraction_number", "original_fraction", "standardized_fraction_id", "raw_fraction_id"
    ))
    match_index <- rep(NA_integer_, nrow(fractions))
    if (!is.null(profile_col)) {
      match_index <- match(fractions$profile_column, data_viewer_character(axis[[profile_col]]))
    } else if (!is.null(sample_col) && !is.null(fraction_col)) {
      viewer_key <- paste(fractions$sample, data_viewer_fraction_token(fractions$original_fraction), sep = "||")
      axis_key <- paste(data_viewer_character(axis[[sample_col]]), data_viewer_fraction_token(axis[[fraction_col]]), sep = "||")
      match_index <- match(viewer_key, axis_key)
    }

    replacements <- list(
      sample = data_viewer_first_column(axis, c("sample", "sample_name", "run_name", "Sample")),
      condition = data_viewer_first_column(axis, c("condition", "Condition", "group", "Group")),
      replicate = data_viewer_first_column(axis, c("replicate", "Replicate", "biological_replicate")),
      original_fraction = data_viewer_first_column(axis, c("standardized_fraction_id", "original_fraction", "raw_fraction_id", "fraction_number")),
      calibrated_mw = data_viewer_first_column(axis, c("calibrated_mw", "calibrated_mw_kda", "mw_kda"))
    )
    matched <- is.finite(match_index)
    for (column in names(replacements)) {
      source_column <- replacements[[column]]
      if (is.null(source_column) || !any(matched)) next
      replacement <- axis[[source_column]][match_index[matched]]
      use <- !is.na(replacement) & (if (is.character(replacement)) nzchar(data_viewer_character(replacement)) else TRUE)
      target_rows <- which(matched)[use]
      fractions[[column]][target_rows] <- replacement[use]
    }
  }

  if (length(profile_mw)) {
    mw_names <- names(profile_mw)
    if (is.null(mw_names) || any(!nzchar(data_viewer_character(mw_names))) || anyDuplicated(mw_names)) {
      stop("Per-source MW values must be uniquely named by profile_column.", call. = FALSE)
    }
    missing_mw_columns <- setdiff(fractions$profile_column, mw_names)
    if (length(missing_mw_columns)) {
      stop("Per-source MW metadata is missing profile column: ", missing_mw_columns[[1L]], call. = FALSE)
    }
    lookup <- suppressWarnings(as.numeric(profile_mw[match(fractions$profile_column, mw_names)]))
    use <- is.finite(lookup) & !is.finite(fractions$calibrated_mw)
    fractions$calibrated_mw[use] <- lookup[use]
  }

  metadata_mw <- suppressWarnings(as.numeric(unlist(metadata$MW %||% numeric(), use.names = FALSE)))
  if (length(metadata_mw) == nrow(fractions)) {
    missing_mw <- !is.finite(fractions$calibrated_mw)
    fractions$calibrated_mw[missing_mw] <- metadata_mw[missing_mw]
  }

  # A calibration table commonly contains one MW value per standardized
  # fraction, rather than a row per sample|fraction profile column. It is the
  # shared expected-MW axis for every replicate, so use it to fill only values
  # not supplied by a more specific fraction annotation.
  if (!any(is.finite(fractions$calibrated_mw))) {
    calibration_path <- data_viewer_resolve_path(
      cfg$mw_calibration$calibration_table %||%
        cfg$paths$calibration_table %||%
        cfg$calibration_table %||% NULL,
      cfg,
      must_exist = TRUE
    )
    if (!is.null(calibration_path)) {
      calibration <- tryCatch(data.table::fread(calibration_path), error = function(e) data.table::data.table())
      fraction_col <- data_viewer_first_column(calibration, c(
        "std_elu_fractions", "standardized_fraction_number", "fraction_order",
        "fraction_number", "fraction", "elution_fraction"
      ))
      mw_col <- data_viewer_first_column(calibration, c(
        "std_weights_kDa", "calibrated_mw", "calibrated_mw_kda", "mw_kda",
        "molecular_weight_kda", "expected_mw_kda"
      ))
      if (!is.null(fraction_col) && !is.null(mw_col)) {
        calibration_fraction <- data_viewer_fraction_token(calibration[[fraction_col]])
        calibration_mw <- suppressWarnings(as.numeric(calibration[[mw_col]]))
        lookup <- calibration_mw[match(
          data_viewer_fraction_token(fractions$original_fraction),
          calibration_fraction
        )]
        use <- is.finite(lookup) & !is.finite(fractions$calibrated_mw)
        fractions$calibrated_mw[use] <- lookup[use]
      }
    }
  }

  fractions[, sample := data_viewer_character(sample)]
  fractions[!nzchar(condition), condition := data_viewer_infer_condition(sample, cfg)]
  fractions[, condition := data_viewer_character(condition)]
  fractions[is.na(replicate), replicate := data_viewer_infer_replicate(sample, cfg)]
  fractions[, replicate := suppressWarnings(as.integer(replicate))]
  fractions[is.na(replicate), replicate := 1L]
  fractions[, fraction_order := seq_len(.N), by = sample]
  data.table::setcolorder(fractions, c(
    "sample", "condition", "replicate", "fraction_order",
    "original_fraction", "profile_column", "calibrated_mw"
  ))
  fractions
}

data_viewer_canonical_profiles <- function(wide, profile_columns, value_type = "processed") {
  if (!length(profile_columns) || !nrow(wide)) {
    return(data.table::data.table(
      entity_key = character(),
      profile_column = character(),
      value_type = character(),
      value = numeric()
    ))
  }
  profile_values <- data.table::melt(
    wide[, c("entity_key", profile_columns), with = FALSE],
    id.vars = "entity_key",
    measure.vars = profile_columns,
    variable.name = "profile_column",
    value.name = "value",
    variable.factor = FALSE
  )
  profile_values[, value := suppressWarnings(as.numeric(value))]
  profile_values[, value_type := data_viewer_character(value_type)[[1]]]
  data.table::setcolorder(profile_values, c("entity_key", "profile_column", "value_type", "value"))
  profile_values
}

data_viewer_columnar_payload <- function(dt) {
  dt <- data.table::as.data.table(dt)
  columns <- lapply(dt, function(value) {
    if (inherits(value, "integer64")) value <- as.numeric(value)
    I(unname(value))
  })
  if ("values" %in% names(dt) && is.list(dt[["values"]])) {
    columns[["values"]] <- I(lapply(dt[["values"]], function(row) I(unname(row))))
  }
  list(
    layout = "columnar-v1",
    columns = I(names(dt)),
    data = unname(columns),
    row_count = nrow(dt)
  )
}

data_viewer_write_columnar_json <- function(dt, path) {
  ensure_dir_path(dirname(path))
  jsonlite::write_json(data_viewer_columnar_payload(dt), path, auto_unbox = TRUE, null = "null", na = "null", digits = NA)
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

data_viewer_write_shards <- function(dt, key_column, directory, file_prefix, bucket_count, max_bytes) {
  ensure_dir_path(directory)
  width <- nchar(as.character(bucket_count - 1L))
  if (!nrow(dt)) {
    return(list(
      present_buckets = integer(),
      bucket_width = width,
      part_counts = integer(),
      part_width = 3L
    ))
  }
  if (!key_column %in% names(dt)) stop("Cannot shard ", file_prefix, ": missing key column ", key_column)
  buckets <- data_viewer_hash_bucket(dt[[key_column]], bucket_count)
  present <- sort(unique(buckets))
  part_counts <- integer()
  for (bucket in present) {
    shard <- dt[buckets == bucket]
    path <- file.path(directory, sprintf(paste0(file_prefix, "-%0", width, "d.json"), bucket))
    data_viewer_write_columnar_json(shard, path)
    bytes <- file.info(path)$size
    if (is.finite(bytes) && bytes > max_bytes) {
      unlink(path)
      if (nrow(shard) < 2L) {
        stop("A single browser-shard row exceeds the configured byte ceiling: ", path, " (", bytes, " bytes).")
      }
      part_count <- min(nrow(shard), max(2L, as.integer(ceiling(bytes / max_bytes))))
      repeat {
        groups <- ceiling(seq_len(nrow(shard)) * part_count / nrow(shard))
        part_paths <- character(part_count)
        part_sizes <- numeric(part_count)
        for (part in seq_len(part_count)) {
          part_paths[[part]] <- file.path(
            directory,
            sprintf(paste0(file_prefix, "-%0", width, "d-part-%03d.json"), bucket, part)
          )
          data_viewer_write_columnar_json(shard[groups == part], part_paths[[part]])
          part_sizes[[part]] <- file.info(part_paths[[part]])$size
        }
        if (all(is.finite(part_sizes)) && all(part_sizes <= max_bytes)) break
        unlink(part_paths)
        if (part_count >= nrow(shard)) {
          stop("A browser shard cannot be split below the configured byte ceiling: ", path)
        }
        growth <- ceiling(part_count * max(part_sizes, na.rm = TRUE) / max_bytes * 1.05)
        part_count <- min(nrow(shard), max(part_count + 1L, as.integer(growth)))
      }
      part_counts[as.character(bucket)] <- as.integer(part_count)
    }
  }
  list(
    present_buckets = as.integer(present),
    bucket_width = width,
    part_counts = part_counts,
    part_width = 3L
  )
}

data_viewer_write_parquet <- function(dt, path) {
  if (!requireNamespace("arrow", quietly = TRUE)) stop("Package `arrow` is required for canonical Parquet viewer tables.")
  ensure_dir_path(dirname(path))
  arrow::write_parquet(dt, path, compression = "zstd")
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

data_viewer_optional_table <- function(path, cfg) {
  resolved <- data_viewer_resolve_path(path, cfg, must_exist = TRUE)
  if (is.null(resolved)) data.table::data.table() else data.table::fread(resolved)
}

data_viewer_map_entity_keys <- function(dt, id_column, entities, output_column = "entity_key") {
  if (!nrow(dt) || !id_column %in% names(dt)) return(dt)
  lookup <- unique(entities[, .(entity_id, entity_key)])
  result <- merge(dt, lookup, by.x = id_column, by.y = "entity_id", all.x = TRUE, sort = FALSE)
  data.table::setnames(result, "entity_key", output_column)
  result
}

# Match the two ends of the same mapped peptide. TermineR's aa_before always
# refers to its N-terminal boundary, including for semi_Cterm annotations.
data_viewer_preceding_residue_records <- function(source) {
  columns <- list(
    protein_id = c("protein_id", "Accession"),
    peptide_id = c("peptide_id", "profile_id"),
    start = c("terminer_peptide_start", "peptide_start_in_protein", "peptide_start", "start"),
    end = c("terminer_peptide_end", "peptide_end_in_protein", "peptide_end", "end")
  )

  residue_columns <- c("terminer_aa_before", "aa_before", "preceding_residue")

  if (is.character(source)) {
    if (grepl("\\.rds$", source, ignore.case = TRUE)) {
      source <- minimal_viewer_read_table_or_rds(source)
    } else {
      header <- names(data.table::fread(source, nrows = 0L))
      if (!any(residue_columns %in% header)) return(NULL)

      source <- data.table::fread(
        source,
        select = intersect(c(unlist(columns), residue_columns), header),
        showProgress = FALSE
      )
    }
  }

  key_columns <- vapply(
    columns,
    function(candidates) data_viewer_first_column(source, candidates, default = NA_character_),
    character(1)
  )

  residue_columns <- intersect(residue_columns, names(source))
  if (anyNA(key_columns) || !length(residue_columns)) return(NULL)

  coordinates <- data.table::data.table(
    protein_id = data_viewer_character(source[[key_columns[["protein_id"]]]]),
    peptide_id = data_viewer_character(source[[key_columns[["peptide_id"]]]]),
    start = suppressWarnings(as.numeric(source[[key_columns[["start"]]]])),
    end = suppressWarnings(as.numeric(source[[key_columns[["end"]]]]))
  )

  records <- data.table::rbindlist(lapply(residue_columns, function(column) {
    residues <- toupper(data_viewer_character(source[[column]]))

    cbind(coordinates, preceding_residue = residues)
  }))

  unique(records[
    nzchar(protein_id) & nzchar(peptide_id) &
      is.finite(start) & start == floor(start) & start > 1 &
      is.finite(end) & end == floor(end) & end >= start &
      grepl("^[ACDEFGHIKLMNOPQRSTUVWY]$", preceding_residue)
  ])
}

data_viewer_add_preceding_residue <- function(peptides, annotation_paths = character()) {
  peptide_keys <- c("protein_id", "peptide_id", "start", "end")
  if (!all(peptide_keys %in% names(peptides))) return(peptides)

  records <- data.table::rbindlist(
    c(
      list(data_viewer_preceding_residue_records(peptides)),
      lapply(unique(annotation_paths), data_viewer_preceding_residue_records)
    )
  )

  # A conflicting annotation for the same mapped feature has no unique residue.
  if (nrow(records)) {
    lookup <- unique(records)[, .(
      preceding_residue = if (.N == 1L) preceding_residue else NA_character_
    ), by = peptide_keys]

    peptides[, preceding_residue := lookup[peptides, on = peptide_keys, preceding_residue]]
  } else if ("preceding_residue" %in% names(peptides)) {
    peptides[, preceding_residue := NA_character_]
  }
  peptides[]
}

data_viewer_prepare_peptides <- function(cfg, profiles, entities, fasta_annotation = NULL) {
  viewer_cfg <- data_viewer_config(cfg)
  input_cfg <- viewer_cfg$input %||% list()
  configured_sources <- NULL
  for (candidate in list(
    input_cfg$peptide_map_sources %||% NULL,
    input_cfg$peptide_coordinates_tsvs %||% NULL,
    input_cfg$peptide_tsvs %||% NULL,
    input_cfg$peptide_coordinates_tsv %||% NULL,
    input_cfg$peptide_tsv %||% NULL
  )) {
    if (!is.null(candidate) && length(candidate)) {
      configured_sources <- candidate
      break
    }
  }
  source_specs <- data_viewer_input_path_specs(
    configured_sources,
    cfg,
    source_label = "Viewer peptide-map source"
  )
  if (!length(source_specs) && isTRUE(viewer_cfg$auto_sidecars %||% TRUE) && exists("resolve_minimal_viewer_peptide_map_source", mode = "function")) {
    source_specs <- data_viewer_input_path_specs(
      resolve_minimal_viewer_peptide_map_source(cfg) %||% character(),
      cfg,
      source_label = "Viewer peptide-map source"
    )
  }
  if (!length(source_specs)) return(data.table::data.table())

  reference <- data_viewer_resolve_path(
    input_cfg$reference_uniprot_features_tsv %||%
      input_cfg$reference_ptm_sites_tsv %||%
      NULL,
    cfg,
    must_exist = TRUE
  )
  if (is.null(reference) && exists("resolve_minimal_viewer_reference_uniprot_feature_source", mode = "function")) {
    reference <- resolve_minimal_viewer_reference_uniprot_feature_source(cfg)
  }
  identified <- data_viewer_resolve_path(input_cfg$identified_ptm_sites_tsv %||% NULL, cfg, must_exist = TRUE)
  if (is.null(identified) && exists("resolve_minimal_viewer_identified_ptm_source", mode = "function")) {
    identified <- resolve_minimal_viewer_identified_ptm_source(cfg)
  }
  annotations <- if (exists("resolve_minimal_viewer_peptide_annotation_sources", mode = "function")) {
    resolve_minimal_viewer_peptide_annotation_sources(cfg)
  } else {
    character()
  }

  peptide_tables <- lapply(source_specs, function(spec) {
    source_columns <- names(data.table::fread(spec$path, nrows = 0L))
    already_standardized <- all(c(
      "protein_id", "peptide_id", "modified_sequence", "peptide_sequence",
      "start", "end", "protein_length"
    ) %in% source_columns)
    if (already_standardized) {
      source_peptides <- data.table::fread(spec$path)
      reference_columns <- c(
        "reference_uniprot_modification_sites",
        "reference_uniprot_modification_classes"
      )
      if (!all(reference_columns %in% names(source_peptides)) &&
          exists("minimal_viewer_add_reference_mod_sites", mode = "function")) {
        source_peptides <- minimal_viewer_add_reference_mod_sites(
          source_peptides,
          reference_feature_path = reference
        )
      }
    } else if (exists("minimal_viewer_standardize_peptide_map", mode = "function")) {
      source_peptides <- minimal_viewer_standardize_peptide_map(
        spec$path,
        profile_dt = profiles,
        id_col = data_viewer_first_column(profiles, c("entity_id", "Viewer_ID")),
        annotation_paths = annotations,
        reference_feature_path = reference,
        identified_ptm_path = identified
      )
    } else {
      source_peptides <- data.table::fread(spec$path)
    }
    if (!nrow(source_peptides)) return(NULL)
    source_condition <- data_viewer_character(spec$condition)
    if (!"condition" %in% names(source_peptides)) source_peptides[, condition := ""]
    source_peptides[, condition := data_viewer_character(condition)]
    if (length(source_condition) && nzchar(source_condition[[1L]])) {
      source_peptides[!nzchar(condition), condition := source_condition[[1L]]]
      source_peptides[, source_condition := source_condition[[1L]]]
    } else {
      source_peptides[, source_condition := condition]
    }
    source_peptides
  })
  peptides <- data.table::rbindlist(peptide_tables, use.names = TRUE, fill = TRUE)
  if (!nrow(peptides)) return(peptides)

  protein_col <- data_viewer_first_column(peptides, c("protein_id", "Accession", "Uniprot_ID"))
  peptide_col <- data_viewer_first_column(peptides, c("peptide_id", "modified_sequence", "Modified.Sequence", "peptide_sequence"))
  if (is.null(protein_col) || is.null(peptide_col)) return(data.table::data.table())
  if (protein_col != "protein_id") data.table::setnames(peptides, protein_col, "protein_id")
  if (peptide_col != "peptide_id") peptides[, peptide_id := data_viewer_character(get(peptide_col))]
  peptides[, protein_id := data_viewer_character(protein_id)]
  peptides[, peptide_id := data_viewer_character(peptide_id)]
  if (!"modified_sequence" %in% names(peptides)) peptides[, modified_sequence := peptide_id]
  if (!"peptide_sequence" %in% names(peptides)) peptides[, peptide_sequence := gsub("[^A-Z]", "", toupper(modified_sequence))]
  for (column in c("start", "end", "protein_length")) {
    if (!column %in% names(peptides)) peptides[, (column) := NA_integer_]
    peptides[, (column) := suppressWarnings(as.integer(get(column)))]
  }
  peptides <- data_viewer_add_preceding_residue(
    peptides = peptides,
    annotation_paths = c(annotations, vapply(source_specs, `[[`, character(1), "path"))
  )

  peptides <- data_viewer_fill_peptide_protein_length(
    peptides,
    cfg,
    annotation = fasta_annotation
  )
  character_defaults <- c(
    cleavage_specificity_class = "", semi_specific_side = "",
    terminer_feature_type = "", condition = "", source_condition = "",
    proteoform_id = ""
  )
  for (column in names(character_defaults)) {
    if (!column %in% names(peptides)) peptides[, (column) := character_defaults[[column]]]
    peptides[, (column) := data_viewer_character(get(column))]
  }
  if (!"is_semi_specific" %in% names(peptides)) peptides[, is_semi_specific := FALSE]
  peptides[, is_semi_specific := data_viewer_truthy(is_semi_specific)]
  normalized_semi_side <- tolower(trimws(peptides$semi_specific_side))
  informative_semi_side <- nzchar(normalized_semi_side) &
    !normalized_semi_side %in% c("none", "unknown", "false", "0", "na", "n/a")
  peptides[
    grepl("semi", tolower(cleavage_specificity_class), fixed = TRUE) |
      informative_semi_side,
    is_semi_specific := TRUE
  ]

  # A multi-condition network viewer renders one condition-neutral sequence map.
  # Collapse records that are otherwise identical, while retaining the complete
  # source-condition provenance for transfer and troubleshooting.
  provenance_columns <- c("condition", "source_condition", "source_conditions", "entity_key")
  identity_columns <- setdiff(names(peptides), provenance_columns)
  encoded_identity <- lapply(peptides[, ..identity_columns], function(value) {
    value <- as.character(value)
    value[is.na(value)] <- ""
    paste0(nchar(value, type = "bytes"), ":", value)
  })
  peptides[, .peptide_union_signature := do.call(
    paste,
    c(encoded_identity, list(sep = "|"))
  )]
  provenance_lookup <- peptides[, {
    provenance <- sort(unique(data_viewer_character(c(source_condition, condition))))
    provenance <- provenance[nzchar(provenance)]
    declared_conditions <- sort(unique(data_viewer_character(condition)))
    declared_conditions <- declared_conditions[nzchar(declared_conditions)]
    list(
      source_conditions = paste(provenance, collapse = ";"),
      condition = if (length(declared_conditions) == 1L) declared_conditions[[1L]] else ""
    )
  }, by = .peptide_union_signature]
  peptides <- peptides[!duplicated(.peptide_union_signature)]
  provenance_index <- match(peptides$.peptide_union_signature, provenance_lookup$.peptide_union_signature)
  peptides[, `:=`(
    source_conditions = provenance_lookup$source_conditions[provenance_index],
    condition = provenance_lookup$condition[provenance_index]
  )]
  peptides[, c("source_condition", ".peptide_union_signature") := NULL]

  peptide_lookup <- unique(entities[entity_type == "peptide", .(peptide_id, entity_key)])
  if (nrow(peptide_lookup)) peptides <- merge(peptides, peptide_lookup, by = "peptide_id", all.x = TRUE, sort = FALSE)
  if (!"entity_key" %in% names(peptides)) peptides[, entity_key := data_viewer_entity_key("peptide", peptide_id)]
  peptides[is.na(entity_key) | !nzchar(entity_key), entity_key := data_viewer_entity_key("peptide", peptide_id)]
  peptides
}

data_viewer_prepare_condition_feature_calls <- function(cfg) {
  viewer_cfg <- data_viewer_config(cfg)
  input_cfg <- viewer_cfg$input %||% list()
  candidates <- c(
    input_cfg$condition_proteoform_features_tsv %||% NULL,
    input_cfg$condition_feature_calls_tsv %||% NULL
  )
  condition_dir <- data_viewer_resolve_path(
    viewer_cfg$condition_feature_calling_dir %||%
      cfg$condition_feature_calling$output_dir %||%
      cfg$condition_features$output_dir %||%
      NULL,
    cfg
  )
  if (!is.null(condition_dir)) {
    candidates <- c(
      candidates,
      file.path(condition_dir, "condition_filtered_proteoform_features.tsv"),
      file.path(condition_dir, "condition_proteoform_features.tsv")
    )
  }
  path <- NULL
  for (candidate in candidates) {
    resolved <- data_viewer_resolve_path(candidate, cfg, must_exist = TRUE)
    if (!is.null(resolved)) {
      path <- resolved
      break
    }
  }
  if (is.null(path)) return(data.table::data.table())

  raw <- data.table::fread(path)
  if (!nrow(raw)) return(raw)
  value <- function(candidates, default = "") {
    column <- data_viewer_first_column(raw, candidates)
    if (is.null(column)) rep(default, nrow(raw)) else raw[[column]]
  }
  calls <- data.table::data.table(
    condition = data_viewer_character(value(c("condition", "Condition", "group"))),
    protein_id = data_viewer_character(value(c("protein_id", "Accession", "Uniprot_ID"))),
    proteoform_id = data_viewer_character(value(c(
      "proteoform_id", "entity_profile_id", "entity_id", "proteoform_ids"
    ))),
    feature_id = data_viewer_character(value(c(
      "condition_feature_id", "condition_node_id", "feature_entity_id", "feature_id", "feature_row_id"
    ))),
    apex = suppressWarnings(as.numeric(value(c("apex", "apex_fraction"), NA_real_))),
    left_fraction = suppressWarnings(as.numeric(value(c("left_pp", "left_fraction", "left"), NA_real_))),
    right_fraction = suppressWarnings(as.numeric(value(c("right_pp", "right_fraction", "right"), NA_real_))),
    q_value = suppressWarnings(as.numeric(value(c("qvalue", "q_value", "adjusted_p_value"), NA_real_))),
    call_status = data_viewer_character(value(c(
      "feature_detection_class", "call_status", "status", "feature_rescue_status"
    ), "called"))
  )
  calls <- calls[nzchar(condition) & nzchar(protein_id) & nzchar(proteoform_id)]
  calls <- data.table::rbindlist(lapply(seq_len(nrow(calls)), function(index) {
    ids <- trimws(unlist(strsplit(calls$proteoform_id[[index]], "[;,|]", perl = TRUE)))
    ids <- unique(ids[nzchar(ids)])
    if (!length(ids)) return(NULL)
    row <- calls[rep(index, length(ids))]
    row[, proteoform_id := ids]
    row
  }), use.names = TRUE, fill = TRUE)
  if (!nrow(calls)) return(calls)
  calls[, condition_feature_id := ifelse(
    nzchar(feature_id),
    feature_id,
    paste(condition, protein_id, proteoform_id, apex, sep = "||")
  )]
  unique(calls, by = c("condition", "protein_id", "proteoform_id", "condition_feature_id"))
}

data_viewer_ptm_class_from_text <- function(text, fallback = "other") {
  normalized <- tolower(paste(data_viewer_character(text), collapse = " "))
  if (grepl("formyl|unimod\\s*:\\s*122", normalized, perl = TRUE)) return("formyl")
  if (grepl("phosph|unimod\\s*:\\s*21", normalized, perl = TRUE)) return("phospho")
  fallback
}

data_viewer_prioritize_ptm_class <- function(values) {
  values <- unique(data_viewer_character(values))
  if ("formyl" %in% values) return("formyl")
  if ("phospho" %in% values) return("phospho")
  if ("other" %in% values) return("other")
  remaining <- values[nzchar(values)]
  if (length(remaining)) remaining[[1]] else "other"
}

data_viewer_reference_mod_res <- function(text) {
  text <- data_viewer_character(text)
  starts <- gregexpr("MOD_RES\\s+<?[0-9]+(?:\\.\\.>?[0-9]+)?", text, perl = TRUE)[[1]]
  if (!length(starts) || starts[[1]] < 0L) return(data.table::data.table())
  ends <- c(starts[-1L] - 1L, nchar(text))
  entries <- trimws(substring(text, starts, ends))
  entries <- sub("(?:;\\s*)+$", "", entries, perl = TRUE)
  labels <- sub("^(MOD_RES\\s+<?[0-9]+(?:\\.\\.>?[0-9]+)?).*$", "\\1", entries, perl = TRUE)
  positions <- suppressWarnings(as.integer(sub(
    "^MOD_RES\\s+<?([0-9]+).*$",
    "\\1",
    labels,
    perl = TRUE
  )))
  keep <- is.finite(positions) & positions >= 1L
  data.table::data.table(
    site_position = positions[keep],
    site_label = labels[keep],
    ptm_class = vapply(entries[keep], data_viewer_ptm_class_from_text, character(1)),
    annotation = entries[keep]
  )
}

data_viewer_identified_site_tokens <- function(text, peptide_start) {
  text <- data_viewer_character(text)
  peptide_start <- suppressWarnings(as.integer(peptide_start))
  tokens <- list()
  add_tokens <- function(matches, positions) {
    keep <- nzchar(matches) & is.finite(positions) & positions >= 1L
    if (any(keep)) {
      tokens[[length(tokens) + 1L]] <<- data.table::data.table(
        site_position = as.integer(positions[keep]),
        site_label = matches[keep]
      )
    }
  }

  absolute <- regmatches(text, gregexpr("@[0-9]+", text, perl = TRUE))[[1]]
  if (length(absolute) && !identical(absolute, "")) {
    add_tokens(absolute, suppressWarnings(as.integer(sub("^@", "", absolute))))
  }

  if (is.finite(peptide_start)) {
    local_residue <- regmatches(
      text,
      gregexpr("\\b[ACDEFGHIKLMNPQRSTVWY][0-9]+\\b", text, perl = TRUE)
    )[[1]]
    if (length(local_residue) && !identical(local_residue, "")) {
      local_position <- suppressWarnings(as.integer(sub("^[A-Z]", "", local_residue)))
      add_tokens(local_residue, peptide_start + local_position - 1L)
    }

    local_terminal <- regmatches(
      text,
      gregexpr("\\b[NC][ -]?term(?:inal)?[0-9]+\\b", text, perl = TRUE, ignore.case = TRUE)
    )[[1]]
    if (length(local_terminal) && !identical(local_terminal, "")) {
      local_position <- suppressWarnings(as.integer(gsub("[^0-9]", "", local_terminal)))
      add_tokens(local_terminal, peptide_start + local_position - 1L)
    }

    local_explicit <- regmatches(text, gregexpr("@pep[0-9]+", text, perl = TRUE, ignore.case = TRUE))[[1]]
    if (length(local_explicit) && !identical(local_explicit, "")) {
      local_position <- suppressWarnings(as.integer(gsub("[^0-9]", "", local_explicit)))
      add_tokens(local_explicit, peptide_start + local_position - 1L)
    }
  }

  if (!length(tokens)) return(data.table::data.table())
  unique(data.table::rbindlist(tokens), by = c("site_position", "site_label"))
}

data_viewer_ptm_annotation_is_ignored <- function(annotation) {
  normalized <- tolower(data_viewer_character(annotation))
  !nzchar(normalized) || grepl(
    paste(
      "carbamidomethyl",
      "unimod\\s*:\\s*4\\b",
      "pyro[- ]?glu",
      "unimod\\s*:\\s*(27|28)\\b",
      "ammonia[- ]?loss",
      "\\b(false|none|na|nan|null)\\b",
      sep = "|"
    ),
    normalized,
    perl = TRUE
  )
}

data_viewer_modified_sequence_sites <- function(modified_sequence, peptide_start, peptide_end = NA_integer_) {
  modified_sequence <- data_viewer_character(modified_sequence)
  peptide_start <- suppressWarnings(as.integer(peptide_start))
  peptide_end <- suppressWarnings(as.integer(peptide_end))
  if (!nzchar(modified_sequence) || !is.finite(peptide_start)) return(data.table::data.table())

  matches <- gregexpr("\\[[^]]+\\]|\\([^)]*\\)", modified_sequence, perl = TRUE)
  locations <- matches[[1]]
  if (!length(locations) || locations[[1]] < 0L) return(data.table::data.table())
  tokens <- regmatches(modified_sequence, matches)[[1]]
  rows <- vector("list", length(tokens))
  for (index in seq_along(tokens)) {
    token <- tokens[[index]]
    annotation <- substring(token, 2L, nchar(token) - 1L)
    if (data_viewer_ptm_annotation_is_ignored(annotation)) next

    preceding <- if (locations[[index]] > 1L) {
      substr(modified_sequence, 1L, locations[[index]] - 1L)
    } else {
      ""
    }
    preceding <- gsub("\\[[^]]*\\]|\\([^)]*\\)", "", preceding, perl = TRUE)
    local_position <- lengths(regmatches(preceding, gregexpr("[ACDEFGHIKLMNPQRSTVWY]", preceding, perl = TRUE)))
    terminal_n <- grepl("(?:protein[ _-]*)?n[ _-]?term(?:inal)?", annotation, ignore.case = TRUE, perl = TRUE)
    terminal_c <- grepl("(?:protein[ _-]*)?c[ _-]?term(?:inal)?", annotation, ignore.case = TRUE, perl = TRUE)
    if (terminal_n) {
      site_position <- peptide_start
      site_label <- "N-term1"
    } else if (terminal_c) {
      inferred_end <- peptide_start + max(0L, local_position - 1L)
      site_position <- if (is.finite(peptide_end)) peptide_end else inferred_end
      site_label <- paste0("C-term", max(1L, local_position))
    } else if (local_position >= 1L) {
      site_position <- peptide_start + local_position - 1L
      residue <- substr(preceding, nchar(preceding), nchar(preceding))
      site_label <- paste0(residue, local_position)
    } else {
      next
    }
    rows[[index]] <- data.table::data.table(
      site_position = as.integer(site_position),
      site_label = site_label,
      ptm_class = data_viewer_ptm_class_from_text(annotation),
      annotation = paste0("modified_sequence:", token)
    )
  }
  unique(data.table::rbindlist(rows, use.names = TRUE, fill = TRUE), by = c(
    "site_position", "site_label", "ptm_class", "annotation"
  ))
}

data_viewer_extract_modified_sequence_sites <- function(peptides) {
  if (!nrow(peptides) || !"modified_sequence" %in% names(peptides)) return(data.table::data.table())
  rows <- vector("list", nrow(peptides))
  for (index in seq_len(nrow(peptides))) {
    sites <- data_viewer_modified_sequence_sites(
      peptides$modified_sequence[index],
      if ("start" %in% names(peptides)) peptides$start[index] else NA_integer_,
      if ("end" %in% names(peptides)) peptides$end[index] else NA_integer_
    )
    if (!nrow(sites)) next
    rows[[index]] <- data.table::data.table(
      protein_id = peptides$protein_id[index],
      entity_key = peptides$entity_key[index],
      peptide_id = peptides$peptide_id[index],
      site_position = sites$site_position,
      site_label = sites$site_label,
      source = "identified",
      ptm_class = sites$ptm_class,
      modified_sequence = data_viewer_character(peptides$modified_sequence[index]),
      annotation = sites$annotation
    )
  }
  data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
}

data_viewer_extract_site_rows <- function(peptides, field, source, class_field = NULL, sequence_field = "modified_sequence") {
  if (!nrow(peptides) || !field %in% names(peptides)) return(data.table::data.table())
  rows <- vector("list", nrow(peptides))
  for (index in seq_len(nrow(peptides))) {
    text <- data_viewer_character(peptides[[field]][index])
    if (!nzchar(text)) next
    sites <- if (identical(source, "reference")) {
      data_viewer_reference_mod_res(text)
    } else {
      peptide_start <- if ("start" %in% names(peptides)) peptides$start[index] else NA_integer_
      identified <- data_viewer_identified_site_tokens(text, peptide_start)
      if (nrow(identified)) {
        fallback_class <- if (!is.null(class_field) && class_field %in% names(peptides)) {
          data_viewer_character(peptides[[class_field]][index])
        } else {
          "other"
        }
        identified[, `:=`(
          ptm_class = data_viewer_ptm_class_from_text(text, fallback = fallback_class),
          annotation = text
        )]
      }
      identified
    }
    if (!nrow(sites)) next
    rows[[index]] <- data.table::data.table(
      protein_id = peptides$protein_id[index],
      entity_key = peptides$entity_key[index],
      peptide_id = peptides$peptide_id[index],
      site_position = sites$site_position,
      site_label = sites$site_label,
      source = source,
      ptm_class = sites$ptm_class,
      modified_sequence = if (sequence_field %in% names(peptides)) data_viewer_character(peptides[[sequence_field]][index]) else "",
      annotation = sites$annotation
    )
  }
  data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
}

data_viewer_prepare_ptm_sites <- function(peptides, cfg) {
  input_cfg <- data_viewer_config(cfg)$input %||% list()
  explicit <- data_viewer_optional_table(input_cfg$ptm_sites_tsv %||% NULL, cfg)
  if (nrow(explicit)) {
    protein_col <- data_viewer_first_column(explicit, c("protein_id", "Accession", "Uniprot_ID"))
    position_col <- data_viewer_first_column(explicit, c("site_position", "position", "residue_position"))
    if (!is.null(protein_col) && protein_col != "protein_id") data.table::setnames(explicit, protein_col, "protein_id")
    if (!is.null(position_col) && position_col != "site_position") data.table::setnames(explicit, position_col, "site_position")
    if (!"source" %in% names(explicit)) explicit[, source := "identified"]
    if (!"ptm_class" %in% names(explicit)) explicit[, ptm_class := "PTM"]
    if (!"entity_key" %in% names(explicit)) explicit[, entity_key := ""]
    if (!"peptide_id" %in% names(explicit)) explicit[, peptide_id := ""]
    if (!"site_label" %in% names(explicit)) explicit[, site_label := as.character(site_position)]
    if (!"modified_sequence" %in% names(explicit)) explicit[, modified_sequence := ""]
    if (!"annotation" %in% names(explicit)) explicit[, annotation := ""]
  }
  identified <- data_viewer_extract_site_rows(peptides, "identified_ptm_summary", "identified", "identified_ptm_class")
  has_identified_summary <- if ("identified_ptm_summary" %in% names(peptides)) {
    nzchar(data_viewer_character(peptides$identified_ptm_summary))
  } else {
    rep(FALSE, nrow(peptides))
  }
  modified_sequence_identified <- data_viewer_extract_modified_sequence_sites(peptides[!has_identified_summary])
  identified <- unique(data.table::rbindlist(
    list(identified, modified_sequence_identified),
    use.names = TRUE,
    fill = TRUE
  ), by = c("protein_id", "entity_key", "site_position", "source", "ptm_class", "site_label"))
  reference <- data_viewer_extract_site_rows(peptides, "reference_uniprot_modification_sites", "reference", "reference_uniprot_modification_classes")
  # Reference MOD_RES annotations describe the protein sequence, not an
  # individual observed peptide. The same protein-level annotation is carried
  # on every peptide-map row. Emit one visual marker per protein coordinate;
  # UniProt can declare more than one modification at the same residue.
  if (nrow(reference)) {
    reference[, `:=`(
      entity_key = "",
      peptide_id = "",
      modified_sequence = ""
    )]
    reference <- unique(reference, by = c(
      "protein_id", "site_position", "site_label", "source", "ptm_class", "annotation"
    ))[, .(
      entity_key = "",
      peptide_id = "",
      site_label = site_label[[1]],
      ptm_class = data_viewer_prioritize_ptm_class(ptm_class),
      modified_sequence = "",
      annotation = paste(unique(annotation[nzchar(annotation)]), collapse = " ; ")
    ), by = .(protein_id, site_position, source)]
  }
  result <- data.table::rbindlist(list(explicit, identified, reference), use.names = TRUE, fill = TRUE)
  if (!nrow(result)) return(result)
  result[, site_position := suppressWarnings(as.integer(site_position))]
  result <- result[!is.na(site_position) & site_position >= 1 & nzchar(data_viewer_character(protein_id))]
  unique(result, by = c("protein_id", "entity_key", "site_position", "source", "ptm_class", "site_label"))
}

data_viewer_profile_key_lookup <- function(entities) {
  unique(data.table::rbindlist(list(
    entities[, .(profile_id = entity_key, entity_key)],
    entities[, .(profile_id = entity_id, entity_key)],
    entities[nzchar(proteoform_id), .(profile_id = proteoform_id, entity_key)],
    entities[nzchar(peptide_id), .(profile_id = peptide_id, entity_key)],
    entities[entity_type == "protein", .(profile_id = protein_id, entity_key)]
  ), use.names = TRUE), by = "profile_id")
}

data_viewer_point_profile_ids <- function(table) {
  id_columns <- intersect(
    c("entity_key", "profile_id", "entity_id", "Viewer_ID"),
    names(table)
  )

  if (!length(id_columns)) return(rep("", nrow(table)))

  ids <- data_viewer_character(table[[id_columns[[1L]]]])

  for (column in id_columns[-1L]) {
    missing <- which(!nzchar(ids))

    if (!length(missing)) break

    ids[missing] <- data_viewer_character(table[[column]][missing])
  }

  ids
}

data_viewer_prepare_point_evidence <- function(
  cfg, profiles, peptides, entities, profile_columns, fractions = NULL
) {
  viewer_cfg <- data_viewer_config(cfg)
  input_cfg <- viewer_cfg$input %||% list()
  stats_inputs <- input_cfg$profile_point_stats_tsvs
  if (!length(stats_inputs)) stats_inputs <- input_cfg$profile_point_stats_tsv
  evidence_inputs <- input_cfg$fraction_peptide_evidence_tsvs
  if (!length(evidence_inputs)) evidence_inputs <- input_cfg$fraction_peptide_evidence_tsv
  stats_sources <- data_viewer_input_path_specs(
    stats_inputs,
    cfg,
    source_label = "Viewer point-statistics source"
  )

  evidence_sources <- data_viewer_input_path_specs(
    evidence_inputs,
    cfg,
    source_label = "Viewer fraction-evidence source"
  )

  if (isTRUE(viewer_cfg$auto_sidecars %||% TRUE)) {
    legacy_dir <- data_viewer_resolve_path(cfg$minimal_viewer$output_dir %||% NULL, cfg)
    legacy_stats <- if (is.null(legacy_dir)) NULL else file.path(legacy_dir, "profile_point_stats.tsv")
    legacy_evidence <- if (is.null(legacy_dir)) NULL else file.path(legacy_dir, "profile_peptide_evidence.tsv")
    if (!length(stats_sources) && !is.null(legacy_stats) && file.exists(legacy_stats)) {
      stats_sources <- list(list(path = legacy_stats, condition = ""))
    }
    if (!length(evidence_sources) && !is.null(legacy_evidence) && file.exists(legacy_evidence)) {
      evidence_sources <- list(list(path = legacy_evidence, condition = ""))
    }
  }
  source <- NULL
  if ((!length(stats_sources) || !length(evidence_sources)) && isTRUE(viewer_cfg$auto_sidecars %||% TRUE) && exists("resolve_minimal_viewer_point_stats_source", mode = "function")) {
    source <- resolve_minimal_viewer_point_stats_source(cfg)
  }

  lookup <- data_viewer_profile_key_lookup(entities)
  column_conditions <- if (is.null(fractions)) {
    data_viewer_infer_condition(sub("\\|[^|]+$", "", profile_columns), cfg)
  } else {
    fractions$condition[match(profile_columns, fractions$profile_column)]
  }

  read_sources <- function(specs) {
    sources <- lapply(specs, function(spec) {
      dt <- data.table::fread(spec$path)
      retained <- data_viewer_point_profile_ids(dt) %chin% lookup$profile_id
      if (!all(retained)) dt <- dt[retained]
      source_columns <- profile_columns
      if (nzchar(spec$condition)) {
        source_columns <- profile_columns[!is.na(column_conditions) & column_conditions == spec$condition]
        if (!length(source_columns)) {
          stop("Evidence source condition has no profile columns: ", spec$condition, call. = FALSE)
        }
      }
      if (!"profile_column" %in% names(dt) && "profile_col" %in% names(dt)) {
        data.table::setnames(dt, "profile_col", "profile_column")
      }
      if ("profile_index" %in% names(dt)) {
        has_column <- "profile_column" %in% names(dt)
        if (!has_column && length(specs) > 1L && !nzchar(spec$condition)) {
          stop("Multiple index-based evidence sources require an explicit condition for each source.", call. = FALSE)
        }
        index <- suppressWarnings(as.numeric(dt$profile_index))
        if (any(!is.finite(index) | index != floor(index) | index < 1 | index > length(source_columns))) {
          stop("Evidence profile_index is outside its source fraction axis: ", spec$path, call. = FALSE)
        }
        source_column <- source_columns[as.integer(index)]
        if (has_column && any(is.na(dt$profile_column) | dt$profile_column != source_column)) {
          stop("Evidence profile_index disagrees with its source profile_column: ", spec$path, call. = FALSE)
        }
        dt[, `:=`(
          profile_column = source_column,
          profile_index = match(source_column, profile_columns)
        )]
      }
      if ("profile_column" %in% names(dt) && any(!dt$profile_column %in% source_columns)) {
        stop("Evidence profile_column does not belong to its declared source: ", spec$path, call. = FALSE)
      }
      dt
    })

    if (length(sources) == 1L) return(sources[[1L]])

    data.table::rbindlist(sources, use.names = TRUE, fill = TRUE)
  }

  if (!is.null(source)) {
    profile_ref <- data.table::copy(profiles)
    if (!"feature_type" %in% names(profile_ref) && "entity_type" %in% names(profile_ref)) profile_ref[, feature_type := entity_type]
    if (!"Viewer_ID" %in% names(profile_ref) && "entity_id" %in% names(profile_ref)) profile_ref[, Viewer_ID := entity_id]
    id_col <- data_viewer_first_column(profile_ref, c("entity_id", "Viewer_ID"))
  }
  stats <- if (length(stats_sources)) {
    read_sources(stats_sources)
  } else if (!is.null(source) && exists("minimal_viewer_build_point_stats", mode = "function")) {
    minimal_viewer_build_point_stats(source, profile_dt = profile_ref, peptide_map_dt = peptides, id_col = id_col)
  } else data.table::data.table()
  evidence <- if (length(evidence_sources)) {
    read_sources(evidence_sources)
  } else if (!is.null(source) && exists("minimal_viewer_build_peptide_evidence", mode = "function")) {
    minimal_viewer_build_peptide_evidence(source, profile_dt = profile_ref, peptide_map_dt = peptides, id_col = id_col, profile_cols = profile_columns)
  } else data.table::data.table()
  normalize <- function(dt) {
    if (!nrow(dt)) return(dt)
    dt[, profile_id := data_viewer_point_profile_ids(dt)]
    dt[, entity_key := lookup$entity_key[match(profile_id, lookup$profile_id)]]
    retained <- !is.na(dt$entity_key) & nzchar(dt$entity_key)
    if (!all(retained)) dt <- dt[retained]
    if (!"profile_column" %in% names(dt) && "profile_col" %in% names(dt)) data.table::setnames(dt, "profile_col", "profile_column")
    if (!"profile_column" %in% names(dt) && "profile_index" %in% names(dt)) {
      index <- suppressWarnings(as.integer(dt$profile_index))
      dt[, profile_column := ifelse(index >= 1 & index <= length(profile_columns), profile_columns[index], as.character(profile_index))]
    }
    dt
  }
  stats <- normalize(stats)
  evidence <- normalize(evidence)
  list(stats = stats, evidence = evidence)
}

data_viewer_prepare_features <- function(cfg) {
  viewer_cfg <- data_viewer_config(cfg)
  input_cfg <- viewer_cfg$input %||% list()
  source_specs <- data_viewer_input_path_specs(
    input_cfg$called_features_tsvs %||% input_cfg$called_features_tsv %||% NULL,
    cfg,
    source_label = "Viewer called-feature source"
  )
  if (!length(source_specs)) {
    directory <- data_viewer_resolve_path(viewer_cfg$interaction_scoring_dir %||% cfg$interaction_scoring$output_dir %||% NULL, cfg)
    candidate <- if (is.null(directory)) NULL else file.path(directory, "interaction_feature_table.tsv")
    if (!is.null(candidate) && file.exists(candidate)) {
      source_specs <- list(list(path = candidate, condition = ""))
    }
  }
  features <- data.table::rbindlist(lapply(source_specs, function(spec) {
    source <- data.table::fread(spec$path)
    condition_column <- data_viewer_first_column(source, c("condition", "Condition", "group"))
    configured_conditions <- data_viewer_condition_levels(cfg)
    inferred_condition <- if (nzchar(spec$condition)) {
      spec$condition
    } else if (length(configured_conditions)) {
      candidate <- data_viewer_infer_condition(basename(spec$path), cfg)[[1L]]
      if (candidate %in% configured_conditions) candidate else ""
    } else {
      ""
    }
    if (is.null(condition_column)) {
      source[, condition := inferred_condition]
    } else {
      condition <- data_viewer_character(source[[condition_column]])
      condition[!nzchar(condition)] <- inferred_condition
      source[, condition := condition]
    }
    source
  }), use.names = TRUE, fill = TRUE)
  if (!nrow(features)) return(features)
  if (!"protein_id" %in% names(features)) {
    protein_col <- data_viewer_first_column(features, c("entity_id", "entity_profile_id"))
    features[, protein_id := if (is.null(protein_col)) "" else data_viewer_character(get(protein_col))]
  }
  if (!"feature_entity_id" %in% names(features)) {
    if ("feature_row_id" %in% names(features)) features[, feature_entity_id := as.character(feature_row_id)] else features[, feature_entity_id := as.character(seq_len(.N))]
  }
  condition_col <- data_viewer_first_column(features, c("condition", "Condition", "group"))
  if (is.null(condition_col)) {
    features[, condition := ""]
  } else {
    features[, condition := data_viewer_character(get(condition_col))]
  }
  qualified_col <- data_viewer_first_column(features, c("condition_node_id", "feature_condition_id"))
  if (!"feature_entity_id_raw" %in% names(features)) {
    features[, feature_entity_id_raw := data_viewer_character(feature_entity_id)]
  } else {
    features[, feature_entity_id_raw := data_viewer_character(feature_entity_id_raw)]
  }
  if (!is.null(qualified_col)) {
    qualified <- data_viewer_character(features[[qualified_col]])
    use <- nzchar(qualified)
    features[use, feature_entity_id := qualified[use]]
  } else {
    features[nzchar(condition), feature_entity_id := paste(condition, feature_entity_id_raw, sep = "||")]
  }
  features[, protein_id := data_viewer_character(protein_id)]
  features[, feature_entity_id := data_viewer_character(feature_entity_id)]
  features
}

data_viewer_empty_differential <- function() {
  data.table::data.table(
    result_id = character(),
    entity_level = character(),
    entity_id = character(),
    entity_key = character(),
    protein_id = character(),
    method = character(),
    contrast = character(),
    feature_id = character(),
    apex = numeric(),
    p_value = numeric(),
    adjusted_p_value = numeric(),
    q_value = numeric(),
    effect_name = character(),
    effect_value = numeric(),
    log2fc = numeric(),
    profile_area_log2FC = numeric(),
    manhattan_mean_between = numeric(),
    manhattan_mean_within = numeric(),
    manhattan_delta = numeric(),
    manhattan_ratio = numeric(),
    manhattan_log2_ratio = numeric(),
    test_status = character(),
    is_exploratory = logical(),
    semi_specific_peptide_count = integer(),
    called_proteoform_count = integer()
  )
}

data_viewer_prepare_differential <- function(cfg, entities, peptides, condition_calls) {
  viewer_cfg <- data_viewer_config(cfg)
  input_cfg <- viewer_cfg$input %||% list()
  candidates <- c(
    input_cfg$differential_results_tsv %||% NULL,
    input_cfg$differential_results_long_tsv %||% NULL
  )
  differential_dir <- data_viewer_resolve_path(
    viewer_cfg$differential_abundance_dir %||% cfg$differential_abundance$output_dir %||% NULL,
    cfg
  )
  if (!is.null(differential_dir)) {
    candidates <- c(
      candidates,
      file.path(differential_dir, "differential_results_long.tsv"),
      file.path(differential_dir, "differential_results.tsv")
    )
  }
  path <- NULL
  for (candidate in candidates) {
    resolved <- data_viewer_resolve_path(candidate, cfg, must_exist = TRUE)
    if (!is.null(resolved)) {
      path <- resolved
      break
    }
  }
  if (is.null(path)) {
    empty <- data_viewer_empty_differential()
    return(list(results = empty, filter_index = empty[, .(
      protein_id, entity_level, method, p_value, adjusted_p_value, q_value,
      log2fc, profile_area_log2FC, effect_value, manhattan_log2_ratio
    )]))
  }

  raw <- data.table::fread(path)
  if (!nrow(raw)) {
    empty <- data_viewer_empty_differential()
    return(list(results = empty, filter_index = empty[, .(
      protein_id, entity_level, method, p_value, adjusted_p_value, q_value,
      log2fc, profile_area_log2FC, effect_value, manhattan_log2_ratio
    )]))
  }
  value <- function(candidates, default = NA) {
    column <- data_viewer_first_column(raw, candidates)
    if (is.null(column)) rep(default, nrow(raw)) else raw[[column]]
  }
  character_value <- function(candidates, default = "") {
    data_viewer_character(value(candidates, default))
  }
  numeric_value <- function(candidates, default = NA_real_) {
    suppressWarnings(as.numeric(value(candidates, default)))
  }

  results <- data.table::data.table(
    entity_level = tolower(character_value(c("entity_level", "differential_level", "level"), "proteoform")),
    entity_id = character_value(c("entity_id", "Viewer_ID", "id", "proteoform_id", "peptide_id")),
    protein_id = character_value(c("protein_id", "Accession", "Uniprot_ID")),
    method = tolower(character_value(c("method", "differential_method"))),
    contrast = character_value(c("contrast", "comparison")),
    feature_id = character_value(c("feature_id", "feature_entity_id", "feature_row_id")),
    apex = numeric_value(c("apex", "apex_fraction")),
    p_value = numeric_value(c("p_value", "pVal", "medianPVal", "da_pVal")),
    adjusted_p_value = numeric_value(c(
      "adjusted_p_value", "p_adjusted", "pBHadj", "global_pBHadj", "da_pBHadj"
    )),
    q_value = numeric_value(c("q_value", "qVal", "global_qVal", "da_qVal")),
    effect_name = character_value(c("effect_name", "effect_type")),
    effect_value = numeric_value(c("effect_value")),
    log2fc = numeric_value(c(
      "log2fc", "log2FC", "medianLog2FC", "da_log2FC",
      "global_medianLog2FC_imp", "global_log2FC_imp"
    )),
    profile_area_log2FC = numeric_value(c(
      "profile_area_log2FC", "profile_area_log2fc", "fold_change"
    )),
    manhattan_mean_between = numeric_value(c(
      "manhattan_mean_between", "mean_distance_between", "mean_between"
    )),
    manhattan_mean_within = numeric_value(c(
      "manhattan_mean_within", "mean_distance_within", "mean_within"
    )),
    manhattan_delta = numeric_value(c("manhattan_delta", "distance_delta")),
    manhattan_ratio = numeric_value(c("manhattan_ratio", "distance_ratio")),
    manhattan_log2_ratio = numeric_value(c(
      "manhattan_log2_ratio", "log2_distance_ratio", "effect_value"
    )),
    test_status = character_value(c("test_status", "status"), "ok"),
    is_exploratory = data_viewer_truthy(value(c("is_exploratory"), FALSE)),
    semi_specific_peptide_count = suppressWarnings(as.integer(numeric_value(c(
      "semi_specific_peptide_count", "n_semi_specific_peptides"
    )))),
    called_proteoform_count = suppressWarnings(as.integer(numeric_value(c(
      "called_proteoform_count", "n_called_proteoforms"
    ))))
  )
  results[!entity_level %in% c("protein", "proteoform", "peptide"), entity_level := "proteoform"]
  results[!nzchar(method), method := ifelse(
    is.finite(manhattan_ratio) | is.finite(manhattan_log2_ratio),
    "manhattan",
    "ccprofiler"
  )]
  results[method %in% c("cc_profiler", "cc-profiler"), method := "ccprofiler"]
  results[!nzchar(entity_id), entity_id := feature_id]
  results[!nzchar(effect_name) & method == "manhattan", effect_name := "log2_distance_ratio"]
  results[!nzchar(effect_name) & method != "manhattan", effect_name := "log2FC"]
  results[!is.finite(effect_value) & method == "manhattan", effect_value := manhattan_log2_ratio]
  results[!is.finite(effect_value) & method != "manhattan", effect_value := log2fc]
  results[!is.finite(adjusted_p_value), adjusted_p_value := q_value]
  results[!is.finite(q_value), q_value := adjusted_p_value]

  entity_lookup <- unique(entities[, .(entity_level = entity_type, entity_id, entity_key, entity_protein_id = protein_id)])
  results <- merge(
    results,
    entity_lookup,
    by = c("entity_level", "entity_id"),
    all.x = TRUE,
    sort = FALSE
  )
  results[!nzchar(protein_id) & nzchar(entity_protein_id), protein_id := entity_protein_id]
  results[is.na(entity_key) | !nzchar(entity_key), entity_key := data_viewer_entity_key(entity_level, entity_id)]
  results[, entity_protein_id := NULL]

  if (nrow(peptides)) {
    semi_counts <- peptides[data_viewer_truthy(is_semi_specific), .(
      derived_semi_count = data.table::uniqueN(peptide_id)
    ), by = protein_id]
    results <- merge(results, semi_counts, by = "protein_id", all.x = TRUE, sort = FALSE)
    results[is.na(semi_specific_peptide_count), semi_specific_peptide_count := derived_semi_count]
    results[, derived_semi_count := NULL]
  }
  if (nrow(condition_calls)) {
    call_counts <- condition_calls[, .(
      derived_call_count = data.table::uniqueN(proteoform_id)
    ), by = .(protein_id, condition)][, .(
      derived_call_count = max(derived_call_count)
    ), by = protein_id]
    results <- merge(results, call_counts, by = "protein_id", all.x = TRUE, sort = FALSE)
    results[is.na(called_proteoform_count), called_proteoform_count := derived_call_count]
    results[, derived_call_count := NULL]
  }
  results[is.na(semi_specific_peptide_count), semi_specific_peptide_count := 0L]
  results[is.na(called_proteoform_count), called_proteoform_count := 0L]
  results[, result_id := paste(
    method, entity_level, entity_id,
    ifelse(nzchar(feature_id), feature_id, "profile"),
    ifelse(is.finite(apex), format(apex, trim = TRUE), "global"),
    contrast, seq_len(.N), sep = "||"
  )]
  data.table::setcolorder(results, names(data_viewer_empty_differential()))

  # Keep the eagerly loaded filter index intentionally narrow. Detailed rows,
  # labels, and secondary statistics remain available in the protein shards.
  filter_index <- results[, .(
    protein_id, entity_level, method, p_value, adjusted_p_value, q_value,
    log2fc, profile_area_log2FC, effect_value, manhattan_log2_ratio
  )]
  list(results = results, filter_index = filter_index)
}

data_viewer_prepare_network <- function(cfg, entities, max_edges = 10000L) {
  viewer_cfg <- data_viewer_config(cfg)
  input_cfg <- viewer_cfg$input %||% list()
  source_specs <- data_viewer_input_path_specs(
    input_cfg$interaction_edges_tsvs %||% input_cfg$interaction_edges_tsv %||% NULL,
    cfg,
    source_label = "Viewer interaction-edge source"
  )
  if (!length(source_specs)) {
    directory <- data_viewer_resolve_path(viewer_cfg$interaction_scoring_dir %||% cfg$interaction_scoring$output_dir %||% NULL, cfg)
    candidates <- if (is.null(directory)) character() else file.path(directory, c(
      "interaction_feature_network_edges.tsv",
      "interaction_pair_scores.tsv",
      "interaction_edges.tsv"
    ))
    paths <- candidates[file.exists(candidates)][1]
    if (is.na(paths)) paths <- character()
    source_specs <- lapply(paths, function(path) list(path = path, condition = ""))
  }
  if (!length(source_specs) && exists("resolve_minimal_viewer_network_edges_source", mode = "function")) {
    source_specs <- data_viewer_input_path_specs(
      resolve_minimal_viewer_network_edges_source(cfg) %||% character(),
      cfg,
      source_label = "Viewer interaction-edge source"
    )
  }
  raw <- data.table::rbindlist(lapply(source_specs, function(spec) {
    source <- data.table::fread(spec$path)
    condition_column <- data_viewer_first_column(source, c("condition", "Condition", "group"))
    configured_conditions <- data_viewer_condition_levels(cfg)
    inferred_condition <- if (nzchar(spec$condition)) {
      spec$condition
    } else if (length(configured_conditions)) {
      candidate <- data_viewer_infer_condition(basename(spec$path), cfg)[[1L]]
      if (candidate %in% configured_conditions) candidate else ""
    } else {
      ""
    }
    if (is.null(condition_column)) {
      source[, condition := inferred_condition]
    } else {
      condition <- data_viewer_character(source[[condition_column]])
      condition[!nzchar(condition)] <- inferred_condition
      source[, condition := condition]
    }
    source
  }), use.names = TRUE, fill = TRUE)
  if (!nrow(raw)) return(list(edges = data.table::data.table(), nodes = data.table::data.table(), extra_entities = data.table::data.table()))

  value <- function(candidates, default = "") {
    column <- data_viewer_first_column(raw, candidates)
    if (is.null(column)) {
      if (length(default) == nrow(raw)) default else rep(default, length.out = nrow(raw))
    } else raw[[column]]
  }
  condition <- data_viewer_character(value(c("condition", "Condition", "group")))
  source_id <- data_viewer_character(value(c("entity_profile_id", "entity_id", "source", "source_id")))
  target_id <- data_viewer_character(value(c("entity_profile_id_b", "entity_id_b", "target", "target_id")))
  source_protein <- data_viewer_character(value(c("protein_id", "source_protein"), source_id))
  target_protein <- data_viewer_character(value(c("protein_id_b", "target_protein"), target_id))
  if (identical(viewer_cfg$entity_level, "protein") && any(source_id != source_protein | target_id != target_protein)) {
    stop("Protein-only networks require parent protein entity identities.")
  }
  source_gene <- data_viewer_character(value(c("gene_name", "source_gene")))
  target_gene <- data_viewer_character(value(c("gene_name_b", "target_gene")))
  edge_id <- data_viewer_character(value(c("pair_id", "edge_id"), seq_len(nrow(raw))))
  score <- suppressWarnings(as.numeric(value(c(viewer_cfg$network_score_column %||% "interaction_score", "interaction_score", "score"), NA_real_)))
  empirical_features <- any(c("feature_entity_id", "feature_entity_id_b", "qvalue_b") %in% names(raw))

  edge_q_columns <- if (empirical_features) c("edge_qvalue", "edge_q_value") else c("edge_qvalue", "edge_q_value", "qvalue", "q_value")

  qvalue <- suppressWarnings(as.numeric(value(edge_q_columns, NA_real_)))
  feature_a <- data_viewer_character(value(c("feature_entity_id", "feature_id")))
  feature_b <- data_viewer_character(value(c("feature_entity_id_b", "feature_id_b")))
  feature_a_raw <- data_viewer_character(value(c("feature_entity_id_raw", "feature_id_raw"), feature_a))
  feature_b_raw <- data_viewer_character(value(c("feature_entity_id_b_raw", "feature_id_b_raw"), feature_b))
  resolution <- data_viewer_character(value(c("edge_resolution_class", "feature_resolution_class")))
  source_resolution <- data_viewer_character(value(c("feature_resolution_class", "source_feature_resolution_class")))
  target_resolution <- data_viewer_character(value(c("feature_resolution_class_b", "target_feature_resolution_class")))
  source_proteoform_count <- suppressWarnings(as.integer(value(c(
    "protein_n_called_proteoforms", "source_protein_n_called_proteoforms"
  ), NA_integer_)))
  target_proteoform_count <- suppressWarnings(as.integer(value(c(
    "protein_n_called_proteoforms_b", "target_protein_n_called_proteoforms"
  ), NA_integer_)))
  source_specific <- data_viewer_truthy(value(
    c("is_proteoform_specific_feature", "source_is_proteoform_specific_feature"),
    grepl("proteoform_specific", resolution) & source_id != source_protein
  )) | source_resolution == "proteoform_specific_feature"
  target_specific <- data_viewer_truthy(value(
    c("is_proteoform_specific_feature_b", "target_is_proteoform_specific_feature"),
    grepl("proteoform_specific", resolution) & target_id != target_protein
  )) | target_resolution == "proteoform_specific_feature"
  source_shared <- data_viewer_truthy(value(
    c("is_shared_proteoform_feature", "source_is_shared_proteoform_feature"),
    grepl("shared_proteoform", resolution)
  )) | source_resolution == "shared_proteoform_feature"
  target_shared <- data_viewer_truthy(value(
    c("is_shared_proteoform_feature_b", "target_is_shared_proteoform_feature"),
    grepl("shared_proteoform", resolution)
  )) | target_resolution == "shared_proteoform_feature"
  endpoint_class <- function(specific, shared, proteoform_count) {
    ifelse(
      specific,
      "proteoform_specific",
      ifelse(
        shared,
        "shared_proteoform",
        ifelse(is.finite(proteoform_count) & proteoform_count <= 1L, "single_proteoform", "protein_level")
      )
    )
  }
  source_node_class <- endpoint_class(source_specific, source_shared, source_proteoform_count)
  target_node_class <- endpoint_class(target_specific, target_shared, target_proteoform_count)
  source_node <- data_viewer_character(value(c(
    "source_node_id", "condition_node_id", "source_entity_key"
  )))
  target_node <- data_viewer_character(value(c(
    "target_node_id", "condition_node_id_b", "target_entity_key"
  )))

  lookup <- unique(entities[, .(entity_id, entity_key)])
  source_key <- lookup$entity_key[match(source_id, lookup$entity_id)]
  target_key <- lookup$entity_key[match(target_id, lookup$entity_id)]
  source_qualified <- nzchar(condition) & nzchar(feature_a)
  target_qualified <- nzchar(condition) & nzchar(feature_b)
  source_node[!nzchar(source_node) & source_qualified] <- paste(
    condition[!nzchar(source_node) & source_qualified],
    feature_a[!nzchar(source_node) & source_qualified],
    sep = "||"
  )
  target_node[!nzchar(target_node) & target_qualified] <- paste(
    condition[!nzchar(target_node) & target_qualified],
    feature_b[!nzchar(target_node) & target_qualified],
    sep = "||"
  )
  source_key[nzchar(source_node)] <- source_node[nzchar(source_node)]
  target_key[nzchar(target_node)] <- target_node[nzchar(target_node)]
  condition_source <- nzchar(condition) & !nzchar(source_node)
  condition_target <- nzchar(condition) & !nzchar(target_node)
  source_key[condition_source] <- paste(condition[condition_source], source_id[condition_source], sep = "||")
  target_key[condition_target] <- paste(condition[condition_target], target_id[condition_target], sep = "||")
  source_missing <- is.na(source_key) | !nzchar(source_key)
  target_missing <- is.na(target_key) | !nzchar(target_key)
  source_key[source_missing] <- data_viewer_entity_key("network", source_id[source_missing])
  target_key[target_missing] <- data_viewer_entity_key("network", target_id[target_missing])
  source_feature_id <- ifelse(nzchar(source_node), source_node, feature_a)
  target_feature_id <- ifelse(nzchar(target_node), target_node, feature_b)
  source_status <- data_viewer_character(value(c("source_feature_status", "feature_rescue_status")))

  target_status <- data_viewer_character(value(c("target_feature_status", "feature_rescue_status_b")))

  source_status[!nzchar(source_status)] <- data_viewer_character(value("feature_detection_class"))[!nzchar(source_status)]

  target_status[!nzchar(target_status)] <- data_viewer_character(value("feature_detection_class_b"))[!nzchar(target_status)]

  edges <- data.table::data.table(
    edge_id = ifelse(nzchar(condition), paste(condition, edge_id, sep = "||"), edge_id),
    condition = condition,
    source_entity_id = source_id,
    target_entity_id = target_id,
    source_entity_key = source_key,
    target_entity_key = target_key,
    source_protein = source_protein,
    target_protein = target_protein,
    source_gene = source_gene,
    target_gene = target_gene,
    source_feature_id = source_feature_id,
    target_feature_id = target_feature_id,
    source_feature_id_raw = feature_a_raw,
    target_feature_id_raw = feature_b_raw,
    source_node_class = source_node_class,
    target_node_class = target_node_class,
    source_proteoform_count = source_proteoform_count,
    target_proteoform_count = target_proteoform_count,
    source_apex = suppressWarnings(as.numeric(value(c("apex", "source_apex"), NA_real_))),
    target_apex = suppressWarnings(as.numeric(value(c("apex_b", "target_apex"), NA_real_))),
    source_apex_mw = suppressWarnings(as.numeric(value(c("apex_mw", "source_apex_mw"), NA_real_))),
    target_apex_mw = suppressWarnings(as.numeric(value(c("apex_mw_b", "target_apex_mw"), NA_real_))),
    interaction_score = score,
    qvalue = qvalue,
    source_peak_qvalue = suppressWarnings(as.numeric(value(c("source_peak_qvalue", if (empirical_features) "qvalue"), NA_real_))),
    target_peak_qvalue = suppressWarnings(as.numeric(value(c("target_peak_qvalue", "qvalue_b"), NA_real_))),
    source_feature_status = source_status,
    target_feature_status = target_status,
    edge_resolution_class = resolution
  )
  edges <- edges[nzchar(source_entity_id) & nzchar(target_entity_id) & nzchar(source_entity_key) & nzchar(target_entity_key)]
  data.table::setorder(edges, -interaction_score, na.last = TRUE)
  if (any(nzchar(edges$condition))) {
    # Network tables are bootstrap data, so max_edges is a global ceiling.
    # Rank within condition first to retain both networks under a tight cap.
    edges[, .condition_rank__ := seq_len(.N), by = condition]
    data.table::setorder(edges, .condition_rank__, -interaction_score, na.last = TRUE)
    edges <- head(edges, as.integer(max_edges))
    edges[, .condition_rank__ := NULL]
  } else {
    edges <- head(edges, as.integer(max_edges))
  }

  endpoint_rows <- data.table::rbindlist(list(
    edges[, .(
      entity_key = source_entity_key, entity_id = source_entity_id,
      protein_id = source_protein, gene_name = source_gene, condition,
      feature_id = source_feature_id, node_feature_class = source_node_class,
      apex = source_apex, apex_mw = source_apex_mw,
      peak_qvalue = source_peak_qvalue,
      feature_status = source_feature_status,
      protein_n_called_proteoforms = source_proteoform_count
    )],
    edges[, .(
      entity_key = target_entity_key, entity_id = target_entity_id,
      protein_id = target_protein, gene_name = target_gene, condition,
      feature_id = target_feature_id, node_feature_class = target_node_class,
      apex = target_apex, apex_mw = target_apex_mw,
      peak_qvalue = target_peak_qvalue,
      feature_status = target_feature_status,
      protein_n_called_proteoforms = target_proteoform_count
    )]
  ), use.names = TRUE)
  endpoint_rows[, node_class_rank := data.table::fcase(
    node_feature_class == "proteoform_specific", 4L,
    node_feature_class == "shared_proteoform", 3L,
    node_feature_class == "single_proteoform", 2L,
    default = 1L
  )]
  nodes <- endpoint_rows[order(-node_class_rank), .(
    entity_id = entity_id[[1]],
    protein_id = protein_id[[1]],
    gene_name = gene_name[[1]],
    apex = apex[[1]],
    apex_mw = apex_mw[[1]],
    peak_qvalue = peak_qvalue[[1]],
    feature_status = feature_status[[1]],
    node_feature_class = node_feature_class[[1]],
    node_feature_classes = paste(sort(unique(node_feature_class[nzchar(node_feature_class)])), collapse = ";"),
    protein_n_called_proteoforms = {
      values <- protein_n_called_proteoforms[is.finite(protein_n_called_proteoforms)]
      if (length(values)) max(values) else NA_integer_
    },
    n_network_features = data.table::uniqueN(feature_id[nzchar(feature_id)])
  ), by = .(entity_key, condition)]
  known <- unique(entities$entity_key)
  extra <- nodes[!entity_key %in% known, .(
    entity_key,
    entity_id,
    entity_type = "network",
    protein_id,
    gene_name,
    protein_name = "",
    proteoform_id = "",
    peptide_id = "",
    predicted_mw_kda = NA_real_,
    condition
  )]
  nodes[, node_id := entity_key]
  nodes[, label := ifelse(nzchar(gene_name), gene_name, protein_id)]
  degree <- data.table::rbindlist(list(
    edges[, .(entity_key = source_entity_key, condition)],
    edges[, .(entity_key = target_entity_key, condition)]
  ))[, .(degree = .N), by = .(entity_key, condition)]
  nodes <- merge(nodes, degree, by = c("entity_key", "condition"), all.x = TRUE, sort = FALSE)
  list(edges = edges, nodes = nodes, extra_entities = extra)
}

data_viewer_add_feature_edge_counts <- function(features, edges) {
  if (!nrow(features)) return(features)
  if (!nrow(edges)) {
    features[, `:=`(edge_count = 0L, max_interaction_score = NA_real_)]
    return(features)
  }
  counts <- data.table::rbindlist(list(
    edges[nzchar(source_feature_id), .(feature_entity_id = source_feature_id, interaction_score)],
    edges[nzchar(target_feature_id), .(feature_entity_id = target_feature_id, interaction_score)]
  ))[, .(edge_count = .N, max_interaction_score = suppressWarnings(max(interaction_score, na.rm = TRUE))), by = feature_entity_id]
  counts[!is.finite(max_interaction_score), max_interaction_score := NA_real_]
  result <- merge(features, counts, by = "feature_entity_id", all.x = TRUE, sort = FALSE)
  result[is.na(edge_count), edge_count := 0L]
  result
}

data_viewer_prepare_complexes <- function(cfg, key) {
  viewer_cfg <- data_viewer_config(cfg)
  input_cfg <- viewer_cfg$input %||% list()
  path <- data_viewer_resolve_path(input_cfg[[key]] %||% NULL, cfg, must_exist = TRUE)
  if (is.null(path) && isTRUE(viewer_cfg$auto_sidecars %||% TRUE) && identical(key, "candidate_complexes_tsv")) {
    directory <- data_viewer_resolve_path(viewer_cfg$interaction_scoring_dir %||% cfg$interaction_scoring$output_dir %||% NULL, cfg)
    candidate <- if (is.null(directory)) NULL else file.path(directory, "interaction_candidate_complexes.tsv")
    if (!is.null(candidate) && file.exists(candidate)) path <- candidate
  }
  if (is.null(path) && isTRUE(viewer_cfg$auto_sidecars %||% TRUE) && identical(key, "expected_complexes_tsv")) {
    configured <- cfg$interaction_scoring$candidate_complex_grouping$biological_qc$known_complex_overlap$reference_file %||% NULL
    path <- data_viewer_resolve_path(configured, cfg, must_exist = TRUE)
  }
  if (is.null(path)) return(data.table::data.table())
  dt <- data.table::fread(path)
  if (!nrow(dt)) return(dt)
  id_col <- data_viewer_first_column(dt, c("complex_id", "id"))
  name_col <- data_viewer_first_column(dt, c("complex_name", "known_complex_best_name", "name"))
  member_col <- data_viewer_first_column(dt, c("members", "proteins", "entities", "member_signature"))
  member_id_col <- data_viewer_first_column(dt, c("protein_id", "synechocystis_gene_match_uniprot", "source_uniprot", "member_token"))
  if (identical(key, "expected_complexes_tsv") && !is.null(member_id_col) && !is.null(id_col)) {
    by_columns <- unique(c(id_col, name_col))
    result <- dt[, .(members = paste(unique(data_viewer_character(get(member_id_col))[nzchar(data_viewer_character(get(member_id_col)))]), collapse = ";")), by = by_columns]
    if (id_col != "complex_id") data.table::setnames(result, id_col, "complex_id")
    if (!is.null(name_col) && name_col != "complex_name") data.table::setnames(result, name_col, "complex_name")
    if (!"complex_name" %in% names(result)) result[, complex_name := complex_id]
    result[, `:=`(complex_type = "expected", source = basename(path), completeness = NA_real_, score = NA_real_)]
    return(result)
  }
  result <- data.table::data.table(
    complex_id = if (is.null(id_col)) as.character(seq_len(nrow(dt))) else data_viewer_character(dt[[id_col]]),
    complex_name = if (is.null(name_col)) "" else data_viewer_character(dt[[name_col]]),
    complex_type = if (identical(key, "expected_complexes_tsv")) "expected" else "candidate",
    condition = {
      condition_col <- data_viewer_first_column(dt, c("condition", "Condition", "group"))
      if (is.null(condition_col)) "" else data_viewer_character(dt[[condition_col]])
    },
    members = if (is.null(member_col)) "" else data_viewer_character(dt[[member_col]]),
    completeness = suppressWarnings(as.numeric(if ("completeness" %in% names(dt)) dt$completeness else if ("known_complex_best_jaccard" %in% names(dt)) dt$known_complex_best_jaccard else NA_real_)),
    score = suppressWarnings(as.numeric(if ("score" %in% names(dt)) dt$score else if ("max_interaction_score" %in% names(dt)) dt$max_interaction_score else NA_real_)),
    source = basename(path)
  )
  result[!nzchar(complex_name), complex_name := complex_id]
  result
}

data_viewer_profile_proteoform_counts <- function(entities, fractions) {
  protein_ids <- unique(entities$protein_id[nzchar(entities$protein_id)])

  counts <- data.table::data.table(
    protein_id = protein_ids,
    n_proteoforms = rep(0L, length(protein_ids)),
    called_proteoform_count = rep(0L, length(protein_ids)),
    called_proteoform_counts = rep("", length(protein_ids))
  )

  if (!nrow(counts)) return(counts)

  splits <- entities[
    entity_type == "proteoform" & nzchar(protein_id) & nzchar(proteoform_id) &
      proteoform_id != protein_id & !grepl("_0$", proteoform_id)
  ]

  has_values <- "values" %in% names(splits)

  available <- if (has_values) {
    vapply(
      splits$values,
      function(values) any(is.finite(values)),
      logical(1)
    )
  } else {
    rep(TRUE, nrow(splits))
  }

  observed <- splits[
    available,
    .(n_proteoforms = data.table::uniqueN(proteoform_id)),
    by = protein_id
  ]

  counts[observed, on = "protein_id", n_proteoforms := i.n_proteoforms]

  counts[, called_proteoform_count := n_proteoforms]

  # Older metadata-only callers cannot establish availability in each lane.
  # The normal exporter supplies the same values and fraction order as the plot.
  if (!has_values || !nrow(fractions)) return(counts)

  conditions <- if ("condition" %in% names(fractions)) {
    data_viewer_character(fractions$condition)
  } else {
    rep("", nrow(fractions))
  }

  missing_condition <- !nzchar(conditions)

  if ("sample" %in% names(fractions)) {
    conditions[missing_condition] <- data_viewer_character(fractions$sample)[missing_condition]
  }

  if (any(!nzchar(conditions)) || any(lengths(splits$values) != nrow(fractions))) {
    return(counts)
  }

  condition_counts <- lapply(
    sort(unique(conditions)),
    function(condition_name) {
      indices <- which(conditions == condition_name)

      available <- vapply(
        splits$values,
        function(values) any(is.finite(values[indices])),
        logical(1)
      )

      observed <- splits[
        available,
        .(n_called_proteoforms = data.table::uniqueN(proteoform_id)),
        by = protein_id
      ]

      complete <- merge(
        counts[, .(protein_id)],
        observed,
        by = "protein_id",
        all.x = TRUE,
        sort = FALSE
      )

      complete[is.na(n_called_proteoforms), n_called_proteoforms := 0L]

      complete[, condition := condition_name]

      complete
    }
  )

  condition_counts <- data.table::rbindlist(condition_counts)

  summaries <- condition_counts[, .(
    called_proteoform_count = max(n_called_proteoforms),
    called_proteoform_counts = paste(condition, n_called_proteoforms, sep = ":", collapse = ";")
  ), by = protein_id]

  counts[summaries, on = "protein_id", `:=`(
    called_proteoform_count = i.called_proteoform_count,
    called_proteoform_counts = i.called_proteoform_counts
  )]

  counts
}

data_viewer_protein_index <- function(
  entities,
  ptm_sites,
  peptides = data.table::data.table(),
  condition_calls = data.table::data.table(),
  called_features = data.table::data.table(),
  fractions = data.table::data.table()
) {
  proteins <- entities[nzchar(protein_id), .(
    gene_name = {
      values <- gene_name[nzchar(gene_name)]
      if (length(values)) values[[1]] else ""
    },
    protein_name = {
      values <- protein_name[nzchar(protein_name)]
      if (length(values)) values[[1]] else ""
    },
    predicted_mw_kda = {
      values <- predicted_mw_kda[is.finite(predicted_mw_kda)]
      if (length(values)) values[[1]] else NA_real_
    },
    n_entities = .N,
    n_peptides = data.table::uniqueN(peptide_id[nzchar(peptide_id)])
  ), by = protein_id]
  identified <- if (nrow(ptm_sites) && "source" %in% names(ptm_sites)) {
    ptm_sites[data_viewer_character(get("source")) == "identified"]
  } else data.table::data.table()
  ptm_proteins <- unique(identified$protein_id)
  phospho_proteins <- if (nrow(identified)) {
    text_columns <- intersect(c("ptm_class", "site_label", "modified_sequence"), names(identified))
    phospho_text <- do.call(paste, identified[, ..text_columns])
    unique(identified[grepl("phosph", phospho_text, ignore.case = TRUE), protein_id])
  } else character()
  proteins[, has_identified_ptm := protein_id %in% ptm_proteins]
  proteins[, has_identified_phosphosite := protein_id %in% phospho_proteins]
  if (nrow(peptides) && 'protein_id' %in% names(peptides)) {
    peptide_annotation <- peptides[nzchar(data_viewer_character(protein_id)), .(
      peptide_gene_name = {
        values <- data_viewer_character(if ('gene_name' %in% names(peptides)) gene_name else '')
        values <- values[nzchar(values)]
        if (length(values)) values[[1]] else ''
      },
      peptide_protein_name = {
        values <- data_viewer_character(if ('protein_name' %in% names(peptides)) protein_name else '')
        values <- values[nzchar(values)]
        if (length(values)) values[[1]] else ''
      }
    ), by = protein_id]
    proteins <- merge(proteins, peptide_annotation, by = 'protein_id', all.x = TRUE, sort = FALSE)
    proteins[
      !nzchar(gene_name) & nzchar(data_viewer_character(peptide_gene_name)),
      gene_name := data_viewer_character(peptide_gene_name)
    ]
    proteins[
      !nzchar(protein_name) & nzchar(data_viewer_character(peptide_protein_name)),
      protein_name := data_viewer_character(peptide_protein_name)
    ]
    proteins[, c('peptide_gene_name', 'peptide_protein_name') := NULL]
  }
  # Discovery peptide groups can survive a later collapse to the parent protein.
  # Their memberships remain available in the map without increasing final counts.
  semi_counts <- if (nrow(peptides) && all(c("protein_id", "peptide_id", "is_semi_specific") %in% names(peptides))) {
    peptides[data_viewer_truthy(is_semi_specific), .(
      n_semi_specific_peptides = data.table::uniqueN(peptide_id)
    ), by = protein_id]
  } else data.table::data.table(protein_id = character(), n_semi_specific_peptides = integer())
  proteins <- merge(proteins, semi_counts, by = "protein_id", all.x = TRUE, sort = FALSE)
  proteins[is.na(n_semi_specific_peptides), n_semi_specific_peptides := 0L]
  profile_counts <- data_viewer_profile_proteoform_counts(
    entities,
    fractions
  )

  proteins <- merge(
    proteins,
    profile_counts,
    by = "protein_id",
    all.x = TRUE,
    sort = FALSE
  )

  data.table::setcolorder(
    proteins,
    neworder = "n_proteoforms",
    after = "n_entities"
  )

  data.table::setorder(proteins, gene_name, protein_id)
  proteins
}

data_viewer_copy_tree <- function(source, destination) {
  ensure_dir_path(destination)
  entries <- list.files(source, recursive = TRUE, full.names = TRUE, all.files = TRUE, no.. = TRUE, include.dirs = TRUE)
  entries <- entries[!grepl(":Zone\\.Identifier$", entries)]
  for (entry in entries) {
    relative <- substring(normalizePath(entry, winslash = "/", mustWork = TRUE), nchar(normalizePath(source, winslash = "/", mustWork = TRUE)) + 2L)
    target <- file.path(destination, relative)
    if (dir.exists(entry)) ensure_dir_path(target) else {
      ensure_dir_path(dirname(target))
      if (!file.copy(entry, target, overwrite = TRUE, copy.mode = TRUE)) stop("Failed to copy viewer asset: ", entry)
    }
  }
}

data_viewer_promote_bundle <- function(staging_dir, output_dir) {
  backup <- NULL
  if (file.exists(output_dir)) {
    backup <- paste0(output_dir, ".previous-", Sys.getpid())
    if (file.exists(backup)) unlink(backup, recursive = TRUE, force = TRUE)
    if (!file.rename(output_dir, backup)) stop("Could not move the existing static viewer bundle aside.")
  }
  if (!file.rename(staging_dir, output_dir)) {
    if (!is.null(backup) && file.exists(backup)) file.rename(backup, output_dir)
    stop("Could not atomically promote the validated static viewer bundle.")
  }
  if (!is.null(backup) && file.exists(backup)) unlink(backup, recursive = TRUE, force = TRUE)
  normalizePath(output_dir, winslash = "/", mustWork = TRUE)
}

data_viewer_html_escape <- function(value) {
  value <- gsub("&", "&amp;", as.character(value), fixed = TRUE)
  value <- gsub("<", "&lt;", value, fixed = TRUE)
  value <- gsub(">", "&gt;", value, fixed = TRUE)
  value <- gsub('"', "&quot;", value, fixed = TRUE)
  value
}

data_viewer_landing_html <- function(project, capabilities, minimal_enabled, quant_enabled, extended_enabled, protein_only = FALSE) {
  capability_text <- paste(names(capabilities)[unlist(capabilities)], collapse = ", ")
  title <- data_viewer_html_escape(project$title)
  species <- data_viewer_html_escape(project$species %||% "")
  condition <- data_viewer_html_escape(project$condition %||% "")
  links <- c(
    if (minimal_enabled) paste0('<a class="viewer-card" href="minimal_viewer/index.html"><strong>', if (protein_only) "Publication viewer" else "Minimal viewer", '</strong><span>', if (protein_only) "Protein abundance profiles, migration peaks, and empirical networks" else "Protein and proteoform profiles, networks, and sequence-aware peptide/PTM map", '</span></a>'),
    if (quant_enabled) '<a class="viewer-card" href="quant_viewer/index.html"><strong>Quant-focus viewer</strong><span>Condition contrasts, within-condition profiles, networks, and peptide/PTM map</span></a>',
    if (extended_enabled) '<a class="viewer-card" href="extended_viewer/index.html"><strong>Extended viewer</strong><span>Called features, diagnostics, feature inspection, PTMs, and complexes</span></a>'
  )
  paste0(
    '<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
    '<title>', title, '</title><style>body{font:16px/1.5 system-ui,sans-serif;max-width:900px;margin:3rem auto;padding:0 1rem;color:CanvasText;background:Canvas}',
    'h1{font-size:1.6rem}.viewers{display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:1rem}.viewer-card{display:grid;gap:.35rem;border:1px solid color-mix(in srgb,CanvasText 20%,Canvas);border-radius:10px;padding:1.2rem;color:inherit;text-decoration:none}.viewer-card:hover{border-color:#087f5b}.meta{color:color-mix(in srgb,CanvasText 65%,Canvas)}</style></head><body>',
    '<h1>', title, '</h1><p class="meta">', species, if (nzchar(condition)) paste0(" · ", condition) else "", ' · complexome-viewer-v1</p>',
    '<div class="viewers">', paste(links, collapse = ""), '</div><p class="meta">Enabled capabilities: ', capability_text,
    '</p><p>This bundle must be served over HTTP(S); direct file opening is not supported.</p></body></html>'
  )
}

data_viewer_manifest_presentation <- function(analysis_focus, capabilities, profile_x_axis = NULL, entity_level = NULL) {
  analysis_focus <- analysis_focus %||% list()
  focus_candidates <- tolower(data_viewer_character(c(
    analysis_focus$focus %||% character(),
    analysis_focus$final_focus %||% character()
  )))
  focus_candidates <- focus_candidates[focus_candidates %in% c("calibration", "network", "quantitative")]
  dataset_mode <- if (length(focus_candidates)) {
    focus_candidates[[1]]
  } else if (isTRUE(capabilities$differential_results)) {
    "quantitative"
  } else {
    "network"
  }

  if (identical(dataset_mode, "quantitative") && !isTRUE(capabilities$differential_results)) {
    stop("Quantitative viewer presentation requires the differential_results capability.")
  }
  if (identical(dataset_mode, "network") && !isTRUE(capabilities$network)) {
    stop("Network viewer presentation requires the network capability.")
  }

  presentation <- list(
    dataset_mode = dataset_mode,
    default_view = dataset_mode,
    application_entrypoint = if (identical(dataset_mode, "quantitative")) "quant_viewer" else "minimal_viewer"
  )
  if (!is.null(profile_x_axis)) presentation$profile_x_axis <- profile_x_axis
  if (!is.null(entity_level)) {
    if (!identical(entity_level, "protein")) stop("data_viewer.entity_level only supports the explicit protein-only mode.")
    presentation$entity_level <- entity_level
  }
  presentation
}

data_viewer_validate_manifest_presentation <- function(manifest) {
  presentation <- manifest$presentation
  if (is.null(presentation) || !is.list(presentation)) {
    stop("Viewer manifest presentation declaration is required.")
  }
  dataset_mode <- data_viewer_character(presentation$dataset_mode)
  default_view <- data_viewer_character(presentation$default_view)
  application_entrypoint <- data_viewer_character(presentation$application_entrypoint)
  if (length(dataset_mode) != 1L || !dataset_mode %in% c("calibration", "network", "quantitative")) {
    stop("Viewer manifest presentation.dataset_mode must be calibration, network, or quantitative.")
  }
  if (length(default_view) != 1L || !identical(default_view, dataset_mode)) {
    stop("Viewer manifest presentation.default_view is inconsistent with dataset_mode.")
  }
  expected_entrypoint <- if (identical(default_view, "quantitative")) "quant_viewer" else "minimal_viewer"
  if (length(application_entrypoint) != 1L || !identical(application_entrypoint, expected_entrypoint)) {
    stop("Viewer manifest presentation.application_entrypoint is inconsistent with default_view.")
  }
  if (identical(dataset_mode, "quantitative") && !isTRUE(manifest$capabilities$differential_results)) {
    stop("Quantitative viewer presentation requires the differential_results capability.")
  }
  if (identical(dataset_mode, "network") && !isTRUE(manifest$capabilities$network)) {
    stop("Network viewer presentation requires the network capability.")
  }
  if (isTRUE(manifest$analysis_focus$require_peptide_map) && !isTRUE(manifest$capabilities$peptide_map)) {
    stop("Multi-condition network viewer presentation requires the peptide_map capability.")
  }
  axis_errors <- data_viewer_profile_x_axis_errors(presentation$profile_x_axis, required = FALSE)
  if (length(axis_errors)) stop(paste(axis_errors, collapse = "\n"), call. = FALSE)
  invisible(TRUE)
}

validate_data_viewer_tables <- function(tables, manifest) {
  entities <- tables$entities
  if (identical(manifest$presentation$entity_level, "protein") && any(entities$entity_type == "proteoform")) {
    stop("Protein-only viewer bundles cannot contain proteoform entities.")
  }
  if (!nrow(entities)) stop("Viewer contract requires at least one entity.")
  if (any(!nzchar(entities$entity_key)) || anyDuplicated(entities$entity_key)) stop("Viewer entity_key values must be non-empty and globally unique.")
  if (any(!nzchar(tables$fractions$profile_column)) || anyDuplicated(tables$fractions$profile_column)) stop("Viewer fractions require unique profile_column values.")
  fraction_order_valid <- tables$fractions[, identical(as.integer(fraction_order), seq_len(.N)), by = sample]$V1
  if (any(!fraction_order_valid)) stop("Viewer fraction_order must be contiguous within each sample.")
  calibrated_mw <- suppressWarnings(as.numeric(tables$fractions$calibrated_mw))
  if (any(is.finite(calibrated_mw) & calibrated_mw <= 0)) stop("Viewer calibrated_mw values must be positive when present.")
  mw_completeness <- data.table::data.table(
    sample = tables$fractions$sample,
    calibrated = is.finite(calibrated_mw)
  )[, .(calibrated = sum(calibrated), fractions = .N), by = sample]
  partial_mw <- mw_completeness[calibrated > 0L & calibrated < fractions]
  if (nrow(partial_mw)) {
    stop("Viewer calibrated_mw must be complete or entirely unavailable within each sample: ", partial_mw$sample[[1L]])
  }
  expected_values <- nrow(tables$fractions)
  if (nrow(tables$profile_browser) && any(lengths(tables$profile_browser$values) != expected_values)) stop("Every profile must contain one value per exported fraction.")
  required_profile_columns <- c("entity_key", "profile_column", "value_type", "value")
  if (length(setdiff(required_profile_columns, names(tables$profiles)))) {
    stop("Canonical profiles require entity_key, profile_column, value_type, and value.")
  }
  expected_profile_rows <- nrow(tables$profile_browser) * expected_values
  if (nrow(tables$profiles) != expected_profile_rows) {
    stop("Canonical profiles must contain one row per entity and exported fraction.")
  }
  missing_profile_entities <- setdiff(unique(tables$profiles$entity_key), entities$entity_key)
  if (length(missing_profile_entities)) stop("Canonical profiles reference missing entity keys.")
  missing_profile_fractions <- setdiff(unique(tables$profiles$profile_column), tables$fractions$profile_column)
  if (length(missing_profile_fractions)) stop("Canonical profiles reference missing fractions.")
  if (any(!nzchar(data_viewer_character(tables$profiles$value_type)))) {
    stop("Canonical profile value_type values must be non-empty.")
  }
  if (data.table::uniqueN(tables$profiles, by = c("entity_key", "profile_column", "value_type")) != nrow(tables$profiles)) {
    stop("Canonical profile entity/fraction/value_type keys must be unique.")
  }
  if (nrow(tables$peptides)) {
    invalid <- tables$peptides[!is.na(start) & !is.na(end) & (start < 1L | end < start | (!is.na(protein_length) & end > protein_length))]
    if (nrow(invalid)) stop("Peptide coordinates fall outside the reference protein.")
  }
  if (nrow(tables$ptm_sites)) {
    if (any(is.na(tables$ptm_sites$site_position) | tables$ptm_sites$site_position < 1L)) stop("PTM positions must be positive integers.")
    finite_lengths <- tables$peptides[is.finite(suppressWarnings(as.numeric(protein_length)))]
    lengths <- if (nrow(finite_lengths)) {
      finite_lengths[, .(protein_length = max(as.numeric(protein_length))), by = protein_id]
    } else {
      data.table::data.table(protein_id = character(), protein_length = numeric())
    }
    checked <- merge(tables$ptm_sites, lengths, by = "protein_id", all.x = TRUE)
    if (nrow(checked[!is.na(protein_length) & site_position > protein_length])) stop("PTM positions fall outside the reference protein.")
  }
  if (nrow(tables$called_features) && "feature_entity_id" %in% names(tables$called_features) &&
      anyDuplicated(data_viewer_character(tables$called_features$feature_entity_id))) {
    stop("Called feature IDs must be globally unique.")
  }
  if (nrow(tables$interaction_edges)) {
    endpoints <- unique(c(tables$interaction_edges$source_entity_key, tables$interaction_edges$target_entity_key))
    missing <- setdiff(endpoints, entities$entity_key)
    if (length(missing)) stop("Interaction edges reference missing entity keys: ", paste(head(missing, 5), collapse = ", "))
    if (nrow(tables$called_features) && "feature_entity_id" %in% names(tables$called_features)) {
      feature_refs <- unique(c(tables$interaction_edges$source_feature_id, tables$interaction_edges$target_feature_id))
      feature_refs <- feature_refs[nzchar(data_viewer_character(feature_refs))]
      missing_features <- setdiff(feature_refs, data_viewer_character(tables$called_features$feature_entity_id))
      if (length(missing_features)) stop("Interaction edges reference missing feature IDs: ", paste(head(missing_features, 5), collapse = ", "))
    }
  }
  if (!identical(manifest$schema_version, data_viewer_contract_version)) stop("Viewer manifest schema_version is invalid.")
  data_viewer_validate_manifest_presentation(manifest)
  invisible(TRUE)
}

validate_data_viewer_bundle <- function(output_dir) {
  manifest_path <- file.path(output_dir, "viewer_manifest.json")
  if (!file.exists(manifest_path)) stop("Viewer manifest is missing: ", manifest_path)
  manifest <- jsonlite::read_json(manifest_path, simplifyVector = TRUE)
  if (!identical(manifest$schema_version, data_viewer_contract_version)) stop("Unsupported viewer manifest version.")
  if (!nzchar(data_viewer_character(manifest$project$id)) ||
      !nzchar(data_viewer_character(manifest$project$title))) {
    stop("Viewer manifest project.id and project.title are required.")
  }
  if (!identical(manifest$sharding$algorithm, "utf8-sum-v1") ||
      !is.finite(manifest$sharding$bucket_count) ||
      manifest$sharding$bucket_count < 1L ||
      !is.finite(manifest$sharding$max_uncompressed_bytes) ||
      manifest$sharding$max_uncompressed_bytes < 1L) {
    stop("Viewer manifest sharding declaration is invalid.")
  }
  required <- c("metadata", "fractions", "protein_index", "profile_shards")
  if (length(setdiff(required, names(manifest$files)))) stop("Viewer manifest is missing required file declarations.")
  missing_capability <- setdiff("profiles", names(manifest$capabilities))
  if (length(missing_capability) || !is.logical(manifest$capabilities$profiles)) {
    stop("Viewer manifest capability declarations are invalid.")
  }
  data_viewer_validate_manifest_presentation(manifest)
  counts <- unlist(manifest$counts, use.names = TRUE)
  if (length(counts) && (any(!is.finite(counts)) || any(counts < 0))) {
    stop("Viewer manifest row counts must be finite non-negative values.")
  }

  max_bytes <- as.numeric(manifest$sharding$max_uncompressed_bytes)
  for (name in names(manifest$files)) {
    descriptor <- manifest$files[[name]]
    if (is.null(descriptor)) next
    if (is.character(descriptor)) {
      path <- file.path(output_dir, descriptor)
      if (!file.exists(path)) stop("Viewer file is missing: ", path)
      next
    }
    if (is.null(descriptor$path_template)) next
    buckets <- as.integer(unlist(descriptor$present_buckets %||% integer(), use.names = FALSE))
    part_counts <- unlist(descriptor$part_counts %||% list(), use.names = TRUE)
    bucket_width <- as.integer(descriptor$bucket_width %||% nchar(as.character(manifest$sharding$bucket_count - 1L)))
    part_width <- as.integer(descriptor$part_width %||% 3L)
    for (bucket in buckets) {
      bucket_token <- sprintf(paste0("%0", bucket_width, "d"), bucket)
      named_part <- part_counts[as.character(bucket)]
      part_count <- if (length(named_part) && is.finite(named_part[[1]])) as.integer(named_part[[1]]) else 0L
      if (part_count > 0L) {
        if (is.null(descriptor$part_path_template)) stop("Multipart shard is missing part_path_template: ", name)
        relative_paths <- vapply(seq_len(part_count), function(part) {
          path <- gsub("{bucket}", bucket_token, descriptor$part_path_template, fixed = TRUE)
          gsub("{part}", sprintf(paste0("%0", part_width, "d"), part), path, fixed = TRUE)
        }, character(1))
      } else {
        relative_paths <- gsub("{bucket}", bucket_token, descriptor$path_template, fixed = TRUE)
      }
      paths <- file.path(output_dir, relative_paths)
      missing <- paths[!file.exists(paths)]
      if (length(missing)) stop("Viewer shard is missing: ", missing[[1]])
      sizes <- file.info(paths)$size
      if (any(!is.finite(sizes)) || any(sizes > max_bytes)) {
        stop("Viewer shard exceeds the configured byte ceiling: ", paths[[which.max(sizes)]])
      }
    }
  }

  canonical_paths <- unlist(manifest$canonical_tables %||% list(), use.names = FALSE)
  missing_canonical <- file.path(output_dir, canonical_paths)
  missing_canonical <- missing_canonical[!file.exists(missing_canonical)]
  if (length(missing_canonical)) stop("Canonical viewer table is missing: ", missing_canonical[[1]])

  checksums <- unlist(manifest$checksums %||% list(), use.names = TRUE)
  if (length(checksums)) {
    if (!requireNamespace("digest", quietly = TRUE)) {
      stop("Package `digest` is required to validate viewer bundle checksums.")
    }
    if (is.null(names(checksums)) || any(!nzchar(names(checksums))) || anyDuplicated(names(checksums))) {
      stop("Viewer manifest checksum paths must be non-empty and unique.")
    }
    valid_checksum <- grepl("^sha256:[0-9a-f]{64}$", checksums)
    if (any(!valid_checksum)) stop("Viewer manifest checksums must use sha256:<64 lowercase hex digits>.")
    checksum_paths <- file.path(output_dir, names(checksums))
    missing_checksum_paths <- checksum_paths[!file.exists(checksum_paths)]
    if (length(missing_checksum_paths)) stop("Checksummed viewer file is missing: ", missing_checksum_paths[[1]])
    actual <- vapply(checksum_paths, function(path) {
      paste0("sha256:", data_viewer_file_digest(file = path, algo = "sha256", serialize = FALSE))
    }, character(1))
    mismatch <- which(unname(checksums) != unname(actual))
    if (length(mismatch)) stop("Viewer file checksum does not match: ", names(checksums)[mismatch[[1]]])
  }
  invisible(manifest)
}

write_standardized_data_viewer <- function(cfg, profile_tsv = NULL, metadata_json = NULL, targets = c("minimal", "quant", "extended")) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Package `jsonlite` is required for the static viewer exporter.")
  viewer_cfg <- data_viewer_config(cfg)
  input_cfg <- viewer_cfg$input %||% list()
  configured_profiles <- input_cfg$profile_sources
  if (is.null(configured_profiles) || !length(configured_profiles)) configured_profiles <- input_cfg$profile_tsvs
  if (is.null(configured_profiles) || !length(configured_profiles)) configured_profiles <- input_cfg$profile_tsv
  profile_tsv <- profile_tsv %||% configured_profiles %||% NULL
  if (is.null(profile_tsv) && exists("resolve_minimal_viewer_source", mode = "function")) {
    resolved <- resolve_minimal_viewer_source(cfg)
    if (!is.null(resolved)) {
      profile_tsv <- resolved$profile_tsv
      metadata_json <- metadata_json %||% resolved$metadata_json
    }
  }
  profile_sources <- data_viewer_profile_source_specs(profile_tsv, cfg)
  profile_tsv <- vapply(profile_sources, `[[`, character(1), "path")
  if (!length(profile_sources)) stop("Could not resolve the wide profile TSV for the data_viewer stage.")
  metadata_json <- metadata_json %||% data_viewer_resolve_path(input_cfg$metadata_json %||% NULL, cfg, must_exist = TRUE)

  profile_pattern <- input_cfg$profile_column_pattern %||% viewer_cfg$profile_column_pattern %||% "^[^|]+\\|[1-9][0-9]*$"
  source_profile_mw <- data_viewer_source_profile_mw(profile_sources, profile_pattern)
  source_metadata_jsons <- vapply(
    profile_sources[vapply(profile_sources, function(spec) !is.null(spec$metadata_json), logical(1))],
    `[[`,
    character(1),
    "metadata_json"
  )
  metadata_source <- if (!is.null(metadata_json) && file.exists(metadata_json)) {
    jsonlite::read_json(metadata_json, simplifyVector = FALSE)
  } else {
    list()
  }
  raw_profiles <- data_viewer_read_profile_sources(
    profile_tsv,
    profile_pattern = profile_pattern,
    id_column = input_cfg$id_column %||% NULL
  )
  if (!identical(viewer_cfg$auto_sidecars, FALSE) &&
      exists('resolve_minimal_viewer_annotation_source', mode = 'function') &&
      exists('minimal_viewer_enrich_profile_annotation', mode = 'function')) {
    annotation_source <- resolve_minimal_viewer_annotation_source(cfg)
    if (!is.null(annotation_source)) {
      annotation_id_col <- input_cfg$id_column
      if (is.null(annotation_id_col)) {
        annotation_id_col <- data_viewer_first_column(
          raw_profiles,
          c('entity_id', 'Viewer_ID', 'profile_id', 'proteoform_id', 'peptide_id', 'protein_id', 'Accession', 'Uniprot_ID')
        )
      }
      raw_profiles <- minimal_viewer_enrich_profile_annotation(
        raw_profiles,
        annotation_source,
        id_col = annotation_id_col
      )
    }
  }
  fasta_annotation <- data_viewer_fasta_annotation(cfg)
  normalized <- data_viewer_normalize_profiles(
    raw_profiles,
    cfg,
    profile_pattern,
    input_cfg$id_column %||% NULL,
    fasta_annotation = fasta_annotation
  )
  fractions <- data_viewer_fractions(
    normalized$profile_columns,
    cfg,
    metadata = metadata_source,
    profile_mw = source_profile_mw
  )
  entity_columns <- intersect(
    c(
      "entity_key", "entity_id", "entity_type", "protein_id", "gene_name", "protein_name",
      "proteoform_id", "peptide_id", "predicted_mw_kda", "condition", "proteoform_ids_by_sample"
    ),
    names(normalized$canonical)
  )

  profile_entities <- unique(
    normalized$canonical[, ..entity_columns],
    by = "entity_key"
  )

  entities <- data.table::copy(profile_entities)
  peptides <- data_viewer_prepare_peptides(
    cfg,
    normalized$canonical,
    entities,
    fasta_annotation = fasta_annotation
  )
  if (nrow(peptides)) {
    missing_peptides <- peptides[!entity_key %in% entities$entity_key, .(
      entity_key,
      entity_id = peptide_id,
      entity_type = "peptide",
      protein_id,
      gene_name = if ("gene_name" %in% names(peptides)) gene_name else "",
      protein_name = if ("protein_name" %in% names(peptides)) protein_name else "",
      proteoform_id = if ("proteoform_id" %in% names(peptides)) proteoform_id else "",
      peptide_id,
      predicted_mw_kda = NA_real_,
      condition = if ("condition" %in% names(peptides)) condition else ""
    )]
    entities <- unique(data.table::rbindlist(list(entities, missing_peptides), use.names = TRUE, fill = TRUE), by = "entity_key")
  }
  ptm_sites <- data_viewer_prepare_ptm_sites(peptides, cfg)
  point_evidence <- data_viewer_prepare_point_evidence(
    cfg = cfg,
    profiles = normalized$canonical,
    peptides = peptides,
    entities = entities,
    profile_columns = normalized$profile_columns,
    fractions = fractions
  )
  features <- data_viewer_prepare_features(cfg)
  condition_feature_calls <- data_viewer_prepare_condition_feature_calls(cfg)
  differential <- data_viewer_prepare_differential(cfg, entities, peptides, condition_feature_calls)
  network <- data_viewer_prepare_network(cfg, entities, max_edges = viewer_cfg$minimal$max_network_edges %||% viewer_cfg$max_network_edges %||% 10000L)
  entities <- unique(data.table::rbindlist(list(entities, network$extra_entities), use.names = TRUE, fill = TRUE), by = "entity_key")
  features <- data_viewer_add_feature_edge_counts(features, network$edges)
  candidate_complexes <- data_viewer_prepare_complexes(cfg, "candidate_complexes_tsv")
  expected_complexes <- data_viewer_prepare_complexes(cfg, "expected_complexes_tsv")
  proteins <- data_viewer_protein_index(
    unique(normalized$browser, by = "entity_key"),
    ptm_sites,
    peptides,
    fractions = fractions
  )
  if (identical(viewer_cfg$entity_level, "protein")) {
    proteins[, `:=`(
      n_proteoforms = 0L,
      called_proteoform_count = 0L,
      called_proteoform_counts = gsub(
        ":[0-9]+(?=;|$)",
        ":0",
        called_proteoform_counts,
        perl = TRUE
      )
    )]
  }
  final_output_dir <- data_viewer_output_dir(cfg)
  ensure_dir_path(dirname(final_output_dir))
  output_dir <- tempfile(paste0(".", basename(final_output_dir), ".staging-"), tmpdir = dirname(final_output_dir))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  bundle_promoted <- FALSE
  on.exit({
    if (!bundle_promoted && dir.exists(output_dir)) unlink(output_dir, recursive = TRUE, force = TRUE)
  }, add = TRUE)
  canonical_dir <- file.path(output_dir, "canonical")
  browser_dir <- file.path(output_dir, "browser")
  shard_root <- file.path(browser_dir, "shards")
  ensure_dir_path(canonical_dir)
  ensure_dir_path(browser_dir)
  ensure_dir_path(shard_root)

  # Write evidence before allocating the long profile table. Full datasets can
  # otherwise retain both that table and Arrow's evidence conversion buffers.
  canonical_files <- list()

  evidence_tables <- list(
    profile_point_stats = point_evidence$stats,
    fraction_peptide_evidence = point_evidence$evidence
  )

  for (name in names(evidence_tables)) {
    table <- evidence_tables[[name]]

    if (!nrow(table) || !ncol(table)) next

    filename <- paste0(
      name,
      ".parquet"
    )

    data_viewer_write_parquet(
      table,
      file.path(canonical_dir, filename)
    )

    canonical_files[[name]] <- file.path("canonical", filename)

    invisible(gc())
  }

  rm(
    evidence_tables,
    table
  )

  profile_values <- data_viewer_canonical_profiles(
    normalized$canonical,
    normalized$profile_columns,
    input_cfg$profile_value_type %||% "processed"
  )

  tables <- list(
    fractions = fractions,
    proteins = proteins,
    entities = entities,
    profiles = profile_values,
    profile_browser = normalized$browser,
    peptides = peptides,
    ptm_sites = ptm_sites,
    profile_point_stats = point_evidence$stats,
    fraction_peptide_evidence = point_evidence$evidence,
    called_features = features,
    condition_feature_calls = condition_feature_calls,
    differential_results = differential$results,
    differential_filter_index = differential$filter_index,
    interaction_edges = network$edges,
    interaction_nodes = network$nodes,
    candidate_complexes = candidate_complexes,
    expected_complexes = expected_complexes
  )
  for (name in setdiff(names(tables), c("profile_browser", "interaction_nodes", names(canonical_files)))) {
    table <- tables[[name]]
    if (!nrow(table) || !ncol(table)) next
    filename <- paste0(name, ".parquet")
    data_viewer_write_parquet(table, file.path(canonical_dir, filename))
    canonical_files[[name]] <- file.path("canonical", filename)
  }

  project <- list(
    id = as.character(cfg$project$id %||% metadata_source$PIPELINE %||% "complexome-project"),
    title = as.character(cfg$project$name %||% metadata_source$MAINTITLE %||% cfg$project$id %||% "Complexome Viewer"),
    species = as.character(cfg$project$species %||% metadata_source$SPECIES %||% ""),
    version = as.character(cfg$project$version %||% metadata_source$VERSION %||% cfg$version %||% ""),
    condition = as.character(cfg$project$condition %||% input_cfg$condition %||% "")
  )
  generated_processing_legend <- if (!identical(viewer_cfg$entity_level, "protein") && exists('minimal_viewer_processing_legend', mode = 'function')) {
    minimal_viewer_processing_legend(
      cfg = cfg,
      profile_dt = raw_profiles,
      profile_cols = normalized$profile_columns,
      id_col = normalized$id_column,
      source_level = cfg$minimal_viewer$source_level %||% 'combined',
      peptide_map_dt = peptides,
      network_edges_dt = network$edges
    )
  } else {
    character()
  }
  rm(raw_profiles)
  configured_legend <- c(
    viewer_cfg$metadata$legend %||% NULL,
    cfg$viewer$metadata$legend %||% NULL,
    metadata_source$LEGEND %||% NULL
  )
  source_comments <- viewer_cfg$metadata$comments %||%
    cfg$viewer$metadata$comments %||%
    metadata_source$COMMENTS %||%
    NULL
  processing_legend <- unique(as.character(c(
    configured_legend,
    source_comments,
    generated_processing_legend
  )))
  processing_legend <- processing_legend[!is.na(processing_legend) & nzchar(trimws(processing_legend))]
  if (!length(processing_legend)) {
    processing_legend <- c(
      paste0("Project: ", project$title, "."),
      paste0(length(unique(fractions$sample)), " samples across ", length(unique(fractions$condition)), " conditions and ", max(fractions$fraction_order), " fractions per sample.")
    )
  }
  metadata <- list(
    title = project$title,
    project = project,
    source_profile_tsv = normalizePath(profile_tsv[[1L]], winslash = "/", mustWork = TRUE),
    source_profile_tsvs = unname(lapply(profile_tsv, normalizePath, winslash = "/", mustWork = TRUE)),
    source_metadata_jsons = unname(as.list(source_metadata_jsons)),
    profile_calibration_scope = "profile_column",
    profile_column_pattern = profile_pattern,
    id_column = normalized$id_column,
    value_type = as.character(input_cfg$profile_value_type %||% input_cfg$value_type %||% "processed"),
    protein_annotation = list(
      source_fasta = data_viewer_fasta_path(cfg),
      fasta_records = nrow(fasta_annotation),
      fasta_records_with_description = sum(nzchar(data_viewer_character(fasta_annotation$protein_name))),
      exported_proteins = nrow(proteins),
      exported_proteins_with_description = sum(nzchar(data_viewer_character(proteins$protein_name)))
    ),
    comments = as.character(source_comments %||% "Static standardized complexome viewer bundle."),
    legend = as.character(configured_legend),
    processing_legend = as.character(processing_legend)
  )
  metadata_path <- file.path(browser_dir, "metadata.json")
  jsonlite::write_json(metadata, metadata_path, pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null")
  fractions_path <- file.path(browser_dir, "fractions.json")
  protein_index_path <- file.path(browser_dir, "protein-index.json")
  network_nodes_path <- file.path(browser_dir, "network-nodes.json")
  network_edges_path <- file.path(browser_dir, "network-edges.json")
  data_viewer_write_columnar_json(fractions, fractions_path)
  data_viewer_write_columnar_json(proteins, protein_index_path)
  data_viewer_write_columnar_json(network$nodes, network_nodes_path)
  data_viewer_write_columnar_json(network$edges, network_edges_path)
  feature_index_columns <- intersect(c(
    "feature_entity_id", "feature_row_id", "protein_id", "gene_name", "entity_gene_name",
    "condition", "condition_node_id", "feature_entity_id_raw",
    "entity_id", "entity_profile_id", "proteoform_ids", "feature_resolution_class",
    "feature_detection_class", "feature_rescue_status", "strict_filter_fail_reason",
    "apex", "apex_mw", "left_pp", "right_pp", "qvalue", "coelution_score",
    "edge_count", "max_interaction_score", "is_proteoform_specific_feature",
    "is_shared_proteoform_feature"
  ), names(features))
  feature_index <- if (length(feature_index_columns)) features[, ..feature_index_columns] else data.table::data.table()
  if (nrow(feature_index)) data_viewer_write_columnar_json(feature_index, file.path(browser_dir, "called-feature-index.json"))
  if (nrow(differential$filter_index)) {
    data_viewer_write_columnar_json(
      differential$filter_index,
      file.path(browser_dir, "differential-filter-index.json")
    )
  }
  if (nrow(candidate_complexes)) data_viewer_write_columnar_json(candidate_complexes, file.path(browser_dir, "candidate-complexes.json"))
  if (nrow(expected_complexes)) data_viewer_write_columnar_json(expected_complexes, file.path(browser_dir, "expected-complexes.json"))

  bucket_count <- as.integer(viewer_cfg$shard_count %||% 256L)
  if (!is.finite(bucket_count) || bucket_count < 1L) stop("data_viewer.shard_count must be a positive integer.")
  max_bytes <- as.numeric(viewer_cfg$max_shard_uncompressed_bytes %||% 10000000)
  shard_specs <- list(
    profile_shards = list(table = normalized$browser[entity_type != "peptide"], key = "protein_id", folder = "profiles", prefix = "profiles"),
    peptide_profile_shards = list(table = normalized$browser[entity_type == "peptide"], key = "protein_id", folder = "peptide-profiles", prefix = "peptide-profiles"),
    peptide_shards = list(table = peptides, key = "protein_id", folder = "peptides", prefix = "peptides"),
    ptm_shards = list(table = ptm_sites, key = "protein_id", folder = "ptms", prefix = "ptms"),
    feature_shards = list(table = features, key = "protein_id", folder = "features", prefix = "features"),
    condition_feature_shards = list(
      table = condition_feature_calls,
      key = "protein_id",
      folder = "condition-features",
      prefix = "condition-features"
    ),
    differential_result_shards = list(
      table = differential$results,
      key = "protein_id",
      folder = "differential-results",
      prefix = "differential-results"
    ),
    point_stat_shards = list(table = point_evidence$stats, key = "entity_key", folder = "point-stats", prefix = "point-stats"),
    evidence_shards = list(table = point_evidence$evidence, key = "entity_key", folder = "evidence", prefix = "evidence")
  )
  shard_files <- list()
  for (name in names(shard_specs)) {
    spec <- shard_specs[[name]]
    folder <- file.path(shard_root, spec$folder)
    result <- data_viewer_write_shards(spec$table, spec$key, folder, spec$prefix, bucket_count, max_bytes)
    descriptor <- list(
      path_template = file.path("browser", "shards", spec$folder, paste0(spec$prefix, "-{bucket}.json")),
      part_path_template = file.path("browser", "shards", spec$folder, paste0(spec$prefix, "-{bucket}-part-{part}.json")),
      key = spec$key,
      present_buckets = unname(as.list(result$present_buckets)),
      bucket_width = result$bucket_width,
      part_width = result$part_width
    )
    if (length(result$part_counts)) descriptor$part_counts <- as.list(result$part_counts)
    shard_files[[name]] <- descriptor
  }

  capabilities <- list(
    profiles = nrow(normalized$browser) > 0,
    multi_condition_profiles = data.table::uniqueN(fractions$condition[nzchar(fractions$condition)]) >= 2L,
    peptide_profiles = nrow(normalized$browser[entity_type == "peptide"]) > 0,
    fraction_evidence = nrow(point_evidence$stats) > 0 || nrow(point_evidence$evidence) > 0,
    peptide_map = nrow(peptides) > 0,
    ptm_sites = nrow(ptm_sites) > 0,
    network = nrow(network$edges) > 0,
    called_features = nrow(features) > 0,
    condition_feature_calls = nrow(condition_feature_calls) > 0,
    differential_results = nrow(differential$results) > 0,
    feature_inspection = nrow(features) > 0,
    candidate_complexes = nrow(candidate_complexes) > 0,
    expected_complexes = nrow(expected_complexes) > 0
  )
  related <- viewer_cfg$related_viewers %||% list()
  files <- c(list(
    metadata = "browser/metadata.json",
    fractions = "browser/fractions.json",
    protein_index = "browser/protein-index.json",
    network_nodes = "browser/network-nodes.json",
    network_edges = "browser/network-edges.json",
    called_feature_index = if (nrow(feature_index)) "browser/called-feature-index.json" else NULL,
    differential_filter_index = if (nrow(differential$filter_index)) "browser/differential-filter-index.json" else NULL,
    differential_results = if (nrow(differential$results)) shard_files$differential_result_shards else NULL,
    condition_feature_calls = if (nrow(condition_feature_calls)) shard_files$condition_feature_shards else NULL,
    candidate_complexes = if (nrow(candidate_complexes)) "browser/candidate-complexes.json" else NULL,
    expected_complexes = if (nrow(expected_complexes)) "browser/expected-complexes.json" else NULL
  ), shard_files)
  counts <- lapply(tables[setdiff(names(tables), "profile_browser")], nrow)
  counts$profile_entities <- nrow(normalized$browser)
  analysis_focus <- viewer_cfg$analysis_focus %||% list()
  manifest <- list(
    schema_version = data_viewer_contract_version,
    created_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    project = project,
    analysis_focus = analysis_focus,
    presentation = data_viewer_manifest_presentation(
      analysis_focus,
      capabilities,
      profile_x_axis = data_viewer_profile_x_axis(cfg),
      entity_level = viewer_cfg$entity_level %||% NULL
    ),
    capabilities = capabilities,
    files = files,
    canonical_tables = canonical_files,
    sharding = list(algorithm = "utf8-sum-v1", bucket_count = bucket_count, max_uncompressed_bytes = max_bytes),
    counts = counts,
    column_mappings = list(
      id_column = normalized$id_column,
      profile_columns = unname(as.list(normalized$profile_columns)),
      profile_value_type = input_cfg$profile_value_type %||% "processed"
    ),
    related_viewers = related
  )
  cleavage <- data_viewer_cleavage_files(cfg, viewer_cfg, output_dir, bucket_count, max_bytes)
  if (!is.null(cleavage)) {
    capabilities$cleavage_features <- TRUE
    manifest$capabilities <- capabilities
    manifest$files <- c(manifest$files, cleavage$files)
    manifest$cleavage_features <- list(version = 1L, downloads = cleavage$downloads, counts = cleavage$counts)
  }
  highlight_ids <- viewer_cfg$highlight_unimod_ids %||% cfg$ptm_policy$biological_unimod_ids
  manifest$peptide_highlights <- list(
    unimod_ids = as.list(ptm_policy_ids(highlight_ids)),
    semi_specific = isTRUE(viewer_cfg$highlight_semi_specific %||% TRUE)
  )
  validate_data_viewer_tables(tables, manifest)

  scaffold <- data_viewer_scaffold_dir()
  data_viewer_copy_tree(file.path(scaffold, "shared"), file.path(output_dir, "shared"))
  minimal_enabled <- isTRUE(viewer_cfg$minimal$enabled %||% TRUE) && "minimal" %in% targets
  quant_enabled <- isTRUE(viewer_cfg$quant$enabled %||% TRUE) && "quant" %in% targets
  extended_enabled <- isTRUE(viewer_cfg$extended$enabled %||% TRUE) && "extended" %in% targets
  if (minimal_enabled) data_viewer_copy_tree(file.path(scaffold, "minimal_viewer"), file.path(output_dir, "minimal_viewer"))
  if (quant_enabled) data_viewer_copy_tree(file.path(scaffold, "quant_viewer"), file.path(output_dir, "quant_viewer"))
  if (extended_enabled) data_viewer_copy_tree(file.path(scaffold, "extended_viewer"), file.path(output_dir, "extended_viewer"))
  file.copy(file.path(scaffold, "viewer_bundle.schema.json"), file.path(output_dir, "viewer_bundle.schema.json"), overwrite = TRUE)
  writeLines(data_viewer_landing_html(project, capabilities, minimal_enabled, quant_enabled, extended_enabled, identical(viewer_cfg$entity_level, "protein")), file.path(output_dir, "index.html"), useBytes = TRUE)

  checksum_files <- list.files(output_dir, recursive = TRUE, full.names = TRUE)
  checksum_files <- checksum_files[!grepl("viewer_manifest\\.json$", checksum_files)]
  checksum_files <- checksum_files[!grepl(":Zone\\.Identifier$", checksum_files)]
  if (isTRUE(viewer_cfg$checksums %||% TRUE) && length(checksum_files)) {
    if (!requireNamespace("digest", quietly = TRUE)) stop("Package `digest` is required to write viewer bundle checksums.")
    relative <- substring(normalizePath(checksum_files, winslash = "/", mustWork = TRUE), nchar(normalizePath(output_dir, winslash = "/", mustWork = TRUE)) + 2L)
    checksum_values <- vapply(checksum_files, function(path) {
      paste0("sha256:", data_viewer_file_digest(file = path, algo = "sha256", serialize = FALSE))
    }, character(1))
    manifest$checksums <- as.list(stats::setNames(unname(checksum_values), relative))
  }
  manifest_path <- file.path(output_dir, "viewer_manifest.json")
  jsonlite::write_json(manifest, manifest_path, pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null", digits = NA)
  common_startup <- c(
    metadata_path, fractions_path, protein_index_path, network_nodes_path,
    network_edges_path, manifest_path,
    if (nrow(differential$filter_index)) file.path(browser_dir, "differential-filter-index.json") else NULL,
    file.path(output_dir, "shared", "data-client.js"),
    file.path(output_dir, "shared", "viewer-core.js"),
    file.path(output_dir, "shared", "viewer.css")
  )
  mode_startup <- c(
    if (minimal_enabled) sum(file.info(c(file.path(output_dir, "minimal_viewer", "index.html"), file.path(output_dir, "minimal_viewer", "bootstrap.js")))$size, na.rm = TRUE) else 0,
    if (quant_enabled) sum(file.info(c(file.path(output_dir, "quant_viewer", "index.html"), file.path(output_dir, "quant_viewer", "bootstrap.js")))$size, na.rm = TRUE) else 0,
    if (extended_enabled) sum(file.info(c(file.path(output_dir, "extended_viewer", "index.html"), file.path(output_dir, "extended_viewer", "bootstrap.js")))$size, na.rm = TRUE) else 0
  )
  bootstrap_bytes <- sum(file.info(common_startup[file.exists(common_startup)])$size, na.rm = TRUE) + max(mode_startup)
  if (bootstrap_bytes >= 10000000) stop("Initial viewer bootstrap exceeds 10 MB: ", bootstrap_bytes, " bytes.")
  validate_data_viewer_bundle(output_dir)
  output_dir <- data_viewer_promote_bundle(output_dir, final_output_dir)
  bundle_promoted <- TRUE
  manifest_path <- file.path(output_dir, "viewer_manifest.json")
  portal_package <- NULL
  portal_cfg <- viewer_cfg$portal_package %||% list()
  if (isTRUE(portal_cfg$enabled %||% FALSE)) {
    # The validated long profiles and browser rows are already on disk.
    # Portal packaging uses the wide profiles and the remaining sidecars.
    tables$profiles <- NULL
    tables$profile_browser <- NULL
    normalized$browser <- NULL
    rm(profile_values)
    if (!exists("write_complexome_portal_package", mode = "function")) {
      stop("Portal packaging is enabled, but the portal exporter was not loaded.")
    }
    portal_output <- data_viewer_resolve_path(
      portal_cfg$output_dir %||% file.path(dirname(output_dir), "portal_bundle"),
      cfg
    )
    portal_metadata_source <- metadata_source
    portal_metadata_source$processing_legend <- metadata$processing_legend
    portal_package <- write_complexome_portal_package(
      tables = tables,
      profile_wide = normalized$canonical,
      profile_columns = normalized$profile_columns,
      fractions = fractions,
      cfg = cfg,
      metadata_source = portal_metadata_source,
      project = project,
      output_dir = portal_output,
      dataset_mode = portal_cfg$dataset_mode %||% manifest$presentation$dataset_mode,
      portal_cfg = portal_cfg,
      create_zip = isTRUE(portal_cfg$create_zip %||% TRUE)
    )
  }
  list(
    output_dir = output_dir,
    index = file.path(output_dir, "index.html"),
    manifest = manifest_path,
    minimal_index = if (minimal_enabled) file.path(output_dir, "minimal_viewer", "index.html") else NULL,
    quant_index = if (quant_enabled) file.path(output_dir, "quant_viewer", "index.html") else NULL,
    extended_index = if (extended_enabled) file.path(output_dir, "extended_viewer", "index.html") else NULL,
    counts = counts,
    capabilities = capabilities,
    bootstrap_bytes = bootstrap_bytes,
    portal_package = portal_package
  )
}

.complexome_hash_file <- function(path) {
  if (is.null(path) || !file.exists(path) || dir.exists(path)) return(NA_character_)
  digest::digest(file = path, algo = "sha256", serialize = FALSE)
}

.complexome_relative_path <- function(path, root) {
  normalized_path <- gsub("\\\\", "/", .complexome_normalize_path(path))
  normalized_root <- sub("/+$", "", gsub("\\\\", "/", .complexome_normalize_path(root)))
  if (.complexome_path_within(normalized_path, normalized_root)) {
    relative <- substring(normalized_path, nchar(normalized_root) + 1L)
    return(sub("^/+", "", relative))
  }
  normalized_path
}

.complexome_git_commit <- function(root) {
  image_commit <- Sys.getenv("COMPLEXOME_RUNTIME_COMMIT", unset = "")
  if (nzchar(image_commit) && !identical(image_commit, "unknown")) {
    return(image_commit)
  }
  git <- Sys.which("git")
  if (!nzchar(git) || !file.exists(file.path(root, ".git"))) return(NA_character_)
  output <- suppressWarnings(system2(
    git,
    c("-C", shQuote(root), "rev-parse", "HEAD"),
    stdout = TRUE,
    stderr = FALSE
  ))
  status <- attr(output, "status")
  if (!is.null(status) && status != 0L) return(NA_character_)
  if (!length(output)) NA_character_ else trimws(output[[1L]])
}

.complexome_package_versions <- function() {
  packages <- c(
    "complexProteoformTerminomics", "R", "CCprofiler", "TermineR", "data.table",
    "yaml", "jsonlite", "arrow", "Biostrings", "AnnotationDbi",
    "GOSemSim", "OmaDB"
  )
  versions <- lapply(packages, function(package) {
    if (identical(package, "R")) return(as.character(getRversion()))
    tryCatch(
      as.character(utils::packageVersion(package)),
      error = function(e) NULL
    )
  })
  names(versions) <- packages
  versions[!vapply(versions, is.null, logical(1))]
}

.complexome_write_json <- function(value, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(
    value,
    path,
    pretty = TRUE,
    auto_unbox = TRUE,
    null = "null",
    na = "null",
    digits = NA
  )
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

.complexome_portable_files <- function(resolved) {
  roots <- unique(Filter(
    function(path) !is.null(path) && dir.exists(path),
    list(
      resolved$output_paths$output_dir,
      resolved$output_paths$reports_dir,
      resolved$output_paths$data_viewer_dir,
      resolved$output_paths$portal_bundle_dir
    )
  ))
  if (!length(roots)) return(character())
  files <- unique(unlist(lapply(
    roots,
    list.files,
    recursive = TRUE,
    full.names = TRUE,
    all.files = FALSE
  ), use.names = FALSE))
  companions <- if (is.null(resolved$output_paths$portal_bundle_dir)) character() else c(
    paste0(resolved$output_paths$portal_bundle_dir, ".zip"),
    paste0(resolved$output_paths$portal_bundle_dir, "_validation_report.json"),
    paste0(resolved$output_paths$portal_bundle_dir, "_admin_parameters.json")
  )
  files <- unique(c(files, companions[file.exists(companions)]))
  files <- files[file.exists(files) & !dir.exists(files)]
  portable <- grepl(
    "\\.(tsv|csv|txt|json|ya?ml|parquet|fasta|fa|html|css|js|gz|zip)$",
    files,
    ignore.case = TRUE
  )
  cache_like <- grepl("(^|[/\\\\])(rds|cache_rds|\\.cache)([/\\\\]|$)", files)
  sort(files[portable & !cache_like])
}

.complexome_media_type <- function(path) {
  extension <- tolower(tools::file_ext(path))
  switch(
    extension,
    json = "application/json",
    yaml = "application/yaml",
    yml = "application/yaml",
    html = "text/html",
    css = "text/css",
    js = "text/javascript",
    parquet = "application/vnd.apache.parquet",
    gz = "application/gzip",
    zip = "application/zip",
    "text/tab-separated-values"
  )
}

.complexome_semantic_key <- function(relative_path) {
  basename_key <- tolower(basename(relative_path))
  portable_path <- tolower(gsub("\\\\", "/", relative_path))
  if (identical(basename_key, "viewer_manifest.json") && grepl("portal_bundle", portable_path, fixed = TRUE)) {
    return("portal_viewer_manifest")
  }
  if (grepl("portal_bundle.*\\.zip$", portable_path)) return("portal_viewer_zip")
  if (grepl("portal_bundle.*_validation_report\\.json$", portable_path)) return("portal_validation_report")
  if (grepl("portal_bundle.*_admin_parameters\\.json$", portable_path)) return("portal_admin_parameters")
  fixed <- c(
    "analysis_focus_contract.json" = "analysis_focus_contract",
    "analysis_focus_expected_outputs.tsv" = "analysis_focus_expected_outputs",
    "run_provenance.json" = "run_provenance",
    "resolved_pipeline_config.yaml" = "resolved_pipeline_config",
    "viewer_manifest.json" = "data_viewer_manifest",
    "fraction_axis.tsv" = "fraction_axis",
    "fraction_peptide_evidence.tsv" = "fraction_peptide_evidence",
    "fraction_peptide_evidence.tsv.gz" = "fraction_peptide_evidence",
    "fraction_peptide_evidence.parquet" = "fraction_peptide_evidence",
    "differential_results_long.tsv" = "differential_results_long",
    "manhattan_differential_summary.tsv" = "manhattan_differential_summary",
    "manhattan_pairwise_distances.tsv" = "manhattan_pairwise_distances",
    "manhattan_pairwise_distances.tsv.gz" = "manhattan_pairwise_distances",
    "interaction_feature_network_nodes.tsv" = "interaction_feature_network_nodes",
    "interaction_feature_table.tsv" = "interaction_feature_network_nodes",
    "interaction_feature_network_edges.tsv" = "interaction_feature_network_edges",
    "interaction_candidate_complexes.tsv" = "interaction_candidate_complexes",
    "interaction_scoring_summary.tsv" = "interaction_scoring_summary"
  )
  if (basename_key %in% names(fixed)) return(unname(fixed[[basename_key]]))

  if (grepl("_fraction_axis\\.tsv$", basename_key)) return("fraction_axis")
  if (grepl("(_peptide_evidence|fraction_peptide_evidence)\\.tsv(\\.gz)?$", basename_key)) {
    return("fraction_peptide_evidence")
  }
  if (grepl("mw_calibration_protein_fraction_profiles\\.tsv(\\.gz)?$", basename_key) ||
      grepl("(combined|proteoform|proteo)_.*profiles.*\\.tsv(\\.gz)?$", basename_key)) {
    return("wide_profile_matrix")
  }
  if (grepl("mw_calibration_protein_fraction_profiles_metadata\\.json$", basename_key) ||
      grepl("(combined|proteoform|proteo)_.*meta.*\\.json$", basename_key)) {
    return("viewer_metadata")
  }

  key <- sub("\\.(tsv|csv)\\.gz$", "", relative_path, ignore.case = TRUE)
  key <- sub("\\.(tsv|csv|txt|json|ya?ml|parquet|fasta|fa|html|css|js|gz|zip)$", "", key, ignore.case = TRUE)
  gsub("[^A-Za-z0-9]+", "_", key)
}

.complexome_manifest_artifact_path <- function(relative_path, project_root) {
  if (!is.character(relative_path) || length(relative_path) != 1L ||
      is.na(relative_path) || !nzchar(relative_path)) {
    return(list(safe = FALSE, path = NULL, reason = "Path must be a non-empty string."))
  }
  if (grepl("[[:cntrl:]]", relative_path)) {
    return(list(safe = FALSE, path = NULL, reason = "Path contains control characters."))
  }

  portable_path <- gsub("\\\\", "/", relative_path)
  path_parts <- strsplit(portable_path, "/", fixed = TRUE)[[1L]]
  is_absolute <- grepl("^/", portable_path) ||
    grepl("^[A-Za-z]:", portable_path) ||
    startsWith(portable_path, "//")
  if (is_absolute || any(path_parts == "..")) {
    return(list(
      safe = FALSE,
      path = NULL,
      reason = "Path must be relative to the project root and must not contain `..`."
    ))
  }

  normalized_root <- .complexome_normalize_path(project_root, must_work = TRUE)
  candidate <- .complexome_normalize_path(portable_path, normalized_root)
  if (is.null(candidate) || !.complexome_path_within(candidate, normalized_root)) {
    return(list(safe = FALSE, path = NULL, reason = "Path escapes the project root."))
  }

  # normalizePath() resolves existing symbolic links. Recheck the resolved target
  # so a relative manifest entry cannot use a symlink to leave the project root.
  if (file.exists(candidate)) {
    resolved_candidate <- .complexome_normalize_path(candidate, must_work = TRUE)
    if (!.complexome_path_within(resolved_candidate, normalized_root)) {
      return(list(
        safe = FALSE,
        path = NULL,
        reason = "Path resolves outside the project root."
      ))
    }
    candidate <- resolved_candidate
  }

  list(safe = TRUE, path = candidate, reason = NULL)
}

.complexome_artifact_issue <- function(
    artifact_index,
    semantic_key,
    relative_path,
    code,
    message,
    expected = NULL,
    actual = NULL) {
  list(
    artifact_index = artifact_index,
    semantic_key = semantic_key,
    relative_path = relative_path,
    code = code,
    message = message,
    expected = expected,
    actual = actual
  )
}

#' Generate the portable run-artifact manifest
#'
#' @param config Pipeline YAML configuration.
#' @param status Run status stored in the manifest.
#' @param output_path Optional explicit manifest path.
#' @return The normalized manifest path.
#' @export
complexome_artifact_manifest <- function(
    config,
    status = "complete",
    output_path = NULL) {
  resolved <- complexome_resolve_config(config)
  output_path <- .complexome_null_coalesce(
    output_path,
    file.path(resolved$output_paths$reports_dir, "run_artifact_manifest.json")
  )
  files <- .complexome_portable_files(resolved)
  normalized_output_path <- .complexome_normalize_path(output_path)
  files <- files[vapply(files, function(path) {
    !identical(.complexome_normalize_path(path), normalized_output_path)
  }, logical(1))]
  entries <- lapply(files, function(path) {
    relative <- .complexome_relative_path(path, resolved$project_root)
    list(
      semantic_key = .complexome_semantic_key(relative),
      relative_path = relative,
      media_type = .complexome_media_type(path),
      size_bytes = unname(file.info(path)$size),
      sha256 = .complexome_hash_file(path)
    )
  })
  semantic_keys <- vapply(entries, function(entry) entry$semantic_key, character(1))
  stable_keys <- c(
    "wide_profile_matrix", "viewer_metadata", "fraction_axis",
    "fraction_peptide_evidence", "data_viewer_manifest"
  )
  duplicate_stable <- duplicated(semantic_keys) & semantic_keys %in% stable_keys
  for (index in which(duplicate_stable)) {
    entries[[index]]$semantic_key <- paste0(
      "supplemental_",
      .complexome_semantic_key(entries[[index]]$relative_path)
    )
  }

  manifest <- list(
    schema_version = "complexome-run-artifacts-v1",
    product_version = complexome_version(),
    generated_at = .complexome_now(),
    status = status,
    project_id = .complexome_null_coalesce(
      resolved$config$project$id,
      basename(resolved$project_root)
    ),
    config = .complexome_relative_path(resolved$config_path, resolved$project_root),
    artifacts = entries
  )
  .complexome_write_json(manifest, output_path)
}

#' Validate required semantic artifacts after a run
#'
#' @param config Pipeline YAML configuration.
#' @param manifest Optional artifact manifest path.
#' @return A list with validity, missing semantic keys, artifact integrity
#'   issues, checked artifact details, and manifest data.
#' @export
complexome_validate_artifacts <- function(config, manifest = NULL) {
  resolved <- complexome_resolve_config(config)
  manifest <- .complexome_null_coalesce(
    manifest,
    file.path(resolved$output_paths$reports_dir, "run_artifact_manifest.json")
  )
  if (!file.exists(manifest)) {
    return(list(
      valid = FALSE,
      missing = "run_artifact_manifest",
      integrity_issues = list(.complexome_artifact_issue(
        artifact_index = NA_integer_,
        semantic_key = "run_artifact_manifest",
        relative_path = .complexome_relative_path(manifest, resolved$project_root),
        code = "missing_manifest",
        message = paste0("Artifact manifest does not exist: ", manifest)
      )),
      checked_artifacts = list(),
      manifest = NULL
    ))
  }
  value <- tryCatch(
    jsonlite::read_json(manifest, simplifyVector = FALSE),
    error = function(error) error
  )
  if (inherits(value, "error")) {
    return(list(
      valid = FALSE,
      missing = "run_artifact_manifest",
      integrity_issues = list(.complexome_artifact_issue(
        artifact_index = NA_integer_,
        semantic_key = "run_artifact_manifest",
        relative_path = .complexome_relative_path(manifest, resolved$project_root),
        code = "invalid_manifest",
        message = conditionMessage(value)
      )),
      checked_artifacts = list(),
      manifest = NULL
    ))
  }

  artifacts <- value$artifacts
  if (is.null(artifacts)) artifacts <- list()
  if (!is.list(artifacts)) artifacts <- list(artifacts)

  integrity_issues <- list()
  checked_artifacts <- vector("list", length(artifacts))
  present <- character()
  for (index in seq_along(artifacts)) {
    entry <- artifacts[[index]]
    semantic_key <- if (is.list(entry) && is.character(entry$semantic_key) &&
        length(entry$semantic_key) == 1L && !is.na(entry$semantic_key) &&
        nzchar(entry$semantic_key)) {
      entry$semantic_key
    } else {
      NA_character_
    }
    relative_path <- if (is.list(entry) && is.character(entry$relative_path) &&
        length(entry$relative_path) == 1L && !is.na(entry$relative_path)) {
      entry$relative_path
    } else {
      NA_character_
    }
    if (!is.na(semantic_key)) {
      present <- c(present, semantic_key)
    } else {
      integrity_issues[[length(integrity_issues) + 1L]] <- .complexome_artifact_issue(
        artifact_index = index,
        semantic_key = semantic_key,
        relative_path = relative_path,
        code = "invalid_semantic_key",
        message = "Manifest artifact has no non-empty `semantic_key`."
      )
    }

    path_result <- .complexome_manifest_artifact_path(
      relative_path,
      resolved$project_root
    )
    if (!isTRUE(path_result$safe)) {
      integrity_issues[[length(integrity_issues) + 1L]] <- .complexome_artifact_issue(
        artifact_index = index,
        semantic_key = semantic_key,
        relative_path = relative_path,
        code = "unsafe_path",
        message = path_result$reason
      )
      checked_artifacts[[index]] <- list(
        artifact_index = index,
        semantic_key = semantic_key,
        relative_path = relative_path,
        resolved_path = NULL,
        status = "failed",
        actual_size_bytes = NULL,
        actual_sha256 = NULL
      )
      next
    }

    artifact_path <- path_result$path
    issue_count_before <- length(integrity_issues)
    if (!file.exists(artifact_path) || dir.exists(artifact_path)) {
      integrity_issues[[length(integrity_issues) + 1L]] <- .complexome_artifact_issue(
        artifact_index = index,
        semantic_key = semantic_key,
        relative_path = relative_path,
        code = "missing_file",
        message = paste0("Manifest-declared artifact is not a file: ", relative_path)
      )
      checked_artifacts[[index]] <- list(
        artifact_index = index,
        semantic_key = semantic_key,
        relative_path = relative_path,
        resolved_path = artifact_path,
        status = "failed",
        actual_size_bytes = NULL,
        actual_sha256 = NULL
      )
      next
    }

    actual_size <- unname(file.info(artifact_path)$size)
    actual_sha256 <- .complexome_hash_file(artifact_path)
    expected_size <- if (is.list(entry) && length(entry$size_bytes) == 1L) {
      suppressWarnings(as.numeric(entry$size_bytes[[1L]]))
    } else {
      NA_real_
    }
    if (is.na(expected_size) || !is.finite(expected_size) || expected_size < 0 ||
        expected_size != floor(expected_size)) {
      integrity_issues[[length(integrity_issues) + 1L]] <- .complexome_artifact_issue(
        artifact_index = index,
        semantic_key = semantic_key,
        relative_path = relative_path,
        code = "invalid_size",
        message = "Manifest artifact has no valid non-negative integer `size_bytes`.",
        expected = if (is.list(entry)) entry$size_bytes else NULL,
        actual = actual_size
      )
    } else if (!identical(as.numeric(actual_size), expected_size)) {
      integrity_issues[[length(integrity_issues) + 1L]] <- .complexome_artifact_issue(
        artifact_index = index,
        semantic_key = semantic_key,
        relative_path = relative_path,
        code = "size_mismatch",
        message = paste0("Artifact size does not match manifest: ", relative_path),
        expected = expected_size,
        actual = actual_size
      )
    }

    expected_sha256 <- if (is.list(entry) && is.character(entry$sha256) &&
        length(entry$sha256) == 1L && !is.na(entry$sha256)) {
      entry$sha256
    } else {
      NA_character_
    }
    if (is.na(expected_sha256) || !grepl("^[0-9A-Fa-f]{64}$", expected_sha256)) {
      integrity_issues[[length(integrity_issues) + 1L]] <- .complexome_artifact_issue(
        artifact_index = index,
        semantic_key = semantic_key,
        relative_path = relative_path,
        code = "invalid_sha256",
        message = "Manifest artifact has no valid hexadecimal `sha256`.",
        expected = expected_sha256,
        actual = actual_sha256
      )
    } else if (!identical(tolower(actual_sha256), tolower(expected_sha256))) {
      integrity_issues[[length(integrity_issues) + 1L]] <- .complexome_artifact_issue(
        artifact_index = index,
        semantic_key = semantic_key,
        relative_path = relative_path,
        code = "sha256_mismatch",
        message = paste0("Artifact SHA-256 does not match manifest: ", relative_path),
        expected = tolower(expected_sha256),
        actual = actual_sha256
      )
    }

    checked_artifacts[[index]] <- list(
      artifact_index = index,
      semantic_key = semantic_key,
      relative_path = relative_path,
      resolved_path = artifact_path,
      status = if (length(integrity_issues) == issue_count_before) "ok" else "failed",
      actual_size_bytes = actual_size,
      actual_sha256 = actual_sha256
    )
  }

  expected_path <- file.path(
    resolved$output_paths$reports_dir,
    "analysis_focus_expected_outputs.tsv"
  )
  required <- character()
  if (file.exists(expected_path)) {
    expected <- utils::read.delim(
      expected_path,
      sep = "\t",
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    if (all(c("output_key", "required") %in% names(expected))) {
      required_flag <- tolower(as.character(expected$required)) %in% c("true", "t", "1")
      required <- as.character(expected$output_key[required_flag])
    }
  }
  missing <- setdiff(required, present)
  list(
    valid = !length(missing) && !length(integrity_issues),
    missing = missing,
    integrity_issues = integrity_issues,
    checked_artifacts = checked_artifacts,
    manifest = value
  )
}


#!/usr/bin/env Rscript

# Build evaluation sidecars from a streamed normalized table. Protein support
# follows the retained pre-calling peptides. Split support follows saved calls.
build_targeted_profile_evidence <- function(recipe_path, repository_root) {
  required <- c("data.table", "digest", "jsonlite", "readr", "yaml")

  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]

  if (length(missing)) {
    stop("Missing packages: ", paste(missing, collapse = ", "), call. = FALSE)
  }

  repository_root <- normalizePath(repository_root, winslash = "/", mustWork = TRUE)

  source_files <- c(
    "R/constants.R", "R/runtime.R", "R/config.R", "R/provenance.R",
    "main/support_scripts/pipeline_utils.R",
    "data_viewer/R/legacy_minimal_adapter.R", "data_viewer/R/exporter.R"
  )

  for (relative in source_files) {
    source(file.path(repository_root, relative), local = environment())
  }

  source_files <- unique(c(source_files, file.path("main/support_scripts", utility_module_files)))

  recipe_path <- .complexome_normalize_path(recipe_path, must_work = TRUE)

  recipe <- yaml::read_yaml(recipe_path)

  required_fields <- c(
    "run_id", "project_root", "output_dir", "parent_result_json",
    "normalized_long_tsv_gz", "pre_call_peptides_rds", "post_call_peptides_rds",
    "peptide_map_tsv", "condition"
  )

  for (field in required_fields) {
    value <- recipe[[field]]

    if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value)) {
      stop("Recipe requires a nonempty scalar ", field, ".", call. = FALSE)
    }
  }

  targets <- unlist(recipe$target_proteins, use.names = FALSE)

  if (!is.character(targets) || !length(targets) || anyNA(targets) || any(!nzchar(targets))) {
    stop("target_proteins must contain explicit protein identifiers.", call. = FALSE)
  }

  targets <- unique(targets)

  if (!grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", recipe$run_id)) {
    stop("run_id must use letters, digits, dots, underscores or hyphens.", call. = FALSE)
  }

  project_root <- .complexome_normalize_path(
    recipe$project_root,
    base = dirname(recipe_path),
    must_work = TRUE
  )

  output_dir <- .complexome_normalize_path(recipe$output_dir, base = project_root)

  if (!.complexome_path_within(output_dir, project_root) ||
      !identical(basename(output_dir), recipe$run_id) || file.exists(output_dir)) {
    stop("output_dir must be a fresh project directory ending in run_id.", call. = FALSE)
  }

  input_keys <- c(
    "parent_result_json", "normalized_long_tsv_gz", "pre_call_peptides_rds",
    "post_call_peptides_rds", "peptide_map_tsv"
  )

  inputs <- lapply(recipe[input_keys], function(path) {
    .complexome_normalize_path(path, base = project_root, must_work = TRUE)
  })

  parent <- jsonlite::read_json(inputs$parent_result_json, simplifyVector = TRUE)

  if (!identical(parent$condition, recipe$condition)) {
    stop("Parent result and evidence recipe must have the same condition.", call. = FALSE)
  }

  inputs$profiles <- .complexome_normalize_path(
    parent$profile_source$path,
    base = project_root,
    must_work = TRUE
  )

  dir.create(dirname(output_dir), recursive = TRUE, showWarnings = FALSE)

  if (!dir.create(output_dir, showWarnings = FALSE)) {
    stop("Could not reserve fresh output_dir: ", output_dir, call. = FALSE)
  }

  reports_dir <- file.path(output_dir, "reports")

  staging_dir <- file.path(output_dir, ".artifacts-staging")

  final_dir <- file.path(output_dir, "artifacts")

  dir.create(reports_dir)

  dir.create(staging_dir)

  provenance_path <- file.path(reports_dir, "run_provenance.json")

  provenance <- list(
    schema_version = "complexome-targeted-evidence-provenance-v1",
    run_id = recipe$run_id,
    parent_run_id = parent$run_id,
    run_kind = "targeted_evidence_derivation",
    condition = recipe$condition,
    status = "running",
    started_at = .complexome_now(),
    command = commandArgs(),
    target_proteins = targets,
    scope = "Targeted evaluation evidence only. Other proteins retain profiles without these sidecars.",
    point_statistics_policy = paste(
      "Point statistics sum all eligible supporting peptides.",
      "Exported profiles retain the independent top-N protein quantification."
    ),
    membership_policy = list(
      protein = "saved pre-calling retained peptide membership",
      proteoform = "saved post-calling split membership, excluding unsplit parent aliases",
      peptide = "saved post-calling retained peptide membership"
    ),
    q_value_policy = "Observed source values, with existing canonical minimum for duplicate peptide/fraction rows.",
    actual_stages = character(),
    warning_count = 0L,
    runtime = list(
      pid = Sys.getpid(),
      R = R.version.string,
      platform = R.version$platform,
      packages = .complexome_package_versions()
    )
  )

  warnings_connection <- NULL

  write_receipt <- function(value, path) {
    if (!is.null(warnings_connection)) flush(warnings_connection)

    temporary <- paste0(path, ".tmp")

    .complexome_write_json(value, temporary)

    if (file.exists(path)) unlink(path)

    if (!file.rename(temporary, path)) stop("Cannot publish receipt: ", path)
  }

  write_manifest <- function(status) {
    if (!is.null(warnings_connection)) flush(warnings_connection)

    manifest_path <- file.path(reports_dir, "run_artifact_manifest.json")

    files <- list.files(
      output_dir,
      recursive = TRUE,
      full.names = TRUE,
      all.files = TRUE,
      no.. = TRUE
    )

    files <- files[files != manifest_path & !endsWith(files, ".tmp")]

    write_receipt(
      list(
        schema_version = "complexome-targeted-evidence-artifacts-v1",
        run_id = recipe$run_id,
        status = status,
        artifacts = lapply(files, function(path) {
          list(
            relative_path = .complexome_relative_path(path, output_dir),
            size_bytes = unname(file.info(path)$size),
            sha256 = .complexome_hash_file(path)
          )
        })
      ),
      manifest_path
    )
  }

  write_receipt(provenance, provenance_path)

  warnings_path <- file.path(reports_dir, "warnings.txt")

  warnings_connection <- file(warnings_path, open = "wt")

  on.exit(close(warnings_connection), add = TRUE)

  tryCatch(withCallingHandlers({
    provenance$inputs <- lapply(unique(c(recipe_path, unlist(inputs))), function(path) {
      list(
        path = path,
        size_bytes = unname(file.info(path)$size),
        sha256 = .complexome_hash_file(path)
      )
    })

    snapshot_dir <- file.path(reports_dir, "source_snapshot")

    for (relative in c(source_files, "scripts/build_targeted_profile_evidence.R")) {
      target <- file.path(snapshot_dir, relative)

      dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)

      if (!file.copy(file.path(repository_root, relative), target)) {
        stop("Cannot snapshot source: ", relative)
      }
    }

    git <- Sys.which("git")

    status_path <- file.path(reports_dir, "source_git_status.txt")

    patch_path <- file.path(reports_dir, "source_dirty.patch")

    git_status <- if (nzchar(git)) suppressWarnings(system2(
      git,
      c("-C", shQuote(repository_root), "status", "--porcelain", "--untracked-files=normal"),
      stdout = status_path,
      stderr = file.path(reports_dir, "git_status_stderr.txt")
    )) else NA_integer_

    patch_status <- if (nzchar(git)) suppressWarnings(system2(
      git,
      c("-C", shQuote(repository_root), "diff", "--binary", "HEAD"),
      stdout = patch_path,
      stderr = file.path(reports_dir, "git_patch_stderr.txt")
    )) else NA_integer_

    tracked_dirty <- if (identical(patch_status, 0L)) file.info(patch_path)$size > 0 else NULL

    source_dirty <- if (identical(git_status, 0L)) {
      length(readLines(status_path, warn = FALSE)) > 0L
    } else if (isTRUE(tracked_dirty)) TRUE else NULL

    provenance$source <- list(
      repository = repository_root,
      commit = .complexome_git_commit(repository_root),
      porcelain_status = git_status,
      dirty_patch_status = patch_status,
      tracked_dirty = tracked_dirty,
      dirty = source_dirty,
      consumed_source_snapshot = "reports/source_snapshot",
      snapshot_policy = "Exact consumed source includes files absent from the Git diff."
    )

    file.copy(recipe_path, file.path(reports_dir, "submitted_recipe.yaml"))

    yaml::write_yaml(
      c(recipe, list(resolved_inputs = inputs)),
      file.path(reports_dir, "resolved_recipe.yaml")
    )

    writeLines(capture.output(sessionInfo()), file.path(reports_dir, "session_info.txt"))

    provenance$runtime$packages[required] <- lapply(required, function(package) {
      as.character(utils::packageVersion(package))
    })

    provenance$current_stage <- "stream_normalized_targets"

    write_receipt(provenance, provenance_path)

    normalized_subset <- file.path(staging_dir, "normalized_target_peptides.tsv")

    source_rows <- 0L

    retained_rows <- 0L

    callback <- readr::SideEffectChunkCallback$new(function(chunk, position) {
      if (nrow(readr::problems(chunk))) stop("Normalized source contains malformed TSV rows.")

      source_rows <<- source_rows + nrow(chunk)

      selected <- data.table::as.data.table(chunk)[protein_id %chin% targets]

      if (nrow(selected)) {
        data.table::fwrite(selected, normalized_subset, sep = "\t", append = file.exists(normalized_subset))

        retained_rows <<- retained_rows + nrow(selected)
      }
    })

    readr::read_tsv_chunked(
      inputs$normalized_long_tsv_gz,
      callback = callback,
      chunk_size = 100000L,
      col_types = readr::cols(.default = readr::col_character()),
      progress = FALSE
    )

    if (!retained_rows) stop("No normalized source rows match target_proteins.")

    provenance$source_rows <- source_rows

    provenance$target_source_rows <- retained_rows

    provenance$actual_stages <- c(provenance$actual_stages, "stream_normalized_targets")

    read_membership <- function(path, include_forms) {
      traces <- readRDS(path)

      if (!inherits(traces, "tracesList") || length(traces) != 1L) {
        stop("Membership source must contain one saved lane: ", path)
      }

      annotation <- data.table::as.data.table(traces[[1]]$trace_annotation)

      columns <- c("id", "protein_id", if (include_forms) "proteoform_id")

      if (!all(columns %in% names(annotation))) stop("Missing saved peptide membership columns: ", path)

      retained_ids <- as.character(traces[[1]]$traces$id)

      membership <- unique(annotation[protein_id %chin% targets & id %chin% retained_ids, ..columns])

      data.table::setnames(membership, "id", "peptide_id")

      membership
    }

    pre_membership <- read_membership(inputs$pre_call_peptides_rds, include_forms = FALSE)

    invisible(gc())

    post_membership <- read_membership(inputs$post_call_peptides_rds, include_forms = TRUE)

    invisible(gc())

    profiles_header <- names(data.table::fread(inputs$profiles, nrows = 0L))

    profile_columns <- grep("^[^|]+\\|[1-9][0-9]*$", profiles_header, value = TRUE)

    if (!length(profile_columns)) stop("Parent profiles have no native fraction columns.")

    profiles <- data.table::fread(inputs$profiles, drop = profile_columns)

    profiles[, protein_id := minimal_viewer_profile_protein_id(.SD, "Viewer_ID")]

    profiles <- profiles[protein_id %chin% targets]

    profiles[, (profile_columns[[1L]]) := 0]

    normalized <- data_viewer_normalize_profiles(
      profiles,
      cfg = list(root_dir = project_root),
      profile_pattern = "^[^|]+\\|[1-9][0-9]*$",
      id_column = "Viewer_ID",
      fasta_annotation = data.table::data.table()
    )

    key_lookup <- data_viewer_profile_key_lookup(normalized$canonical)

    if (!identical(key_lookup$entity_key[match(targets, key_lookup$profile_id)], paste0("protein::", targets))) {
      stop("Bare parent evidence identifiers must resolve to independent protein entities.")
    }

    parent_refs <- profiles[feature_type == "protein"]

    split_ids <- post_membership[proteoform_id != protein_id, unique(proteoform_id)]

    post_refs <- profiles[
      feature_type == "peptide" |
        (feature_type == "proteoform" & Viewer_ID %chin% split_ids)
    ]

    source <- data.table::fread(normalized_subset)

    if (any(!source$profile_col %chin% profile_columns)) {
      stop("Targeted normalized rows contain fractions outside the parent lane axis.")
    }

    if ("condition" %in% names(source) && any(is.na(source$condition) | source$condition != recipe$condition)) {
      stop("Targeted normalized rows contain a different condition.")
    }

    pre_source <- merge(source, pre_membership, by = c("protein_id", "peptide_id"), sort = FALSE)

    post_source <- merge(
      source,
      unique(post_membership[, .(protein_id, peptide_id)]),
      by = c("protein_id", "peptide_id"),
      sort = FALSE
    )

    map <- data.table::fread(inputs$peptide_map_tsv)

    map <- map[protein_id %chin% targets]

    map <- merge(
      post_membership,
      map,
      by = c("protein_id", "peptide_id", "proteoform_id"),
      all.x = TRUE,
      sort = FALSE
    )

    pre_path <- file.path(staging_dir, "independent_support.tsv")

    post_path <- file.path(staging_dir, "post_calling_support.tsv")

    data.table::fwrite(pre_source, pre_path, sep = "\t")

    data.table::fwrite(post_source, post_path, sep = "\t")

    stats <- data.table::rbindlist(list(
      minimal_viewer_build_point_stats(pre_path, parent_refs, id_col = "Viewer_ID"),
      minimal_viewer_build_point_stats(post_path, post_refs, peptide_map_dt = map, id_col = "Viewer_ID")
    ))

    evidence <- data.table::rbindlist(list(
      minimal_viewer_build_peptide_evidence(
        pre_path, parent_refs, id_col = "Viewer_ID", profile_cols = profile_columns
      ),
      minimal_viewer_build_peptide_evidence(
        post_path, post_refs, peptide_map_dt = map, id_col = "Viewer_ID", profile_cols = profile_columns
      )
    ))

    if (!nrow(stats) || !nrow(evidence)) stop("Targeted point statistics and evidence must both be nonempty.")

    if (anyDuplicated(stats[, .(profile_id, profile_col)]) ||
        anyDuplicated(evidence[, .(profile_id, profile_index, peptide_id)])) {
      stop("Targeted sidecars contain ambiguous profile evidence identifiers.")
    }

    data.table::setorder(stats, profile_id, profile_col)

    data.table::setorder(evidence, profile_id, profile_index, peptide_id)

    data.table::fwrite(stats, file.path(staging_dir, "profile_point_stats.tsv"), sep = "\t")

    data.table::fwrite(evidence, file.path(staging_dir, "profile_peptide_evidence.tsv"), sep = "\t")

    data.table::fwrite(
      data.table::rbindlist(list(
        pre_membership[, support_basis := "independent_pre_calling"],
        post_membership[, support_basis := "post_calling"]
      ), fill = TRUE),
      file.path(staging_dir, "eligible_memberships.tsv"),
      sep = "\t"
    )

    provenance$n_point_statistics <- nrow(stats)

    provenance$n_peptide_evidence <- nrow(evidence)

    provenance$n_source_q_values <- sum(is.finite(suppressWarnings(as.numeric(source$q_value))))

    provenance$parent_entity_mapping <- as.list(stats::setNames(
      key_lookup$entity_key[match(targets, key_lookup$profile_id)],
      targets
    ))

    provenance$actual_stages <- c(provenance$actual_stages, "build_membership_qualified_sidecars")

    for (input in provenance$inputs) {
      if (!identical(.complexome_hash_file(input$path), input$sha256)) {
        stop("Source input changed during derivation: ", input$path)
      }
    }

    if (!file.rename(staging_dir, final_dir)) stop("Cannot publish the completed sidecar directory.")

    result <- list(
      run_id = recipe$run_id,
      parent_run_id = parent$run_id,
      condition = recipe$condition,
      target_proteins = targets,
      profile_point_stats_tsv = file.path(final_dir, "profile_point_stats.tsv"),
      fraction_peptide_evidence_tsv = file.path(final_dir, "profile_peptide_evidence.tsv")
    )

    write_receipt(result, file.path(output_dir, "result.json"))

    provenance$status <- "complete"

    provenance$finished_at <- .complexome_now()

    write_receipt(provenance, provenance_path)

    write_manifest("complete")

    message("Completed targeted evidence derivation: ", output_dir)

    invisible(result)
  }, warning = function(warning) {
    writeLines(
      paste(
        .complexome_now(),
        provenance$current_stage %||% "initialization",
        gsub("[\r\n]+", " ", conditionMessage(warning)),
        sep = "\t"
      ),
      con = warnings_connection
    )

    provenance$warning_count <<- provenance$warning_count + 1L
  }), error = function(error) {
    provenance$status <- "failed"

    provenance$finished_at <- .complexome_now()

    provenance$error <- conditionMessage(error)

    write_receipt(provenance, provenance_path)

    write_manifest("failed")

    stop(error)
  })
}

if (sys.nframe() == 0L) {
  arguments <- commandArgs(trailingOnly = TRUE)

  if (length(arguments) != 2L || !identical(arguments[[1L]], "--recipe")) {
    stop("Usage: Rscript scripts/build_targeted_profile_evidence.R --recipe PATH", call. = FALSE)
  }

  executable <- grep("^--file=", commandArgs(), value = TRUE)[[1L]]

  repository <- dirname(dirname(normalizePath(sub("^--file=", "", executable), winslash = "/", mustWork = TRUE)))

  build_targeted_profile_evidence(arguments[[2L]], repository)
}

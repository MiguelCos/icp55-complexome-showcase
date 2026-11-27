#!/usr/bin/env Rscript

# Restore complete evidence while keeping independent protein support tied to
# the retained pre-calling peptide pool. Existing peptide and split statistics
# come from the frozen canonical viewer and are copied in bounded Arrow batches.

build_full_profile_evidence <- function(recipe_path, repository_root) {
  required <- c(
    "arrow",
    "data.table",
    "digest",
    "jsonlite",
    "readr",
    "yaml"
  )

  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))

  source_files <- c(
    "R/constants.R",
    "R/runtime.R",
    "R/config.R",
    "R/provenance.R",
    "main/support_scripts/pipeline_utils.R",
    "data_viewer/R/legacy_minimal_adapter.R"
  )
  for (relative in source_files) {
    source(
      file.path(repository_root, relative),
      local = environment()
    )
  }

  source_files <- unique(c(source_files, file.path("main/support_scripts", utility_module_files)))

  recipe_path <- .complexome_normalize_path(
    recipe_path,
    must_work = TRUE
  )

  recipe <- yaml::read_yaml(recipe_path)

  project_root <- .complexome_normalize_path(
    recipe$project_root,
    base = dirname(recipe_path),
    must_work = TRUE
  )

  output_dir <- .complexome_normalize_path(
    recipe$output_dir,
    base = project_root
  )
  if (length(recipe$run_id) != 1L || !grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", recipe$run_id) ||
    !identical(basename(output_dir), recipe$run_id) ||
    !.complexome_path_within(output_dir, project_root) || file.exists(output_dir)) {
    stop("Use a fresh project output directory ending in run_id.")
  }

  bucket_count <- as.integer(recipe$bucket_count %||% 64L)

  chunk_size <- as.integer(recipe$chunk_size %||% 100000L)
  if (!is.finite(bucket_count) || bucket_count < 1L || !is.finite(chunk_size) || chunk_size < 1L) {
    stop("bucket_count and chunk_size must be positive integers.")
  }
  if (!length(recipe$lanes)) stop("The recipe requires at least one native lane.")

  diagnostics <- unique(as.character(unlist(recipe$diagnostic_proteins, use.names = FALSE)))

  source_bundle <- .complexome_normalize_path(
    recipe$source_viewer,
    base = project_root,
    must_work = TRUE
  )

  source_manifest_path <- file.path(
    source_bundle,
    "viewer_manifest.json"
  )

  source_manifest <- jsonlite::read_json(
    source_manifest_path,
    simplifyVector = FALSE
  )

  source_tables <- c(
    "profile_point_stats",
    "fraction_peptide_evidence"
  )

  old_paths <- lapply(
    source_tables,
    function(name) {
      path <- source_manifest$canonical_tables[[name]]
      if (is.null(path)) stop("Frozen viewer lacks canonical ", name)
      .complexome_normalize_path(
        path,
        base = source_bundle,
        must_work = TRUE
      )
    }
  )

  names(old_paths) <- source_tables

  lanes <- lapply(
    recipe$lanes,
    function(spec) {
      inputs <- lapply(
        spec[c("parent_result_json", "pre_call_peptides_rds", "normalized_long_tsv_gz", "peptide_map_tsv")],
        .complexome_normalize_path,
        base = project_root,
        must_work = TRUE
      )
      if (length(inputs) != 4L || any(vapply(inputs, is.null, logical(1)))) stop("A lane input is missing.")

      parent <- jsonlite::read_json(
        inputs$parent_result_json,
        simplifyVector = TRUE
      )

      independent_path <- spec$protein_traces_independent_rds %||% parent$source_artifacts$protein_traces_independent_rds
      if (is.null(independent_path)) stop("Each lane requires its saved independent protein artifact.")

      inputs$protein_traces_independent_rds <- .complexome_normalize_path(
        independent_path,
        base = project_root,
        must_work = TRUE
      )

      condition <- spec$condition
      if (length(condition) != 1L || !nzchar(condition) ||
        !identical(parent$profile_source$condition %||% parent$condition, condition)) {
        stop("Each lane requires its parent's explicit native condition.")
      }

      inputs$profiles <- .complexome_normalize_path(
        parent$profile_source$path,
        base = project_root,
        must_work = TRUE
      )

      headers <- names(data.table::fread(inputs$profiles, nrows = 0L))

      columns <- grep(
        "^[^|]+\\|[1-9][0-9]*$",
        headers,
        value = TRUE
      )
      if (!length(columns)) stop("Native profile columns are missing.")

      profiles <- data.table::fread(
        inputs$profiles,
        drop = columns
      )
      if (!all(c("Viewer_ID", "feature_type") %in% names(profiles))) stop("Saved profile identities are missing.")
      profiles[, protein_id := minimal_viewer_profile_protein_id(.SD, "Viewer_ID")]

      parents <- profiles[feature_type == "protein"]
      if (!nrow(parents) || any(parents$Viewer_ID != parents$protein_id) || anyDuplicated(parents$Viewer_ID)) {
        stop("Independent parent profiles require unique bare protein identifiers.")
      }
      list(
        condition = condition,
        parent_run_id = parent$run_id,
        inputs = inputs,
        columns = columns,
        parents = parents,
        reuse_stat_ids = profiles[feature_type == "peptide" |
          (feature_type == "proteoform" & Viewer_ID != protein_id), unique(Viewer_ID)],
        reuse_group_ids = profiles[feature_type == "proteoform" & Viewer_ID != protein_id, unique(Viewer_ID)],
        diagnostic_reuse_ids = profiles[protein_id %chin% diagnostics, unique(Viewer_ID)]
      )
    }
  )

  conditions <- vapply(
    lanes,
    `[[`,
    character(1),
    "condition"
  )

  profile_columns <- unlist(
    lapply(lanes, `[[`, "columns"),
    use.names = FALSE
  )
  if (anyDuplicated(conditions) || anyDuplicated(profile_columns)) stop("Lane conditions and fraction columns must be unique.")

  dir.create(
    dirname(output_dir),
    recursive = TRUE,
    showWarnings = FALSE
  )
  if (!dir.create(output_dir, showWarnings = FALSE)) stop("Cannot reserve output directory.")

  reports <- file.path(
    output_dir,
    "reports"
  )

  staging <- file.path(
    output_dir,
    ".artifacts-staging"
  )
  dir.create(reports)
  dir.create(staging)

  stats_path <- file.path(
    staging,
    "profile_point_stats.tsv"
  )

  evidence_path <- file.path(
    staging,
    "profile_peptide_evidence.tsv"
  )

  stats_columns <- c(
    "profile_id",
    "profile_col",
    "n_identified_peptides",
    "raw_intensity",
    "normalized_intensity",
    "profile_intensity",
    "entity_key"
  )

  evidence_columns <- c(
    "profile_id",
    "profile_index",
    "peptide_id",
    "peptide_sequence",
    "modified_sequence",
    "raw_intensity",
    "normalized_intensity",
    "q_value",
    "profile_column",
    "entity_key"
  )

  provenance_path <- file.path(
    reports,
    "run_provenance.json"
  )

  scratch_directories <- character()

  cleanup_scratch <- function(path) {
    if (!dir.exists(path)) return(invisible(NULL))

    resolved <- .complexome_normalize_path(
      path,
      must_work = TRUE
    )
    if (!.complexome_path_within(resolved, tempdir()) ||
      !startsWith(basename(resolved), "complexome_full_evidence_")) {
      stop("Scratch cleanup target is outside the owned temporary namespace.")
    }
    unlink(
      resolved,
      recursive = TRUE
    )
  }
  on.exit(
    for (path in scratch_directories) cleanup_scratch(path),
    add = TRUE
  )

  provenance <- list(
    schema_version = "complexome-full-profile-evidence-v1",
    run_id = recipe$run_id,
    run_kind = "saved_profile_evidence_derivation",
    status = "running",
    started_at = .complexome_now(),
    invocation = commandArgs(),
    parent_run_ids = vapply(lanes, `[[`, character(1), "parent_run_id"),
    scope = "Complete native-lane protein and retained-group fraction evidence plus retained peptide point statistics",
    membership_policy = "Independent protein support uses actual retained pre-calling trace IDs; peptide and retained-group statistics/evidence reuse the frozen canonical source.",
    point_statistics_policy = "Raw/normalized totals sum eligible measured peptide support. Canonical parent profile_intensity comes from the saved independent protein artifact. The normal portal producer joins every profile intensity from its exported profiles.",
    scratch_policy = "Owned temporary local files hold bounded protein buckets and are removed after processing each lane.",
    actual_stages = character(),
    lanes = list(),
    warnings = character(),
    runtime = list(pid = Sys.getpid(), R = R.version.string, packages = .complexome_package_versions())
  )

  provenance$runtime$packages[required] <- lapply(
    required,
    function(package) as.character(utils::packageVersion(package))
  )
  .complexome_write_json(
    provenance,
    provenance_path
  )

  hash_records <- function(paths) lapply(
    paths,
    function(path) list(
      path = path,
      size_bytes = unname(file.info(path)$size),
      sha256 = .complexome_hash_file(path)
    )
  )

  write_manifest <- function(status) {
    path <- file.path(
      reports,
      "run_artifact_manifest.json"
    )

    files <- list.files(
      output_dir,
      recursive = TRUE,
      full.names = TRUE,
      all.files = TRUE,
      no.. = TRUE
    )

    files <- files[files != path]
    .complexome_write_json(
      list(run_id = recipe$run_id, status = status, artifacts = hash_records(files)),
      path
    )
  }

  append_rows <- function(table, path, columns) {
    if (!nrow(table)) return(invisible(NULL))
    if (!all(columns %in% names(table))) stop("Sidecar columns are missing.")
    data.table::fwrite(
      table[, ..columns],
      path,
      sep = "\t",
      append = file.exists(path),
      na = "NA"
    )
  }

  counts <- c(
    point_statistics = 0,
    peptide_evidence = 0
  )

  reused_group_support <- stats::setNames(
    lapply(
      lanes,
      function(lane) list(
        statistics = character(),
        evidence = character()
      )
    ),
    conditions
  )

  tryCatch(
    withCallingHandlers(
      {
        input_paths <- unique(
          c(
            recipe_path,
            source_manifest_path,
            unlist(old_paths, use.names = FALSE),
            unlist(lapply(lanes, `[[`, "inputs"), use.names = FALSE)
          )
        )

        provenance$inputs <- hash_records(input_paths)
        for (index in seq_along(old_paths)) {
          relative <- source_manifest$canonical_tables[[names(old_paths)[[index]]]]

          declared <- source_manifest$checksums[[relative]]

          actual <- provenance$inputs[[match(old_paths[[index]], input_paths)]]$sha256
          if (!is.null(declared) && !identical(declared, paste0("sha256:", actual))) {
            stop(
              "Frozen canonical evidence checksum mismatch: ",
              relative
            )
          }
        }

        provenance$source <- list(
          repository = repository_root,
          commit = .complexome_git_commit(repository_root)
        )

        git <- Sys.which("git")

        provenance$source$git_status_exit <- suppressWarnings(
          system2(
            git,
            c("-C", shQuote(repository_root), "status", "--porcelain", "--untracked-files=normal"),
            stdout = file.path(reports, "source_git_status.txt"),
            stderr = file.path(reports, "git_status_stderr.txt")
          )
        )

        provenance$source$git_patch_exit <- suppressWarnings(
          system2(
            git,
            c("-C", shQuote(repository_root), "diff", "--binary", "HEAD"),
            stdout = file.path(reports, "source_dirty.patch"),
            stderr = file.path(reports, "git_patch_stderr.txt")
          )
        )

        provenance$source$dirty <- if (identical(provenance$source$git_status_exit, 0L)) {
          length(readLines(file.path(reports, "source_git_status.txt"), warn = FALSE)) > 0L
        } else NULL

        provenance$source$tracked_dirty <- if (identical(provenance$source$git_patch_exit, 0L)) {
          file.info(file.path(reports, "source_dirty.patch"))$size > 0
        } else NULL

        snapshot_files <- c(
          source_files,
          "scripts/build_full_profile_evidence.R"
        )
        for (relative in snapshot_files) {
          destination <- file.path(
            reports,
            "source_snapshot",
            relative
          )
          dir.create(
            dirname(destination),
            recursive = TRUE,
            showWarnings = FALSE
          )
          if (!file.copy(file.path(repository_root, relative), destination)) stop("Cannot snapshot source: ", relative)
        }
        file.copy(
          recipe_path,
          file.path(reports, "submitted_recipe.yaml")
        )
        yaml::write_yaml(
          c(recipe, list(resolved_inputs = lapply(lanes, `[[`, "inputs"))),
          file.path(reports, "resolved_recipe.yaml")
        )
        writeLines(
          capture.output(sessionInfo()),
          file.path(reports, "session_info.txt")
        )

        for (table_name in names(old_paths)) {
          provenance$current_stage <- paste0(
            "reuse_",
            table_name
          )
          .complexome_write_json(
            provenance,
            provenance_path
          )

          dataset <- arrow::open_dataset(old_paths[[table_name]])

          reader <- arrow::Scanner$create(
            dataset,
            batch_size = chunk_size,
            use_threads = FALSE
          )$ToRecordBatchReader()

          read_rows <- 0

          kept_rows <- 0
          repeat {
            batch <- reader$read_next_batch()
            if (is.null(batch)) break

            table <- data.table::as.data.table(as.data.frame(batch))

            read_rows <- read_rows + nrow(table)
            if (!all(c("profile_id", "profile_column") %in% names(table))) stop("Frozen evidence lacks native coordinates.")
            if (any(!table$profile_column %chin% profile_columns)) stop("Frozen evidence has fractions outside the selected native axes.")
            for (lane in lanes) {
              selected <- table[profile_id %chin% lane$reuse_stat_ids & profile_column %chin% lane$columns]
              if (!nrow(selected)) next
              if (table_name == "profile_point_stats") {
                data.table::setnames(
                  selected,
                  "profile_column",
                  "profile_col"
                )
                if (!"profile_intensity" %in% names(selected)) selected[, profile_intensity := NA_real_]
                append_rows(
                  selected,
                  stats_path,
                  stats_columns
                )

                reused_group_support[[lane$condition]]$statistics <- union(
                  reused_group_support[[lane$condition]]$statistics,
                  intersect(selected$profile_id, lane$reuse_group_ids)
                )
                append_rows(
                  selected[profile_id %chin% lane$diagnostic_reuse_ids],
                  file.path(staging, "diagnostic_point_stats.tsv"),
                  stats_columns
                )

                counts[["point_statistics"]] <- counts[["point_statistics"]] + nrow(selected)
              } else {
                if (any(selected$profile_index != match(selected$profile_column, profile_columns))) {
                  stop("Frozen split evidence disagrees with its native fraction column.")
                }
                append_rows(
                  selected,
                  evidence_path,
                  evidence_columns
                )

                reused_group_support[[lane$condition]]$evidence <- union(
                  reused_group_support[[lane$condition]]$evidence,
                  intersect(selected$profile_id, lane$reuse_group_ids)
                )
                append_rows(
                  selected[profile_id %chin% lane$diagnostic_reuse_ids],
                  file.path(staging, "diagnostic_peptide_evidence.tsv"),
                  evidence_columns
                )

                counts[["peptide_evidence"]] <- counts[["peptide_evidence"]] + nrow(selected)
              }

              kept_rows <- kept_rows + nrow(selected)
            }
          }
          reader$Close()

          provenance[[paste0("reused_", table_name)]] <- list(
            source_rows = read_rows,
            retained_rows = kept_rows
          )

          provenance$actual_stages <- c(
            provenance$actual_stages,
            paste0("reuse_", table_name)
          )
          rm(
            dataset,
            reader,
            table,
            batch
          )
          invisible(gc())
        }

        for (lane in lanes) {
          provenance$current_stage <- paste0(
            "derive_independent_parent_support_",
            lane$condition
          )
          .complexome_write_json(
            provenance,
            provenance_path
          )

          saved <- readRDS(lane$inputs$pre_call_peptides_rds)
          if (!inherits(saved, "tracesList") || length(saved) != 1L) stop("Pre-calling membership requires one native tracesList lane.")

          annotation <- data.table::as.data.table(saved[[1L]]$trace_annotation)
          if (!all(c("id", "protein_id") %in% names(annotation))) stop("Pre-calling peptide membership is missing.")

          retained_ids <- as.character(saved[[1L]]$traces$id)

          membership <- unique(annotation[id %chin% retained_ids & protein_id %chin% lane$parents$protein_id, .(protein_id, peptide_id = id)])
          if (!nrow(membership)) stop("Independent parents have no retained pre-calling membership.")

          label_columns <- intersect(
            c("id", "protein_id", "peptide_sequence", "modified_sequence"),
            names(annotation)
          )

          pre_labels <- unique(annotation[id %chin% retained_ids, ..label_columns])
          data.table::setnames(
            pre_labels,
            "id",
            "peptide_id"
          )
          rm(
            saved,
            annotation,
            retained_ids
          )
          invisible(gc())

          independent <- readRDS(lane$inputs$protein_traces_independent_rds)
          if (!inherits(independent, "tracesList") || length(independent) != 1L) {
            stop("Independent protein abundance requires one native tracesList lane.")
          }

          native_values <- data.table::as.data.table(independent[[1L]]$traces)

          fraction_keys <- sub(
            "^[^|]+\\|",
            "",
            lane$columns
          )
          if (!all(fraction_keys %in% names(native_values)) ||
            any(!lane$parents$Viewer_ID %chin% native_values$id) || anyDuplicated(native_values$id)) {
            stop("Independent protein IDs or native fractions disagree with the parent export.")
          }

          parent_values <- as.matrix(native_values[, ..fraction_keys])

          parent_ids <- as.character(native_values$id)
          rm(
            independent,
            native_values
          )
          data.table::setkey(
            membership,
            protein_id,
            peptide_id
          )

          membership_receipt <- data.table::copy(membership)
          membership_receipt[, condition := lane$condition]
          data.table::fwrite(
            membership_receipt,
            file.path(staging, "independent_parent_memberships.tsv"),
            sep = "\t",
            append = file.exists(file.path(staging, "independent_parent_memberships.tsv"))
          )
          rm(membership_receipt)

          scratch <- tempfile(paste0("complexome_full_evidence_", lane$condition, "_"))
          if (!dir.create(scratch)) stop("Cannot create local evidence scratch directory.")

          scratch_directories <- c(
            scratch_directories,
            scratch
          )

          provenance$active_scratch_directory <- scratch
          .complexome_write_json(
            provenance,
            provenance_path
          )

          protein_ids <- unique(membership$protein_id)

          protein_buckets <- minimal_viewer_peptide_evidence_bucket(
            protein_ids,
            bucket_count
          )

          bucket_paths <- file.path(
            scratch,
            sprintf("bucket-%03d.tsv", seq_len(bucket_count) - 1L)
          )

          source_rows <- 0

          retained_rows <- 0

          callback <- readr::SideEffectChunkCallback$new(
            function(chunk, position) {
              if (nrow(readr::problems(chunk))) stop("Normalized source contains malformed TSV rows.")

              source_rows <<- source_rows + nrow(chunk)

              chunk <- data.table::as.data.table(chunk)
              if (!all(c("protein_id", "peptide_id", "profile_col", "condition") %in% names(chunk))) stop("Normalized source columns are missing.")
              if (any(is.na(chunk$condition) | chunk$condition != lane$condition) || any(!chunk$profile_col %chin% lane$columns)) {
                stop("Normalized source has a different condition or native fraction axis.")
              }

              selected <- chunk[membership, on = .(protein_id, peptide_id), nomatch = 0L]
              if (!nrow(selected)) return(invisible(NULL))

              retained_rows <<- retained_rows + nrow(selected)

              selected_buckets <- protein_buckets[match(selected$protein_id, protein_ids)]
              for (bucket in unique(selected_buckets)) {
                path <- bucket_paths[[bucket + 1L]]
                data.table::fwrite(
                  selected[selected_buckets == bucket],
                  path,
                  sep = "\t",
                  append = file.exists(path)
                )
              }
            }
          )
          readr::read_tsv_chunked(
            lane$inputs$normalized_long_tsv_gz,
            callback,
            chunk_size = chunk_size,
            col_types = readr::cols(.default = readr::col_character()),
            progress = FALSE
          )
          if (!retained_rows) stop("No measured normalized rows match independent protein membership.")

          map <- data.table::fread(lane$inputs$peptide_map_tsv)

          map_label_columns <- intersect(
            c("protein_id", "peptide_id", "peptide_sequence", "modified_sequence"),
            names(map)
          )

          map <- unique(data.table::rbindlist(list(pre_labels, map[, ..map_label_columns]), use.names = TRUE, fill = TRUE))

          supported_parents <- character()

          lane_counts <- c(
            point_statistics = 0,
            peptide_evidence = 0
          )
          for (bucket in which(file.exists(bucket_paths))) {
            ids <- protein_ids[protein_buckets == bucket - 1L]

            refs <- lane$parents[protein_id %chin% ids]

            labels <- map[protein_id %chin% ids]

            stats <- minimal_viewer_build_point_stats(
              bucket_paths[[bucket]],
              refs,
              id_col = "Viewer_ID"
            )

            evidence <- minimal_viewer_build_peptide_evidence(
              bucket_paths[[bucket]],
              refs,
              peptide_map_dt = labels,
              id_col = "Viewer_ID",
              profile_cols = lane$columns
            )
            if (anyDuplicated(stats[, .(profile_id, profile_col)]) ||
              anyDuplicated(evidence[, .(profile_id, profile_index, peptide_id)])) {
              stop("Derived independent parent sidecars contain ambiguous keys.")
            }
            stats[, profile_intensity := parent_values[cbind(
                  match(profile_id, parent_ids),
                  match(profile_col, lane$columns)
            )]]
            stats[, entity_key := paste0("protein::", profile_id)]
            evidence[, profile_column := lane$columns[profile_index]]
            evidence[, profile_index := match(profile_column, profile_columns)]
            evidence[, entity_key := paste0("protein::", profile_id)]
            append_rows(
              stats,
              stats_path,
              stats_columns
            )
            append_rows(
              evidence,
              evidence_path,
              evidence_columns
            )
            append_rows(
              stats[profile_id %chin% diagnostics],
              file.path(staging, "diagnostic_point_stats.tsv"),
              stats_columns
            )
            append_rows(
              evidence[profile_id %chin% diagnostics],
              file.path(staging, "diagnostic_peptide_evidence.tsv"),
              evidence_columns
            )

            supported_parents <- union(
              supported_parents,
              stats$profile_id
            )

            lane_counts <- lane_counts + c(nrow(stats), nrow(evidence))
            unlink(bucket_paths[[bucket]])
            rm(
              stats,
              evidence,
              refs,
              labels
            )
            invisible(gc())
          }

          counts <- counts + lane_counts

          provenance$lanes[[lane$condition]] <- list(
            parent_run_id = lane$parent_run_id,
            n_parent_profiles = nrow(lane$parents),
            n_supported_parents = length(supported_parents),
            parents_without_measured_support = setdiff(lane$parents$Viewer_ID, supported_parents),
            n_eligible_memberships = nrow(membership),
            normalized_source_rows = source_rows,
            eligible_source_rows = retained_rows,
            derived_rows = as.list(lane_counts),
            scratch_directory = scratch,
            n_retained_group_profiles = length(lane$reuse_group_ids),
            retained_groups_with_statistics = reused_group_support[[lane$condition]]$statistics,
            retained_groups_with_evidence = reused_group_support[[lane$condition]]$evidence,
            retained_groups_without_statistics = setdiff(lane$reuse_group_ids, reused_group_support[[lane$condition]]$statistics),
            retained_groups_without_evidence = setdiff(lane$reuse_group_ids, reused_group_support[[lane$condition]]$evidence),
            diagnostic_parents_with_support = intersect(diagnostics, supported_parents)
          )
          cleanup_scratch(scratch)

          provenance$active_scratch_directory <- NULL

          provenance$actual_stages <- c(
            provenance$actual_stages,
            provenance$current_stage
          )
          rm(
            map,
            membership,
            callback,
            parent_values,
            parent_ids,
            pre_labels
          )
          invisible(gc())
        }
        if (!all(counts > 0)) stop("Complete sidecars must both contain rows.")
        for (input in provenance$inputs) {
          if (!identical(.complexome_hash_file(input$path), input$sha256)) stop("Source input changed: ", input$path)
        }

        final <- file.path(
          output_dir,
          "artifacts"
        )
        if (!file.rename(staging, final)) stop("Cannot publish complete evidence artifacts.")

        result <- list(
          run_id = recipe$run_id,
          parent_run_ids = provenance$parent_run_ids,
          profile_point_stats_tsv = file.path(final, "profile_point_stats.tsv"),
          fraction_peptide_evidence_tsv = file.path(final, "profile_peptide_evidence.tsv"),
          rows = as.list(counts),
          profile_columns = profile_columns
        )
        .complexome_write_json(
          result,
          file.path(output_dir, "result.json")
        )

        provenance$status <- "complete"

        provenance$finished_at <- .complexome_now()

        provenance$rows <- as.list(counts)
        .complexome_write_json(
          provenance,
          provenance_path
        )
        writeLines(
          provenance$warnings,
          file.path(reports, "warnings.txt")
        )
        write_manifest("complete")
        message(
          "Completed full saved-profile evidence: ",
          output_dir
        )
        invisible(result)
      },
      warning = function(warning) {
        provenance$warnings <<- unique(c(provenance$warnings, conditionMessage(warning)))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error) {
      provenance$status <- "failed"

      provenance$finished_at <- .complexome_now()

      provenance$error <- conditionMessage(error)
      .complexome_write_json(
        provenance,
        provenance_path
      )
      writeLines(
        provenance$warnings,
        file.path(reports, "warnings.txt")
      )
      write_manifest("failed")
      stop(error)
    }
  )
}

if (sys.nframe() == 0L) {
  arguments <- commandArgs(trailingOnly = TRUE)
  if (length(arguments) != 2L || arguments[[1L]] != "--recipe") {
    stop("Usage: Rscript scripts/build_full_profile_evidence.R --recipe PATH")
  }

  executable <- grep(
    "^--file=",
    commandArgs(),
    value = TRUE
  )[[1L]]

  repository <- dirname(dirname(normalizePath(sub("^--file=", "", executable), winslash = "/", mustWork = TRUE)))
  build_full_profile_evidence(
    arguments[[2L]],
    repository
  )
}

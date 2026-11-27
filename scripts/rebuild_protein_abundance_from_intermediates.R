#!/usr/bin/env Rscript

# Derive protein summaries from immutable lane intermediates. Each invocation
# publishes one fresh namespace and retains the saved proteoform quantification.

rebuild_protein_abundance <- function(recipe_path, repository_root) {
  required <- c("CCprofiler", "data.table", "digest", "jsonlite", "readr", "yaml")

  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]

  if (length(missing)) {
    stop("Missing packages: ", paste(missing, collapse = ", "), call. = FALSE)
  }

  repository_root <- normalizePath(repository_root, winslash = "/", mustWork = TRUE)

  source_files <- c(
    "R/constants.R", "R/runtime.R", "R/config.R", "R/provenance.R",
    "main/support_scripts/pipeline_utils.R",
    "main/support_scripts/output_contracts.R"
  )

  for (relative in source_files) {
    source(file.path(repository_root, relative), local = environment())
  }

  source_files <- unique(c(source_files, file.path("main/support_scripts", utility_module_files)))

  recipe_path <- .complexome_normalize_path(recipe_path, must_work = TRUE)

  recipe <- yaml::read_yaml(recipe_path)

  required_fields <- c(
    "run_id", "project_root", "output_dir", "source_config",
    "pre_call_peptides_rds", "post_call_peptides_rds", "proteoform_traces_rds",
    "condition", "parent_run_id"
  )

  for (field in required_fields) {
    value <- recipe[[field]]

    if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value)) {
      stop("Recipe requires a nonempty scalar ", field, ".", call. = FALSE)
    }
  }

  viewer_peptides <- recipe$viewer_peptides_rds

  if (!is.null(viewer_peptides) &&
      (!is.character(viewer_peptides) || length(viewer_peptides) != 1L ||
        is.na(viewer_peptides) || !nzchar(viewer_peptides))) {
    stop("viewer_peptides_rds must be a nonempty scalar path when supplied.", call. = FALSE)
  }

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
      !identical(basename(output_dir), recipe$run_id) ||
      file.exists(output_dir)) {
    stop("output_dir must be a fresh project directory ending in run_id.", call. = FALSE)
  }

  input_keys <- c(
    "source_config", "pre_call_peptides_rds", "post_call_peptides_rds",
    "proteoform_traces_rds", "protein_annotation", "viewer_peptides_rds"
  )

  input_paths <- lapply(recipe[intersect(input_keys, names(recipe))], function(path) {
    .complexome_normalize_path(path, base = project_root, must_work = TRUE)
  })

  viewer_peptide_path <- input_paths$viewer_peptides_rds %||% input_paths$post_call_peptides_rds

  viewer_peptide_source <- if (is.null(input_paths$viewer_peptides_rds)) {
    "post_call_peptides_rds"
  } else {
    "viewer_peptides_rds"
  }

  viewer_peptide_scope <- if (identical(viewer_peptide_source, "viewer_peptides_rds")) {
    "Peptide rows retain the explicit saved viewer peptide pool."
  } else {
    "Peptide rows are limited to the saved post-calling peptide pool (legacy recipe fallback)."
  }

  source_cfg <- .complexome_read_config_tree(input_paths$source_config)

  template_path <- file.path(repository_root, "main/config/pipeline_config_template.yaml")

  cfg <- merge_recursive(yaml::read_yaml(template_path), source_cfg)

  if (identical(cfg$data_viewer$entity_level, "protein")) {
    stop("This paired-profile rebuild requires a proteoform-aware source config.", call. = FALSE)
  }

  quantification <- merge_recursive(
    list(
      topN = cfg$protein_level_quantification$topN %||% cfg$protein_quantification$topN %||% 4,
      keep_less = cfg$protein_level_quantification$keep_less %||% cfg$protein_quantification$keep_less %||% TRUE,
      rm_decoys = cfg$protein_level_quantification$rm_decoys %||% cfg$protein_quantification$rm_decoys %||% TRUE
    ),
    recipe$quantification %||% list()
  )

  if (!is.numeric(quantification$topN) || length(quantification$topN) != 1L ||
      !is.finite(quantification$topN) || quantification$topN < 1 ||
      quantification$topN != as.integer(quantification$topN) ||
      !is.logical(quantification$keep_less) || length(quantification$keep_less) != 1L ||
      is.na(quantification$keep_less) || !is.logical(quantification$rm_decoys) ||
      length(quantification$rm_decoys) != 1L || is.na(quantification$rm_decoys)) {
    stop("quantification requires integer topN >= 1 and logical keep_less/rm_decoys.", call. = FALSE)
  }

  cfg$protein_level_quantification <- merge_recursive(
    cfg$protein_level_quantification,
    quantification
  )

  # Reserve the identity before reading large scientific inputs. Partial work
  # remains inside this namespace with a failed or running provenance receipt.
  dir.create(dirname(output_dir), recursive = TRUE, showWarnings = FALSE)

  if (!dir.create(output_dir, showWarnings = FALSE)) {
    stop("Could not reserve fresh output_dir: ", output_dir, call. = FALSE)
  }

  reports_dir <- file.path(output_dir, "reports")

  staging_dir <- file.path(output_dir, ".artifacts-staging")

  final_dir <- file.path(output_dir, "artifacts")

  dir.create(reports_dir)

  dir.create(staging_dir)

  dir.create(file.path(staging_dir, "rds"))

  provenance_path <- file.path(reports_dir, "run_provenance.json")

  provenance <- list(
    schema_version = "complexome-abundance-rebuild-provenance-v1",
    run_id = recipe$run_id,
    parent_run_id = recipe$parent_run_id,
    run_kind = "protein_abundance_derivation",
    condition = recipe$condition,
    status = "running",
    started_at = .complexome_now(),
    command = commandArgs(),
    actual_stages = character(),
    warning_count = 0L,
    quantification = quantification,
    independent_protein_source = "pre_call_peptides_rds",
    post_calling_protein_source = "post_call_peptides_rds",
    viewer_peptide_source = list(
      recipe_key = viewer_peptide_source,
      path = viewer_peptide_path,
      scope = viewer_peptide_scope
    ),
    proteoform_source_policy = "byte-identical copy of supplied quantified proteoform RDS",
    evidence_policy = paste(
      "Existing optional evidence sidecars are retained by the downstream export recipe.",
      "New parent profiles need independent evidence coverage verification."
    ),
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

  write_artifact_manifest <- function(status) {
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

    manifest <- list(
      schema_version = "complexome-abundance-rebuild-artifacts-v1",
      run_id = recipe$run_id,
      status = status,
      artifacts = lapply(files, function(path) {
        list(
          relative_path = .complexome_relative_path(path, output_dir),
          size_bytes = unname(file.info(path)$size),
          sha256 = .complexome_hash_file(path)
        )
      })
    )

    write_receipt(manifest, manifest_path)
  }

  write_receipt(provenance, provenance_path)

  warnings_path <- file.path(reports_dir, "warnings.txt")

  warnings_connection <- file(warnings_path, open = "wt")

  on.exit(close(warnings_connection), add = TRUE)

  tryCatch(withCallingHandlers({
    if (identical(viewer_peptide_source, "post_call_peptides_rds")) {
      warning(
        "viewer_peptides_rds was omitted. ",
        viewer_peptide_scope,
        call. = FALSE
      )
    }

    # Include every inherited YAML, the submitted recipe and executable source.
    config_paths <- c(recipe_path, template_path)

    current <- input_paths$source_config

    repeat {
      config_paths <- c(config_paths, current)

      parent <- yaml::read_yaml(current)$extends

      if (is.null(parent)) break

      current <- .complexome_normalize_path(parent, base = dirname(current), must_work = TRUE)
    }

    all_inputs <- unique(c(unlist(input_paths, use.names = FALSE), config_paths))

    provenance$inputs <- lapply(all_inputs, function(path) {
      list(
        path = path,
        size_bytes = unname(file.info(path)$size),
        sha256 = .complexome_hash_file(path)
      )
    })

    config_source_dir <- file.path(reports_dir, "config_sources")

    dir.create(config_source_dir)

    for (index in seq_along(config_paths)) {
      target <- file.path(config_source_dir, paste0(index, "-", basename(config_paths[[index]])))

      if (!file.copy(config_paths[[index]], target)) {
        stop("Cannot snapshot configuration: ", config_paths[[index]])
      }
    }

    snapshot_dir <- file.path(reports_dir, "source_snapshot")

    for (relative in c(source_files, "scripts/rebuild_protein_abundance_from_intermediates.R")) {
      target <- file.path(snapshot_dir, relative)

      dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)

      if (!file.copy(file.path(repository_root, relative), target)) {
        stop("Cannot snapshot source: ", relative)
      }
    }

    git <- Sys.which("git")

    patch_path <- file.path(reports_dir, "source_dirty.patch")

    git_status <- if (nzchar(git)) suppressWarnings(system2(
      git,
      c("-C", shQuote(repository_root), "diff", "--binary", "HEAD"),
      stdout = patch_path,
      stderr = file.path(reports_dir, "git_snapshot_stderr.txt")
    )) else NA_integer_

    status_path <- file.path(reports_dir, "source_git_status.txt")

    porcelain_status <- if (nzchar(git)) suppressWarnings(system2(
      git,
      c("-C", shQuote(repository_root), "status", "--porcelain", "--untracked-files=normal"),
      stdout = status_path,
      stderr = file.path(reports_dir, "git_status_stderr.txt")
    )) else NA_integer_

    tracked_dirty <- if (identical(git_status, 0L)) file.info(patch_path)$size > 0 else NULL

    source_dirty <- if (identical(porcelain_status, 0L)) {
      length(readLines(status_path, warn = FALSE)) > 0L
    } else if (isTRUE(tracked_dirty)) TRUE else NULL

    provenance$source <- list(
      repository = repository_root,
      commit = .complexome_git_commit(repository_root),
      dirty_patch_status = git_status,
      porcelain_status = porcelain_status,
      tracked_dirty = tracked_dirty,
      dirty = source_dirty,
      git_status_snapshot = "reports/source_git_status.txt",
      consumed_source_snapshot = "reports/source_snapshot",
      snapshot_policy = "Exact consumed source includes files absent from the Git diff."
    )

    file.copy(recipe_path, file.path(reports_dir, "submitted_recipe.yaml"))

    file.copy(input_paths$source_config, file.path(reports_dir, "submitted_pipeline_config.yaml"))

    yaml::write_yaml(cfg, file.path(reports_dir, "resolved_source_config.yaml"))

    yaml::write_yaml(
      c(recipe, list(resolved_quantification = quantification, resolved_inputs = input_paths)),
      file.path(reports_dir, "resolved_rebuild_recipe.yaml")
    )

    writeLines(capture.output(sessionInfo()), file.path(reports_dir, "session_info.txt"))

    set.seed(cfg$runtime$seed %||% 1)

    same_fraction_axis <- function(left, right, compare_quantification_qc = TRUE) {
      left_annotation <- as.data.frame(left$fraction_annotation)

      right_annotation <- as.data.frame(right$fraction_annotation)

      if (!compare_quantification_qc) {
        # These CCprofiler diagnostics describe the peptide pool. They can
        # legitimately differ before and after discovery on the same lane.
        quantification_qc <- c(
          "missingValues", "nrIds", "intensitySum",
          "loessResiduals", "loessResidualsIdCounts"
        )

        left_annotation <- left_annotation[, setdiff(names(left_annotation), quantification_qc), drop = FALSE]

        right_annotation <- right_annotation[, setdiff(names(right_annotation), quantification_qc), drop = FALSE]
      }

      identical(setdiff(names(left$traces), "id"), setdiff(names(right$traces), "id")) &&
        isTRUE(all.equal(
          left_annotation,
          right_annotation,
          check.attributes = FALSE,
          tolerance = 0
        ))
    }

    quantify_saved <- function(path, output_name, stage) {
      provenance$current_stage <<- stage

      write_receipt(provenance, provenance_path)

      traces <- readRDS(path)

      if (!inherits(traces, "tracesList") || length(traces) != 1L) {
        stop("Each invocation requires one saved lane in a tracesList: ", path)
      }

      quantified <- quantify_protein_traces(
        traces = data.table::copy(traces),
        cfg = cfg
      )

      if (!same_fraction_axis(quantified[[1]], traces[[1]])) {
        stop("Protein quantification changed the source fraction annotation.")
      }

      saveRDS(quantified, file.path(staging_dir, "rds", output_name))

      provenance$actual_stages <<- c(provenance$actual_stages, stage)

      write_receipt(provenance, provenance_path)

      quantified
    }

    independent <- quantify_saved(
      input_paths$pre_call_peptides_rds,
      "protein_traces_independent.rds",
      "quantify_protein_independent"
    )

    post_calling <- quantify_saved(
      input_paths$post_call_peptides_rds,
      "protein_traces_list.rds",
      "quantify_protein_post_calling"
    )

    if (!identical(names(post_calling), names(independent)) ||
        !same_fraction_axis(post_calling[[1]], independent[[1]], compare_quantification_qc = FALSE)) {
      stop("Saved pre-call and post-call protein artifacts must describe the same lane axis.")
    }

    rm(post_calling)

    invisible(gc())

    peptides <- readRDS(viewer_peptide_path)

    proteoforms <- readRDS(input_paths$proteoform_traces_rds)

    if (!inherits(peptides, "tracesList") || length(peptides) != 1L ||
        !identical(names(peptides), names(independent)) ||
        !identical(names(peptides), names(proteoforms)) || length(peptides) != 1L ||
        !same_fraction_axis(peptides[[1]], proteoforms[[1]], compare_quantification_qc = FALSE) ||
        !same_fraction_axis(peptides[[1]], independent[[1]], compare_quantification_qc = FALSE)) {
      stop("Saved viewer peptides, independent proteins and proteoforms must describe the same lane axis.")
    }

    provenance$n_viewer_peptides <- nrow(peptides[[1]]$traces)

    if (!file.copy(input_paths$proteoform_traces_rds, file.path(staging_dir, "rds", "proteoform_traces_list.rds"))) {
      stop("Cannot preserve source proteoform artifact.")
    }

    cfg$root_dir <- project_root

    cfg$viewer$output_dir <- file.path(staging_dir, "viewer")

    cfg$viewer$output_subdir <- NULL

    cfg$viewer$enabled <- TRUE

    cfg$viewer$write_combined_table <- TRUE

    cfg$viewer$metadata$comments <- paste(
      cfg$viewer$metadata$comments %||% "",
      "Protein rows use independent pre-calling protein_id top-N quantification.",
      "Proteoform rows retain the supplied post-calling quantification.",
      viewer_peptide_scope
    )

    provenance$current_stage <- "terminal_exports"

    write_receipt(provenance, provenance_path)

    yaml::write_yaml(cfg, file.path(reports_dir, "resolved_export_config.yaml"))

    exports <- write_viewer_exports(
      cfg = cfg,
      peptide_traces_list = peptides,
      proteoform_traces_list = proteoforms,
      protein_traces_list = independent,
      protein_annotation = input_paths$protein_annotation %||% NULL,
      differential_abundance = NULL
    )

    provenance$actual_stages <- c(provenance$actual_stages, "terminal_exports")

    if (is.null(exports$combined$tsv) || !file.exists(exports$combined$tsv)) {
      stop("Combined viewer profile export was not produced.")
    }

    for (input in provenance$inputs) {
      if (!identical(.complexome_hash_file(input$path), input$sha256)) {
        stop("Source input changed during derivation: ", input$path)
      }
    }

    if (!file.rename(staging_dir, final_dir)) {
      stop("Cannot atomically publish the completed artifact directory.")
    }

    result <- list(
      run_id = recipe$run_id,
      parent_run_id = recipe$parent_run_id,
      condition = recipe$condition,
      profile_source = list(
        path = file.path(final_dir, "viewer", basename(exports$combined$tsv)),
        metadata_json = file.path(final_dir, "viewer", basename(exports$combined$json)),
        condition = recipe$condition
      ),
      artifacts = list(
        protein_traces_independent = file.path(final_dir, "rds", "protein_traces_independent.rds"),
        protein_traces = file.path(final_dir, "rds", "protein_traces_list.rds"),
        proteoform_traces = file.path(final_dir, "rds", "proteoform_traces_list.rds")
      )
    )

    write_receipt(result, file.path(output_dir, "result.json"))

    stages <- data.table::data.table(stage = provenance$actual_stages, status = "complete")

    data.table::fwrite(stages, file.path(reports_dir, "stage_execution_plan.tsv"), sep = "\t")

    provenance$status <- "complete"

    provenance$finished_at <- .complexome_now()

    write_receipt(provenance, provenance_path)

    write_artifact_manifest("complete")

    message("Completed protein abundance derivation: ", output_dir)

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

    write_artifact_manifest("failed")

    stop(error)
  })
}

if (sys.nframe() == 0L) {
  arguments <- commandArgs(trailingOnly = TRUE)

  if (length(arguments) != 2L || !identical(arguments[[1]], "--recipe")) {
    stop("Usage: Rscript scripts/rebuild_protein_abundance_from_intermediates.R --recipe PATH", call. = FALSE)
  }

  executable <- grep("^--file=", commandArgs(), value = TRUE)[[1L]]

  repository <- dirname(dirname(normalizePath(sub("^--file=", "", executable), winslash = "/", mustWork = TRUE)))

  rebuild_protein_abundance(arguments[[2]], repository)
}

suppressPackageStartupMessages({
  library(data.table)
})

# Condition-specific feature and network calling.

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(x, y) {
    if (is.null(x)) y else x
  }
}

condition_feature_calling_default_config <- function() {
  list(
    enabled = TRUE,
    sample_column = "Sample_name",
    condition_column = "Condition",
    error_policy = "stop",
    output_dir = file.path("data", "output", "condition_feature_calling")
  )
}

condition_feature_calling_cfg <- function(cfg) {
  defaults <- condition_feature_calling_default_config()
  user_cfg <- cfg$condition_feature_calling %||% list()
  if (exists("merge_recursive", mode = "function")) {
    merge_recursive(defaults, user_cfg)
  } else {
    utils::modifyList(defaults, user_cfg)
  }
}

condition_feature_match_column <- function(dt, requested, candidates, label) {
  available <- names(dt)
  requested <- as.character(requested %||% "")[1]
  candidates <- unique(c(requested, candidates))
  candidates <- candidates[!is.na(candidates) & nzchar(candidates)]

  exact <- candidates[candidates %in% available]
  if (length(exact) > 0) {
    return(exact[[1]])
  }

  lower_available <- tolower(available)
  for (candidate in candidates) {
    idx <- match(tolower(candidate), lower_available)
    if (!is.na(idx)) {
      return(available[[idx]])
    }
  }

  stop(
    "Could not identify the ", label, " column in the design matrix. Tried: ",
    paste(candidates, collapse = ", "), "."
  )
}

condition_feature_normalize_design <- function(design_matrix,
                                               traces_list,
                                               sample_column = NULL,
                                               condition_column = NULL,
                                               conditions = NULL) {
  design <- copy(as.data.table(design_matrix))
  if (nrow(design) < 1) {
    stop("The design matrix is empty.")
  }

  if (!is.list(traces_list) || length(traces_list) < 1) {
    stop("`traces_list` must be a non-empty named list of replicate traces.")
  }
  trace_names <- names(traces_list)
  if (is.null(trace_names) || anyNA(trace_names) || any(!nzchar(trace_names))) {
    stop("`traces_list` must have one non-empty sample name per replicate trace.")
  }
  if (anyDuplicated(trace_names)) {
    stop("`traces_list` sample names must be unique.")
  }

  sample_col <- condition_feature_match_column(
    design,
    sample_column,
    c("Sample_name", "Sample", "sample_name", "sample"),
    "sample"
  )
  condition_col <- condition_feature_match_column(
    design,
    condition_column,
    c("Condition", "condition", "Group", "group"),
    "condition"
  )

  mapping <- unique(design[, .(
    Sample_name = as.character(get(sample_col)),
    Condition = as.character(get(condition_col))
  )])
  mapping <- mapping[
    !is.na(Sample_name) & nzchar(Sample_name) &
      !is.na(Condition) & nzchar(Condition)
  ]

  ambiguous <- mapping[, .(n_conditions = uniqueN(Condition)), by = Sample_name][n_conditions > 1]
  if (nrow(ambiguous) > 0) {
    stop(
      "Each trace sample must map to exactly one condition. Ambiguous samples: ",
      paste(ambiguous$Sample_name, collapse = ", "), "."
    )
  }

  missing_design <- setdiff(trace_names, mapping$Sample_name)
  if (length(missing_design) > 0) {
    stop(
      "The design matrix does not contain condition assignments for trace samples: ",
      paste(missing_design, collapse = ", "), "."
    )
  }

  mapping <- mapping[Sample_name %in% trace_names]
  inferred_conditions <- unique(mapping$Condition)
  requested_conditions <- as.character(conditions %||% inferred_conditions)
  requested_conditions <- unique(requested_conditions[!is.na(requested_conditions) & nzchar(requested_conditions)])
  if (length(requested_conditions) < 1) {
    stop("No non-empty conditions were found or requested.")
  }

  list(
    mapping = mapping,
    conditions = requested_conditions,
    sample_column = sample_col,
    condition_column = condition_col,
    unused_design_samples = setdiff(unique(as.character(design[[sample_col]])), trace_names)
  )
}

condition_feature_subset_traces <- function(traces_list, samples) {
  out <- traces_list[as.character(samples)]
  class(out) <- unique(c("tracesList", setdiff(class(traces_list), "tracesList")))
  out
}

condition_feature_call_supported <- function(fun, args) {
  if (!is.function(fun)) {
    stop("A condition-feature dependency is not a function.")
  }
  formal_names <- names(formals(fun))
  if (!"..." %in% formal_names) {
    args <- args[names(args) %in% formal_names]
  }
  do.call(fun, args)
}

configured_feature_finder <- function(cfg = list()) {
  parameters <- cfg$feature_finding %||% list()

  steps <- unlist(list(parameters$nups %||% 3L, parameters$ndowns %||% 3L))

  if (length(steps) != 2L || !is.numeric(steps) ||
      any(!is.finite(steps) | steps < 1 | steps != floor(steps))) {
    stop("feature_finding.nups and ndowns must be positive integers.")
  }

  namespace <- asNamespace("CCprofiler")

  finder <- get("findProteinFeatures", envir = namespace)

  if (all(steps == 3L)) return(finder)

  # Bind the detector settings in private closures, including socket workers.
  # The installed namespace and statistical/scoring functions stay shared.
  postprocess <- get("findComplexFeaturesPP", envir = namespace)

  detector_environment <- new.env(parent = environment(postprocess))

  detector_environment$findpeaks <- local({
    rising <- steps[[1L]]

    falling <- steps[[2L]]

    original <- get("findpeaks", envir = namespace)

    function(x, nups = 3, ndowns = 3, ...) {
      original(
        x = x,
        nups = rising,
        ndowns = falling,
        ...
      )
    }
  })

  environment(postprocess) <- detector_environment

  runner <- get("runSlidingWindow", envir = namespace)

  runner_environment <- new.env(parent = environment(runner))

  runner_environment$findComplexFeaturesPP <- postprocess

  environment(runner) <- runner_environment

  complex_finder <- get("findComplexFeatures", envir = namespace)

  complex_environment <- new.env(parent = environment(complex_finder))

  complex_environment$runSlidingWindow <- runner

  environment(complex_finder) <- complex_environment

  finder_environment <- new.env(parent = environment(finder))

  finder_environment$findComplexFeatures <- complex_finder

  environment(finder) <- finder_environment

  finder
}

condition_feature_ccprofiler_functions <- function(cfg = list()) {
  if (!requireNamespace("CCprofiler", quietly = TRUE)) {
    stop("Condition-specific feature calling requires the CCprofiler package.")
  }
  list(
    integrateTraceIntensities = getExportedValue("CCprofiler", "integrateTraceIntensities"),
    findProteinFeatures = configured_feature_finder(cfg),
    resolveProteoformSpecificFeatures = getExportedValue("CCprofiler", "resolveProteoformSpecificFeatures"),
    scoreFeatures = if (exists("score_features_safe", mode = "function")) {
      function(features, FDR, ...) score_features_safe(features, FDR = FDR)
    } else getExportedValue("CCprofiler", "scoreFeatures")
  )
}

condition_feature_empty_table <- function() {
  data.table(
    condition = character(),
    condition_feature_id = character()
  )
}

condition_feature_decorate_table <- function(x, condition) {
  dt <- copy(as.data.table(x %||% data.table()))
  condition_value <- as.character(condition)[1]
  if (nrow(dt) < 1) {
    for (col in setdiff(c("condition", "condition_feature_id"), names(dt))) {
      dt[, (col) := character()]
    }
    setcolorder(dt, c("condition", "condition_feature_id", setdiff(names(dt), c("condition", "condition_feature_id"))))
    return(dt[])
  }

  dt[, condition := condition_value]
  protein <- if ("protein_id" %in% names(dt)) as.character(dt$protein_id) else rep("feature", nrow(dt))
  apex <- if ("apex" %in% names(dt)) as.character(dt$apex) else rep("na", nrow(dt))
  left <- if ("left_pp" %in% names(dt)) as.character(dt$left_pp) else rep("na", nrow(dt))
  right <- if ("right_pp" %in% names(dt)) as.character(dt$right_pp) else rep("na", nrow(dt))
  dt[, condition_feature_id := paste(
    condition_value,
    protein,
    paste0("apex", apex),
    paste0(left, "-", right),
    if ("proteoform_ids" %in% names(dt)) as.character(dt$proteoform_ids) else protein,
    sep = "||"
  )]
  setcolorder(dt, c("condition", "condition_feature_id", setdiff(names(dt), c("condition", "condition_feature_id"))))
  dt[]
}

condition_feature_trace_row_count <- function(traces) {
  if (is.null(traces) || is.null(traces$trace_annotation)) {
    return(0L)
  }
  nrow(as.data.table(traces$trace_annotation))
}

condition_feature_call_one <- function(traces_list,
                                       mapping,
                                       condition,
                                       cfg,
                                       functions) {
  overrides <- cfg$feature_finding$by_condition[[condition]] %||% list()

  cfg$feature_finding <- utils::modifyList(cfg$feature_finding %||% list(), overrides)

  if (is.null(functions)) functions <- condition_feature_ccprofiler_functions(cfg)

  samples <- mapping[Condition == condition, Sample_name]
  if (length(samples) < 1) {
    empty <- condition_feature_empty_table()
    return(list(
      condition = condition,
      samples = character(),
      status = "no_samples",
      message = "No replicate traces were assigned to this condition.",
      condition_mean_trace = NULL,
      protein_features = copy(empty),
      proteoform_features = copy(empty),
      filtered_proteoform_features = copy(empty)
    ))
  }

  condition_traces <- condition_feature_subset_traces(traces_list, samples)
  if (exists("assert_matching_native_axes", mode = "function")) {
    assert_matching_native_axes(condition_traces)
  }
  condition_design <- data.table(
    Sample_name = as.character(samples),
    Condition = as.character(condition)
  )
  mean_trace <- condition_feature_call_supported(
    functions$integrateTraceIntensities,
    list(
      traces = condition_traces,
      design_matrix = condition_design,
      integrate_within = "Condition",
      min_present = 1,
      aggr_fun = "mean",
      aggr_corr_fun = "mean"
    )
  )
  if (inherits(mean_trace, "tracesList")) {
    if (condition %in% names(mean_trace)) {
      mean_trace <- mean_trace[[condition]]
    } else if (length(mean_trace) == 1) {
      mean_trace <- mean_trace[[1]]
    } else {
      stop("Condition aggregation returned more than one trace for `", condition, "`.")
    }
  }

  protein_features_raw <- condition_feature_call_supported(
    functions$findProteinFeatures,
    list(
      traces = mean_trace,
      corr_cutoff = cfg$feature_finding$corr_cutoff %||% 0.9,
      window_size = cfg$feature_finding$window_size %||% 7,
      parallelized = cfg$feature_finding$parallelized %||% TRUE,
      n_cores = cfg$feature_finding$n_cores %||% cfg$runtime$n_cores %||% 1,
      collapse_method = cfg$feature_finding$collapse_method %||% "apex_only",
      perturb_cutoff = cfg$feature_finding$perturb_cutoff %||% "5%",
      rt_height = cfg$feature_finding$rt_height %||% 1,
      smoothing_length = cfg$feature_finding$smoothing_length %||% 7,
      useRandomDecoyModel = cfg$feature_finding$useRandomDecoyModel %||% TRUE,
      quantLevel = cfg$feature_finding$quantLevel %||% "protein_id"
    )
  )
  protein_features <- condition_feature_decorate_table(protein_features_raw, condition)

  if (nrow(as.data.table(protein_features_raw %||% data.table())) < 1) {
    empty <- condition_feature_empty_table()
    return(list(
      condition = condition,
      samples = as.character(samples),
      status = "no_features",
      message = "CCprofiler did not detect a protein feature for this condition.",
      condition_mean_trace = mean_trace,
      protein_features = protein_features,
      proteoform_features = copy(empty),
      filtered_proteoform_features = copy(empty)
    ))
  }

  proteoform_features_raw <- if (isFALSE(cfg$proteoform_calling$enabled)) {
    copy(protein_features_raw)
  } else condition_feature_call_supported(
    functions$resolveProteoformSpecificFeatures,
    list(
      features = protein_features_raw,
      traces = mean_trace,
      minProteoformIntensityRatio = cfg$feature_resolution$minProteoformIntensityRatio %||% 0.1,
      perturb_cutoff = cfg$feature_resolution$perturb_cutoff %||% "5%"
    )
  )
  proteoform_features <- condition_feature_decorate_table(proteoform_features_raw, condition)

  if (nrow(as.data.table(proteoform_features_raw %||% data.table())) < 1) {
    empty <- condition_feature_empty_table()
    return(list(
      condition = condition,
      samples = as.character(samples),
      status = "no_resolved_features",
      message = "No condition feature remained after proteoform resolution.",
      condition_mean_trace = mean_trace,
      protein_features = protein_features,
      proteoform_features = proteoform_features,
      filtered_proteoform_features = copy(empty)
    ))
  }

  filtered_raw <- condition_feature_call_supported(
    functions$scoreFeatures,
    list(
      features = proteoform_features_raw,
      FDR = cfg$feature_scoring$FDR %||% 0.05,
      plot = FALSE,
      PDF = cfg$feature_scoring$PDF %||% FALSE,
      name = paste0(cfg$feature_scoring$name %||% "qvalueStats_proteoformFeaturesResolved", "_", condition)
    )
  )
  filtered <- condition_feature_decorate_table(filtered_raw, condition)

  list(
    condition = condition,
    samples = as.character(samples),
    status = if (nrow(as.data.table(filtered_raw %||% data.table())) > 0) "ok" else "no_scored_features",
    message = if (nrow(as.data.table(filtered_raw %||% data.table())) > 0) NA_character_ else "No condition feature passed CCprofiler feature scoring.",
    condition_mean_trace = mean_trace,
    protein_features = protein_features,
    proteoform_features = proteoform_features,
    filtered_proteoform_features = filtered
  )
}

condition_feature_bind <- function(by_condition, field) {
  tables <- lapply(by_condition, function(one) one[[field]] %||% condition_feature_empty_table())
  if (length(tables) < 1) {
    return(condition_feature_empty_table())
  }
  rbindlist(tables, fill = TRUE, use.names = TRUE)
}

# Calls CCprofiler features independently on the arithmetic mean of the replicate
# traces in each condition. The input annotations (including jointly assigned
# proteoform_id values) are never reclustered or renamed.
call_ccprofiler_features_by_condition <- function(traces_list,
                                                  design_matrix,
                                                  cfg,
                                                  functions = NULL,
                                                  conditions = NULL,
                                                  error_policy = NULL) {
  params <- condition_feature_calling_cfg(cfg)
  if (!isTRUE(params$enabled %||% TRUE)) {
    stop("condition_feature_calling.enabled is FALSE.")
  }
  error_policy <- match.arg(
    as.character(error_policy %||% params$error_policy %||% "stop"),
    c("stop", "record")
  )
  required_functions <- c(
    "integrateTraceIntensities",
    "findProteinFeatures",
    "resolveProteoformSpecificFeatures",
    "scoreFeatures"
  )
  missing_functions <- if (is.null(functions)) character() else required_functions[!vapply(functions[required_functions], is.function, logical(1))]
  if (length(missing_functions) > 0) {
    stop("Missing condition-feature function(s): ", paste(missing_functions, collapse = ", "), ".")
  }

  design <- condition_feature_normalize_design(
    design_matrix = design_matrix,
    traces_list = traces_list,
    sample_column = params$sample_column,
    condition_column = params$condition_column,
    conditions = conditions
  )

  by_condition <- setNames(vector("list", length(design$conditions)), design$conditions)
  for (condition in design$conditions) {
    by_condition[[condition]] <- tryCatch(
      condition_feature_call_one(
        traces_list = traces_list,
        mapping = design$mapping,
        condition = condition,
        cfg = cfg,
        functions = functions
      ),
      error = function(e) {
        if (identical(error_policy, "stop")) {
          stop("Condition-specific feature calling failed for `", condition, "`: ", conditionMessage(e), call. = FALSE)
        }
        empty <- condition_feature_empty_table()
        list(
          condition = condition,
          samples = design$mapping[Condition == condition, Sample_name],
          status = "error",
          message = conditionMessage(e),
          condition_mean_trace = NULL,
          protein_features = copy(empty),
          proteoform_features = copy(empty),
          filtered_proteoform_features = copy(empty)
        )
      }
    )
  }

  summary <- rbindlist(lapply(by_condition, function(one) {
    data.table(
      condition = as.character(one$condition),
      status = as.character(one$status),
      message = as.character(one$message %||% NA_character_),
      n_samples = length(one$samples %||% character()),
      samples = paste(as.character(one$samples %||% character()), collapse = ";"),
      n_mean_trace_rows = condition_feature_trace_row_count(one$condition_mean_trace),
      n_protein_features = nrow(as.data.table(one$protein_features %||% data.table())),
      n_proteoform_features = nrow(as.data.table(one$proteoform_features %||% data.table())),
      n_filtered_proteoform_features = nrow(as.data.table(one$filtered_proteoform_features %||% data.table()))
    )
  }), fill = TRUE)

  mean_traces <- lapply(by_condition, `[[`, "condition_mean_trace")
  mean_traces <- mean_traces[!vapply(mean_traces, is.null, logical(1))]
  if (length(mean_traces) > 0) {
    class(mean_traces) <- "tracesList"
  }

  structure(
    list(
      by_condition = by_condition,
      condition_mean_traces = mean_traces,
      protein_features = condition_feature_bind(by_condition, "protein_features"),
      proteoform_features = condition_feature_bind(by_condition, "proteoform_features"),
      filtered_proteoform_features = condition_feature_bind(by_condition, "filtered_proteoform_features"),
      summary = summary,
      design = design$mapping,
      conditions = design$conditions,
      unused_design_samples = design$unused_design_samples,
      output_paths = list()
    ),
    class = c("conditionFeatureCalls", "list")
  )
}

condition_feature_output_dir <- function(cfg = NULL, output_dir = NULL) {
  if (!is.null(output_dir)) {
    return(normalizePath(output_dir, winslash = "/", mustWork = FALSE))
  }
  params <- condition_feature_calling_cfg(cfg %||% list())
  out <- params$output_dir %||% file.path("data", "output", "condition_feature_calling")
  if (grepl("^([A-Za-z]:|/)", out)) {
    return(normalizePath(out, winslash = "/", mustWork = FALSE))
  }
  base_dir <- cfg$root_dir %||% cfg$config_dir %||% dirname(cfg$config_path %||% getwd())
  normalizePath(file.path(base_dir, out), winslash = "/", mustWork = FALSE)
}

write_condition_feature_calling_outputs <- function(result, output_dir = NULL, cfg = NULL) {
  out_dir <- condition_feature_output_dir(cfg = cfg, output_dir = output_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  paths <- list(
    result_rds = file.path(out_dir, "condition_feature_calls.rds"),
    condition_mean_traces_rds = file.path(out_dir, "condition_mean_traces.rds"),
    protein_features_tsv = file.path(out_dir, "condition_protein_features.tsv"),
    proteoform_features_tsv = file.path(out_dir, "condition_proteoform_features.tsv"),
    filtered_proteoform_features_tsv = file.path(out_dir, "condition_filtered_proteoform_features.tsv"),
    summary_tsv = file.path(out_dir, "condition_feature_calling_summary.tsv")
  )

  result$output_paths <- paths
  saveRDS(result, paths$result_rds)
  saveRDS(result$condition_mean_traces %||% list(), paths$condition_mean_traces_rds)
  fwrite(as.data.table(result$protein_features %||% condition_feature_empty_table()), paths$protein_features_tsv, sep = "\t")
  fwrite(as.data.table(result$proteoform_features %||% condition_feature_empty_table()), paths$proteoform_features_tsv, sep = "\t")
  fwrite(as.data.table(result$filtered_proteoform_features %||% condition_feature_empty_table()), paths$filtered_proteoform_features_tsv, sep = "\t")
  fwrite(as.data.table(result$summary %||% data.table()), paths$summary_tsv, sep = "\t")
  paths
}

condition_interaction_feature_table <- function(condition_features, condition) {
  if (inherits(condition_features, "conditionFeatureCalls") || !is.null(condition_features$by_condition)) {
    one <- condition_features$by_condition[[condition]] %||% list()
    return(copy(as.data.table(one$filtered_proteoform_features %||% condition_feature_empty_table())))
  }
  if (is.data.frame(condition_features)) {
    dt <- copy(as.data.table(condition_features))
    if (!"condition" %in% names(dt)) {
      stop("A combined condition feature table must contain `condition`.")
    }
    condition_value <- as.character(condition)[1]
    return(dt[get("condition") == condition_value])
  }
  if (is.list(condition_features) && !is.null(condition_features[[condition]])) {
    one <- condition_features[[condition]]
    if (is.data.frame(one)) {
      return(copy(as.data.table(one)))
    }
    return(copy(as.data.table(one$filtered_proteoform_features %||% data.table())))
  }
  condition_feature_empty_table()
}

condition_interaction_default_runner <- function(cfg,
                                                 features,
                                                 traces,
                                                 trace_annotation,
                                                 params) {
  if (!exists("run_interaction_feature_scoring", mode = "function")) {
    stop("Source `interaction_feature_scoring.R` before condition-stratified interaction scoring.")
  }
  scratch <- tempfile("condition_interaction_")
  dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(scratch, recursive = TRUE, force = TRUE), add = TRUE)

  feature_path <- file.path(scratch, "features.rds")
  traces_path <- file.path(scratch, "traces.rds")
  annotation_path <- file.path(scratch, "trace_annotation.rds")
  saveRDS(features, feature_path)
  saveRDS(traces, traces_path)
  saveRDS(trace_annotation, annotation_path)

  local_params <- params
  local_params$feature_rds <- feature_path
  local_params$traces_rds <- traces_path
  local_params$trace_annotation_rds <- annotation_path
  if (!is.null(params$peptide_support_traces_rds)) {
    support <- readRDS(params$peptide_support_traces_rds)

    support <- condition_feature_subset_traces(support, names(traces))

    support_path <- file.path(scratch, "peptide_support.rds")

    saveRDS(support, support_path)

    local_params$peptide_support_traces_rds <- support_path
  }
  run_interaction_feature_scoring(cfg, params = local_params, write_outputs = FALSE)
}

condition_interaction_qualify <- function(condition, x) {
  x <- as.character(x)
  out <- rep(NA_character_, length(x))
  keep <- !is.na(x) & nzchar(x)
  out[keep] <- paste(as.character(condition), x[keep], sep = "||")
  out
}

condition_interaction_decorate_feature_table <- function(x, condition) {
  dt <- copy(as.data.table(x %||% data.table()))
  condition_value <- as.character(condition)[1]
  if (!"condition" %in% names(dt)) dt[, condition := character()]
  if (!"feature_entity_id" %in% names(dt)) dt[, feature_entity_id := character()]
  if (nrow(dt) > 0) {
    dt[, condition := condition_value]
    dt[, feature_entity_id_raw := as.character(feature_entity_id)]
    dt[, feature_entity_id := condition_interaction_qualify(condition_value, feature_entity_id_raw)]
    dt[, `:=`(
      condition_node_id = feature_entity_id,
      node_id = feature_entity_id
    )]
  } else {
    for (col in setdiff(c("feature_entity_id_raw", "condition_node_id", "node_id"), names(dt))) {
      dt[, (col) := character()]
    }
  }
  setcolorder(dt, c(
    "condition", "node_id", "condition_node_id", "feature_entity_id",
    "feature_entity_id_raw", setdiff(names(dt), c(
      "condition", "node_id", "condition_node_id", "feature_entity_id", "feature_entity_id_raw"
    ))
  ))
  dt[]
}

condition_interaction_decorate_edges <- function(x, condition) {
  dt <- copy(as.data.table(x %||% data.table()))
  condition_value <- as.character(condition)[1]
  if (!"condition" %in% names(dt)) dt[, condition := character()]
  for (col in c("feature_entity_id", "feature_entity_id_b")) {
    if (!col %in% names(dt)) dt[, (col) := character()]
  }
  if (nrow(dt) > 0) {
    dt[, condition := condition_value]
    dt[, feature_entity_id_raw := as.character(feature_entity_id)]
    dt[, feature_entity_id_b_raw := as.character(feature_entity_id_b)]
    dt[, feature_entity_id := condition_interaction_qualify(condition_value, feature_entity_id_raw)]
    dt[, feature_entity_id_b := condition_interaction_qualify(condition_value, feature_entity_id_b_raw)]
    dt[, `:=`(
      condition_node_id = feature_entity_id,
      condition_node_id_b = feature_entity_id_b,
      source_node_id = feature_entity_id,
      target_node_id = feature_entity_id_b,
      source = feature_entity_id,
      target = feature_entity_id_b
    )]
  } else {
    for (col in setdiff(c(
      "feature_entity_id_raw", "feature_entity_id_b_raw", "condition_node_id",
      "condition_node_id_b", "source_node_id", "target_node_id", "source", "target"
    ), names(dt))) {
      dt[, (col) := character()]
    }
  }
  setcolorder(dt, c(
    "condition", "source_node_id", "target_node_id", "source", "target",
    "condition_node_id", "condition_node_id_b", "feature_entity_id", "feature_entity_id_b",
    "feature_entity_id_raw", "feature_entity_id_b_raw",
    setdiff(names(dt), c(
      "condition", "source_node_id", "target_node_id", "source", "target",
      "condition_node_id", "condition_node_id_b", "feature_entity_id", "feature_entity_id_b",
      "feature_entity_id_raw", "feature_entity_id_b_raw"
    ))
  ))
  dt[]
}

condition_interaction_decorate_complex_table <- function(x, condition) {
  dt <- copy(as.data.table(x %||% data.table()))
  condition_value <- as.character(condition)[1]
  if (!"condition" %in% names(dt)) dt[, condition := character()]
  if (nrow(dt) > 0) {
    dt[, condition := condition_value]
  }

  if ("complex_id" %in% names(dt)) {
    if (nrow(dt) > 0) {
      dt[, complex_id_raw := as.character(complex_id)]
      dt[, complex_id := condition_interaction_qualify(condition_value, complex_id_raw)]
      dt[, condition_complex_id := complex_id]
    } else {
      dt[, `:=`(complex_id_raw = character(), condition_complex_id = character())]
    }
  } else {
    dt[, `:=`(
      complex_id = character(),
      complex_id_raw = character(),
      condition_complex_id = character()
    )]
  }

  feature_cols <- intersect(
    c("feature_entity_id", "feature_entity_id_b", "hub_feature_entity_id", "neighbor_feature_entity_id"),
    names(dt)
  )
  for (col in feature_cols) {
    raw_col <- paste0(col, "_raw")
    if (nrow(dt) > 0) {
      dt[, (raw_col) := as.character(get(col))]
      dt[, (col) := condition_interaction_qualify(condition_value, get(raw_col))]
    } else if (!raw_col %in% names(dt)) {
      dt[, (raw_col) := character()]
    }
  }

  setcolorder(dt, c(
    "condition", "complex_id", "condition_complex_id", "complex_id_raw",
    setdiff(names(dt), c("condition", "complex_id", "condition_complex_id", "complex_id_raw"))
  ))
  dt[]
}

condition_interaction_empty_result <- function(condition, samples, status, message) {
  list(
    condition = condition,
    samples = as.character(samples),
    status = status,
    message = message,
    feature_table = condition_interaction_decorate_feature_table(data.table(), condition),
    nodes = condition_interaction_decorate_feature_table(data.table(), condition),
    pair_scores = condition_interaction_decorate_edges(data.table(), condition),
    candidate_complexes = list(
      summary = condition_interaction_decorate_complex_table(data.table(), condition),
      members = condition_interaction_decorate_complex_table(data.table(), condition),
      edges = condition_interaction_decorate_complex_table(data.table(), condition),
      go_similarity = condition_interaction_decorate_complex_table(data.table(), condition),
      go_similarity_baseline = condition_interaction_decorate_complex_table(data.table(), condition),
      go_filtered_summary = condition_interaction_decorate_complex_table(data.table(), condition),
      go_filtered_members = condition_interaction_decorate_complex_table(data.table(), condition),
      known_complex_overlap = condition_interaction_decorate_complex_table(data.table(), condition)
    ),
    result = NULL
  )
}

condition_interaction_bind <- function(by_condition, extractor, empty) {
  tables <- lapply(by_condition, extractor)
  if (length(tables) < 1) return(empty)
  rbindlist(tables, fill = TRUE, use.names = TRUE)
}

condition_interaction_output_dir <- function(cfg, params, output_dir = NULL) {
  if (!is.null(output_dir)) {
    return(normalizePath(output_dir, winslash = "/", mustWork = FALSE))
  }
  if (exists("interaction_output_dir", mode = "function")) {
    return(interaction_output_dir(cfg, params))
  }
  out <- params$output_dir %||% file.path("data", "output", "interaction_scoring")
  if (grepl("^([A-Za-z]:|/)", out)) {
    return(normalizePath(out, winslash = "/", mustWork = FALSE))
  }
  base_dir <- cfg$root_dir %||% cfg$config_dir %||% dirname(cfg$config_path %||% getwd())
  normalizePath(file.path(base_dir, out), winslash = "/", mustWork = FALSE)
}

write_condition_interaction_outputs <- function(result, cfg, params, output_dir = NULL) {
  out_dir <- condition_interaction_output_dir(cfg, params, output_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  paths <- list(
    result_rds = file.path(out_dir, "condition_interaction_scoring.rds"),
    feature_table_tsv = file.path(out_dir, "interaction_feature_table.tsv"),
    nodes_tsv = file.path(out_dir, "interaction_feature_network_nodes.tsv"),
    pair_scores_tsv = file.path(out_dir, "interaction_pair_scores.tsv"),
    pair_scores_rds = file.path(out_dir, "interaction_pair_scores.rds"),
    feature_network_edges_tsv = file.path(out_dir, "interaction_feature_network_edges.tsv"),
    candidate_complexes_tsv = file.path(out_dir, "interaction_candidate_complexes.tsv"),
    candidate_complex_members_tsv = file.path(out_dir, "interaction_candidate_complex_members.tsv"),
    candidate_complex_edges_tsv = file.path(out_dir, "interaction_candidate_complex_edges.tsv"),
    candidate_complex_go_similarity_tsv = file.path(out_dir, "interaction_candidate_complex_go_similarity.tsv"),
    candidate_complex_go_similarity_baseline_tsv = file.path(out_dir, "interaction_candidate_complex_go_similarity_baseline.tsv"),
    candidate_complex_go_filtered_tsv = file.path(out_dir, "interaction_candidate_complexes_go_filtered.tsv"),
    candidate_complex_go_filtered_members_tsv = file.path(out_dir, "interaction_candidate_complex_members_go_filtered.tsv"),
    candidate_complex_known_overlap_tsv = file.path(out_dir, "interaction_candidate_complex_known_overlap.tsv"),
    candidate_complexes_rds = file.path(out_dir, "interaction_candidate_complexes.rds"),
    summary_tsv = file.path(out_dir, "interaction_scoring_summary.tsv")
  )

  result$output_paths <- paths
  saveRDS(result, paths$result_rds)
  fwrite(result$feature_table, paths$feature_table_tsv, sep = "\t")
  fwrite(result$nodes, paths$nodes_tsv, sep = "\t")
  fwrite(result$pair_scores, paths$pair_scores_tsv, sep = "\t")
  saveRDS(result$pair_scores, paths$pair_scores_rds)
  fwrite(result$pair_scores, paths$feature_network_edges_tsv, sep = "\t")
  fwrite(result$candidate_complexes$summary, paths$candidate_complexes_tsv, sep = "\t")
  fwrite(result$candidate_complexes$members, paths$candidate_complex_members_tsv, sep = "\t")
  fwrite(result$candidate_complexes$edges, paths$candidate_complex_edges_tsv, sep = "\t")
  fwrite(result$candidate_complexes$go_similarity, paths$candidate_complex_go_similarity_tsv, sep = "\t")
  fwrite(result$candidate_complexes$go_similarity_baseline, paths$candidate_complex_go_similarity_baseline_tsv, sep = "\t")
  fwrite(result$candidate_complexes$go_filtered_summary, paths$candidate_complex_go_filtered_tsv, sep = "\t")
  fwrite(result$candidate_complexes$go_filtered_members, paths$candidate_complex_go_filtered_members_tsv, sep = "\t")
  fwrite(result$candidate_complexes$known_complex_overlap, paths$candidate_complex_known_overlap_tsv, sep = "\t")
  saveRDS(result$candidate_complexes, paths$candidate_complexes_rds)
  fwrite(result$summary, paths$summary_tsv, sep = "\t")
  paths
}

# Runs the existing interaction scorer once per condition. Feature/node/edge and
# candidate-complex identifiers are condition-qualified in the combined output;
# protein_id, proteoform_id, and entity_id retain their joint biological IDs.
run_condition_stratified_interaction_scoring <- function(cfg,
                                                         condition_features,
                                                         traces_list,
                                                         design_matrix,
                                                         trace_annotation,
                                                         params = NULL,
                                                         write_outputs = TRUE,
                                                         output_dir = NULL,
                                                         interaction_runner = NULL,
                                                         conditions = NULL,
                                                         error_policy = "stop") {
  if (is.null(params)) {
    if (!exists("interaction_cfg", mode = "function")) {
      stop("Source `interaction_feature_scoring.R` before requesting default interaction parameters.")
    }
    params <- interaction_cfg(cfg)
  }
  interaction_runner <- interaction_runner %||% condition_interaction_default_runner
  if (!is.function(interaction_runner)) stop("`interaction_runner` must be a function.")
  error_policy <- match.arg(error_policy, c("stop", "record"))

  feature_conditions <- condition_features$conditions %||% names(condition_features$by_condition %||% list())
  design <- condition_feature_normalize_design(
    design_matrix = design_matrix,
    traces_list = traces_list,
    sample_column = (condition_feature_calling_cfg(cfg))$sample_column,
    condition_column = (condition_feature_calling_cfg(cfg))$condition_column,
    conditions = conditions %||% feature_conditions %||% NULL
  )

  by_condition <- setNames(vector("list", length(design$conditions)), design$conditions)
  for (condition in design$conditions) {
    samples <- design$mapping[Condition == condition, Sample_name]
    features <- condition_interaction_feature_table(condition_features, condition)
    if (length(samples) < 1) {
      by_condition[[condition]] <- condition_interaction_empty_result(
        condition, samples, "no_samples", "No replicate traces were assigned to this condition."
      )
      next
    }
    if (nrow(features) < 1) {
      by_condition[[condition]] <- condition_interaction_empty_result(
        condition, samples, "no_features", "No scored condition feature was available for network construction."
      )
      next
    }

    one <- tryCatch(
      {
        raw <- interaction_runner(
          cfg = cfg,
          features = features,
          traces = condition_feature_subset_traces(traces_list, samples),
          trace_annotation = trace_annotation,
          params = params
        )
        feature_table <- condition_interaction_decorate_feature_table(raw$feature_table, condition)
        pair_scores <- condition_interaction_decorate_edges(raw$pair_scores, condition)
        complexes <- raw$candidate_complexes %||% list()
        list(
          condition = condition,
          samples = as.character(samples),
          status = "ok",
          message = NA_character_,
          feature_table = feature_table,
          nodes = copy(feature_table),
          pair_scores = pair_scores,
          candidate_complexes = list(
            summary = condition_interaction_decorate_complex_table(complexes$summary, condition),
            members = condition_interaction_decorate_complex_table(complexes$members, condition),
            edges = condition_interaction_decorate_complex_table(complexes$edges, condition),
            go_similarity = condition_interaction_decorate_complex_table(complexes$go_similarity, condition),
            go_similarity_baseline = condition_interaction_decorate_complex_table(complexes$go_similarity_baseline, condition),
            go_filtered_summary = condition_interaction_decorate_complex_table(complexes$go_filtered_summary, condition),
            go_filtered_members = condition_interaction_decorate_complex_table(complexes$go_filtered_members, condition),
            known_complex_overlap = condition_interaction_decorate_complex_table(complexes$known_complex_overlap, condition)
          ),
          result = raw
        )
      },
      error = function(e) {
        if (identical(error_policy, "stop")) {
          stop("Condition-stratified interaction scoring failed for `", condition, "`: ", conditionMessage(e), call. = FALSE)
        }
        condition_interaction_empty_result(condition, samples, "error", conditionMessage(e))
      }
    )
    by_condition[[condition]] <- one
  }

  feature_table <- condition_interaction_bind(
    by_condition,
    function(one) one$feature_table,
    condition_interaction_decorate_feature_table(data.table(), "")
  )
  nodes <- condition_interaction_bind(
    by_condition,
    function(one) one$nodes,
    condition_interaction_decorate_feature_table(data.table(), "")
  )
  pair_scores <- condition_interaction_bind(
    by_condition,
    function(one) one$pair_scores,
    condition_interaction_decorate_edges(data.table(), "")
  )
  complex_fields <- c(
    "summary", "members", "edges", "go_similarity", "go_similarity_baseline",
    "go_filtered_summary", "go_filtered_members", "known_complex_overlap"
  )
  candidate_complexes <- setNames(lapply(complex_fields, function(field) {
    condition_interaction_bind(
      by_condition,
      function(one) one$candidate_complexes[[field]],
      condition_interaction_decorate_complex_table(data.table(), "")
    )
  }), complex_fields)

  summary <- rbindlist(lapply(by_condition, function(one) {
    data.table(
      condition = as.character(one$condition),
      status = as.character(one$status),
      message = as.character(one$message %||% NA_character_),
      n_samples = length(one$samples %||% character()),
      samples = paste(as.character(one$samples %||% character()), collapse = ";"),
      n_feature_nodes = nrow(one$nodes),
      n_candidate_pairs = nrow(one$pair_scores),
      n_candidate_complexes = nrow(one$candidate_complexes$summary),
      n_candidate_complex_members = nrow(one$candidate_complexes$members)
    )
  }), fill = TRUE)

  result <- structure(
    list(
      params = params,
      conditions = design$conditions,
      by_condition = by_condition,
      feature_table = feature_table,
      nodes = nodes,
      pair_scores = pair_scores,
      candidate_complexes = candidate_complexes,
      summary = summary,
      output_paths = list()
    ),
    class = c("conditionInteractionScoring", "list")
  )

  if (isTRUE(write_outputs)) {
    result$output_paths <- write_condition_interaction_outputs(
      result = result,
      cfg = cfg,
      params = params,
      output_dir = output_dir
    )
  }
  result
}

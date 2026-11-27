differential_abundance_cfg <- function(cfg) {
  params <- cfg$differential_abundance %||% list()

  output_dir <- params$output_dir %||% file.path(cfg$output_dir, "differential_abundance")
  function_file <- params$function_file %||% NULL

  list(
    enabled = isTRUE(params$enabled %||% FALSE),
    output_dir = resolve_path_value(output_dir, cfg$root_dir),
    function_file = resolve_path_value(function_file, cfg$root_dir),
    extract = as.character(params$extract %||% "subunits_detected"),
    imputeZero = isTRUE(params$imputeZero %||% TRUE),
    fill_values = isTRUE(params$fill_values %||% TRUE),
    compare_between = as.character(params$compare_between %||% "Condition"),
    measuredOnly = isTRUE(params$measuredOnly %||% FALSE),
    contrast_numerator = params$contrast_numerator %||% cfg$conditions$treatment %||% NULL,
    contrast_denominator = params$contrast_denominator %||% cfg$conditions$control %||% NULL,
    reverse_log2fc = isTRUE(params$reverse_log2fc %||% FALSE),
    normalize_contrast_direction = isTRUE(params$normalize_contrast_direction %||% TRUE),
    summary_level = if (isFALSE(cfg$proteoform_calling$enabled)) "protein" else tolower(as.character(params$summary_level %||% "proteoform")),
    p_adjust_cutoff = as.numeric(params$p_adjust_cutoff %||% 0.05),
    log2fc_cutoff = as.numeric(params$log2fc_cutoff %||% 1),
    write_volcano_plots = isTRUE(params$write_volcano_plots %||% FALSE),
    verbose = isTRUE(params$verbose %||% FALSE)
  )
}

differential_get_package_function <- function(name, package = "CCprofiler", required = TRUE) {
  fn <- NULL

  if (requireNamespace(package, quietly = TRUE)) {
    fn <- tryCatch(getExportedValue(package, name), error = function(err) NULL)

    if (is.null(fn)) {
      ns <- asNamespace(package)
      if (exists(name, envir = ns, inherits = FALSE)) {
        fn <- get(name, envir = ns, inherits = FALSE)
      }
    }
  }

  if (is.null(fn) && isTRUE(required)) {
    stop("Function `", name, "` was not found in package `", package, "`.")
  }

  fn
}

# CCprofiler supplies paired explicitly on formula tests, which R 4.4 rejects.
differential_ccprofiler_t_test <- function(formula, paired = FALSE, ...) {
  if (!paired) {
    return(stats::t.test(formula, ...))
  }

  observations <- stats::model.frame(
    formula = formula,
    na.action = stats::na.pass
  )

  # The paired branch compares fractions in their original order within each group.
  group_values <- split(observations[[1L]], factor(observations[[2L]]))

  if (length(group_values) != 2L) {
    stop("Paired CCprofiler testing requires exactly two groups.")
  }

  stats::t.test(
    x = group_values[[1L]],
    y = group_values[[2L]],
    paired = TRUE,
    ...
  )
}

differential_ccprofiler_test_function <- function(design_matrix) {
  test_function <- differential_get_package_function("testDifferentialExpression")

  # The package function reads design_matrix by name. Bind it for this run.
  test_environment <- new.env(parent = environment(test_function))
  test_environment$design_matrix <- design_matrix
  test_environment$t.test <- differential_ccprofiler_t_test
  environment(test_function) <- test_environment

  test_function
}

differential_load_functions <- function(params, design_matrix) {
  require_pkgs(c("CCprofiler", "data.table", "qvalue"))
  suppressPackageStartupMessages(library(data.table))

  fn_env <- NULL
  if (!is.null(params$function_file) && nzchar(params$function_file)) {
    if (!file.exists(params$function_file)) {
      stop("Configured differential_abundance.function_file does not exist: ", params$function_file)
    }

    fn_env <- new.env(parent = globalenv())
    fn_env$design_matrix <- design_matrix
    sys.source(params$function_file, envir = fn_env)
    fn_env$design_matrix <- design_matrix
    log_msg("Using project differential expression functions from", params$function_file)
  }

  from_local <- function(name) {
    if (!is.null(fn_env) && exists(name, envir = fn_env, inherits = FALSE)) {
      return(get(name, envir = fn_env, inherits = FALSE))
    }
    NULL
  }

  list(
    extractFeatureVals = differential_get_package_function("extractFeatureVals"),
    fillFeatureVals = differential_get_package_function("fillFeatureVals"),
    testDifferentialExpression =
      from_local("testDifferentialExpression") %||%
        differential_ccprofiler_test_function(design_matrix),
    aggregatePeptideTestsToProteoform =
      from_local("aggregatePeptideTestsToProteoform") %||%
        differential_get_package_function("aggregatePeptideTestsToProteoform"),
    aggregatePeptideTests =
      from_local("aggregatePeptideTests") %||%
        differential_get_package_function("aggregatePeptideTests"),
    plotVolcano =
      from_local("plotVolcano") %||%
        differential_get_package_function("plotVolcano", required = FALSE)
  )
}

differential_call_supported <- function(fn, args) {
  formal_names <- names(formals(fn))
  if ("..." %in% formal_names) {
    return(do.call(fn, args))
  }

  do.call(fn, args[names(args) %in% formal_names])
}

differential_required_artifact_path <- function(cfg, key, label) {
  path <- resolve_serialized_artifact_path(cfg = cfg, artifact_key = key)
  if (is.null(path)) {
    stop(
      "Differential abundance stage requires standardized CCprofiler artifact `",
      key,
      "` (",
      label,
      "). Run the upstream standardized trace/proteoform stages first, or provide `artifacts.overrides.",
      key,
      "`."
    )
  }

  path
}

differential_prepare_feature_values_for_contrast <- function(feature_vals, params) {
  dt <- data.table::copy(data.table::as.data.table(feature_vals))
  compare_col <- params$compare_between

  if (!compare_col %in% names(dt)) {
    stop("Feature values are missing compare_between column `", compare_col, "`.")
  }

  conditions <- unique(as.character(dt[[compare_col]]))
  conditions <- conditions[!is.na(conditions) & nzchar(conditions)]

  if (length(conditions) != 2L) {
    stop(
      "Differential abundance currently supports exactly two conditions in `",
      compare_col,
      "`, but found: ",
      paste(conditions, collapse = ", ")
    )
  }

  numerator <- as.character(params$contrast_numerator %||% conditions[[1]])
  denominator <- as.character(params$contrast_denominator %||% setdiff(conditions, numerator)[[1]])

  missing_conditions <- setdiff(c(numerator, denominator), conditions)
  if (length(missing_conditions) > 0) {
    stop(
      "Configured differential contrast contains condition(s) not present in feature values: ",
      paste(missing_conditions, collapse = ", ")
    )
  }

  condition_levels <- c(numerator, denominator, setdiff(conditions, c(numerator, denominator)))
  dt[, (compare_col) := factor(as.character(get(compare_col)), levels = condition_levels)]
  data.table::setorderv(dt, compare_col)
  dt[]
}

differential_direction_columns <- function(dt) {
  intersect(
    c(
      "log2FC", "global_log2FC", "global_log2FC_imp",
      "medianLog2FC", "global_medianLog2FC", "global_medianLog2FC_imp",
      "meanDiff", "medianMeanDiff", "Tstat", "medianTstat"
    ),
    names(dt)
  )
}

differential_flip_columns <- function(dt, rows = NULL) {
  fold_cols <- differential_direction_columns(dt)

  if (length(fold_cols) < 1) {
    return(dt)
  }

  if (is.null(rows)) {
    dt[, (fold_cols) := lapply(.SD, function(x) -suppressWarnings(as.numeric(x))), .SDcols = fold_cols]
  } else if (any(rows)) {
    dt[rows, (fold_cols) := lapply(.SD, function(x) -suppressWarnings(as.numeric(x))), .SDcols = fold_cols]
  }

  dt
}

differential_normalize_test_direction <- function(test_table, params) {
  dt <- data.table::copy(data.table::as.data.table(test_table))
  numerator <- as.character(params$contrast_numerator %||% NA_character_)
  denominator <- as.character(params$contrast_denominator %||% NA_character_)
  desired <- if (!is.na(numerator) && !is.na(denominator)) paste0(numerator, ".vs.", denominator) else NA_character_
  reversed <- if (!is.na(numerator) && !is.na(denominator)) paste0(denominator, ".vs.", numerator) else NA_character_

  if (isTRUE(params$reverse_log2fc)) {
    dt <- differential_flip_columns(dt)
    dt[, contrast_direction := "manual_reverse_log2fc"]
  } else if (isTRUE(params$normalize_contrast_direction) && "testOrder" %in% names(dt) && !is.na(desired)) {
    reversed_rows <- as.character(dt$testOrder) == reversed
    dt <- differential_flip_columns(dt, reversed_rows)
    dt[reversed_rows, testOrder := desired]
    dt[, contrast_direction := desired]
  } else if (!is.na(desired)) {
    dt[, contrast_direction := desired]
  }

  if (!is.na(numerator)) {
    dt[, contrast_numerator := numerator]
  }
  if (!is.na(denominator)) {
    dt[, contrast_denominator := denominator]
  }

  dt[]
}

differential_first_column <- function(dt, candidates, default = NA_real_) {
  col <- candidates[candidates %in% names(dt)][1]
  if (is.na(col) || is.null(col)) {
    return(rep(default, nrow(dt)))
  }

  dt[[col]]
}

differential_viewer_summary <- function(test_table, level = "proteoform") {
  dt <- data.table::copy(data.table::as.data.table(test_table))

  if (nrow(dt) < 1) {
    return(data.table::data.table(
      Viewer_ID = character(),
      Accession = character(),
      differential_level = character()
    ))
  }

  if (!"Viewer_ID" %in% names(dt)) {
    if (identical(level, "proteoform") && "proteoform_id" %in% names(dt)) {
      dt[, Viewer_ID := as.character(proteoform_id)]
    } else if ("id" %in% names(dt)) {
      dt[, Viewer_ID := as.character(id)]
    } else if ("feature_id" %in% names(dt)) {
      dt[, Viewer_ID := as.character(feature_id)]
    } else {
      dt[, Viewer_ID := as.character(seq_len(.N))]
    }
  }

  if (!"Accession" %in% names(dt)) {
    if ("feature_id" %in% names(dt)) {
      dt[, Accession := as.character(feature_id)]
    } else if ("protein_id" %in% names(dt)) {
      dt[, Accession := as.character(protein_id)]
    } else {
      dt[, Accession := as.character(Viewer_ID)]
    }
  }

  dt[, differential_level := level]
  dt[, da_log2FC := suppressWarnings(as.numeric(differential_first_column(dt, c("medianLog2FC", "log2FC"))))]
  dt[, da_global_log2FC := suppressWarnings(as.numeric(differential_first_column(dt, c("global_medianLog2FC_imp", "global_medianLog2FC", "global_log2FC_imp", "global_log2FC"))))]
  dt[, da_pVal := suppressWarnings(as.numeric(differential_first_column(dt, c("pVal", "medianPVal"))))]
  dt[, da_pBHadj := suppressWarnings(as.numeric(differential_first_column(dt, c("pBHadj", "global_pBHadj"))))]
  dt[, da_qVal := suppressWarnings(as.numeric(differential_first_column(dt, c("qVal", "global_qVal"))))]

  rank_p <- suppressWarnings(as.numeric(differential_first_column(dt, c("pBHadj", "qVal", "pVal", "global_pBHadj", "global_qVal", "global_pVal"), Inf)))
  rank_p[!is.finite(rank_p)] <- Inf
  rank_fc <- abs(suppressWarnings(as.numeric(differential_first_column(dt, c("medianLog2FC", "log2FC", "global_medianLog2FC_imp", "global_log2FC_imp"), 0))))
  rank_fc[!is.finite(rank_fc)] <- Inf
  dt[, `.rank_p` := rank_p]
  dt[, `.rank_fc` := rank_fc]
  dt <- dt[order(Viewer_ID, Accession, `.rank_p`, -`.rank_fc`)]
  dt <- unique(dt, by = c("Viewer_ID", "Accession"))
  dt[, c(".rank_p", ".rank_fc") := NULL]
  dt[]
}

differential_write_table <- function(path, table) {
  ensure_dir_path(dirname(path))
  data.table::fwrite(data.table::as.data.table(table), path, sep = "\t")
  path
}

differential_results_long_columns <- function() {
  c(
    "method",
    "entity_level",
    "entity_id",
    "protein_id",
    "proteoform_id",
    "feature_id",
    "apex",
    "contrast",
    "p_value",
    "adjusted_p_value",
    "q_value",
    "effect_name",
    "effect_value",
    "log2fc",
    "profile_area_log2FC",
    "manhattan_mean_between",
    "manhattan_mean_within",
    "manhattan_delta",
    "manhattan_ratio",
    "manhattan_log2_ratio",
    "test_status",
    "is_exploratory"
  )
}

differential_empty_results_long <- function() {
  data.table::data.table(
    method = character(),
    entity_level = character(),
    entity_id = character(),
    protein_id = character(),
    proteoform_id = character(),
    feature_id = character(),
    apex = numeric(),
    contrast = character(),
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
    is_exploratory = logical()
  )
}

differential_source_column <- function(table, candidates) {
  hit <- candidates[candidates %in% names(table)]
  if (length(hit) < 1L) NULL else hit[[1L]]
}

differential_character_values <- function(table, candidates, default = NA_character_) {
  column <- differential_source_column(table, candidates)
  if (!is.null(column)) {
    return(as.character(table[[column]]))
  }
  if (length(default) == 1L) {
    default <- rep(default, nrow(table))
  }
  as.character(default)
}

differential_numeric_values <- function(table, candidates, default = NA_real_) {
  column <- differential_source_column(table, candidates)
  if (!is.null(column)) {
    return(suppressWarnings(as.numeric(table[[column]])))
  }
  if (length(default) == 1L) {
    default <- rep(default, nrow(table))
  }
  suppressWarnings(as.numeric(default))
}

differential_results_with_source_fields <- function(core, source) {
  core_columns <- differential_results_long_columns()
  extra_columns <- setdiff(names(source), core_columns)
  if (length(extra_columns) > 0L) {
    core <- cbind(core, source[, ..extra_columns])
  }
  data.table::setcolorder(core, c(core_columns, setdiff(names(core), core_columns)))
  core[]
}

differential_ccprofiler_results_long <- function(test_table, level, params = list()) {
  source <- data.table::copy(data.table::as.data.table(test_table))
  if (nrow(source) < 1L) {
    return(differential_empty_results_long())
  }

  level <- tolower(as.character(level[[1L]]))
  entity_candidates <- switch(
    level,
    peptide = c("entity_id", "id", "peptide_id", "Viewer_ID"),
    proteoform = c("entity_id", "proteoform_id", "id", "Viewer_ID"),
    protein = c("entity_id", "protein_id", "feature_id", "Accession", "Viewer_ID"),
    c("entity_id", "id", "Viewer_ID")
  )
  entity_id <- differential_character_values(
    source,
    entity_candidates,
    paste0(level, "_row_", seq_len(nrow(source)))
  )
  feature_id <- differential_character_values(source, c("feature_id"), NA_character_)
  protein_id <- differential_character_values(
    source,
    c("protein_id", "feature_id", "Accession")
  )
  protein_fallback <- is.na(protein_id) | !nzchar(protein_id)
  if (identical(level, "protein")) {
    protein_id[protein_fallback] <- entity_id[protein_fallback]
  }
  proteoform_id <- differential_character_values(source, c("proteoform_id"), NA_character_)
  if (identical(level, "proteoform")) {
    proteoform_fallback <- is.na(proteoform_id) | !nzchar(proteoform_id)
    proteoform_id[proteoform_fallback] <- entity_id[proteoform_fallback]
  }

  desired_contrast <- paste0(
    as.character(params$contrast_numerator %||% NA_character_),
    ".vs.",
    as.character(params$contrast_denominator %||% NA_character_)
  )
  if (grepl("^NA\\.vs\\.NA$", desired_contrast)) {
    desired_contrast <- NA_character_
  }
  contrast <- differential_character_values(
    source,
    c("contrast_direction", "testOrder", "contrast"),
    desired_contrast
  )
  missing_contrast <- is.na(contrast) | !nzchar(contrast)
  contrast[missing_contrast] <- desired_contrast

  p_value <- differential_numeric_values(source, c("pVal", "p_value", "medianPVal"))
  adjusted_p_value <- differential_numeric_values(
    source,
    c("pBHadj", "adjusted_p_value", "global_pBHadj")
  )
  q_value <- differential_numeric_values(source, c("qVal", "q_value", "global_qVal"))
  effect_candidates <- if (identical(level, "peptide")) {
    c("log2FC", "medianLog2FC")
  } else {
    c("medianLog2FC", "log2FC")
  }
  effect_column <- differential_source_column(source, effect_candidates)
  log2fc <- if (is.null(effect_column)) {
    rep(NA_real_, nrow(source))
  } else {
    suppressWarnings(as.numeric(source[[effect_column]]))
  }
  test_status <- differential_character_values(source, c("test_status", "status"), NA_character_)
  missing_status <- is.na(test_status) | !nzchar(test_status)
  test_status[missing_status] <- ifelse(is.finite(p_value[missing_status]), "ok", "not_tested")

  core <- data.table::data.table(
    method = "ccprofiler",
    entity_level = level,
    entity_id = entity_id,
    protein_id = protein_id,
    proteoform_id = proteoform_id,
    feature_id = feature_id,
    apex = differential_numeric_values(source, c("apex")),
    contrast = contrast,
    p_value = p_value,
    adjusted_p_value = adjusted_p_value,
    q_value = q_value,
    effect_name = if (is.null(effect_column)) "local_log2FC_unavailable" else effect_column,
    effect_value = log2fc,
    log2fc = log2fc,
    profile_area_log2FC = NA_real_,
    manhattan_mean_between = NA_real_,
    manhattan_mean_within = NA_real_,
    manhattan_delta = NA_real_,
    manhattan_ratio = NA_real_,
    manhattan_log2_ratio = NA_real_,
    test_status = test_status,
    is_exploratory = FALSE
  )
  differential_results_with_source_fields(core, source)
}

differential_manhattan_results_long <- function(manhattan_summary) {
  source <- data.table::copy(data.table::as.data.table(manhattan_summary))
  if (nrow(source) < 1L) {
    return(differential_empty_results_long())
  }

  entity_level <- differential_character_values(
    source,
    c("differential_level", "entity_level"),
    "profile"
  )
  entity_id <- differential_character_values(source, c("entity_id"))
  protein_id <- differential_character_values(source, c("protein_id"), NA_character_)
  protein_fallback <- (is.na(protein_id) | !nzchar(protein_id)) & entity_level == "protein"
  protein_id[protein_fallback] <- entity_id[protein_fallback]
  proteoform_id <- differential_character_values(source, c("proteoform_id"), NA_character_)
  proteoform_rows <- entity_level == "proteoform" & (is.na(proteoform_id) | !nzchar(proteoform_id))
  proteoform_id[proteoform_rows] <- entity_id[proteoform_rows]

  core <- data.table::data.table(
    method = "manhattan",
    entity_level = entity_level,
    entity_id = entity_id,
    protein_id = protein_id,
    proteoform_id = proteoform_id,
    feature_id = differential_character_values(source, c("feature_id"), NA_character_),
    apex = differential_numeric_values(source, c("apex")),
    contrast = differential_character_values(source, c("contrast")),
    p_value = differential_numeric_values(source, c("p_value")),
    adjusted_p_value = differential_numeric_values(source, c("p_adjusted", "adjusted_p_value")),
    q_value = NA_real_,
    effect_name = "manhattan_log2_distance_ratio",
    effect_value = differential_numeric_values(source, c("log2_distance_ratio")),
    log2fc = NA_real_,
    profile_area_log2FC = differential_numeric_values(source, c("profile_area_log2FC")),
    manhattan_mean_between = differential_numeric_values(source, c("mean_distance_between")),
    manhattan_mean_within = differential_numeric_values(source, c("mean_distance_within")),
    manhattan_delta = differential_numeric_values(source, c("distance_delta")),
    manhattan_ratio = differential_numeric_values(source, c("distance_ratio")),
    manhattan_log2_ratio = differential_numeric_values(source, c("log2_distance_ratio")),
    test_status = differential_character_values(source, c("status", "test_status"), "not_tested"),
    is_exploratory = TRUE
  )
  differential_results_with_source_fields(core, source)
}

differential_results_long <- function(peptide_tests,
                                      proteoform_tests,
                                      protein_tests,
                                      manhattan_summary = NULL,
                                      params = list()) {
  tables <- list(
    differential_ccprofiler_results_long(peptide_tests, "peptide", params),
    differential_ccprofiler_results_long(proteoform_tests, "proteoform", params),
    differential_ccprofiler_results_long(protein_tests, "protein", params),
    differential_manhattan_results_long(manhattan_summary)
  )
  out <- data.table::rbindlist(tables, use.names = TRUE, fill = TRUE)
  if (nrow(out) < 1L) {
    return(differential_empty_results_long())
  }
  data.table::setcolorder(
    out,
    c(differential_results_long_columns(), setdiff(names(out), differential_results_long_columns()))
  )
  out[]
}

differential_write_volcanoes <- function(params, functions, proteoform_tests, protein_tests) {
  if (!isTRUE(params$write_volcano_plots)) {
    return(character(0))
  }

  if (is.null(functions$plotVolcano)) {
    log_msg("Skipping volcano plots because no plotVolcano function is available.", level = "WARN")
    return(character(0))
  }

  ensure_dir_path(params$output_dir)
  outputs <- c(
    proteoform = file.path(params$output_dir, "differential_proteoform_volcano"),
    protein = file.path(params$output_dir, "differential_protein_volcano")
  )

  if (nrow(data.table::as.data.table(proteoform_tests)) > 0L) tryCatch(
    differential_call_supported(
      functions$plotVolcano,
      list(
        testResults = proteoform_tests,
        level = "proteoform",
        FC_cutoff = 2 ^ params$log2fc_cutoff,
        pBHadj_cutoff = params$p_adjust_cutoff,
        name = outputs[["proteoform"]],
        PDF = TRUE
      )
    ),
    error = function(err) log_msg("Proteoform volcano plot failed:", conditionMessage(err), level = "WARN")
  )

  tryCatch(
    differential_call_supported(
      functions$plotVolcano,
      list(
        testResults = protein_tests,
        level = "protein",
        FC_cutoff = 2 ^ params$log2fc_cutoff,
        pBHadj_cutoff = params$p_adjust_cutoff,
        name = outputs[["protein"]],
        PDF = TRUE
      )
    ),
    error = function(err) log_msg("Protein volcano plot failed:", conditionMessage(err), level = "WARN")
  )

  if (nrow(data.table::as.data.table(proteoform_tests)) == 0L) outputs <- outputs["protein"]
  paste0(outputs, ".pdf")
}

run_differential_abundance_analysis <- function(cfg, force = FALSE) {
  if (exists("apply_entity_mode", mode = "function")) cfg <- apply_entity_mode(cfg)

  protein_only <- isFALSE(cfg$proteoform_calling$enabled)

  params <- differential_abundance_cfg(cfg)

  if (!isTRUE(params$enabled)) {
    log_msg("Differential abundance stage is disabled.")
    return(list(enabled = FALSE))
  }

  peptide_path <- differential_required_artifact_path(cfg, "peptide_traces", "tracesList_location.rds")
  features_path <- differential_required_artifact_path(cfg, "filtered_proteoform_features", "filteredDataProteoformResolved.rds")
  design_path <- differential_required_artifact_path(cfg, "design_matrix", "design_matrix.rds")

  traces_list <- read_serialized_object(peptide_path)
  proteoform_features <- read_serialized_object(features_path)
  design_matrix <- read_serialized_object(design_path)

  functions <- differential_load_functions(params, design_matrix)
  ensure_dir_path(params$output_dir)

  feature_vals <- run_or_load_named_artifact(
    cfg,
    "differential_feature_vals",
    differential_call_supported(
      functions$extractFeatureVals,
      list(
        traces = traces_list,
        features = proteoform_features,
        design_matrix = design_matrix,
        extract = params$extract,
        imputeZero = params$imputeZero,
        verbose = params$verbose
      )
    ),
    force = force
  )

  feature_vals_filled <- run_or_load_named_artifact(
    cfg,
    "differential_feature_vals_filled",
    {
      if (isTRUE(params$fill_values)) {
        differential_call_supported(
          functions$fillFeatureVals,
          list(
            featureVals = feature_vals,
            tracesList = traces_list,
            design_matrix = design_matrix
          )
        )
      } else {
        feature_vals
      }
    },
    force = force
  )

  feature_vals_for_test <- differential_prepare_feature_values_for_contrast(feature_vals_filled, params)

  peptide_tests <- run_or_load_named_artifact(
    cfg,
    "differential_peptide_tests",
    {
      raw_tests <- differential_call_supported(
        functions$testDifferentialExpression,
        list(
          featureVals = feature_vals_for_test,
          compare_between = params$compare_between,
          level = "peptide",
          measuredOnly = params$measuredOnly
        )
      )
      differential_normalize_test_direction(raw_tests, params)
    },
    force = force
  )

  proteoform_tests <- if (protein_only) data.table::data.table() else differential_call_supported(
    functions$aggregatePeptideTestsToProteoform,
    list(tests = peptide_tests)
  )
  protein_tests <- differential_call_supported(
    functions$aggregatePeptideTests,
    list(tests = peptide_tests)
  )

  save_rds_artifact(cfg, "differential_proteoform_tests", proteoform_tests)
  save_rds_artifact(cfg, "differential_protein_tests", protein_tests)

  manhattan_params <- manhattan_differential_cfg(cfg)
  manhattan_result <- list(
    enabled = FALSE,
    summary = data.table::data.table(),
    distances = data.table::data.table()
  )
  manhattan_files <- character()
  if (isTRUE(manhattan_params$enabled)) {
    proteoform_traces_path <- if (protein_only) NULL else differential_required_artifact_path(
      cfg,
      "proteoform_traces",
      "prot_traces_list.rds"
    )
    protein_traces_path <- differential_required_artifact_path(
      cfg,
      "protein_traces",
      "protein_traces_list.rds"
    )
    proteoform_traces <- if (protein_only) NULL else read_serialized_object(proteoform_traces_path)
    protein_traces <- read_serialized_object(protein_traces_path)
    manhattan_result <- run_manhattan_differential_from_config(
      cfg = cfg,
      profiles = Filter(Negate(is.null), list(
        peptide = traces_list,
        proteoform = proteoform_traces,
        protein = protein_traces
      )),
      design_matrix = design_matrix
    )

    if (ncol(data.table::as.data.table(manhattan_result$distances)) < 1L) {
      manhattan_result$distances <- data.table::data.table(
        differential_level = character(),
        entity_id = character(),
        protein_id = character(),
        method = character(),
        contrast = character(),
        pair_id = character(),
        pair_class = character(),
        condition_a = character(),
        sample_a = character(),
        condition_b = character(),
        sample_b = character(),
        distance = numeric()
      )
    }
    manhattan_summary_rds <- save_rds_artifact(
      cfg,
      "manhattan_differential_summary",
      manhattan_result$summary
    )
    manhattan_distances_rds <- save_rds_artifact(
      cfg,
      "manhattan_pairwise_distances",
      manhattan_result$distances
    )
    manhattan_summary_tsv <- differential_write_table(
      file.path(params$output_dir, "manhattan_differential_summary.tsv"),
      manhattan_result$summary
    )
    manhattan_distances_tsv <- differential_write_table(
      file.path(params$output_dir, "manhattan_pairwise_distances.tsv.gz"),
      manhattan_result$distances
    )
    manhattan_files <- c(
      manhattan_summary_rds = manhattan_summary_rds,
      manhattan_pairwise_distances_rds = manhattan_distances_rds,
      manhattan_summary_tsv = manhattan_summary_tsv,
      manhattan_pairwise_distances_tsv = manhattan_distances_tsv
    )
  }

  results_long <- differential_results_long(
    peptide_tests = peptide_tests,
    proteoform_tests = proteoform_tests,
    protein_tests = protein_tests,
    manhattan_summary = manhattan_result$summary,
    params = params
  )

  detailed_files <- c(
    feature_values = differential_write_table(
      file.path(params$output_dir, "differential_feature_values.tsv"),
      feature_vals
    ),
    feature_values_filled = differential_write_table(
      file.path(params$output_dir, "differential_feature_values_filled.tsv"),
      feature_vals_filled
    ),
    peptide_tests = differential_write_table(
      file.path(params$output_dir, "differential_peptide_tests.tsv"),
      peptide_tests
    ),
    proteoform_tests = differential_write_table(
      file.path(params$output_dir, "differential_proteoform_tests.tsv"),
      proteoform_tests
    ),
    protein_tests = differential_write_table(
      file.path(params$output_dir, "differential_protein_tests.tsv"),
      protein_tests
    ),
    differential_results_long = differential_write_table(
      file.path(params$output_dir, "differential_results_long.tsv"),
      results_long
    )
  )

  summary_source <- switch(
    params$summary_level,
    peptide = peptide_tests,
    protein = protein_tests,
    proteoform = proteoform_tests,
    stop("Unsupported differential_abundance.summary_level: ", params$summary_level)
  )
  summary_dt <- differential_viewer_summary(summary_source, level = params$summary_level)
  summary_path <- artifact_file(cfg, "differential_abundance_summary")
  differential_write_table(summary_path, summary_dt)
  report_summary_path <- write_stage_table(cfg, "differential_abundance_summary.tsv", summary_dt)

  volcano_files <- differential_write_volcanoes(params, functions, proteoform_tests, protein_tests)

  stage_summary <- data.table::data.table(
    output_type = c(
      "feature_values",
      "feature_values_filled",
      "peptide_tests",
      "proteoform_tests",
      "protein_tests",
      "differential_results_long",
      "viewer_summary",
      "viewer_summary_report",
      "volcano_plots"
    ),
    file = c(
      unname(detailed_files[["feature_values"]]),
      unname(detailed_files[["feature_values_filled"]]),
      unname(detailed_files[["peptide_tests"]]),
      unname(detailed_files[["proteoform_tests"]]),
      unname(detailed_files[["protein_tests"]]),
      unname(detailed_files[["differential_results_long"]]),
      summary_path,
      report_summary_path,
      paste(volcano_files, collapse = ";")
    ),
    n_rows = c(
      nrow(data.table::as.data.table(feature_vals)),
      nrow(data.table::as.data.table(feature_vals_filled)),
      nrow(data.table::as.data.table(peptide_tests)),
      nrow(data.table::as.data.table(proteoform_tests)),
      nrow(data.table::as.data.table(protein_tests)),
      nrow(results_long),
      nrow(summary_dt),
      nrow(summary_dt),
      NA_integer_
    )
  )
  if (isTRUE(manhattan_result$enabled)) {
    stage_summary <- data.table::rbindlist(
      list(
        stage_summary,
        data.table::data.table(
          output_type = c(
            "manhattan_summary_rds",
            "manhattan_pairwise_distances_rds",
            "manhattan_summary_tsv",
            "manhattan_pairwise_distances_tsv"
          ),
          file = unname(manhattan_files),
          n_rows = c(
            nrow(data.table::as.data.table(manhattan_result$summary)),
            nrow(data.table::as.data.table(manhattan_result$distances)),
            nrow(data.table::as.data.table(manhattan_result$summary)),
            nrow(data.table::as.data.table(manhattan_result$distances))
          )
        )
      ),
      use.names = TRUE,
      fill = TRUE
    )
  }
  stage_summary_path <- write_stage_table(cfg, "differential_abundance_stage_summary.tsv", stage_summary)

  list(
    enabled = TRUE,
    feature_vals = feature_vals,
    feature_vals_filled = feature_vals_filled,
    peptide = peptide_tests,
    proteoform = proteoform_tests,
    protein = protein_tests,
    manhattan = manhattan_result,
    differential_results_long = results_long,
    viewer_summary = summary_dt,
    stage_summary = stage_summary,
    files = c(
      detailed_files,
      manhattan_files,
      viewer_summary = summary_path,
      stage_summary = stage_summary_path
    )
  )
}

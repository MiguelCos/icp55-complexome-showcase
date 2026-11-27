cleavage_read <- function(directory, name, select = NULL) {
  path <- file.path(directory, paste0(name, ".tsv"))

  if (!file.exists(path)) stop("Missing cleavage evidence table: ", path)

  data.table::fread(path, select = select, na.strings = c("", "NA"))
}

cleavage_baseline_inputs <- function(directory, qualified, axis) {
  empty <- list(complete = character(), scores = NULL, groups = NULL)

  if (is.null(directory)) return(empty)

  paths <- file.path(directory, c("interaction_scoring_summary.tsv", "interaction_feature_table.tsv",
    "interaction_pair_scores.tsv", "interaction_candidate_complex_edges.tsv"))

  if (!all(file.exists(paths[1:3]))) return(empty)

  summary <- data.table::fread(paths[1])

  nodes <- data.table::fread(paths[2], select = c("condition", "node_id", "protein_id", "apex"))

  scores <- data.table::fread(paths[3], select = c("condition", "source_node_id", "target_node_id", "pair_id", "interaction_score"))

  scores[, `:=`(first = pmin(source_node_id, target_node_id), second = pmax(source_node_id, target_node_id))]

  node_check <- nodes[, .(actual_nodes = .N, unique_nodes = data.table::uniqueN(node_id)), by = condition]

  score_check <- scores[, .(actual_scores = .N, unique_scores = data.table::uniqueN(.SD),
    finite_scores = sum(is.finite(interaction_score))), by = condition, .SDcols = c("first", "second")]

  checks <- merge(summary, node_check, by = "condition", all.x = TRUE)

  checks <- merge(checks, score_check, by = "condition", all.x = TRUE)

  complete <- checks[status == "ok" & n_feature_nodes == actual_nodes & actual_nodes == unique_nodes &
    n_candidate_pairs == actual_scores & actual_scores == unique_scores & actual_scores == finite_scores, condition]

  endpoints <- unique(data.table::rbindlist(list(scores[, .(condition, node_id = first)],
    scores[, .(condition, node_id = second)], qualified[, .(condition, node_id)])))

  bad <- endpoints[!nodes, on = c("condition", "node_id"), unique(condition)]

  complete <- setdiff(complete, bad)

  # Prove the eligible peak inventory is complete, including when *no* nearby
  # qualified source peak exists. The frozen adapter admits native ccprofiler features.
  filtered_path <- file.path(dirname(directory), "condition_feature_calling",
    "condition_filtered_proteoform_features.tsv")

  if (file.exists(filtered_path)) {
    calls <- data.table::fread(filtered_path, select = c("condition", "condition_feature_id", "decoy", "qvalue"))

    feature_class <- data.table::fread(paths[2], select = c("condition", "node_id", "condition_feature_id",
      "feature_detection_class", "decoy", "qvalue"))

    native <- feature_class[feature_detection_class == "ccprofiler_feature" & decoy == 0 & is.finite(qvalue)]

    native <- native[calls[decoy == 0 & is.finite(qvalue)], on = c("condition", "condition_feature_id"), nomatch = NULL]

    incomplete <- c(native[!qualified, on = c("condition", "node_id"), unique(condition)],
      qualified[!native, on = c("condition", "node_id"), unique(condition)],
      qualified[!is.finite(apex), unique(condition)])

    complete <- setdiff(complete, incomplete)
  } else {
    complete <- character()
  }

  # A scored-edge ceiling or a positive export floor makes absent pairs indeterminate.
  run <- dirname(dirname(dirname(normalizePath(directory, winslash = "/", mustWork = TRUE))))

  config <- file.path(run, "reports", "resolved_pipeline_config.yaml")

  if (file.exists(config)) {
    parameters <- yaml::read_yaml(config)$interaction_scoring

    limit <- parameters$max_pairs
    floor <- parameters$min_interaction_score

    if (length(limit)) complete <- setdiff(complete, checks[actual_scores >= limit, condition])
    if (length(floor) && floor > 0) complete <- character()
  } else {
    complete <- character()
  }

  grouped <- if (file.exists(paths[4])) {
    data.table::fread(paths[4], select = c("condition", "pair_id", "condition_complex_id"))[,
      .(groups = paste(sort(unique(condition_complex_id)), collapse = "; ")), by = .(condition, pair_id)]
  } else NULL

  list(complete = complete, scores = scores, groups = grouped)
}

cleavage_read_native_tests <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)

  fields <- names(data.table::fread(path, nrows = 0L))

  keep <- intersect(fields, c("method", "entity_level", "entity_id", "protein_id", "proteoform_id",
    "feature_id", "apex", "contrast", "p_value", "adjusted_p_value", "q_value", "effect_name",
    "effect_value", "log2fc", "profile_area_log2FC", "test_status", "included_in_test",
    "n_imputed_fraction_values", "n_valid_profiles_numerator", "n_valid_profiles_denominator",
    "missing_profile_policy", "zero_profile_policy", "p_adjust_method", "is_exploratory",
    "contrast_numerator", "contrast_denominator", "manhattan_mean_between", "manhattan_mean_within",
    "manhattan_delta", "manhattan_ratio", "manhattan_log2_ratio", "profile_normalization", "n_profiles_numerator",
    "n_profiles_denominator", "n_between_expected", "n_between", "n_within_expected", "n_within",
    "profile_area_mean_numerator", "profile_area_mean_denominator", "differential_level", "test"))

  data.table::fread(path, select = keep)
}

write_cleavage_evidence_tables <- function(migration_dir, annotation_dir, baseline_dir, output_dir,
                                           patterns = list(), contrast = NULL, native_da_file = NULL,
                                           native_membership_file = NULL, priority = list()) {
  if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE, no.. = TRUE))) {
    stop("Cleavage evidence output already contains files: ", output_dir)
  }

  peak_dir <- file.path(migration_dir, "peaks")

  original <- cleavage_read(file.path(migration_dir, "conventional"), "nodes")

  axis <- cleavage_read(annotation_dir, "axis")

  baseline <- cleavage_baseline_inputs(baseline_dir, original, axis)

  settings_paths <- file.path(migration_dir, c("settings.yaml", "resolved.yaml"))

  recorded_path <- settings_paths[file.exists(settings_paths)][1L]

  if (!is.na(recorded_path)) {
    recorded <- yaml::read_yaml(recorded_path)

    baseline$apex_tolerance <- recorded$network$apex_tolerance
  }

  if (is.null(baseline$apex_tolerance)) {
    baseline$apex_tolerance <- semispecific_network_defaults()$apex_tolerance
  }

  native_membership <- if (!is.null(native_membership_file) && file.exists(native_membership_file)) {
    data.table::fread(native_membership_file)
  } else NULL

  tables <- assemble_cleavage_evidence(
    inventory = cleavage_read(annotation_dir, "inventory"),
    observed_pairs = cleavage_read(annotation_dir, "pairs"),
    axis = axis,
    measured = data.table::as.data.table(readRDS(file.path(annotation_dir, "native_support.rds"))),
    lane_support = cleavage_read(annotation_dir, "lane_support"),
    peak_nodes = cleavage_read(peak_dir, "nodes"),
    comparisons = cleavage_read(peak_dir, "comparisons"),
    peak_areas = cleavage_read(peak_dir, "paired_areas"),
    amount_table = cleavage_read(annotation_dir, "paired_amounts"),
    native_tests = cleavage_read_native_tests(native_da_file),
    native_membership = native_membership,
    original = original,
    scored_edges = cleavage_read(file.path(migration_dir, "network"), "edges"),
    edge_lanes = cleavage_read(file.path(migration_dir, "network"), "lane_evidence"),
    baseline = baseline,
    patterns = patterns,
    contrast = contrast,
    priority = priority
  )

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  paths <- file.path(output_dir, paste0(names(tables), ".tsv"))

  for (i in seq_along(paths)) data.table::fwrite(tables[[i]], paths[i], sep = "\t", na = "")

  invisible(stats::setNames(paths, names(tables)))
}

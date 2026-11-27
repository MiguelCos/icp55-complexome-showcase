# Read existing calls and measurements on their original native lane axes.
semispecific_network_design <- function(annotation, calibration_traces) {
  annotation <- data.table::as.data.table(annotation)
  physical_column <- if ("raw_fraction_number" %in% names(annotation)) "raw_fraction_number" else "fraction_number"
  design <- annotation[, .(
    sample, condition, replicate, filename, fraction_number,
    native_fraction = get(physical_column)
  )]

  if (anyNA(design) || anyDuplicated(design, by = c("sample", "native_fraction")) ||
      anyDuplicated(design, by = c("sample", "fraction_number")) || anyDuplicated(design$filename)) {
    stop("The retained fraction annotation must identify each lane and native slice once.")
  }

  lanes <- unique(design[, .(sample, condition, replicate)])

  if (anyDuplicated(lanes$sample) || anyDuplicated(lanes, by = c("condition", "replicate"))) {
    stop("Each biological replicate must identify exactly one lane within its condition.")
  }

  calibration <- data.table::rbindlist(lapply(names(calibration_traces), function(lane) {
    fractions <- data.table::as.data.table(calibration_traces[[lane]]$fraction_annotation)

    if (!"molecular_weight" %in% names(fractions)) return(NULL)

    fractions[, .(sample = lane, filename, calibrated_mw = as.numeric(molecular_weight))]
  }))

  design[, calibrated_mw := NA_real_]

  if (nrow(calibration)) {
    if (anyDuplicated(calibration, by = c("sample", "filename"))) {
      stop("A native lane fraction has multiple archived mass calibrations.")
    }

    design[calibration, on = .(sample, filename), calibrated_mw := i.calibrated_mw]
  }

  design[, fraction := fraction_number]

  return(design[])
}

semispecific_conventional_nodes <- function(features, filtered_peaks, design) {
  # The original interaction table supplies native entity resolution and IDs.
  # Admission uses the condition-filtered, q-valued target calls.
  qualified <- filtered_peaks[decoy == 0 & is.finite(qvalue), .(condition, condition_feature_id)]

  if (anyDuplicated(qualified)) stop("Duplicate target peak IDs in the condition feature calls.")

  nodes <- features[qualified, on = .(condition, condition_feature_id), nomatch = NULL][
    feature_detection_class == "ccprofiler_feature" & decoy == 0 & is.finite(qvalue)]

  if (anyDuplicated(nodes, by = c("condition", "node_id"))) {
    stop("Conventional peak IDs must be unique within each condition.")
  }

  # A processed boundary is physically comparable within condition when all
  # contributing lanes map its coordinate to the same native slice.
  axis <- unique(design[, .(condition, fraction_number, native_fraction)])

  axis <- axis[, .(native_fraction = if (.N == 1L) native_fraction else NA_integer_),
    by = .(condition, fraction_number)]

  nodes[, `:=`(processed_apex = apex, processed_left = left_pp, processed_right = right_pp)]

  for (boundary in c("apex", "left_pp", "right_pp")) {
    nodes[, (boundary) := axis[nodes, on = c("condition", fraction_number = boundary), native_fraction]]
  }

  nodes[, `:=`(node_class = "conventional", left = left_pp, right = right_pp)]

  nodes[, identity_id := data.table::fifelse(
    feature_resolution_class == "proteoform_specific_feature",
    NA_character_,
    paste0("protein:", protein_id)
  )]

  return(nodes[])
}

semispecific_conventional_coverage <- function(features, nodes) {
  by_class <- c("condition", "feature_detection_class", "feature_resolution_class")

  coverage <- features[, .(n_frozen_nodes = .N), by = by_class]

  selected <- nodes[, .(
    n_qualified_targets = .N,
    n_with_physical_apex = sum(!is.na(apex)),
    n_with_measured_peak = sum(n_measured_lanes_in_peak > 0L),
    n_measured_in_two_lanes = sum(n_measured_lanes_in_peak >= 2L)
  ), by = by_class]

  coverage <- merge(coverage, selected, by = by_class, all.x = TRUE)

  for (column in setdiff(names(selected), by_class)) {
    data.table::set(coverage, which(is.na(coverage[[column]])), column, 0L)
  }

  return(coverage[])
}

semispecific_network_inputs <- function(scientific_run, evidence_run, min_reference_sequences = 3L) {
  if (length(min_reference_sequences) != 1L || !is.finite(min_reference_sequences) ||
      min_reference_sequences < 1L || min_reference_sequences != floor(min_reference_sequences)) {
    stop("min_reference_sequences must be a positive whole number.")
  }

  evidence <- file.path(evidence_run, "reports", "proteolytic_features")

  output <- file.path(scientific_run, "data", "output")

  paths <- c(
    inventory = file.path(evidence, "reference_inventory.tsv"),
    support = file.path(evidence, "native_support.rds"),
    design = file.path(scientific_run, "rds", "fraction_annotation_post_exclusion.rds"),
    calibration = file.path(scientific_run, "rds", "protein_traces_independent.rds"),
    filtered_peaks = file.path(output, "condition_feature_calling", "condition_filtered_proteoform_features.tsv"),
    conventional = file.path(output, "interaction_scoring", "interaction_feature_table.tsv")
  )

  mandatory <- paths[c("inventory", "support", "design")]
  if (any(!file.exists(mandatory))) {
    stop("Missing frozen analysis inputs: ", paste(mandatory[!file.exists(mandatory)], collapse = ", "))
  }

  if (normalizePath(scientific_run) != normalizePath(evidence_run)) {
    receipts <- c(
      scientific_receipt = file.path(scientific_run, "scientific_inputs.tsv"),
      evidence_receipt = file.path(evidence_run, "scientific_inputs.tsv")
    )

    if (!all(file.exists(receipts))) stop("Separate scientific and evidence runs require matching input receipts.")

    hashes <- lapply(receipts, function(path) {
      data.table::fread(path, select = c("relative_project_path", "sha256"))[order(relative_project_path)]
    })

    if (!nrow(hashes[[1L]]) || !identical(hashes[[1L]], hashes[[2L]])) {
      stop("The scientific and evidence runs have different frozen inputs.")
    }

    paths <- c(paths, receipts)
  }

  semispecific_inputs_from_measurements(
    inventory = data.table::fread(paths[["inventory"]]),
    support = readRDS(paths[["support"]]),
    paths = paths,
    min_reference_sequences = min_reference_sequences
  )
}

semispecific_inputs_from_measurements <- function(inventory, support, paths, min_reference_sequences) {
  if (anyDuplicated(inventory, by = c("protein_id", "peptide_id"))) {
    stop("The reference inventory has more than one row per protein and source peptide ID.")
  }

  design <- semispecific_network_design(
    annotation = readRDS(paths[["design"]]),
    calibration_traces = if (file.exists(paths[["calibration"]])) readRDS(paths[["calibration"]]) else list()
  )

  support <- data.table::as.data.table(support)

  join <- c("sample", "condition", "replicate", fraction_number = "fraction")

  physical <- design[support, on = join, native_fraction]

  if (anyNA(physical) || ("native_fraction" %in% names(support) &&
      !isTRUE(all(support$native_fraction == physical)))) {
    stop("Stored source observations do not match the frozen physical fraction design.")
  }

  support[, native_fraction := physical]

  if (anyDuplicated(support, by = c("sample", "native_fraction", "protein_id", "peptide_id"))) {
    stop("Duplicate source peptide observations in a native fraction.")
  }

  signal <- semispecific_peptide_response(support)

  references <- semispecific_parent_references(inventory, signal$measured, design, min_reference_sequences)

  native_available <- all(file.exists(paths[c("conventional", "filtered_peaks")]))
  if (native_available) {
    features <- data.table::fread(paths[["conventional"]])
    nodes <- semispecific_conventional_nodes(
      features = features, filtered_peaks = data.table::fread(paths[["filtered_peaks"]]), design = design
    )
    conventional <- semispecific_conventional_profiles(nodes, inventory, signal$measured, design)
    coverage <- semispecific_conventional_coverage(features, conventional$nodes)
    coverage[, source_status := "complete native peak and feature tables"]
  } else {
    nodes <- data.table::data.table(condition = character(), node_id = character(), protein_id = character(),
      gene_name = character(), entity_id = character(), condition_feature_id = character(), identity_id = character(),
      feature_resolution_class = character(), feature_detection_class = character(), node_class = character(),
      apex = integer(), left = integer(), right = integer(), n_measured_lanes_in_peak = integer())
    conventional <- list(nodes = nodes, traces = data.table::data.table(condition = character(), node_id = character(),
      sample = character(), replicate = design$replicate[0], fraction = integer(), intensity = numeric()),
      members = data.table::data.table(condition = character(), protein_id = character(), node_id = character(),
        peptide_id = character(), mapping_eligible = logical()))
    coverage <- unique(design[, .(condition)])
    coverage[, `:=`(feature_detection_class = NA_character_, feature_resolution_class = NA_character_,
      n_frozen_nodes = NA_integer_, n_qualified_targets = NA_integer_, n_with_physical_apex = NA_integer_,
      n_with_measured_peak = NA_integer_, n_measured_in_two_lanes = NA_integer_,
      source_status = "native peak or feature table unavailable")]
  }

  return(list(
    inventory = inventory,
    support = support,
    design = design,
    nodes = conventional$nodes,
    traces = conventional$traces,
    conventional_members = conventional$members,
    coverage = coverage,
    parent_traces = references$traces,
    reference_peptides = references$peptides,
    response_factors = signal$factors,
    input_paths = paths
  ))
}

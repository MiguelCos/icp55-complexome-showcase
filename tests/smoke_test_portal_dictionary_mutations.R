#!/usr/bin/env Rscript

required_packages <- c("data.table", "digest", "jsonlite")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("portal dictionary mutation test requires packages: ", paste(missing_packages, collapse = ","), call. = FALSE)
}

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
main_dir <- file.path(repo_root, "main")
options(standard_pipeline.main_dir = main_dir)
source(file.path(main_dir, "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(main_dir, "support_scripts", "data_viewer.R"), local = FALSE)

dictionary <- data_viewer_portal_load_dictionary()
mode <- "quantitative"
profile_columns <- c("A|1", "B|1")
metadata <- list(
  MAINTITLE = "Dictionary mutation fixture",
  SHORT = "DICTIONARY_MUTATION",
  COMMENTS = "Synthetic contract fixture.",
  LEGEND = "Normalized abundance.",
  VERSION = "test-1",
  SPECIES = "Homo sapiens",
  TAXONOMY_ID = 9606L,
  PIPELINE = "complexProteoformTerminomics",
  SOURCE_LEVEL = "combined",
  ID_COLUMN = "Viewer_ID",
  FEATURE_TYPE_COLUMN = "feature_type",
  PROFILE_COLUMN_PATTERN = "^[^|]+\\|[1-9][0-9]*$",
  MW = list(100, 80),
  dataset_mode = mode,
  samples = list(
    list(sample_id = "A", condition = "control", replicate = 1L, profile_prefix = "A", batch = "batch-1"),
    list(sample_id = "B", condition = "treated", replicate = 1L, profile_prefix = "B", batch = "batch-1")
  ),
  quantitative_analysis = list(
    abundance_measure = "normalized profile abundance",
    normalization = "test normalization",
    missing_value_policy = "no imputation",
    statistical_methods = list("test"),
    multiple_testing_method = "BH",
    significance_defaults = list(adjusted_p_value = 0.05, absolute_log2_fold_change = 1),
    contrasts = list(list(
      contrast_id = "treated.vs.control",
      numerator = "treated",
      denominator = "control",
      label = "Treated versus control"
    ))
  ),
  software_versions = list(R = "test"),
  configuration_hash = "sha256:test",
  source_checksums = list(input = "sha256:test"),
  created_at = "2026-08-04T12:00:00+00:00",
  modified_sequence_notation = "ProForma-like",
  edge_capping = "uncapped"
)

tables <- list(
  profiles = data.table::data.table(
    feature_type = c("protein", "proteoform"),
    Viewer_ID = c("protein::P1", "proteoform::P2_1"),
    protein_id = c("P1", "P2"),
    proteoform_id = c("", "P2_1"),
    `A|1` = c(10, 5),
    `B|1` = c(20, 4)
  ),
  network_edges = data.table::data.table(
    edge_id = "edge-1", source = "protein::P1", target = "feature::P2",
    score = 0.9, qvalue = 0.01
  ),
  network_nodes = data.table::data.table(
    protein_id = c("P1", "P2"),
    node_id = c("protein::P1", "feature::P2"),
    gene_name = c("GENE1", "GENE2"),
    node_feature_type = c("protein", "proteoform"),
    degree = c(1L, 1L),
    n_called_features = c(1L, 1L),
    n_protein_features = c(1L, 0L),
    n_proteoform_features = c(0L, 1L),
    label = c("GENE1 | P1", "GENE2 | P2")
  ),
  differential_abundance = data.table::data.table(
    result_id = "result-1",
    analysis_unit_id = "unit-1",
    profile_id = "protein::P1",
    contrast_id = "treated.vs.control",
    log2_fold_change = 1.5,
    p_value = 0.01,
    adjusted_p_value = 0.02,
    significant = "true",
    direction = "up"
  ),
  profile_differential = data.table::data.table(
    result_id = "profile-result-1",
    analysis_unit_id = "profile-unit-1",
    profile_id = "protein::P1",
    contrast_id = "treated.vs.control",
    method = "manhattan",
    p_value = 0.03,
    adjusted_p_value = 0.04
  ),
  peptide_map = data.table::data.table(
    protein_id = "P1",
    peptide_sequence = "PEPTIDE",
    start = 2L,
    end = 8L,
    modified_sequence = "PEP[+80]TIDE",
    peptide_id = "peptide-1",
    proteoform_id = "",
    protein_length = 20L,
    has_identified_ptm = "true"
  ),
  profile_point_stats = data.table::data.table(
    profile_id = "protein::P1",
    profile_col = "A|1",
    n_identified_peptides = 1L,
    raw_intensity = 100,
    normalized_intensity = 12,
    profile_intensity = 10
  ),
  sample_annotations = data.table::data.table(
    sample_id = c("A", "B"),
    profile_prefix = c("A", "B"),
    condition = c("control", "treated"),
    replicate = c(1L, 1L)
  ),
  profile_peptide_evidence = data.table::data.table(
    profile_id = "protein::P1",
    profile_index = 1L,
    peptide_id = "peptide-1",
    peptide_sequence = "PEPTIDE",
    modified_sequence = "PEP[+80]TIDE",
    raw_intensity = 100,
    normalized_intensity = 10,
    q_value = 0.01
  )
)

cat("[1/9] Baseline dictionary instance and all artifact schemas validate\n")
stopifnot(data_viewer_portal_validate_metadata_schema(metadata, dictionary, mode)$valid)
for (artifact in names(tables)) {
  check <- data_viewer_portal_validate_table_schema(
    tables[[artifact]], artifact, dictionary, mode, profile_columns, require_nonempty = TRUE
  )
  if (!check$valid) stop(artifact, ": ", paste(check$errors, collapse = "; "), call. = FALSE)
}
baseline_relations <- data_viewer_portal_validate_foreign_keys(
  c(tables, list(metadata = metadata)), dictionary, profile_columns = profile_columns
)
stopifnot(baseline_relations$valid, !length(baseline_relations$warnings))

cat("[2/9] Every required TSV column and nested metadata field is mutation-tested\n")
required_column_mutations <- 0L
for (artifact in names(tables)) {
  required_columns <- data_viewer_portal_required_columns(dictionary, artifact, mode)
  for (column in required_columns) {
    candidate <- data.table::copy(tables[[artifact]])
    candidate[, (column) := NULL]
    check <- data_viewer_portal_validate_table_schema(
      candidate, artifact, dictionary, mode, profile_columns, require_nonempty = TRUE
    )
    stopifnot(!check$valid, any(grepl("missing columns", check$errors, fixed = TRUE)))
    required_column_mutations <- required_column_mutations + 1L
  }
}

required_metadata_paths <- function(fields, mode, prefix = list()) {
  output <- list()
  for (name in names(fields)) {
    spec <- fields[[name]]
    if (data_viewer_portal_field_required(spec, mode)) output <- c(output, list(c(prefix, list(name))))
    if (identical(as.character(spec$type), "object")) {
      output <- c(output, required_metadata_paths(spec$fields %||% list(), mode, c(prefix, list(name))))
    }
    if (identical(as.character(spec$type), "array") && identical(as.character(spec$items$type %||% ""), "object")) {
      output <- c(output, required_metadata_paths(spec$items$fields %||% list(), mode, c(prefix, list(name, 1L))))
    }
  }
  output
}

remove_path <- function(value, path) {
  key <- path[[1L]]
  if (length(path) == 1L) {
    value[[key]] <- NULL
    return(value)
  }
  value[[key]] <- remove_path(value[[key]], path[-1L])
  value
}

metadata_paths <- required_metadata_paths(dictionary$artifacts$metadata$fields, mode)
for (path in metadata_paths) {
  candidate <- remove_path(metadata, path)
  check <- data_viewer_portal_validate_metadata_schema(candidate, dictionary, mode)
  stopifnot(!check$valid)
}
stopifnot(required_column_mutations > 0L, length(metadata_paths) > 0L)

quantitative_without_analysis <- metadata
quantitative_without_analysis$quantitative_analysis <- NULL
stopifnot(!data_viewer_portal_validate_metadata_schema(
  quantitative_without_analysis, dictionary, "quantitative"
)$valid)
network_without_analysis <- quantitative_without_analysis
network_without_analysis$dataset_mode <- "network"
stopifnot(data_viewer_portal_validate_metadata_schema(
  network_without_analysis, dictionary, "network"
)$valid)

cat("[3/9] Every declared nested metadata type and value constraint is mutation-tested\n")
replace_path <- function(value, path, replacement) {
  key <- path[[1L]]
  if (length(path) == 1L) {
    value[key] <- list(replacement)
    return(value)
  }
  child <- replace_path(value[[key]], path[-1L], replacement)
  value[key] <- list(child)
  value
}

metadata_schema_nodes <- function(fields, value, prefix = list()) {
  output <- list()
  for (name in names(fields)) {
    spec <- fields[[name]]
    path <- c(prefix, list(name))
    current <- value[[name]]
    output <- c(output, list(list(path = path, spec = spec, value = current)))
    type <- as.character(spec$type)
    if (identical(type, "object") && length(spec$fields %||% list())) {
      output <- c(output, metadata_schema_nodes(spec$fields, current, path))
    }
    if (identical(type, "array") && length(current)) {
      item_spec <- spec$items %||% list()
      item_path <- c(path, list(1L))
      item <- current[[1L]]
      output <- c(output, list(list(path = item_path, spec = item_spec, value = item)))
      if (identical(as.character(item_spec$type %||% ""), "object") && length(item_spec$fields %||% list())) {
        output <- c(output, metadata_schema_nodes(item_spec$fields, item, item_path))
      }
    }
  }
  output
}

count_metadata_schema_nodes <- function(fields) {
  count <- 0L
  for (spec in fields) {
    count <- count + 1L
    if (identical(as.character(spec$type), "object")) {
      count <- count + count_metadata_schema_nodes(spec$fields %||% list())
    }
    if (identical(as.character(spec$type), "array")) {
      item_spec <- spec$items %||% list()
      count <- count + 1L
      if (identical(as.character(item_spec$type %||% ""), "object")) {
        count <- count + count_metadata_schema_nodes(item_spec$fields %||% list())
      }
    }
  }
  count
}

path_label <- function(path) {
  parts <- vapply(path, function(part) {
    if (is.numeric(part)) paste0("[", part, "]") else as.character(part)
  }, character(1))
  paste0("metadata.", paste(parts, collapse = "."))
}

expect_metadata_invalid <- function(candidate, label, mutation) {
  check <- data_viewer_portal_validate_metadata_schema(candidate, dictionary, mode)
  if (check$valid) stop(label, " accepted invalid ", mutation, " mutation.", call. = FALSE)
  invisible(check)
}

expect_metadata_valid <- function(candidate, label, mutation) {
  check <- data_viewer_portal_validate_metadata_schema(candidate, dictionary, mode)
  if (!check$valid) {
    stop(
      label, " rejected valid ", mutation, " mutation: ",
      paste(check$errors, collapse = "; "),
      call. = FALSE
    )
  }
  invisible(check)
}

metadata_nodes <- metadata_schema_nodes(dictionary$artifacts$metadata$fields, metadata)
stopifnot(length(metadata_nodes) == count_metadata_schema_nodes(dictionary$artifacts$metadata$fields))
metadata_types <- vapply(metadata_nodes, function(node) as.character(node$spec$type), character(1))
stopifnot(setequal(unique(metadata_types), c("array", "integer", "number", "object", "string")))

metadata_type_mutations <- integer()
metadata_null_rejections <- 0L
metadata_null_acceptances <- 0L
metadata_constraint_mutations <- integer()
record_mutation <- function(counts, name) {
  current <- if (name %in% names(counts)) counts[[name]] else 0L
  counts[[name]] <- current + 1L
  counts
}

for (node in metadata_nodes) {
  spec <- node$spec
  type <- as.character(spec$type)
  label <- path_label(node$path)
  wrong_type <- switch(
    type,
    string = 7L,
    integer = "7",
    number = "7",
    boolean = "true",
    object = "not-an-object",
    array = "not-an-array"
  )
  expect_metadata_invalid(replace_path(metadata, node$path, wrong_type), label, "native JSON type")
  metadata_type_mutations <- record_mutation(metadata_type_mutations, type)

  null_candidate <- replace_path(metadata, node$path, NULL)
  if (isTRUE(spec$nullable)) {
    expect_metadata_valid(null_candidate, label, "nullable JSON null")
    metadata_null_acceptances <- metadata_null_acceptances + 1L
  } else {
    expect_metadata_invalid(null_candidate, label, "non-nullable JSON null")
    metadata_null_rejections <- metadata_null_rejections + 1L
  }

  if (!is.null(spec$fixed_value)) {
    expect_metadata_invalid(replace_path(metadata, node$path, "__not_the_fixed_value__"), label, "fixed value")
    metadata_constraint_mutations <- record_mutation(metadata_constraint_mutations, "fixed_value")
  }
  if (length(spec$allowed_values %||% list())) {
    expect_metadata_invalid(replace_path(metadata, node$path, "__outside_allowed_values__"), label, "allowed values")
    metadata_constraint_mutations <- record_mutation(metadata_constraint_mutations, "allowed_values")
  }
  if (nzchar(as.character(spec$pattern %||% ""))) {
    expect_metadata_invalid(replace_path(metadata, node$path, "__pattern_mismatch__"), label, "pattern")
    metadata_constraint_mutations <- record_mutation(metadata_constraint_mutations, "pattern")
  }
  if (is.finite(suppressWarnings(as.integer(spec$min_length %||% NA_integer_)))) {
    expect_metadata_invalid(replace_path(metadata, node$path, ""), label, "minimum string length")
    metadata_constraint_mutations <- record_mutation(metadata_constraint_mutations, "min_length")
  }
  minimum <- suppressWarnings(as.numeric(spec$minimum %||% NA_real_))
  if (is.finite(minimum)) {
    expect_metadata_invalid(replace_path(metadata, node$path, minimum - 1), label, "minimum")
    metadata_constraint_mutations <- record_mutation(metadata_constraint_mutations, "minimum")
  }
  maximum <- suppressWarnings(as.numeric(spec$maximum %||% NA_real_))
  if (is.finite(maximum)) {
    expect_metadata_invalid(replace_path(metadata, node$path, maximum + 1), label, "maximum")
    metadata_constraint_mutations <- record_mutation(metadata_constraint_mutations, "maximum")
  }
  exclusive_minimum <- suppressWarnings(as.numeric(spec$exclusive_minimum %||% NA_real_))
  if (is.finite(exclusive_minimum)) {
    expect_metadata_invalid(replace_path(metadata, node$path, exclusive_minimum), label, "exclusive minimum")
    metadata_constraint_mutations <- record_mutation(metadata_constraint_mutations, "exclusive_minimum")
  }
  min_items <- suppressWarnings(as.integer(spec$min_items %||% NA_integer_))
  if (is.finite(min_items)) {
    empty_candidate <- replace_path(metadata, node$path, list())
    if (min_items > 0L) {
      expect_metadata_invalid(empty_candidate, label, "minimum array items")
    } else {
      expect_metadata_valid(empty_candidate, label, "zero-item array boundary")
    }
    metadata_constraint_mutations <- record_mutation(metadata_constraint_mutations, "min_items")
  }
  if (isTRUE(spec$unique_items)) {
    duplicated_items <- list(node$value[[1L]], node$value[[1L]])
    expect_metadata_invalid(replace_path(metadata, node$path, duplicated_items), label, "unique array items")
    metadata_constraint_mutations <- record_mutation(metadata_constraint_mutations, "unique_items")
  }
  if (nzchar(as.character(spec$format %||% ""))) {
    expect_metadata_invalid(replace_path(metadata, node$path, "not-a-date-time"), label, "format")
    metadata_constraint_mutations <- record_mutation(metadata_constraint_mutations, "format")
  }
}

declared_constraints <- c(
  fixed_value = sum(vapply(metadata_nodes, function(node) !is.null(node$spec$fixed_value), logical(1))),
  allowed_values = sum(vapply(metadata_nodes, function(node) length(node$spec$allowed_values %||% list()) > 0L, logical(1))),
  pattern = sum(vapply(metadata_nodes, function(node) nzchar(as.character(node$spec$pattern %||% "")), logical(1))),
  min_length = sum(vapply(metadata_nodes, function(node) is.finite(suppressWarnings(as.integer(node$spec$min_length %||% NA_integer_))), logical(1))),
  minimum = sum(vapply(metadata_nodes, function(node) is.finite(suppressWarnings(as.numeric(node$spec$minimum %||% NA_real_))), logical(1))),
  maximum = sum(vapply(metadata_nodes, function(node) is.finite(suppressWarnings(as.numeric(node$spec$maximum %||% NA_real_))), logical(1))),
  exclusive_minimum = sum(vapply(metadata_nodes, function(node) is.finite(suppressWarnings(as.numeric(node$spec$exclusive_minimum %||% NA_real_))), logical(1))),
  min_items = sum(vapply(metadata_nodes, function(node) is.finite(suppressWarnings(as.integer(node$spec$min_items %||% NA_integer_))), logical(1))),
  unique_items = sum(vapply(metadata_nodes, function(node) isTRUE(node$spec$unique_items), logical(1))),
  format = sum(vapply(metadata_nodes, function(node) nzchar(as.character(node$spec$format %||% "")), logical(1)))
)
observed_constraints <- setNames(integer(length(declared_constraints)), names(declared_constraints))
observed_constraints[names(metadata_constraint_mutations)] <- metadata_constraint_mutations
stopifnot(identical(unname(observed_constraints), unname(declared_constraints)))
stopifnot(metadata_null_rejections + metadata_null_acceptances == length(metadata_nodes))

integer_as_json_number <- metadata
integer_as_json_number$TAXONOMY_ID <- 9606
expect_metadata_valid(integer_as_json_number, "metadata.TAXONOMY_ID", "integer-valued JSON number")

empty_json_object <- jsonlite::fromJSON("{}", simplifyVector = FALSE)
empty_json_array <- jsonlite::fromJSON("[]", simplifyVector = FALSE)
stopifnot(!is.null(names(empty_json_object)), is.null(names(empty_json_array)))
expect_metadata_invalid(
  replace_path(metadata, list("samples"), empty_json_object),
  "metadata.samples",
  "empty JSON object in place of an array"
)
expect_metadata_valid(
  replace_path(metadata, list("samples"), empty_json_array),
  "metadata.samples",
  "zero-length JSON array boundary"
)
expect_metadata_invalid(
  replace_path(metadata, list("software_versions"), empty_json_array),
  "metadata.software_versions",
  "empty JSON array in place of an object"
)
expect_metadata_valid(
  replace_path(metadata, list("software_versions"), empty_json_object),
  "metadata.software_versions",
  "empty JSON object"
)
metadata_empty_container_mutations <- 2L

cat("[4/9] Primitive TSV types, nullability, ranges, enums, and dynamic columns are mutation-tested\n")
type_mutations <- integer()
for (artifact in names(tables)) {
  specs <- dictionary$artifacts[[artifact]]$columns %||% list()
  for (column in intersect(names(specs), names(tables[[artifact]]))) {
    spec <- specs[[column]]
    type <- as.character(spec$type)
    candidate <- data.table::copy(tables[[artifact]])
    invalid <- switch(
      type,
      number = "not-a-number",
      integer = "1.5",
      boolean = "TRUE",
      string = if (length(spec$allowed_values %||% list()) || nzchar(as.character(spec$pattern %||% ""))) "__invalid__" else NA_character_,
      NA_character_
    )
    if (is.na(invalid) && isTRUE(spec$nullable)) next
    candidate[, (column) := as.character(get(column))]
    data.table::set(candidate, i = 1L, j = column, value = invalid)
    check <- data_viewer_portal_validate_table_schema(
      candidate, artifact, dictionary, mode, profile_columns, require_nonempty = TRUE
    )
    stopifnot(!check$valid)
    current <- if (type %in% names(type_mutations)) type_mutations[[type]] else 0L
    type_mutations[[type]] <- current + 1L
  }
}
negative_profile <- data.table::copy(tables$profiles)
negative_profile[[profile_columns[[1L]]]][[1L]] <- -1
stopifnot(!data_viewer_portal_validate_table_schema(
  negative_profile, "profiles", dictionary, mode, profile_columns, require_nonempty = TRUE
)$valid)
stopifnot(all(c("string", "integer", "number", "boolean") %in% names(type_mutations)))

cat("[5/9] Every declared primary and unique key is mutation-tested\n")
key_mutations <- 0L
for (artifact in names(tables)) {
  spec <- dictionary$artifacts[[artifact]]
  key_sets <- c(list(spec$primary_key %||% list()), spec$unique_keys %||% list())
  for (key in key_sets) {
    if (!length(key)) next
    candidate <- data.table::rbindlist(list(tables[[artifact]], tables[[artifact]][1L]), use.names = TRUE, fill = TRUE)
    check <- data_viewer_portal_validate_table_schema(
      candidate, artifact, dictionary, mode, profile_columns, require_nonempty = TRUE
    )
    stopifnot(!check$valid, any(grepl("not unique", check$errors, fixed = TRUE)))
    key_mutations <- key_mutations + 1L
  }
}
stopifnot(key_mutations > 0L)

cat("[6/9] Every declared foreign key is broken and detected at its MUST/SHOULD level\n")
foreign_key_mutations <- 0L
for (artifact in names(tables)) {
  rules <- dictionary$artifacts[[artifact]]$foreign_keys %||% list()
  for (rule in rules) {
    candidate <- lapply(tables, data.table::copy)
    source_column <- data_viewer_portal_schema_strings(rule$columns)[[1L]]
    data.table::set(candidate[[artifact]], i = 1L, j = source_column, value = "__missing_foreign_key__")
    check <- data_viewer_portal_validate_foreign_keys(
      c(candidate, list(metadata = metadata)),
      dictionary,
      artifact = artifact,
      profile_columns = profile_columns
    )
    if (identical(as.character(rule$level), "must")) {
      stopifnot(!check$valid, length(check$errors) > 0L)
    } else {
      stopifnot(check$valid, length(check$warnings) > 0L)
    }
    foreign_key_mutations <- foreign_key_mutations + 1L
  }
}
stopifnot(foreign_key_mutations > 0L)

cat("[7/9] Representative in-memory cross-artifact semantics fail as declared\n")
cross_tables <- tables
cross_tables$network_nodes <- data.table::copy(cross_tables$network_nodes)
cross_tables$network_nodes[node_id == "feature::P2", protein_id := "missing"]
cross_check <- data_viewer_portal_validate_tables(cross_tables, metadata, mode, profile_columns, dictionary)
stopifnot(!cross_check$valid, any(grepl("neither a direct Viewer_ID", cross_check$errors, fixed = TRUE)))

cross_tables <- tables
cross_tables$peptide_map <- data.table::copy(cross_tables$peptide_map)
cross_tables$peptide_map[, end := protein_length + 1L]
cross_check <- data_viewer_portal_validate_tables(cross_tables, metadata, mode, profile_columns, dictionary)
stopifnot(!cross_check$valid, any(grepl("coordinates", cross_check$errors, ignore.case = TRUE)))

cross_tables <- tables
cross_tables$profile_point_stats <- data.table::copy(cross_tables$profile_point_stats)
cross_tables$profile_point_stats[, profile_intensity := profile_intensity + 10]
cross_check <- data_viewer_portal_validate_tables(cross_tables, metadata, mode, profile_columns, dictionary)
stopifnot(!cross_check$valid, any(grepl("profile intensities differ", cross_check$errors, fixed = TRUE)))

cat("[8/9] Every declared cross-artifact rule is mutation-tested against a package\n")
cross_rule_ids <- vapply(
  dictionary$cross_artifact_rules %||% list(),
  function(rule) as.character(rule$rule_id),
  character(1)
)
stopifnot(length(cross_rule_ids) == 15L, !anyDuplicated(cross_rule_ids))

bundle_tmp <- tempfile("portal_cross_rule_mutations_")
dir.create(bundle_tmp, recursive = TRUE)
on.exit(unlink(bundle_tmp, recursive = TRUE, force = TRUE), add = TRUE)

raw_profiles <- data.table::data.table(
  entity_key = c("protein::P1", "proteoform::P2_1"),
  entity_id = c("P1", "P2_1"),
  entity_type = c("protein", "proteoform"),
  protein_id = c("P1", "P2"),
  gene_name = c("GENE1", "GENE2"),
  protein_name = c("Protein One", "Protein Two"),
  proteoform_id = c("", "P2_1"),
  peptide_id = c("", ""),
  predicted_mw_kda = c(50, 60),
  `A|1` = c(10, 5),
  `B|1` = c(20, 4)
)
raw_fractions <- data.table::data.table(
  sample = c("A", "B"),
  condition = c("control", "treated"),
  replicate = c(1L, 1L),
  fraction_order = c(1L, 1L),
  original_fraction = c("F1", "F1"),
  profile_column = profile_columns,
  calibrated_mw = c(100, 80)
)
raw_tables <- list(
  interaction_edges = data.table::data.table(
    edge_id = "edge-1",
    source_entity_key = "protein::P1",
    target_entity_key = "feature::P2",
    source_protein = "P1",
    target_protein = "P2",
    source_gene = "GENE1",
    target_gene = "GENE2",
    source_node_class = "protein",
    target_node_class = "proteoform",
    interaction_score = 0.9,
    qvalue = 0.01,
    condition = "treated"
  ),
  differential_results = data.table::data.table(
    result_id = "da-1",
    entity_level = "protein",
    entity_key = "protein::P1",
    protein_id = "P1",
    method = "ccprofiler",
    contrast = "treated.vs.control",
    feature_id = "peak-1",
    apex = 1,
    p_value = 0.01,
    adjusted_p_value = 0.02,
    q_value = 0.02,
    effect_name = "log2FC",
    effect_value = 1.5,
    log2fc = 1.5,
    test_status = "ok",
    is_exploratory = FALSE
  ),
  peptides = data.table::data.table(
    protein_id = "P1",
    peptide_sequence = "PEPTIDE",
    start = 2L,
    end = 8L,
    modified_sequence = "PEP[+80]TIDE",
    peptide_id = "peptide-1",
    proteoform_id = "",
    protein_length = 20L
  ),
  profile_point_stats = data.table::data.table(
    entity_key = "protein::P1",
    profile_column = "A|1",
    n_identified_peptides = 1L,
    raw_intensity = 100,
    normalized_intensity = 10
  ),
  fraction_peptide_evidence = data.table::data.table(
    entity_key = c("protein::P1", "proteoform::P2_1"),
    profile_column = c("A|1", "B|1"),
    peptide_id = c("peptide-1", "peptide-2"),
    peptide_sequence = c("PEPTIDE", "SECOND"),
    modified_sequence = c("PEP[+80]TIDE", "SECOND"),
    raw_intensity = c(100, 50),
    normalized_intensity = c(10, 4),
    q_value = c(0.01, 0.02)
  )
)
raw_cfg <- list(
  project = list(id = "cross_rule_mutations", taxonomy_id = 9606),
  conditions = list(control = "control", treatment = "treated"),
  normalization = list(method = "test normalization")
)
raw_metadata <- list(
  MAINTITLE = "Cross-rule mutation fixture",
  SPECIES = "Homo sapiens",
  COMMENTS = "Synthetic contract fixture.",
  MW = c(100, 80)
)
raw_project <- list(
  id = "cross_rule_mutations",
  title = "Cross-rule mutation fixture",
  species = "Homo sapiens",
  version = "test-1"
)

base_bundle <- file.path(bundle_tmp, "base")
base_result <- write_complexome_portal_package(
  tables = raw_tables,
  profile_wide = raw_profiles,
  profile_columns = profile_columns,
  fractions = raw_fractions,
  cfg = raw_cfg,
  metadata_source = raw_metadata,
  project = raw_project,
  output_dir = base_bundle,
  dataset_mode = mode,
  portal_cfg = list(
    dataset_id = "cross_rule_mutations",
    taxonomy_id = 9606,
    evidence = list(shard_count = 8L),
    significance = list(adjusted_p_value = 0.05, absolute_log2_fold_change = 1)
  ),
  create_zip = FALSE
)
stopifnot(validate_complexome_portal_package(base_result$output_dir, deep = TRUE)$valid)

network_bundle <- file.path(bundle_tmp, "network_base")
network_result <- write_complexome_portal_package(
  tables = raw_tables,
  profile_wide = raw_profiles,
  profile_columns = profile_columns,
  fractions = raw_fractions,
  cfg = raw_cfg,
  metadata_source = raw_metadata,
  project = raw_project,
  output_dir = network_bundle,
  dataset_mode = "network",
  portal_cfg = list(
    dataset_id = "cross_rule_mutations_network",
    taxonomy_id = 9606,
    evidence = list(shard_count = 8L),
    significance = list(adjusted_p_value = 0.05, absolute_log2_fold_change = 1)
  ),
  create_zip = FALSE
)
stopifnot(validate_complexome_portal_package(network_result$output_dir, deep = TRUE)$valid)

copy_bundle <- function(source, target) {
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
  relative <- list.files(
    source,
    recursive = TRUE,
    full.names = FALSE,
    all.files = TRUE,
    no.. = TRUE,
    include.dirs = TRUE
  )
  info <- file.info(file.path(source, relative))
  directories <- relative[info$isdir %in% TRUE]
  for (directory in directories) {
    dir.create(file.path(target, directory), recursive = TRUE, showWarnings = FALSE)
  }
  files <- relative[!info$isdir]
  if (length(files) && !all(file.copy(file.path(source, files), file.path(target, files), overwrite = TRUE))) {
    stop("Could not copy cross-rule mutation fixture.", call. = FALSE)
  }
  invisible(target)
}

read_manifest <- function(bundle) {
  jsonlite::read_json(file.path(bundle, "viewer_manifest.json"), simplifyVector = FALSE)
}

write_manifest <- function(bundle, manifest) {
  data_viewer_portal_json(manifest, file.path(bundle, "viewer_manifest.json"))
}

mutate_manifest <- function(bundle, mutation) {
  manifest <- read_manifest(bundle)
  updated <- mutation(manifest)
  write_manifest(bundle, updated %||% manifest)
}

mutate_metadata <- function(bundle, mutation) {
  manifest <- read_manifest(bundle)
  relative <- data_viewer_portal_scalar(manifest$files$metadata)
  path <- file.path(bundle, relative)
  value <- jsonlite::read_json(path, simplifyVector = FALSE)
  updated <- mutation(value)
  data_viewer_portal_json(updated %||% value, path)
  manifest$checksums[[relative]] <- data_viewer_portal_sha256(path)
  write_manifest(bundle, manifest)
}

mutate_table <- function(bundle, file_key, mutation) {
  manifest <- read_manifest(bundle)
  relative <- data_viewer_portal_scalar(manifest$files[[file_key]])
  path <- file.path(bundle, relative)
  value <- data_viewer_portal_read_tsv(path, warnings_are_errors = TRUE)
  updated <- mutation(value)
  data_viewer_portal_write_tsv(updated %||% value, path)
  manifest$checksums[[relative]] <- data_viewer_portal_sha256(path)
  write_manifest(bundle, manifest)
}

cross_rule_mutations <- 0L
tested_cross_rule_ids <- character()
expect_cross_rule_failure <- function(rule_id, mutation, error_pattern, deep = TRUE) {
  if (!rule_id %in% cross_rule_ids) stop("Unknown cross-rule test ID: ", rule_id, call. = FALSE)
  if (rule_id %in% tested_cross_rule_ids) stop("Duplicate cross-rule test ID: ", rule_id, call. = FALSE)
  candidate <- file.path(bundle_tmp, paste0("mutation_", sprintf("%02d", cross_rule_mutations + 1L), "_", rule_id))
  copy_bundle(base_bundle, candidate)
  mutation(candidate)
  check <- validate_complexome_portal_package(candidate, deep = deep)
  if (check$valid || !any(grepl(error_pattern, check$errors, fixed = TRUE))) {
    stop(
      rule_id,
      " mutation did not produce expected validation error `", error_pattern, "`; observed: ",
      paste(check$errors, collapse = "; "),
      call. = FALSE
    )
  }
  tested_cross_rule_ids <<- c(tested_cross_rule_ids, rule_id)
  cross_rule_mutations <<- cross_rule_mutations + 1L
  invisible(check)
}

expect_cross_rule_failure(
  "manifest_id_column",
  function(bundle) mutate_manifest(bundle, function(manifest) {
    manifest$id_column <- "entity_id"
    manifest
  }),
  "Manifest id_column must be Viewer_ID."
)

expect_cross_rule_failure(
  "dataset_mode_agreement",
  function(bundle) mutate_metadata(bundle, function(value) {
    value$dataset_mode <- "network"
    value
  }),
  "metadata.json dataset_mode must match the manifest."
)

expect_cross_rule_failure(
  "profile_headers_manifest_order",
  function(bundle) mutate_manifest(bundle, function(manifest) {
    manifest$profile_columns <- rev(manifest$profile_columns)
    manifest
  }),
  "Manifest profile-column order does not match profiles.tsv."
)

expect_cross_rule_failure(
  "molecular_weight_axis_length",
  function(bundle) mutate_metadata(bundle, function(value) {
    value$MW <- value$MW[1L]
    value
  }),
  "metadata.json MW does not match profile columns."
)

expect_cross_rule_failure(
  "sample_prefix_resolution",
  function(bundle) mutate_metadata(bundle, function(value) {
    value$samples[[1L]]$profile_prefix <- "UNRESOLVED"
    value
  }),
  "metadata sample prefixes do not resolve to profile columns."
)

expect_cross_rule_failure(
  "quantitative_contrast_required",
  function(bundle) mutate_metadata(bundle, function(value) {
    value$quantitative_analysis$contrasts <- list()
    value
  }),
  "Quantitative mode requires nonempty metadata contrast declarations."
)

expect_cross_rule_failure(
  "peptide_coordinates",
  function(bundle) mutate_table(bundle, "peptide_map", function(value) {
    value[, end := protein_length + 1L]
    value
  }),
  "Peptide coordinates are invalid."
)

expect_cross_rule_failure(
  "network_endpoint_difference",
  function(bundle) mutate_table(bundle, "network_edges", function(value) {
    value[, source := target]
    value
  }),
  "network_edges.tsv contains self-edges."
)

expect_cross_rule_failure(
  "network_node_profile_fallback",
  function(bundle) {
    profiles <- data_viewer_portal_read_tsv(file.path(bundle, "profiles.tsv"), warnings_are_errors = TRUE)
    mutate_table(bundle, "network_nodes", function(value) {
      indirect <- which(!value$node_id %in% profiles$Viewer_ID)
      stopifnot(length(indirect) > 0L)
      data.table::set(value, i = indirect[[1L]], j = "protein_id", value = "__missing_profile_protein__")
      value
    })
  },
  "network nodes have neither a direct Viewer_ID nor a protein_id fallback in profiles.tsv."
)

expect_cross_rule_failure(
  "point_profile_intensity_agreement",
  function(bundle) mutate_table(bundle, "profile_point_stats", function(value) {
    value[, profile_intensity := profile_intensity + 1]
    value
  }),
  "point-stat profile intensities differ from profiles.tsv."
)

expect_cross_rule_failure(
  "evidence_profile_index_range",
  function(bundle) {
    manifest <- read_manifest(bundle)
    relative <- data_viewer_portal_scalar(unlist(manifest$files$profile_peptide_evidence_shards, use.names = FALSE)[[1L]])
    path <- file.path(bundle, relative)
    value <- data_viewer_portal_read_tsv(path, warnings_are_errors = TRUE)
    value[1L, profile_index := length(manifest$profile_columns) + 1L]
    data_viewer_portal_write_tsv(value, path)
    manifest$checksums[[relative]] <- data_viewer_portal_sha256(path)
    write_manifest(bundle, manifest)
  },
  "has out-of-range profile indexes."
)

expect_cross_rule_failure(
  "evidence_bucket_assignment",
  function(bundle) {
    manifest <- read_manifest(bundle)
    profiles <- data_viewer_portal_read_tsv(file.path(bundle, "profiles.tsv"), warnings_are_errors = TRUE)
    shard_map <- manifest$files$profile_peptide_evidence_shards
    shard_keys <- as.integer(names(shard_map))
    mutation_index <- which(vapply(seq_along(shard_map), function(index) {
      any(data_viewer_portal_bucket(profiles$Viewer_ID, manifest$files$profile_peptide_evidence_shard_count) != shard_keys[[index]])
    }, logical(1)))[[1L]]
    relative <- data_viewer_portal_scalar(shard_map[[mutation_index]])
    path <- file.path(bundle, relative)
    value <- data_viewer_portal_read_tsv(path, warnings_are_errors = TRUE)
    replacement <- profiles$Viewer_ID[
      data_viewer_portal_bucket(profiles$Viewer_ID, manifest$files$profile_peptide_evidence_shard_count) != shard_keys[[mutation_index]]
    ][[1L]]
    value[1L, profile_id := replacement]
    data_viewer_portal_write_tsv(value, path)
    manifest$checksums[[relative]] <- data_viewer_portal_sha256(path)
    write_manifest(bundle, manifest)
  },
  "contains rows assigned to another shard."
)

expect_cross_rule_failure(
  "evidence_union_row_count",
  function(bundle) {
    manifest <- read_manifest(bundle)
    relative <- data_viewer_portal_scalar(unlist(manifest$files$profile_peptide_evidence_shards, use.names = FALSE)[[1L]])
    path <- file.path(bundle, relative)
    value <- data_viewer_portal_read_tsv(path, warnings_are_errors = TRUE)
    value <- data.table::rbindlist(list(value, value[1L]), use.names = TRUE)
    data_viewer_portal_write_tsv(value, path)
    manifest$checksums[[relative]] <- data_viewer_portal_sha256(path)
    manifest$rows$profile_peptide_evidence <- manifest$rows$profile_peptide_evidence + 1L
    write_manifest(bundle, manifest)
  },
  "contains duplicate evidence rows."
)

expect_cross_rule_failure(
  "abundance_effect_direction",
  function(bundle) mutate_table(bundle, "differential_abundance", function(value) {
    value[, log2_fold_change := -abs(log2_fold_change)]
    value
  }),
  "differential_abundance direction values do not match effect signs and significance."
)

expect_cross_rule_failure(
  "abundance_significance_defaults",
  function(bundle) mutate_table(bundle, "differential_abundance", function(value) {
    value[, significant := FALSE]
    value
  }),
  "differential_abundance significant values do not match metadata thresholds."
)

stopifnot(
  cross_rule_mutations == length(cross_rule_ids),
  !anyDuplicated(tested_cross_rule_ids),
  identical(sort(tested_cross_rule_ids), sort(cross_rule_ids))
)

cat("[9/9] Every mode-required physical artifact is omitted and rejected\n")
required_artifacts_by_mode <- lapply(c("network", "quantitative"), function(candidate_mode) {
  names(dictionary$artifacts)[vapply(
    names(dictionary$artifacts),
    function(artifact) data_viewer_portal_artifact_required(dictionary, artifact, candidate_mode),
    logical(1)
  )]
})
names(required_artifacts_by_mode) <- c("network", "quantitative")
expected_required_artifact_cases <- unlist(lapply(names(required_artifacts_by_mode), function(candidate_mode) {
  paste(candidate_mode, required_artifacts_by_mode[[candidate_mode]], sep = "::")
}), use.names = FALSE)
base_bundles_by_mode <- list(network = network_bundle, quantitative = base_bundle)
required_artifact_mutations <- 0L
tested_required_artifact_cases <- character()

for (candidate_mode in names(required_artifacts_by_mode)) {
  for (artifact in required_artifacts_by_mode[[candidate_mode]]) {
    case_id <- paste(candidate_mode, artifact, sep = "::")
    candidate <- file.path(bundle_tmp, paste0("required_artifact_", candidate_mode, "_", artifact))
    copy_bundle(base_bundles_by_mode[[candidate_mode]], candidate)
    manifest <- read_manifest(candidate)
    file_key <- as.character(dictionary$artifacts[[artifact]]$manifest_file_key)
    relative <- data_viewer_portal_scalar(manifest$files[[file_key]])
    stopifnot(nzchar(relative), file.exists(file.path(candidate, relative)))
    unlink(file.path(candidate, relative), force = TRUE)
    check <- tryCatch(validate_complexome_portal_package(candidate, deep = TRUE), error = identity)
    if (inherits(check, "error")) {
      stop(case_id, " omission raised instead of returning a validation result: ", conditionMessage(check), call. = FALSE)
    }
    if (check$valid ||
        !any(grepl("Manifest-declared files are missing:", check$errors, fixed = TRUE)) ||
        !any(grepl(relative, check$errors, fixed = TRUE))) {
      stop(
        case_id,
        " omission did not produce the expected missing-file validation error; observed: ",
        paste(check$errors, collapse = "; "),
        call. = FALSE
      )
    }
    tested_required_artifact_cases <- c(tested_required_artifact_cases, case_id)
    required_artifact_mutations <- required_artifact_mutations + 1L
  }
}

stopifnot(
  !anyDuplicated(tested_required_artifact_cases),
  identical(sort(tested_required_artifact_cases), sort(expected_required_artifact_cases)),
  required_artifact_mutations == length(expected_required_artifact_cases)
)

cat(
  "portal_dictionary_mutations_ok",
  paste0("required_columns=", required_column_mutations),
  paste0("required_metadata_paths=", length(metadata_paths)),
  paste0("metadata_schema_nodes=", length(metadata_nodes)),
  paste0("metadata_type_mutations=", sum(metadata_type_mutations)),
  paste0("metadata_null_rejections=", metadata_null_rejections),
  paste0("metadata_null_acceptances=", metadata_null_acceptances),
  paste0("metadata_constraint_mutations=", sum(metadata_constraint_mutations)),
  paste0("metadata_empty_container_mutations=", metadata_empty_container_mutations),
  paste0("type_mutations=", sum(type_mutations)),
  paste0("key_mutations=", key_mutations),
  paste0("foreign_key_mutations=", foreign_key_mutations),
  paste0("cross_rule_mutations=", cross_rule_mutations),
  paste0("required_artifact_mutations=", required_artifact_mutations),
  "\n"
)

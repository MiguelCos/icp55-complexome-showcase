#!/usr/bin/env Rscript

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(repo_root, "main", "support_scripts", "pipeline_utils.R"))) {
  repo_root <- normalizePath(file.path(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE)), ".."), winslash = "/", mustWork = TRUE)
}

source(file.path(repo_root, "main", "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(repo_root, "main", "support_scripts", "minimal_viewer.R"), local = FALSE)
source(file.path(repo_root, "main", "support_scripts", "data_viewer.R"), local = FALSE)
source(file.path(repo_root, "main", "support_scripts", "output_contracts.R"), local = FALSE)

fixture <- file.path(repo_root, "tests", "fixtures", "data_viewer")
output <- Sys.getenv("DATA_VIEWER_TEST_OUTPUT", unset = file.path(tempdir(), "complexome-data-viewer-complete"))
unlink(output, recursive = TRUE, force = TRUE)

cfg <- list(
  root_dir = repo_root,
  output_dir = output,
  project = list(id = "fixture", name = "Fixture complexome", species = "Homo sapiens", version = "v1", condition = "test"),
  conditions = list(control = "WT", treatment = "ICP55"),
  data_viewer = list(
    analysis_focus = list(
      contract_version = "complexome-analysis-focus-v0.2",
      focus = "quantitative",
      final_focus = "quantitative",
      presentation_contract = "quantitative-focus-v0.2"
    ),
    enabled = TRUE,
    output_dir = output,
    shard_count = 8L,
    max_shard_uncompressed_bytes = 10000000,
    auto_sidecars = FALSE,
    checksums = FALSE,
    input = list(
      profile_tsv = file.path(fixture, "complete_profiles.tsv"),
      metadata_json = file.path(fixture, "metadata.json"),
      fraction_axis_tsv = file.path(fixture, "fraction_axis.tsv"),
      profile_column_pattern = "^[^|]+\\|[0-9]+$",
      id_column = "entity_id",
      peptide_coordinates_tsv = file.path(fixture, "peptides.tsv"),
      profile_point_stats_tsv = file.path(fixture, "point_stats.tsv"),
      fraction_peptide_evidence_tsv = file.path(fixture, "fraction_evidence.tsv"),
      called_features_tsv = file.path(fixture, "called_features.tsv"),
      condition_proteoform_features_tsv = file.path(fixture, "condition_features.tsv"),
      differential_results_tsv = file.path(fixture, "differential_results_long.tsv"),
      interaction_edges_tsv = file.path(fixture, "interaction_edges.tsv"),
      expected_complexes_tsv = file.path(fixture, "expected_complexes.tsv")
    ),
    minimal = list(enabled = TRUE, max_network_edges = 10000L),
    quant = list(enabled = TRUE),
    extended = list(enabled = TRUE),
    related_viewers = list(list(label = "Other condition", href = "../other/data_viewer/minimal_viewer/index.html"))
  )
)

# Exercise the real output-contract -> combined table -> canonical viewer
# normalizer path. Peptide Accession remains the legacy proteoform display
# value, while protein_id is the biological shard key.
make_contract_trace <- function(id, protein_id, proteoform_id, value) {
  traces <- data.table::data.table(id = id, fraction = value)
  data.table::setnames(traces, "fraction", "1")
  list(ICP551 = list(
    traces = traces,
    trace_annotation = data.table::data.table(
      id = id,
      protein_id = protein_id,
      proteoform_id = proteoform_id
    )
  ))
}
contract_peptide_table <- build_viewer_table(
  make_contract_trace("pep1", "P1", "PF1", 3),
  id_kind = "peptide"
)
contract_proteoform_table <- build_viewer_table(
  make_contract_trace("PF1", "P1", "PF1", 7),
  id_kind = "proteoform"
)
contract_combined <- build_combined_viewer_table(
  contract_peptide_table,
  contract_proteoform_table,
  cfg = list(viewer = list())
)
contract_normalized <- data_viewer_normalize_profiles(
  contract_combined,
  cfg,
  "^[^|]+\\|[0-9]+$",
  id_column = "Viewer_ID"
)
contract_peptide <- contract_normalized$browser[entity_type == "peptide"]
contract_proteins <- data_viewer_protein_index(
  unique(contract_normalized$browser, by = "entity_key"),
  data.table::data.table(),
  contract_peptide
)
stopifnot(
  identical(contract_peptide$protein_id, "P1"),
  identical(contract_peptide$proteoform_id, "PF1"),
  identical(contract_peptide_table$Accession, "PF1"),
  identical(contract_peptide_table$protein_id, "P1"),
  identical(contract_peptide_table$proteoform_id, "PF1"),
  identical(contract_proteins$protein_id, "P1"),
  !"PF1" %in% contract_proteins$protein_id,
  identical(data_viewer_hash_bucket(contract_peptide$protein_id, 8L), data_viewer_hash_bucket("P1", 8L)),
  !identical(data_viewer_hash_bucket(contract_peptide$protein_id, 8L), data_viewer_hash_bucket("PF1", 8L))
)

# Legacy combined tables did not carry explicit identity columns. Recover the
# protein from Uniprot_ID and the peptide's proteoform from Accession.
legacy_normalized <- data_viewer_normalize_profiles(
  data.table::data.table(
    feature_type = "peptide",
    Viewer_ID = "legacy-peptide",
    Accession = "legacy-PF",
    Uniprot_ID = "legacy-P",
    `WT1|1` = 1
  ),
  cfg,
  "^[^|]+\\|[0-9]+$",
  id_column = "Viewer_ID"
)
stopifnot(
  identical(legacy_normalized$browser$protein_id, "legacy-P"),
  identical(legacy_normalized$browser$proteoform_id, "legacy-PF")
)

# Standardized peptide sidecars still need reference-PTM enrichment, and the
# literal side value "none" must not be interpreted as semi-specific.
standardized_peptide_path <- tempfile(fileext = ".tsv")
reference_feature_path <- tempfile(fileext = ".tsv")
data.table::fwrite(
  data.table::data.table(
    protein_id = c("P-semi", "P-semi"),
    peptide_id = c("pep-specific", "pep-semi"),
    modified_sequence = c("SPECIFIC", "SEMISPEC"),
    peptide_sequence = c("SPECIFIC", "SEMISPEC"),
    start = c(1L, 10L),
    end = c(8L, 17L),
    protein_length = 100L,
    cleavage_specificity_class = c("specific", "specific"),
    is_semi_specific = FALSE,
    semi_specific_side = c("none", "N_terminal")
  ),
  standardized_peptide_path,
  sep = "\t"
)
data.table::fwrite(
  data.table::data.table(
    protein_id = "P-semi",
    feature_type = "modified residue",
    feature_description = 'MOD_RES 25; /note="Phosphoserine"',
    feature_start = 25L,
    feature_end = 25L
  ),
  reference_feature_path,
  sep = "\t"
)
standardized_cfg <- cfg
standardized_cfg$data_viewer$input$peptide_coordinates_tsv <- standardized_peptide_path
standardized_cfg$data_viewer$input$reference_uniprot_features_tsv <- reference_feature_path
# The C-semi-specific cleavage anchor is at the opposite end of the peptide.
# The map needs the residue immediately before its start for every specificity.
preceding_annotation_path <- tempfile(fileext = ".tsv")

preceding_annotation <- data.table::data.table(
  protein_id = "P-semi",
  peptide_id = c("pep-specific", "pep-semi", "pep-semi"),
  terminer_peptide_start = c(1L, 10L, 30L),
  terminer_peptide_end = c(8L, 17L, 37L),
  terminer_specificity = "semi_Cterm",
  terminer_aa_before = c("M", "Y", "Q"),
  terminer_p1_residue = "K"
)

data.table::fwrite(
  preceding_annotation,
  file = preceding_annotation_path,
  sep = "\t"
)

standardized_cfg$minimal_viewer$input_trace_annotation_tsv <- preceding_annotation_path

standardized_peptides <- data_viewer_prepare_peptides(
  standardized_cfg,
  data.table::data.table(),
  data.table::data.table(
    entity_type = "peptide",
    peptide_id = c("pep-specific", "pep-semi"),
    entity_key = paste0("peptide::", c("pep-specific", "pep-semi"))
  )
)
stopifnot(
  is.na(standardized_peptides[peptide_id == "pep-specific", preceding_residue]),
  identical(standardized_peptides[peptide_id == "pep-semi", preceding_residue], "Y"),
  identical(standardized_peptides[peptide_id == "pep-specific", is_semi_specific], FALSE),
  identical(standardized_peptides[peptide_id == "pep-semi", is_semi_specific], TRUE),
  all(grepl("MOD_RES 25", standardized_peptides$reference_uniprot_modification_sites, fixed = TRUE))
)

# Conflicting direct annotations for identical coordinates remain unresolved.
conflicting_annotation <- data.table::copy(preceding_annotation[2L])

conflicting_annotation[, terminer_aa_before := "L"]

data.table::fwrite(
  rbind(preceding_annotation, conflicting_annotation),
  file = preceding_annotation_path,
  sep = "\t"
)

ambiguous_peptides <- data_viewer_add_preceding_residue(
  peptides = data.table::copy(standardized_peptides),
  annotation_paths = preceding_annotation_path
)

stopifnot(
  identical(ambiguous_peptides$peptide_id, standardized_peptides$peptide_id),
  all(is.na(ambiguous_peptides$preceding_residue))
)

# Real combined exports can contain the identity columns but have NA values in
# only a subset of rows. Fallback must therefore be row-wise, not column-wise.
mixed_identity_normalized <- data_viewer_normalize_profiles(
  data.table::data.table(
    feature_type = c("proteoform", "proteoform", "peptide", "peptide"),
    Viewer_ID = c("A0A0B4J2D5_1", "B0B0B0_2", "pep-explicit", "pep-missing"),
    protein_id = c(NA_character_, "B0B0B0", "P1", NA_character_),
    proteoform_id = c(NA_character_, "B0B0B0_2", "PF1", "PF2"),
    Accession = c("A0A0B4J2D5", "B0B0B0", "PF1", "PF2"),
    Uniprot_ID = c("A0A0B4J2D5_ENTRY", "B0B0B0_ENTRY", "P1", "P2"),
    `WT1|1` = 1:4
  ),
  cfg,
  "^[^|]+\\|[0-9]+$",
  id_column = "Viewer_ID"
)
mixed_identity_rows <- mixed_identity_normalized$browser
mixed_identity_index <- data_viewer_protein_index(
  unique(mixed_identity_rows, by = "entity_key"),
  data.table::data.table(),
  mixed_identity_rows[entity_type == "peptide"]
)
stopifnot(
  identical(mixed_identity_rows[entity_id == "A0A0B4J2D5_1", protein_id], "A0A0B4J2D5"),
  identical(mixed_identity_rows[entity_id == "A0A0B4J2D5_1", proteoform_id], "A0A0B4J2D5_1"),
  identical(mixed_identity_rows[entity_id == "pep-explicit", protein_id], "P1"),
  identical(mixed_identity_rows[entity_id == "pep-missing", protein_id], "P2"),
  !any(grepl("_[12]$", mixed_identity_index$protein_id)),
  !any(mixed_identity_index$protein_id %in% c("PF1", "PF2"))
)

prepared_condition_calls <- data_viewer_prepare_condition_feature_calls(cfg)
stopifnot(
  nrow(prepared_condition_calls) == 3L,
  all(grepl("||CF-", prepared_condition_calls$condition_feature_id, fixed = TRUE)),
  !any(grepl("legacy-", prepared_condition_calls$condition_feature_id, fixed = TRUE))
)

# Candidate peptide assignments remain visible after abundance groups collapse.
collapsed_entities <- data.table::data.table(
  entity_type = c("protein", "proteoform", "peptide", "peptide"),
  protein_id = "COLLAPSED",
  proteoform_id = c("COLLAPSED_1", "COLLAPSED", "COLLAPSED_1", "COLLAPSED_2"),
  gene_name = "",
  protein_name = "",
  predicted_mw_kda = NA_real_,
  peptide_id = c("", "", "candidate-a", "candidate-b")
)

collapsed_index <- data_viewer_protein_index(
  collapsed_entities,
  data.table::data.table(),
  collapsed_entities[entity_type == "peptide"]
)

stopifnot(
  collapsed_index$n_proteoforms == 0L,
  collapsed_index$called_proteoform_count == 0L,
  collapsed_index$n_peptides == 2L
)

collapsed_calls <- data.table::data.table(
  protein_id = "COLLAPSED",
  condition = "WT",
  proteoform_id = "COLLAPSED"
)

collapsed_condition_index <- data_viewer_protein_index(
  collapsed_entities,
  data.table::data.table(),
  collapsed_entities[entity_type == "peptide"],
  condition_calls = collapsed_calls
)

collapsed_feature_index <- data_viewer_protein_index(
  collapsed_entities,
  data.table::data.table(),
  collapsed_entities[entity_type == "peptide"],
  called_features = data.table::data.table(
    protein_id = "COLLAPSED",
    condition = "WT",
    protein_n_called_proteoforms = 1L,
    protein_n_quantifiable_proteoforms = 0L
  )
)

stopifnot(
  collapsed_condition_index$called_proteoform_count == 0L,
  collapsed_feature_index$called_proteoform_count == 0L
)

count_entities <- data.table::data.table(
  entity_key = paste0("proteoform::", c("P1-a", "P1-b", "P2-a", "P2-b")),
  entity_id = c("P1-a", "P1-b", "P2-a", "P2-b"),
  entity_type = "proteoform",
  protein_id = c("P1", "P1", "P2", "P2"),
  gene_name = "",
  protein_name = "",
  proteoform_id = c("P1-a", "P1-b", "P2-a", "P2-b"),
  peptide_id = "",
  predicted_mw_kda = NA_real_,
  values = list(
    c(0, 0, 5, 6),
    c(1, 2, NA_real_, NA_real_),
    rep(NA_real_, 4),
    rep(NA_real_, 4)
  )
)
count_calls <- data.table::data.table(
  protein_id = c("P1", "P1", "P1"),
  condition = c("WT", "WT", "ICP55"),
  proteoform_id = c("P1-a", "P1-b", "P1-a")
)
count_index <- data_viewer_protein_index(
  count_entities,
  data.table::data.table(),
  data.table::data.table(),
  count_calls,
  fractions = data.table::data.table(
    condition = c("WT", "WT", "ICP55", "ICP55"),
    sample = c("WT1", "WT1", "ICP551", "ICP551")
  )
)
stopifnot(
  count_index[protein_id == "P1", called_proteoform_count] == 2L,
  count_index[protein_id == "P2", called_proteoform_count] == 0L,
  grepl("ICP55:0", count_index[protein_id == "P2", called_proteoform_counts], fixed = TRUE),
  grepl("WT:0", count_index[protein_id == "P2", called_proteoform_counts], fixed = TRUE)
)

result <- write_standardized_data_viewer(cfg)
stopifnot(
  file.exists(result$manifest),
  file.exists(result$minimal_index),
  file.exists(result$quant_index),
  file.exists(result$extended_index)
)
eight_sample_fractions <- data_viewer_fractions(
  unlist(lapply(c("WT1", "WT2", "WT3", "WT4", "ICP551", "ICP552", "ICP553", "ICP554"), function(sample) paste0(sample, "|", 1:2))),
  within(cfg, data_viewer$input$fraction_axis_tsv <- NULL)
)
metadata_mw_fractions <- data_viewer_fractions(
  c("WT1|1", "WT1|2"),
  within(cfg, data_viewer$input$fraction_axis_tsv <- NULL),
  metadata = list(MW = c(720, 480))
)
calibration_fractions <- data_viewer_fractions(
  c("WT1|1", "WT1|2"),
  within(cfg, {
    data_viewer$input$fraction_axis_tsv <- NULL
    mw_calibration <- list(calibration_table = file.path(fixture, "calibration_standards.tsv"))
  })
)
stopifnot(
  identical(sort(unique(eight_sample_fractions$condition)), c("ICP55", "WT")),
  identical(sort(unique(eight_sample_fractions$replicate)), 1:4),
  identical(metadata_mw_fractions$calibrated_mw, c(720, 480)),
  identical(calibration_fractions$calibrated_mw, c(720, 480))
)
manifest <- jsonlite::read_json(result$manifest, simplifyVector = FALSE)
viewer_metadata <- jsonlite::read_json(file.path(output, manifest$files$metadata), simplifyVector = FALSE)
stopifnot(
  identical(manifest$schema_version, "complexome-viewer-v1"),
  identical(manifest$analysis_focus$focus, "quantitative"),
  identical(manifest$analysis_focus$presentation_contract, "quantitative-focus-v0.2")
)
stopifnot(length(viewer_metadata$processing_legend) > 0L)
stopifnot(isTRUE(manifest$capabilities$profiles))
stopifnot(isTRUE(manifest$capabilities$peptide_profiles))
stopifnot(isTRUE(manifest$capabilities$fraction_evidence))
stopifnot(isTRUE(manifest$capabilities$peptide_map))
stopifnot(isTRUE(manifest$capabilities$ptm_sites))
stopifnot(isTRUE(manifest$capabilities$network))
stopifnot(isTRUE(manifest$capabilities$called_features))
stopifnot(isTRUE(manifest$capabilities$condition_feature_calls))
stopifnot(isTRUE(manifest$capabilities$differential_results))
stopifnot(isTRUE(manifest$capabilities$feature_inspection))
stopifnot(isTRUE(manifest$capabilities$expected_complexes))
stopifnot(result$bootstrap_bytes < 10000000)
stopifnot(!file.exists(file.path(output, "browser", "profiles.json")))
stopifnot(!file.exists(file.path(output, "browser", "profile-point-stats.json")))
stopifnot(!file.exists(file.path(output, "browser", "fraction-peptide-evidence.json")))
stopifnot(file.exists(file.path(output, "canonical", "profiles.parquet")))
canonical_profiles <- data.table::as.data.table(arrow::read_parquet(file.path(output, "canonical", "profiles.parquet")))
stopifnot(
  identical(names(canonical_profiles), c("entity_key", "profile_column", "value_type", "value")),
  nrow(canonical_profiles) == manifest$counts$profiles,
  all(canonical_profiles$value_type == "processed")
)
stopifnot(file.exists(file.path(output, "canonical", "fraction_peptide_evidence.parquet")))
stopifnot(file.exists(file.path(output, "canonical", "differential_results.parquet")))
canonical_ptm_sites <- data.table::as.data.table(arrow::read_parquet(file.path(output, "canonical", "ptm_sites.parquet")))
reference_ptm_sites <- canonical_ptm_sites[source == "reference"]
stopifnot(
  all(reference_ptm_sites$entity_key == ""),
  nrow(reference_ptm_sites) == data.table::uniqueN(
    reference_ptm_sites,
    by = c("protein_id", "site_position", "source", "ptm_class", "site_label")
  )
)
differential_results <- data.table::as.data.table(arrow::read_parquet(file.path(output, "canonical", "differential_results.parquet")))
stopifnot(
  all(c(
    "result_id", "entity_level", "entity_id", "entity_key", "protein_id",
    "method", "p_value", "adjusted_p_value", "profile_area_log2FC",
    "manhattan_log2_ratio", "semi_specific_peptide_count",
    "called_proteoform_count"
  ) %in% names(differential_results)),
  identical(sort(unique(differential_results$method)), c("ccprofiler", "manhattan")),
  all(differential_results$protein_id == "P001")
)
fraction_payload <- jsonlite::read_json(file.path(output, manifest$files$fractions), simplifyVector = FALSE)
fraction_columns <- unlist(fraction_payload$columns)
stopifnot(all(c("condition", "replicate") %in% fraction_columns))
fraction_condition_index <- match("condition", fraction_columns)
fraction_replicate_index <- match("replicate", fraction_columns)
stopifnot(
  identical(unique(unlist(fraction_payload$data[[fraction_condition_index]])), "WT"),
  identical(unique(as.integer(unlist(fraction_payload$data[[fraction_replicate_index]]))), 1L)
)

protein_payload <- jsonlite::read_json(
  file.path(output, manifest$files$protein_index),
  simplifyVector = FALSE
)

protein_columns <- unlist(protein_payload$columns)

protein_ids <- unlist(protein_payload$data[[match("protein_id", protein_columns)]])

native_counts <- unlist(protein_payload$data[[match("called_proteoform_counts", protein_columns)]])

stopifnot(
  native_counts[protein_ids == "P001"] == "WT:2",
  native_counts[protein_ids == "P002"] == "WT:0"
)

network_edges <- jsonlite::read_json(file.path(output, manifest$files$network_edges), simplifyVector = FALSE)
network_columns <- unlist(network_edges$columns)
network_condition_index <- match("condition", network_columns)
network_source_index <- match("source_entity_key", network_columns)
stopifnot(
  identical(sort(unique(unlist(network_edges$data[[network_condition_index]]))), c("ICP55", "WT")),
  all(grepl("^(ICP55|WT)[|][|]", unlist(network_edges$data[[network_source_index]])))
)
network_nodes <- jsonlite::read_json(file.path(output, manifest$files$network_nodes), simplifyVector = FALSE)
network_node_columns <- unlist(network_nodes$columns)
network_node_class_index <- match("node_feature_class", network_node_columns)
network_node_classes <- sort(unique(unlist(network_nodes$data[[network_node_class_index]])))
stopifnot(
  "proteoform_specific" %in% network_node_classes,
  "protein_level" %in% network_node_classes
)
capped_network <- data_viewer_prepare_network(cfg, contract_normalized$browser, max_edges = 1L)
stopifnot(nrow(capped_network$edges) == 1L)

differential_filter_payload <- jsonlite::read_json(
  file.path(output, manifest$files$differential_filter_index),
  simplifyVector = FALSE
)
stopifnot("q_value" %in% unlist(differential_filter_payload$columns))

bucket <- data_viewer_hash_bucket("P001", manifest$sharding$bucket_count)
profile_descriptor <- manifest$files$profile_shards
profile_shard <- gsub("\\{bucket\\}", sprintf(paste0("%0", profile_descriptor$bucket_width, "d"), bucket), profile_descriptor$path_template)
profile_payload <- jsonlite::read_json(file.path(output, profile_shard), simplifyVector = FALSE)
entity_type_index <- match("entity_type", unlist(profile_payload$columns))
stopifnot(all(unlist(profile_payload$data[[entity_type_index]]) != "peptide"))
values_index <- match("values", unlist(profile_payload$columns))
stopifnot(length(unlist(profile_payload$data[[values_index]][[1]])) == 4L)
peptide_descriptor <- manifest$files$peptide_profile_shards
peptide_shard <- gsub("\\{bucket\\}", sprintf(paste0("%0", peptide_descriptor$bucket_width, "d"), bucket), peptide_descriptor$path_template)
peptide_payload <- jsonlite::read_json(file.path(output, peptide_shard), simplifyVector = FALSE)
peptide_type_index <- match("entity_type", unlist(peptide_payload$columns))
stopifnot(all(unlist(peptide_payload$data[[peptide_type_index]]) == "peptide"))

shards <- list.files(file.path(output, "browser", "shards"), recursive = TRUE, full.names = TRUE)
stopifnot(length(shards) > 0L, all(file.info(shards)$size < 10000000))
core <- paste(readLines(file.path(output, "shared", "viewer-core.js"), encoding = "UTF-8", warn = FALSE), collapse = "\n")
stopifnot(grepl("mountComplexomeViewer", core, fixed = TRUE))
stopifnot(grepl("Called features", core, fixed = TRUE))
stopifnot(grepl("Feature inspection", core, fixed = TRUE))
stopifnot(grepl("modified_sequence", core, fixed = TRUE))
stopifnot(grepl("cv-reference-ptm-mark", core, fixed = TRUE))
stopifnot(grepl("Mean per condition", core, fixed = TRUE))
stopifnot(grepl("Individual replicates", core, fixed = TRUE))
stopifnot(grepl("differentialRowsMatch", core, fixed = TRUE))
stopifnot(grepl("differentialProteinTable", core, fixed = TRUE))
stopifnot(grepl('data-role="global-differential-table"', core, fixed = TRUE))
stopifnot(grepl('data-contrast-filter="query"', core, fixed = TRUE))
stopifnot(grepl('<input type="checkbox" data-role="diff-apply">', core, fixed = TRUE))
stopifnot(grepl("differentialRowsByProtein", core, fixed = TRUE))
stopifnot(grepl("cv-reference-sequence", core, fixed = TRUE))
stopifnot(grepl("cv-peptide-ptm-mark", core, fixed = TRUE))
stopifnot(grepl("deriveProteoformRows", core, fixed = TRUE))
stopifnot(grepl("data-profile-color", core, fixed = TRUE))
stopifnot(grepl("data-role=\"sigma-value\"", core, fixed = TRUE))
stopifnot(grepl("Apparent MW (kDa)", core, fixed = TRUE))
stopifnot(grepl("Raw abundance", core, fixed = TRUE))
stopifnot(grepl("Normalized abundance", core, fixed = TRUE))
stopifnot(grepl("Line + dots", core, fixed = TRUE))
stopifnot(grepl('id: "contrast", label: "Contrast"', core, fixed = TRUE))
stopifnot(grepl("Contrast view", core, fixed = TRUE))
stopifnot(grepl("Within-condition profile view", core, fixed = TRUE))
stopifnot(grepl('data-role="profile-condition"', core, fixed = TRUE))
stopifnot(grepl("Only active-protein hub", core, fixed = TRUE))
stopifnot(grepl('data-network-filter="query"', core, fixed = TRUE))
stopifnot(grepl("svgPointerPosition", core, fixed = TRUE))
stopifnot(grepl("getScreenCTM", core, fixed = TRUE))
stopifnot(grepl("offset: { x: position.x - point.x, y: position.y - point.y }", core, fixed = TRUE))
stopifnot(grepl("condition is encoded by color", core, fixed = TRUE))
stopifnot(grepl("data-role=\"dataset-notes\"", core, fixed = TRUE))
stopifnot(grepl("dblclick", core, fixed = TRUE))
stopifnot(grepl("Minimum interaction score", core, fixed = TRUE))
stopifnot(grepl("Top interactions", core, fixed = TRUE))
stopifnot(grepl("const collision =", core, fixed = TRUE))
stopifnot(grepl("NETWORK_NODE_COLORS", core, fixed = TRUE))
stopifnot(grepl("click a network node to add profile badges", core, fixed = TRUE))
stopifnot(grepl("data-peptide-visibility", core, fixed = TRUE))
stopifnot(grepl("Highlight phosphopeptides", core, fixed = TRUE))
stopifnot(grepl("Peptide group line style", core, fixed = TRUE))
stopifnot(grepl("data-profile-zoom-surface", core, fixed = TRUE))
stopifnot(grepl("Drag to select", core, fixed = TRUE))
stopifnot(grepl('addEventListener("wheel"', core, fixed = TRUE))
stopifnot(grepl("ArrowLeft", core, fixed = TRUE))
stopifnot(!grepl("networkFocusedKey", core, fixed = TRUE))
stopifnot(grepl("condition_feature_shards", paste(readLines(result$manifest, warn = FALSE), collapse = "\n"), fixed = TRUE))
stopifnot(!grepl("shiny", core, ignore.case = TRUE))
pipeline_stages <- paste(readLines(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"), warn = FALSE), collapse = "\n")
stopifnot(!grepl('source(file.path(main_dir_local, "support_scripts", "explorer_app_bundle.R")', pipeline_stages, fixed = TRUE))
stopifnot(!grepl("build_ccprofiler_explorer_bundle(cfg)", pipeline_stages, fixed = TRUE))
viewer_stages <- readLines(
  file.path(repo_root, "main/support_scripts/pipeline/stages/export_and_viewer.R"),
  warn = FALSE
)
stopifnot(any(grepl("stage_explorer_app <- function", viewer_stages, fixed = TRUE)))
stopifnot(any(grepl('targets = "extended"', viewer_stages, fixed = TRUE)))
data_client_source <- paste(readLines(file.path(output, "shared", "data-client.js"), encoding = "UTF-8", warn = FALSE), collapse = "\n")
stopifnot(!grepl("loadShard(", regmatches(data_client_source, regexpr("async bootstrap\\(\\) \\{.*?\\n  \\}", data_client_source, perl = TRUE)), fixed = TRUE))
javascript <- paste(
  data_client_source,
  core,
  sep = "\n"
)
javascript <- gsub("(?m)^import .*?\n", "", javascript, perl = TRUE)
javascript <- gsub("export ", "", javascript, fixed = TRUE)
context <- V8::v8()
context$eval(javascript)
invisible(context$eval("queueMicrotask = function(callback) {}"))
minimal_tabs <- jsonlite::fromJSON(context$eval('JSON.stringify(tabDefinitions("minimal", {profiles:true, peptide_map:true, network:true}))'))
quant_tabs <- jsonlite::fromJSON(context$eval('JSON.stringify(tabDefinitions("quant", {profiles:true, peptide_map:true, network:true, differential_results:true, multi_condition_profiles:true}))'))
basic_tabs <- jsonlite::fromJSON(context$eval('JSON.stringify(tabDefinitions("extended", {profiles:true, peptide_map:false, network:false, ptm_sites:false, called_features:false, feature_inspection:false, candidate_complexes:false, expected_complexes:false}))'))
stopifnot(
  identical(minimal_tabs$id, c("profiles", "network", "peptide-map")),
  identical(quant_tabs$id, c("contrast", "conditions", "profiles", "network", "peptide-map")),
  identical(basic_tabs$id, "profiles")
)
network_navigation_fixture <- context$eval('(() => {
  const nodes = [
    {entity_key:"P1",protein_id:"P1",gene_name:"G1",node_feature_class:"proteoform_specific",protein_n_called_proteoforms:2},
    {entity_key:"P2",protein_id:"P2",gene_name:"G2",node_feature_class:"shared_proteoform",protein_n_called_proteoforms:2},
    {entity_key:"P3",protein_id:"P3",gene_name:"G3",node_feature_class:"single_proteoform",protein_n_called_proteoforms:1}
  ];
  const edges = [
    {source_entity_key:"P1",target_entity_key:"P2",interaction_score:0.9},
    {source_entity_key:"P2",target_entity_key:"P3",interaction_score:0.8},
    {source_entity_key:"P1",target_entity_key:"P3",interaction_score:0.6}
  ];
  const scope = {};
  const nodeByKey = new Map(nodes.map(node => [node.entity_key, node]));
  const positions = [...layoutNetworkPositions(["P1","P2","P3"], edges, nodeByKey, 1040, 720).values()];
  return JSON.stringify({
    complete: networkView(nodes, edges, "P1", () => {}, scope, {topEdges:2,threshold:0}),
    thresholded: networkView(nodes, edges, "P1", () => {}, scope, {topEdges:3,threshold:0.85}),
    queried: networkView(nodes, edges, "P1", () => {}, scope, {topEdges:3,threshold:0,query:"G2"}),
    inside: positions.every(position => position.x > 50 && position.x < 990 && position.y > 45 && position.y < 675),
    spreadX: Math.max(...positions.map(position => position.x)) - Math.min(...positions.map(position => position.x)),
    spreadY: Math.max(...positions.map(position => position.y)) - Math.min(...positions.map(position => position.y))
  });
})()')
network_navigation_fixture <- jsonlite::fromJSON(network_navigation_fixture)
stopifnot(
  grepl("2 conventional edges", network_navigation_fixture$complete, fixed = TRUE),
  grepl("1 conventional edges", network_navigation_fixture$thresholded, fixed = TRUE),
  grepl("Proteoform-specific", network_navigation_fixture$complete, fixed = TRUE),
  grepl("Shared by", network_navigation_fixture$complete, fixed = TRUE),
  !grepl("<table", network_navigation_fixture$complete, fixed = TRUE),
  grepl('2 interactions for 1 matching node', network_navigation_fixture$queried, fixed = TRUE),
  grepl('Interactions matching "G2"', network_navigation_fixture$queried, fixed = TRUE),
  grepl("cv-query-match", network_navigation_fixture$queried, fixed = TRUE),
  grepl("<table", network_navigation_fixture$queried, fixed = TRUE),
  isTRUE(network_navigation_fixture$inside),
  network_navigation_fixture$spreadX > 40,
  network_navigation_fixture$spreadY > 40
)
svg_pointer_fixture <- jsonlite::fromJSON(context$eval('JSON.stringify(svgPointerPosition(
  {
    getScreenCTM: () => ({inverse: () => ({})}),
    createSVGPoint: () => ({
      x: 0,
      y: 0,
      matrixTransform: function() { return {x: this.x - 100, y: this.y - 50}; }
    }),
    getBoundingClientRect: () => ({left: 0, top: 0, width: 1, height: 1})
  },
  {clientX: 175, clientY: 125},
  1040,
  720
))'))
stopifnot(
  identical(svg_pointer_fixture$x, 75L),
  identical(svg_pointer_fixture$y, 75L)
)
contrast_table_fixture <- jsonlite::fromJSON(context$eval('JSON.stringify(differentialProteinTable(
  [
    {protein_id:"P1",entity_level:"protein",method:"ccprofiler",p_value:0.2,adjusted_p_value:0.3,log2fc:1.1,effect_value:1.1},
    {protein_id:"P2",entity_level:"protein",method:"manhattan",p_value:0.001,adjusted_p_value:0.01,profile_area_log2FC:-2.2,manhattan_log2_ratio:1.5,effect_value:1.5}
  ],
  new Map([["P1",{gene_name:"G1"}],["P2",{gene_name:"G2"}]]),
  "P2",
  "adjusted",
  1,
  1
))'))
stopifnot(
  identical(contrast_table_fixture$total, 2L),
  identical(contrast_table_fixture$pages, 2L),
  grepl('data-contrast-protein="P2"', contrast_table_fixture$html, fixed = TRUE),
  grepl("G2", contrast_table_fixture$html, fixed = TRUE),
  grepl("page 1 of 2", contrast_table_fixture$html, fixed = TRUE)
)
series_fixture <- context$eval('JSON.stringify(buildProfileSeries(
  [{entity_key:"protein::P1",entity_id:"P1",values:[1,3,2,4,10,14,12,16]}],
  [
    {sample:"WT1",condition:"WT",replicate:1,fraction_order:1,profile_column:"WT1|1"},
    {sample:"WT1",condition:"WT",replicate:1,fraction_order:2,profile_column:"WT1|2"},
    {sample:"WT2",condition:"WT",replicate:2,fraction_order:1,profile_column:"WT2|1"},
    {sample:"WT2",condition:"WT",replicate:2,fraction_order:2,profile_column:"WT2|2"},
    {sample:"ICP551",condition:"ICP55",replicate:1,fraction_order:1,profile_column:"ICP551|1"},
    {sample:"ICP551",condition:"ICP55",replicate:1,fraction_order:2,profile_column:"ICP551|2"},
    {sample:"ICP552",condition:"ICP55",replicate:2,fraction_order:1,profile_column:"ICP552|1"},
    {sample:"ICP552",condition:"ICP55",replicate:2,fraction_order:2,profile_column:"ICP552|2"}
  ],
  "condition_mean"
))')
series_fixture <- jsonlite::fromJSON(series_fixture, simplifyVector = FALSE)
stopifnot(
  length(series_fixture) == 2L,
  identical(unlist(series_fixture[[1]]$values), c(1.5, 3.5)),
  isTRUE(all.equal(as.numeric(unlist(series_fixture[[2]]$values)), c(11, 15)))
)
individual_styles_ok <- context$eval('(() => {
  const rows = [
    {entity_key:"protein::P1",entity_id:"P1",values:[1,2,3,4,5,6,7,8]},
    {entity_key:"protein::P2",entity_id:"P2",values:[8,7,6,5,4,3,2,1]}
  ];
  const fractions = [
    {sample:"ICP551",condition:"ICP55",replicate:1,fraction_order:1,profile_column:"ICP551|1"},
    {sample:"WT1",condition:"WT",replicate:1,fraction_order:1,profile_column:"WT1|1"},
    {sample:"ICP552",condition:"ICP55",replicate:2,fraction_order:1,profile_column:"ICP552|1"},
    {sample:"WT2",condition:"WT",replicate:2,fraction_order:1,profile_column:"WT2|1"},
    {sample:"ICP553",condition:"ICP55",replicate:3,fraction_order:1,profile_column:"ICP553|1"},
    {sample:"WT3",condition:"WT",replicate:3,fraction_order:1,profile_column:"WT3|1"},
    {sample:"ICP554",condition:"ICP55",replicate:4,fraction_order:1,profile_column:"ICP554|1"},
    {sample:"WT4",condition:"WT",replicate:4,fraction_order:1,profile_column:"WT4|1"}
  ];
  const series = buildProfileSeries(rows, fractions, "individual");
  const grouped = new Map();
  const samples = new Map();
  for (const row of series) {
    const groupKey = `${row.entity_id}|${row.condition}`;
    if (!grouped.has(groupKey)) grouped.set(groupKey, []);
    grouped.get(groupKey).push(row.style_index);
    if (!samples.has(row.sample)) samples.set(row.sample, new Set());
    samples.get(row.sample).add(row.style_index);
  }
  return JSON.stringify({
    series_length: series.length,
    group_styles: [...grouped.values()].map(values => [...new Set(values)].sort((a, b) => a - b)),
    sample_style_counts: [...samples.values()].map(values => values.size)
  });
})()')
individual_styles_ok <- jsonlite::fromJSON(individual_styles_ok, simplifyVector = FALSE)
stopifnot(
  identical(individual_styles_ok$series_length, 16L),
  all(vapply(
    individual_styles_ok$group_styles,
    function(values) identical(as.integer(unlist(values)), 0L),
    logical(1)
  )),
  all(unlist(individual_styles_ok$sample_style_counts) == 1L)
)
differential_match <- context$eval('differentialRowsMatch(
  [
    {method:"manhattan",entity_level:"proteoform",p_value:0.01,adjusted_p_value:0.02,profile_area_log2FC:-1.2,manhattan_log2_ratio:1.5},
    {method:"ccprofiler",entity_level:"proteoform",p_value:0.01,adjusted_p_value:0.2,log2fc:3}
  ],
  {method:"manhattan",entityLevel:"proteoform",pKind:"adjusted",maxP:0.05,minAbsFC:1,minShape:1}
).length')
stopifnot(identical(as.integer(differential_match), 1L))
null_safe_differential_match <- context$eval('differentialRowsMatch(
  [
    {method:"ccprofiler",entity_level:"proteoform",p_value:null,adjusted_p_value:null,q_value:null,log2fc:3},
    {method:"ccprofiler",entity_level:"proteoform",p_value:0.01,adjusted_p_value:null,q_value:0.02,log2fc:2},
    {method:"manhattan",entity_level:"proteoform",p_value:0.01,adjusted_p_value:0.02,profile_area_log2FC:null,log2fc:null,effect_value:null,manhattan_log2_ratio:2}
  ],
  {method:"all",entityLevel:"proteoform",pKind:"adjusted",maxP:0.05,minAbsFC:1,minShape:1}
).length')
raw_null_differential_match <- context$eval('differentialRowsMatch(
  [{method:"ccprofiler",entity_level:"proteoform",p_value:null,adjusted_p_value:0.01,q_value:0.01,log2fc:2}],
  {method:"all",entityLevel:"proteoform",pKind:"raw",maxP:0.05,minAbsFC:1,minShape:0}
).length')
stopifnot(
  identical(as.integer(null_safe_differential_match), 1L),
  identical(as.integer(raw_null_differential_match), 0L),
  identical(context$eval('formatNumber(null)'), "-")
)
stopifnot(
  identical(as.integer(context$eval('passesProteoformCount({called_proteoform_counts:"WT:2"}, "both", ["WT","ICP55"], true) ? 1 : 0')), 0L),
  identical(as.integer(context$eval('passesProteoformCount({called_proteoform_counts:"WT:2"}, "either", ["WT","ICP55"], true) ? 1 : 0')), 1L),
  identical(as.integer(context$eval('passesProteoformCount({n_proteoforms:2}, "both", ["WT","ICP55"], false) ? 1 : 0')), 1L)
)
stopifnot(identical(
  as.integer(context$eval('peptideIsSemiSpecific({is_semi_specific:true,semi_specific_side:"N"}) ? 1 : 0')),
  1L
))
stopifnot(
  identical(
    context$eval('peptideProfileLabel({peptide_sequence:"PEPTIDE",modified_sequence:"PEP(UniMod:21)TIDE",is_semi_specific:true,semi_specific_side:"N"})'),
    "PEPTIDE | Phospho | N-semi-specific"
  ),
  identical(
    context$eval('peptideProfileKey({protein_id:"P1",entity_key:"peptide::pep1",proteoform_id:"pf1"})'),
    "P1::peptide::pep1::pf1"
  ),
  identical(
    context$eval('peptideProfileLabel({peptide_sequence:"PEPTIDE",modified_sequence:"_PEPTIDE_"})'),
    "PEPTIDE | None | unknown"
  ),
  identical(
    context$eval('peptideProfileLabel({entity_id:"PEP(UniMod:21)TIDE",entity_type:"peptide"})'),
    "PEPTIDE | Phospho | unknown"
  ),
  identical(
    context$eval('traceColor({entity_type:"peptide",modified_sequence:"PEP(UniMod:21)TIDE"},0,{peptideStatusColors:{phosphoEnabled:true,phosphoColor:"#123456"}})'),
    "#123456"
  ),
  identical(
    context$eval('traceColor({entity_type:"peptide",modified_sequence:"PEP(UniMod:21)TIDE"},0,{peptideStatusColors:{phosphoEnabled:false}})'),
    "var(--cv-series-1)"
  )
)
peptide_controls_html <- context$eval('peptideTraceControls(
  [
    {protein_id:"P1",entity_key:"peptide::pep1",entity_type:"peptide",peptide_sequence:"PEPTIDE",modified_sequence:"PEP(UniMod:21)TIDE",proteoform_id:"pf1",profile_style_index:0},
    {protein_id:"P1",entity_key:"peptide::pep2",entity_type:"peptide",peptide_sequence:"OTHER",modified_sequence:"OTHER",proteoform_id:"pf2",profile_style_index:1,is_semi_specific:true,semi_specific_side:"C"}
  ],
  {excludedPeptideKeys:new Set(["P1::peptide::pep2::pf2"]),peptideStatusColors:{phosphoEnabled:true,semiSpecificEnabled:true}}
)')
stopifnot(
  grepl("PEPTIDE | Phospho | unknown", peptide_controls_html, fixed = TRUE),
  grepl("OTHER | None | C-semi-specific", peptide_controls_html, fixed = TRUE),
  grepl("1 of 2 visible", peptide_controls_html, fixed = TRUE),
  grepl('stroke-dasharray="8 3"', peptide_controls_html, fixed = TRUE)
)
profile_zoom_html <- context$eval('profileChart(
  [{entity_key:"protein::P1",entity_id:"P1",entity_type:"protein",values:[1,4,2],fractions:[
    {fraction_order:1,profile_column:"S1|1",calibrated_mw:300},
    {fraction_order:2,profile_column:"S1|2",calibrated_mw:150},
    {fraction_order:3,profile_column:"S1|3",calibrated_mw:75}
  ]}],
  0,null,function(){},{},{zoomRange:[0.2,0.8],onZoomChange:function(){}}
)')
stopifnot(
  grepl("1.7x zoom, 20-80% of the profile", profile_zoom_html, fixed = TRUE),
  grepl("data-profile-zoom-surface", profile_zoom_html, fixed = TRUE),
  grepl('data-profile-zoom-action="in"', profile_zoom_html, fixed = TRUE),
  grepl('data-profile-zoom-action="out"', profile_zoom_html, fixed = TRUE),
  grepl('data-profile-zoom-action="left"', profile_zoom_html, fixed = TRUE),
  grepl('data-profile-zoom-action="right"', profile_zoom_html, fixed = TRUE),
  grepl(">Reset view</button>", profile_zoom_html, fixed = TRUE)
)
stopifnot(
  identical(context$eval('ptmMarkClass({ptm_class:"Phosphorylation"})'), "phospho"),
  identical(context$eval('ptmMarkClass({annotation:"Unimod:122"})'), "formyl"),
  identical(context$eval('ptmMarkClass({ptm_class:"Acetylation",annotation:"Unimod:1"})'), "generic")
)
peptide_map_html <- context$eval('peptideMap(
  [{protein_id:"P1",peptide_id:"pep1",proteoform_id:"pf1",start:2,end:8,protein_length:20,protein_sequence:"MPEPTIDESEQUENCEABCDE",is_semi_specific:true,semi_specific_side:"N",terminer_feature_type:"neo-N terminus"}],
  [{source:"identified",ptm_class:"Phosphorylation",site_position:4},{source:"reference",ptm_class:"Formylation",site_position:1},{source:"reference",ptm_class:"MOD_RES",site_position:10}],
  1,
  [{condition:"WT",proteoform_id:"pf1",condition_feature_id:"WT||f1"},{condition:"ICP55",proteoform_id:"pf1",condition_feature_id:"ICP55||f1"}],
  ["WT","ICP55"]
)')
stopifnot(
  grepl(" WT</div>", peptide_map_html, fixed = TRUE),
  grepl(" ICP55</div>", peptide_map_html, fixed = TRUE),
  grepl(">pf1 ", peptide_map_html, fixed = TRUE),
  grepl("cv-reference-sequence", peptide_map_html, fixed = TRUE),
  grepl("cv-peptide-ptm-mark cv-ptm-phospho", peptide_map_html, fixed = TRUE),
  grepl("cv-reference-ptm-mark cv-ptm-formyl", peptide_map_html, fixed = TRUE),
  grepl("cv-reference-ptm-mark cv-ptm-generic", peptide_map_html, fixed = TRUE),
  grepl("cv-semi-slash", peptide_map_html, fixed = TRUE),
  grepl("TermineR", peptide_map_html, fixed = TRUE)
)

basic_output <- file.path(tempdir(), "complexome-data-viewer-basic")
unlink(basic_output, recursive = TRUE, force = TRUE)
basic_cfg <- cfg
basic_cfg$data_viewer$output_dir <- basic_output
basic_cfg$data_viewer$analysis_focus <- list(
  focus = "calibration",
  final_focus = "calibration"
)
basic_cfg$data_viewer$input <- list(
  profile_tsv = file.path(fixture, "basic_profiles.tsv"),
  profile_column_pattern = "^[^|]+\\|[0-9]+$",
  id_column = "entity_id"
)
basic <- write_standardized_data_viewer(basic_cfg)
basic_manifest <- jsonlite::read_json(basic$manifest, simplifyVector = FALSE)
stopifnot(isTRUE(basic_manifest$capabilities$profiles))
stopifnot(!isTRUE(basic_manifest$capabilities$peptide_profiles))
stopifnot(!isTRUE(basic_manifest$capabilities$peptide_map))
stopifnot(!isTRUE(basic_manifest$capabilities$ptm_sites))
stopifnot(!isTRUE(basic_manifest$capabilities$network))
stopifnot(!isTRUE(basic_manifest$capabilities$called_features))
stopifnot(!isTRUE(basic_manifest$capabilities$differential_results))

multipart_output <- file.path(tempdir(), "complexome-data-viewer-multipart")
unlink(multipart_output, recursive = TRUE, force = TRUE)
dir.create(multipart_output, recursive = TRUE)
hot_rows <- data.table::data.table(
  entity_key = rep("protein::hot", 120L),
  payload = sprintf("%04d-%s", seq_len(120L), paste(rep("x", 80L), collapse = ""))
)
multipart <- data_viewer_write_shards(
  hot_rows,
  "entity_key",
  multipart_output,
  "evidence",
  bucket_count = 8L,
  max_bytes = 2000
)
multipart_files <- list.files(multipart_output, full.names = TRUE)
stopifnot(
  length(multipart$part_counts) == 1L,
  length(multipart_files) >= 2L,
  all(file.info(multipart_files)$size <= 2000),
  !any(grepl("evidence-[0-9]+[.]json$", multipart_files)),
  grepl("part_counts", data_client_source, fixed = TRUE)
)

cat("data_viewer smoke test passed
")

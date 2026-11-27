#!/usr/bin/env Rscript

required <- c("data.table", "digest", "jsonlite")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("portal transfer smoke test requires packages: ", paste(missing, collapse = ","), call. = FALSE)
}

main_dir <- normalizePath(file.path(getwd(), "main"), winslash = "/", mustWork = TRUE)
options(standard_pipeline.main_dir = main_dir)
source(file.path(main_dir, "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(main_dir, "support_scripts", "data_viewer.R"), local = FALSE)

tmp <- tempfile("portal_transfer_smoke_")
dir.create(tmp, recursive = TRUE)
on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

cat("[setup] Dictionary identity is portable across LF and CRLF checkouts\n")
dictionary_path <- data_viewer_portal_dictionary_path()
dictionary_raw <- readBin(
  dictionary_path,
  what = "raw",
  n = file.info(dictionary_path)$size
)
dictionary_lf <- data_viewer_portal_normalize_line_endings(dictionary_raw)
dictionary_crlf <- do.call(c, lapply(dictionary_lf, function(byte) {
  if (identical(byte, as.raw(10L))) c(as.raw(13L), byte) else byte
}))
dictionary_crlf_path <- file.path(tmp, "portal_data_dictionary_crlf.json")
writeBin(dictionary_crlf, dictionary_crlf_path)
dictionary_crlf <- data_viewer_portal_load_dictionary(dictionary_crlf_path)
stopifnot(
  identical(
    data_viewer_portal_dictionary_identity()$sha256,
    "sha256:3bd1033fc29a49fa018cfe8e1ee01d2c0aa07e94ff3650118e3a428515cd75a5"
  ),
  identical(
    data_viewer_portal_dictionary_identity(dictionary_crlf)$sha256,
    data_viewer_portal_dictionary_identity()$sha256
  )
)

profile_columns <- c("WT1|1", "WT1|2", "TREAT1|1", "TREAT1|2")
unicode_profile_id <- paste0("protein::P", intToUtf8(0x1f600))
profiles <- data.table::data.table(
  entity_key = c("protein::P1", "proteoform::P2_1", unicode_profile_id),
  entity_id = c("P1", "P2_1", "P-unicode"),
  entity_type = c("protein", "proteoform", "protein"),
  protein_id = c("P1", "P2", "P-unicode"),
  gene_name = c("GENE1\nunsafe", "GENE2", "GENE3"),
  protein_name = c("Protein\tOne", "Protein Two", "Protein Unicode"),
  proteoform_id = c("", "P2_1", ""),
  peptide_id = c("", "", ""),
  predicted_mw_kda = c(50, 60, 70),
  `WT1|1` = c(10, 5, 2),
  `WT1|2` = c(20, 8, 3),
  `TREAT1|1` = c(30, 3, 4),
  `TREAT1|2` = c(40, 4, 5)
)
fractions <- data.table::data.table(
  sample = c("WT1", "WT1", "TREAT1", "TREAT1"),
  condition = c("WT", "WT", "TREAT", "TREAT"),
  replicate = 1L,
  fraction_order = c(1L, 2L, 1L, 2L),
  original_fraction = c("F1", "F2", "F1", "F2"),
  profile_column = profile_columns,
  calibrated_mw = c(100, 80, 100, 80)
)
network <- data.table::data.table(
  edge_id = c("duplicate", "duplicate"),
  source_entity_key = c("protein::P1", "protein::P1"),
  target_entity_key = c("network::P3", "proteoform::P2_1"),
  source_protein = c("P1", "P1"),
  target_protein = c("P-unicode", "P2"),
  source_gene = c("GENE1", "GENE1"),
  target_gene = c("GENE3\nline", "GENE2"),
  interaction_score = c(0.9, 0.8),
  qvalue = c(0.01, 0.02),
  condition = "WT"
)
differential <- data.table::data.table(
  result_id = c("da-1", "da-2", "distance-1"),
  entity_level = c("protein", "protein", "protein"),
  entity_key = c("protein::P1", "protein::P1", "protein::P1"),
  protein_id = "P1",
  method = c("ccprofiler", "ccprofiler", "manhattan"),
  contrast = "TREAT.vs.WT",
  feature_id = c("peak-1", "peak-2", "profile"),
  apex = c(1, 2, NA),
  p_value = c(0.01, 0.02, 0.03),
  adjusted_p_value = c(0.02, 0.03, 0.04),
  q_value = c(0.02, 0.03, 0.04),
  effect_name = c("log2FC", "log2FC", "log2_distance_ratio"),
  effect_value = c(1.2, -0.4, 0.7),
  log2fc = c(1.2, -0.4, NA),
  manhattan_mean_between = c(NA, NA, 4),
  manhattan_mean_within = c(NA, NA, 2),
  manhattan_delta = c(NA, NA, 2),
  manhattan_ratio = c(NA, NA, 2),
  manhattan_log2_ratio = c(NA, NA, 1),
  test_status = "ok",
  is_exploratory = c(FALSE, FALSE, TRUE)
)
peptides <- data.table::data.table(
  protein_id = "P1", peptide_sequence = "PEPTIDE", start = 2L, end = 8L,
  modified_sequence = "PEP[+80]TIDE", peptide_id = "pep-1", proteoform_id = "",
  protein_length = 20L, annotation_warnings = "line one\nline two"
)
portal_fasta <- file.path(tmp, "portal-proteins.fasta")
writeLines(c(">sp|P1|PORTAL_TEST", "MPEPTIDESEQUENCE"), portal_fasta, useBytes = TRUE)
missing_length_peptide <- data.table::copy(peptides)
missing_length_peptide[, protein_length := NA_integer_]
prepared_length_peptide <- data_viewer_portal_prepare_peptides(
  missing_length_peptide,
  cfg = list(data_viewer = list(input = list(protein_fasta = portal_fasta)))
)
stopifnot(identical(prepared_length_peptide$protein_length, 16L))
points <- data.table::data.table(
  entity_key = "protein::P1", profile_column = "WT1|1",
  n_identified_peptides = 1L, raw_intensity = 100, normalized_intensity = 12
)
evidence <- data.table::data.table(
  entity_key = c("protein::P1", "proteoform::P2_1", unicode_profile_id),
  profile_column = c("WT1|1", "TREAT1|2", "WT1|2"),
  peptide_id = c("pep-1", "pep-2", "pep-3"), peptide_sequence = c("PEPTIDE", "SECOND", "THIRD"),
  modified_sequence = c("PEP[+80]TIDE", "SECOND", "THIRD"),
  raw_intensity = c(100, 200, 50), normalized_intensity = c(10, 4, 3), q_value = c(0.01, 0.02, 0.03)
)
base_tables <- list(
  interaction_edges = network,
  differential_results = differential,
  peptides = peptides,
  profile_point_stats = points,
  fraction_peptide_evidence = evidence
)
cfg <- list(
  project = list(id = "portal_smoke", taxonomy_id = 9606),
  conditions = list(control = "WT", treatment = "TREAT"),
  normalization = list(method = "test normalization")
)
processing_legend <- c(
  "Profiles were standardized before portal export.",
  "Network edges are ranked by interaction score."
)
metadata <- list(
  MAINTITLE = "Portal smoke",
  SPECIES = "test",
  COMMENTS = "one\ntwo",
  MW = c(100, 80, 100, 80),
  processing_legend = processing_legend
)
project <- list(id = "portal_smoke", title = "Portal smoke", species = "test", version = "test")

cat("[1/10] Network mode writes a sanitized atomic data-only package\n")
network_result <- write_complexome_portal_package(
  tables = within(base_tables, differential_results <- data.table::data.table()),
  profile_wide = profiles,
  profile_columns = profile_columns,
  fractions = fractions,
  cfg = cfg,
  metadata_source = metadata,
  project = project,
  output_dir = file.path(tmp, "network_bundle"),
  dataset_mode = "network",
  portal_cfg = list(dataset_id = "portal_smoke_network", taxonomy_id = 9606, evidence = list(shard_count = 8L)),
  create_zip = TRUE
)
stopifnot(file.exists(network_result$zip), validate_complexome_portal_package(network_result$output_dir)$valid)
network_metadata <- jsonlite::read_json(
  file.path(network_result$output_dir, "metadata.json"),
  simplifyVector = TRUE
)
stopifnot(identical(unname(network_metadata$processing_legend), processing_legend))
stopifnot(identical(network_metadata$SHORT, project$id))
stopifnot(!data_viewer_portal_has_cr(file.path(network_result$output_dir, "network_nodes.tsv")))
stopifnot(!any(grepl("[\t\r\n]", data.table::fread(file.path(network_result$output_dir, "network_nodes.tsv"))$label)))
stopifnot(!anyDuplicated(data.table::fread(file.path(network_result$output_dir, "network_edges.tsv"))$edge_id))

cat("[2/10] ZIP entries are rooted at the payload, not a wrapper directory\n")
zip_entries <- system2("unzip", c("-Z1", shQuote(network_result$zip)), stdout = TRUE)
stopifnot("viewer_manifest.json" %in% zip_entries, !any(startsWith(zip_entries, "network_bundle/")))

cat("[3/10] A no-ZIP rerun atomically removes a stale ZIP\n")
network_no_zip <- write_complexome_portal_package(
  tables = within(base_tables, differential_results <- data.table::data.table()),
  profile_wide = profiles,
  profile_columns = profile_columns,
  fractions = fractions,
  cfg = cfg,
  metadata_source = metadata,
  project = project,
  output_dir = network_result$output_dir,
  dataset_mode = "network",
  portal_cfg = list(dataset_id = "portal_smoke_network", taxonomy_id = 9606, evidence = list(shard_count = 8L)),
  create_zip = FALSE
)
stopifnot(is.null(network_no_zip$zip), !file.exists(network_result$zip))

cat("[4/10] Quantitative mode is valid without a network\n")
quant_tables <- base_tables
quant_tables$interaction_edges <- data.table::data.table()
quant_result <- write_complexome_portal_package(
  tables = quant_tables,
  profile_wide = profiles,
  profile_columns = profile_columns,
  fractions = fractions,
  cfg = cfg,
  metadata_source = metadata,
  project = project,
  output_dir = file.path(tmp, "quant_bundle"),
  dataset_mode = "quantitative",
  portal_cfg = list(
    dataset_id = "portal_smoke_quant",
    taxonomy_id = 9606,
    evidence = list(shard_count = 8L),
    significance = list(adjusted_p_value = 0.05, absolute_log2_fold_change = 1)
  ),
  create_zip = FALSE
)
quant_manifest <- jsonlite::read_json(quant_result$manifest, simplifyVector = TRUE)
quant_da <- data.table::fread(file.path(quant_result$output_dir, "differential_abundance.tsv"))
quant_points <- data.table::fread(file.path(quant_result$output_dir, "profile_point_stats.tsv"))
stopifnot(
  validate_complexome_portal_package(quant_result$output_dir)$valid,
  identical(quant_manifest$dataset_mode, "quantitative"),
  isTRUE(quant_manifest$capabilities$differential_abundance),
  isTRUE(quant_manifest$capabilities$differential_profile),
  !isTRUE(quant_manifest$capabilities$network),
  nrow(quant_da) == 2L,
  isTRUE(quant_da[apex == 1, significant]),
  identical(quant_da[apex == 2, significant], FALSE),
  quant_points$normalized_intensity == 12,
  quant_points$profile_intensity == 10,
  nrow(data.table::fread(file.path(quant_result$output_dir, "profile_differential.tsv"))) == 1L
)

cat("[5/10] Evidence shards use the declared JavaScript UTF-16 bucket function\n")
shards <- unlist(quant_manifest$files$profile_peptide_evidence_shards, use.names = FALSE)
for (relative in shards) {
  shard <- data.table::fread(file.path(quant_result$output_dir, relative), encoding = "UTF-8")
  expected <- as.integer(sub("^.*_([0-9]+)\\.tsv$", "\\1", relative))
  stopifnot(all(data_viewer_portal_bucket(shard$profile_id, 8L) == expected))
}
unicode_expected <- as.integer((sum(utf8ToInt("protein::P")) + 0xd83d + 0xde00) %% 8L)
stopifnot(identical(data_viewer_portal_bucket(unicode_profile_id, 8L), unicode_expected))

cat("[6/10] Evidence index/column mismatches fail before writing\n")
bad_evidence_tables <- base_tables
bad_evidence_tables$fraction_peptide_evidence <- data.table::copy(evidence)
bad_evidence_tables$fraction_peptide_evidence[, profile_index := c(2L, 4L, 2L)]
evidence_error <- tryCatch({
  write_complexome_portal_package(
    tables = bad_evidence_tables,
    profile_wide = profiles,
    profile_columns = profile_columns,
    fractions = fractions,
    cfg = cfg,
    metadata_source = metadata,
    project = project,
    output_dir = file.path(tmp, "bad_evidence_bundle"),
    dataset_mode = "quantitative",
    portal_cfg = list(dataset_id = "portal_smoke_bad_evidence", taxonomy_id = 9606),
    create_zip = FALSE
  )
  NULL
}, error = identity)
stopifnot(inherits(evidence_error, "error"), !dir.exists(file.path(tmp, "bad_evidence_bundle")))

cat("[7/10] Presentation mismatches are detected\n")
manifest_backup <- file.path(tmp, "quant_manifest_backup.json")
stopifnot(file.copy(quant_result$manifest, manifest_backup, overwrite = TRUE))
invalid_presentation <- jsonlite::read_json(quant_result$manifest, simplifyVector = FALSE)
invalid_presentation$presentation$default_view <- "network"
jsonlite::write_json(invalid_presentation, quant_result$manifest, auto_unbox = TRUE, pretty = TRUE, null = "null")
presentation_check <- validate_complexome_portal_package(quant_result$output_dir, deep = FALSE)
stopifnot(!presentation_check$valid, any(grepl("default_view", presentation_check$errors, fixed = TRUE)))
stopifnot(file.copy(manifest_backup, quant_result$manifest, overwrite = TRUE))
invalid_alias <- jsonlite::read_json(quant_result$manifest, simplifyVector = FALSE)
invalid_alias$dataset_mode <- "quant"
jsonlite::write_json(invalid_alias, quant_result$manifest, auto_unbox = TRUE, pretty = TRUE, null = "null")
alias_check <- validate_complexome_portal_package(quant_result$output_dir, deep = FALSE)
stopifnot(!alias_check$valid, any(grepl("exactly network or quantitative", alias_check$errors, fixed = TRUE)))
stopifnot(file.copy(manifest_backup, quant_result$manifest, overwrite = TRUE))

cat("[8/10] Missing columns, empty mode artifacts, and uppercase booleans are rejected\n")
network_manifest_backup <- file.path(tmp, "network_manifest_backup.json")
network_edges_path <- file.path(network_no_zip$output_dir, "network_edges.tsv")
network_edges_backup <- file.path(tmp, "network_edges_backup.tsv")
stopifnot(
  file.copy(network_no_zip$manifest, network_manifest_backup, overwrite = TRUE),
  file.copy(network_edges_path, network_edges_backup, overwrite = TRUE)
)
invalid_edges <- data.table::fread(network_edges_path)
invalid_edges[, source := NULL]
invisible(data_viewer_portal_write_tsv(invalid_edges, network_edges_path))
invalid_network_manifest <- jsonlite::read_json(network_no_zip$manifest, simplifyVector = FALSE)
invalid_network_manifest$checksums$network_edges.tsv <- data_viewer_portal_sha256(network_edges_path)
jsonlite::write_json(invalid_network_manifest, network_no_zip$manifest, auto_unbox = TRUE, pretty = TRUE, null = "null")
missing_column_check <- tryCatch(validate_complexome_portal_package(network_no_zip$output_dir), error = identity)
stopifnot(is.list(missing_column_check), !missing_column_check$valid, any(grepl("missing columns", missing_column_check$errors, fixed = TRUE)))
stopifnot(
  file.copy(network_manifest_backup, network_no_zip$manifest, overwrite = TRUE),
  file.copy(network_edges_backup, network_edges_path, overwrite = TRUE)
)

da_path <- file.path(quant_result$output_dir, "differential_abundance.tsv")
da_backup <- file.path(tmp, "differential_abundance_backup.tsv")
stopifnot(file.copy(quant_result$manifest, manifest_backup, overwrite = TRUE), file.copy(da_path, da_backup, overwrite = TRUE))
empty_da <- data.table::fread(da_path)[0]
invisible(data_viewer_portal_write_tsv(empty_da, da_path))
empty_da_manifest <- jsonlite::read_json(quant_result$manifest, simplifyVector = FALSE)
empty_da_manifest$checksums$differential_abundance.tsv <- data_viewer_portal_sha256(da_path)
empty_da_manifest$rows$differential_abundance <- 0L
jsonlite::write_json(empty_da_manifest, quant_result$manifest, auto_unbox = TRUE, pretty = TRUE, null = "null")
empty_da_check <- tryCatch(validate_complexome_portal_package(quant_result$output_dir), error = identity)
stopifnot(is.list(empty_da_check), !empty_da_check$valid, any(grepl("at least one data row", empty_da_check$errors, fixed = TRUE)))
stopifnot(file.copy(manifest_backup, quant_result$manifest, overwrite = TRUE), file.copy(da_backup, da_path, overwrite = TRUE))

uppercase_da <- data.table::fread(da_path)
uppercase_da[, significant := ifelse(tolower(as.character(significant)) == "true", "TRUE", "FALSE")]
invisible(data_viewer_portal_write_tsv(uppercase_da, da_path))
uppercase_da_manifest <- jsonlite::read_json(quant_result$manifest, simplifyVector = FALSE)
uppercase_da_manifest$checksums$differential_abundance.tsv <- data_viewer_portal_sha256(da_path)
jsonlite::write_json(uppercase_da_manifest, quant_result$manifest, auto_unbox = TRUE, pretty = TRUE, null = "null")
uppercase_boolean_check <- tryCatch(validate_complexome_portal_package(quant_result$output_dir), error = identity)
stopifnot(
  is.list(uppercase_boolean_check),
  !uppercase_boolean_check$valid,
  any(grepl("lowercase true/false", uppercase_boolean_check$errors, fixed = TRUE))
)
stopifnot(file.copy(manifest_backup, quant_result$manifest, overwrite = TRUE), file.copy(da_backup, da_path, overwrite = TRUE))

cat("[9/10] Parser warnings and wrong optional row counts are rejected\n")
profiles_path <- file.path(quant_result$output_dir, "profiles.tsv")
profiles_backup <- file.path(tmp, "profiles_backup.tsv")
stopifnot(file.copy(quant_result$manifest, manifest_backup, overwrite = TRUE), file.copy(profiles_path, profiles_backup, overwrite = TRUE))
write("malformed-footer", profiles_path, append = TRUE)
malformed_manifest <- jsonlite::read_json(quant_result$manifest, simplifyVector = FALSE)
malformed_manifest$checksums$profiles.tsv <- data_viewer_portal_sha256(profiles_path)
malformed_manifest$rows$peptide_map <- malformed_manifest$rows$peptide_map + 1L
jsonlite::write_json(malformed_manifest, quant_result$manifest, auto_unbox = TRUE, pretty = TRUE, null = "null")
malformed_check <- tryCatch(validate_complexome_portal_package(quant_result$output_dir, deep = FALSE), error = identity)
stopifnot(
  is.list(malformed_check),
  !malformed_check$valid,
  any(grepl("TSV parser warning", malformed_check$errors, fixed = TRUE)),
  any(grepl("peptide_map.tsv row count", malformed_check$errors, fixed = TRUE))
)
stopifnot(file.copy(manifest_backup, quant_result$manifest, overwrite = TRUE), file.copy(profiles_backup, profiles_path, overwrite = TRUE))

cat("[10/10] Checksum tampering is detected\n")
write("tamper", profiles_path, append = TRUE)
tampered <- validate_complexome_portal_package(quant_result$output_dir, deep = FALSE)
stopifnot(!tampered$valid, any(grepl("Checksum mismatch", tampered$errors, fixed = TRUE)))

cat("[extra] Batched TSV output preserves bytes, headers and input tables\n")
batch_fixture <- data.table::data.table(
  id = sprintf("P%06d", seq_len(100003L)),
  intensity = seq_len(100003L) * 0.25,
  label = rep("a\tb\nc", 100003L),
  flag = rep(c(TRUE, FALSE, NA), length.out = 100003L)
)
batch_before <- data.table::copy(batch_fixture)
for (rows in list(seq_len(nrow(batch_fixture)), integer())) {
  fixture <- batch_fixture[rows]
  expected_path <- file.path(tmp, "single_batch.tsv")
  actual_path <- file.path(tmp, "multiple_batches.tsv")
  data.table::fwrite(
    data_viewer_portal_sanitize_table(fixture), expected_path,
    sep = "\t", eol = "\n", na = "", quote = FALSE, bom = FALSE
  )
  data_viewer_portal_write_tsv(fixture, actual_path)
  stopifnot(identical(data_viewer_portal_sha256(expected_path), data_viewer_portal_sha256(actual_path)))
}
stopifnot(identical(batch_fixture, batch_before))

evidence_input <- data.table::data.table(
  entity_key = "protein::P1", profile_column = "x|1", profile_index = 1L,
  peptide_id = "pep", peptide_sequence = "ABC", modified_sequence = "ABC",
  raw_intensity = 1.5, normalized_intensity = 2.5, q_value = 0.01
)
evidence_before <- data.table::copy(evidence_input)
evidence_prepared <- data_viewer_portal_prepare_evidence(evidence_input, "x|1")
evidence_prepared[1L, `:=`(profile_index = 2L, peptide_sequence = "XYZ", raw_intensity = 99)]
stopifnot(identical(evidence_input, evidence_before))

cat("[extra] Batched value validation retains errors across batch boundaries\n")
validation_spec <- list(type = "number", nullable = FALSE, minimum = 0, maximum = 1)
validation_values <- rep(0.5, 200003L)
validation_values[c(1L, 100001L, 200001L, 200002L, 200003L)] <- c(-1, 2, NA, Inf, -1)
expected_errors <- data_viewer_portal_schema_validate_values(c(-1, 2, NA, Inf), validation_spec, "batched")
actual_errors <- data_viewer_portal_schema_validate_values(validation_values, validation_spec, "batched")
stopifnot(setequal(actual_errors, expected_errors), !anyDuplicated(actual_errors))
cat("portal_transfer_smoke_ok\n")

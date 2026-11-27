#!/usr/bin/env Rscript

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"))) {
  repo_root <- normalizePath(file.path(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE)), ".."), winslash = "/", mustWork = TRUE)
}
source(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"), local = FALSE)

fixture <- file.path(repo_root, "tests", "fixtures", "v0_1_contract_benchmark")
input_dir <- file.path(fixture, "input")
expected_dir <- file.path(fixture, "expected")
release_dir <- file.path(fixture, "release_v0_1")
expected <- jsonlite::fromJSON(file.path(release_dir, "acceptance.json"))
pcp_path <- file.path(input_dir, "existing_pcp.tsv")
annotation_path <- file.path(input_dir, "fraction_annotation.tsv")
cfg <- list(
  root_dir = fixture,
  runtime = list(verbose = FALSE),
  input = list(mode = "existing_pcp", files = list(existing_pcp = pcp_path)),
  paths = list(fraction_annotation = annotation_path, existing_pcp = pcp_path),
  existing_pcp = list(protein_id_column = "protein_id", peptide_id_column = "peptide_id", filename_column = "filename", intensity_column = "intensity", peptide_sequence_column = "peptide_sequence"),
  conversion = list()
)

annotation <- build_annotation_table(cfg)
prepared <- pcp_from_standardized_search(read_standardized_search_table(cfg, annotation, verbose = FALSE))
stopifnot(
  nrow(annotation) == expected$fraction_annotation_rows,
  nrow(prepared) == expected$prepared_pcp_rows,
  data.table::uniqueN(prepared$protein_id) == expected$n_proteins,
  data.table::uniqueN(prepared$peptide_id) == expected$n_peptides,
  isTRUE(all.equal(sum(prepared$intensity), expected$total_intensity))
)

profile_lookup <- unique(annotation[, .(filename, sample, fraction_number)])
actual <- prepared[, .(intensity = sum(intensity)), by = .(protein_id, filename)][profile_lookup, on = "filename"]
actual[, profile_column := paste0(sample, "|", fraction_number)]
actual <- data.table::dcast(actual, protein_id ~ profile_column, value.var = "intensity", fill = 0)
reference <- data.table::fread(file.path(expected_dir, "viewer_profiles.tsv"))
profile_columns <- setdiff(names(reference), c("entity_id", "entity_type", "protein_id"))
data.table::setcolorder(actual, c("protein_id", profile_columns))
actual[, `:=`(entity_id = protein_id, entity_type = "protein")]
data.table::setcolorder(actual, c("entity_id", "entity_type", "protein_id", profile_columns))
data.table::setorder(actual, protein_id)
data.table::setorder(reference, protein_id)
stopifnot(isTRUE(all.equal(actual, reference, check.attributes = FALSE)))

axis <- data.table::fread(file.path(expected_dir, "fraction_axis.tsv"))
evidence <- data.table::fread(file.path(release_dir, "fraction_peptide_evidence.tsv"))
metadata <- jsonlite::fromJSON(file.path(expected_dir, "viewer_metadata.json"))
stopifnot(
  nrow(axis) == expected$viewer_profile_columns,
  nrow(evidence) == expected$fraction_peptide_evidence_rows,
  !anyDuplicated(evidence[, .(profile_id, profile_column, peptide_id)]),
  all(unlist(expected$required_metadata_fields) %in% names(metadata))
)
cat("v0_1_contract_benchmark_verified_smoke_ok\n")

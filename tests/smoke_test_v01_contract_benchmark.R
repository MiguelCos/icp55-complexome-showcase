#!/usr/bin/env Rscript

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"))) {
  repo_root <- normalizePath(
    file.path(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE)), ".."),
    winslash = "/",
    mustWork = TRUE
  )
}

source(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"), local = FALSE)

fixture <- file.path(repo_root, "tests", "fixtures", "v0_1_contract_benchmark")
input_dir <- file.path(fixture, "input")
expected_dir <- file.path(fixture, "expected")
acceptance <- jsonlite::fromJSON(file.path(expected_dir, "acceptance.json"))
pcp_path <- file.path(input_dir, "existing_pcp.tsv")
annotation_path <- file.path(input_dir, "fraction_annotation.tsv")

cfg <- list(
  root_dir = fixture,
  runtime = list(verbose = FALSE),
  input = list(mode = "existing_pcp", files = list(existing_pcp = pcp_path)),
  paths = list(fraction_annotation = annotation_path, existing_pcp = pcp_path),
  existing_pcp = list(
    protein_id_column = "protein_id",
    peptide_id_column = "peptide_id",
    filename_column = "filename",
    intensity_column = "intensity",
    peptide_sequence_column = "peptide_sequence"
  ),
  conversion = list()
)

annotation <- build_annotation_table(cfg)
standardized <- read_standardized_search_table(cfg, annotation, verbose = FALSE)
prepared <- pcp_from_standardized_search(standardized)

stopifnot(
  nrow(annotation) == acceptance$fraction_annotation_rows,
  nrow(standardized) == acceptance$input_rows,
  nrow(prepared) == acceptance$prepared_pcp_rows,
  data.table::uniqueN(prepared$protein_id) == acceptance$n_proteins,
  data.table::uniqueN(prepared$peptide_id) == acceptance$n_peptides,
  isTRUE(all.equal(sum(prepared$intensity), acceptance$total_intensity))
)

profile_lookup <- unique(annotation[, .(filename, sample, fraction_number)])
protein_long <- prepared[, .(intensity = sum(intensity)), by = .(protein_id, filename)][profile_lookup, on = "filename"]
protein_long[, profile_column := paste0(sample, "|", fraction_number)]
actual_wide <- data.table::dcast(protein_long, protein_id ~ profile_column, value.var = "intensity", fill = 0)
expected_wide <- data.table::fread(file.path(expected_dir, "viewer_profiles.tsv"))
profile_columns <- setdiff(names(expected_wide), c("entity_id", "entity_type", "protein_id"))
data.table::setcolorder(actual_wide, c("protein_id", profile_columns))
actual_wide[, `:=`(entity_id = protein_id, entity_type = "protein")]
data.table::setcolorder(actual_wide, c("entity_id", "entity_type", "protein_id", profile_columns))
data.table::setorder(actual_wide, protein_id)
data.table::setorder(expected_wide, protein_id)

fraction_axis <- data.table::fread(file.path(expected_dir, "fraction_axis.tsv"))
evidence <- data.table::fread(file.path(expected_dir, "fraction_peptide_evidence.tsv"))
metadata <- jsonlite::fromJSON(file.path(expected_dir, "viewer_metadata.json"))
stopifnot(
  nrow(expected_wide) == acceptance$viewer_profile_rows,
  length(profile_columns) == acceptance$viewer_profile_columns,
  isTRUE(all.equal(actual_wide, expected_wide, check.attributes = FALSE)),
  all(c("profile_column", "sample", "condition", "replicate", "fraction_order") %in% names(fraction_axis)),
  nrow(fraction_axis) == acceptance$viewer_profile_columns,
  all(c("profile_id", "profile_column", "peptide_id", "modified_sequence", "peptide_sequence", "intensity") %in% names(evidence)),
  nrow(evidence) == acceptance$fraction_peptide_evidence_rows,
  !anyDuplicated(evidence[, .(profile_id, profile_column, peptide_id)]),
  all(evidence$profile_column %in% profile_columns),
  all(unlist(acceptance$required_metadata_fields) %in% names(metadata))
)

cat("v0_1_contract_benchmark_smoke_ok\n")

#!/usr/bin/env Rscript

required_packages <- c("data.table", "digest", "jsonlite")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  cat("data_viewer_manifest_smoke_skipped missing packages:", paste(missing_packages, collapse = ","), "\n")
  quit(save = "no", status = 0)
}

main_dir <- normalizePath(file.path(getwd(), "main"), winslash = "/", mustWork = TRUE)
options(standard_pipeline.main_dir = main_dir)
source(file.path(main_dir, "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(main_dir, "support_scripts", "data_viewer.R"), local = FALSE)

expect_error <- function(expression, pattern) {
  error <- tryCatch({
    force(expression)
    NULL
  }, error = identity)
  if (is.null(error) || !grepl(pattern, conditionMessage(error), fixed = TRUE)) {
    stop("Expected error containing: ", pattern)
  }
}

network_capabilities <- list(profiles = TRUE, network = TRUE, differential_results = FALSE)
network_presentation <- data_viewer_manifest_presentation(
  list(focus = "network", final_focus = "network"),
  network_capabilities
)
stopifnot(identical(network_presentation, list(
  dataset_mode = "network",
  default_view = "network",
  application_entrypoint = "minimal_viewer"
)))

calibration_presentation <- data_viewer_manifest_presentation(
  list(focus = "calibration", final_focus = "quantitative"),
  list(profiles = TRUE, network = FALSE, differential_results = FALSE)
)
stopifnot(identical(calibration_presentation, list(
  dataset_mode = "calibration",
  default_view = "calibration",
  application_entrypoint = "minimal_viewer"
)))

quant_capabilities <- list(profiles = TRUE, network = TRUE, differential_results = TRUE)
quant_presentation <- data_viewer_manifest_presentation(
  list(focus = "quantitative"),
  quant_capabilities
)
stopifnot(identical(quant_presentation, list(
  dataset_mode = "quantitative",
  default_view = "quantitative",
  application_entrypoint = "quant_viewer"
)))

expect_error(
  data_viewer_manifest_presentation(list(final_focus = "quantitative"), network_capabilities),
  "requires the differential_results capability"
)
expect_error(
  data_viewer_manifest_presentation(list(final_focus = "network"), list(profiles = TRUE, network = FALSE)),
  "requires the network capability"
)

network_peptide_manifest <- list(
  presentation = network_presentation,
  analysis_focus = list(final_focus = "network", require_peptide_map = TRUE),
  capabilities = c(network_capabilities, list(multi_condition_profiles = TRUE, peptide_map = FALSE))
)
expect_error(
  data_viewer_validate_manifest_presentation(network_peptide_manifest),
  "requires the peptide_map capability"
)
network_peptide_manifest$capabilities$peptide_map <- TRUE
data_viewer_validate_manifest_presentation(network_peptide_manifest)

schema <- jsonlite::read_json(file.path(getwd(), "data_viewer", "viewer_bundle.schema.json"), simplifyVector = TRUE)
stopifnot("presentation" %in% schema$required)
stopifnot(identical(schema$properties$checksums$additionalProperties$pattern, "^sha256:[0-9a-f]{64}$"))

bundle_dir <- tempfile("data_viewer_manifest_smoke_")
dir.create(bundle_dir, recursive = TRUE)
on.exit(unlink(bundle_dir, recursive = TRUE, force = TRUE), add = TRUE)
required_files <- c(
  metadata = "metadata.json",
  fractions = "fractions.json",
  protein_index = "protein-index.json",
  profile_shards = "profiles.json"
)
for (path in unname(required_files)) writeLines("{}", file.path(bundle_dir, path), useBytes = TRUE)

metadata_checksum <- paste0(
  "sha256:",
  digest::digest(file = file.path(bundle_dir, required_files[["metadata"]]), algo = "sha256", serialize = FALSE)
)
manifest <- list(
  schema_version = data_viewer_contract_version,
  project = list(id = "manifest-smoke", title = "Manifest smoke test"),
  presentation = network_presentation,
  capabilities = network_capabilities,
  files = as.list(required_files),
  sharding = list(algorithm = "utf8-sum-v1", bucket_count = 1L, max_uncompressed_bytes = 1024L),
  counts = list(entities = 1L),
  checksums = list("metadata.json" = metadata_checksum)
)
manifest_path <- file.path(bundle_dir, "viewer_manifest.json")
jsonlite::write_json(manifest, manifest_path, auto_unbox = TRUE, pretty = TRUE)
validate_data_viewer_bundle(bundle_dir)

fasta_path <- file.path(bundle_dir, "proteins.fasta")
writeLines(c(
  ">sp|P12345|PROTEIN_A Example protein",
  "ACDE",
  ">tr|Q99999|PROTEIN_B Second example",
  "MPEPTIDE"
), fasta_path, useBytes = TRUE)
fasta_cfg <- list(data_viewer = list(input = list(protein_fasta = fasta_path)))
sequence_lookup <- data_viewer_fasta_sequence_lookup(fasta_cfg)
stopifnot(
  identical(unname(sequence_lookup[["P12345"]]), "ACDE"),
  identical(unname(sequence_lookup[["Q99999"]]), "MPEPTIDE")
)
peptide_lengths <- data.table::data.table(
  protein_id = c("P12345", "Q99999"),
  protein_length = c(NA_integer_, 8L)
)
peptide_lengths <- data_viewer_fill_peptide_protein_length(peptide_lengths, fasta_cfg)
stopifnot(identical(peptide_lengths$protein_length, c(4L, 8L)))

writeLines("tampered", file.path(bundle_dir, required_files[["metadata"]]), useBytes = TRUE)
expect_error(validate_data_viewer_bundle(bundle_dir), "Viewer file checksum does not match")

cat("data_viewer_manifest_smoke_ok\n")

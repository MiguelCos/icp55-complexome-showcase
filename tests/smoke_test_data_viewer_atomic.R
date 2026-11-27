#!/usr/bin/env Rscript

required <- c("arrow", "data.table", "digest", "jsonlite")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  cat("data_viewer_atomic_smoke_skipped missing packages:", paste(missing, collapse = ","), "\n")
  quit(save = "no", status = 0L)
}

main_dir <- normalizePath(file.path(getwd(), "main"), winslash = "/", mustWork = TRUE)
options(standard_pipeline.main_dir = main_dir)
source(file.path(main_dir, "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(main_dir, "support_scripts", "data_viewer.R"), local = FALSE)

tmp <- tempfile("data_viewer_atomic_smoke_")
dir.create(tmp, recursive = TRUE)
on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)
profile_path <- file.path(tmp, "profiles.tsv")
metadata_path <- file.path(tmp, "metadata.json")
network_path <- file.path(tmp, "network.tsv")
output_dir <- file.path(tmp, "data_viewer")
data.table::fwrite(data.table::data.table(
  Viewer_ID = c("P1", "P2"),
  Accession = c("P1", "P2"),
  Gene = c("G1", "G2"),
  `Protein name` = c("One", "Two"),
  feature_type = "protein",
  `sample1|0` = c(999, 999),
  `sample1|1` = c(10, 5),
  `sample1|2` = c(20, 8)
), profile_path, sep = "\t")
jsonlite::write_json(list(MAINTITLE = "Atomic smoke", SPECIES = "test", MW = c(100, 80)), metadata_path, auto_unbox = TRUE)
data.table::fwrite(data.table::data.table(
  edge_id = "P1-P2",
  source = "P1",
  target = "P2",
  interaction_score = 0.9,
  qvalue = 0.01
), network_path, sep = "\t")
cfg <- list(
  root_dir = tmp,
  output_dir = tmp,
  project = list(id = "atomic_smoke", name = "Atomic smoke", species = "test", version = "test"),
  data_viewer = list(
    enabled = TRUE,
    output_dir = output_dir,
    auto_sidecars = FALSE,
    shard_count = 8L,
    checksums = TRUE,
    input = list(
      profile_tsv = profile_path,
      metadata_json = metadata_path,
      interaction_edges_tsv = network_path
    ),
    minimal = list(enabled = TRUE, max_network_edges = 100L),
    quant = list(enabled = FALSE),
    extended = list(enabled = FALSE),
    portal_package = list(enabled = FALSE)
  )
)

cat("[1/3] Initial static bundle is written and validated\n")
first <- write_standardized_data_viewer(cfg, targets = "minimal")
first_manifest <- validate_data_viewer_bundle(first$output_dir)
stopifnot(
  dir.exists(first$output_dir),
  first_manifest$presentation$dataset_mode == "network",
  identical(as.integer(first_manifest$counts$fractions), 2L)
)

cat("[2/3] A rerun atomically replaces stale files\n")
stale <- file.path(output_dir, "browser", "shards", "profiles", "stale.json")
dir.create(dirname(stale), recursive = TRUE, showWarnings = FALSE)
writeLines("stale", stale)
second <- write_standardized_data_viewer(cfg, targets = "minimal")
stopifnot(!file.exists(stale), validate_data_viewer_bundle(second$output_dir)$presentation$dataset_mode == "network")

cat("[3/3] Windows sidecars are absent from output and checksums\n")
manifest <- jsonlite::read_json(second$manifest, simplifyVector = TRUE)
stopifnot(
  !length(list.files(output_dir, pattern = ":Zone\\.Identifier$", recursive = TRUE)),
  !any(grepl(":Zone\\.Identifier$", names(manifest$checksums)))
)
cat("data_viewer_atomic_smoke_ok\n")

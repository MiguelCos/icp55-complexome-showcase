#!/usr/bin/env Rscript
# Explicit protein presentation must reject grouped profiles, not merely hide them.
options(standard_pipeline.main_dir = file.path(getwd(), "main"))

source("main/support_scripts/pipeline_stages.R")

capabilities <- list(network = TRUE, differential_results = FALSE)

presentation <- data_viewer_manifest_presentation(list(focus = "network"), capabilities, entity_level = "protein")

stopifnot(identical(presentation$entity_level, "protein"))

unchanged_default <- data_viewer_manifest_presentation(list(focus = "network"), capabilities)

stopifnot(is.null(unchanged_default$entity_level))

mixed_rejected <- tryCatch({
  validate_data_viewer_tables(
    list(entities = data.table::data.table(entity_type = "proteoform")),
    list(presentation = presentation)
  )

  FALSE
}, error = function(error) {
  grepl("cannot contain proteoform entities", conditionMessage(error), fixed = TRUE)
})

stopifnot(mixed_rejected)

landing <- data_viewer_landing_html(list(title = "Protein publication"), capabilities, TRUE, FALSE, FALSE, protein_only = TRUE)

stopifnot(
  grepl("Publication viewer", landing, fixed = TRUE),
  !grepl("proteoform", landing, ignore.case = TRUE)
)

edge_path <- tempfile(fileext = ".tsv")

edges <- data.table::data.table(
  entity_id = "P1",
  entity_id_b = "P2",
  protein_id = "P1",
  protein_id_b = "P2",
  feature_entity_id = "peak1",
  feature_entity_id_b = "peak2",
  condition = "Soluble",
  interaction_score = 0.9,
  qvalue = 0.001,
  apex = 5L,
  apex_b = 7L,
  apex_mw = 820,
  apex_mw_b = 600
)

data.table::fwrite(edges, edge_path, sep = "\t")

cfg <- list(
  root_dir = getwd(),
  data_viewer = list(
    entity_level = "protein",
    input = list(interaction_edges_tsv = edge_path)
  )
)

entities <- data.table::data.table(
  entity_id = c("P1", "P2"),
  entity_key = c("protein::P1", "protein::P2")
)

network <- data_viewer_prepare_network(cfg, entities)

stopifnot(
  all(is.na(network$edges$qvalue)),
  identical(sort(network$nodes$apex), c(5, 7)),
  network$edges$source_peak_qvalue == 0.001
)

portal_network <- data_viewer_portal_prepare_network(network$edges)

stopifnot(
  all(is.na(portal_network$edges$qvalue)),
  portal_network$edges$source_peak_qvalue == 0.001,
  identical(sort(portal_network$nodes$apex), c(5, 7))
)

edges[, edge_qvalue := 0.02]

data.table::fwrite(edges, edge_path, sep = "\t")

with_edge_fdr <- data_viewer_prepare_network(cfg, entities)

stopifnot(with_edge_fdr$edges$qvalue == 0.02)

edges[, edge_qvalue := NULL]

edges[, entity_id := "P1_1"]

data.table::fwrite(edges, edge_path, sep = "\t")

grouped_network_rejected <- tryCatch({
  data_viewer_prepare_network(cfg, entities)

  FALSE
}, error = function(error) {
  grepl("require parent protein entity identities", conditionMessage(error), fixed = TRUE)
})

stopifnot(grouped_network_rejected)

edges[, entity_id := "P1"]

profile_wide <- data.table::data.table(
  entity_key = c("protein::P1", "protein::P2"),
  entity_id = c("P1", "P2"),
  entity_type = "protein",
  protein_id = c("P1", "P2"),
  `Soluble1|1` = c(10, 20),
  `Soluble1|2` = c(20, 40)
)

fractions <- data.table::data.table(
  profile_column = c("Soluble1|1", "Soluble1|2"),
  sample = "Soluble1",
  condition = "Soluble",
  replicate = 1L,
  fraction_order = 1:2,
  calibrated_mw = c(820, 287)
)

portal <- write_complexome_portal_package(
  tables = list(interaction_edges = edges),
  profile_wide = profile_wide,
  profile_columns = fractions$profile_column,
  fractions = fractions,
  cfg = cfg,
  metadata_source = list(MW = c(820, 287)),
  project = list(id = "protein_only", title = "Protein only", species = "Test", version = "test"),
  output_dir = tempfile("protein_portal_"),
  dataset_mode = "network",
  portal_cfg = list(taxonomy_id = 9606),
  create_zip = FALSE
)

portal_manifest <- jsonlite::read_json(
  file.path(portal$output_dir, "viewer_manifest.json")
)

stopifnot(
  identical(portal_manifest$presentation$entity_level, "protein"),
  validate_complexome_portal_package(portal$output_dir)$valid
)

cat("protein_only_viewer_smoke_ok\n")

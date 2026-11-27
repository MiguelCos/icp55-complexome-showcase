#!/usr/bin/env Rscript

missing_packages <- c("data.table", "jsonlite", "yaml")[
  !vapply(c("data.table", "jsonlite", "yaml"), requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  cat("minimal_viewer_smoke_skipped missing packages:", paste(missing_packages, collapse = ","), "\n")
  quit(save = "no", status = 0)
}

main_dir <- normalizePath(file.path(getwd(), "main"), winslash = "/", mustWork = TRUE)
options(standard_pipeline.main_dir = main_dir)
source(file.path(main_dir, "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(main_dir, "support_scripts", "minimal_viewer.R"), local = FALSE)

tmp <- tempfile("minimal_viewer_smoke_")
dir.create(tmp, recursive = TRUE)
profile_tsv <- file.path(tmp, "source_profiles.tsv")
metadata_json <- file.path(tmp, "source_metadata.json")
peptide_map_tsv <- file.path(tmp, "source_peptide_map.tsv")
peptide_annotation_tsv <- file.path(tmp, "source_peptide_annotation.tsv")
identified_ptms_tsv <- file.path(tmp, "source_identified_ptms.tsv")
protein_features_uniprot_tsv <- file.path(tmp, "source_protein_features_uniprot.tsv")
network_edges_tsv <- file.path(tmp, "source_network_edges.tsv")
annotation_tsv <- file.path(tmp, "source_annotation.tsv")
normalized_long_tsv <- file.path(tmp, "source_normalized_long.tsv")

profiles <- data.table::data.table(
  Viewer_ID = c("P1_1", "P2"),
  Accession = c("P1", "P2"),
  Gene = c("", ""),
  `Protein name` = c("", ""),
  `Pred. Protein MW [kDa]` = c(NA_real_, NA_real_),
  feature_type = c("proteoform", "protein"),
  `control1|1` = c(10, 1),
  `control1|2` = c(20, 5),
  `control1|3` = c(5, 30)
)
data.table::fwrite(profiles, profile_tsv, sep = "\t")
annotation <- data.table::data.table(
  protein_id = c("P1", "P2"),
  gene_name = c("geneA", "geneB"),
  `Protein names` = c("Protein A", "Protein B"),
  Mass = c(42000, 30500)
)
data.table::fwrite(annotation, annotation_tsv, sep = "\t")
peptide_map <- data.table::data.table(
  protein_id = c("P1", "P1", "P1", "P2"),
  gene_name = c("geneA", "geneA", "geneA", "geneB"),
  proteoform_id = c("P1_1", "P1_1", "P1_0", "P2_1"),
  peptide_id = c("PEPA", "PEPB", "PEP0", "PEPC"),
  peptide_sequence = c("AAAA", "BBBB", "DDDD", "CCCC"),
  modified_sequence = c("AAAA", "BBBB[phospho]", "DDDD", "C[111]CCC"),
  peptide_position_start = c(2, 8, 12, 5),
  peptide_position_end = c(5, 11, 15, 8),
  semi_specificity = c("specific", "semi-specific", "specific", "specific")
)
data.table::fwrite(peptide_map, peptide_map_tsv, sep = "\t")
peptide_annotation <- data.table::data.table(
  protein_id = c("P1", "P1", "P1", "P2"),
  gene_name = c("geneA", "geneA", "geneA", "geneB"),
  proteoform_id = c("P1_1", "P1_1", "P1_0", "P2_1"),
  peptide_id = c("PEPA", "PEPB", "PEP0", "PEPC"),
  protein_length = c(20, 20, 20, 15),
  protein_sequence = c("MAAAAAAAAAAAAAAAAAAA", "MAAAAAAAAAAAAAAAAAAA", "MAAAAAAAAAAAAAAAAAAA", "MCCCCCCCCCCCCCC"),
  cleavage_specificity_class = c("specific", "semi_specific", "specific", "specific"),
  semi_specific_side = c("none", "N", "none", "none"),
  contains_uniprot_modification_site = c(FALSE, TRUE, FALSE, FALSE),
  contained_uniprot_modification_sites = c(NA_character_, "MOD_RES 9; /note=\"Phosphoserine\"; /evidence=\"ECO:0000250\";", NA_character_, NA_character_),
  identified_ptm_summary = c(NA_character_, "stale annotation should be replaced", "Formyl", "Glu->pyro-Glu"),
  terminer_formylation_context = c(NA_character_, "semi-specific N terminus", NA_character_, NA_character_)
)
data.table::fwrite(peptide_annotation, peptide_annotation_tsv, sep = "\t")
identified_ptms <- data.table::data.table(
  peptide_feature_id = c("P1|PEPB", "P2|PEPC", "P1|PEP0"),
  peptide_id = c("PEPB", "PEPC", "PEP0"),
  peptide_sequence = c("BBBB", "CCCC", "DDDD"),
  modified_sequence = c("BBBB[phospho]", "C[111]CCC", "DDDD"),
  protein_id = c("P1", "P2", "P1"),
  gene_name = c("geneA", "geneB", "geneA"),
  modification_name = c("Phospho", "Glu->pyro-Glu", "Formyl"),
  unimod_id = c(21, 27, 122),
  observed_mass_shift = c(79.9663, -18.0106, 27.9949),
  modification_definition = c("Phosphorylation.", "Formation of pyro-glutamate from glutamate.", "Formylation."),
  modified_residue = c("B", "C", "D"),
  peptide_position = c(4, 1, 1),
  protein_position = c(11, 5, 12),
  ptm_parse_warning = c(NA_character_, NA_character_, NA_character_)
)
data.table::fwrite(identified_ptms, identified_ptms_tsv, sep = "\t")
protein_features_uniprot <- data.table::data.table(
  protein_id = c("P1"),
  uniprot_accession = c("P1"),
  gene_name = c("geneA"),
  feature_type = c("modified residue"),
  feature_description = c("MOD_RES 13; /note=\"Phosphothreonine\"; /evidence=\"ECO:0000250\""),
  feature_start = c(13),
  feature_end = c(13),
  feature_position = c(13),
  feature_evidence = c("ECO:0000250"),
  feature_source = c("smoke")
)
data.table::fwrite(protein_features_uniprot, protein_features_uniprot_tsv, sep = "\t")
normalized_long <- data.table::data.table(
  profile_col = c("control1|1", "control1|1", "control1|2", "control1|3"),
  protein_id = c("P1", "P1", "P1", "P2"),
  peptide_id = c("PEPA", "PEPB", "PEPA", "PEPC"),
  Intensity_raw = c(100, 200, 300, 400),
  Intensity_loess = c(10, 20, 30, 40)
)
data.table::fwrite(normalized_long, normalized_long_tsv, sep = "\t")
network_edges <- data.table::data.table(
  pair_id = c("P1|P2|apex2", "P1_1|P2|apex2", "P1_1|P2|apex3", "P1|P2|apex4"),
  entity_id = c("P1", "P1_1", "P1_1", "P1"),
  entity_id_b = c("P2", "P2", "P2", "P2"),
  protein_id = c("P1", "P1", "P1", "P1"),
  protein_id_b = c("P2", "P2", "P2", "P2"),
  gene_name = c("geneA", "geneA", "geneA", "geneA"),
  gene_name_b = c("geneB", "geneB", "geneB", "geneB"),
  complex_id = c("cc_smoke", "cc_smoke", "cc_smoke_mixed", "cc_smoke_shared"),
  peak_center_fraction = c(2, 2, 3, 4),
  observed_complex_mw_kda = c(120, 120, 155, 170),
  interaction_score = c(0.91, 0.88, 0.77, 0.66),
  qvalue = c(0.01, 0.02, 0.05, 0.08),
  edge_resolution_class = c("protein_feature_pair", "proteoform_specific_pair", "mixed_proteoform_specific_pair", "shared_proteoform_feature_pair"),
  complex_calling_mode = c("hub_neighborhood", "hub_neighborhood", "hub_neighborhood", "hub_neighborhood")
)
data.table::fwrite(network_edges, network_edges_tsv, sep = "\t")
jsonlite::write_json(
  list(
    MAINTITLE = "Minimal Viewer Smoke Test",
    SPECIES = "test species",
    VERSION = "test",
    MW = c(100, 80, 60)
  ),
  metadata_json,
  auto_unbox = TRUE,
  pretty = TRUE
)

cfg <- list(
  root_dir = tmp,
  output_dir = file.path(tmp, "data", "output", "project"),
  project = list(
    id = "smoke_project",
    name = "Smoke Project",
    species = "test species",
    version = "test"
  ),
  minimal_viewer = list(
    enabled = TRUE,
    output_dir = "data/output/project/minimal_viewer",
    source_level = "combined",
    input_annotation_tsv = annotation_tsv,
    input_peptide_map_tsv = peptide_map_tsv,
    input_peptide_annotation_tsv = peptide_annotation_tsv,
    input_identified_ptms_tsv = identified_ptms_tsv,
    input_protein_features_uniprot_tsv = protein_features_uniprot_tsv,
    input_normalized_long_tsv = normalized_long_tsv,
    input_network_edges_tsv = network_edges_tsv
  )
)

interaction_dir <- file.path(cfg$output_dir, "interaction_scoring")
dir.create(interaction_dir, recursive = TRUE, showWarnings = FALSE)
pair_scores_tsv <- file.path(interaction_dir, "interaction_pair_scores.tsv")
candidate_edges_tsv <- file.path(interaction_dir, "interaction_candidate_complex_edges.tsv")
data.table::fwrite(network_edges[1], pair_scores_tsv, sep = "\t")
Sys.sleep(1.1)
data.table::fwrite(network_edges[2:4], candidate_edges_tsv, sep = "\t")
cfg_priority <- cfg
cfg_priority$minimal_viewer$input_network_edges_tsv <- NULL
resolved_network_source <- resolve_minimal_viewer_network_edges_source(cfg_priority)
if (!identical(normalizePath(resolved_network_source, winslash = "/"), normalizePath(pair_scores_tsv, winslash = "/"))) {
  stop("Minimal viewer should prefer interaction_pair_scores.tsv for the general network view.")
}

result <- write_minimal_complexome_viewer(
  cfg = cfg,
  profile_tsv = profile_tsv,
  metadata_json = metadata_json,
  source_level = "combined"
)

required_files <- unlist(result[c("index", "profiles", "peptide_map", "profile_point_stats", "profile_peptide_evidence", "network_edges", "network_nodes", "metadata", "manifest")], use.names = FALSE)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop("Minimal viewer did not create files: ", paste(missing_files, collapse = ", "))
}

html <- paste(readLines(result$index, warn = FALSE), collapse = "\n")
if (
  !grepl("profiles.tsv", html, fixed = TRUE) ||
    !grepl("metadata.json", html, fixed = TRUE) ||
    !grepl("peptide_map.tsv", html, fixed = TRUE) ||
    !grepl("profile_point_stats.tsv", html, fixed = TRUE) ||
    !grepl("profile_peptide_evidence.tsv", html, fixed = TRUE) ||
    !grepl("network_edges.tsv", html, fixed = TRUE)
) {
  stop("Minimal viewer HTML does not reference the expected static data files.")
}
if (
  !grepl("profileEvidenceChart", html, fixed = TRUE) ||
    !grepl("Fraction peptide evidence", html, fixed = TRUE) ||
    !grepl("Before loess", html, fixed = TRUE) ||
    !grepl("After loess", html, fixed = TRUE) ||
    grepl("profileEvidenceTable", html, fixed = TRUE) ||
    grepl("id=\"annotation\"", html, fixed = TRUE)
) {
  stop("Minimal viewer HTML does not expose the expected compact click-to-inspect peptide evidence controls.")
}
if (
  !grepl("selectedProteins", html, fixed = TRUE) ||
    !grepl("selected-chip", html, fixed = TRUE) ||
    !grepl("dblclick", html, fixed = TRUE)
) {
  stop("Minimal viewer HTML does not expose double-click selected-protein chips.")
}
if (
  !grepl("peptideTooltip", html, fixed = TRUE) ||
    !grepl("Peptide color", html, fixed = TRUE) ||
    !grepl("Reference protein", html, fixed = TRUE) ||
    !grepl("Reference MOD_RES", html, fixed = TRUE) ||
    !grepl("buildProteoformGroups", html, fixed = TRUE) ||
    !grepl("Peptide detail", html, fixed = TRUE) ||
    !grepl("style=\"display:none\"", html, fixed = TRUE) ||
    grepl("option value=\"ptm\"", html, fixed = TRUE)
) {
  stop("Minimal viewer HTML does not expose the expected reactive peptide-map controls.")
}
if (
  !grepl("Gaussian smoothing sigma", html, fixed = TRUE) ||
    !grepl("function gaussianSmoothValues", html, fixed = TRUE) ||
    !grepl("step=\"0.25\"", html, fixed = TRUE)
) {
  stop("Minimal viewer HTML does not expose Shiny-compatible Gaussian smoothing controls.")
}
if (
  !grepl("function profileTraceColor", html, fixed = TRUE) ||
    !grepl("function proteinProteoformColorMap", html, fixed = TRUE) ||
    !grepl("function profileLegendEntries", html, fixed = TRUE) ||
    !grepl("stroke: s.color", html, fixed = TRUE)
) {
  stop("Minimal viewer HTML does not expose proteoform-aware peptide profile coloring.")
}
if (
  !grepl("networkTooltip", html, fixed = TRUE) ||
    !grepl("Top Edges", html, fixed = TRUE) ||
    !grepl("top score-ranked edges", html, fixed = TRUE) ||
    !grepl("drag pulls connected nodes", html, fixed = TRUE) ||
    !grepl("click a node to hold its hub highlight", html, fixed = TRUE) ||
    !grepl("double-click adds profile; Ctrl/cmd toggles", html, fixed = TRUE) ||
    !grepl("network-edge-score", html, fixed = TRUE) ||
    !grepl("group.addEventListener(\"dblclick\"", html, fixed = TRUE) ||
    !grepl("selectNodeProfile(n.id, (event.ctrlKey || event.metaKey) ? \"toggle\" : \"add\")", html, fixed = TRUE) ||
    !grepl("networkFocusedNode", html, fixed = TRUE) ||
    !grepl("function moveRelatedNetworkNodes", html, fixed = TRUE) ||
    !grepl("function updateNetworkGeometry", html, fixed = TRUE) ||
    !grepl("function renderNetworkLegend", html, fixed = TRUE) ||
    !grepl("pointerdown", html, fixed = TRUE) ||
    !grepl("function networkNodeHoverHTML", html, fixed = TRUE) ||
    !grepl("function networkEdgeHoverHTML", html, fixed = TRUE) ||
    !grepl("Connectivity score", html, fixed = TRUE) ||
    !grepl("edge_feature_type", html, fixed = TRUE) ||
    !grepl("Called features", html, fixed = TRUE) ||
    grepl("id=\"edgeTable\"", html, fixed = TRUE) ||
    grepl("function networkModeEdges", html, fixed = TRUE) ||
    grepl("function networkModeLabel", html, fixed = TRUE)
) {
  stop("Minimal viewer HTML does not expose the expected draggable score-ranked network controls and hover detail.")
}

manifest <- jsonlite::fromJSON(result$manifest)
if (!identical(manifest$viewer, "minimal_complexome_viewer")) {
  stop("Unexpected minimal viewer manifest type: ", manifest$viewer)
}
if (!identical(as.integer(manifest$rows$exported), 2L)) {
  stop("Unexpected exported row count in minimal viewer manifest.")
}
if (!identical(as.integer(manifest$rows$peptide_map), 3L)) {
  stop("Unexpected peptide-map row count in minimal viewer manifest.")
}
if (!identical(as.integer(manifest$rows$profile_point_stats), 3L)) {
  stop("Unexpected profile point-stat row count in minimal viewer manifest.")
}
if (!identical(as.integer(manifest$rows$profile_peptide_evidence), 4L)) {
  stop("Unexpected profile peptide-evidence row count in minimal viewer manifest.")
}
if (!identical(as.integer(manifest$rows$network_edges), 4L)) {
  stop("Unexpected network edge count in minimal viewer manifest.")
}
if (!identical(as.integer(manifest$rows$network_nodes), 3L)) {
  stop("Unexpected network node count in minimal viewer manifest.")
}

network_edges_out <- data.table::fread(result$network_edges)
if (!all(c("edge_feature_type", "complex_calling_mode") %in% names(network_edges_out))) {
  stop("Minimal viewer network edges are missing interaction feature-type columns.")
}
if (!identical(network_edges_out$edge_feature_type, c("protein", "proteoform", "proteoform", "shared"))) {
  stop("Minimal viewer network edges did not classify protein/proteoform/shared feature types as expected.")
}
network_nodes_out <- data.table::fread(result$network_nodes)
if (!all(c("node_feature_type", "n_called_features", "n_protein_features", "n_proteoform_features") %in% names(network_nodes_out))) {
  stop("Minimal viewer network nodes are missing feature-count/type columns.")
}
if (!all(c("shared", "proteoform") %in% network_nodes_out$node_feature_type)) {
  stop("Minimal viewer network nodes did not retain shared/proteoform feature-type classifications.")
}
if (!identical(network_nodes_out[node_id == "P1_1"]$n_proteoform_features, 1L)) {
  stop("Minimal viewer network nodes did not count called proteoform features by protein.")
}

profiles_out <- data.table::fread(result$profiles)
if (!identical(profiles_out$Gene, c("geneA", "geneB"))) {
  stop("Minimal viewer did not enrich gene symbols from annotation.")
}
if (!identical(profiles_out[["Protein name"]], c("Protein A", "Protein B"))) {
  stop("Minimal viewer did not enrich protein names from annotation.")
}
if (!isTRUE(all.equal(profiles_out[["Pred. Protein MW [kDa]"]], c(42, 30.5)))) {
  stop("Minimal viewer did not enrich monomeric MW from annotation.")
}

peptide_map_out <- data.table::fread(result$peptide_map)
required_peptide_cols <- c(
  "protein_name",
  "protein_length",
  "protein_sequence",
  "cleavage_specificity_class",
  "semi_specific_side",
  "contained_uniprot_modification_sites",
  "reference_uniprot_modification_sites",
  "identified_ptm_summary"
)
missing_peptide_cols <- setdiff(required_peptide_cols, names(peptide_map_out))
if (length(missing_peptide_cols) > 0) {
  stop("Minimal viewer peptide map is missing enriched annotation columns: ", paste(missing_peptide_cols, collapse = ", "))
}
p1b <- peptide_map_out[protein_id == "P1" & peptide_id == "PEPB"]
if (nrow(p1b) != 1L || p1b$protein_length != 20 || !grepl("Phosphoserine", p1b$contained_uniprot_modification_sites, fixed = TRUE)) {
  stop("Minimal viewer peptide map did not enrich potential UniProt modification-site context.")
}
if (!grepl("Phosphothreonine", p1b$reference_uniprot_modification_sites, fixed = TRUE)) {
  stop("Minimal viewer peptide map did not enrich reference-protein UniProt modification-site context.")
}
if (!identical(p1b$protein_name, "Protein A")) {
  stop("Minimal viewer peptide map did not enrich protein names for peptide detail display.")
}
if (!identical(p1b$identified_ptm_class, "phospho") || !grepl("UniMod:21", p1b$identified_ptm_summary, fixed = TRUE) || !grepl("B4", p1b$identified_ptm_summary, fixed = TRUE) || grepl("@pep", p1b$identified_ptm_summary, fixed = TRUE)) {
  stop("Minimal viewer peptide map did not use clean identified_ptms labels as the peptide PTM source of truth.")
}
if (nrow(peptide_map_out[proteoform_id == "P1_0"]) > 0) {
  stop("Minimal viewer peptide map should filter proteoform_0 rows.")
}
p2c <- peptide_map_out[protein_id == "P2" & peptide_id == "PEPC"]
if (nrow(p2c) != 1L || nzchar(p2c$identified_ptm_class)) {
  stop("Minimal viewer peptide map should not mark pyro-Glu as a displayed peptide PTM.")
}

point_stats <- data.table::fread(result$profile_point_stats)
p1f1 <- point_stats[profile_id == "P1_1" & profile_col == "control1|1"]
if (nrow(p1f1) != 1L || p1f1$n_identified_peptides != 2L || p1f1$raw_intensity != 300 || p1f1$normalized_intensity != 30) {
  stop("Minimal viewer point stats do not summarize proteoform-level peptide evidence correctly.")
}
p2f3 <- point_stats[profile_id == "P2" & profile_col == "control1|3"]
if (nrow(p2f3) != 1L || p2f3$n_identified_peptides != 1L || p2f3$raw_intensity != 400 || p2f3$normalized_intensity != 40) {
  stop("Minimal viewer point stats do not summarize single-protein fallback evidence correctly.")
}

peptide_evidence <- data.table::fread(result$profile_peptide_evidence)
p1e <- peptide_evidence[profile_id == "P1_1" & profile_index == 1L]
if (nrow(p1e) != 2L || sum(p1e$raw_intensity) != 300 || sum(p1e$normalized_intensity) != 30) {
  stop("Minimal viewer peptide evidence does not retain proteoform-level pre/post-loess peptide intensities.")
}
p2e <- peptide_evidence[profile_id == "P2" & profile_index == 3L]
if (nrow(p2e) != 1L || p2e$peptide_sequence != "CCCC" || p2e$raw_intensity != 400 || p2e$normalized_intensity != 40) {
  stop("Minimal viewer peptide evidence does not retain protein fallback pre/post-loess peptide intensities.")
}

cat("minimal_viewer_smoke_ok\n")
cat("index:", result$index, "\n")

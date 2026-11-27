#!/usr/bin/env Rscript

required <- c("data.table", "jsonlite")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  cat("data_viewer_multicondition_smoke_skipped missing packages:", paste(missing, collapse = ","), "\n")
  quit(save = "no", status = 0L)
}

main_dir <- normalizePath(file.path(getwd(), "main"), winslash = "/", mustWork = TRUE)
options(standard_pipeline.main_dir = main_dir)
source(file.path(main_dir, "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(main_dir, "support_scripts", "data_viewer.R"), local = FALSE)

tmp <- tempfile("data_viewer_multicondition_smoke_")
dir.create(tmp, recursive = TRUE)
on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

unstim_profiles <- file.path(tmp, "unstim_profiles.tsv")
stim_profiles <- file.path(tmp, "stim_profiles.tsv")
unstim_metadata <- file.path(tmp, "unstim_metadata.json")
stim_metadata <- file.path(tmp, "stim_metadata.json")
unstim_edges <- file.path(tmp, "unstim_edges.tsv")
stim_edges <- file.path(tmp, "stim_edges.tsv")
unstim_features <- file.path(tmp, "unstim_features.tsv")
stim_features <- file.path(tmp, "stim_features.tsv")
unstim_peptides <- file.path(tmp, "unstim_peptide_map.tsv")
stim_peptides <- file.path(tmp, "stim_peptide_map.tsv")

data.table::fwrite(data.table::data.table(
  Viewer_ID = c("P1", "P2"),
  Accession = c("P1", "P2"),
  feature_type = "protein",
  `unstim1|1` = c(10, 4),
  `unstim1|2` = c(20, 8)
), unstim_profiles, sep = "\t")
data.table::fwrite(data.table::data.table(
  Viewer_ID = c("P1", "P3"),
  Accession = c("P1", "P3"),
  feature_type = "protein",
  `stim1|1` = c(30, 6),
  `stim1|2` = c(40, 12)
), stim_profiles, sep = "\t")
jsonlite::write_json(list(MW = c(1000, 100)), unstim_metadata, auto_unbox = TRUE)
jsonlite::write_json(list(MW = c(2000, 50)), stim_metadata, auto_unbox = TRUE)
data.table::fwrite(data.table::data.table(
  source = "P1", target = "P2", feature_id = "u1", feature_id_b = "u2", interaction_score = 0.91
), unstim_edges, sep = "\t")
data.table::fwrite(data.table::data.table(
  source = "P1", target = "P3", feature_id = "s1", feature_id_b = "s3", interaction_score = 0.82
), stim_edges, sep = "\t")
data.table::fwrite(data.table::data.table(
  feature_entity_id = c("u1", "u2"), protein_id = c("P1", "P2")
), unstim_features, sep = "\t")
data.table::fwrite(data.table::data.table(
  feature_entity_id = c("s1", "s3"), protein_id = c("P1", "P3")
), stim_features, sep = "\t")
data.table::fwrite(data.table::data.table(
  protein_id = c("P1", "P2"),
  peptide_id = c("pep_shared", "pep_unstim"),
  modified_sequence = c("ABC", "DEF"),
  peptide_sequence = c("ABC", "DEF"),
  start = c(1L, 4L), end = c(3L, 6L), protein_length = c(10L, 10L),
  proteoform_id = c("P1", "P2")
), unstim_peptides, sep = "\t")
data.table::fwrite(data.table::data.table(
  protein_id = c("P1", "P3"),
  peptide_id = c("pep_shared", "pep_stim"),
  modified_sequence = c("ABC", "GHI"),
  peptide_sequence = c("ABC", "GHI"),
  start = c(1L, 7L), end = c(3L, 9L), protein_length = c(10L, 10L),
  proteoform_id = c("P1", "P3")
), stim_peptides, sep = "\t")

cfg <- list(
  root_dir = tmp,
  conditions = list(unstim = "unstim", stim = "stim"),
  data_viewer = list(
    input = list(
      profile_sources = list(
        list(path = unstim_profiles, metadata_json = unstim_metadata, condition = "unstim"),
        list(path = stim_profiles, metadata_json = stim_metadata, condition = "stim")
      ),
      interaction_edges_tsvs = list(
        list(path = unstim_edges, condition = "unstim"),
        list(path = stim_edges, condition = "stim")
      ),
      called_features_tsvs = list(
        list(path = unstim_features, condition = "unstim"),
        list(path = stim_features, condition = "stim")
      ),
      peptide_map_sources = list(
        list(path = unstim_peptides, condition = "unstim"),
        list(path = stim_peptides, condition = "stim")
      ),
      profile_column_pattern = "^[^|]+\\|[1-9][0-9]*$",
      id_column = "Viewer_ID"
    )
  )
)

fasta_path <- file.path(tmp, "proteins.fasta")
writeLines(c(
  ">sp|P1|TEST_ONE", "ACD",
  ">sp|P3|TEST_THREE", "WYV"
), fasta_path)
cfg$paths <- list(fasta_file = fasta_path)
mw_lookup <- data_viewer_fasta_monomeric_mw_lookup(cfg)
stopifnot(
  is.finite(mw_lookup[["P1"]]),
  abs(mw_lookup[["P1"]] - data_viewer_monomeric_mw_kda("ACD")) < 1e-10,
  is.na(data_viewer_monomeric_mw_kda("ACX"))
)

profile_specs <- data_viewer_profile_source_specs(cfg$data_viewer$input$profile_sources, cfg)
profile_paths <- vapply(profile_specs, `[[`, character(1), "path")
profile_mw <- data_viewer_source_profile_mw(profile_specs, cfg$data_viewer$input$profile_column_pattern)
combined <- data_viewer_read_profile_sources(
  profile_paths,
  cfg$data_viewer$input$profile_column_pattern,
  cfg$data_viewer$input$id_column
)
normalized <- data_viewer_normalize_profiles(
  combined,
  cfg,
  cfg$data_viewer$input$profile_column_pattern,
  cfg$data_viewer$input$id_column
)
stopifnot(
  identical(combined$Viewer_ID, c("P1", "P2", "P3")),
  identical(names(combined)[(ncol(combined) - 3L):ncol(combined)], c("unstim1|1", "unstim1|2", "stim1|1", "stim1|2")),
  combined[Viewer_ID == "P1", `unstim1|1`][[1L]] == 10,
  combined[Viewer_ID == "P1", `stim1|2`][[1L]] == 40,
  is.na(combined[Viewer_ID == "P2", `stim1|1`][[1L]]),
  is.finite(normalized$canonical[protein_id == "P1", predicted_mw_kda][[1L]]),
  is.na(normalized$canonical[protein_id == "P2", predicted_mw_kda][[1L]])
)

fractions <- data_viewer_fractions(
  data_viewer_profile_columns(combined, cfg$data_viewer$input$profile_column_pattern),
  cfg,
  profile_mw = profile_mw
)
stopifnot(
  identical(unique(fractions$condition), c("unstim", "stim")),
  all(fractions[, .N, by = sample]$N == 2L),
  data.table::uniqueN(fractions$condition[nzchar(fractions$condition)]) == 2L,
  identical(fractions$calibrated_mw, c(1000, 100, 2000, 50)),
  fractions[sample == "unstim1", max(calibrated_mw)] == 1000,
  fractions[sample == "stim1", max(calibrated_mw)] == 2000
)

entities <- data.table::data.table(
  entity_id = c("P1", "P2", "P3"),
  entity_key = paste0("protein::", c("P1", "P2", "P3")),
  entity_type = "protein",
  peptide_id = ""
)
network <- data_viewer_prepare_network(cfg, entities, max_edges = 10L)
features <- data_viewer_prepare_features(cfg)
peptides <- data_viewer_prepare_peptides(cfg, combined, entities)
stopifnot(
  identical(sort(unique(network$edges$condition)), c("stim", "unstim")),
  data.table::uniqueN(network$edges$edge_id) == 2L,
  all(grepl("^(stim|unstim)\\|\\|", network$edges$edge_id)),
  identical(sort(features$feature_entity_id), sort(c("unstim||u1", "unstim||u2", "stim||s1", "stim||s3"))),
  !length(setdiff(
    unique(c(network$edges$source_feature_id, network$edges$target_feature_id)),
    features$feature_entity_id
  )),
  nrow(peptides) == 3L,
  peptides[peptide_id == "pep_shared", source_conditions][[1L]] == "stim;unstim",
  peptides[peptide_id == "pep_shared", condition][[1L]] == "",
  peptides[peptide_id == "pep_unstim", source_conditions][[1L]] == "unstim",
  peptides[peptide_id == "pep_stim", source_conditions][[1L]] == "stim"
)

capabilities <- list(
  profiles = TRUE,
  multi_condition_profiles = data.table::uniqueN(fractions$condition[nzchar(fractions$condition)]) >= 2L,
  peptide_map = nrow(peptides) > 0L,
  differential_results = FALSE
)
stopifnot(
  isTRUE(capabilities$multi_condition_profiles),
  isTRUE(capabilities$peptide_map),
  !isTRUE(capabilities$differential_results)
)

evidence_cfg <- cfg
evidence_cfg$data_viewer$auto_sidecars <- FALSE
for (condition in c("unstim", "stim")) {
  evidence_path <- file.path(tmp, paste0(condition, "_evidence.tsv"))
  stats_path <- file.path(tmp, paste0(condition, "_stats.tsv"))
  intensity <- if (condition == "unstim") 12 else 37

  data.table::fwrite(
    data.table::data.table(
      profile_id = "P1",
      profile_index = 2L,
      peptide_id = "pep_shared",
      peptide_sequence = "ABC",
      modified_sequence = "ABC",
      raw_intensity = intensity,
      normalized_intensity = intensity * 2,
      q_value = 0.005
    ),
    evidence_path,
    sep = "\t"
  )

  data.table::fwrite(
    data.table::data.table(
      profile_id = "P1",
      profile_col = paste0(condition, "1|2"),
      n_identified_peptides = 1L,
      raw_intensity = intensity,
      normalized_intensity = intensity * 2
    ),
    stats_path,
    sep = "\t"
  )

  evidence_cfg$data_viewer$input$fraction_peptide_evidence_tsvs[[condition]] <- list(
    path = evidence_path,
    condition = condition
  )
  evidence_cfg$data_viewer$input$profile_point_stats_tsvs[[condition]] <- list(
    path = stats_path,
    condition = condition
  )
}

point_evidence <- data_viewer_prepare_point_evidence(
  cfg = evidence_cfg,
  profiles = normalized$canonical,
  peptides = peptides,
  entities = normalized$canonical,
  profile_columns = normalized$profile_columns,
  fractions = fractions
)

stopifnot(
  nrow(point_evidence$evidence) == 2L,
  nrow(point_evidence$stats) == 2L,
  point_evidence$evidence[profile_column == "unstim1|2", raw_intensity] == 12,
  point_evidence$evidence[profile_column == "stim1|2", raw_intensity] == 37,
  all(point_evidence$evidence$q_value == 0.005),
  all(point_evidence$evidence$entity_key == "protein::P1")
)
portal_evidence <- data_viewer_portal_prepare_evidence(
  point_evidence$evidence, normalized$profile_columns
)
stopifnot(
  identical(portal_evidence$profile_index, match(point_evidence$evidence$profile_column, normalized$profile_columns)),
  length(unique(portal_evidence$profile_index)) == 2L,
  identical(portal_evidence$raw_intensity, as.numeric(point_evidence$evidence$raw_intensity))
)

legacy_cfg <- evidence_cfg
legacy_cfg$data_viewer$input$profile_point_stats_tsv <- evidence_cfg$data_viewer$input$profile_point_stats_tsvs$unstim$path
legacy_cfg$data_viewer$input$fraction_peptide_evidence_tsv <- evidence_cfg$data_viewer$input$fraction_peptide_evidence_tsvs$unstim$path
legacy_cfg$data_viewer$input$profile_point_stats_tsvs <- list()
legacy_cfg$data_viewer$input$fraction_peptide_evidence_tsvs <- list()
legacy_evidence <- data_viewer_prepare_point_evidence(
  cfg = legacy_cfg,
  profiles = normalized$canonical,
  peptides = peptides,
  entities = normalized$canonical,
  profile_columns = normalized$profile_columns,
  fractions = fractions
)
stopifnot(
  nrow(legacy_evidence$stats) == 1L,
  nrow(legacy_evidence$evidence) == 1L,
  legacy_evidence$evidence$raw_intensity == 12,
  legacy_evidence$evidence$profile_column == normalized$profile_columns[[2L]]
)

ambiguous_cfg <- evidence_cfg
ambiguous_cfg$data_viewer$input$fraction_peptide_evidence_tsvs <- unname(lapply(
  evidence_cfg$data_viewer$input$fraction_peptide_evidence_tsvs,
  function(spec) list(path = spec$path)
))
ambiguous_error <- tryCatch(
  data_viewer_prepare_point_evidence(
    cfg = ambiguous_cfg,
    profiles = normalized$canonical,
    peptides = peptides,
    entities = normalized$canonical,
    profile_columns = normalized$profile_columns,
    fractions = fractions
  ),
  error = identity
)
stopifnot(inherits(ambiguous_error, "error"))

wrong_condition_cfg <- evidence_cfg
wrong_condition_cfg$data_viewer$input$profile_point_stats_tsvs$stim$condition <- "unstim"
wrong_condition_error <- tryCatch(
  data_viewer_prepare_point_evidence(
    cfg = wrong_condition_cfg,
    profiles = normalized$canonical,
    peptides = peptides,
    entities = normalized$canonical,
    profile_columns = normalized$profile_columns,
    fractions = fractions
  ),
  error = identity
)
stopifnot(inherits(wrong_condition_error, "error"))

cat("data_viewer_multicondition_smoke_ok\n")

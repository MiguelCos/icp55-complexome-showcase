#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = TRUE)
repository <- normalizePath(
  if (length(arguments)) arguments[[1L]] else getwd(),
  winslash = "/",
  mustWork = TRUE
)

options(standard_pipeline.main_dir = file.path(repository, "main"))

source(file.path(repository, "main/support_scripts/pipeline_utils.R"))

source(file.path(repository, "main/support_scripts/data_viewer.R"))

check_condition_assignments <- function() {
  temporary <- tempfile("viewer_condition_assignments_")

  dir.create(temporary)

  temporary <- normalizePath(temporary, winslash = "/", mustWork = TRUE)

  stopifnot(startsWith(temporary, paste0(normalizePath(tempdir(), winslash = "/"), "/")))

  on.exit(unlink(temporary, recursive = TRUE, force = TRUE), add = TRUE)

  unstim <- data.table::data.table(
    Viewer_ID = c("P1", "P2", "pep_noise", "pep_switch", "pep_empty", "pep_only"),
    feature_type = c("protein", "protein", rep("peptide", 4)),
    protein_id = c("P1", "P2", rep("P1", 4)),
    proteoform_id = c("", "", "P1_0", "P1_1", "", "P1_1"),
    peptide_id = c("", "", "pep_noise", "pep_switch", "pep_empty", "pep_only"),
    peptide_sequence = c("", "", "AAAA", "CCCC", "DDDD", "EEEE"),
    `unstim1|1` = c(1, 4, 0, 11, NA_real_, 7),
    `unstim1|2` = c(3, 5, 8, NA_real_, 2, 9)
  )

  stim <- data.table::data.table(
    Viewer_ID = c("P1", "P2", "pep_noise", "pep_switch", "pep_empty"),
    feature_type = c("protein", "protein", rep("peptide", 3)),
    protein_id = c("P1", "P2", rep("P1", 3)),
    proteoform_id = c("", "", "P1_1", "P1_2", "P1_2"),
    peptide_id = c("", "", "pep_noise", "pep_switch", "pep_empty"),
    peptide_sequence = c("", "", "AAAA", "CCCC", "DDDD"),
    `stim1|1` = c(5, 8, 13, 0, 5),
    `stim1|2` = c(6, 9, 21, 17, NA_real_),
    `stim1|3` = c(9, 7, 0, 33, 9)
  )

  paths <- file.path(temporary, c("unstim.tsv", "stim.tsv"))

  data.table::fwrite(
    unstim,
    paths[[1]],
    sep = "\t"
  )

  data.table::fwrite(
    stim,
    paths[[2]],
    sep = "\t"
  )

  pattern <- "^[^|]+\\|[1-9][0-9]*$"

  combined <- data_viewer_read_profile_sources(
    paths,
    pattern,
    "Viewer_ID"
  )

  assignments <- function(table, id, id_column = "Viewer_ID") {
    row <- table[as.character(get(id_column)) == id]

    stopifnot(
      nrow(row) == 1L,
      is.character(row$proteoform_ids_by_sample)
    )

    result <- jsonlite::fromJSON(
      row$proteoform_ids_by_sample[[1L]],
      simplifyVector = FALSE
    )

    result[sort(names(result))]
  }

  expected <- list(
    pep_noise = list(stim1 = "P1_1", unstim1 = "P1_0"),
    pep_switch = list(stim1 = "P1_2", unstim1 = "P1_1"),
    pep_empty = list(stim1 = "P1_2", unstim1 = ""),
    pep_only = list(unstim1 = "P1_1")
  )

  for (id in names(expected)) {
    stopifnot(identical(assignments(combined, id), expected[[id]]))
  }

  stopifnot(
    identical(combined[Viewer_ID == "pep_noise", proteoform_id], "P1_0"),
    identical(combined[Viewer_ID == "pep_empty", proteoform_id], "P1_2")
  )

  cfg <- list(
    root_dir = temporary,
    output_dir = file.path(temporary, "pipeline_output")
  )

  normalized <- data_viewer_normalize_profiles(
    combined,
    cfg,
    pattern,
    "Viewer_ID"
  )

  stopifnot(identical(
    normalized$profile_columns,
    c("unstim1|1", "unstim1|2", "stim1|1", "stim1|2", "stim1|3")
  ))

  for (table in list(normalized$canonical, normalized$browser)) {
    for (id in names(expected)) {
      stopifnot(identical(assignments(table, id, "entity_id"), expected[[id]]))
    }
  }

  stopifnot(
    identical(
      normalized$browser[entity_id == "pep_switch", values][[1L]],
      c(11, NA_real_, 0, 17, 33)
    ),
    identical(
      normalized$browser[entity_id == "pep_only", values][[1L]],
      c(7, 9, NA_real_, NA_real_, NA_real_)
    )
  )

  payload_path <- file.path(temporary, "profiles.json")

  data_viewer_write_columnar_json(
    normalized$browser,
    payload_path
  )

  payload <- jsonlite::read_json(
    payload_path,
    simplifyVector = FALSE
  )

  columns <- unlist(payload$columns)

  switch_index <- match("pep_switch", normalized$browser$entity_id)

  serialized_values <- payload$data[[match("values", columns)]][[switch_index]]

  stopifnot(
    is.null(serialized_values[[2L]]),
    is.numeric(serialized_values[[3L]]),
    serialized_values[[3L]] == 0
  )

  assignment_payload <- payload$data[[match("proteoform_ids_by_sample", columns)]]

  stopifnot(identical(
    jsonlite::fromJSON(assignment_payload[[switch_index]], simplifyVector = FALSE),
    jsonlite::fromJSON(normalized$browser$proteoform_ids_by_sample[[switch_index]], simplifyVector = FALSE)
  ))

  portal <- data_viewer_portal_prepare_profiles(
    normalized$canonical,
    normalized$profile_columns
  )

  portal_path <- file.path(temporary, "portal_profiles.tsv")

  data_viewer_portal_write_tsv(
    portal,
    portal_path
  )

  portal_readback <- data.table::fread(portal_path)

  for (id in names(expected)) {
    stopifnot(identical(assignments(portal_readback, id, "entity_id"), expected[[id]]))
  }

  stopifnot(identical(
    as.numeric(unlist(portal_readback[entity_id == "pep_switch", normalized$profile_columns, with = FALSE])),
    c(11, NA_real_, 0, 17, 33)
  ))

  # Historical wide tables retain their global assignment when the optional map is absent.
  legacy <- data_viewer_normalize_profiles(
    unstim,
    cfg,
    pattern,
    "Viewer_ID"
  )

  stopifnot(identical(legacy$browser[entity_id == "pep_noise", proteoform_id], "P1_0"))

  if ("proteoform_ids_by_sample" %in% names(legacy$browser)) {
    stopifnot(!any(nzchar(legacy$browser$proteoform_ids_by_sample)))
  }

  single_path <- file.path(temporary, "single_with_assignments.tsv")

  data.table::fwrite(
    combined,
    single_path,
    sep = "\t",
    quote = FALSE
  )

  single <- data_viewer_read_profile_sources(
    single_path,
    pattern,
    "Viewer_ID"
  )

  stopifnot(identical(assignments(single, "pep_noise"), expected$pep_noise))

  legacy_unstim <- data.table::copy(unstim[Viewer_ID %in% c("pep_noise", "pep_empty")])

  legacy_unstim[, `:=`(
    protein_id = NULL,
    proteoform_id = "",
    Accession = c("P1_1", "P1"),
    Uniprot_ID = "P1"
  )]

  legacy_stim <- data.table::copy(stim[Viewer_ID %in% c("pep_noise", "pep_empty")])

  legacy_stim[, `:=`(
    protein_id = NULL,
    proteoform_id = "",
    Accession = "P1",
    Uniprot_ID = "P1"
  )]

  legacy_paths <- file.path(temporary, c("legacy_unstim.tsv", "legacy_stim.tsv"))

  data.table::fwrite(
    legacy_unstim,
    legacy_paths[[1L]],
    sep = "\t"
  )

  data.table::fwrite(
    legacy_stim,
    legacy_paths[[2L]],
    sep = "\t"
  )

  legacy_combined <- data_viewer_read_profile_sources(
    legacy_paths,
    pattern,
    "Viewer_ID"
  )

  stopifnot(
    identical(assignments(legacy_combined, "pep_noise"), list(stim1 = "", unstim1 = "P1_1")),
    identical(assignments(legacy_combined, "pep_empty"), list(stim1 = "", unstim1 = ""))
  )

  explicit_empty <- data.table::copy(legacy_unstim)

  explicit_empty[, proteoform_ids_by_sample := '{"unstim1":""}']

  explicit_empty_path <- file.path(temporary, "explicit_empty_legacy.tsv")

  data.table::fwrite(
    explicit_empty,
    explicit_empty_path,
    sep = "\t",
    quote = FALSE
  )

  explicit_empty_combined <- data_viewer_read_profile_sources(
    c(explicit_empty_path, legacy_paths[[2L]]),
    pattern,
    "Viewer_ID"
  )

  explicit_empty_normalized <- data_viewer_normalize_profiles(
    explicit_empty_combined,
    cfg,
    pattern,
    "Viewer_ID"
  )

  stopifnot(
    identical(
      explicit_empty_normalized$browser[entity_id == "pep_noise", proteoform_id],
      "P1_1"
    ),
    identical(
      assignments(explicit_empty_normalized$browser, "pep_noise", "entity_id"),
      list(stim1 = "", unstim1 = "")
    )
  )

  partial_source <- data.table::copy(combined[Viewer_ID == "pep_noise"])

  partial_source[, proteoform_ids_by_sample := '{"unstim1":"P1_0"}']

  unknown_source <- data.table::copy(stim[Viewer_ID == "pep_noise"])

  unknown_source[, proteoform_ids_by_sample := "{}"]

  partial_path <- file.path(temporary, "partial_assignment.tsv")

  unknown_path <- file.path(temporary, "unknown_assignment.tsv")

  data.table::fwrite(
    partial_source,
    partial_path,
    sep = "\t",
    quote = FALSE
  )

  data.table::fwrite(
    unknown_source,
    unknown_path,
    sep = "\t",
    quote = FALSE
  )

  partial <- data_viewer_read_profile_sources(
    c(partial_path, unknown_path),
    pattern,
    "Viewer_ID"
  )

  stopifnot(identical(
    assignments(partial, "pep_noise"),
    list(unstim1 = "P1_0")
  ))

  known_source <- data.table::copy(unknown_source)

  known_source[, proteoform_ids_by_sample := '{"stim1":"P1_2"}']

  known_path <- file.path(temporary, "known_assignment.tsv")

  data.table::fwrite(
    known_source,
    known_path,
    sep = "\t",
    quote = FALSE
  )

  resolved <- data_viewer_read_profile_sources(
    c(partial_path, known_path),
    pattern,
    "Viewer_ID"
  )

  stopifnot(identical(
    assignments(resolved, "pep_noise"),
    list(stim1 = "P1_2", unstim1 = "P1_0")
  ))

  all_unknown_source <- data.table::copy(partial_source)

  all_unknown_source[, proteoform_ids_by_sample := "{}"]

  all_unknown_path <- file.path(temporary, "all_unknown_assignments.tsv")

  data.table::fwrite(
    all_unknown_source,
    all_unknown_path,
    sep = "\t",
    quote = FALSE
  )

  all_unknown <- data_viewer_read_profile_sources(
    c(all_unknown_path, unknown_path),
    pattern,
    "Viewer_ID"
  )

  stopifnot(
    identical(all_unknown$proteoform_ids_by_sample, "{}"),
    length(assignments(all_unknown, "pep_noise")) == 0L
  )

  # A row spanning two declared conditions keeps its condition-neutral identity.
  for (condition_column in c("condition", "Condition")) {
    unstim_condition <- data.table::copy(unstim)

    unstim_condition[, (condition_column) := "unstim"]

    stim_condition <- data.table::copy(stim)

    stim_condition[, (condition_column) := "stim"]

    condition_paths <- file.path(
      temporary,
      paste0(condition_column, c("_unstim.tsv", "_stim.tsv"))
    )

    data.table::fwrite(
      unstim_condition,
      condition_paths[[1L]],
      sep = "\t"
    )

    data.table::fwrite(
      stim_condition,
      condition_paths[[2L]],
      sep = "\t"
    )

    condition_combined <- data_viewer_read_profile_sources(
      condition_paths,
      pattern,
      "Viewer_ID"
    )

    stopifnot(
      identical(condition_combined[Viewer_ID == "pep_switch", get(condition_column)], ""),
      identical(condition_combined[Viewer_ID == "pep_only", get(condition_column)], "unstim")
    )

    condition_normalized <- data_viewer_normalize_profiles(
      condition_combined,
      cfg,
      pattern,
      "Viewer_ID"
    )

    stopifnot(
      identical(condition_normalized$browser[entity_id == "pep_switch", condition], ""),
      identical(condition_normalized$browser[entity_id == "pep_only", condition], "unstim")
    )
  }

  conflict <- data.table::copy(unstim[Viewer_ID == "pep_switch"])

  conflict[, proteoform_id := "P1_2"]

  conflict[, `unstim1|1` := NULL]

  conflict[, `unstim1|2` := 12]

  conflict_path <- file.path(temporary, "conflict.tsv")

  data.table::fwrite(
    conflict,
    conflict_path,
    sep = "\t"
  )

  failure <- tryCatch(
    data_viewer_read_profile_sources(
      c(paths[[1L]], conflict_path),
      pattern,
      "Viewer_ID"
    ),
    error = identity
  )

  stopifnot(
    inherits(failure, "error"),
    grepl("assign", conditionMessage(failure), ignore.case = TRUE),
    grepl("unstim1", conditionMessage(failure), fixed = TRUE)
  )

  # Exercise the normal complete exporter and its portal handoff with the same data.
  metadata_paths <- file.path(temporary, c("unstim_metadata.json", "stim_metadata.json"))

  jsonlite::write_json(
    list(MW = c(100, 50)),
    metadata_paths[[1L]],
    auto_unbox = TRUE
  )

  jsonlite::write_json(
    list(MW = c(300, 150, 75)),
    metadata_paths[[2L]],
    auto_unbox = TRUE
  )

  map_paths <- file.path(temporary, c("unstim_map.tsv", "stim_map.tsv"))

  for (index in seq_along(paths)) {
    source_table <- if (index == 1L) unstim else stim

    peptides <- source_table[feature_type == "peptide", .(
      protein_id,
      peptide_id,
      peptide_sequence,
      modified_sequence = peptide_sequence,
      proteoform_id,
      start = 1L,
      end = 4L,
      protein_length = 10L
    )]

    data.table::fwrite(
      peptides,
      map_paths[[index]],
      sep = "\t"
    )
  }

  network_path <- file.path(temporary, "network.tsv")

  data.table::fwrite(
    data.table::data.table(
      source = "P1",
      target = "P2",
      condition = c("unstim", "stim"),
      interaction_score = c(0.8, 0.9)
    ),
    network_path,
    sep = "\t"
  )

  cfg$project <- list(
    id = "condition_assignments",
    name = "Condition assignments",
    species = "Homo sapiens",
    version = "fixture"
  )

  cfg$conditions <- list(
    unstim = "unstim",
    stim = "stim"
  )

  cfg$data_viewer <- list(
    output_dir = file.path(temporary, "viewer"),
    auto_sidecars = FALSE,
    checksums = TRUE,
    shard_count = 8L,
    analysis_focus = list(
      focus = "network",
      final_focus = "network"
    ),
    input = list(
      profile_sources = list(
        list(
          path = paths[[1L]],
          metadata_json = metadata_paths[[1L]],
          condition = "unstim"
        ),
        list(
          path = paths[[2L]],
          metadata_json = metadata_paths[[2L]],
          condition = "stim"
        )
      ),
      peptide_map_sources = list(
        list(
          path = map_paths[[1L]],
          condition = "unstim"
        ),
        list(
          path = map_paths[[2L]],
          condition = "stim"
        )
      ),
      interaction_edges_tsv = network_path,
      id_column = "Viewer_ID",
      profile_column_pattern = pattern
    ),
    minimal = list(enabled = TRUE),
    quant = list(enabled = FALSE),
    extended = list(enabled = FALSE),
    portal_package = list(
      enabled = TRUE,
      output_dir = file.path(temporary, "portal"),
      dataset_id = "condition_assignments",
      dataset_mode = "network",
      taxonomy_id = 9606,
      create_zip = FALSE
    )
  )

  exported <- write_standardized_data_viewer(
    cfg,
    targets = "minimal"
  )

  exported_entities <- data.table::as.data.table(
    arrow::read_parquet(file.path(exported$output_dir, "canonical/entities.parquet"))
  )

  exported_portal <- data.table::fread(file.path(exported$portal_package$output_dir, "profiles.tsv"))

  for (id in names(expected)) {
    stopifnot(
      identical(assignments(exported_entities, id, "entity_id"), expected[[id]]),
      identical(assignments(exported_portal, id, "entity_id"), expected[[id]])
    )
  }

  # Repackaging a canonical bundle retains the same sample metadata and native arrays.
  repackaged <- write_complexome_portal_package_from_bundle(
    bundle_dir = exported$output_dir,
    output_dir = file.path(temporary, "portal_repackaged"),
    dataset_mode = "network",
    cfg = cfg,
    portal_cfg = cfg$data_viewer$portal_package,
    create_zip = FALSE
  )

  repackaged_profiles <- data.table::fread(file.path(repackaged$output_dir, "profiles.tsv"))

  for (id in names(expected)) {
    stopifnot(identical(
      assignments(repackaged_profiles, id, "entity_id"),
      expected[[id]]
    ))
  }

  for (id in normalized$canonical$entity_id) {
    canonical_values <- normalized$canonical[
      entity_id == id,
      normalized$profile_columns,
      with = FALSE
    ]

    repackaged_values <- repackaged_profiles[
      entity_id == id,
      normalized$profile_columns,
      with = FALSE
    ]

    stopifnot(identical(
      as.numeric(unlist(canonical_values)),
      as.numeric(unlist(repackaged_values))
    ))
  }

  # Canonical keys distinguish a protein and collapsed group sharing the same bare ID.
  parent_profile <- normalized$canonical[entity_id == "P1"]

  group_profile <- data.table::copy(parent_profile)

  group_profile[, `:=`(
    entity_key = "proteoform::P1",
    entity_type = "proteoform",
    proteoform_id = "P1"
  )]

  point_profiles <- data.table::rbindlist(list(parent_profile, group_profile))

  point_entities <- point_profiles[, .(
    entity_key,
    entity_id,
    entity_type,
    protein_id,
    proteoform_id,
    peptide_id
  )]

  point_columns <- c("unstim1|1", "unstim1|1", "stim1|2", "stim1|3")

  point_keys <- c("protein::P1", "proteoform::P1", "protein::P1", "proteoform::P1")

  point_stats <- data.table::data.table(
    entity_key = c("protein::P1", "proteoform::P1", NA_character_, ""),
    profile_id = c("P1", "P1", "P1", "proteoform::P1"),
    profile_column = point_columns,
    n_identified_peptides = 1:4,
    raw_intensity = c(10, 20, 30, 40),
    normalized_intensity = c(100, 200, 300, 400)
  )

  point_evidence <- data.table::copy(point_stats)

  point_evidence[, `:=`(
    peptide_id = paste0("observed_peptide_", 1:4),
    peptide_sequence = "AAAA",
    modified_sequence = "AAAA",
    q_value = c(0.001, 0.002, 0.003, 0.004)
  )]

  stopifnot(identical(
    data_viewer_point_profile_ids(point_stats),
    c("protein::P1", "proteoform::P1", "P1", "proteoform::P1")
  ))

  stats_path <- file.path(temporary, "canonical_point_stats.tsv")

  evidence_path <- file.path(temporary, "canonical_point_evidence.tsv")

  data.table::fwrite(
    point_stats,
    stats_path,
    sep = "\t"
  )

  data.table::fwrite(
    point_evidence,
    evidence_path,
    sep = "\t"
  )

  point_cfg <- cfg

  point_cfg$data_viewer$input$profile_point_stats_tsv <- stats_path

  point_cfg$data_viewer$input$fraction_peptide_evidence_tsv <- evidence_path

  point_fractions <- data_viewer_fractions(
    normalized$profile_columns,
    point_cfg
  )

  resolved_points <- data_viewer_prepare_point_evidence(
    cfg = point_cfg,
    profiles = point_profiles,
    peptides = data.table::data.table(),
    entities = point_entities,
    profile_columns = normalized$profile_columns,
    fractions = point_fractions
  )

  for (table in list(resolved_points$stats, resolved_points$evidence)) {
    stopifnot(
      nrow(table) == 4L,
      identical(table$entity_key, point_keys),
      identical(table$profile_column, point_columns),
      identical(as.numeric(table$raw_intensity), c(10, 20, 30, 40)),
      identical(as.numeric(table$normalized_intensity), c(100, 200, 300, 400))
    )
  }

  stopifnot(identical(
    resolved_points$evidence$q_value,
    c(0.001, 0.002, 0.003, 0.004)
  ))
}

check_condition_assignments()

cat("viewer_condition_assignments_smoke_ok\n")

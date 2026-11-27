#!/usr/bin/env Rscript

options(standard_pipeline.main_dir = file.path(getwd(), "main"))

source(file.path(getwd(), "main/support_scripts/pipeline_utils.R"))

source(file.path(getwd(), "main/support_scripts/data_viewer.R"))

# The two unstimulated replicates and the stimulated lane have unequal lengths.
fractions <- data.table::data.table(
  condition = c("unstim", "unstim", "unstim", rep("stim", 4)),
  sample = c("unstim1", "unstim1", "unstim2", rep("stim1", 4))
)

profiles <- data.table::data.table(
  protein_id = c(rep("P1", 3), rep("P2", 4), "P3", "P4", "P5", "P6"),
  proteoform_id = c("P1_1", "P1_2", "P1_3", "P2_1", "P2_2", "", "P2_1", "P3", "P4_0", "P5_1", "P6_1"),
  entity_type = c(rep("proteoform", 5), "protein", "peptide", rep("proteoform", 4)),
  gene_name = "",
  protein_name = "",
  predicted_mw_kda = NA_real_,
  peptide_id = c(rep("", 6), "candidate", rep("", 4)),
  values = list(
    c(0, NA_real_, NA_real_, NA_real_, NA_real_, NA_real_, NA_real_),
    c(NA_real_, NA_real_, NA_real_, NA_real_, 4, NA_real_, NA_real_),
    c(NA_real_, NA_real_, 0, NA_real_, 0, NA_real_, NA_real_),
    rep(NA_real_, 7),
    rep(NA_real_, 7),
    rep(5, 7),
    rep(9, 7),
    rep(3, 7),
    rep(4, 7),
    c(NA_real_, NA_real_, NA_real_, 1, 2, 3, 4),
    c(Inf, NaN, -Inf, rep(NA_real_, 4))
  )
)

# Abundance availability is authoritative even when optional sidecars disagree.
index <- data_viewer_protein_index(
  entities = profiles,
  ptm_sites = data.table::data.table(),
  condition_calls = data.table::data.table(
    protein_id = "P2",
    condition = "unstim",
    proteoform_id = c("P2_1", "P2_2")
  ),
  called_features = data.table::data.table(
    protein_id = c("P1", "P2"),
    condition = "stim",
    protein_n_quantifiable_proteoforms_after_filter = c(0L, 2L)
  ),
  fractions = fractions
)

stopifnot(
  index[protein_id == "P1", n_proteoforms] == 3L,
  index[protein_id == "P1", called_proteoform_count] == 2L,
  index[protein_id == "P1", called_proteoform_counts] == "stim:2;unstim:2",
  index[protein_id == "P5", n_proteoforms] == 1L,
  index[protein_id == "P5", called_proteoform_counts] == "stim:1;unstim:0",
  all(index[protein_id %in% c("P2", "P3", "P4", "P6"), n_proteoforms] == 0L),
  all(index[protein_id %in% c("P2", "P3", "P4", "P6"), called_proteoform_counts] == "stim:0;unstim:0")
)

# Repeated observations of one split in a condition count once.
duplicate_profiles <- data.table::rbindlist(
  list(profiles, profiles[1L]),
  use.names = TRUE
)

duplicate_counts <- data_viewer_profile_proteoform_counts(
  duplicate_profiles,
  fractions
)

stopifnot(
  duplicate_counts[protein_id == "P1", n_proteoforms] == 3L,
  duplicate_counts[protein_id == "P1", called_proteoform_counts] == "stim:2;unstim:2"
)

legacy_counts <- data_viewer_profile_proteoform_counts(
  profiles,
  data.table::data.table()
)

stopifnot(
  legacy_counts[protein_id == "P1", n_proteoforms] == 3L,
  legacy_counts[protein_id == "P1", called_proteoform_count] == 3L,
  all(legacy_counts$called_proteoform_counts == "")
)

metadata_only <- data.table::copy(profiles)

metadata_only[, values := NULL]

metadata_counts <- data_viewer_profile_proteoform_counts(
  metadata_only,
  fractions
)

stopifnot(
  metadata_counts[protein_id == "P1", n_proteoforms] == 3L,
  all(metadata_counts$called_proteoform_counts == "")
)

unknown_fractions <- data.table::copy(fractions)

unknown_fractions[1L, `:=`(condition = "", sample = "")]

unknown_counts <- data_viewer_profile_proteoform_counts(
  profiles,
  unknown_fractions
)

stopifnot(
  unknown_counts[protein_id == "P1", called_proteoform_count] == 3L,
  all(unknown_counts$called_proteoform_counts == "")
)

sample_fractions <- data.table::copy(fractions)

sample_fractions[, condition := ""]

sample_counts <- data_viewer_profile_proteoform_counts(
  profiles,
  sample_fractions
)

stopifnot(
  sample_counts[protein_id == "P1", called_proteoform_counts] == "stim1:2;unstim1:1;unstim2:1"
)

incomplete_counts <- data_viewer_profile_proteoform_counts(
  profiles,
  fractions[-1L]
)

stopifnot(all(incomplete_counts$called_proteoform_counts == ""))

empty_counts <- data_viewer_profile_proteoform_counts(
  profiles[0L],
  fractions
)

stopifnot(
  nrow(empty_counts) == 0L,
  identical(names(empty_counts), names(legacy_counts))
)

cat("viewer_proteoform_counts_smoke_ok\n")

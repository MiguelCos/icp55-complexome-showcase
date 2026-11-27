suppressPackageStartupMessages({
  library(data.table)
})

source(file.path("main", "support_scripts", "interaction_feature_scoring.R"))

profile_matrix <- rbind(
  P1 = c(0, 0, 1, 5, 10, 5, 1, 0, 0, 0),
  P2 = rep(1, 10),
  P3 = c(0, 0, 1, 5, 10, 5, 1, 0, 0, 0)
)
colnames(profile_matrix) <- as.character(seq_len(ncol(profile_matrix)))

profiles <- list(
  matrix = profile_matrix,
  fractions = seq_len(ncol(profile_matrix))
)

entity_metadata <- data.table(
  protein_id = c("P1", "P2", "P3"),
  entity_id = c("P1", "P2", "P3"),
  gene_name = c("gene1", "gene2", "gene3"),
  entity_n_peptides = c(1L, 1L, 3L),
  entity_has_semi_specific_peptide = c(FALSE, FALSE, FALSE),
  entity_n_semi_specific_peptides = c(0L, 0L, 0L)
)

monomer_mw <- data.table(
  protein_id = c("P1", "P2", "P3"),
  gene_name = c("gene1", "gene2", "gene3"),
  protein_name = NA_character_,
  monomer_mw_kda = c(10, 20, 30)
)

feature_table <- data.table(
  protein_id = character(),
  entity_id = character(),
  entity_profile_id = character(),
  feature_detection_class = character()
)

params <- interaction_default_config()
params$entity_level <- "proteoform"
params$exclude_decoys <- TRUE
params$low_peptide_profile_rescue <- list(
  enabled = TRUE,
  entity_scope = "protein",
  min_peptides = 1,
  max_peptides = 2,
  require_no_existing_feature = TRUE,
  min_nonzero_fractions = 3,
  min_peakiness = 2,
  max_peak_width_slices = 8,
  min_local_signal_fraction = 0.5,
  boundary_height_fraction = 0.25,
  min_apex_height = 0,
  min_total_area = 0
)

rescue <- interaction_rescue_low_peptide_profile_features(
  features = feature_table,
  profiles = profiles,
  entity_metadata = entity_metadata,
  monomer_mw = monomer_mw,
  params = params
)

rescued_ids <- rescue$features[feature_detection_class == "rescued_low_peptide_profile"]$protein_id
stopifnot("P1" %in% rescued_ids)
stopifnot(!"P2" %in% rescued_ids)
stopifnot(!"P3" %in% rescued_ids)
stopifnot(nrow(rescue$candidate_report[protein_id == "P2" & !rescue_quality_pass]) == 1L)
stopifnot(nrow(rescue$candidate_report[protein_id == "P3" & !rescue_peptide_count_pass]) == 1L)

cat("low-peptide profile rescue smoke test passed\n")

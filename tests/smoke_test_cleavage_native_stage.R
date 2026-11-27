#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

options(standard_pipeline.main_dir = normalizePath("main", winslash = "/"))
source("main/support_scripts/pipeline_stages.R")

stopifnot(
  identical(stage_cleavage_migration(list()), list(enabled = FALSE)),
  "cleavage_migration" %in% list_standardized_pipeline_stages()$stage
)

# The N and C variants share a precursor but have different scissile bonds.
fasta <- Biostrings::AAStringSet(c("sp|P|TEST GN=TEST" = "MYASGKT"))

peptides <- data.table(protein_id = "P", peptide_id = c("Nlong", "Nshort", "AcN", "Clong", "Cshort"),
  sequence = c("YASGK", "ASGK", "ASGK", "ASG", "AS"),
  specificity = c("semi_Nterm", "specific", "specific", "semi_Cterm", "specific"),
  chemistry = c("unmodified", "unmodified", "nterm:Acetyl", "unmodified", "unmodified"),
  source_shared = FALSE)

inventory <- cleavage_bond_context(proteolytic_fasta_inventory(peptides, fasta), fasta)

stopifnot(
  inventory[peptide_id == "Nlong", bond_p1] == "M",
  inventory[peptide_id == "Clong", bond_p1] == "G",
  inventory[peptide_id == "Clong", bond_p1_prime] == "K",
  inventory[peptide_id == "Cshort", c_bond_p1] == "S"
)

lanes <- inventory[, .(protein_id, peptide_id, n_positive = 3L, support_eligible_lane = TRUE)]
pairs <- cleavage_adjacent_pairs(inventory, lanes)

stopifnot(
  pairs[intermediate_id == "Nlong" & mature_id == "Nshort", pair_supported],
  !pairs[intermediate_id == "Nlong" & mature_id == "AcN", pair_supported],
  pairs[intermediate_id == "Clong" & mature_id == "Cshort", orientation] == "C"
)

# A replicate number reused in independent conditions cannot yield a paired effect.
settings <- list(numerator = "KO", denominator = "WT", paired_replicates = FALSE)
unpaired <- cleavage_measured_amounts(peptides, data.table(), inventory, pairs, settings, data.table())
stopifnot(nrow(unpaired) == 0L, "protein_relative_log2_ratio" %in% names(unpaired))

# Read the preset through R's YAML parser. Y and N must retain residue/side meaning.
preset <- yaml::read_yaml("main/config/presets/cleavage_migration_icp55.yaml")
resolved <- cleavage_migration_settings(preset)

stopifnot(
  isTRUE(resolved$paired_replicates),
  identical(resolved$patterns[[1L]]$orientation, "N"),
  identical(resolved$patterns[[1L]]$p1, c("Y", "F", "L", "Q", "R"))
)

# PTM-pooled IDs retain the original score, scope and source constituent.
search <- data.table(protein_id = "P", peptide_id = c("A", "modified_A", "B"),
  analysis_peptide_id = c("A", "A", "B"), filename = "run1",
  source_engine = c("FragPipe", "FragPipe", "existing_pcp"), source_file = c("psm.tsv", "psm.tsv", "pcp.tsv"),
  q_value = c(0.001, 0.003, NA_real_), posterior_error_probability = c(0.005, 0.008, NA_real_),
  confidence = c(0.94, 0.98, NA_real_))
forms <- unique(search[, .(protein_id, peptide_id = analysis_peptide_id)])
quality <- cleavage_identification(forms, search, data.table(), data.table(filename = "run1"), list())
stopifnot(
  quality$inventory[peptide_id == "A", id_q_value_min] == 0.001,
  quality$inventory[peptide_id == "A", id_probability_max] == 0.98,
  quality$inventory[peptide_id == "A", n_source_peptides] == 2L,
  nrow(quality$scores) == 6L,
  quality$inventory[peptide_id == "B", id_score_status] == "identification score unavailable"
)

cat("Passed optional native stage, both cleavage orientations, chemistry and pairing.\n")

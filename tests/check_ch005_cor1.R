# Run from the checkout root with the frozen CH005 manuscript project as the argument.
project <- commandArgs(trailingOnly = TRUE)
stopifnot(length(project) == 1L)

library(CCprofiler)
library(data.table)
source("main/support_scripts/pipeline_utils.R")

profile_dir <- file.path(project, "data/CH005_qcr_complexome/minimal_processed_data")
result_dir <- file.path(project, "results/CH005_qcr_complexome")
native_lanes <- readRDS(file.path(profile_dir, "native_lane_traces.rds"))

# Keep the same peptide pool in each lane as in the full-data quantification.
cor1_lanes <- lapply(native_lanes, function(lane) {
  ids <- lane$trace_annotation[protein_id == "P07256", id]

  subset(lane, trace_subset_ids = ids)
})

names(cor1_lanes) <- names(native_lanes)

class(cor1_lanes) <- "tracesList"

selection <- fread(file.path(result_dir, "top4_peptide_selection.tsv"))

selected_peptides <- selection[protein_id == "P07256" & selected == TRUE, id]

stopifnot(length(selected_peptides) == 4L)

protein_profiles <- quantify_protein_traces(
  traces = cor1_lanes,
  cfg = list(protein_level_quantification = list(topN = 4, verbose = FALSE))
)

for (lane_name in names(cor1_lanes)) {
  condition <- sub("1$", "", lane_name)

  frozen_profiles <- fread(
    file.path(profile_dir, "profiles", paste0("protein_abundance_", condition, ".tsv"))
  )

  lane_columns <- names(frozen_profiles)[startsWith(names(frozen_profiles), paste0(lane_name, "|"))]

  fractions <- sub(".*[|]", "", lane_columns)

  expected <- as.numeric(unlist(frozen_profiles[protein_id == "P07256", ..lane_columns]))

  measured_peptides <- cor1_lanes[[lane_name]]$traces[id %in% selected_peptides, ..fractions]

  peptide_sum <- colSums(measured_peptides)

  abundance <- as.numeric(unlist(protein_profiles[[lane_name]]$traces[, ..fractions]))

  stopifnot(
    isTRUE(all.equal(unname(peptide_sum), expected, tolerance = 1e-12)),
    isTRUE(all.equal(abundance, expected, tolerance = 1e-12))
  )

  if (condition == "Soluble") {
    cat("Soluble fraction 14:", format(abundance[fractions == "14"], digits = 16), "\n")
  }
}

migration_features <- fread(
  file.path(result_dir, "feature_calling_uniform_20261105/protein_features_Soluble.tsv")
)

cor1_features <- migration_features[protein_id == "P07256"][order(apex)]

stopifnot(
  identical(as.integer(cor1_features$apex), c(5L, 14L)),
  all(abs(cor1_features$apex_mw - c(820.215, 287.356)) < 0.01)
)

cat("COR1 native abundance passed for all three lanes and both frozen migration coordinates.\n")

#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

source("main/support_scripts/science/migration_features/semispecific_peaks.R")

inventory <- data.table(
  protein_id = "P", peptide_id = c("moved", "two_points", "one_sided", "double", "unshared", "ambiguous", "C_end"),
  globally_unique = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE),
  source_shared = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
  specificity = c(rep("semi_Nterm", 6), "semi_Cterm"), start = 26L, end = 43L)

axis <- CJ(condition = c("KO", "WT"), replicate = 1:4, fraction = 1:15)

axis[, sample := paste(condition, replicate, sep = "_")]

axis[, `:=`(native_fraction = fraction, calibrated_mw = 1000 / fraction)]

add_form <- function(id, coordinates, intensities, conditions = c("KO", "WT"), reps = 1:4) {
  rows <- CJ(condition = conditions, replicate = reps, fraction = coordinates)
  rows[, `:=`(protein_id = "P", peptide_id = id, sample = paste(condition, replicate, sep = "_"),
    intensity = intensities[match(fraction, coordinates)], native_fraction = fraction)]
  rows
}

source_rows <- rbindlist(list(
  add_form("moved", 3:7, c(1, 3, 10, 3, 1), "WT"),
  add_form("moved", 4:8, 2 * c(1, 3, 10, 3, 1), "KO"),
  add_form("two_points", 2:3, c(2, 3), reps = 1L),
  add_form("two_points", 3:4, c(3, 2), reps = 2L),
  add_form("one_sided", 5:7, c(2, 6, 2), "WT"),
  add_form("double", 2:12, c(1, 4, 10, 4, 1, 1, 2, 8, 4, 2, 1)),
  add_form("C_end", c(2, 3, 5), c(1, 8, 1)),
  add_form("unshared", 5:7, c(2, 6, 2)),
  add_form("ambiguous", 5:7, c(2, 6, 2))))

result <- semispecific_peak_analysis(inventory, source_rows, axis, "KO", "WT")

stopifnot(
  !any(result$eligibility$peptide_id %in% c("unshared", "ambiguous")),
  result$eligibility[peptide_id == "two_points", eligible],
  result$eligibility[peptide_id == "C_end", eligible],
  !any(result$nodes$peptide_id %in% c("two_points", "C_end")),
  result$nodes[peptide_id == "double", .N] == 4L,
  result$nodes[peptide_id == "moved", uniqueN(node_id)] == 1L,
  result$nodes[peptide_id == "moved" & condition == "KO", apex] == 6L,
  all(result$traces$intensity > 0),
  any(!result$traces$in_peak_window),
  result$comparisons[peptide_id == "one_sided", detection_status] == "denominator detection only",
  all(is.na(result$paired_areas[peptide_id == "one_sided", area_log2_ratio])),
  all(result$paired_areas[peptide_id == "moved", joint_fractions] == "4;5;6;7"),
  all(result$paired_areas[peptide_id == "moved", area_log2_ratio] == 1),
  result$comparisons[peptide_id == "moved", median_paired_apex_shift] == 1L,
  result$comparisons[peptide_id == "moved", consensus_apex_shift] == 1L,
  result$comparisons[peptide_id == "moved", movement_status] == "paired measured apices",
  all(result$paired_areas[peptide_id == "moved", area_ratio] == 2),
  result$nodes[peptide_id == "moved" & condition == "WT", apex_mw] == 200,
  result$paired_areas[peptide_id == "moved", .N] == 4L)

# No measured peak with three informative points can cross a physical gap,
# including when excluded fractions have been removed from the processed axis.
renumbered <- copy(source_rows[peptide_id == "C_end"])

renumbered[, fraction := match(native_fraction, c(2L, 3L, 5L))]

cropped_axis <- unique(renumbered[, .(condition, replicate, sample, fraction, native_fraction)])

empty <- semispecific_peak_analysis(inventory[peptide_id == "C_end"], renumbered, cropped_axis, "KO", "WT")

stopifnot(nrow(empty$peaks) == 0L, nrow(empty$comparisons) == 0L,
  all(empty$diagnostics$peak_status == "no bounded measured maximum"))

# A plateau is one summit and weak shoulders do not create an independent peak.
shape <- semispecific_run_peaks(1:7, c(1, 8, 9, 8.9, 9, 7, 1), semispecific_peak_parameters())

stopifnot(nrow(shape) == 1L, shape$apex == 3L)

cat("Measured semi-specific migration peak smoke passed.\n")

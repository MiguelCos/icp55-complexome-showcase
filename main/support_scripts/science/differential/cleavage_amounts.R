# Compare source-supported peptide amounts on matched fractions of paired lanes.
proteolytic_paired_amounts <- function(candidates, support, references, pairs, numerator, denominator, min_reference_sequences = 3L, design = NULL) {
  if (is.null(design)) design <- support
  design <- unique(design[condition %in% c(numerator, denominator), .(sample, condition, replicate)])
  if (anyDuplicated(design, by = c("condition", "replicate"))) {
    stop("More than one sample maps to a condition and replicate in the cleavage report.")
  }

  # Compare physical fractions across a biological pair when a lane's processed
  # fraction numbers were renumbered after exclusion. Keep both axes auditable.
  native_column <- if ("native_fraction" %in% names(support)) "native_fraction" else "fraction"
  positive <- support[protein_id %in% candidates$protein_id & condition %in% c(numerator, denominator) &
    is.finite(intensity) & intensity > 0, .(amount = sum(intensity)),
    by = .(protein_id, peptide_id, replicate, native_fraction = get(native_column), fraction, condition)]

  matched <- merge(
    positive[condition == numerator, .(protein_id, peptide_id, replicate, native_fraction,
      numerator_fraction = fraction, numerator_amount = amount)],
    positive[condition == denominator, .(protein_id, peptide_id, replicate, native_fraction,
      denominator_fraction = fraction, denominator_amount = amount)],
    by = c("protein_id", "peptide_id", "replicate", "native_fraction")
  )

  reference_ids <- unique(references[reference_eligible == TRUE, .(protein_id, peptide_id, sequence)])

  reference_cells <- merge(matched, reference_ids, by = c("protein_id", "peptide_id"))
  data.table::setkey(reference_cells, protein_id, replicate, native_fraction)

  ids <- unique(candidates[, .(protein_id, peptide_id)])
  design_rows <- ids[, .(replicate = unique(design$replicate)), by = .(protein_id, peptide_id)]

  amount <- matched[ids, on = .(protein_id, peptide_id), nomatch = 0L][,
    .(n_joint_fractions = .N, joint_native_fractions = paste(sort(native_fraction), collapse = ";"),
      numerator_fractions = paste(numerator_fraction[order(native_fraction)], collapse = ";"),
      denominator_fractions = paste(denominator_fraction[order(native_fraction)], collapse = ";"),
      numerator_sum = sum(numerator_amount), denominator_sum = sum(denominator_amount)),
    by = .(protein_id, peptide_id, replicate)]

  relative <- merge(design_rows, amount, by = c("protein_id", "peptide_id", "replicate"), all.x = TRUE)
  relative[, fraction_basis := if (native_column == "native_fraction") "physical fraction" else "source fraction"]
  relative[is.na(n_joint_fractions), n_joint_fractions := 0L]
  relative[, `:=`(n_references = 0L, reference_sequences = NA_character_,
                  peptide_log2_ratio = NA_real_, reference_log2_ratio = NA_real_)]
  relative[n_joint_fractions > 0L, peptide_log2_ratio := log2(numerator_sum / denominator_sum)]

  for (i in which(relative$n_joint_fractions > 0L)) {
    protein <- relative$protein_id[[i]]
    peptide <- relative$peptide_id[[i]]
    bio_rep <- relative$replicate[[i]]
    measured_fractions <- type.convert(strsplit(relative$joint_native_fractions[[i]], ";", fixed = TRUE)[[1L]], as.is = TRUE)
    partners <- pairs[protein_id == protein & (intermediate_id == peptide | mature_id == peptide)]
    excluded_ids <- c(peptide, partners$intermediate_id, partners$mature_id)
    excluded_sequences <- references[protein_id == protein & peptide_id %in% excluded_ids, unique(sequence)]

    controls <- reference_cells[.(protein, bio_rep, measured_fractions), nomatch = 0L]
    controls <- controls[!peptide_id %in% excluded_ids & !sequence %in% excluded_sequences,
      .(n_fractions = .N, log2_ratio = log2(sum(numerator_amount) / sum(denominator_amount))),
      by = .(sequence, peptide_id)]

    # Count distinct internal sequences once, even when several modified forms are present.
    controls <- controls[n_fractions == length(measured_fractions),
      .(log2_ratio = stats::median(log2_ratio)), by = sequence]

    relative$n_references[[i]] <- nrow(controls)
    relative$reference_sequences[[i]] <- paste(sort(controls$sequence), collapse = ";")
    if (nrow(controls) >= min_reference_sequences) {
      relative$reference_log2_ratio[[i]] <- stats::median(controls$log2_ratio)
    }
  }

  relative[, protein_relative_log2_ratio := peptide_log2_ratio - reference_log2_ratio]
  relative[, relative_status := data.table::fcase(
    n_joint_fractions == 0L, "no jointly positive fractions",
    n_references < min_reference_sequences, "insufficient internal reference sequences",
    default = "estimated"
  )]
  relative[]
}

cleavage_measured_amounts <- function(candidates, support, references, pairs, settings, design) {
  numerator <- settings$numerator
  denominator <- settings$denominator

  if (!isTRUE(settings$paired_replicates)) {
    return(data.table::data.table(
      protein_id = character(), peptide_id = character(), replicate = character(),
      n_joint_fractions = integer(), n_references = integer(), relative_status = character(),
      numerator_sum = numeric(), denominator_sum = numeric(), peptide_log2_ratio = numeric(),
      reference_log2_ratio = numeric(), protein_relative_log2_ratio = numeric(),
      numerator_n_positive = integer(), denominator_n_positive = integer(),
      numerator_total = numeric(), denominator_total = numeric()
    ))
  }

  amounts <- proteolytic_paired_amounts(
    candidates, support, references, pairs, numerator, denominator,
    min_reference_sequences = settings$min_reference_sequences, design = design
  )

  positive <- support[candidates, on = .(protein_id, peptide_id), nomatch = NULL][
    is.finite(intensity) & intensity > 0,
    .(n_positive = .N, total = sum(intensity)), by = .(protein_id, peptide_id, replicate, condition)]

  for (side in c("numerator", "denominator")) {
    group <- if (side == "numerator") numerator else denominator
    columns <- paste0(side, c("_n_positive", "_total"))
    amounts[positive[condition == group], on = .(protein_id, peptide_id, replicate),
      (columns) := list(i.n_positive, i.total)]
    # Zero detections within an actual biological lane is a count. An absent
    # channel never supplies an artificial quantitative zero or an effect.
    paired_reps <- unique(design[condition == group, replicate])
    amounts[is.na(get(columns[1L])) & replicate %in% paired_reps, (columns[1L]) := 0L]
  }
  amounts[]
}

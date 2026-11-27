semispecific_peptide_response <- function(support) {
  # An explicit zero stays zero for a peptide with a measurable response.
  # Only positive source measurements establish response or parent support.
  measured <- support[is.finite(intensity) & intensity >= 0,
    .(condition, sample, replicate, fraction = native_fraction, protein_id, peptide_id, intensity)]

  response <- measured[intensity > 0, .(response_factor = median(intensity)),
    by = .(protein_id, peptide_id)]

  measured[response, on = .(protein_id, peptide_id), relative_intensity := intensity / i.response_factor]

  return(list(measured = measured[], factors = response[]))
}

semispecific_parent_references <- function(inventory, measured, design, min_reference_sequences) {
  # Exclude both members of any one-residue ladder from the parent reference,
  # even when just one form is semi-specific. Exclude across chemical forms.
  references <- inventory[reference_eligible == TRUE & chemistry == "unmodified",
    .(protein_id, peptide_id, sequence, start, end)]

  semi <- unique(inventory[specificity %in% c("semi_Nterm", "semi_Cterm"),
    .(protein_id, sequence, specificity, start, end)])

  references[, exclusion := NA_character_]

  references[semi, on = .(protein_id, sequence), exclusion := "semi_specific_sequence"]

  for (shift in c(-1L, 1L)) {
    n_partner <- semi[specificity == "semi_Nterm", .(protein_id, start = start + shift, end)]

    c_partner <- semi[specificity == "semi_Cterm", .(protein_id, start, end = end + shift)]

    references[n_partner, on = .(protein_id, start, end), exclusion := "adjacent_N_start"]

    references[c_partner, on = .(protein_id, start, end), exclusion := "adjacent_C_end"]
  }

  positive <- measured[references[is.na(exclusion)], on = .(protein_id, peptide_id), nomatch = NULL][
    intensity > 0 & is.finite(relative_intensity)]

  # Several encodings of the same unmodified sequence count once in a cell.
  sequence_profiles <- positive[, .(
    sequence_signal = median(relative_intensity),
    source_sequence_intensity = median(intensity)
  ), by = .(protein_id, sample, fraction, sequence)]

  parent <- sequence_profiles[, .(
    n_reference_sequences = .N,
    intensity = median(sequence_signal),
    source_intensity = median(source_sequence_intensity)
  ), by = .(protein_id, sample, fraction)]

  parent[n_reference_sequences < min_reference_sequences, intensity := NA_real_]

  parent_cells <- data.table::CJ(protein_id = unique(inventory$protein_id), sample = unique(design$sample))

  parent_cells <- merge(
    parent_cells,
    design[, .(sample, condition, replicate, fraction = native_fraction)],
    by = "sample",
    allow.cartesian = TRUE
  )

  parent <- merge(parent_cells, parent, by = c("protein_id", "sample", "fraction"), all.x = TRUE)

  parent[is.na(n_reference_sequences), n_reference_sequences := 0L]

  parent[, identifiable := n_reference_sequences >= min_reference_sequences]

  return(list(peptides = references[], traces = parent[]))
}

semispecific_conventional_profiles <- function(nodes, inventory, measured, design) {
  # Only the frozen peak's own detected peptides can supply its lane profiles.
  members <- nodes[!is.na(subunits_detected) & nzchar(subunits_detected),
    .(peptide_id = unique(trimws(strsplit(subunits_detected, ";", fixed = TRUE)[[1L]]))),
    by = .(condition, node_id, protein_id)]

  members <- merge(
    members,
    inventory[, .(protein_id, peptide_id, sequence, globally_unique, source_shared)],
    by = c("protein_id", "peptide_id"),
    all.x = TRUE
  )

  members[, mapping_eligible := globally_unique %in% TRUE & source_shared %in% FALSE]

  observations <- measured[members[mapping_eligible == TRUE],
    on = .(condition, protein_id, peptide_id), nomatch = NULL, allow.cartesian = TRUE]

  # One response factor per source peptide across all conditions. Relative
  # signals describe migration shape. The unscaled observed median is retained.
  observations[, source_positive := intensity > 0]

  profiles <- observations[is.finite(relative_intensity), .(
    intensity = median(relative_intensity),
    source_intensity = median(intensity),
    n_observed_members = .N,
    n_positive_members = sum(source_positive)
  ), by = .(condition, node_id, sample, fraction)]

  cells <- merge(
    nodes[, .(condition, node_id)],
    design[, .(condition, sample, replicate, fraction = native_fraction)],
    by = "condition",
    allow.cartesian = TRUE
  )

  traces <- merge(cells, profiles, by = c("condition", "node_id", "sample", "fraction"), all.x = TRUE)

  traces[is.na(n_observed_members), `:=`(n_observed_members = 0L, n_positive_members = 0L)]

  observed <- traces[n_positive_members > 0L][nodes[, .(condition, node_id, left_pp, right_pp)],
    on = .(condition, node_id), nomatch = NULL][
    fraction >= left_pp & fraction <= right_pp,
    .(n_measured_lanes_in_peak = data.table::uniqueN(sample)), by = .(condition, node_id)]

  nodes[, n_measured_lanes_in_peak := 0L]

  nodes[observed, on = .(condition, node_id), n_measured_lanes_in_peak := i.n_measured_lanes_in_peak]

  return(list(nodes = nodes[], traces = traces[], members = members[]))
}

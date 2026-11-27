proteolytic_fasta_inventory <- function(peptides, fasta) {

  headers <- sub("[[:space:]].*$", "", names(fasta))

  gene_header <- grepl("(^| )GN=[^ ]+", names(fasta))

  gene_name <- rep(NA_character_, length(fasta))

  gene_name[gene_header] <- sub("^.* GN=([^ ]+).*$", "\\1", names(fasta)[gene_header])

  proteins <- unique(data.table::data.table(
    protein_id = sub("^[^|]+\\|([^|]+)\\|.*$", "\\1", headers),
    precursor = as.character(fasta),
    gene_name = gene_name
  ), by = c("protein_id", "precursor"))

  sequences <- unique(peptides[!is.na(sequence) & grepl("^[A-Z]+$", sequence), sequence])

  # A separator prevents a match across precursor boundaries. matchPDict finds
  # overlapping hits too, including repeated placements within one precursor.
  offsets <- cumsum(c(0, nchar(proteins$precursor) + 1))

  matches <- Biostrings::matchPDict(
    Biostrings::AAStringSet(sequences),
    Biostrings::AAString(paste(proteins$precursor, collapse = "-"))
  )

  starts <- as.integer(unlist(Biostrings::startIndex(matches), use.names = FALSE))

  records <- findInterval(starts - 1L, offsets)

  placements <- data.table::data.table(
    sequence = rep(sequences, S4Vectors::elementNROWS(matches)),
    protein_id = proteins$protein_id[records],
    record = records,
    start = as.integer(starts - offsets[records])
  )

  placements[, end := start + nchar(sequence) - 1L]

  placements[, fasta_accessions := data.table::uniqueN(protein_id), by = sequence]

  placements[, positions_in_accession := .N, by = .(protein_id, sequence)]

  # Multiple placements are kept in the counts. Only unique coordinates
  # contribute residues, cleavage pairs or reference profiles.
  placements <- placements[, .SD[1L], by = .(protein_id, sequence)]

  placements[positions_in_accession != 1L, c("start", "end") := NA_integer_]

  mapped <- merge(peptides, placements, by = c("protein_id", "sequence"), all.x = TRUE)

  mapped[is.na(positions_in_accession), positions_in_accession := 0L]

  precursor <- proteins$precursor[mapped$record]

  residue <- function(position) {
    value <- substr(precursor, position, position)
    value[is.na(position) | position < 1L | position > nchar(precursor)] <- NA_character_
    value
  }

  mapped[, gene_name := proteins$gene_name[record]]

  mapped[, precursor_length := nchar(precursor)]

  mapped[, c("p2", "p1", "p1_prime", "p2_prime") := list(
    residue(start - 2L), residue(start - 1L), residue(start), residue(start + 1L)
  )]

  mapped[, globally_unique := positions_in_accession == 1L & fasta_accessions == 1L]

  mapped[, reference_eligible := globally_unique & !source_shared &
    specificity == "specific" & start > 1L & end < precursor_length]

  mapped[, record := NULL]

  mapped[]
}

proteolytic_source_support <- function(input, annotation) {
  physical_column <- if ("raw_fraction_number" %in% names(annotation)) {
    "raw_fraction_number"
  } else {
    "fraction_number"
  }

  lanes <- unique(annotation[, .(
    filename, sample, condition, replicate,
    fraction = as.integer(as.character(fraction_number)),
    native_fraction = as.integer(as.character(get(physical_column)))
  )])

  if (anyDuplicated(lanes$filename)) {
    stop("Each source filename must map to one native lane and fraction.")
  }

  # Match the native importer's aggregation, but keep only rows that actually
  # occurred in the source. No spline values or zero-filled cells enter support.
  support <- input[, .(intensity = mean(Intensity)), by = .(filename, protein_id, peptide_id)]

  support <- merge(support, lanes, by = "filename", all.x = TRUE, sort = FALSE)

  if (anyNA(support$fraction) || anyNA(support$native_fraction) ||
      anyNA(support$replicate) || anyNA(support$condition)) {
    stop("A proteolytic source observation has no native sample, replicate or fraction mapping.")
  }

  support[, filename := NULL]

  support[]
}

proteolytic_lane_support <- function(support, candidate_ids, params) {
  positive <- support[candidate_ids, on = .(protein_id, peptide_id), nomatch = NULL][
    is.finite(intensity) & intensity > 0
  ]

  keys <- c("protein_id", "peptide_id", "sample", "condition", "replicate")

  if (!nrow(positive)) {
    lanes <- positive[, ..keys]
    lanes[, c("n_positive", "longest_stretch", "support_eligible_lane") :=
      list(integer(), integer(), logical())]
    return(lanes)
  }

  # Native slices on either side of an exclusion are never adjacent.
  # Keep the processed coordinate for exports and calibrated-axis joins.
  data.table::setorderv(positive, c(keys, "native_fraction"))

  positive[, stretch := cumsum(c(TRUE, diff(native_fraction) != 1L)), by = keys]

  stretches <- positive[, .(first = min(native_fraction), last = max(native_fraction), n = .N),
    by = c(keys, "stretch")
  ]

  lanes <- stretches[, .(n_positive = sum(n), longest_stretch = max(n)), by = keys]

  qualifying <- stretches[n >= params$min_consecutive_fractions &
    n >= params$min_overlap_fractions]

  # A window start is shared only when every fraction of that window belongs
  # to an uninterrupted positive stretch in each supporting replicate.
  if (!nrow(qualifying)) {
    lanes[, support_eligible_lane := FALSE]
    return(lanes[])
  }

  windows <- qualifying[, .(
    window_start = seq.int(first, last - params$min_overlap_fractions + 1L)
  ), by = c(keys, "stretch")]

  windows[, n_replicates := data.table::uniqueN(replicate),
    by = .(protein_id, peptide_id, condition, window_start)
  ]

  qualified_lanes <- unique(windows[n_replicates >= params$min_replicates, ..keys])

  lanes[, support_eligible_lane := FALSE]

  lanes[qualified_lanes, on = keys, support_eligible_lane := TRUE]

  lanes[]
}

# Only explicitly interpretable source encodings can establish comparable chemistry.
# A prefix such as Acetyl_ or n_ describes the intact, unmodified residue string.
# Unknown or internally modified formats remain observable without a pair bonus.
proteolytic_chemistry <- function(sequence, modified_sequence) {
  encoding <- trimws(as.character(modified_sequence))

  chemistry <- rep(NA_character_, length(sequence))

  same <- !is.na(encoding) & !is.na(sequence) & encoding == sequence

  chemistry[same] <- "unmodified"

  prefix <- !same & !is.na(encoding) & !is.na(sequence) & endsWith(encoding, paste0("_", sequence))

  tag <- substr(encoding[prefix], 1L, nchar(encoding[prefix]) - nchar(sequence[prefix]) - 1L)

  chemistry[prefix] <- ifelse(tolower(tag) %in% c("n", "unmodified", "none"),
    "unmodified", paste0("nterm:", tag))

  chemistry
}

# Reconstruct the peptide's biochemical cleavage bond in its assigned precursor.
# The N-oriented site's P1 is before the peptide. The C-oriented P1 ends it.
cleavage_bond_context <- function(inventory, fasta) {
  headers <- sub("[[:space:]].*$", "", names(fasta))
  accessions <- sub("^[^|]+\\|([^|]+)\\|.*$", "\\1", headers)
  # A FASTA can contain distinct records carrying the same accession. Resolve
  # a position only on the precursor that actually contains this peptide.
  sequences <- as.character(fasta)
  precursor <- sequences[match(inventory$protein_id, accessions)]
  known <- which(!is.na(inventory$start) & !is.na(inventory$end))
  mismatched <- known[is.na(precursor[known]) |
    substr(precursor[known], inventory$start[known], inventory$end[known]) != inventory$sequence[known]]
  for (row in mismatched) {
    candidates <- unique(sequences[accessions == inventory$protein_id[row]])
    matched <- candidates[substr(candidates, inventory$start[row], inventory$end[row]) == inventory$sequence[row]]
    precursor[row] <- if (length(matched) == 1L) matched else NA_character_
  }
  if (anyNA(precursor[known])) stop("One or more mapped peptides do not match the supplied search FASTA.")

  residue <- function(position) {
    value <- substr(precursor, position, position)
    value[is.na(position) | position < 1L | position > nchar(precursor)] <- NA_character_
    value
  }

  p1_position <- data.table::fcase(
    inventory$specificity == "semi_Nterm", inventory$start - 1L,
    inventory$specificity == "semi_Cterm", inventory$end,
    default = NA_integer_
  )

  inventory[, `:=`(
    n_bond_p2 = residue(start - 2L), n_bond_p1 = residue(start - 1L),
    n_bond_p1_prime = residue(start), n_bond_p2_prime = residue(start + 1L),
    c_bond_p2 = residue(end - 1L), c_bond_p1 = residue(end),
    c_bond_p1_prime = residue(end + 1L), c_bond_p2_prime = residue(end + 2L),
    bond_p1_position = p1_position,
    bond_p2 = residue(p1_position - 1L), bond_p1 = residue(p1_position),
    bond_p1_prime = residue(p1_position + 1L), bond_p2_prime = residue(p1_position + 2L)
  )]

  inventory[]
}

# Positive measurements establish membership. Per-terminus trimming retains the
# opposite end and the remaining amino-acid sequence exactly.
# Digestion itself creates starts after Arg. Only admit an unpaired tryptic
# peptide for review when a configured Arg motif matches that particular bond.
cleavage_arg_singletons <- function(inventory, lanes, patterns) {
  supported <- unique(lanes[support_eligible_lane == TRUE, .(protein_id, peptide_id)])
  forms <- inventory[supported, on = .(protein_id, peptide_id), nomatch = NULL][
    digest_compatible_arg == TRUE & globally_unique == TRUE & source_shared == FALSE]

  arg_rules <- Filter(function(rule) "R" %in% toupper(unlist(rule$p1, use.names = FALSE)), patterns)
  if (!nrow(forms) || !length(arg_rules)) return(forms[0L, .(protein_id, peptide_id)])

  forms[, `:=`(feature_key = cleavage_keys(protein_id, peptide_id), orientation = "N", site_position = start,
    bond_p2 = n_bond_p2, bond_p1 = n_bond_p1, bond_p1_prime = n_bond_p1_prime, bond_p2_prime = n_bond_p2_prime)]
  hits <- cleavage_pattern_hits(forms, arg_rules)

  forms[feature_key %in% hits$feature_key, .(protein_id, peptide_id)]
}

cleavage_adjacent_pairs <- function(inventory, lanes) {
  evidence <- lanes[, .(observed = any(n_positive > 0L), supported = any(support_eligible_lane)),
    by = .(protein_id, peptide_id)]

  forms <- inventory[positions_in_accession == 1L & !is.na(start) & !is.na(end)][
    evidence[observed == TRUE], on = .(protein_id, peptide_id), nomatch = NULL]

  by_side <- function(side) {
    side_label <- if (side == "N") "semi_Nterm" else "semi_Cterm"

    forms_side <- forms[specificity %in% c("specific", side_label)]

    longer <- forms_side[, .(
      protein_id, intermediate_id = peptide_id, intermediate_sequence = sequence,
      intermediate_specificity = specificity, intermediate_start = start, intermediate_end = end,
      intermediate_chemistry = chemistry, intermediate_support_eligible = supported,
      intermediate_unique = globally_unique & !source_shared
    )]

    longer[, `:=`(
      mature_start = intermediate_start + as.integer(side == "N"),
      mature_end = intermediate_end - as.integer(side == "C")
    )]

    shorter <- forms_side[, .(
      protein_id, mature_id = peptide_id, mature_sequence = sequence, mature_specificity = specificity,
      mature_start = start, mature_end = end, mature_chemistry = chemistry,
      mature_support_eligible = supported, mature_unique = globally_unique & !source_shared
    )]

    pairs <- merge(longer, shorter, by = c("protein_id", "mature_start", "mature_end"),
      allow.cartesian = TRUE)[intermediate_specificity == side_label | mature_specificity == side_label]

    pairs <- if (side == "N") {
      pairs[substring(intermediate_sequence, 2L) == mature_sequence]
    } else {
      pairs[substr(intermediate_sequence, 1L, nchar(intermediate_sequence) - 1L) == mature_sequence]
    }

    pairs[, orientation := side]
    pairs[]
  }

  pairs <- data.table::rbindlist(lapply(c("N", "C"), by_side))

  pairs[, chemistry_status := data.table::fcase(
    is.na(intermediate_chemistry) | is.na(mature_chemistry), "unknown",
    intermediate_chemistry == mature_chemistry, "compatible",
    default = "different"
  )]

  pairs[, pair_supported := intermediate_unique & mature_unique & intermediate_support_eligible &
    mature_support_eligible & chemistry_status == "compatible"]

  pairs[, pair_id := paste(orientation, protein_id, intermediate_id, mature_id, sep = "|")]

  pairs[]
}

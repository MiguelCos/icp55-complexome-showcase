cleavage_feature_keys <- function(table, index) {
  keys <- unique(index[, .(protein_id, peptide_id, feature_key)])

  merge(table, keys, by = c("protein_id", "peptide_id"), allow.cartesian = TRUE, sort = FALSE)
}

cleavage_keys <- function(proteins, peptides) {
  # This JSON array has the same bytes as the browser's JSON.stringify() key.
  quote_json <- function(x) {
    distinct <- unique(x)

    strings <- vapply(distinct, function(value) {
      as.character(jsonlite::toJSON(value, auto_unbox = TRUE))
    }, character(1), USE.NAMES = FALSE)

    strings[match(x, distinct)]
  }

  paste0("[", quote_json(proteins), ",", quote_json(peptides), "]")
}

cleavage_pattern_hits <- function(inventory, patterns) {
  hits <- vector("list", length(patterns))

  for (i in seq_along(patterns)) {
    rule <- patterns[[i]]

    label <- rule$name
    if (is.null(label) && length(names(patterns))) label <- names(patterns)[i]

    if (length(label) != 1L || is.na(label) || !nzchar(label)) stop("Each cleavage pattern needs a name.")

    orientation <- toupper(rule$orientation)
    if (!length(orientation)) orientation <- c("N", "C")

    valid <- inventory$orientation %in% orientation
    if (length(rule$position_min)) valid <- valid & inventory$site_position >= rule$position_min
    if (length(rule$position_max)) valid <- valid & inventory$site_position <= rule$position_max

    for (field in c("p2", "p1", "p1_prime", "p2_prime")) {
      residues <- toupper(unlist(rule[[field]], use.names = FALSE))

      if (length(residues)) valid <- valid & inventory[[paste0("bond_", field)]] %in% residues
    }

    hits[[i]] <- inventory[which(valid), .(feature_key, motif_name = label)]
  }

  empty <- data.table::data.table(feature_key = character(), motif_name = character())

  data.table::rbindlist(c(list(empty), hits))[, .(motif_names = paste(unique(motif_name), collapse = "; ")), by = feature_key]
}

cleavage_adjacent_rows <- function(pairs, inventory) {
  match_end <- function(side, id, output) {
    keys <- inventory[, .(protein_id, peptide_id, mapped_orientation = orientation, specificity, feature_key)]

    data.table::setnames(keys, c("peptide_id","feature_key"), c(id, output))

    out <- merge(side, keys, by = c("protein_id", id), allow.cartesian = TRUE, sort = FALSE)

    out <- out[specificity != "specific" | orientation == mapped_orientation]

    out[, c("mapped_orientation", "specificity") := NULL]

    out
  }

  make_side <- function(role, other) {
    side <- data.table::copy(pairs)

    side[, `:=`(pair_role = role, peptide_id = get(paste0(role, "_id")),
      partner_peptide_id = get(paste0(other, "_id")))]

    side <- match_end(side, "peptide_id", "feature_key")

    side <- match_end(side, "partner_peptide_id", "partner_feature_key")

    side[!is.na(partner_feature_key)]
  }

  data.table::rbindlist(list(make_side("intermediate", "mature"), make_side("mature", "intermediate")))
}

cleavage_baseline_comparison <- function(edges, qualified, baseline) {
  edges[, `:=`(baseline_scored = NA, baseline_grouped = NA, baseline_score = NA_real_,
    baseline_pair_id = NA_character_, baseline_group_ids = NA_character_, baseline_status = "incomplete",
    baseline_apex_tolerance = if (length(baseline$apex_tolerance)) as.integer(baseline$apex_tolerance) else NA_integer_,
    baseline_reason = "Complete conventional scores and eligible peaks unavailable", exclusive = FALSE)]

  if (is.null(baseline$scores) || !nrow(edges)) return(edges[])

  # Match the exact partner peak for a site/conventional edge. For a site/site
  # edge compare the two independently registered, qualified conventional parent peaks.
  tolerance <- baseline$apex_tolerance

  if (length(tolerance) != 1L || !is.finite(tolerance) || tolerance < 0L || tolerance %% 1L != 0L) {
    stop("A complete baseline comparison requires the scored network's physical apex tolerance.")
  }

  expanded <- qualified[, .(site_apex = apex + seq.int(-tolerance, tolerance)),
    by = .(condition, site_protein = protein_id, native_node = node_id)]

  queries <- edges[, .(row = .I, condition, site_protein = protein_id_a, site_apex = apex_a,
    partner_protein = protein_id_b, partner_apex = apex_b, partner_node = node_id_b, endpoint_class)]

  parent <- merge(queries, expanded, by = c("condition", "site_protein", "site_apex"), allow.cartesian = TRUE)

  other <- expanded[, .(condition, partner_apex = site_apex, partner_protein = site_protein, other_node = native_node)]

  site_site <- merge(parent[endpoint_class == "site_site"], other,
    by = c("condition", "partner_protein", "partner_apex"), allow.cartesian = TRUE)

  ordinary <- parent[endpoint_class == "site_conventional", .(row, condition, native_node, other_node = partner_node)]

  matches <- data.table::rbindlist(list(ordinary, site_site[, .(row, condition, native_node, other_node)]))

  matches[, `:=`(first = pmin(native_node, other_node), second = pmax(native_node, other_node))]

  matches[baseline$scores, on = c("condition", "first", "second"),
    `:=`(score = i.interaction_score, pair_id = i.pair_id)]

  if (!is.null(baseline$groups)) {
    matches[baseline$groups, on = c("condition", "pair_id"), groups := i.groups]
  } else {
    matches[, groups := NA_character_]
  }

  complete <- edges$condition %in% baseline$complete

  edges[complete, `:=`(baseline_scored = FALSE, baseline_status = "no_counterpart",
    baseline_reason = "No eligible nearby conventional parent peak")]

  edges[intersect(which(complete), unique(matches$row)), baseline_reason := "Eligible parent peak present; original pair unscored"]

  if (!is.null(baseline$groups)) edges[complete, baseline_grouped := FALSE]

  hits <- matches[is.finite(score)]

  data.table::setorder(hits, row, -score, pair_id)

  best <- hits[, .(score = score[1L], id = pair_id[1L],
    groups = paste(unique(groups[!is.na(groups) & nzchar(groups)]), collapse = "; ")), by = row]

  if (nrow(best)) {
    edges[best$row, `:=`(baseline_scored = TRUE, baseline_score = best$score, baseline_pair_id = best$id,
      baseline_status = "scored", baseline_reason = "Original full-score pair found",
      baseline_group_ids = best$groups)]

    if (!is.null(baseline$groups)) edges[best$row, baseline_grouped := nzchar(best$groups)]
  }

  edges[]
}
cleavage_native_da <- function(tests, index, contrast) {
  if (is.null(tests)) {
    return(data.table::data.table(feature_key = character(), evidence_type = character(),
      adjusted_p_value = numeric(), test_status = character(), native_priority_eligible = logical()))
  }

  tests <- tests[entity_level == "peptide"]

  optional <- list(contrast_numerator = NA_character_, contrast_denominator = NA_character_,
    test_status = NA_character_, included_in_test = NA, n_imputed_fraction_values = NA_integer_,
    adjusted_p_value = NA_real_)

  for (field in setdiff(names(optional), names(tests))) {
    data.table::set(tests, j = field, value = rep(optional[[field]], nrow(tests)))
  }

  tests[, `:=`(peptide_id = entity_id, evidence_type = "native_peptide_test",
    native_family = paste(method, entity_level, contrast, sep = " | "), in_selected_contrast = FALSE)]

  selected <- as.character(contrast)

  if (length(selected) == 2L && !anyNA(selected)) {
    target <- paste(selected[2L], "vs", selected[1L], sep = ".")

    tests[, in_selected_contrast := contrast %in% target]

    explicit <- !is.na(tests$contrast_numerator) & nzchar(tests$contrast_numerator) &
      !is.na(tests$contrast_denominator) & nzchar(tests$contrast_denominator)

    tests[explicit, in_selected_contrast := contrast_numerator == selected[2L] & contrast_denominator == selected[1L]]
  }

  tests[, native_priority_eligible := in_selected_contrast & grepl("^ok($|_)", test_status) &
    (included_in_test %in% TRUE | (method == "ccprofiler" & is.na(included_in_test))) & is.finite(adjusted_p_value)]

  tests[, native_imputation_status := data.table::fcase(is.na(n_imputed_fraction_values), "not recorded for this test",
    n_imputed_fraction_values > 0, "includes imputed fractions", default = "zero imputed fractions reported")]

  cleavage_feature_keys(tests, index)
}


cleavage_network_tables <- function(edges, lanes, original, baseline, index, peaks) {
  edges <- cleavage_baseline_comparison(edges, original, baseline)

  # Orient each site/site edge both ways. Its matched parent and background are
  # conditional on the query site. Keep all scores, including untested candidates.
  orient <- function(side) {
    other <- if (side == "a") "b" else "a"

    query_edges <- if (side == "a") edges else edges[endpoint_class == "site_site"]

    query_lanes <- if (side == "a") lanes else lanes[endpoint_class == "site_site"]

    selected <- query_edges[, .(
      condition, node_id = get(paste0("node_id_", side)), partner_node_id = get(paste0("node_id_", other)),
      protein_id = get(paste0("protein_id_", side)), partner_protein_id = get(paste0("protein_id_", other)),
      apex = get(paste0("apex_", side)), left = get(paste0("left_", side)), right = get(paste0("right_", side)),
      partner_apex = get(paste0("apex_", other)), partner_left = get(paste0("left_", other)),
      partner_right = get(paste0("right_", other)), endpoint_class, status, score, median_local_r,
      n_evaluable_lanes, n_near_apex_lanes, median_joint_fractions,
      site_matched_score = get(paste0("site_matched_score_", side)),
      parent_score = get(paste0("parent_score_", side)), parent_delta = get(paste0("parent_delta_", side)),
      n_parent_lanes = get(paste0("n_parent_lanes_", side)),
      background_n = get(if (side == "a") "background_n" else "background_n_b"),
      background_status = get(if (side == "a") "background_status" else "background_status_b"),
      background_tail_fraction = get(if (side == "a") "background_tail_fraction" else "background_tail_fraction_b"),
      baseline_status, baseline_reason, baseline_apex_tolerance, baseline_scored, baseline_grouped, baseline_score,
      baseline_pair_id, baseline_group_ids
    )]

    evidence <- query_lanes[, .(condition, node_id = get(paste0("node_id_", side)),
      partner_node_id = get(paste0("node_id_", other)), replicate, n_joint, local_r, score,
      apex_distance, nearby_apices, n_parent_joint = get(paste0("n_parent_joint_", side)),
      parent_score = get(paste0("parent_score_", side)),
      site_matched_score = get(paste0("site_matched_score_", side)),
      parent_delta = get(paste0("parent_delta_", side)))]

    positive <- evidence[, .(n_positive_parent_lanes = sum(parent_delta > 0, na.rm = TRUE)),
      by = .(condition, node_id, partner_node_id)]

    selected[positive, on = c("condition", "node_id", "partner_node_id"), n_positive_parent_lanes := i.n_positive_parent_lanes]

    selected[, prioritized := status == "evaluable" & is.finite(score) & score >= 0.85 &
      is.finite(parent_delta) & parent_delta > 0.20 & data.table::fcoalesce(n_positive_parent_lanes >= 3L, FALSE) &
      background_status == "matched" & is.finite(background_tail_fraction)]

    selected[, exclusive := prioritized & baseline_status == "no_counterpart"]

    selected[peaks, on = c("condition", "node_id"), `:=`(feature_key = i.feature_key, peptide_id = i.peptide_id,
      peak_id = i.peak_id, gene_name = i.gene_name)]

    selected[peaks, on = .(condition, partner_node_id = node_id),
      `:=`(partner_feature_key = i.feature_key, partner_peptide_id = i.peptide_id, partner_peak_id = i.peak_id,
        partner_gene_name = i.gene_name)]

    selected[original, on = .(condition, partner_node_id = node_id), partner_gene_name := i.gene_name]

    selected <- selected[!is.na(feature_key)]

    evidence[peaks, on = c("condition", "node_id"), feature_key := i.feature_key]

    list(scores = selected, lanes = evidence[!is.na(feature_key)])
  }

  forward <- orient("a")

  reverse <- orient("b")

  list(network = data.table::rbindlist(list(forward$scores, reverse$scores)),
    network_lanes = data.table::rbindlist(list(forward$lanes, reverse$lanes)))
}

cleavage_feature_priority <- function(index, conditions, amounts, native, network, pairs, priority) {
  ratio_min <- if (is.null(priority$min_abs_log2)) 1 else priority$min_abs_log2
  concordant_min <- if (is.null(priority$min_concordant_pairs)) 3L else priority$min_concordant_pairs

  amount_summary <- amounts[is.finite(peptide_log2_ratio), .(
    n_paired_amounts = .N, median_paired_log2_ratio = stats::median(peptide_log2_ratio),
    n_concordant_pairs = sum(sign(peptide_log2_ratio) == sign(stats::median(peptide_log2_ratio)) & peptide_log2_ratio != 0)
  ), by = feature_key]

  condition_summary <- conditions[, .(
    conditions_observed = paste(condition[n_detected > 0L], collapse = "; "),
    conditions_reproducible = paste(condition[reproducibly_measured], collapse = "; "),
    conditions_with_peak = paste(condition[n_peaks > 0L], collapse = "; "),
    n_measured_lanes = sum(n_detected), n_supported_lanes = sum(n_supported), n_supported_conditions = sum(reproducibly_measured),
    n_peak_conditions = sum(n_peaks > 0L),
    one_condition = .N >= 2L && sum(reproducibly_measured) == 1L && sum(n_detected > 0L) == 1L
  ), by = feature_key]

  test_summary <- native[, .(n_native_da = .N, n_native_da_tested = sum(native_priority_eligible),
    native_da_adjusted_p = if (any(native_priority_eligible)) min(adjusted_p_value[native_priority_eligible]) else NA_real_),
    by = feature_key]

  network_summary <- network[, .(n_nearby_candidates = .N, n_evaluable = sum(status == "evaluable"),
    n_prioritized = sum(prioritized), n_exclusive = sum(exclusive)), by = feature_key]

  for (table in list(condition_summary, amount_summary, test_summary, network_summary)) {
    index <- merge(index, table, by = "feature_key", all.x = TRUE, sort = FALSE)
  }

  counts <- c("n_paired_amounts", "n_concordant_pairs", "n_native_da", "n_native_da_tested", "n_nearby_candidates", "n_evaluable",
    "n_prioritized", "n_exclusive", "n_measured_lanes", "n_supported_conditions", "n_peak_conditions")

  for (field in counts) data.table::set(index, which(is.na(index[[field]])), field, 0L)

  index[, `:=`(
    motif_supported = !is.na(motif_names) & nzchar(motif_names) & n_supported_conditions > 0L,
    measured_change = is.finite(median_paired_log2_ratio) & abs(median_paired_log2_ratio) >= ratio_min &
      n_concordant_pairs >= concordant_min,
    native_da_significant = is.finite(native_da_adjusted_p) & native_da_adjusted_p <= 0.05
  )]

  reasons <- c(motif_supported = "supported pattern", pair_supported = "supported adjacent pair",
    one_condition = "reproducible in one condition only", measured_change = "concordant measured abundance change",
    native_da_significant = "native peptide differential test", network_priority = "prioritized co-migration")

  index[, network_priority := n_prioritized > 0L]

  index[, priority_reasons := ""]

  for (field in names(reasons)) {
    index[which(index[[field]] %in% TRUE), priority_reasons :=
      paste0(data.table::fifelse(nzchar(priority_reasons), paste0(priority_reasons, "; "), ""), reasons[[field]])]
  }

  index[, prioritized := nzchar(priority_reasons) & !digest_compatible & !context_only]

  index[, priority_rank := data.table::fcase(
    digest_compatible, 10L, context_only, 9L, motif_supported, 1L, pair_supported, 2L,
    one_condition, 3L, measured_change, 4L, native_da_significant, 5L, network_priority, 6L,
    n_peak_conditions > 0, 7L, n_supported_conditions > 0, 8L, default = 9L
  )]

  tier_names <- c(unname(reasons), "reproducible migration peak", "reproducible measurement",
    "observed or adjacent context", "digest-compatible singleton")

  index[, priority_tier := tier_names[priority_rank]]

  # Connected adjacent annotations keep an unsupported intermediate beside its
  # mature form and retain all alternative partner IDs in the separate pair table.
  index[, family_id := feature_key]

  if (nrow(pairs)) {
    links <- unique(pairs[, .(from = feature_key, to = partner_feature_key)])

    graph <- igraph::graph_from_data_frame(links, directed = FALSE)

    components <- igraph::components(graph)$membership

    families <- data.table::data.table(feature_key = names(components), component = unname(components))

    families[, family_id := min(feature_key), by = component]

    index[families, on = "feature_key", family_id := i.family_id]
  }

  index[, prioritized_context := !prioritized & any(prioritized), by = family_id]

  index[, family_rank := min(priority_rank), by = family_id]

  # Intermediate is one residue longer than mature for both terminal orientations.
  index[, `:=`(family_peak_conditions = max(n_peak_conditions), family_supported_conditions = max(n_supported_conditions),
    family_supported_lanes = max(n_supported_lanes), family_measured_fractions = max(n_measured_fractions)), by = family_id]

  data.table::setorder(index, family_rank, -family_peak_conditions, -family_supported_conditions, -family_supported_lanes,
    -family_measured_fractions, gene_name, protein_id, family_id, start, -end, peptide_id)

  index[, family_order := seq_len(.N), by = family_id]

  index[]
}
assemble_cleavage_evidence <- function(inventory, observed_pairs, axis, measured, lane_support, peak_nodes,
                                       comparisons, peak_areas, amount_table, native_tests, native_membership,
                                       original, scored_edges, edge_lanes, baseline, patterns, contrast, priority) {
  if (anyDuplicated(inventory, by = c("protein_id", "peptide_id"))) stop("Multiple inventory rows for one peptide/protein.")

  inventory <- inventory[globally_unique %in% TRUE & !source_shared & positions_in_accession == 1L &
    !is.na(start) & !is.na(end)]

  inventory[, `:=`(feature_key = cleavage_keys(protein_id, peptide_id),
    orientation = data.table::fifelse(specificity == "semi_Cterm", "C", "N"),
    site_position = data.table::fifelse(specificity == "semi_Cterm", end, start))]

  inventory[, molecular_key := feature_key]

  roles <- data.table::rbindlist(lapply(c("intermediate_id", "mature_id"), function(field) {
    unique(observed_pairs[, .(protein_id, peptide_id = get(field), orientation)])
  }))

  specific <- inventory[specificity == "specific"]

  specific_roles <- unique(roles[specific[, .(protein_id, peptide_id)], on = c("protein_id", "peptide_id"),
    nomatch = NULL, .(protein_id, peptide_id, orientation)])

  c_specific <- specific[specific_roles[orientation == "C", .(protein_id, peptide_id)],
    on = c("protein_id", "peptide_id"), nomatch = NULL]

  c_specific[, `:=`(orientation = "C", site_position = end)]

  dual <- c_specific[specific_roles[orientation == "N", .(protein_id, peptide_id)],
    on = c("protein_id", "peptide_id"), nomatch = NULL, molecular_key]

  # Molecular trace and shortlist identity are shared, while both distinct
  # cleavage boundaries retain their own FASTA flanks, pair roles and rankings.
  c_specific[molecular_key %in% dual, feature_key := sub("]$", ',"C"]', molecular_key)]

  inventory <- data.table::rbindlist(list(
    inventory[!molecular_key %in% setdiff(c_specific$molecular_key, dual)], c_specific))

  pairs <- cleavage_adjacent_rows(observed_pairs, inventory)

  for (side in c("N", "C")) {
    selected <- which(inventory$specificity == "specific" & inventory$orientation == side)

    for (field in c("bond_p2", "bond_p1", "bond_p1_prime", "bond_p2_prime")) {
      source_field <- paste0(tolower(side), "_", field)

      if (length(selected)) {
        if (!source_field %in% names(inventory)) stop("Fully tryptic partner requires ", source_field, " from FASTA.")
        data.table::set(inventory, selected, field, inventory[[source_field]][selected])
      }
    }
  }

  motif <- cleavage_pattern_hits(inventory, patterns)

  inventory[motif, on = "feature_key", motif_names := i.motif_names]

  if (!"include_arg_singleton" %in% names(inventory)) stop("Missing reproducible Arg-singleton eligibility.")

  inventory[, digest_compatible := include_arg_singleton %in% TRUE & orientation == "N" &
    !is.na(motif_names) & nzchar(motif_names) & !feature_key %in% pairs$feature_key]

  index <- inventory[specificity %in% c("semi_Nterm", "semi_Cterm") |
    feature_key %in% pairs$feature_key | digest_compatible]

  pairs <- pairs[feature_key %in% index$feature_key & partner_feature_key %in% index$feature_key]

  data.table::setorder(pairs, feature_key, -pair_supported, pair_id)

  pair_index <- pairs[, .(pair_id = pair_id[1L], pair_role = pair_role[1L], pair_count = .N,
    pair_supported = any(pair_supported %in% TRUE)), by = feature_key]

  index <- merge(index, pair_index, by = "feature_key", all.x = TRUE, sort = FALSE)

  index[is.na(pair_count), `:=`(pair_count = 0L, pair_supported = FALSE)]

  index[, context_only := specificity == "specific" & !pair_supported & !digest_compatible]

  axis[, `:=`(fraction = native_fraction, profile_column = paste(sample, fraction_number, sep = "|"))]

  if (anyDuplicated(axis, by = c("sample", "fraction"))) stop("Ambiguous physical fraction on the cleavage axis.")

  profiles <- cleavage_feature_keys(measured, index)[is.finite(intensity), .(
    feature_key, protein_id, peptide_id, sample, condition, replicate,
    fraction = native_fraction, intensity
  )]

  rm(measured)

  profiles[axis, on = c("sample", "fraction"), `:=`(profile_column = i.profile_column, calibrated_mw = i.calibrated_mw)]

  if (anyDuplicated(profiles, by = c("feature_key", "sample", "fraction"))) stop("Duplicate measured peptide fractions.")

  measured_counts <- profiles[intensity > 0, .(n_measured_fractions = .N), by = feature_key]

  index[, n_measured_fractions := 0L]

  index[measured_counts, on = "feature_key", n_measured_fractions := i.n_measured_fractions]

  lanes <- cleavage_feature_keys(lane_support, index)

  positive <- profiles[intensity > 0, .(feature_key, condition, sample, fraction)]

  data.table::setorder(positive, feature_key, sample, fraction)

  positive[, adjacent := c(FALSE, diff(fraction) == 1L) | c(diff(fraction) == 1L, FALSE),
    by = .(feature_key, sample)]

  shared <- positive[adjacent == TRUE, .(overlap_lanes = data.table::uniqueN(sample)),
    by = .(feature_key, condition, fraction)][, .(max_overlap = max(overlap_lanes)), by = .(feature_key, condition)]

  design <- unique(axis[, .(condition, sample)])

  conditions <- data.table::CJ(feature_key = index$feature_key, condition = sort(unique(axis$condition)))

  conditions[design[, .(n_lanes = .N), by = condition], on = "condition", n_lanes := i.n_lanes]

  detection <- lanes[, .(n_detected = sum(n_positive > 0L), n_supported = sum(support_eligible_lane %in% TRUE)),
    by = .(feature_key, condition)]

  conditions[detection, on = c("feature_key", "condition"), `:=`(n_detected = i.n_detected, n_supported = i.n_supported)]

  conditions[shared, on = c("feature_key", "condition"), max_overlap := i.max_overlap]

  peaks <- cleavage_feature_keys(peak_nodes, index)

  peaks[index, on = "feature_key", gene_name := i.gene_name]

  if (nrow(comparisons)) {
    shared_columns <- setdiff(intersect(names(peaks), names(comparisons)), c("node_id", "protein_id", "peptide_id"))

    comparison_fields <- setdiff(names(comparisons), shared_columns)

    peaks <- merge(peaks, comparisons[, ..comparison_fields], by = c("node_id", "protein_id", "peptide_id"), all.x = TRUE)
  }

  peak_counts <- peaks[, .(n_peaks = .N), by = .(feature_key, condition)]

  conditions[peak_counts, on = c("feature_key", "condition"), n_peaks := i.n_peaks]

  for (field in c("n_peaks", "max_overlap", "n_supported", "n_detected")) {
    data.table::set(conditions, which(is.na(conditions[[field]])), field, 0L)
  }

  conditions[, reproducibly_measured := n_supported >= 2L & max_overlap >= 2L]

  conditions[, measurement_status := data.table::fcase(n_peaks > 0, "reproducible migration peak",
    reproducibly_measured, "reproducibly measured", n_detected > 0L, "observed", default = "not detected")]

  amounts <- cleavage_feature_keys(amount_table, index)

  amounts[, evidence_type := "measured_pair"]

  tests <- cleavage_native_da(native_tests, index, contrast)

  if (length(contrast) == 2L) {
    amounts[, `:=`(contrast_denominator = contrast[1L], contrast_numerator = contrast[2L])]
  }

  membership <- if (!is.null(native_membership)) {
    cleavage_feature_keys(native_membership, index)
  } else {
    data.table::data.table(feature_key = character(), group_status = character(), sample = character())
  }

  network <- cleavage_network_tables(scored_edges, edge_lanes, original, baseline, index, peaks)

  index <- cleavage_feature_priority(index, conditions, amounts, tests, network$network, pairs, priority)

  # A measured sub-threshold semispecific partner can still provide context
  # for an adjacent prioritized peptide, including when the partner has no native peak.
  index[pair_count > 0L & n_supported_conditions == 0L & !prioritized & prioritized_context, context_only := TRUE]

  peak_areas <- cleavage_feature_keys(peak_areas, index)

  peak_areas[, evidence_type := "measured_peak_area"]

  list(index = index, axis = axis, pairs = pairs, peaks = peaks, profiles = profiles,
    conditions = conditions, membership = membership,
    differential = data.table::rbindlist(list(amounts, tests, peak_areas), use.names = TRUE, fill = TRUE),
    network = network$network, network_lanes = network$network_lanes,
    prioritized_network = network$network[prioritized == TRUE])

}

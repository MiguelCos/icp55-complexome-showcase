# Measured positive fractions are the unit of shape evidence. A physical gap
# splits a trace before any maximum is sought. Endpoints alone cannot be peaks.
semispecific_peak_parameters <- function(params = list()) {
  defaults <- list(
    min_replicates = 2L,
    min_consecutive = 2L,
    min_peak_points = 3L,
    min_prominence = 0.2,
    window_height_fraction = 0.25,
    replicate_apex_tolerance = 1L,
    pair_apex_tolerance = 3L,
    min_joint_fractions = 2L
  )

  if (length(setdiff(names(params), names(defaults)))) stop("Unknown semi-specific peak parameter.")

  settings <- utils::modifyList(defaults, params)

  integer_minima <- c(min_replicates = 2, min_consecutive = 2, min_peak_points = 3,
    replicate_apex_tolerance = 0, pair_apex_tolerance = 0, min_joint_fractions = 1)

  for (key in names(integer_minima)) {
    value <- settings[[key]]
    if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
        value != floor(value) || value < integer_minima[[key]]) stop("Invalid ", key, ".")
  }

  for (key in c("min_prominence", "window_height_fraction")) {
    value <- settings[[key]]
    if (length(value) != 1L || !is.numeric(value) || !is.finite(value) || value <= 0 || value >= 1) {
      stop(key, " must be a fraction between zero and one.")
    }
  }

  settings
}

semispecific_run_peaks <- function(fraction, intensity, params) {
  empty <- data.table::data.table(left = integer(), apex = integer(), right = integer(),
    height = numeric(), relative_prominence = numeric())

  if (length(intensity) < params$min_peak_points) return(empty)

  plateaus <- rle(intensity)

  ends <- cumsum(plateaus$lengths)

  starts <- ends - plateaus$lengths + 1L

  middle <- seq_along(ends)

  middle <- middle[middle > 1L & middle < length(ends)]

  maxima <- middle[plateaus$values[middle] > plateaus$values[middle - 1L] &
    plateaus$values[middle] > plateaus$values[middle + 1L]]

  if (!length(maxima)) return(empty)

  centres <- (starts[maxima] + ends[maxima]) %/% 2L

  # Prominence is the minimum descent to either side before a taller summit.
  prominence <- vapply(centres, function(i) {
    higher <- which(intensity > intensity[i])

    low <- max(c(1L, higher[higher < i]))

    high <- min(c(length(intensity), higher[higher > i]))

    1 - max(min(intensity[low:i]), min(intensity[i:high])) / intensity[i]
  }, numeric(1))

  # A shallow saddle between equal summits does not support two peaks. Keep
  # the stronger summit (the left one for an exact tie).
  retained <- which(prominence >= params$min_prominence)

  if (!length(retained)) return(empty)

  chosen <- integer()

  for (j in retained) {
    while (length(chosen)) {
      prior <- tail(chosen, 1L)

      saddle <- min(intensity[centres[prior]:centres[j]])

      if (1 - saddle / min(intensity[centres[prior]], intensity[centres[j]]) >= params$min_prominence) break
      if (intensity[centres[prior]] >= intensity[centres[j]]) {
        j <- NA_integer_
        break
      }
      chosen <- head(chosen, -1L)
    }
    if (!is.na(j)) chosen <- c(chosen, j)
  }

  centres <- centres[chosen]

  # Bound each local peak by the intervening minima, then follow its measured
  # shoulders to the first crossing of the specified fraction of apex height.
  valleys <- if (length(centres) > 1L) {
    vapply(seq_len(length(centres) - 1L), function(j) {
      between <- centres[j]:centres[j + 1L]
      between[which.min(intensity[between])]
    }, integer(1))
  } else integer()

  low <- c(1L, valleys)

  high <- c(valleys, length(intensity))

  peaks <- lapply(seq_along(centres), function(j) {
    apex <- centres[j]

    cutoff <- intensity[apex] * params$window_height_fraction

    left <- max(c(low[j], which(intensity[low[j]:apex] <= cutoff) + low[j] - 1L))

    right <- min(c(high[j], which(intensity[apex:high[j]] <= cutoff) + apex - 1L))

    if (right - left + 1L < params$min_peak_points) return(NULL)

    data.table::data.table(left = fraction[left], apex = fraction[apex], right = fraction[right],
      height = intensity[apex], relative_prominence = prominence[chosen[j]])
  })

  data.table::rbindlist(c(list(empty), peaks))
}

# Pick a consensus summit only when distinct biological replicates share a
# measured window and their local maxima are within tolerance of one seed.
semispecific_peak_members <- function(peaks, params) {
  available <- seq_len(nrow(peaks))

  assignments <- data.table::data.table(lane_peak = integer(), consensus = integer())

  group <- 0L

  while (length(available) >= params$min_replicates) {
    neighbours <- lapply(available, function(i) {
      distance <- abs(peaks$apex - peaks$apex[i])

      selected <- available[distance[available] <= params$replicate_apex_tolerance &
        peaks$left[available] <= peaks$apex[i] & peaks$right[available] >= peaks$apex[i]]

      selected <- selected[order(distance[selected], -peaks$relative_prominence[selected], peaks$apex[selected])]

      selected[!duplicated(peaks$replicate[selected])]
    })

    support <- lengths(neighbours)

    if (max(support) < params$min_replicates) break

    # Prefer a tighter cluster when several seeds have the same support.
    spread <- vapply(neighbours, function(x) diff(range(peaks$apex[x])), numeric(1))

    best <- order(-support, spread, peaks$apex[available])[1L]

    members <- neighbours[[best]]

    group <- group + 1L

    assignments <- data.table::rbindlist(list(assignments,
      data.table::data.table(lane_peak = peaks$lane_peak[members], consensus = group)))

    available <- setdiff(available, members)
  }

  assignments
}

semispecific_align_peaks <- function(peaks, numerator, denominator, tolerance) {
  keys <- c("protein_id", "peptide_id")

  candidates <- merge(
    peaks[condition == numerator, .(protein_id, peptide_id, num_id = peak_id,
      num_apex = apex, num_left = left, num_right = right)],
    peaks[condition == denominator, .(protein_id, peptide_id, den_id = peak_id,
      den_apex = apex, den_left = left, den_right = right)],
    by = keys, allow.cartesian = TRUE
  )[abs(num_apex - den_apex) <= tolerance & num_left <= den_right & den_left <= num_right]

  # A peak cannot anchor two different condition matches. Keep overlaps with
  # several plausible identities separate so no arbitrary movement is reported.
  candidates[, n_num := .N, by = num_id]
  candidates[, n_den := .N, by = den_id]

  paired <- candidates[n_num == 1L & n_den == 1L]

  peaks[, `:=`(node_id = peak_id, pairing_status = "no matched condition peak")]

  peaks[peak_id %in% c(candidates$num_id, candidates$den_id), pairing_status := "ambiguous condition match"]

  peaks[paired, on = .(peak_id = num_id), `:=`(node_id = i.den_id, pairing_status = "matched condition peaks")]

  peaks[paired, on = .(peak_id = den_id), pairing_status := "matched condition peaks"]

  peaks[]
}

semispecific_paired_windows <- function(peaks, positive, design, numerator, denominator, min_joint) {
  regions <- peaks[, .(protein_id = protein_id[1L], peptide_id = peptide_id[1L],
    site_id = site_id[1L], left = if (.N) min(left) else NA_integer_,
    right = if (.N) max(right) else NA_integer_,
    pairing_status = pairing_status[1L]), by = node_id]

  keys <- c("protein_id", "peptide_id")

  window <- merge(positive, regions[, .(protein_id, peptide_id, node_id, left, right)],
    by = keys, allow.cartesian = TRUE)[fraction >= left & fraction <= right]

  observed <- window[, .(n_detected = .N, observed_sum = sum(intensity)),
    by = .(node_id, condition, replicate)]

  # Areas refer to the same measured physical fractions within a pair. Whole
  # window sums above also retain every one-sided observation for inspection.
  shared <- merge(
    window[condition == numerator, .(node_id, replicate, fraction, num_intensity = intensity)],
    window[condition == denominator, .(node_id, replicate, fraction, den_intensity = intensity)],
    by = c("node_id", "replicate", "fraction")
  )

  areas <- shared[, .(n_joint = .N, joint_fractions = paste(sort(fraction), collapse = ";"),
    numerator_area = if (.N >= min_joint) sum(num_intensity) else NA_real_,
    denominator_area = if (.N >= min_joint) sum(den_intensity) else NA_real_),
    by = .(node_id, replicate)]

  replicates <- sort(unique(design$replicate))

  grid <- data.table::data.table(node_id = rep(regions$node_id, each = length(replicates)),
    replicate = rep(replicates, times = nrow(regions)))

  result <- merge(grid, areas, by = c("node_id", "replicate"), all.x = TRUE)

  for (side in c("numerator", "denominator")) {
    name <- if (side == "numerator") numerator else denominator

    counts <- observed[condition == name, .(node_id, replicate, n_detected, observed_sum)]

    data.table::setnames(counts, c("n_detected", "observed_sum"), paste0(side, c("_n_positive", "_observed_sum")))

    result <- merge(result, counts, by = c("node_id", "replicate"), all.x = TRUE)

    lanes <- design[condition == name, .(replicate, sample)]

    data.table::setnames(lanes, "sample", paste0(side, "_sample"))

    result <- merge(result, lanes, by = "replicate", all.x = TRUE)
  }

  result[!is.na(numerator_sample) & is.na(numerator_n_positive), numerator_n_positive := 0L]

  result[!is.na(denominator_sample) & is.na(denominator_n_positive), denominator_n_positive := 0L]

  result[is.na(n_joint), n_joint := 0L]

  result[, `:=`(numerator_condition = numerator, denominator_condition = denominator,
    area_ratio = numerator_area / denominator_area)]

  result[, area_log2_ratio := log2(area_ratio)]

  result[, direction := data.table::fcase(
    is.na(numerator_sample) | is.na(denominator_sample), "unpaired sample",
    numerator_n_positive == 0L & denominator_n_positive == 0L, "neither detected",
    denominator_n_positive == 0L, "numerator detection only",
    numerator_n_positive == 0L, "denominator detection only",
    n_joint < min_joint, "insufficient jointly measured fractions",
    area_log2_ratio > 0, "higher in numerator",
    area_log2_ratio < 0, "lower in numerator",
    default = "equal measured areas"
  )]

  merge(regions, result, by = "node_id", all.y = TRUE)
}

semispecific_peak_analysis <- function(inventory, support, axis, numerator, denominator, params = list(), paired_replicates = TRUE) {
  settings <- semispecific_peak_parameters(params)

  contrast <- c(denominator, numerator)
  if (length(contrast) > 0L && (length(contrast) != 2L || anyNA(contrast) || anyDuplicated(contrast))) {
    stop("Specify both contrast conditions or leave both unset for condition-specific evidence.")
  }
  has_contrast <- length(contrast) == 2L
  conditions <- if (has_contrast) contrast else unique(as.character(axis$condition))

  inventory <- data.table::as.data.table(inventory)

  forms <- data.table::copy(inventory[globally_unique == TRUE & source_shared == FALSE &
    specificity %in% c("semi_Nterm", "semi_Cterm") & is.finite(start) & is.finite(end)])

  if (anyDuplicated(forms, by = c("protein_id", "peptide_id"))) stop("Expected one mapping per exact peptide form.")

  forms[, site_id := paste(protein_id, specificity, ifelse(specificity == "semi_Nterm", start, end), sep = "|")]

  axis <- data.table::copy(data.table::as.data.table(axis)[condition %in% conditions])

  if (!"native_fraction" %in% names(axis)) axis[, native_fraction := fraction]
  if (!"calibrated_mw" %in% names(axis)) axis[, calibrated_mw := NA_real_]

  design <- unique(axis[, .(sample, condition, replicate)])

  if (!all(conditions %in% design$condition) || anyNA(design) || anyDuplicated(design$sample) ||
      anyDuplicated(design, by = c("condition", "replicate")) ||
      anyDuplicated(axis, by = c("sample", "fraction")) ||
      anyDuplicated(axis, by = c("sample", "native_fraction")) || anyNA(axis$native_fraction)) {
    stop("Native axis requires one physical/processed fraction mapping per lane and one sample per condition/replicate.")
  }

  source <- data.table::as.data.table(support)

  positive <- source[forms[, .(protein_id, peptide_id)], on = .(protein_id, peptide_id), nomatch = 0L][
    condition %in% conditions & is.finite(intensity) & intensity > 0]

  axis_keys <- c("sample", "condition", "replicate", "fraction")

  if ("native_fraction" %in% names(positive)) axis_keys <- c(axis_keys, "native_fraction")

  if (nrow(positive[!axis, on = axis_keys])) stop("Measured source cells fall outside the native fraction design.")

  positive <- merge(positive, axis[, .(sample, condition, replicate, fraction, native_fraction)], by = axis_keys)

  positive <- positive[, .(sample, condition, replicate, protein_id, peptide_id,
    fraction = as.integer(native_fraction), intensity)]

  lane_keys <- c("protein_id", "peptide_id", "condition", "replicate", "sample")

  form_condition <- c("protein_id", "peptide_id", "condition")

  if (anyDuplicated(positive, by = c(lane_keys, "fraction"))) stop("Duplicate measured cells for the same peptide and lane.")

  data.table::setorderv(positive, c(lane_keys, "fraction"))

  positive[, stretch := cumsum(c(TRUE, diff(fraction) != 1L)), by = lane_keys]

  positive[, run_length := .N, by = c(lane_keys, "stretch")]

  # Two adjacent physical fractions in each supporting lane are required for
  # admission. The measured stretches must share at least one fraction.
  coverage <- positive[run_length >= settings$min_consecutive,
    .(overlapping_replicates = data.table::uniqueN(replicate)), by = c(form_condition, "fraction")]

  evidence <- coverage[, .(max_overlapping_replicates = if (.N) max(overlapping_replicates) else 0L),
    by = form_condition]

  diagnostics <- forms[, .(condition = conditions), by = .(protein_id, peptide_id)]

  diagnostics <- merge(diagnostics, evidence, by = form_condition, all.x = TRUE)

  diagnostics[is.na(max_overlapping_replicates), max_overlapping_replicates := 0L]

  diagnostics[, eligible_condition := max_overlapping_replicates >= settings$min_replicates]

  eligibility <- diagnostics[, .(eligible = any(eligible_condition)), by = .(protein_id, peptide_id)]

  eligibility <- merge(forms, eligibility, by = c("protein_id", "peptide_id"), all.x = TRUE)

  candidates <- positive[diagnostics[eligible_condition == TRUE, ..form_condition],
    on = form_condition, nomatch = 0L][run_length >= settings$min_peak_points]

  lane_peaks <- candidates[, semispecific_run_peaks(fraction, intensity, settings),
    by = c(lane_keys, "stretch")]

  lane_peaks[, lane_peak := .I]

  members <- lane_peaks[, semispecific_peak_members(.SD, settings), by = form_condition]

  membership <- merge(lane_peaks, members, by = c(form_condition, "lane_peak"))

  peaks <- membership[, .(left = as.integer(floor(stats::median(left))),
    apex = apex[order(abs(apex - stats::median(apex)), apex)][1L],
    right = as.integer(ceiling(stats::median(right))), n_replicates = data.table::uniqueN(replicate)),
    by = c(form_condition, "consensus")]

  peaks[, peak_id := paste("semi", protein_id, peptide_id, condition, consensus, sep = "|")]

  peaks <- merge(peaks, forms[, .(protein_id, peptide_id, site_id, specificity, start, end)],
    by = c("protein_id", "peptide_id"))

  if (has_contrast) {
    peaks <- semispecific_align_peaks(peaks, numerator, denominator, settings$pair_apex_tolerance)
  } else {
    peaks[, `:=`(node_id = peak_id, pairing_status = "no condition contrast")]
  }

  for (position in c("left", "apex", "right")) {
    masses <- axis[is.finite(calibrated_mw) & calibrated_mw > 0,
      .(mw = stats::median(calibrated_mw)), by = .(condition, native_fraction)]

    peaks[masses, on = c("condition", stats::setNames("native_fraction", position)),
      (paste0(position, "_mw")) := i.mw]
  }

  membership <- merge(membership, peaks[, .(protein_id, peptide_id, condition, consensus, peak_id, node_id)],
    by = c(form_condition, "consensus"))

  diagnostics[lane_peaks[, .(n = .N), by = form_condition], on = form_condition, n_lane_peaks := i.n]

  diagnostics[peaks[, .(n = .N), by = form_condition], on = form_condition, n_condition_peaks := i.n]

  diagnostics[is.na(n_lane_peaks), n_lane_peaks := 0L]

  diagnostics[is.na(n_condition_peaks), n_condition_peaks := 0L]

  diagnostics[, peak_status := data.table::fcase(
    !eligible_condition, "insufficient overlapping measured stretches",
    n_lane_peaks == 0L, "no bounded measured maximum",
    n_condition_peaks == 0L, "maximum lacks replicate support",
    default = "reproduced measured peak"
  )]

  nodes <- data.table::copy(peaks)

  nodes[, `:=`(node_class = "site", identity_id = node_id)]

  # The entire measured query profile is retained. Window membership and
  # validation of a lane maximum are explicit, separate flags for the scorer.
  traces <- merge(positive[, .(sample, condition, replicate, protein_id, peptide_id, fraction, intensity)],
    nodes[, .(condition, protein_id, peptide_id, node_id, peak_id, left, right)],
    by = form_condition, allow.cartesian = TRUE)

  traces[, `:=`(in_peak_window = fraction >= left & fraction <= right, peak_supported_lane = FALSE)]

  traces[membership, on = .(condition, sample, peak_id), peak_supported_lane := TRUE]

  if (!has_contrast) {
    paired_areas <- semispecific_paired_windows(peaks[0], positive[0], design[0],
      NA_character_, NA_character_, settings$min_joint_fractions)
    paired_areas[, `:=`(numerator_apex = integer(), denominator_apex = integer(), apex_shift = numeric())]
    comparisons <- peaks[0, .(node_id, protein_id, peptide_id, site_id, pairing_status, left, right)]
    for (column in c("n_detected_numerator", "n_detected_denominator", "n_estimable_areas", "n_paired_apices",
      "numerator_consensus_apex", "denominator_consensus_apex")) comparisons[, (column) := integer()]
    for (column in c("median_area_log2_ratio", "median_paired_apex_shift", "consensus_apex_shift")) comparisons[, (column) := numeric()]
    for (column in c("numerator_condition", "denominator_condition", "movement_status", "detection_status")) comparisons[, (column) := character()]
    return(list(eligibility = eligibility, diagnostics = diagnostics, lane_peaks = lane_peaks, peaks = peaks,
      membership = membership, paired_areas = paired_areas, comparisons = comparisons, nodes = nodes,
      traces = traces, parameters = settings))
  }

  paired_areas <- semispecific_paired_windows(peaks, positive, design, numerator, denominator,
    settings$min_joint_fractions)

  for (side in c("numerator", "denominator")) {
    name <- if (side == "numerator") numerator else denominator

    lane_apex <- membership[condition == name, .(node_id, replicate, apex)]

    paired_areas[lane_apex, on = .(node_id, replicate), (paste0(side, "_apex")) := i.apex]
  }

  paired_areas[, apex_shift := numerator_apex - denominator_apex]

  median_finite <- function(x) if (any(is.finite(x))) as.numeric(stats::median(x[is.finite(x)])) else NA_real_

  comparisons <- paired_areas[, .(protein_id = protein_id[1L], peptide_id = peptide_id[1L],
    site_id = site_id[1L], pairing_status = pairing_status[1L], left = left[1L], right = right[1L],
    n_detected_numerator = sum(numerator_n_positive > 0, na.rm = TRUE),
    n_detected_denominator = sum(denominator_n_positive > 0, na.rm = TRUE),
    n_estimable_areas = sum(is.finite(area_log2_ratio)), median_area_log2_ratio = median_finite(area_log2_ratio),
    n_paired_apices = sum(is.finite(apex_shift)), median_paired_apex_shift = median_finite(apex_shift)),
    by = node_id]

  comparisons[, `:=`(numerator_condition = numerator, denominator_condition = denominator)]

  comparisons[peaks[condition == numerator], on = "node_id", numerator_consensus_apex := i.apex]

  comparisons[peaks[condition == denominator], on = "node_id", denominator_consensus_apex := i.apex]

  comparisons[, consensus_apex_shift := numerator_consensus_apex - denominator_consensus_apex]

  comparisons[, movement_status := data.table::fcase(
    pairing_status != "matched condition peaks", pairing_status,
    n_paired_apices == 0L, "condition apices supported in different biological pairs",
    default = "paired measured apices"
  )]

  comparisons[, detection_status := data.table::fcase(
    n_detected_numerator == 0L, "denominator detection only",
    n_detected_denominator == 0L, "numerator detection only",
    default = "both conditions detected"
  )]

  if (!isTRUE(paired_replicates)) {
    # The conditions have independent lanes. Per-condition peaks and measurements
    # remain valid, while a replicate-number match cannot identify a biological pair.
    paired_areas <- paired_areas[0]
    comparisons[, `:=`(n_estimable_areas = 0L, median_area_log2_ratio = NA_real_,
      n_paired_apices = 0L, median_paired_apex_shift = NA_real_, movement_status = "unpaired design")]
  }

  list(eligibility = eligibility, diagnostics = diagnostics, lane_peaks = lane_peaks,
    peaks = peaks, membership = membership, paired_areas = paired_areas, comparisons = comparisons,
    nodes = nodes, traces = traces, parameters = settings)
}

# Co-migration of semi-specific site peaks on measured native fractions.
# Node IDs identify peaks within conditions. Only identity_id supports comparisons across conditions.

semispecific_network_defaults <- function() {
  list(
    apex_tolerance = 2L,
    window_radius = 6L,
    min_joint_fractions = 4L,
    min_replicates = 2L,
    background_min_proteins = 20L,
    background_apex_tolerance = 2L,
    background_log2_abundance_tolerance = 1,
    background_width_tolerance = 2L,
    background_coverage_tolerance = 2L
  )
}

semispecific_network_parameters <- function(params) {
  defaults <- semispecific_network_defaults()

  unknown <- setdiff(names(params), names(defaults))

  if (length(unknown)) {
    stop("Unknown site network parameter: ", paste(unknown, collapse = ", "))
  }

  settings <- utils::modifyList(defaults, params)

  valid <- vapply(settings, function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0
  }, logical(1))

  integer_settings <- setdiff(names(settings), "background_log2_abundance_tolerance")

  if (!all(valid) || any(unlist(settings[integer_settings]) %% 1 != 0) ||
      settings$min_joint_fractions < 4 || settings$min_replicates < 2 ||
      settings$background_min_proteins < 1 || settings$window_radius < settings$apex_tolerance) {
    stop("Invalid site network parameters. Require at least four fractions and two replicates.")
  }

  settings
}

semispecific_network_table <- function(input, required, unique_key, label) {
  table <- data.table::copy(data.table::as.data.table(input))

  missing <- setdiff(required, names(table))

  if (length(missing)) {
    stop(label, " needs columns: ", paste(missing, collapse = ", "))
  }

  for (field in intersect(c("condition", "node_id", "protein_id", "replicate"), required)) {
    data.table::set(table, j = field, value = as.character(table[[field]]))
  }

  if (anyNA(table[, ..unique_key]) || anyDuplicated(table, by = unique_key)) {
    stop(label, " needs one row per complete ", paste(unique_key, collapse = " / "), ".")
  }

  table
}

semispecific_network_candidates <- function(nodes, tolerance) {
  sites <- nodes[node_class == "site"]

  search <- sites[, .(partner_apex = apex + seq.int(-tolerance, tolerance)),
    by = .(node_id_a = node_id, protein_id_a = protein_id, identity_id_a = identity_id,
           apex_a = apex, left_a = left, right_a = right, order_a = site_order)]

  partners <- nodes[, .(
    partner_apex = apex, node_id_b = node_id, protein_id_b = protein_id,
    identity_id_b = identity_id, apex_b = apex, left_b = left, right_b = right,
    order_b = site_order, node_class_b = node_class
  )]

  pairs <- merge(search, partners, by = "partner_apex", allow.cartesian = TRUE)

  pairs <- pairs[protein_id_a != protein_id_b &
    (node_class_b == "conventional" | order_a < order_b)]

  pairs[, endpoint_class := data.table::fifelse(node_class_b == "site", "site_site", "site_conventional")]

  pairs[, c("partner_apex", "order_a", "order_b", "node_class_b") := NULL]

  data.table::setorder(pairs, node_id_a, node_id_b)

  pairs[, pair_row := seq_len(.N)]

  pairs[]
}

semispecific_network_matrix <- function(values, ids, samples, fractions, id_column, value_column = "intensity") {
  profile <- array(
    NA_real_,
    dim = c(length(ids), length(fractions), length(samples)),
    dimnames = list(ids, as.character(fractions), samples)
  )

  if (nrow(values)) {
    indices <- cbind(
      match(values[[id_column]], ids),
      match(values$fraction, fractions),
      match(values$replicate, samples)
    )

    present <- stats::complete.cases(indices)

    profile[indices[present, , drop = FALSE]] <- values[[value_column]][present]
  }

  profile
}

# Preserve measured zero, require variation on both traces, and never fill missing cells.
semispecific_network_shape <- function(first, second, fractions, settings) {
  common <- is.finite(first) & is.finite(second)

  n_joint <- rowSums(common)

  first_centered <- first
  second_centered <- second

  first_centered[!common] <- NA_real_
  second_centered[!common] <- NA_real_

  first_centered <- first_centered - rowMeans(first_centered, na.rm = TRUE)
  second_centered <- second_centered - rowMeans(second_centered, na.rm = TRUE)

  denominator <- sqrt(rowSums(first_centered^2, na.rm = TRUE) *
                        rowSums(second_centered^2, na.rm = TRUE))

  local_r <- rowSums(first_centered * second_centered, na.rm = TRUE) / denominator
  local_r <- pmax(-1, pmin(1, local_r))
  local_r[n_joint < settings$min_joint_fractions | !is.finite(local_r)] <- NA_real_

  # Locate each lane's apex on its own measured trace, even when its maximum
  # falls in a fraction where the other protein was not measured.
  first[!is.finite(first)] <- -Inf
  second[!is.finite(second)] <- -Inf

  peak_position <- function(signal) {
    index <- max.col(signal, ties.method = "first")

    maximum <- signal[cbind(seq_len(nrow(signal)), index)]

    position <- as.numeric(fractions[index])

    # Handle tied maxima in native fraction units; flat traces fail the variation test.
    tied <- which(rowSums(signal == maximum) > 1L & is.finite(maximum))

    for (row in tied) {
      position[row] <- stats::median(fractions[signal[row, ] == maximum[row]])
    }

    position[!is.finite(maximum)] <- NA_real_
    maximum[!is.finite(maximum)] <- NA_real_

    list(position = position, maximum = maximum)
  }

  peak_a <- peak_position(first)

  peak_b <- peak_position(second)

  distance <- abs(peak_a$position - peak_b$position)

  proximity <- if (settings$apex_tolerance == 0) {
    as.numeric(distance == 0)
  } else {
    exp(-0.5 * (distance / settings$apex_tolerance)^2)
  }

  data.table::data.table(
    n_joint = n_joint,
    local_r = local_r,
    apex_distance = distance,
    apex_observed_a = peak_a$position,
    apex_observed_b = peak_b$position,
    score = ((1 + local_r) / 2) * proximity,
    max_a = peak_a$maximum,
    max_b = peak_b$maximum
  )
}

# Both alternatives must see exactly the same three-way intersection of physical cells.
semispecific_network_parent <- function(site, partner, parent, fractions, settings) {
  shared <- is.finite(site) & is.finite(partner) & is.finite(parent)

  site[!shared] <- NA_real_
  partner[!shared] <- NA_real_
  parent[!shared] <- NA_real_

  site_shape <- semispecific_network_shape(site, partner, fractions, settings)

  parent_shape <- semispecific_network_shape(parent, partner, fractions, settings)

  valid <- is.finite(site_shape$score) & is.finite(parent_shape$score)

  data.table::data.table(
    n_parent_joint = site_shape$n_joint,
    site_matched_score = data.table::fifelse(valid, site_shape$score, NA_real_),
    parent_score = data.table::fifelse(valid, parent_shape$score, NA_real_),
    parent_delta = data.table::fifelse(valid, site_shape$score - parent_shape$score, NA_real_)
  )
}

semispecific_network_lane_scores <- function(nodes, pairs, traces, parents, settings) {
  replicates <- sort(unique(traces$replicate))

  fractions <- sort(unique(traces$fraction))

  signal <- semispecific_network_matrix(traces, nodes$node_id, replicates, fractions, "node_id")

  # The conventional shape trace is response scaled. Background abundance uses
  # the unscaled measured peptide signal wherever the producer provides it.
  abundance <- if ("source_intensity" %in% names(traces)) {
    semispecific_network_matrix(traces, nodes$node_id, replicates, fractions, "node_id", "source_intensity")
  } else {
    NULL
  }

  parent_ids <- unique(nodes$protein_id)

  parent_signal <- semispecific_network_matrix(parents, parent_ids, replicates, fractions, "protein_id")

  select_rows <- function(signal, ids, fraction_indices, replicate_index) {
    values <- signal[ids, fraction_indices, replicate_index, drop = FALSE]

    dim(values) <- c(length(ids), length(fraction_indices))

    values
  }

  score_block <- function(group, replicate_index, center) {
    fraction_indices <- which(abs(fractions - center) <= settings$window_radius)

    if (!length(fraction_indices)) return(NULL)

    physical_fractions <- fractions[fraction_indices]

    first <- select_rows(signal, group$node_id_a, fraction_indices, replicate_index)

    second <- select_rows(signal, group$node_id_b, fraction_indices, replicate_index)

    # Restrict each comparison to the union of the two mapped peak windows and
    # their immediate flanks, inside the common local radius. Parent uses this same mask.
    lower <- pmin(group$left_a, group$left_b) - 1L
    upper <- pmax(group$right_a, group$right_b) + 1L

    outside <- outer(lower, physical_fractions, ">") | outer(upper, physical_fractions, "<")

    first[outside] <- NA_real_
    second[outside] <- NA_real_

    evidence <- semispecific_network_shape(first, second, physical_fractions, settings)

    conventional <- which(group$endpoint_class == "site_conventional")

    if (!is.null(abundance) && length(conventional)) {
      partner_abundance <- select_rows(abundance, group$node_id_b[conventional], fraction_indices, replicate_index)

      partner_abundance[!is.finite(second[conventional, , drop = FALSE]) | !is.finite(partner_abundance)] <- -Inf

      peak_intensity <- partner_abundance[cbind(seq_along(conventional),
        max.col(partner_abundance, ties.method = "first"))]

      peak_intensity[!is.finite(peak_intensity)] <- NA_real_

      evidence[conventional, max_b := peak_intensity]
    }

    evidence[, nearby_apices := is.finite(score) & apex_distance <= settings$apex_tolerance &
      abs(apex_observed_a - group$apex_a) <= settings$apex_tolerance &
      abs(apex_observed_b - group$apex_b) <= settings$apex_tolerance]

    for (side in c("a", "b")) {
      eligible <- if (side == "a") seq_len(nrow(group)) else which(group$endpoint_class == "site_site")

      parent_fields <- c("n_parent_joint", "site_matched_score", "parent_score", "parent_delta")

      columns <- paste0(parent_fields, "_", side)

      evidence[, (columns) := list(NA_integer_, NA_real_, NA_real_, NA_real_)]

      if (!length(eligible)) next

      proteins <- group[[paste0("protein_id_", side)]][eligible]

      parent <- select_rows(parent_signal, proteins, fraction_indices, replicate_index)

      if (!any(is.finite(parent))) next

      a <- first[eligible, , drop = FALSE]
      b <- second[eligible, , drop = FALSE]

      comparison <- if (side == "a") {
        semispecific_network_parent(a, b, parent, physical_fractions, settings)
      } else {
        semispecific_network_parent(b, a, parent, physical_fractions, settings)
      }

      evidence[eligible, (columns) := comparison]
    }

    evidence[, `:=`(pair_row = group$pair_row, replicate = replicates[replicate_index])]

    evidence[]
  }

  centers <- floor((pairs$apex_a + pairs$apex_b) / 2)

  by_region <- split(seq_len(nrow(pairs)), centers)

  data.table::rbindlist(lapply(names(by_region), function(region) {
    group <- pairs[by_region[[region]]]

    data.table::rbindlist(lapply(seq_along(replicates), function(i) {
      score_block(group, i, as.numeric(region))
    }))
  }))
}

semispecific_network_summary <- function(pairs, lanes, settings) {
  summary <- lanes[, .(
    n_evaluable_lanes = sum(is.finite(score)),
    n_near_apex_lanes = sum(nearby_apices),
    score = stats::median(score, na.rm = TRUE),
    median_local_r = stats::median(local_r, na.rm = TRUE),
    median_joint_fractions = stats::median(n_joint[is.finite(score)], na.rm = TRUE),
    log2_abundance_a = stats::median(log2(max_a[is.finite(score) & max_a > 0]), na.rm = TRUE),
    log2_abundance_b = stats::median(log2(max_b[is.finite(score) & max_b > 0]), na.rm = TRUE),
    n_parent_lanes_a = sum(is.finite(parent_delta_a)),
    n_parent_lanes_b = sum(is.finite(parent_delta_b)),
    parent_score_a = stats::median(parent_score_a, na.rm = TRUE),
    parent_score_b = stats::median(parent_score_b, na.rm = TRUE),
    site_matched_score_a = stats::median(site_matched_score_a, na.rm = TRUE),
    site_matched_score_b = stats::median(site_matched_score_b, na.rm = TRUE),
    parent_delta_a = stats::median(parent_delta_a, na.rm = TRUE),
    parent_delta_b = stats::median(parent_delta_b, na.rm = TRUE)
  ), by = pair_row]

  edges <- merge(pairs, summary, by = "pair_row", all.x = TRUE)

  count_fields <- c("n_evaluable_lanes", "n_near_apex_lanes", "n_parent_lanes_a", "n_parent_lanes_b")

  for (field in count_fields) {
    data.table::set(edges, which(is.na(edges[[field]])), field, 0L)
  }

  edges[, status := data.table::fcase(
    n_evaluable_lanes < settings$min_replicates, "insufficient_joint_profiles",
    n_near_apex_lanes < settings$min_replicates, "insufficient_nearby_apices",
    default = "evaluable"
  )]

  edges[status != "evaluable", score := NA_real_]

  for (side in c("a", "b")) {
    fields <- paste0(c("site_matched_score_", "parent_score_", "parent_delta_"), side)

    insufficient <- edges[[paste0("n_parent_lanes_", side)]] < settings$min_replicates |
      edges$status != "evaluable"

    edges[insufficient, (fields) := NA_real_]
  }

  edges[]
}

# Within the same query site and condition, compare to other proteins of the
# same partner class. All background alternatives passed exactly the same scorer.
# Each eligible alternative protein gets one representative, chosen by matching
# distance without using its co-migration score.
semispecific_network_background <- function(edges, settings) {
  edges[, `:=`(
    background_n = 0L,
    background_tail_fraction = NA_real_,
    background_status = data.table::fifelse(status == "evaluable", "insufficient_background", "edge_not_evaluable"),
    background_n_b = data.table::fifelse(endpoint_class == "site_site", 0L, NA_integer_),
    background_tail_fraction_b = NA_real_,
    background_status_b = data.table::fcase(endpoint_class != "site_site", "not_a_site",
      status == "evaluable", "insufficient_background", default = "edge_not_evaluable")
  )]

  primary <- edges[status == "evaluable", .(
    pair_row, endpoint_class, anchor = node_id_a, protein = protein_id_b, node = node_id_b,
    apex = apex_b, width = right_b - left_b + 1L, abundance = log2_abundance_b,
    coverage = median_joint_fractions, n_evaluable_lanes, score, anchor_side = "a"
  )]

  # A site/site edge can be a background alternative for either of its sites.
  reverse <- edges[endpoint_class == "site_site" & status == "evaluable", .(
    pair_row, endpoint_class, anchor = node_id_b, protein = protein_id_a, node = node_id_a,
    apex = apex_a, width = right_a - left_a + 1L, abundance = log2_abundance_a,
    coverage = median_joint_fractions, n_evaluable_lanes, score, anchor_side = "b"
  )]

  pool <- data.table::rbindlist(list(primary, reverse))

  if (!nrow(pool)) return(edges[])

  matched_rank <- function(group) {
    targets <- seq_len(nrow(group))

    counts <- integer(length(targets))

    fractions <- rep(NA_real_, length(targets))

    for (i in seq_along(targets)) {
      row <- targets[i]

      apex_difference <- abs(group$apex - group$apex[row])

      abundance_difference <- abs(group$abundance - group$abundance[row])

      width_difference <- abs(group$width - group$width[row])

      coverage_difference <- abs(group$coverage - group$coverage[row])

      alternatives <- which(
        group$protein != group$protein[row] &
          group$n_evaluable_lanes == group$n_evaluable_lanes[row] &
          apex_difference <= settings$background_apex_tolerance &
          abundance_difference <= settings$background_log2_abundance_tolerance &
          width_difference <= settings$background_width_tolerance &
          coverage_difference <= settings$background_coverage_tolerance
      )

      if (!length(alternatives)) next

      distance <- apex_difference / max(1, settings$background_apex_tolerance) +
        abundance_difference / max(1e-10, settings$background_log2_abundance_tolerance) +
        width_difference / max(1, settings$background_width_tolerance) +
        coverage_difference / max(1, settings$background_coverage_tolerance)

      ordered <- alternatives[order(distance[alternatives], group$node[alternatives])]

      representatives <- ordered[!duplicated(group$protein[ordered])]

      counts[i] <- length(representatives)

      if (counts[i] >= settings$background_min_proteins) {
        fractions[i] <- (1 + sum(group$score[representatives] >= group$score[row])) / (1 + counts[i])
      }
    }

    data.table::data.table(pair_row = group$pair_row[targets], anchor_side = group$anchor_side,
      n = counts, tail_fraction = fractions)
  }

  matched <- pool[, matched_rank(.SD), by = .(endpoint_class, anchor)]

  edges[matched[anchor_side == "a"], on = "pair_row",
    `:=`(background_n = i.n, background_tail_fraction = i.tail_fraction)]

  edges[matched[anchor_side == "b"], on = "pair_row",
    `:=`(background_n_b = i.n, background_tail_fraction_b = i.tail_fraction)]

  edges[is.finite(background_tail_fraction), background_status := "matched"]

  edges[is.finite(background_tail_fraction_b), background_status_b := "matched"]

  edges[]
}

# Align peaks only for a known cross-condition identity, nearby apices, and an
# overlapping peak interval. Ambiguous one-to-many matches cannot generate a delta.
semispecific_network_differential <- function(nodes, edges, lanes, contrast, settings) {
  matched <- data.table::data.table(
    endpoint_class = character(), identity_id_a = character(), identity_id_b = character(),
    node_id_a_reference = character(), node_id_b_reference = character(),
    node_id_a_comparison = character(), node_id_b_comparison = character(),
    condition_reference = character(), condition_comparison = character(),
    score_reference = numeric(), score_comparison = numeric(),
    n_paired_lanes = integer(), median_paired_delta = numeric()
  )

  paired <- matched[0, .(endpoint_class, identity_id_a, identity_id_b, condition_reference,
                        condition_comparison, node_id_a_reference, node_id_b_reference,
                        node_id_a_comparison, node_id_b_comparison, score_reference, score_comparison)]

  paired[, `:=`(replicate = character(), paired_delta = numeric())]

  if (is.null(contrast) || !nrow(edges)) return(list(differential = matched, differential_lanes = paired))

  # Establish node matches before considering edge scores. A poorly measured
  # competing peak still makes an identity-to-peak assignment ambiguous.
  all_nodes <- nodes[, .(condition, node_id, identity_id, left, right, apex)]

  all_nodes <- all_nodes[!is.na(identity_id) & nzchar(identity_id)]

  links <- merge(
    all_nodes[condition == contrast[1L]],
    all_nodes[condition == contrast[2L]],
    by = "identity_id",
    suffixes = c("_reference", "_comparison"),
    allow.cartesian = TRUE
  )

  links <- links[abs(apex_reference - apex_comparison) <= settings$apex_tolerance &
    left_reference <= right_comparison & left_comparison <= right_reference]

  links[, n_reference := .N, by = node_id_comparison]

  links[, n_comparison := .N, by = node_id_reference]

  links <- links[n_reference == 1L & n_comparison == 1L]

  reference <- edges[condition == contrast[1L] & status == "evaluable", .(
    node_id_a_reference = node_id_a, node_id_b_reference = node_id_b, score_reference = score,
    endpoint_class, identity_id_a, identity_id_b, apex_a_reference = apex_a, apex_b_reference = apex_b
  )]

  reference[, node_id_a_comparison := links$node_id_comparison[match(node_id_a_reference, links$node_id_reference)]]

  reference[, node_id_b_comparison := links$node_id_comparison[match(node_id_b_reference, links$node_id_reference)]]

  comparison <- edges[condition == contrast[2L] & status == "evaluable", .(
    node_id_a_comparison = node_id_a, node_id_b_comparison = node_id_b, score_comparison = score,
    apex_a_comparison = apex_a, apex_b_comparison = apex_b
  )]

  matched_edges <- merge(reference, comparison, by = c("node_id_a_comparison", "node_id_b_comparison"))

  if (!nrow(matched_edges)) return(list(differential = matched, differential_lanes = paired))

  matched_edges[, `:=`(condition_reference = contrast[1L], condition_comparison = contrast[2L])]

  lane_input <- function(condition_value, suffix) {
    evidence <- lanes[condition == condition_value & is.finite(score), .(node_id_a, node_id_b, replicate, score)]

    columns <- c("node_id_a", "node_id_b", "score")

    data.table::setnames(evidence, columns, paste0(columns, suffix))

    evidence
  }

  paired <- merge(
    matched_edges[, !c("score_reference", "score_comparison"), with = FALSE],
    lane_input(contrast[1L], "_reference"),
    by = c("node_id_a_reference", "node_id_b_reference"),
    allow.cartesian = TRUE
  )

  paired <- merge(
    paired,
    lane_input(contrast[2L], "_comparison"),
    by = c("node_id_a_comparison", "node_id_b_comparison", "replicate")
  )

  paired[, paired_delta := score_comparison - score_reference]

  keys <- c("node_id_a_reference", "node_id_b_reference")

  summary <- paired[, .(
    n_paired_lanes = .N,
    median_paired_delta = stats::median(paired_delta)
  ), by = keys]

  matched <- merge(matched_edges, summary, by = keys, all.x = TRUE)

  matched[is.na(n_paired_lanes), n_paired_lanes := 0L]

  matched[n_paired_lanes < settings$min_replicates, median_paired_delta := NA_real_]

  list(differential = matched, differential_lanes = paired)
}

semispecific_network_empty_lanes <- function() {
  data.table::data.table(
    pair_row = integer(), replicate = character(), n_joint = integer(), local_r = numeric(),
    apex_distance = numeric(), apex_observed_a = numeric(), apex_observed_b = numeric(),
    score = numeric(), max_a = numeric(), max_b = numeric(), nearby_apices = logical(),
    n_parent_joint_a = integer(), parent_score_a = numeric(), site_matched_score_a = numeric(),
    parent_delta_a = numeric(), n_parent_joint_b = integer(), parent_score_b = numeric(),
    site_matched_score_b = numeric(), parent_delta_b = numeric()
  )
}

semispecific_network_coverage <- function(nodes, edges) {
  sites <- nodes[node_class == "site", .(node_id_a = node_id, protein_id_a = protein_id)]

  coverage <- sites[, .(endpoint_class = c("site_conventional", "site_site")),
    by = .(node_id_a, protein_id_a)]

  oriented <- data.table::rbindlist(list(
    edges[, .(node_id_a, endpoint_class, status)],
    edges[endpoint_class == "site_site", .(node_id_a = node_id_b, endpoint_class, status)]
  ))

  totals <- oriented[, .(n_nearby_candidates = .N, n_evaluable = sum(status == "evaluable")),
    by = .(node_id_a, endpoint_class)]

  coverage[, `:=`(n_nearby_candidates = 0L, n_evaluable = 0L)]

  coverage[totals, on = c("node_id_a", "endpoint_class"),
    `:=`(n_nearby_candidates = i.n_nearby_candidates, n_evaluable = i.n_evaluable)]

  coverage[]
}

# All intensities are measured native cells. Parent rows come from an independent
# reference built without the candidate termini. Each replicate is a biological
# pair key across the two named conditions, never a fabricated sample.
score_semispecific_network <- function(nodes, traces, parent_traces, params = list(), contrast = NULL) {
  settings <- semispecific_network_parameters(params)

  if (!is.null(contrast) && (length(contrast) != 2L || anyNA(contrast) || anyDuplicated(contrast))) {
    stop("Supply two distinct ordered condition labels for the paired contrast.")
  }

  nodes <- semispecific_network_table(
    nodes,
    c("condition", "node_id", "protein_id", "node_class", "apex", "left", "right"),
    c("condition", "node_id"),
    "Peak inventory"
  )

  if (any(!nodes$node_class %in% c("site", "conventional")) ||
      any(!is.finite(nodes$apex) | !is.finite(nodes$left) | !is.finite(nodes$right)) ||
      any(nodes$apex %% 1 != 0 | nodes$left > nodes$apex | nodes$apex > nodes$right)) {
    stop("Each site or conventional node needs an integer native apex within its peak interval.")
  }

  if (!"identity_id" %in% names(nodes)) {
    nodes[, identity_id := data.table::fifelse(node_class == "site", node_id, NA_character_)]
  }

  nodes[, identity_id := as.character(identity_id)]

  data.table::setorder(nodes, condition, identity_id, node_id)

  nodes[, site_order := seq_len(.N), by = condition]

  read_profiles <- function(values, id, label) {
    if (is.null(values)) {
      empty <- data.table::data.table(condition = character(), id = character(), replicate = character(),
                                     fraction = integer(), intensity = numeric())

      data.table::setnames(empty, "id", id)

      return(empty)
    }

    key <- c("condition", id, "replicate", "fraction")

    table <- semispecific_network_table(values, c(key, "intensity"), key, label)

    if (any(!is.finite(table$fraction) | table$fraction %% 1 != 0) ||
        !is.numeric(table$intensity) || any(table$intensity < 0, na.rm = TRUE)) {
      stop(label, " needs integer physical fractions and nonnegative measured intensities.")
    }

    if (id == "node_id" && "peak_supported_lane" %in% names(table)) {
      # Conventional inputs do not have the optional site peak-support flag.
      # A missing flag on a site is deliberately not evidence for its lane.
      conventional <- nodes[node_class == "conventional", .(condition, node_id)]

      table[conventional, on = c("condition", "node_id"),
        peak_supported_lane := data.table::fcoalesce(peak_supported_lane, TRUE)]

      table <- table[peak_supported_lane %in% TRUE]
    }

    table[is.finite(intensity)]
  }

  traces <- read_profiles(traces, "node_id", "Node traces")

  parents <- read_profiles(parent_traces, "protein_id", "Independent parent traces")

  if (nrow(unique(traces[, .(condition, node_id)])[!nodes, on = c("condition", "node_id")])) {
    stop("Node traces contain peaks absent from the supplied inventory.")
  }

  score_condition <- function(condition_value) {
    condition_nodes <- nodes[condition == condition_value]

    condition_traces <- traces[condition == condition_value]

    pairs <- semispecific_network_candidates(condition_nodes, settings$apex_tolerance)

    lanes <- semispecific_network_empty_lanes()

    if (nrow(pairs) && nrow(condition_traces)) {
      scores <- semispecific_network_lane_scores(
        condition_nodes, pairs, condition_traces,
        parents[condition == condition_value], settings
      )

      lanes <- data.table::rbindlist(list(lanes, scores), use.names = TRUE)
    }

    edges <- semispecific_network_summary(pairs, lanes, settings)

    edges <- semispecific_network_background(edges, settings)

    coverage <- semispecific_network_coverage(condition_nodes, edges)

    lanes <- merge(
      pairs[, .(pair_row, endpoint_class, node_id_a, node_id_b)],
      lanes,
      by = "pair_row"
    )

    for (table in list(edges, lanes, coverage)) {
      data.table::set(table, j = "condition", value = rep(condition_value, nrow(table)))
    }

    edges[, pair_row := NULL]
    lanes[, pair_row := NULL]

    list(edges = edges[], lane_evidence = lanes[], coverage = coverage[])
  }

  conditions <- sort(unique(nodes$condition))

  if (!length(conditions)) conditions <- NA_character_

  by_condition <- lapply(conditions, score_condition)

  combine <- function(name) data.table::rbindlist(lapply(by_condition, "[[", name))

  edges <- combine("edges")

  lanes <- combine("lane_evidence")

  differential <- semispecific_network_differential(nodes, edges, lanes, contrast, settings)

  c(list(edges = edges, lane_evidence = lanes, coverage = combine("coverage")), differential)
}

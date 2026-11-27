suppressPackageStartupMessages(library(data.table))

source("main/support_scripts/science/networks/semispecific_network.R")

# A registered semi-specific peak and conventional partners on the same physical axis.
nodes <- data.table(
  node_id = c("S1", "S2", "P1a", "P1b", "P2", "sparse", "same_protein", "far", "unknown_group"),
  protein_id = c("query", "site_partner", "p1", "p1", "p2", "p3", "query", "p5", "p6"),
  node_class = c("site", "site", rep("conventional", 7)),
  apex = c(rep(4L, 7), 20L, 4L)
)

nodes[, `:=`(
  identity_id = fifelse(node_id == "unknown_group", NA_character_,
    fifelse(node_class == "site", node_id, protein_id)),
  left = apex - 2L,
  right = apex + 2L
)]

nodes <- nodes[, .(condition = c("WT", "ICP55")), by = names(nodes)]

traces <- nodes[node_id != "far",
  CJ(replicate = c("1", "2", "3"), fraction = 1:7),
  by = .(condition, node_id)]

shape <- c(0, 2, 4, 8, 4, 2, 1)

traces[, intensity := as.numeric(shape[fraction])]

traces[condition == "ICP55" & node_id == "P2" & fraction == 5, intensity := 7]

traces[node_id == "sparse" & (fraction > 3L | replicate == "2"), intensity := NA_real_]

parents <- CJ(condition = c("WT", "ICP55"), protein_id = c("query", "site_partner"),
  replicate = c("1", "2", "3"), fraction = 1:7)

parents[, intensity := c(1, 2, 4, 4, 8, 2, 1)[fraction]]

parents[fraction == 7, intensity := NA_real_]

result <- score_semispecific_network(
  nodes, traces, parents,
  params = list(background_min_proteins = 2L),
  contrast = c("WT", "ICP55")
)

edges <- result$edges

p2 <- edges[condition == "WT" & node_id_a == "S1" & node_id_b == "P2"]

lanes <- result$lane_evidence[condition == "WT" & node_id_a == "S1" & node_id_b == "P2"]

stopifnot(
  nrow(p2) == 1L, p2$status == "evaluable", p2$score == 1, p2$n_evaluable_lanes == 3L,
  all(lanes$n_joint == 7), all(lanes$n_parent_joint_a == 6), p2$parent_delta_a > 0,
  is.na(p2$parent_score_b), all(is.finite(lanes$parent_score_a)),
  p2$background_n == 2L, p2$background_tail_fraction == 1,
  !any(edges$protein_id_a == edges$protein_id_b), !any(edges$node_id_b == "far"),
  all(edges[node_id_b == "sparse", status] == "insufficient_joint_profiles"),
  all(edges[endpoint_class == "site_site", n_parent_lanes_b] == 3L),
  all(edges[endpoint_class == "site_site", background_status] == "insufficient_background"),
  all(is.na(edges[endpoint_class == "site_site", background_tail_fraction])),
  all(edges[endpoint_class == "site_site", background_n_b] == 0L),
  all(edges[endpoint_class != "site_site", background_status_b] == "not_a_site")
)

# Three independently attributed site peaks can be matched at either end of a pair.
three_sites <- copy(nodes)
three_sites[node_id == "P2", `:=`(node_class = "site", identity_id = node_id)]

reciprocal <- score_semispecific_network(three_sites, traces, NULL,
  params = list(background_min_proteins = 1L))$edges

stopifnot(
  all(reciprocal[endpoint_class == "site_site", background_n] == 1L),
  all(reciprocal[endpoint_class == "site_site", background_n_b] == 1L),
  all(is.finite(reciprocal[endpoint_class == "site_site", background_tail_fraction_b]))
)

# Response scaling can leave a conventional partner's shape unchanged despite
# large differences in its measured abundance. Match backgrounds on the latter.
intensity_scale <- copy(traces)

intensity_scale[, source_intensity := intensity]
intensity_scale[node_id == "P2", source_intensity := 1000 * intensity]

scaled <- score_semispecific_network(nodes, intensity_scale, NULL,
  params = list(background_min_proteins = 1L))$edges

stopifnot(
  all(scaled[node_id_a == "S1" & node_id_b == "P2", background_n] == 0L),
  scaled[condition == "WT" & node_id_a == "S1" & node_id_b == "P2", score] == p2$score
)

# Two P1 peaks have indistinguishable registry mappings; a conserved suffix cannot choose one.
deltas <- result$differential

stopifnot(
  !any(deltas$node_id_b_reference %in% c("P1a", "P1b", "unknown_group")),
  deltas[node_id_a_reference == "S1" & node_id_b_reference == "P2", n_paired_lanes] == 3L,
  deltas[node_id_a_reference == "S1" & node_id_b_reference == "P2", median_paired_delta] < 0,
  result$coverage[condition == "WT" & node_id_a == "S2" & endpoint_class == "site_site", n_evaluable] == 1L
)

# Shape agreement in one lane alone and a constant trace both fail.
partial <- copy(traces)

partial[node_id == "P2" & replicate == "2", intensity := 2]

partial[node_id == "P2" & replicate == "3", peak_supported_lane := FALSE]
partial[is.na(peak_supported_lane), peak_supported_lane := TRUE]

mixed <- score_semispecific_network(nodes, partial, NULL)$edges

stopifnot(all(mixed[node_id_b == "P2", n_evaluable_lanes] == 1L))

# Mixed exports carry the site support flag only for sites. Missing conventional
# flags remain eligible, while unknown support on a site stays unavailable.
mixed_flags <- copy(traces)

mixed_flags[, peak_supported_lane := NA]

mixed_flags[node_id == "S1", peak_supported_lane := TRUE]

mixed_result <- score_semispecific_network(nodes, mixed_flags, NULL)

stopifnot(
  all(mixed_result$edges[node_id_a == "S1" & node_id_b == "P2", n_evaluable_lanes] == 3L),
  all(mixed_result$edges[endpoint_class == "site_site", n_evaluable_lanes] == 0L)
)

# Isolated sites remain in the coverage denominator even when no partner can be tested.
isolated <- score_semispecific_network(nodes[node_id == "S1"], traces[node_id == "S1"], NULL)

stopifnot(nrow(isolated$edges) == 0L, nrow(isolated$coverage) == 4L,
  all(isolated$coverage$n_nearby_candidates == 0L))

empty <- score_semispecific_network(nodes[0], traces[0], NULL)

stopifnot(nrow(empty$edges) == 0L, nrow(empty$coverage) == 0L)

cat("PASS: semi-specific network, matched backgrounds, independent parents, and paired deltas.\n")

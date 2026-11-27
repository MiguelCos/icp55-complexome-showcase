#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

main_dir <- normalizePath(file.path(getwd(), "main"), winslash = "/", mustWork = FALSE)
if (!file.exists(file.path(main_dir, "support_scripts", "manhattan_differential.R"))) {
  main_dir <- normalizePath(file.path(getwd(), "..", "main"), winslash = "/", mustWork = FALSE)
}
source(file.path(main_dir, "support_scripts", "manhattan_differential.R"), local = FALSE)

assert_close <- function(observed, expected, tolerance = 1e-10, label = "value") {
  if (length(observed) != length(expected) ||
      any(is.na(observed) != is.na(expected)) ||
      any(abs(observed - expected) > tolerance, na.rm = TRUE)) {
    stop(label, " differed. Observed: ", paste(observed, collapse = ", "),
         "; expected: ", paste(expected, collapse = ", "))
  }
}

samples <- c(paste0("WT_", 1:4), paste0("ICP55_", 1:4))
design <- data.table(
  Sample_name = samples,
  Condition = rep(c("WT", "ICP55"), each = 4L),
  Replicate = rep(1:4, 2L)
)

shape_profiles <- list(
  WT_1 = c(8, 1, 1), WT_2 = c(7, 2, 1),
  WT_3 = c(8, 1.5, 0.5), WT_4 = c(7.5, 1, 1.5),
  ICP55_1 = c(1, 1, 8), ICP55_2 = c(1, 2, 7),
  ICP55_3 = c(0.5, 1.5, 8), ICP55_4 = c(1.5, 1, 7.5)
)

make_traces <- function(sample_id) {
  condition <- design[Sample_name == sample_id, Condition]
  entity_ids <- c("identical", "amplitude", "shape", "all_zero", "missing")
  if (sample_id == "ICP55_4") {
    entity_ids <- setdiff(entity_ids, "missing")
  }
  profile_for <- function(entity_id) {
    switch(
      entity_id,
      identical = c(1, 1, 0),
      amplitude = if (condition == "ICP55") c(2, 4, 2) else c(1, 2, 1),
      shape = shape_profiles[[sample_id]],
      all_zero = c(0, 0, 0),
      missing = c(2, 1, 1)
    )
  }
  profile_matrix <- do.call(rbind, lapply(entity_ids, profile_for))
  trace_dt <- as.data.table(profile_matrix)
  setnames(trace_dt, c("1", "2", "3"))
  trace_dt[, id := entity_ids]
  annotation <- data.table(
    id = entity_ids,
    protein_id = paste0("P_", entity_ids),
    proteoform_id = paste0("PF_", entity_ids)
  )
  one <- list(
    traces = trace_dt,
    trace_type = "peptide",
    trace_annotation = annotation,
    fraction_annotation = data.table(
      id = 1:3,
      condition = condition
    )
  )
  class(one) <- "traces"
  one
}

traces <- lapply(samples, make_traces)
names(traces) <- samples
class(traces) <- "tracesList"

result <- run_manhattan_differential(
  profiles = traces,
  design_matrix = design,
  numerator = "ICP55",
  denominator = "WT",
  level = "peptide",
  expected_replicates_per_condition = 4L,
  keep_pairwise_distances = TRUE
)

summary <- result$summary
stopifnot(nrow(summary) == 5L)
stopifnot(all(summary$method == "manhattan"))
stopifnot(all(summary$contrast == "ICP55.vs.WT"))

complete <- summary[entity_id %in% c("identical", "amplitude", "shape")]
stopifnot(all(complete$n_between_expected == 16L))
stopifnot(all(complete$n_between == 16L))
stopifnot(all(complete$n_within_expected == 12L))
stopifnot(all(complete$n_within == 12L))
stopifnot(all(complete$status == "ok"))
stopifnot(nrow(result$distances) == 5L * 28L)

identical_row <- summary[entity_id == "identical"]
assert_close(identical_row$mean_distance_between, 0, label = "identical between distance")
assert_close(identical_row$mean_distance_within, 0, label = "identical within distance")
assert_close(identical_row$distance_delta, 0, label = "identical distance delta")
assert_close(identical_row$distance_ratio, 1, label = "identical distance ratio")
assert_close(identical_row$log2_distance_ratio, 0, label = "identical log2 distance ratio")
assert_close(identical_row$p_value, 1, label = "identical Welch p-value")

amplitude_row <- summary[entity_id == "amplitude"]
assert_close(amplitude_row$mean_distance_between, 1, label = "paired-max amplitude distance")
assert_close(amplitude_row$p_value, 0, label = "paired-max amplitude p-value")
assert_close(amplitude_row$profile_area_log2FC, 1, label = "paired-max area log2FC")
stopifnot(amplitude_row$profile_normalization == "paired_replicate_max")

shape_distances <- result$distances[entity_id == "shape"]
manual_p <- stats::t.test(
  shape_distances[pair_class == "between", distance],
  shape_distances[pair_class == "within", distance],
  alternative = "two.sided",
  var.equal = FALSE
)$p.value
assert_close(summary[entity_id == "shape", p_value], manual_p, tolerance = 1e-12,
             label = "vectorized Welch p-value")

zero_row <- summary[entity_id == "all_zero"]
stopifnot(zero_row$status == "all_zero_profiles")
stopifnot(!zero_row$included_in_test)
stopifnot(is.na(zero_row$p_value))

missing_row <- summary[entity_id == "missing"]
stopifnot(missing_row$status == "ok_imputed_profile")
stopifnot(missing_row$included_in_test)
stopifnot(missing_row$n_valid_profiles_numerator == 4L)
stopifnot(missing_row$n_between == missing_row$n_between_expected)
stopifnot(is.finite(missing_row$p_value))

# Row order and fraction order must not affect aligned distances.
canonical <- manhattan_traces_to_long(traces, design, level = "peptide")
set.seed(42)
shuffled <- canonical[sample(.N)]
shuffled_result <- manhattan_analyze_long(
  shuffled,
  design_matrix = design,
  numerator = "ICP55",
  denominator = "WT",
  expected_replicates_per_condition = 4L,
  keep_pairwise_distances = FALSE
)$summary
setorder(summary, entity_id)
setorder(shuffled_result, entity_id)
assert_close(summary$mean_distance_between, shuffled_result$mean_distance_between,
             label = "row-order invariant between distance")
assert_close(summary$mean_distance_within, shuffled_result$mean_distance_within,
             label = "row-order invariant within distance")

# A named list is adjusted independently at peptide/proteoform/protein level.
multi <- run_manhattan_differential(
  profiles = list(peptide = canonical, proteoform = canonical, protein = canonical),
  design_matrix = design,
  numerator = "ICP55",
  denominator = "WT",
  expected_replicates_per_condition = 4L,
  keep_pairwise_distances = FALSE
)
stopifnot(identical(sort(unique(multi$summary$differential_level)),
                    c("peptide", "protein", "proteoform")))
for (one_level in unique(multi$summary$differential_level)) {
  rows <- multi$summary[differential_level == one_level]
  expected_bh <- stats::p.adjust(rows$p_value, method = "BH")
  assert_close(rows$p_adjusted, expected_bh, label = paste(one_level, "BH adjustment"))
}

# Generic wide tables use the same adapter and preserve the directional area FC.
wide <- dcast(
  canonical[entity_id == "amplitude"],
  entity_id + protein_id + sample_id + condition ~ fraction,
  value.var = "intensity"
)
wide_result <- run_manhattan_differential(
  profiles = wide,
  design_matrix = design,
  numerator = "ICP55",
  denominator = "WT",
  level = "protein",
  expected_replicates_per_condition = 4L,
  keep_pairwise_distances = FALSE
)$summary
assert_close(wide_result$profile_area_log2FC, 1, label = "wide-table area log2FC")

# Config parsing accepts the nested pipeline form and inherits contrast direction.
cfg <- list(
  conditions = list(control = "WT", treatment = "ICP55"),
  differential_abundance = list(
    manhattan = list(
      enabled = TRUE,
      expected_replicates_per_condition = 4L,
      keep_pairwise_distances = FALSE
    )
  )
)
params <- manhattan_differential_cfg(cfg)
stopifnot(params$enabled)
stopifnot(params$numerator == "ICP55")
stopifnot(params$denominator == "WT")
stopifnot(identical(params$expected_replicates_per_condition, 4L))
stopifnot(!params$keep_pairwise_distances)
stopifnot(params$normalization == "paired_replicate_max")
stopifnot(params$impute_missing_profiles)
stopifnot(params$include_zero_profiles)

cat("Manhattan differential smoke test passed\n")

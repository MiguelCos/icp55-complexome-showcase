suppressPackageStartupMessages(library(data.table))

source("main/support_scripts/pipeline_utils.R")

source("main/support_scripts/proteoform_evidence_qc.R")

make_evidence_input <- function(starts, ends, sequences = letters[1:4], sides = rep("none", 4)) {
  profiles <- data.table(id = letters[1:4], `1` = 1:4, `2` = (1:4) * 3, `3` = (1:4) * 2)

  annotation <- data.table(id = profiles$id, protein_id = "P", proteoform_id = rep(c("P_1", "P_2"), each = 2),
    peptide_sequence = sequences, peptide_start_in_protein = starts, peptide_end_in_protein = ends,
    semi_specific_side = sides, n_proteoforms = 2L)

  structure(list(A = list(traces = profiles, trace_annotation = annotation)), class = "tracesList")
}

cfg <- list(proteoform_evidence_qc = list(mode = "enforce"))

independent <- make_evidence_input(c(1, 20, 40, 60), c(10, 30, 50, 70))

qualified <- apply_proteoform_evidence_qc(independent, cfg, independent, c(A = "Condition A"))

stopifnot(
  all(qualified$groups$partition_supported),
  identical(qualified$traces$A$trace_annotation$proteoform_id, independent$A$trace_annotation$proteoform_id),
  all(qualified$conditions$condition == "Condition A")
)

overlapping <- make_evidence_input(c(1, 40, 2, 3), c(30, 60, 20, 19))

filtered <- apply_proteoform_evidence_qc(overlapping, cfg, overlapping)

stopifnot(
  all(filtered$traces$A$trace_annotation$proteoform_id == "P"),
  identical(filtered$traces$A$traces, overlapping$A$traces),
  all(filtered$traces$A$trace_annotation$candidate_proteoform_id == overlapping$A$trace_annotation$proteoform_id)
)

report_cfg <- list(proteoform_evidence_qc = list(mode = "report_only"))

reported <- apply_proteoform_evidence_qc(overlapping, report_cfg, overlapping)

stopifnot(
  identical(reported$traces$A$trace_annotation$proteoform_id, overlapping$A$trace_annotation$proteoform_id),
  all(reported$groups$evidence_status == "exploratory_peptide_group")
)

# Overlap is allowed for a recurrent neo-boundary with an intact counterpart.
terminal <- make_evidence_input(c(1, 50, 20, 20), c(40, 60, 30, 35), sides = c("none", "none", "N_terminal", "N_terminal"))

terminal_result <- apply_proteoform_evidence_qc(terminal, cfg, terminal)

stopifnot(
  all(terminal_result$groups$partition_supported),
  terminal_result$conditions[candidate_proteoform_id == "P_2", n_recurrent_terminal_boundaries] == 1L
)

# Repeated precursor/modified IDs of one sequence cannot impersonate two peptides.
duplicate <- make_evidence_input(c(1, 20, 40, 40), c(10, 30, 50, 50), c("a", "b", "same", "same"))

duplicate_result <- apply_proteoform_evidence_qc(duplicate, cfg, duplicate)

stopifnot(!any(duplicate_result$groups$partition_supported))

missing <- apply_proteoform_evidence_qc(independent, cfg)

stopifnot(
  !any(missing$groups$partition_supported),
  all(missing$conditions$reason == "measured_support_unavailable")
)

imputed <- data.table::copy(independent)

imputed$A$traces[3:4, c("2", "3") := .(NA_real_, NA_real_)]

imputed_result <- apply_proteoform_evidence_qc(independent, cfg, imputed)

stopifnot(!any(imputed_result$groups$partition_supported))

disabled <- apply_proteoform_evidence_qc(independent, list())

stopifnot(identical(disabled$traces, independent))

stopifnot(identical(
  evidence_apply_membership(independent$A$trace_annotation, disabled$groups),
  independent$A$trace_annotation
))

# Both states of a paired phosphorylation contrast must receive support.
paired <- make_evidence_input(c(1, 20, 1, 20), c(10, 30, 10, 30), c("ASAA", "ATAA", "ASAA", "ATAA"))

paired$A$trace_annotation[, modified_sequence := c("ASAA", "ATAA", "AS(UniMod:21)AA", "AT(UniMod:21)AA")]

paired_result <- apply_proteoform_evidence_qc(paired, cfg, paired)

stopifnot(
  all(paired_result$groups$partition_supported),
  all(paired_result$conditions$n_paired_ptm_sequences == 2L)
)

oxidized <- data.table::copy(paired)

oxidized$A$trace_annotation[, modified_sequence := sub("UniMod:21", "UniMod:35", modified_sequence, fixed = TRUE)]

oxidized_result <- apply_proteoform_evidence_qc(oxidized, cfg, oxidized)

stopifnot(!any(oxidized_result$groups$partition_supported))

set.seed(101L)

random_profiles <- matrix(rnorm(32L * 19L), nrow = 32L, dimnames = list(paste0("id", 1:32), NULL))

random_observed <- matrix(runif(32L * 19L) > 0.4, nrow = 32L, dimnames = dimnames(random_profiles))

random_peptides <- data.table(id = rownames(random_profiles), evidence_sequence = paste0("seq", 1:32),
  measured_fractions = rowSums(random_observed), imputed_signal_fraction = 0)

reference_pairs <- combn(1:32, 2L)

reference_correlations <- apply(reference_pairs, 2L, function(pair) {
  shared <- random_observed[pair[[1L]], ] & random_observed[pair[[2L]], ]

  if (sum(shared) < 3L) return(NA_real_)

  cor(random_profiles[pair[[1L]], shared], random_profiles[pair[[2L]], shared])
})

fast_correlation <- evidence_group_coherence(random_peptides,
  list(profiles = random_profiles, observed = random_observed), proteoform_evidence_qc_cfg(cfg))

stopifnot(isTRUE(all.equal(fast_correlation, median(reference_correlations, na.rm = TRUE), tolerance = 1e-14)))

cat("PASS: independent regions, nested variants, terminal rescue, duplicate sequences, missing support, imputation, report-only and disabled modes.\n")

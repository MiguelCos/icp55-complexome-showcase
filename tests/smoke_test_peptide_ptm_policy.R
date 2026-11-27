library(data.table)
suppressPackageStartupMessages(library(CCprofiler))
source("main/support_scripts/pipeline_stages.R")

params <- list(
  ptm_policy = list(biological_unimod_ids = 21L, pool_unimod_ids = 35L),
  representative_peptide_selection = list(mode = "biology_aware")
)
policy <- peptide_ptm_policy(params)
stopifnot(identical(policy$interest, "21"), identical(policy$pool, "35"))

empty <- params
empty$ptm_policy$biological_unimod_ids <- list()
stopifnot(identical(peptide_ptm_policy(empty)$interest, character()))
stopifnot(is.null(peptide_ptm_policy(list())$interest))

invalid <- params
invalid$ptm_policy$pool_unimod_ids <- 21L
stopifnot(inherits(try(peptide_ptm_policy(invalid), silent = TRUE), "try-error"))

for (engine in c("FragPipe", "DIA-NN")) {
  ids <- if (engine == "FragPipe") {
    c("MSSK", "M[147]SSK", "MS[167]SK", "M[147]S[167]SK", "MSS[167]K")
  } else {
    c("MSSK", "M(UniMod:35)SSK", "MS(UniMod:21)SK", "M(UniMod:35)S(UniMod:21)SK", "MSS(UniMod:21)K")
  }
  assigned <- if (engine == "FragPipe") {
    c("", "1M(15.9949)", "2S(79.9663)", "1M(15.9949), 2S(79.9663)", "3S(79.9663)")
  } else {
    rep(NA_character_, length(ids))
  }

  search <- data.table(
    source_engine = engine,
    protein_id = "P1",
    peptide_sequence = "MSSK",
    peptide_id = ids,
    modified_sequence = ids,
    peptide_feature_id = paste("P1", ids, sep = "|"),
    assigned_modifications = assigned,
    intensity = c(100, 30, 70, 11, 19),
    filename = "laneA_fraction1",
    q_value = 0.001
  )
  second_lane <- copy(search[2L])
  second_lane[, filename := "laneB_fraction1"]
  search <- rbind(search, second_lane)

  boundaries <- unique(search[, .(peptide_feature_id)])
  boundaries[, c("peptide_start_in_protein", "peptide_end_in_protein") := list(10L, 13L)]

  ptms <- extract_search_ptms(search, cfg = params)$ptms
  membership <- peptide_pool_membership(search, ptms, policy$pool, boundaries)
  search[membership, on = "peptide_feature_id", analysis_peptide_id := i.analysis_peptide_id]

  quantified <- pcp_from_standardized_search(search)
  stopifnot(
    quantified[filename == "laneA_fraction1" & peptide_id == ids[1], intensity] == 130,
    quantified[filename == "laneA_fraction1" & peptide_id == ids[3], intensity] == 81,
    quantified[peptide_id == ids[5], intensity] == 19,
    quantified[filename == "laneB_fraction1", intensity] == 30,
    nrow(quantified) == 4L, identical(search$peptide_id, c(ids, ids[2]))
  )

  boundaries[peptide_feature_id == paste("P1", ids[2], sep = "|"), peptide_start_in_protein := NA_integer_]
  unmapped <- peptide_pool_membership(search, ptms, policy$pool, boundaries)
  stopifnot(unmapped[peptide_id == ids[2], analysis_peptide_id] == ids[2])

  ann <- join_ptms_to_peptides(unique(search[, .(peptide_feature_id, peptide_id)]), ptms)
  protected <- ann[has_interest_ptm(identified_unimod_ids, policy$interest), peptide_id]
  stopifnot(setequal(protected, ids[3:5]))

  native <- import_from_diann_single_sample(
    data = search[filename == "laneA_fraction1", .(filename, protein_id, peptide_id, Intensity = intensity)],
    annotation_table = data.table(filename = "laneA_fraction1", fraction_number = 1L),
    verbose = FALSE
  )
  native$trace_annotation[ann, on = .(id = peptide_id), identified_unimod_ids := i.identified_unimod_ids]
  native$trace_annotation[, c("PeptidePositionStart", "PeptidePositionEnd") := list(10L, 13L)]
  native$trace_annotation[, is_semi_specific := id == ids[2]]
  selected <- summarize_alternative_peptide_sequences_safe(
    native, mode = "biology_aware", biological_unimod_ids = policy$interest, verbose = FALSE
  )
  reasons <- selected$trace_annotation
  stopifnot(
    setequal(reasons[representative_protection_reason == "biological_ptm", id], ids[3:5]),
    identical(reasons[representative_protection_reason == "semi_specific_peptide", id], ids[2])
  )

  marker_rows <- data.table(
    evidence_start = 10L, evidence_end = 13L, evidence_side = "none",
    evidence_sequence = "MSSK", evidence_modified = ids[3], identified_unimod_ids = "21"
  )
  counterpart <- copy(marker_rows)
  counterpart[, c("evidence_modified", "identified_unimod_ids") := list(ids[2], "35")]
  markers <- evidence_marker_support(marker_rows, counterpart, proteoform_evidence_qc_cfg(params))
  stopifnot(markers$n_paired_ptm_sequences == 1L)
}
fraction <- fread("tests/fixtures/v0_1_contract_benchmark/input/fraction_annotation.tsv")[1]
params$fragpipe <- list(filename_extract_regex = ".+")
params$paths$fragpipe_psm_tsv <- tempfile()
psms <- data.table(
  Spectrum = paste0(fraction$filename, ".1"), Peptide = "MSSK", Intensity = c(100, 30),
  `Protein ID` = "P1", `Assigned Modifications` = c("", "1M(15.9949)")
)
adapted <- standardize_fragpipe_psm(psms, params, fraction, verbose = FALSE)
stopifnot(uniqueN(adapted$peptide_id) == 2L, sum(adapted$intensity) == 130)

# Verify omitted versus explicitly empty lists survive loading a real YAML recipe.
recipe <- tempfile(fileext = ".yaml")
writeLines("project: {id: old}", recipe)
stopifnot(is.null(peptide_ptm_policy(load_pipeline_config(recipe))$interest))
writeLines("ptm_policy: {biological_unimod_ids: []}", recipe)
stopifnot(identical(peptide_ptm_policy(load_pipeline_config(recipe))$interest, character()))

cat("PASS: engine-specific PTM identification, interest, pooling, localization, lane separation and paired evidence.\n")

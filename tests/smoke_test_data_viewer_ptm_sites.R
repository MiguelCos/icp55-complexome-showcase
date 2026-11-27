#!/usr/bin/env Rscript

if (!requireNamespace("data.table", quietly = TRUE)) {
  cat("data_viewer_ptm_sites_smoke_skipped missing package: data.table\n")
  quit(save = "no", status = 0L)
}

main_dir <- normalizePath(file.path(getwd(), "main"), winslash = "/", mustWork = TRUE)
options(standard_pipeline.main_dir = main_dir)
source(file.path(main_dir, "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(getwd(), "data_viewer", "R", "exporter.R"), local = FALSE)

reference_text <- paste(
  'MOD_RES 2; /note=""N-acetylalanine""; /evidence=""ECO:0000269|Ref.7"";',
  'MOD_RES 12; /note=""Phosphoserine""; /evidence=""ECO:0007744|PubMed:1"";',
  'MOD_RES 12; /note=""N6-acetyllysine""; /evidence=""ECO:0007744|PubMed:2""',
  sep = " ; "
)
peptides <- data.table::data.table(
  protein_id = rep("P1", 10L),
  entity_key = paste0("peptide::p", seq_len(10L)),
  peptide_id = paste0("p", seq_len(10L)),
  start = c(10L, 30L, 40L, 50L, 60L, 70L, 80L, 90L, 100L, 110L),
  end = c(20L, 39L, 49L, 59L, 66L, 74L, 83L, 93L, 103L, 112L),
  modified_sequence = c(
    "ABCDEFGHIJK[Nterm:Acetyl]",
    "AAS[Phospho]DEFGHI",
    "ABCDEFGHIJ[Other]",
    "ABCDEFGHIJ[Other]",
    "PEPTIDE[Nterm:Acetyl]",
    "AS[Phospho]DF",
    "AC[Carbamidomethyl]DK",
    "Q[pyro-Glu]PEP",
    "M[Oxidation]PEP",
    "PEP[Cterm:Amidated]"
  ),
  identified_ptm_summary = c(
    "Acetyl (UniMod:1) N-term1",
    "Phospho (UniMod:21) S3",
    "Other modification @44",
    "Other modification @pep2",
    rep("", 6L)
  ),
  identified_ptm_class = c("other", "phospho", "other", "other", rep("", 6L)),
  reference_uniprot_modification_sites = reference_text,
  reference_uniprot_modification_classes = "other;phospho"
)

identified <- data_viewer_extract_site_rows(
  peptides,
  "identified_ptm_summary",
  "identified",
  "identified_ptm_class"
)
stopifnot(
  nrow(identified) == 4L,
  identical(identified$site_position, c(10L, 32L, 44L, 51L)),
  identical(identified$site_label, c("N-term1", "S3", "@44", "@pep2")),
  identical(identified$ptm_class, c("other", "phospho", "other", "other")),
  !any(identified$site_label == "m1")
)

reference <- data_viewer_extract_site_rows(
  peptides,
  "reference_uniprot_modification_sites",
  "reference",
  "reference_uniprot_modification_classes"
)
stopifnot(
  nrow(reference) == 30L,
  identical(unique(reference$site_position), c(2L, 12L)),
  identical(unique(reference[site_position == 2L]$ptm_class), "other"),
  identical(sort(unique(reference[site_position == 12L]$ptm_class)), c("other", "phospho")),
  all(!grepl("Phosphoserine", reference[site_position == 2L]$annotation, fixed = TRUE)),
  all(!grepl("N-acetylalanine", reference[site_position == 12L]$annotation, fixed = TRUE))
)

fallback <- data_viewer_extract_modified_sequence_sites(peptides[5:10])
stopifnot(
  nrow(fallback) == 4L,
  identical(fallback$site_position, c(60L, 71L, 100L, 112L)),
  identical(fallback$site_label, c("N-term1", "S2", "M1", "C-term3")),
  identical(fallback$ptm_class, c("other", "phospho", "other", "other")),
  identical(fallback$annotation, c(
    "modified_sequence:[Nterm:Acetyl]",
    "modified_sequence:[Phospho]",
    "modified_sequence:[Oxidation]",
    "modified_sequence:[Cterm:Amidated]"
  )),
  !any(fallback$peptide_id %in% c("p7", "p8"))
)

prepared <- data_viewer_prepare_ptm_sites(peptides, list(data_viewer = list(input = list())))
identified_prepared <- prepared[source == "identified"]
reference_prepared <- prepared[source == "reference"]
stopifnot(
  nrow(identified_prepared) == 8L,
  identical(identified_prepared$site_position, c(10L, 32L, 44L, 51L, 60L, 71L, 100L, 112L)),
  nrow(reference_prepared) == 2L,
  !any(nzchar(reference_prepared$entity_key)),
  !any(nzchar(reference_prepared$peptide_id)),
  identical(reference_prepared[site_position == 2L]$ptm_class, "other"),
  identical(reference_prepared[site_position == 12L]$ptm_class, "phospho")
)

cat("data_viewer_ptm_sites_smoke_ok identified=8 reference=2 ignored=2\n")

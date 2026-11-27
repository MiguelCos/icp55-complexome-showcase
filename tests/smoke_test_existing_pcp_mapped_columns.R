#!/usr/bin/env Rscript

main_dir <- normalizePath(file.path(getwd(), "main"), winslash = "/", mustWork = FALSE)
if (!file.exists(file.path(main_dir, "support_scripts", "pipeline_utils.R"))) {
  main_dir <- normalizePath(file.path(getwd(), "..", "main"), winslash = "/", mustWork = FALSE)
}
options(standard_pipeline.main_dir = main_dir)

source(file.path(main_dir, "support_scripts", "pipeline_stages.R"), local = FALSE)

cfg <- list(
  existing_pcp = list(
    protein_id_column = "protein",
    peptide_id_column = "nterm_modif_peptide",
    filename_column = "sample_name",
    intensity_column = "abundance",
    peptide_sequence_column = "peptide"
  ),
  input = list(files = list(existing_pcp = "legacy_existing_pcp.tsv")),
  paths = list(existing_pcp = "legacy_existing_pcp.tsv")
)

annotation <- data.table::data.table(
  filename = c("sample_a", "sample_b"),
  fraction_number = c(1L, 2L),
  condition = c("treated", "treated"),
  replicate = c(1L, 1L)
)

legacy_pcp <- data.table::data.table(
  protein = c("sp|P1|P1_HUMAN", "sp|P2|P2_HUMAN"),
  nterm_modif_peptide = c("Acetyl_PEPTIDE", "n_OTHERPEP"),
  peptide = c("PEPTIDE", "OTHERPEP"),
  sample_name = c("sample_a", "sample_b"),
  abundance = c(10, 20)
)

standardized <- standardize_existing_pcp(
  pcp_dt = legacy_pcp,
  cfg = cfg,
  annotation_dt = annotation,
  verbose = FALSE
)

stopifnot(nrow(standardized) == 2L)
stopifnot(all(c("protein_id", "peptide_id", "filename", "intensity") %in% names(standardized)))
stopifnot(identical(sort(unique(standardized$protein_id)), c("P1", "P2")))
stopifnot(identical(standardized[peptide_id == "Acetyl_PEPTIDE"]$peptide_sequence, "PEPTIDE"))
stopifnot(identical(standardized[peptide_id == "Acetyl_PEPTIDE"]$peptide_feature_id, "P1|Acetyl_PEPTIDE"))

optional_trace <- data.table::data.table(
  protein = "P1",
  nterm_modif_peptide = "Acetyl_PEPTIDE",
  specificity = "semi_Nterm",
  uniprot_processing_type = "INIT_MET"
)

trace_annotation <- trace_annotation_from_search(standardized, optional_trace)

stopifnot(nrow(trace_annotation) == 2L)
stopifnot("specificity" %in% names(trace_annotation))
stopifnot(identical(trace_annotation[peptide_id == "Acetyl_PEPTIDE"]$specificity, "semi_Nterm"))
stopifnot(is.na(trace_annotation[peptide_id == "n_OTHERPEP"]$specificity))

if (requireNamespace("arrow", quietly = TRUE)) {
  parquet_path <- tempfile(fileext = ".parquet")
  arrow::write_parquet(
    data.frame(
      Run = "sample_a",
      Modified.Sequence = "PEPTIDE",
      Stripped.Sequence = "PEPTIDE",
      Precursor.Charge = 2L,
      Protein.Ids = "P1",
      Precursor.Quantity = 123,
      Q.Value = 0.001,
      Decoy = 0L,
      Genes = "GENE1",
      Extra.Report.Column = "not_needed",
      check.names = FALSE
    ),
    parquet_path
  )

  cfg_diann <- list(
    input = list(files = list(diann_report = parquet_path)),
    paths = list(diann_report_parquet = parquet_path),
    conversion = list(
      intensity_column = "Precursor.Quantity",
      q_value_column = "Q.Value"
    )
  )
  diann_subset <- read_diann_report_table(cfg_diann, "diann_report_parquet")
  stopifnot("Genes" %in% names(diann_subset))
  stopifnot(!"Extra.Report.Column" %in% names(diann_subset))
}

cat("existing_pcp mapped-column and DIA-NN column-selection smoke test passed\n")

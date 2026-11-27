main_dir <- normalizePath(file.path(getwd(), "main"), winslash = "/", mustWork = FALSE)
if (!file.exists(file.path(main_dir, "support_scripts", "pipeline_utils.R"))) {
  main_dir <- normalizePath(file.path(getwd(), "..", "main"), winslash = "/", mustWork = FALSE)
}
options(standard_pipeline.main_dir = main_dir)

source(file.path(main_dir, "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(main_dir, "support_scripts", "ptm_annotation.R"), local = FALSE)
source(file.path(main_dir, "support_scripts", "uniprot_feature_annotation.R"), local = FALSE)

config_path <- file.path(
  dirname(main_dir),
  "test_project_folders",
  "test_aw001_fragpipe",
  "pipeline_config_aw001_fragpipe_biology_main.yaml"
)
cfg <- load_pipeline_config(config_path)

stopifnot(identical(isTRUE((cfg$orthology %||% list())$enabled), FALSE))
stopifnot(identical(isTRUE((cfg$known_complexes %||% list())$enabled), FALSE))
stopifnot(identical(isTRUE((cfg$complex_classifier %||% list())$enabled), FALSE))
stopifnot(identical(isTRUE((cfg$interaction_scoring %||% list())$enabled), TRUE))

toy_search <- data.table::data.table(
  peptide_feature_id = "pep1|P05429",
  peptide_id = "pep1",
  peptide_sequence = "MPEPTIDE",
  modified_sequence = "M[+15.9949]PEPTIDE",
  protein_id = "P05429",
  gene_name = "psbB",
  source_engine = "fragpipe_psm",
  raw_file = "toy.raw",
  run_name = "toy",
  raw_fraction_id = "F01",
  standardized_fraction_id = "1",
  assigned_modifications = "1M(15.9949)",
  peptide_start_in_protein = 1
)
ptm_result <- extract_search_ptms(toy_search, cfg)
validate_ptm_annotation_contract(ptm_result$ptms)
stopifnot(nrow(ptm_result$ptms) == 1)

toy_uniprot <- data.table::data.table(
  Entry = "P05429",
  `Gene Names` = "psbB slr0906",
  `Modified residue` = "MOD_RES 1; /note=\"N-formylmethionine\"",
  `Signal peptide` = "",
  Chain = "CHAIN 2..507; /note=\"Photosystem II CP47 reaction center protein\""
)
features <- standardize_uniprot_features(toy_uniprot, cfg)
peptide_features <- annotate_peptides_with_uniprot_features(toy_search, features, toy_uniprot)
validate_uniprot_feature_contract(features, peptide_features)
stopifnot(nrow(features) >= 1)
stopifnot(nrow(peptide_features) == 1)

cat("biology-main smoke test passed\n")

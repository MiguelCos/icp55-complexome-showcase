main_dir_local <- getOption("standard_pipeline.main_dir", default = NULL)

if (is.null(main_dir_local) || !file.exists(file.path(main_dir_local, "support_scripts", "pipeline_utils.R"))) {
  candidates <- c(
    getwd(),
    file.path(getwd(), "main"),
    file.path(getwd(), ".."),
    file.path(getwd(), "..", "main")
  )
  for (candidate in unique(candidates)) {
    normalized <- normalizePath(candidate, winslash = "/", mustWork = FALSE)
    if (file.exists(file.path(normalized, "support_scripts", "pipeline_utils.R"))) {
      main_dir_local <- normalized
      break
    }
  }
}

if (is.null(main_dir_local)) {
  stop("Could not locate standardized pipeline support scripts.")
}

options(standard_pipeline.main_dir = main_dir_local)
source(file.path(main_dir_local, 'support_scripts', 'science/preparation/ptm_annotation.R'), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "output_contracts.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "science/preparation/preparation_qc.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "cache_manifest.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "science/calibration/fraction_exclusion.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "science/preparation/terminer_annotation.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "science/preparation/search_to_pcp.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "science/preparation/protein_filtering.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "science/evidence_qualification/proteoform_strict_filtering.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "science/evidence_qualification/proteoform_evidence_qc.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "science/migration_features/condition_feature_calling.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "science/networks/interaction_feature_scoring.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "science/differential/manhattan_differential.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "science/differential/differential_abundance.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "minimal_viewer.R"), local = FALSE)
source(file.path(main_dir_local, "support_scripts", "data_viewer.R"), local = FALSE)

stage_module_files <- c(
  "helpers/table_io.R",
  "science/preparation/search_inputs.R",
  "science/calibration/native_calibration.R",
  "science/peptide_group_discovery/native_peptides.R",
  "pipeline/stages/prepare_data.R",
  "pipeline/stages/normalization.R",
  "pipeline/stages/trace_processing.R",
  "pipeline/stages/proteoform_calling.R",
  "pipeline/stages/export_and_viewer.R",
  "pipeline/stages/network_and_differential.R",
  "science/migration_features/cleavage_inventory.R",
  "science/migration_features/cleavage_identification.R",
  "science/differential/cleavage_amounts.R",
  "science/networks/semispecific_reference_profiles.R",
  "pipeline/semispecific_network_inputs.R",
  "science/migration_features/semispecific_peaks.R",
  "science/networks/semispecific_network.R",
  "science/evidence_qualification/cleavage_feature_evidence.R",
  "pipeline/stages/cleavage_evidence_tables.R",
  "pipeline/stages/cleavage_migration.R",
  "pipeline/registry.R",
  "calibration_first_pass.R",
  "analysis_focus_integration.R"
)

for (module in stage_module_files) {
  source(file.path(main_dir_local, "support_scripts", module), local = FALSE)
}

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
})

utility_module_files <- c(
  "helpers/files_and_values.R",
  "pipeline/config_and_artifacts.R",
  "science/peptide_group_discovery/shared_membership.R",
  "science/preparation/import_and_annotation.R",
  "science/preparation/peptide_ptm_policy.R",
  "science/peptide_group_discovery/representative_peptides.R",
  "science/migration_features/feature_confidence.R",
  "science/evidence_qualification/entity_relevance.R",
  "science/abundance/protein_abundance.R"
)

local({
  frames <- rev(sys.frames())
  source_paths <- vapply(frames, function(frame) {
    path <- frame$ofile
    if (is.character(path) && length(path) == 1L) path else ""
  }, character(1))
  matches <- source_paths[basename(source_paths) == "pipeline_utils.R"]
  support_dir <- if (length(matches)) {
    dirname(normalizePath(matches[[1L]], mustWork = TRUE))
  } else {
    file.path(getOption("standard_pipeline.main_dir", file.path(getwd(), "main")), "support_scripts")
  }
  target <- parent.env(environment())
  for (module in utility_module_files) {
    sys.source(file.path(support_dir, module), envir = target)
  }
})

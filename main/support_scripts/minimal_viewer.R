# Compatibility shim for the retired standalone minimal-viewer generator.
# Its implementation is retained as a legacy adapter beside the canonical
# standardized viewer source.
.data_viewer_repo_root <- dirname(normalizePath(
  getOption("standard_pipeline.main_dir", default = file.path(getwd(), "main")),
  winslash = "/", mustWork = FALSE
))
source(file.path(.data_viewer_repo_root, "data_viewer", "R", "legacy_minimal_adapter.R"), local = FALSE)
rm(.data_viewer_repo_root)

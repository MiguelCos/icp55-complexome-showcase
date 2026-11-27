# Compatibility shim: the canonical standardized-viewer exporter lives under
# data_viewer/ with the browser source it exports.
.data_viewer_repo_root <- dirname(normalizePath(
  getOption("standard_pipeline.main_dir", default = file.path(getwd(), "main")),
  winslash = "/", mustWork = FALSE
))
source(file.path(.data_viewer_repo_root, "data_viewer", "R", "exporter.R"), local = FALSE)
source(file.path(.data_viewer_repo_root, "data_viewer", "R", "portal_schema.R"), local = FALSE)
source(file.path(.data_viewer_repo_root, "data_viewer", "R", "portal_exporter.R"), local = FALSE)
rm(.data_viewer_repo_root)

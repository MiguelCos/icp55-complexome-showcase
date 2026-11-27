local({
  frames <- rev(sys.frames())
  source_paths <- vapply(frames, function(frame) {
    path <- frame$ofile
    if (is.character(path) && length(path) == 1L) path else ""
  }, character(1))
  matches <- source_paths[basename(source_paths) == "condition_feature_calling.R"]
  support_dir <- if (length(matches)) {
    dirname(normalizePath(matches[[1L]], mustWork = TRUE))
  } else {
    file.path(getOption("standard_pipeline.main_dir", file.path(getwd(), "main")), "support_scripts")
  }
  target <- parent.env(environment())
  sys.source(file.path(support_dir, "science/migration_features/condition_feature_calling.R"), envir = target)
})

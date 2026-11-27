stage_cache_manifest_path <- function(cfg, stage_name) {
  file.path(cfg$cache$path_abs, paste0(stage_name, "_cache_manifest.rds"))
}

hash_serialized_object <- function(object) {
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(object, tmp)
  unname(tools::md5sum(tmp))
}

file_manifest_entry <- function(path, hash_file = FALSE, max_hash_size_mb = Inf) {
  path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  exists <- file.exists(path)
  info <- if (exists) file.info(path) else NULL
  size <- if (exists) as.numeric(info$size) else NA_real_
  can_hash <- isTRUE(hash_file) &&
    exists &&
    isTRUE(info$isdir == FALSE) &&
    (is.infinite(max_hash_size_mb) || is.na(size) || size <= max_hash_size_mb * 1024^2)

  list(
    path = path,
    exists = exists,
    modified_time = if (exists) as.character(info$mtime) else NA_character_,
    size = size,
    md5 = if (can_hash) unname(tools::md5sum(path)) else NA_character_
  )
}

build_stage_cache_manifest <- function(cfg,
                                       stage_name,
                                       stage_version,
                                       input_paths = character(0),
                                       output_keys = character(0),
                                       relevant_config = NULL,
                                       source_files = character(0),
                                       include_session = FALSE) {
  input_paths <- unique(input_paths[!is.na(input_paths) & nzchar(input_paths)])
  source_files <- unique(source_files[!is.na(source_files) & nzchar(source_files)])
  support_dir <- file.path(cfg$main_dir, "support_scripts")
  if ("pipeline_stages.R" %in% basename(source_files)) {
    source_files <- unique(c(
      source_files,
      file.path(support_dir, c(utility_module_files, stage_module_files))
    ))
  }
  scientific_sources <- list.files(
    file.path(support_dir, "science"),
    pattern = "[.]R$",
    recursive = TRUE,
    full.names = TRUE
  )
  source_files <- unique(c(source_files, scientific_sources[basename(scientific_sources) %in% basename(source_files)]))

  hash_input_files <- isTRUE(cfg$cache$hash_input_files %||% FALSE)
  hash_source_files <- isTRUE(cfg$cache$hash_source_files %||% TRUE)
  max_hash_size_mb <- as.numeric(cfg$cache$max_hash_size_mb %||% 50)

  manifest <- list(
    stage_name = stage_name,
    stage_version = stage_version,
    input_files = lapply(input_paths, file_manifest_entry, hash_file = hash_input_files, max_hash_size_mb = max_hash_size_mb),
    output_artifact_paths = vapply(output_keys, function(key) artifact_file(cfg, key), character(1)),
    config_path = cfg$config_path,
    config_hash = if (!is.null(cfg$config_path) && file.exists(cfg$config_path)) unname(tools::md5sum(cfg$config_path)) else NA_character_,
    strict_full_config_hash = isTRUE(cfg$cache$strict_full_config_hash %||% FALSE),
    relevant_config_hash = hash_serialized_object(relevant_config %||% list()),
    source_files = lapply(source_files, file_manifest_entry, hash_file = hash_source_files, max_hash_size_mb = max_hash_size_mb),
    created_at = as.character(Sys.time())
  )

  if (isTRUE(include_session)) {
    manifest$session_info <- capture.output(sessionInfo())
  }

  manifest
}

cache_manifest_differences <- function(old, new) {
  reasons <- character(0)

  if (is.null(old)) {
    return("cache manifest is missing")
  }

  if (!identical(old$stage_version, new$stage_version)) {
    reasons <- c(reasons, "stage version changed")
  }

  if (isTRUE(new$strict_full_config_hash) && !identical(old$config_hash, new$config_hash)) {
    reasons <- c(reasons, "config file changed")
  }

  if (!identical(old$relevant_config_hash, new$relevant_config_hash)) {
    reasons <- c(reasons, "relevant config section changed")
  }

  file_manifest_changed <- function(old_files, new_files) {
    old_by_path <- setNames(old_files, vapply(old_files, function(entry) entry$path %||% "", character(1)))
    for (new_entry in new_files) {
      old_entry <- old_by_path[[new_entry$path %||% ""]]
      if (is.null(old_entry)) {
        return(TRUE)
      }
      comparable_old <- old_entry
      comparable_new <- new_entry
      if (is.na(comparable_new$md5)) {
        comparable_old$md5 <- NA_character_
      }
      if (!identical(comparable_old, comparable_new)) {
        return(TRUE)
      }
    }
    FALSE
  }

  if (file_manifest_changed(old$input_files, new$input_files)) {
    reasons <- c(reasons, "input file metadata changed")
  }

  if (file_manifest_changed(old$source_files, new$source_files)) {
    reasons <- c(reasons, "source script metadata changed")
  }

  unique(reasons)
}

stage_cache_is_valid <- function(cfg,
                                 stage_name,
                                 stage_version,
                                 input_paths = character(0),
                                 output_keys = character(0),
                                 relevant_config = NULL,
                                 source_files = character(0),
                                 force = FALSE) {
  manifest_path <- stage_cache_manifest_path(cfg, stage_name)
  expected <- build_stage_cache_manifest(
    cfg = cfg,
    stage_name = stage_name,
    stage_version = stage_version,
    input_paths = input_paths,
    output_keys = output_keys,
    relevant_config = relevant_config,
    source_files = source_files,
    include_session = FALSE
  )

  outputs_exist <- all(vapply(
    output_keys,
    function(key) !is.null(artifact_file(cfg, key, must_exist = TRUE)),
    logical(1)
  ))

  if (!isTRUE(cfg$cache$enabled) || isTRUE(force) || isTRUE(cfg$cache$force) || isTRUE(cfg$cache$force_recompute)) {
    return(list(valid = FALSE, manifest = expected, manifest_path = manifest_path, reason = "force/cache disabled"))
  }

  if (!outputs_exist) {
    return(list(valid = FALSE, manifest = expected, manifest_path = manifest_path, reason = "one or more output artifacts are missing"))
  }

  if (!file.exists(manifest_path)) {
    if (!identical(cfg$cache$policy %||% "strict", "strict")) {
      return(list(valid = TRUE, manifest = expected, manifest_path = manifest_path, reason = "legacy cache without manifest"))
    }
    return(list(valid = FALSE, manifest = expected, manifest_path = manifest_path, reason = "cache manifest is missing"))
  }

  old <- readRDS(manifest_path)
  differences <- cache_manifest_differences(old, expected)

  if (length(differences) > 0) {
    return(list(valid = FALSE, manifest = expected, manifest_path = manifest_path, reason = paste(differences, collapse = "; ")))
  }

  list(valid = TRUE, manifest = expected, manifest_path = manifest_path, reason = "manifest matched")
}

write_stage_cache_manifest <- function(cfg, manifest, manifest_path = NULL) {
  manifest_path <- manifest_path %||% stage_cache_manifest_path(cfg, manifest$stage_name)
  ensure_dir_path(dirname(manifest_path))
  manifest$created_at <- as.character(Sys.time())
  if (isTRUE(cfg$cache$debug_manifest %||% FALSE) || isTRUE(cfg$cache$include_session_info %||% FALSE)) {
    manifest$session_info <- capture.output(sessionInfo())
  }
  saveRDS(manifest, manifest_path)
  manifest_path
}

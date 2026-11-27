#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
script_arg <- script_arg[grepl("^--file=", script_arg)]
script_file <- if (length(script_arg)) {
  normalizePath(sub("^--file=", "", script_arg[[1L]]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath("tests/smoke_test_artifact_integrity.R", winslash = "/", mustWork = TRUE)
}
repo_dir <- dirname(dirname(script_file))

source(file.path(repo_dir, "R", "constants.R"))
source(file.path(repo_dir, "R", "runtime.R"))
source(file.path(repo_dir, "R", "config.R"))
source(file.path(repo_dir, "R", "provenance.R"))

project_root <- tempfile("complexome-artifact-integrity-")
dir.create(file.path(project_root, "data", "output"), recursive = TRUE)
dir.create(file.path(project_root, "reports"), recursive = TRUE)

config_path <- file.path(project_root, "pipeline_config.yaml")
yaml::write_yaml(
  list(
    root_dir = project_root,
    input = list(mode = "existing_pcp"),
    paths = list(output_dir = "data/output", reports_dir = "reports")
  ),
  config_path
)
utils::write.table(
  data.frame(output_key = "wide_profile_matrix", required = TRUE),
  file.path(project_root, "reports", "analysis_focus_expected_outputs.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

artifact_path <- file.path(project_root, "data", "output", "profiles.tsv")
manifest_path <- file.path(project_root, "reports", "run_artifact_manifest.json")
original_bytes <- charToRaw("Viewer_ID\tF1\nP1\t10\n")
writeBin(original_bytes, artifact_path)

artifact_entry <- function(relative_path = "data/output/profiles.tsv", path = artifact_path) {
  list(
    semantic_key = "wide_profile_matrix",
    relative_path = relative_path,
    media_type = "text/tab-separated-values",
    size_bytes = unname(file.info(path)$size),
    sha256 = digest::digest(file = path, algo = "sha256", serialize = FALSE)
  )
}

write_manifest <- function(entry) {
  invisible(.complexome_write_json(
    list(schema_version = "complexome-run-artifacts-v1", artifacts = list(entry)),
    manifest_path
  ))
}

issue_codes <- function(result) {
  vapply(result$integrity_issues, function(issue) issue$code, character(1))
}

message("[1/6] Matching size and SHA-256 validate")
entry <- artifact_entry()
write_manifest(entry)
result <- complexome_validate_artifacts(config_path, manifest_path)
stopifnot(
  isTRUE(result$valid),
  !length(result$missing),
  !length(result$integrity_issues),
  identical(result$checked_artifacts[[1L]]$status, "ok")
)

message("[2/6] Same-size content corruption is detected by SHA-256")
corrupt_bytes <- original_bytes
corrupt_bytes[[length(corrupt_bytes) - 1L]] <- as.raw(
  bitwXor(as.integer(corrupt_bytes[[length(corrupt_bytes) - 1L]]), 1L)
)
writeBin(corrupt_bytes, artifact_path)
result <- complexome_validate_artifacts(config_path, manifest_path)
stopifnot(
  !isTRUE(result$valid),
  "sha256_mismatch" %in% issue_codes(result),
  !"size_mismatch" %in% issue_codes(result)
)

message("[3/6] Size mismatch and a missing file are detected")
writeBin(c(original_bytes, charToRaw("x")), artifact_path)
result <- complexome_validate_artifacts(config_path, manifest_path)
stopifnot(!isTRUE(result$valid), "size_mismatch" %in% issue_codes(result))
unlink(artifact_path)
result <- complexome_validate_artifacts(config_path, manifest_path)
stopifnot(!isTRUE(result$valid), "missing_file" %in% issue_codes(result))

message("[4/6] Parent traversal and absolute paths are rejected without opening them")
outside_path <- tempfile("complexome-outside-artifact-")
writeBin(original_bytes, outside_path)
outside_entry <- artifact_entry(
  relative_path = file.path("..", basename(outside_path)),
  path = outside_path
)
write_manifest(outside_entry)
result <- complexome_validate_artifacts(config_path, manifest_path)
stopifnot(!isTRUE(result$valid), "unsafe_path" %in% issue_codes(result))

outside_entry$relative_path <- normalizePath(outside_path, winslash = "/", mustWork = TRUE)
write_manifest(outside_entry)
result <- complexome_validate_artifacts(config_path, manifest_path)
stopifnot(!isTRUE(result$valid), "unsafe_path" %in% issue_codes(result))

message("[5/6] A relative symlink resolving outside the project is rejected")
link_path <- file.path(project_root, "data", "output", "linked.tsv")
if (isTRUE(file.symlink(outside_path, link_path))) {
  write_manifest(artifact_entry("data/output/linked.tsv", outside_path))
  result <- complexome_validate_artifacts(config_path, manifest_path)
  stopifnot(!isTRUE(result$valid), "unsafe_path" %in% issue_codes(result))
}
unlink(link_path)

message("[6/6] Regenerating a manifest does not add a self-referential entry")
generated_artifact_path <- file.path(
  project_root,
  "data",
  "output",
  "combined_protein_profiles.tsv"
)
writeBin(original_bytes, generated_artifact_path)
invisible(complexome_artifact_manifest(config_path))
invisible(complexome_artifact_manifest(config_path))
result <- complexome_validate_artifacts(config_path)
declared_paths <- vapply(
  result$manifest$artifacts,
  function(manifest_entry) manifest_entry$relative_path,
  character(1)
)
stopifnot(
  isTRUE(result$valid),
  !any(basename(declared_paths) == "run_artifact_manifest.json")
)

unlink(c(project_root, outside_path), recursive = TRUE, force = TRUE)
message("Artifact integrity smoke tests passed")

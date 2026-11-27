source("main/support_scripts/pipeline_utils.R")

directory <- tempfile("scientific_cache_")

dir.create(directory)

cfg <- list(
  artifacts = list(path_abs = directory),
  cache = list(enabled = TRUE),
  proteoform_evidence_qc = list(mode = "off")
)

calls <- 0L

compute <- function() {
  calls <<- calls + 1L
  calls
}

stopifnot(
  run_or_load_named_artifact(cfg, "protein_traces", compute()) == 1L,
  run_or_load_named_artifact(cfg, "protein_traces", compute()) == 1L
)

cfg$proteoform_evidence_qc$mode <- "enforce"

stopifnot(
  run_or_load_named_artifact(cfg, "protein_traces", compute()) == 2L,
  run_or_load_named_artifact(cfg, "protein_traces", compute()) == 2L
)

cfg$feature_finding <- list(nups = 2L, ndowns = 2L)

stopifnot(
  run_or_load_named_artifact(cfg, "protein_traces", compute()) == 3L,
  calls == 3L
)

cfg$proteoform_calling <- list(enabled = FALSE)

stopifnot(run_or_load_named_artifact(cfg, "traces_scored", compute()) == 4L)

cfg$proteoform_calling$enabled <- TRUE

stopifnot(run_or_load_named_artifact(cfg, "traces_scored", compute()) == 5L)

cat("scientific_cache_smoke_ok\n")

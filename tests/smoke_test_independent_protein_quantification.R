#!/usr/bin/env Rscript

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

options(standard_pipeline.main_dir = file.path(repo_root, "main"))

source(file.path(repo_root, "main/support_scripts/pipeline_stages.R"))

suppressPackageStartupMessages(library(CCprofiler))

make_peptide_lane <- function(sample_name, n_fractions, multiplier) {
  peptide_ids <- c("P1_a", "P1_b", "P1_c", "P1_outside_groups", "P2_a", "decoy_a")

  profiles <- lapply(seq_len(n_fractions), function(fraction) {
    multiplier * c(10, 30, 100, 1000, 2, 10000) * fraction
  })

  names(profiles) <- as.character(seq_len(n_fractions))

  traces <- data.table::as.data.table(profiles)

  traces[, id := peptide_ids]

  lane <- list(
    traces = traces,
    trace_type = "peptide",
    trace_annotation = data.table::data.table(
      id = peptide_ids,
      protein_id = c(rep("P1", 4), "P2", "DECOY_P3")
    ),
    fraction_annotation = data.table::data.table(
      filename = paste0(sample_name, "_F", seq_len(n_fractions)),
      id = seq_len(n_fractions),
      molecular_weight = seq(600 * multiplier, 60 * multiplier, length.out = n_fractions)
    )
  )

  class(lane) <- "traces"

  lane
}

pre_calling <- list(
  unstim1 = make_peptide_lane("unstim1", 3L, 1),
  stim1 = make_peptide_lane("stim1", 4L, 2)
)

class(pre_calling) <- "tracesList"

quantification_cfg <- list(
  protein_quantification = list(
    topN = 2,
    keep_less = TRUE,
    rm_decoys = TRUE,
    quantLevel = "proteoform_id",
    topN_selection_level = "proteoform_id",
    verbose = FALSE
  )
)

independent <- quantify_protein_traces(
  traces = data.table::copy(pre_calling),
  cfg = quantification_cfg
)

for (sample_name in names(pre_calling)) {
  output <- data.table::as.data.table(independent[[sample_name]]$traces)

  columns <- setdiff(names(output), "id")

  multiplier <- if (sample_name == "unstim1") 1 else 2

  expected <- multiplier * 1100 * seq_along(columns)

  stopifnot(
    isTRUE(all.equal(as.numeric(output[id == "P1", ..columns]), expected)),
    "P2" %in% output$id,
    !any(grepl("DECOY", output$id)),
    identical(
      independent[[sample_name]]$fraction_annotation,
      pre_calling[[sample_name]]$fraction_annotation
    )
  )
}

for (calling_enabled in c(TRUE, FALSE)) {
  for (qualification_mode in c("off", "report_only", "enforce")) {
    cfg <- quantification_cfg

    cfg$proteoform_calling <- list(enabled = calling_enabled)

    cfg$proteoform_evidence_qc <- list(mode = qualification_mode)

    observed <- quantify_protein_traces(
      traces = data.table::copy(pre_calling),
      cfg = cfg
    )

    stopifnot(identical(observed, independent))
  }
}

override_cfg <- quantification_cfg

override_cfg$protein_level_quantification <- list(topN = 1)

one_peptide <- quantify_protein_traces(
  traces = data.table::copy(pre_calling),
  cfg = override_cfg
)

stopifnot(isTRUE(all.equal(
  as.numeric(one_peptide$unstim1$traces[one_peptide$unstim1$traces$id == "P1", c("1", "2", "3"), with = FALSE]),
  c(1000, 2000, 3000)
)))

post_calling_input <- subset(
  data.table::copy(pre_calling),
  trace_subset_ids = c("P1_a", "P1_b", "P1_c", "P2_a", "decoy_a")
)

post_calling <- quantify_protein_traces(
  traces = post_calling_input,
  cfg = quantification_cfg
)

stopifnot(!identical(
  independent$unstim1$traces,
  post_calling$unstim1$traces
))

scratch <- tempfile("independent_protein_")

dir.create(scratch)

cfg <- quantification_cfg

cfg$paths <- list()

cfg$artifacts <- list(path_abs = scratch)

cfg$cache <- list(enabled = TRUE)

cfg$output_dir <- scratch

cfg$reports_dir <- scratch

save_rds_artifact(cfg, "peptide_traces", pre_calling)

save_rds_artifact(cfg, "protein_traces", post_calling)

computations <- 0L

compute_independent <- function() {
  computations <<- computations + 1L

  independent
}

for (iteration in seq_len(2L)) {
  run_or_load_named_artifact(
    cfg,
    "protein_traces_independent",
    compute_independent()
  )
}

stopifnot(
  computations == 1L,
  file.exists(paste0(artifact_file(cfg, "protein_traces_independent"), ".config.rds")),
  isTRUE(all.equal(
    load_rds_artifact(cfg, "protein_traces"),
    post_calling,
    check.attributes = FALSE
  ))
)

cfg$protein_level_quantification <- list(topN = 1)

run_or_load_named_artifact(
  cfg,
  "protein_traces_independent",
  compute_independent()
)

stopifnot(computations == 2L)

cfg$protein_level_quantification <- NULL

# Capture the stage handoff while exercising actual artifact resolution and receipts.
captured <- new.env(parent = emptyenv())

write_viewer_exports <- function(cfg, peptide_traces_list, proteoform_traces_list,
                                 protein_traces_list, protein_annotation,
                                 differential_abundance) {
  captured$protein <- protein_traces_list

  captured$proteoform <- proteoform_traces_list

  captured$comments <- cfg$viewer$metadata$comments

  list(
    peptide = list(tsv = "peptides.tsv", json = "peptides.json"),
    proteoform = list(tsv = "groups.tsv", json = "groups.json")
  )
}

write_trace_feature_scaffolds <- function(...) {
  list(protein_proteoform_file = "features.tsv", peptide_file = "peptide_features.tsv")
}

stage_trace_processing <- function(cfg, force = FALSE) {
  list(complete = TRUE)
}

exports <- stage_terminal_exports(cfg)

stopifnot(
  isTRUE(all.equal(captured$protein, independent, check.attributes = FALSE)),
  identical(exports$protein_abundance_source, "independent_pre_calling_top_n"),
  grepl("before proteoform calling", captured$comments, fixed = TRUE),
  file.exists(exports$protein_abundance_source_report)
)

cfg$proteoform_calling <- list(enabled = FALSE)

protein_only_exports <- stage_terminal_exports(cfg)

stopifnot(
  isTRUE(all.equal(captured$protein, independent, check.attributes = FALSE)),
  is.null(captured$proteoform),
  identical(protein_only_exports$protein_abundance_source, "independent_pre_calling_top_n")
)

unlink(artifact_file(cfg, "protein_traces_independent"))

legacy_warning <- NULL

legacy_exports <- withCallingHandlers(
  stage_terminal_exports(cfg),
  warning = function(condition) {
    legacy_warning <<- conditionMessage(condition)

    invokeRestart("muffleWarning")
  }
)

stopifnot(
  isTRUE(all.equal(captured$protein, post_calling, check.attributes = FALSE)),
  identical(legacy_exports$protein_abundance_source, "legacy_protein_traces"),
  grepl("Independent protein abundance artifact is unavailable", legacy_warning, fixed = TRUE)
)

cat("independent_protein_quantification_smoke_ok\n")

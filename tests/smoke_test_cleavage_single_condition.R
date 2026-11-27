#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
options(standard_pipeline.main_dir = normalizePath("main", winslash = "/"))
source("main/support_scripts/pipeline_stages.R")

# A replicated native lane design with measured sites, without an ordinary
# network, calibration, protein group discovery or differential analysis.
test_dir <- tempfile("cleavage-single-")
dir.create(test_dir)
fasta_path <- file.path(test_dir, "native.fasta")
writeLines(c(">sp|P1|one GN=ONE", "MYASGKT", ">sp|P2|two GN=TWO", "MDLDGRK"), fasta_path)
cfg <- list(
  root_dir = test_dir, main_dir = normalizePath("main", winslash = "/"),
  output_dir = file.path(test_dir, "output"), paths = list(fasta_file = fasta_path),
  artifacts = list(path_abs = file.path(test_dir, "rds")),
  cleavage_migration = list(enabled = TRUE), normalization = list(enabled = TRUE)
)

design <- CJ(condition = "WT", replicate = 1:3, fraction_number = 1:7)
design[, sample := paste0("WT", replicate)]
design[, filename := paste(sample, fraction_number, sep = "_")]
annotation <- data.table(
  protein_id = c("P1", "P2"), peptide_id = c("n_YASGK", "n_DLDGR"),
  peptide_sequence = c("YASGK", "DLDGR"), cleavage_specificity_class = "semi_Nterm",
  modified_sequence = c("YASGK", "DLDGR")
)

measured <- as.data.table(merge(as.data.frame(design), as.data.frame(annotation), by = NULL))
measured[, Intensity_loess := c(1, 3, 7, 10, 7, 3, 1)[fraction_number]]
measured[, `:=`(Sequence = peptide_sequence, source_engine = "DIA-NN TSV", source_file = "report.tsv",
  q_value = 0.004, confidence = NA_real_, posterior_error_probability = NA_real_)]

save_rds_artifact(cfg, "fraction_annotation_post_exclusion", design)
save_rds_artifact(cfg, "normalized_input_long", measured)
save_rds_artifact(cfg, "trace_annotation_enriched", annotation)
save_rds_artifact(cfg, "standardized_search_table", measured)
run <- stage_cleavage_migration(cfg)
peaks <- fread(file.path(run$output_dir, "peaks", "peaks.tsv"))
coverage <- fread(file.path(run$output_dir, "conventional", "coverage.tsv"))
features <- fread(file.path(run$evidence_dir, "index.tsv"))
network <- fread(file.path(run$output_dir, "network", "edges.tsv"))
changes <- fread(file.path(run$output_dir, "network", "differential.tsv"))

stopifnot(
  nrow(peaks) == 2L, all(peaks$condition == "WT"), all(peaks$n_replicates == 3L), all(peaks$apex == 4L),
  nrow(features) == 2L, all(features$id_q_value_min == 0.004), nrow(network) == 1L,
  all(is.na(coverage$n_qualified_targets)), nrow(changes) == 0L,
  identical(stage_cleavage_migration(cfg)$output_dir, run$output_dir)
)

# Input bytes are unchanged, but relabelling a supplied confidence column
# changes its interpretation. That request needs a new output namespace.
other_cfg <- cfg
other_cfg$conversion$pep_column <- "Imported.PEP"
resume_error <- tryCatch(stage_cleavage_migration(other_cfg), error = conditionMessage)
stopifnot(is.character(resume_error), grepl("different or unverified identity", resume_error, fixed = TRUE))

# Tryptic starts after R must match the configured side, coordinates and
# flanks and have replicate support. Other observed adjacent partners are
# handled independently in the all-orientation pairing test.
forms <- data.table(
  protein_id = "P1", peptide_id = c("target", "late", "wrong_flank", "one_lane"),
  start = c(5L, 50L, 7L, 8L), n_bond_p2 = "Q", n_bond_p1 = "R",
  n_bond_p1_prime = c("S", "S", "D", "S"), n_bond_p2_prime = "V",
  digest_compatible_arg = TRUE, globally_unique = TRUE, source_shared = FALSE
)
lanes <- forms[, .(protein_id, peptide_id, support_eligible_lane = peptide_id != "one_lane")]
rule <- list(name = "R-start", orientation = "N", position_min = 3L, position_max = 10L, p1 = "R", p1_prime = "S")
stopifnot(
  identical(cleavage_arg_singletons(forms, lanes, list(rule))$peptide_id, "target"),
  nrow(cleavage_arg_singletons(forms, lanes, list())) == 0L,
  nrow(cleavage_arg_singletons(forms, lanes, list(modifyList(rule, list(orientation = "C"))))) == 0L
)
cat("Passed single-condition native evidence, measured profile peaks, optional sources and configured Arg admission.\n")

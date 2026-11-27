#!/usr/bin/env Rscript

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"))) {
  repo_root <- normalizePath(file.path(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE)), ".."), winslash = "/", mustWork = TRUE)
}
options(standard_pipeline.main_dir = file.path(repo_root, "main"))
source(file.path(repo_root, "main", "support_scripts", "pipeline_stages.R"), local = FALSE)

scratch <- tempfile("complexome_calibrated_execution_")
input_dir <- file.path(scratch, "input")
dir.create(input_dir, recursive = TRUE)
on.exit(unlink(scratch, recursive = TRUE, force = TRUE), add = TRUE)

samples <- data.table::data.table(
  sample = c("CTRL1", "CTRL2", "TRT1", "TRT2"),
  condition = c("CTRL", "CTRL", "TRT", "TRT"),
  replicate = c(1L, 2L, 1L, 2L),
  scale = c(1, 1.05, 0.95, 1.1)
)
annotation <- samples[, .(fraction_number = seq_len(8L)), by = .(sample, condition, replicate, scale)]
annotation[, filename := sprintf("%s_F%02d", sample, fraction_number)]
annotation[, c("run_name", "sample_name") := .(sample, sample)]
annotation_file <- file.path(input_dir, "fraction_annotation.tsv")
data.table::fwrite(annotation[, .(filename, run_name, sample_name, sample, condition, replicate, fraction_number)], annotation_file, sep = "\t")

peptides <- data.table::data.table(
  protein_id = c(rep("P001", 4), rep("P002", 4)),
  peptide_id = c("ACDEF", "GHIKL", "KLMNP", "TVWYA", "MNPQR", "STVWY", "FGHIK", "ACDLM"),
  peptide_sequence = c("ACDEF", "GHIKL", "KLMNP", "TVWYA", "MNPQR", "STVWY", "FGHIK", "ACDLM"),
  peak = c(3, 3, 5, 5, 5, 5, 7, 7),
  multiplier = c(1, 0.65, 0.8, 0.55, 1, 0.7, 0.85, 0.6)
)
quant <- annotation[, .(filename, fraction_number, scale, merge_key = 1L)]
peptides[, merge_key := 1L]
quant <- merge(quant, peptides, by = "merge_key", allow.cartesian = TRUE)
quant[, merge_key := NULL]
quant[, intensity := pmax(1, round(1200 * scale * multiplier * exp(-0.5 * ((fraction_number - peak) / 1.25)^2)))]
pcp_file <- file.path(input_dir, "existing_pcp.tsv")
data.table::fwrite(quant[, .(protein_id, peptide_id, filename, intensity, peptide_sequence)], pcp_file, sep = "\t")

fasta_file <- file.path(input_dir, "proteins.fasta")
writeLines(c(
  ">sp|P001|KIN1_SYNTH Synthetic kinase-like protein", "MACDEFQQQGHIKLQQQKLMNPQQQTVWYAQQQ",
  ">sp|P002|COMP2_SYNTH Synthetic complex subunit", "MMNPQRQQQSTVWYQQQFGHIKQQQACDLMQQQ"
), fasta_file)
calibration_file <- file.path(input_dir, "calibration_table.tsv")
data.table::fwrite(data.table::data.table(std_elu_fractions = c(1L, 8L), std_weights_kDa = c(660, 66)), calibration_file, sep = "\t")

config_file <- file.path(scratch, "second_pass_execution.yaml")
yaml::write_yaml(list(
  extends = file.path(repo_root, "main", "config", "pipeline_config_template.yaml"),
  root_dir = scratch,
  project = list(id = "calibrated_execution_fixture", name = "Calibrated execution fixture", species = "synthetic", version = "v0.1"),
  input = list(mode = "existing_pcp", files = list(existing_pcp = pcp_file)),
  paths = list(
    fraction_annotation = annotation_file,
    existing_pcp = pcp_file,
    calibration_table = calibration_file,
    fasta_file = fasta_file,
    output_dir = "output",
    reports_dir = "reports",
    prepared_dir = "output/prepared_inputs"
  ),
  cache = list(enabled = FALSE, dir = "cache"),
  artifacts = list(dir = "rds"),
  semi_specific_annotation = list(enabled = FALSE, allow_missing_terminer = TRUE, fasta_required = FALSE),
  ptm_annotation = list(enabled = FALSE),
  normalization = list(enabled = FALSE),
  manual_fraction_filtering = list(
    enabled = TRUE,
    apply_manual_exclusions = TRUE,
    candidate_suggestions = list(enabled = FALSE),
    exclusions = list(list(raw_fraction_number = 4, reason = "fixture low-quality fraction")),
    renumbering = list(enabled = TRUE, strategy = "contiguous_within_run")
  ),
  mw_calibration = list(
    enabled = TRUE,
    calibration_table = calibration_file,
    require_calibration_table = TRUE,
    min_fractions_for_final_processing = 7L,
    skip_mw_dependent_steps_without_calibration = TRUE
  ),
  differential_abundance = list(enabled = FALSE),
  interaction_scoring = list(enabled = FALSE),
  conditions = list(control = "CTRL", treatment = "TRT")
), config_file)

cfg <- load_pipeline_config(config_file)
trace <- stage_trace_processing(cfg, force = TRUE)
stopifnot(
  isTRUE(trace$complete %||% TRUE),
  file.exists(trace$peptide_traces_file),
  file.exists(trace$traces_location_file)
)
cat("calibrated_second_pass_execution_smoke_ok\n")

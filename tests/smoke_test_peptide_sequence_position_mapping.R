#!/usr/bin/env Rscript
library(data.table)

source("main/support_scripts/pipeline_utils.R")

fasta_file <- tempfile(fileext = ".fasta")

writeLines(
  c(">sp|P1|TEST Synthetic peptide mapping fixture", "MAAAAAAGEARQAAAAGFEK"),
  fasta_file
)

# NV000 labels the feature by N-terminal class. FragPipe can encode a terminal mass.
feature_ids <- c("Acetyl_AAAAAAGEAR", "n_AAAAAAGEAR", "n[29]AAAAGFEK", "AAAAGFEK[156]", "QQQQ")

annotation <- data.table(
  id = feature_ids,
  protein_id = "P1",
  peptide_sequence = c("AAAAAAGEAR", "AAAAAAGEAR", "AAAAGFEK", NA_character_, "QQQQ")
)

trace <- list(trace_annotation = annotation)

mapped <- annotate_peptide_sequences_safe(
  traces = trace,
  fasta_file = fasta_file
)$trace_annotation

stopifnot(
  identical(mapped$id, feature_ids),
  identical(mapped$PeptidePositionStart, c(2, 2, 13, 13, NA_real_)),
  identical(mapped$PeptidePositionEnd, c(11, 11, 20, 20, NA_real_))
)

# Older trace objects carry only the feature ID.
legacy_trace <- list(
  trace_annotation = data.table(id = "AAAAGFEK[156]", protein_id = "P1")
)

legacy_mapped <- annotate_peptide_sequences_safe(
  traces = legacy_trace,
  fasta_file = fasta_file
)$trace_annotation

stopifnot(
  identical(legacy_mapped$PeptidePositionStart, 13),
  identical(legacy_mapped$PeptidePositionEnd, 20)
)

unlink(fasta_file)
cat("Peptide sequence position mapping passed\n")

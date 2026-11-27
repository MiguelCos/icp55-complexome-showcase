suppressPackageStartupMessages({
  library(data.table)
})

find_repo_root <- function() {
  candidates <- c(getwd(), dirname(getwd()))
  hit <- candidates[file.exists(file.path(candidates, "main", "support_scripts", "pipeline_utils.R"))]
  if (length(hit) < 1L) stop("Run this test from the repository root or tests directory.")
  normalizePath(hit[[1L]], winslash = "/", mustWork = TRUE)
}

repo_root <- find_repo_root()
source(file.path(repo_root, "main", "support_scripts", "pipeline_utils.R"))
source(file.path(repo_root, "main", "support_scripts", "ptm_annotation.R"))

existing_pcp <- data.table(
  source_engine = "existing_pcp",
  peptide_feature_id = c("P1|AAA[Nterm:Acetyl]", "P1|BBB"),
  peptide_id = c("AAA[Nterm:Acetyl]", "BBB"),
  peptide_sequence = c("AAA", "BBB"),
  modified_sequence = c("AAA[Nterm:Acetyl]", "BBB"),
  protein_id = "P1",
  gene_name = "GENE1"
)
ptms <- extract_search_ptms(
  existing_pcp,
  cfg = list(ptm_annotation = list(enabled = TRUE))
)$ptms
stopifnot(
  nrow(ptms) == 1L,
  identical(ptms$modification_name[[1L]], "Acetyl"),
  identical(ptms$unimod_id[[1L]], "1"),
  identical(ptms$modified_residue[[1L]], "N-term"),
  identical(ptms$peptide_position[[1L]], 1),
  identical(ptms$localization_confidence[[1L]], "explicit_terminal_label")
)

fraction_annotation <- data.table(
  filename = c("A1", "A2", "B1", "B2"),
  fraction_number = c(1L, 2L, 1L, 2L),
  sample = c("A", "A", "B", "B"),
  sample_name = c("A", "A", "B", "B")
)
profile_data <- data.table(
  filename = c("A1", "A2", "B1", "B2"),
  protein_id = "P1",
  peptide_id = "PEPTIDE",
  Intensity = c(1, 2, 3, 4)
)
traces <- import_multiple_conditions_from_diann_safe(
  data = profile_data,
  annotation_table = fraction_annotation,
  verbose = FALSE
)
stopifnot(
  identical(names(traces), c("A", "B")),
  all(vapply(traces, function(x) identical(names(x$traces), c("1", "2", "id")), logical(1))),
  identical(as.numeric(traces$A$traces[1, c("1", "2")]), c(1, 2)),
  identical(as.numeric(traces$B$traces[1, c("1", "2")]), c(3, 4))
)

cat("ICP55 existing-PCP adapter smoke test passed\n")

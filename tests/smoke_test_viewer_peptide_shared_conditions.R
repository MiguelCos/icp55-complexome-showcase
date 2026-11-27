#!/usr/bin/env Rscript

required <- c("V8")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  cat("viewer_peptide_shared_conditions_smoke_skipped missing packages:", paste(missing, collapse = ","), "\n")
  quit(save = "no", status = 0L)
}

core_path <- file.path(getwd(), "data_viewer", "shared", "viewer-core.js")
javascript <- paste(readLines(core_path, warn = FALSE), collapse = "\n")
javascript <- gsub("(?m)^import .*?\n", "", javascript, perl = TRUE)
javascript <- gsub("export ", "", javascript, fixed = TRUE)
context <- V8::v8()
context$eval(javascript)

html <- context$eval('peptideMap([
  {
    protein_id:"P_SHARED", proteoform_id:"pf1",
    peptide_id:"SHARED_PEPTIDE", modified_sequence:"SHARED_PEPTIDE",
    start:2, end:8, protein_length:20, protein_sequence:"MMMMMMMMMMMMMMMMMMMM",
    condition:"", source_conditions:"stim;unstim"
  },
  {
    protein_id:"P_SHARED", proteoform_id:"pf1",
    peptide_id:"STIM_ONLY", modified_sequence:"STIM_ONLY",
    start:10, end:14, protein_length:20, protein_sequence:"MMMMMMMMMMMMMMMMMMMM",
    condition:"stim", source_conditions:"stim"
  },
  {
    protein_id:"P_SHARED", proteoform_id:"pf1",
    peptide_id:"UNSTIM_ONLY", modified_sequence:"UNSTIM_ONLY",
    start:15, end:19, protein_length:20, protein_sequence:"MMMMMMMMMMMMMMMMMMMM",
    condition:"unstim", source_conditions:"unstim"
  }
], [], 1, [], ["unstim", "stim"])')

shared_occurrences <- gregexpr("SHARED_PEPTIDE", html, fixed = TRUE)[[1L]]
shared_occurrences <- if (identical(shared_occurrences[[1L]], -1L)) 0L else length(shared_occurrences)
stopifnot(
  grepl(">pf1 .* unstim</div>", html),
  grepl(">pf1 .* stim</div>", html),
  !grepl(">pf1</div>", html, fixed = TRUE),
  identical(shared_occurrences, 4L)
)

cat("viewer_peptide_shared_conditions_smoke_ok\n")

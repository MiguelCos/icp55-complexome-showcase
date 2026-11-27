#!/usr/bin/env Rscript

required <- c("jsonlite", "V8")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  cat("ws001_shared_peptide_display_smoke_skipped missing packages:", paste(missing, collapse = ","), "\n")
  quit(save = "no", status = 0L)
}

bundle_dir <- file.path(
  getwd(), "test_project_folders", "test_ws001_tcell", "data", "output",
  "ws001_combined_viewer_v1", "data_viewer"
)
if (!dir.exists(bundle_dir)) {
  cat("ws001_shared_peptide_display_smoke_skipped missing generated bundle\n")
  quit(save = "no", status = 0L)
}

decode_columnar <- function(path) {
  payload <- jsonlite::read_json(path)
  columns <- unlist(payload$columns, use.names = FALSE)
  values <- lapply(payload$data, function(column) {
    vapply(column, function(value) {
      if (is.null(value) || !length(value)) "" else as.character(value[[1L]])
    }, character(1L))
  })
  as.data.frame(stats::setNames(values, columns), stringsAsFactors = FALSE, check.names = FALSE)
}

core_path <- file.path(bundle_dir, "shared", "viewer-core.js")
javascript <- paste(readLines(core_path, warn = FALSE), collapse = "\n")
javascript <- gsub("(?m)^import .*?\n", "", javascript, perl = TRUE)
javascript <- gsub("export ", "", javascript, fixed = TRUE)
context <- V8::v8()
context$eval(javascript)

targets <- c(Q2M2I8 = "387", Q86V21 = "376", Q9NRG9 = "426", P07766 = "346")
summary_rows <- list()
for (protein_id in names(targets)) {
  shard_path <- file.path(
    bundle_dir, "browser", "shards", "peptides",
    paste0("peptides-", targets[[protein_id]], ".json")
  )
  peptides <- decode_columnar(shard_path)
  peptides <- peptides[peptides$protein_id == protein_id, , drop = FALSE]
  shared <- peptides[
    peptides$condition == "" &
      grepl("stim", peptides$source_conditions, fixed = TRUE) &
      grepl("unstim", peptides$source_conditions, fixed = TRUE),
    , drop = FALSE
  ]
  stopifnot(nrow(peptides) > 0L, nrow(shared) > 0L)

  context$assign(
    "targetPeptidesJson",
    jsonlite::toJSON(peptides, dataframe = "rows", auto_unbox = TRUE, na = "null")
  )
  html <- context$eval(
    'peptideMap(JSON.parse(targetPeptidesJson), [], 1, [], ["unstim", "stim"])'
  )

  forms <- unique(unlist(strsplit(shared$proteoform_id, "[;,|]")))
  forms <- trimws(forms[nzchar(trimws(forms))])
  if (!length(forms)) forms <- "unassigned"
  for (form in forms) {
    stopifnot(
      grepl(paste0(">", form, " .* unstim</div>"), html),
      grepl(paste0(">", form, " .* stim</div>"), html),
      !grepl(paste0(">", form, "</div>"), html, fixed = TRUE)
    )
  }
  summary_rows[[protein_id]] <- paste0(
    protein_id, ": rows=", nrow(peptides), ", shared=", nrow(shared),
    ", forms=", paste(forms, collapse = ",")
  )
}

cat(paste(unlist(summary_rows), collapse = "\n"), "\n")
cat("ws001_shared_peptide_display_smoke_ok\n")

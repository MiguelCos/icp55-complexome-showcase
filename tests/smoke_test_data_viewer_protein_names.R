#!/usr/bin/env Rscript

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(repo_root, "main", "support_scripts", "pipeline_utils.R"))) {
  repo_root <- normalizePath(
    file.path(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE)), ".."),
    winslash = "/",
    mustWork = TRUE
  )
}

source(file.path(repo_root, "main", "support_scripts", "pipeline_utils.R"), local = FALSE)
source(file.path(repo_root, "main", "support_scripts", "data_viewer.R"), local = FALSE)

fasta_path <- tempfile(fileext = ".fasta")
writeLines(
  c(
    ">sp|O14672|ADA10_HUMAN Disintegrin and metalloproteinase domain-containing protein 10 OS=Homo sapiens OX=9606 GN=ADAM10 PE=1 SV=1",
    "MKWVTFISLLFLFSSAYSR",
    ">sp|Q03164|KMT2A_HUMAN Histone-lysine N-methyltransferase 2A OS=Homo sapiens OX=9606 GN=KMT2A PE=1 SV=5",
    "MPEPTIDESEQ"
  ),
  fasta_path,
  useBytes = TRUE
)

cfg <- list(
  root_dir = dirname(fasta_path),
  input = list(files = list(fasta = fasta_path)),
  data_viewer = list(input = list())
)
annotation <- data_viewer_fasta_annotation(cfg)
stopifnot(
  nrow(annotation) == 2L,
  identical(annotation[protein_id == "O14672", uniprot_entry_name], "ADA10_HUMAN"),
  identical(annotation[protein_id == "O14672", gene_name], "ADAM10"),
  identical(
    annotation[protein_id == "O14672", protein_name],
    "Disintegrin and metalloproteinase domain-containing protein 10"
  ),
  annotation[protein_id == "O14672", protein_length] == 19L,
  is.finite(annotation[protein_id == "O14672", predicted_mw_kda])
)

profiles <- data.table::data.table(
  entity_id = c("O14672", "Q03164", "unmatched"),
  entity_type = "protein",
  protein_id = c("O14672", "Q03164", "UNMATCHED"),
  gene_name = c("", "KMT2A", "OTHER"),
  protein_name = c("", "Curated KMT2A label", "Existing description"),
  predicted_mw_kda = NA_real_,
  `sample|1` = c(10, 20, 30)
)
normalized <- data_viewer_normalize_profiles(
  profiles,
  cfg,
  profile_pattern = "^[^|]+\\|[0-9]+$",
  id_column = "entity_id",
  fasta_annotation = annotation
)
identity <- normalized$browser
stopifnot(
  identical(identity[protein_id == "O14672", gene_name], "ADAM10"),
  identical(
    identity[protein_id == "O14672", protein_name],
    "Disintegrin and metalloproteinase domain-containing protein 10"
  ),
  is.finite(identity[protein_id == "O14672", predicted_mw_kda]),
  identical(identity[protein_id == "Q03164", protein_name], "Curated KMT2A label"),
  identical(identity[protein_id == "UNMATCHED", protein_name], "Existing description")
)

portal_profiles <- data_viewer_portal_prepare_profiles(
  normalized$canonical,
  profile_columns = "sample|1"
)
stopifnot(
  identical(
    portal_profiles[protein_id == "O14672", `Protein name`],
    "Disintegrin and metalloproteinase domain-containing protein 10"
  )
)

cat("Viewer FASTA protein-name enrichment smoke test passed.\n")

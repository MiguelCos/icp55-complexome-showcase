uniprot_feature_empty <- function() {
  data.table::data.table(
    protein_id = character(),
    uniprot_accession = character(),
    gene_name = character(),
    feature_type = character(),
    feature_description = character(),
    feature_start = numeric(),
    feature_end = numeric(),
    feature_position = numeric(),
    feature_evidence = character(),
    feature_source = character(),
    raw_uniprot_columns_preserved = character()
  )
}

peptide_feature_annotation_empty <- function() {
  data.table::data.table(
    peptide_feature_id = character(),
    peptide_id = character(),
    protein_id = character(),
    gene_name = character(),
    peptide_sequence = character(),
    peptide_start_in_protein = numeric(),
    peptide_end_in_protein = numeric(),
    overlaps_uniprot_processing_feature = logical(),
    overlapping_processing_features = character(),
    overlaps_uniprot_modification_feature = logical(),
    overlapping_modification_features = character(),
    contains_uniprot_modification_site = logical(),
    contained_uniprot_modification_sites = character(),
    nearest_uniprot_feature_distance = numeric(),
    uniprot_feature_annotation_warning = character()
  )
}

uniprot_first_col <- function(dt, candidates) {
  hit <- intersect(candidates, names(dt))
  if (length(hit) > 0) hit[[1]] else NULL
}

uniprot_gene_tokens <- function(x) {
  x <- as.character(x)
  unique(unlist(strsplit(x, "[ ;,]+", perl = TRUE), use.names = FALSE))
}

load_uniprotkb_synechocystis_tsv <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) {
    stop("UniProtKB Synechocystis TSV not found: ", path)
  }
  data.table::fread(path)
}

parse_uniprot_feature_locations <- function(value, feature_type) {
  value <- as.character(value %||% NA_character_)
  if (length(value) != 1L || is.na(value) || !nzchar(value)) {
    return(data.table::data.table())
  }
  # UniProt TSV feature cells commonly contain tokens such as
  # "CHAIN 2..507; /note=..." or "MOD_RES 123; /note=...".
  pattern <- "\\b([A-Z_]+)\\s+(<?\\d+)(?:\\.\\.(>?\\d+))?"
  matches <- gregexpr(pattern, value, perl = TRUE)[[1]]
  if (identical(matches[[1]], -1L)) {
    return(data.table::data.table())
  }
  tokens <- regmatches(value, list(matches))[[1]]
  starts <- as.integer(matches)
  rows <- vector("list", length(tokens))
  for (i in seq_along(tokens)) {
    token <- tokens[[i]]
    code <- sub(pattern, "\\1", token, perl = TRUE)
    start <- suppressWarnings(as.numeric(gsub("[<>]", "", sub(pattern, "\\2", token, perl = TRUE))))
    end <- suppressWarnings(as.numeric(gsub("[<>]", "", sub(pattern, "\\3", token, perl = TRUE))))
    if (!is.finite(end)) {
      end <- start
    }
    next_start <- if (i < length(starts)) starts[[i + 1L]] - 1L else nchar(value)
    description <- substr(value, starts[[i]], next_start)
    rows[[i]] <- data.table::data.table(
      feature_type = tolower(gsub("_", " ", feature_type %||% code)),
      feature_description = description,
      feature_start = start,
      feature_end = end,
      feature_position = ifelse(isTRUE(all.equal(start, end)), start, NA_real_),
      feature_evidence = sub(".*?/evidence=\"([^\"]+)\".*", "\\1", description),
      feature_source = "uniprotkb_tsv"
    )
  }
  out <- data.table::rbindlist(rows, fill = TRUE)
  out[feature_evidence == feature_description, feature_evidence := NA_character_]
  out
}

standardize_uniprot_features <- function(uniprot_dt, cfg = list()) {
  dt <- data.table::as.data.table(uniprot_dt)
  if (nrow(dt) < 1) {
    return(uniprot_feature_empty())
  }

  entry_col <- uniprot_first_col(dt, c("Entry", "Accession", "accession"))
  gene_col <- uniprot_first_col(dt, c("Gene Names", "Gene Names (primary)", "Gene names", "gene_name"))
  feature_cols <- intersect(
    c(
      "Peptide", "Modified residue", "Initiator methionine", "Lipidation", "Chain",
      "Disulfide bond", "Glycosylation", "Cross-link", "Propeptide",
      "Signal peptide", "Transit peptide", "Topological domain", "Domain", "Region"
    ),
    names(dt)
  )

  rows <- list()
  row_i <- 1L
  for (i in seq_len(nrow(dt))) {
    accession <- as.character(if (!is.null(entry_col)) dt[[entry_col]][[i]] else NA_character_)
    genes <- as.character(if (!is.null(gene_col)) dt[[gene_col]][[i]] else NA_character_)
    primary_gene <- uniprot_gene_tokens(genes)
    primary_gene <- primary_gene[!is.na(primary_gene) & nzchar(primary_gene)]
    primary_gene <- if (length(primary_gene) > 0L) primary_gene[[1]] else NA_character_
    for (feature_col in feature_cols) {
      parsed <- parse_uniprot_feature_locations(dt[[feature_col]][[i]], tolower(feature_col))
      if (nrow(parsed) < 1) {
        next
      }
      parsed[, protein_id := accession]
      parsed[, uniprot_accession := accession]
      parsed[, gene_name := primary_gene]
      parsed[, raw_uniprot_columns_preserved := feature_col]
      rows[[row_i]] <- parsed
      row_i <- row_i + 1L
    }
  }
  out <- data.table::rbindlist(rows, fill = TRUE)
  if (nrow(out) < 1) {
    return(uniprot_feature_empty())
  }
  required <- names(uniprot_feature_empty())
  for (col in setdiff(required, names(out))) out[, (col) := NA]
  out[, required, with = FALSE]
}

map_project_protein_ids_to_uniprot <- function(peptide_dt, uniprot_dt) {
  pep <- data.table::as.data.table(peptide_dt)
  uni <- data.table::as.data.table(uniprot_dt)
  gene_col <- uniprot_first_col(uni, c("Gene Names", "Gene Names (primary)", "Gene names", "gene_name"))
  entry_col <- uniprot_first_col(uni, c("Entry", "Accession", "accession"))
  if (nrow(pep) < 1 || is.null(entry_col)) {
    return(data.table::data.table())
  }
  uni_map <- unique(uni[, .(
    uniprot_accession = as.character(get(entry_col)),
    uniprot_gene_tokens = as.character(if (!is.null(gene_col)) get(gene_col) else NA_character_)
  )])
  uni_tokens <- uni_map[, .(protein_token = uniprot_gene_tokens(uniprot_gene_tokens)), by = uniprot_accession]
  uni_accessions <- uni_map[, .(protein_token = uniprot_accession, uniprot_accession)]
  lookup <- unique(data.table::rbindlist(list(uni_accessions, uni_tokens), fill = TRUE))
  lookup <- lookup[!is.na(protein_token) & nzchar(protein_token)]
  pep_tokens <- unique(pep[, .(
    protein_id = as.character(protein_id),
    gene_name = as.character(gene_name %||% NA_character_)
  )])
  pep_lookup <- data.table::rbindlist(list(
    pep_tokens[, .(protein_id, protein_token = protein_id)],
    pep_tokens[!is.na(gene_name), .(protein_id, protein_token = gene_name)]
  ), fill = TRUE)
  unique(merge(pep_lookup, lookup, by = "protein_token", allow.cartesian = TRUE), by = c("protein_id", "uniprot_accession"))
}

annotate_peptides_with_uniprot_features <- function(peptide_dt, feature_dt, uniprot_dt = NULL) {
  pep <- data.table::copy(data.table::as.data.table(peptide_dt))
  features <- data.table::as.data.table(feature_dt)
  if (nrow(pep) < 1) {
    return(peptide_feature_annotation_empty())
  }
  if (!"peptide_feature_id" %in% names(pep)) {
    pep[, peptide_feature_id := if ("peptide_id" %in% names(pep)) as.character(peptide_id) else if ("id" %in% names(pep)) as.character(id) else NA_character_]
  }
  if (!"peptide_id" %in% names(pep)) pep[, peptide_id := peptide_feature_id]
  if (!"peptide_sequence" %in% names(pep)) {
    pep[, peptide_sequence := if ("id" %in% names(pep)) as.character(id) else as.character(peptide_id)]
  }
  if (!"peptide_start_in_protein" %in% names(pep) && "start" %in% names(pep)) pep[, peptide_start_in_protein := start]
  if (!"peptide_end_in_protein" %in% names(pep) && "end" %in% names(pep)) pep[, peptide_end_in_protein := end]
  if (!"peptide_start_in_protein" %in% names(pep)) pep[, peptide_start_in_protein := NA_real_]
  if (!"peptide_end_in_protein" %in% names(pep)) {
    pep[, peptide_end_in_protein := {
      start_pos <- suppressWarnings(as.numeric(peptide_start_in_protein))
      seq_len_aa <- nchar(as.character(peptide_sequence))
      ifelse(is.finite(start_pos) & is.finite(seq_len_aa), start_pos + seq_len_aa - 1, NA_real_)
    }]
  }
  if (!"gene_name" %in% names(pep)) pep[, gene_name := NA_character_]

  base <- unique(pep[, .(
    peptide_feature_id = as.character(peptide_feature_id),
    peptide_id = as.character(peptide_id),
    protein_id = as.character(protein_id),
    gene_name = as.character(gene_name),
    peptide_sequence = as.character(peptide_sequence),
    peptide_start_in_protein = suppressWarnings(as.numeric(peptide_start_in_protein)),
    peptide_end_in_protein = suppressWarnings(as.numeric(peptide_end_in_protein))
  )])

  if (nrow(features) < 1) {
    out <- base
    out[, overlaps_uniprot_processing_feature := FALSE]
    out[, overlapping_processing_features := NA_character_]
    out[, overlaps_uniprot_modification_feature := FALSE]
    out[, overlapping_modification_features := NA_character_]
    out[, contains_uniprot_modification_site := FALSE]
    out[, contained_uniprot_modification_sites := NA_character_]
    out[, nearest_uniprot_feature_distance := NA_real_]
    out[, uniprot_feature_annotation_warning := "No UniProt features available"]
    return(out[])
  }

  map <- if (!is.null(uniprot_dt)) map_project_protein_ids_to_uniprot(base, uniprot_dt) else data.table::data.table()
  direct <- unique(base[, .(protein_id, uniprot_accession = protein_id)])
  map <- unique(data.table::rbindlist(list(map, direct), fill = TRUE), by = c("protein_id", "uniprot_accession"))
  expanded <- merge(base, map, by = "protein_id", all.x = TRUE, allow.cartesian = TRUE, sort = FALSE)
  expanded <- merge(expanded, features, by = "uniprot_accession", all.x = TRUE, allow.cartesian = TRUE, sort = FALSE, suffixes = c("", "_feature"))

  processing_types <- c("signal peptide", "transit peptide", "propeptide", "chain", "peptide", "initiator methionine")
  modification_types <- c("modified residue", "lipidation", "glycosylation", "disulfide bond", "cross-link")
  expanded[, overlaps := is.finite(peptide_start_in_protein) & is.finite(peptide_end_in_protein) &
    is.finite(feature_start) & is.finite(feature_end) &
    peptide_start_in_protein <= feature_end & peptide_end_in_protein >= feature_start]
  expanded[, site_inside := overlaps & is.finite(feature_position) &
    feature_position >= peptide_start_in_protein & feature_position <= peptide_end_in_protein]
  expanded[, boundary_distance := pmin(abs(peptide_start_in_protein - feature_end), abs(peptide_end_in_protein - feature_start), na.rm = TRUE)]
  expanded[!is.finite(boundary_distance), boundary_distance := NA_real_]

  out <- expanded[, .(
    peptide_id = peptide_id[[1]],
    gene_name = gene_name[[1]],
    peptide_sequence = peptide_sequence[[1]],
    peptide_start_in_protein = peptide_start_in_protein[[1]],
    peptide_end_in_protein = peptide_end_in_protein[[1]],
    overlaps_uniprot_processing_feature = any(overlaps & feature_type %in% processing_types, na.rm = TRUE),
    overlapping_processing_features = paste(unique(na.omit(feature_description[overlaps & feature_type %in% processing_types])), collapse = "; "),
    overlaps_uniprot_modification_feature = any(overlaps & feature_type %in% modification_types, na.rm = TRUE),
    overlapping_modification_features = paste(unique(na.omit(feature_description[overlaps & feature_type %in% modification_types])), collapse = "; "),
    contains_uniprot_modification_site = any(site_inside & feature_type %in% modification_types, na.rm = TRUE),
    contained_uniprot_modification_sites = paste(unique(na.omit(feature_description[site_inside & feature_type %in% modification_types])), collapse = "; "),
    nearest_uniprot_feature_distance = suppressWarnings(min(boundary_distance, na.rm = TRUE)),
    uniprot_feature_annotation_warning = ifelse(all(is.na(uniprot_accession)), "Protein could not be mapped to UniProt accession or gene token", NA_character_)
  ), by = .(peptide_feature_id, protein_id)]
  for (col in c("overlapping_processing_features", "overlapping_modification_features", "contained_uniprot_modification_sites")) {
    out[get(col) == "", (col) := NA_character_]
  }
  out[!is.finite(nearest_uniprot_feature_distance), nearest_uniprot_feature_distance := NA_real_]
  out[]
}

annotate_ptms_with_uniprot_features <- function(ptm_dt, feature_dt) {
  ptm <- data.table::copy(data.table::as.data.table(ptm_dt))
  if (nrow(ptm) < 1 || nrow(data.table::as.data.table(feature_dt)) < 1) {
    return(ptm)
  }
  ptm[]
}

summarize_uniprot_feature_overlap <- function(peptide_feature_dt) {
  dt <- data.table::as.data.table(peptide_feature_dt)
  if (nrow(dt) < 1) {
    return(data.table::data.table(metric = character(), value = numeric()))
  }
  data.table::data.table(
    metric = c(
      "n_peptide_features",
      "n_overlap_processing",
      "n_overlap_modification",
      "n_contain_modification_site",
      "n_unmapped_or_warning"
    ),
    value = c(
      nrow(dt),
      sum(dt$overlaps_uniprot_processing_feature %in% TRUE, na.rm = TRUE),
      sum(dt$overlaps_uniprot_modification_feature %in% TRUE, na.rm = TRUE),
      sum(dt$contains_uniprot_modification_site %in% TRUE, na.rm = TRUE),
      sum(!is.na(dt$uniprot_feature_annotation_warning) & nzchar(dt$uniprot_feature_annotation_warning), na.rm = TRUE)
    )
  )
}

validate_uniprot_feature_contract <- function(feature_dt, peptide_feature_dt = NULL) {
  missing_features <- setdiff(names(uniprot_feature_empty()), names(data.table::as.data.table(feature_dt)))
  if (length(missing_features) > 0) {
    stop("UniProt feature table is missing columns: ", paste(missing_features, collapse = ", "))
  }
  if (!is.null(peptide_feature_dt)) {
    missing_peptides <- setdiff(names(peptide_feature_annotation_empty()), names(data.table::as.data.table(peptide_feature_dt)))
    if (length(missing_peptides) > 0) {
      stop("Peptide UniProt annotation table is missing columns: ", paste(missing_peptides, collapse = ", "))
    }
  }
  invisible(TRUE)
}

run_uniprot_feature_annotation <- function(peptide_dt, cfg) {
  protein_cfg <- cfg$protein_feature_annotation %||% list()
  if (!isTRUE(protein_cfg$enabled %||% FALSE)) {
    empty_pep <- annotate_peptides_with_uniprot_features(peptide_dt, uniprot_feature_empty())
    return(list(
      features = uniprot_feature_empty(),
      peptide_features = empty_pep,
      summary = summarize_uniprot_feature_overlap(empty_pep),
      source_file = NA_character_,
      enabled = FALSE
    ))
  }
  file_path <- protein_cfg$file %||% protein_cfg$path %||% NULL
  if (!is.null(file_path)) {
    file_path <- resolve_path_value(file_path, cfg$root_dir)
    if (!file.exists(file_path)) {
      alt <- resolve_path_value(protein_cfg$file %||% protein_cfg$path, dirname(cfg$main_dir))
      if (file.exists(alt)) file_path <- alt
    }
  }
  if (is.null(file_path) || !file.exists(file_path)) {
    if (isTRUE(protein_cfg$required %||% FALSE)) {
      stop("protein_feature_annotation is enabled but the UniProtKB TSV was not found: ", file_path %||% "<null>")
    }
    empty_pep <- annotate_peptides_with_uniprot_features(peptide_dt, uniprot_feature_empty())
    return(list(
      features = uniprot_feature_empty(),
      peptide_features = empty_pep,
      summary = summarize_uniprot_feature_overlap(empty_pep),
      source_file = file_path %||% NA_character_,
      enabled = FALSE,
      warning = "UniProtKB TSV missing; feature overlap columns set to NA/FALSE"
    ))
  }

  raw <- load_uniprotkb_synechocystis_tsv(file_path)
  features <- standardize_uniprot_features(raw, cfg)
  peptide_features <- annotate_peptides_with_uniprot_features(peptide_dt, features, raw)
  validate_uniprot_feature_contract(features, peptide_features)
  list(
    features = features,
    peptide_features = peptide_features,
    summary = summarize_uniprot_feature_overlap(peptide_features),
    source_file = file_path,
    enabled = TRUE
  )
}

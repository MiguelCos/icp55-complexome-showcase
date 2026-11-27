suppressPackageStartupMessages({
  library(data.table)
})

minimal_viewer_output_dir <- function(cfg) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  output_dir <- viewer_cfg$output_dir %||% file.path(cfg$output_dir, "minimal_viewer")
  if (!grepl("^([A-Za-z]:|/)", output_dir)) {
    output_dir <- file.path(cfg$root_dir %||% getwd(), output_dir)
  }
  normalizePath(output_dir, winslash = "/", mustWork = FALSE)
}

minimal_viewer_profile_columns <- function(dt, pattern = "^[^|]+\\|[1-9][0-9]*$") {
  grep(pattern, names(dt), value = TRUE)
}

minimal_viewer_latest_file <- function(directory, patterns) {
  if (is.null(directory) || !dir.exists(directory)) {
    return(NULL)
  }

  files <- unique(unlist(lapply(patterns, function(pattern) {
    Sys.glob(file.path(directory, pattern))
  }), use.names = FALSE))
  files <- files[file.exists(files)]
  if (length(files) < 1) {
    return(NULL)
  }

  info <- suppressWarnings(file.info(files))
  files[which.max(info$mtime)]
}

minimal_viewer_existing_viewer_dir <- function(cfg) {
  viewer_cfg <- cfg$viewer %||% list()
  output_dir <- viewer_cfg$output_dir %||% file.path(cfg$root_dir %||% getwd(), "data/output/viewer")
  if (!grepl("^([A-Za-z]:|/)", output_dir)) {
    output_dir <- file.path(cfg$root_dir %||% getwd(), output_dir)
  }

  output_subdir <- viewer_cfg$output_subdir %||% NULL
  if (!is.null(output_subdir) && nzchar(output_subdir)) {
    output_dir <- file.path(output_dir, output_subdir)
  }

  normalizePath(output_dir, winslash = "/", mustWork = FALSE)
}

minimal_viewer_level_patterns <- function(level) {
  level <- tolower(as.character(level %||% "combined"))
  if (identical(level, "peptide")) {
    return(list(
      profiles = c("df_*_pep_profiles_*.tsv", "df_*_ccprofiler_peptide_profiles_for_viewer_*.tsv"),
      metadata = c("*_pep_meta_*.json", "*_ccprofiler_peptide_metadata_*.json")
    ))
  }
  if (level %in% c("proteoform", "proteo")) {
    return(list(
      profiles = c("df_*_proteo_profiles_*.tsv", "df_*_ccprofiler_proteoform_profiles_for_viewer_*.tsv"),
      metadata = c("*_proteo_meta_*.json", "*_ccprofiler_proteoform_metadata_*.json")
    ))
  }
  if (identical(level, "combined")) {
    return(list(
      profiles = c("df_*_combined_profiles_*.tsv", "df_*_ccprofiler_combined_peptide_protein_proteoform_profiles_for_viewer_*.tsv"),
      metadata = c("*_combined_meta_*.json", "*_ccprofiler_combined_metadata_*.json")
    ))
  }
  stop("Unsupported minimal_viewer.source_level: ", level)
}

minimal_viewer_from_terminal_outputs <- function(terminal_outputs, source_level) {
  if (is.null(terminal_outputs) || is.null(terminal_outputs$viewer)) {
    return(NULL)
  }

  source_level <- tolower(as.character(source_level %||% "combined"))
  keys <- switch(
    source_level,
    peptide = "peptide",
    proteo = "proteoform",
    proteoform = "proteoform",
    combined = c("combined", "proteoform"),
    c("combined", "proteoform")
  )

  for (key in keys) {
    item <- terminal_outputs$viewer[[key]]
    if (!is.null(item$tsv) && file.exists(item$tsv)) {
      return(list(
        profile_tsv = item$tsv,
        metadata_json = item$json %||% NULL,
        source_level = key
      ))
    }
  }

  NULL
}

resolve_minimal_viewer_source <- function(cfg, terminal_outputs = NULL) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  source_level <- viewer_cfg$source_level %||% viewer_cfg$input_level %||% "combined"

  from_terminal <- minimal_viewer_from_terminal_outputs(terminal_outputs, source_level)
  if (!is.null(from_terminal)) {
    return(from_terminal)
  }

  explicit_profile <- viewer_cfg$input_profile_tsv %||% NULL
  explicit_metadata <- viewer_cfg$input_metadata_json %||% NULL
  if (!is.null(explicit_profile)) {
    explicit_profile <- resolve_path_value(explicit_profile, cfg$root_dir %||% getwd())
  }
  if (!is.null(explicit_metadata)) {
    explicit_metadata <- resolve_path_value(explicit_metadata, cfg$root_dir %||% getwd())
  }

  if (!is.null(explicit_profile) && file.exists(explicit_profile)) {
    return(list(
      profile_tsv = explicit_profile,
      metadata_json = if (!is.null(explicit_metadata) && file.exists(explicit_metadata)) explicit_metadata else NULL,
      source_level = source_level
    ))
  }

  viewer_dir <- minimal_viewer_existing_viewer_dir(cfg)
  patterns <- minimal_viewer_level_patterns(source_level)
  profile_tsv <- minimal_viewer_latest_file(viewer_dir, patterns$profiles)
  metadata_json <- minimal_viewer_latest_file(viewer_dir, patterns$metadata)

  if (is.null(profile_tsv) && identical(tolower(source_level), "combined")) {
    fallback <- minimal_viewer_level_patterns("proteoform")
    profile_tsv <- minimal_viewer_latest_file(viewer_dir, fallback$profiles)
    metadata_json <- minimal_viewer_latest_file(viewer_dir, fallback$metadata)
    source_level <- "proteoform"
  }

  if (is.null(profile_tsv)) {
    return(NULL)
  }

  list(
    profile_tsv = profile_tsv,
    metadata_json = metadata_json,
    source_level = source_level
  )
}

minimal_viewer_read_metadata <- function(path) {
  if (is.null(path) || !file.exists(path)) {
    return(list())
  }
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    return(list())
  }
  tryCatch(jsonlite::fromJSON(path, simplifyVector = FALSE), error = function(e) list())
}

minimal_viewer_choose_id_column <- function(dt, cfg) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  candidates <- unique(c(
    viewer_cfg$id_column %||% NULL,
    "Viewer_ID",
    "id",
    "protein_id",
    "proteoform_id",
    "peptide_id",
    "Accession"
  ))
  hit <- candidates[candidates %in% names(dt)][1]
  if (is.na(hit) || is.null(hit)) {
    stop("Minimal viewer source table has no usable ID column.")
  }
  hit
}

minimal_viewer_limit_rows <- function(dt, profile_cols, max_rows = NULL) {
  if (is.null(max_rows) || is.na(max_rows)) {
    return(dt)
  }

  max_rows <- as.integer(max_rows)
  if (!is.finite(max_rows) || max_rows < 1L || nrow(dt) <= max_rows) {
    return(dt)
  }

  out <- data.table::copy(dt)
  score_dt <- out[, lapply(.SD, function(x) suppressWarnings(as.numeric(x))), .SDcols = profile_cols]
  out[, .minimal_viewer_total_intensity := rowSums(score_dt, na.rm = TRUE)]
  data.table::setorder(out, -.minimal_viewer_total_intensity)
  out <- out[seq_len(max_rows)]
  out[, .minimal_viewer_total_intensity := NULL]
  out[]
}

minimal_viewer_resolve_existing_file <- function(path_value, cfg) {
  if (is.null(path_value) || !nzchar(as.character(path_value))) {
    return(NULL)
  }
  path <- resolve_path_value(as.character(path_value), cfg$root_dir %||% getwd())
  if (file.exists(path)) path else NULL
}

minimal_viewer_resolve_dir <- function(path_value, cfg) {
  if (is.null(path_value) || !nzchar(as.character(path_value))) {
    return(NULL)
  }
  normalizePath(resolve_path_value(as.character(path_value), cfg$root_dir %||% getwd()), winslash = "/", mustWork = FALSE)
}

minimal_viewer_trace_features_dir <- function(cfg) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  path <- viewer_cfg$trace_features_dir %||% cfg$trace_features$output_dir %||% file.path(cfg$output_dir, "trace_features")
  minimal_viewer_resolve_dir(path, cfg)
}

minimal_viewer_interaction_scoring_dir <- function(cfg) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  path <- viewer_cfg$interaction_scoring_dir %||% cfg$interaction_scoring$output_dir %||% file.path(cfg$output_dir, "interaction_scoring")
  minimal_viewer_resolve_dir(path, cfg)
}

resolve_minimal_viewer_peptide_map_source <- function(cfg) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  explicit <- minimal_viewer_resolve_existing_file(viewer_cfg$input_peptide_map_tsv %||% NULL, cfg)
  if (!is.null(explicit)) {
    return(explicit)
  }

  trace_dir <- minimal_viewer_trace_features_dir(cfg)
  minimal_viewer_latest_file(
    trace_dir,
    c(
      cfg$trace_features$filenames$peptide_table %||% "ccprofiler_trace_features_peptide.tsv",
      "*trace_features_peptide*.tsv",
      "*peptide_map*.tsv",
      "*peptide*.tsv"
    )
  )
}

resolve_minimal_viewer_network_edges_source <- function(cfg) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  explicit <- minimal_viewer_resolve_existing_file(viewer_cfg$input_network_edges_tsv %||% NULL, cfg)
  if (!is.null(explicit)) {
    return(explicit)
  }

  interaction_dir <- minimal_viewer_interaction_scoring_dir(cfg)
  candidate_groups <- list(
    "interaction_pair_scores.tsv",
    "interaction_pair_scores.rds",
    "interaction_feature_network_edges.tsv",
    "interaction_feature_network_edges.rds",
    "interaction_candidate_complex_edges.tsv",
    "interaction_candidate_complex_edges.rds",
    c("*network_edges*.tsv", "*network_edges*.rds", "*edges*.tsv", "*edges*.rds")
  )
  for (patterns in candidate_groups) {
    candidate <- minimal_viewer_latest_file(interaction_dir, patterns)
    if (!is.null(candidate)) {
      return(candidate)
    }
  }
  NULL
}

resolve_minimal_viewer_annotation_source <- function(cfg) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  explicit <- minimal_viewer_resolve_existing_file(
    viewer_cfg$input_annotation_tsv %||% viewer_cfg$input_protein_annotation_tsv %||% NULL,
    cfg
  )
  if (!is.null(explicit)) {
    return(explicit)
  }

  candidates <- c(
    file.path(cfg$paths$prepared_dir %||% file.path(cfg$output_dir %||% "", "prepared_inputs"), "trace_annotation_enriched.tsv"),
    file.path(cfg$paths$prepared_dir %||% file.path(cfg$output_dir %||% "", "prepared_inputs"), "peptide_feature_annotation.tsv"),
    file.path(cfg$paths$prepared_dir %||% file.path(cfg$output_dir %||% "", "prepared_inputs"), "protein_features_uniprot.tsv"),
    file.path(cfg$output_dir %||% "", "prepared_inputs", "trace_annotation_enriched.tsv"),
    file.path(cfg$output_dir %||% "", "prepared_inputs", "peptide_feature_annotation.tsv"),
    file.path(cfg$output_dir %||% "", "prepared_inputs", "protein_features_uniprot.tsv"),
    cfg$paths$protein_annotation %||% NULL,
    cfg$paths$trace_annotation %||% NULL
  )
  candidates <- unique(candidates[!is.na(candidates) & nzchar(candidates)])

  for (candidate in candidates) {
    path <- minimal_viewer_resolve_existing_file(candidate, cfg)
    if (!is.null(path)) {
      return(path)
    }
  }

  NULL
}

resolve_minimal_viewer_peptide_annotation_sources <- function(cfg) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  explicit <- c(
    viewer_cfg$input_peptide_annotation_tsv %||% NULL,
    viewer_cfg$input_trace_annotation_tsv %||% NULL
  )
  candidates <- c(
    explicit,
    file.path(cfg$paths$prepared_dir %||% file.path(cfg$output_dir %||% "", "prepared_inputs"), "trace_annotation_enriched.tsv"),
    file.path(cfg$paths$prepared_dir %||% file.path(cfg$output_dir %||% "", "prepared_inputs"), "peptide_feature_annotation.tsv"),
    file.path(cfg$output_dir %||% "", "prepared_inputs", "trace_annotation_enriched.tsv"),
    file.path(cfg$output_dir %||% "", "prepared_inputs", "peptide_feature_annotation.tsv")
  )
  candidates <- unique(candidates[!is.na(candidates) & nzchar(candidates)])
  hits <- vapply(
    candidates,
    function(candidate) minimal_viewer_resolve_existing_file(candidate, cfg) %||% NA_character_,
    character(1),
    USE.NAMES = FALSE
  )
  unique(hits[!is.na(hits) & nzchar(hits)])
}

resolve_minimal_viewer_identified_ptm_source <- function(cfg) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  explicit <- c(
    viewer_cfg$input_identified_ptms_tsv %||% NULL,
    viewer_cfg$input_identified_ptms_rds %||% NULL,
    viewer_cfg$input_ptm_table_tsv %||% NULL,
    viewer_cfg$input_ptm_table_rds %||% NULL
  )

  artifact_candidate <- if (exists("artifact_file", mode = "function")) {
    tryCatch(artifact_file(cfg, "identified_ptms", must_exist = FALSE), error = function(e) NULL)
  } else {
    NULL
  }

  candidates <- c(
    explicit,
    artifact_candidate,
    file.path(cfg$paths$prepared_dir %||% file.path(cfg$output_dir %||% "", "prepared_inputs"), "identified_ptms.tsv"),
    file.path(cfg$output_dir %||% "", "prepared_inputs", "identified_ptms.tsv")
  )
  candidates <- unique(candidates[!is.na(candidates) & nzchar(candidates)])

  for (candidate in candidates) {
    path <- minimal_viewer_resolve_existing_file(candidate, cfg)
    if (!is.null(path)) {
      return(path)
    }
  }

  NULL
}
resolve_minimal_viewer_reference_uniprot_feature_source <- function(cfg) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  explicit <- c(
    viewer_cfg$input_reference_uniprot_features_tsv %||% NULL,
    viewer_cfg$input_reference_uniprot_features_rds %||% NULL,
    viewer_cfg$input_protein_features_uniprot_tsv %||% NULL,
    viewer_cfg$input_protein_features_uniprot_rds %||% NULL
  )

  artifact_candidate <- if (exists("artifact_file", mode = "function")) {
    tryCatch(artifact_file(cfg, "protein_features_uniprot", must_exist = TRUE), error = function(e) NULL)
  } else {
    NULL
  }

  candidates <- c(
    explicit,
    artifact_candidate,
    file.path(cfg$paths$prepared_dir %||% file.path(cfg$output_dir %||% "", "prepared_inputs"), "protein_features_uniprot.tsv"),
    file.path(cfg$output_dir %||% "", "prepared_inputs", "protein_features_uniprot.tsv")
  )
  candidates <- unique(candidates[!is.na(candidates) & nzchar(candidates)])

  for (candidate in candidates) {
    path <- minimal_viewer_resolve_existing_file(candidate, cfg)
    if (!is.null(path)) {
      return(path)
    }
  }

  NULL
}

resolve_minimal_viewer_point_stats_source <- function(cfg) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  explicit <- minimal_viewer_resolve_existing_file(
    viewer_cfg$input_normalized_long_rds %||%
      viewer_cfg$input_normalized_long_tsv %||%
      viewer_cfg$input_point_stats_source %||%
      NULL,
    cfg
  )
  if (!is.null(explicit)) {
    return(explicit)
  }

  artifact_candidate <- if (exists("artifact_file", mode = "function")) {
    tryCatch(artifact_file(cfg, "normalized_input_long", must_exist = FALSE), error = function(e) NULL)
  } else {
    NULL
  }

  candidates <- c(
    artifact_candidate,
    file.path(cfg$paths$prepared_dir %||% file.path(cfg$output_dir %||% "", "prepared_inputs"), "normalized_input_long_loess.rds"),
    file.path(cfg$paths$prepared_dir %||% file.path(cfg$output_dir %||% "", "prepared_inputs"), "normalized_input_long_loess.tsv.gz"),
    file.path(cfg$output_dir %||% "", "normalized", cfg$normalization$normalized_long_table %||% "diann_normalized_input_long_loess.tsv.gz")
  )
  candidates <- unique(candidates[!is.na(candidates) & nzchar(candidates)])

  for (candidate in candidates) {
    path <- minimal_viewer_resolve_existing_file(candidate, cfg)
    if (!is.null(path)) {
      return(path)
    }
  }

  NULL
}

minimal_viewer_first_existing_value <- function(dt, candidates, default = NA_character_) {
  hit <- candidates[candidates %in% names(dt)][1]
  if (is.na(hit) || is.null(hit)) {
    return(rep(default, nrow(dt)))
  }
  dt[[hit]]
}

minimal_viewer_first_existing_column <- function(dt, candidates) {
  hit <- candidates[candidates %in% names(dt)][1]
  if (is.na(hit) || is.null(hit)) {
    return(NULL)
  }
  hit
}

minimal_viewer_first_non_empty_character <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) < 1) {
    return(NA_character_)
  }
  x[[1]]
}

minimal_viewer_blank_false_tokens <- function(x) {
  out <- as.character(x)
  token <- tolower(trimws(out))
  out[is.na(out) | token %in% c("", "n", "no", "false", "0", "none", "na", "nan", "null")] <- NA_character_
  out
}

minimal_viewer_first_finite_numeric <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) < 1) {
    return(NA_real_)
  }
  x[[1]]
}

minimal_viewer_min_finite_numeric <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) < 1) {
    return(NA_real_)
  }
  min(x, na.rm = TRUE)
}

minimal_viewer_non_empty <- function(x) {
  !is.na(x) & nzchar(as.character(x))
}

minimal_viewer_profile_protein_id <- function(dt, id_col = NULL) {
  n <- nrow(dt)
  blank <- rep(NA_character_, n)
  feature_type <- tolower(as.character(if ("feature_type" %in% names(dt)) dt[["feature_type"]] else blank))
  viewer_id <- as.character(if (!is.null(id_col) && id_col %in% names(dt)) dt[[id_col]] else if ("Viewer_ID" %in% names(dt)) dt[["Viewer_ID"]] else blank)
  accession <- as.character(if ("Accession" %in% names(dt)) dt[["Accession"]] else blank)
  uniprot_id <- as.character(if ("Uniprot_ID" %in% names(dt)) dt[["Uniprot_ID"]] else blank)
  protein_id <- as.character(if ("protein_id" %in% names(dt)) dt[["protein_id"]] else blank)

  out <- protein_id
  peptide_from_uniprot <- feature_type == "peptide" & minimal_viewer_non_empty(uniprot_id)
  out[peptide_from_uniprot] <- uniprot_id[peptide_from_uniprot]

  needs_accession <- !minimal_viewer_non_empty(out) & minimal_viewer_non_empty(accession)
  out[needs_accession] <- ifelse(
    feature_type[needs_accession] == "proteoform",
    accession[needs_accession],
    sub("_[0-9]+$", "", accession[needs_accession])
  )

  needs_uniprot <- !minimal_viewer_non_empty(out) & minimal_viewer_non_empty(uniprot_id)
  out[needs_uniprot] <- uniprot_id[needs_uniprot]

  needs_viewer <- !minimal_viewer_non_empty(out) & minimal_viewer_non_empty(viewer_id)
  out[needs_viewer] <- ifelse(
    feature_type[needs_viewer] == "proteoform",
    sub("_[0-9]+$", "", viewer_id[needs_viewer]),
    viewer_id[needs_viewer]
  )

  out
}

minimal_viewer_annotation_table <- function(path) {
  empty <- data.table::data.table(
    protein_id = character(),
    gene_name = character(),
    protein_name = character(),
    monomer_mw_kda = numeric()
  )

  if (is.null(path) || !file.exists(path)) {
    return(empty)
  }

  dt <- minimal_viewer_read_table_or_rds(path)
  if (nrow(dt) < 1) {
    return(empty)
  }

  mass <- suppressWarnings(as.numeric(minimal_viewer_first_existing_value(
    dt,
    c("monomer_mw_kda", "expected_monomer_mw_kda", "mass_kda", "Pred. Protein MW [kDa]", "Mass", "mass"),
    default = NA_real_
  )))
  finite_mass <- mass[is.finite(mass)]
  if (length(finite_mass) > 0 && stats::median(finite_mass, na.rm = TRUE) > 1000) {
    mass <- mass / 1000
  }

  out <- data.table::data.table(
    protein_id = as.character(minimal_viewer_first_existing_value(
      dt,
      c("protein_id", "protein_accession", "uniprot_accession", "Accession", "Uniprot_ID", "uniprot_id")
    )),
    gene_name = as.character(minimal_viewer_first_existing_value(
      dt,
      c("gene_name", "Gene Names (primary)", "gene_symbol", "Gene", "gene", "GN"),
      default = NA_character_
    )),
    protein_name = as.character(minimal_viewer_first_existing_value(
      dt,
      c("protein_name", "Protein names", "protein_names", "Protein name", "protein_description"),
      default = NA_character_
    )),
    monomer_mw_kda = mass
  )

  out <- out[!is.na(protein_id) & nzchar(protein_id)]
  if (nrow(out) < 1) {
    return(empty)
  }

  out[, .(
    gene_name = minimal_viewer_first_non_empty_character(gene_name),
    protein_name = minimal_viewer_first_non_empty_character(protein_name),
    monomer_mw_kda = minimal_viewer_first_finite_numeric(monomer_mw_kda)
  ), by = protein_id]
}

minimal_viewer_enrich_profile_annotation <- function(dt, annotation_path, id_col = NULL) {
  ann <- minimal_viewer_annotation_table(annotation_path)
  if (nrow(ann) < 1) {
    return(dt)
  }

  out <- data.table::copy(data.table::as.data.table(dt))
  out[, .minimal_viewer_row_order := .I]
  out[, .minimal_viewer_protein_id := minimal_viewer_profile_protein_id(.SD, id_col)]

  out <- merge(
    out,
    ann,
    by.x = ".minimal_viewer_protein_id",
    by.y = "protein_id",
    all.x = TRUE,
    sort = FALSE
  )
  data.table::setorder(out, .minimal_viewer_row_order)

  if (!"Gene" %in% names(out)) {
    out[, Gene := NA_character_]
  }
  if (!"Protein name" %in% names(out)) {
    out[, `Protein name` := NA_character_]
  }
  if (!"Pred. Protein MW [kDa]" %in% names(out)) {
    out[, `Pred. Protein MW [kDa]` := NA_real_]
  }
  out[, Gene := as.character(Gene)]
  out[, `Protein name` := as.character(`Protein name`)]
  out[, `Pred. Protein MW [kDa]` := suppressWarnings(as.numeric(`Pred. Protein MW [kDa]`))]

  gene_fill <- (!minimal_viewer_non_empty(out[["Gene"]])) & minimal_viewer_non_empty(out[["gene_name"]])
  if (any(gene_fill, na.rm = TRUE)) {
    out[gene_fill, Gene := gene_name]
  }

  name_fill <- (!minimal_viewer_non_empty(out[["Protein name"]])) & minimal_viewer_non_empty(out[["protein_name"]])
  if (any(name_fill, na.rm = TRUE)) {
    out[name_fill, `Protein name` := protein_name]
  }

  existing_mw <- suppressWarnings(as.numeric(out[["Pred. Protein MW [kDa]"]]))
  mw_fill <- !is.finite(existing_mw) & is.finite(out[["monomer_mw_kda"]])
  if (any(mw_fill, na.rm = TRUE)) {
    out[mw_fill, `Pred. Protein MW [kDa]` := monomer_mw_kda]
  }

  out[, c(".minimal_viewer_row_order", ".minimal_viewer_protein_id", "gene_name", "protein_name", "monomer_mw_kda") := NULL]
  out[]
}

minimal_viewer_read_table_or_rds <- function(path) {
  if (is.null(path) || !file.exists(path)) {
    return(NULL)
  }
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    return(data.table::as.data.table(readRDS(path)))
  }
  data.table::fread(path, showProgress = FALSE)
}

minimal_viewer_enrich_peptide_protein_names <- function(peptide_map_dt, annotation_path = NULL) {
  out <- data.table::copy(data.table::as.data.table(peptide_map_dt))
  if (nrow(out) < 1 || is.null(annotation_path) || !file.exists(annotation_path)) {
    return(out[])
  }
  ann <- minimal_viewer_annotation_table(annotation_path)
  if (nrow(ann) < 1 || !"protein_name" %in% names(ann)) {
    return(out[])
  }
  ann <- unique(ann[!is.na(protein_id) & nzchar(protein_id), .(protein_id, protein_name)], by = "protein_id")
  if (nrow(ann) < 1) {
    return(out[])
  }
  if (!"protein_name" %in% names(out)) {
    out[, protein_name := NA_character_]
  }
  out <- merge(out, ann, by = "protein_id", all.x = TRUE, sort = FALSE, suffixes = c("", ".annotation"))
  fill <- (is.na(out$protein_name) | !nzchar(as.character(out$protein_name))) &
    !is.na(out$protein_name.annotation) & nzchar(as.character(out$protein_name.annotation))
  out[fill, protein_name := protein_name.annotation]
  out[, protein_name.annotation := NULL]
  out[]
}
minimal_viewer_build_point_stats <- function(path, profile_dt, peptide_map_dt = NULL, id_col = NULL) {
  empty <- data.table::data.table(
    profile_id = character(),
    profile_col = character(),
    n_identified_peptides = integer(),
    raw_intensity = numeric(),
    normalized_intensity = numeric()
  )

  source_dt <- minimal_viewer_read_table_or_rds(path)
  if (is.null(source_dt) || nrow(source_dt) < 1) {
    return(empty)
  }

  required <- c("profile_col", "protein_id", "peptide_id")
  if (!all(required %in% names(source_dt))) {
    return(empty)
  }

  raw_col <- minimal_viewer_first_existing_column(source_dt, c("Intensity_raw", "raw_intensity", "Intensity"))
  norm_col <- minimal_viewer_first_existing_column(source_dt, c("Intensity_loess", "normalized_intensity", "Intensity"))
  if (is.null(raw_col) && is.null(norm_col)) {
    return(empty)
  }

  point_dt <- data.table::data.table(
    profile_col = as.character(source_dt[["profile_col"]]),
    protein_id = as.character(source_dt[["protein_id"]]),
    peptide_id = as.character(source_dt[["peptide_id"]]),
    raw_intensity = if (!is.null(raw_col)) suppressWarnings(as.numeric(source_dt[[raw_col]])) else NA_real_,
    normalized_intensity = if (!is.null(norm_col)) suppressWarnings(as.numeric(source_dt[[norm_col]])) else NA_real_
  )
  point_dt <- point_dt[
    !is.na(profile_col) & nzchar(profile_col) &
      !is.na(protein_id) & nzchar(protein_id) &
      !is.na(peptide_id) & nzchar(peptide_id)
  ]
  if (nrow(point_dt) < 1) {
    return(empty)
  }

  profile_ref <- data.table::copy(data.table::as.data.table(profile_dt))
  if (is.null(id_col) || !id_col %in% names(profile_ref)) {
    return(empty)
  }
  profile_ref[, profile_id := as.character(profile_ref[[id_col]])]
  profile_ref[, profile_protein_id := minimal_viewer_profile_protein_id(.SD, id_col)]
  profile_ref[, profile_feature_type := tolower(as.character(if ("feature_type" %in% names(profile_ref)) feature_type else NA_character_))]
  profile_ids <- unique(profile_ref$profile_id[!is.na(profile_ref$profile_id) & nzchar(profile_ref$profile_id)])
  protein_ids <- unique(profile_ref$profile_protein_id[!is.na(profile_ref$profile_protein_id) & nzchar(profile_ref$profile_protein_id)])
  point_dt <- point_dt[protein_id %in% protein_ids]

  summarize_points <- function(dt, id_col_name) {
    if (nrow(dt) < 1) {
      return(empty)
    }
    dt[, .(
      n_identified_peptides = data.table::uniqueN(peptide_id),
      raw_intensity = sum(raw_intensity, na.rm = TRUE),
      normalized_intensity = sum(normalized_intensity, na.rm = TRUE)
    ), by = .(profile_id = get(id_col_name), profile_col)]
  }

  protein_stats <- summarize_points(point_dt, "protein_id")

  proteoform_stats <- empty
  if (!is.null(peptide_map_dt) && nrow(peptide_map_dt) > 0 && all(c("protein_id", "peptide_id", "proteoform_id") %in% names(peptide_map_dt))) {
    map_dt <- unique(data.table::as.data.table(peptide_map_dt)[
      !is.na(proteoform_id) & nzchar(proteoform_id),
      .(
        protein_id = as.character(protein_id),
        peptide_id = as.character(peptide_id),
        proteoform_id = as.character(proteoform_id)
      )
    ])
    map_dt <- map_dt[proteoform_id %in% profile_ids]
    if (nrow(map_dt) > 0) {
      mapped <- merge(point_dt, map_dt, by = c("protein_id", "peptide_id"), allow.cartesian = TRUE)
      proteoform_stats <- summarize_points(mapped, "proteoform_id")
    }
  }

  peptide_stats <- point_dt[peptide_id %in% profile_ids, .(
    n_identified_peptides = data.table::uniqueN(peptide_id),
    raw_intensity = sum(raw_intensity, na.rm = TRUE),
    normalized_intensity = sum(normalized_intensity, na.rm = TRUE)
  ), by = .(profile_id = peptide_id, profile_col)]

  out <- data.table::rbindlist(list(protein_stats, proteoform_stats, peptide_stats), use.names = TRUE, fill = TRUE)
  out <- out[profile_id %in% profile_ids]
  out <- unique(out, by = c("profile_id", "profile_col"))
  data.table::setorder(out, profile_id, profile_col)
  out[]
}

minimal_viewer_build_peptide_evidence <- function(path,
                                                  profile_dt,
                                                  peptide_map_dt = NULL,
                                                  id_col = NULL,
                                                  profile_cols = NULL) {
  empty <- data.table::data.table(
    profile_id = character(),
    profile_index = integer(),
    peptide_id = character(),
    peptide_sequence = character(),
    modified_sequence = character(),
    raw_intensity = numeric(),
    normalized_intensity = numeric(),
    q_value = numeric()
  )

  source_dt <- minimal_viewer_read_table_or_rds(path)
  if (is.null(source_dt) || nrow(source_dt) < 1) {
    return(empty)
  }

  required <- c("profile_col", "protein_id", "peptide_id")
  if (!all(required %in% names(source_dt))) {
    return(empty)
  }

  raw_col <- minimal_viewer_first_existing_column(source_dt, c("Intensity_raw", "raw_intensity", "Intensity"))
  norm_col <- minimal_viewer_first_existing_column(source_dt, c("Intensity_loess", "normalized_intensity", "Intensity"))
  if (is.null(raw_col) && is.null(norm_col)) {
    return(empty)
  }

  profile_ref <- data.table::copy(data.table::as.data.table(profile_dt))
  if (is.null(id_col) || !id_col %in% names(profile_ref)) {
    return(empty)
  }
  if (is.null(profile_cols)) {
    profile_cols <- grep("^[^|]+\\|[1-9][0-9]*$", names(profile_ref), value = TRUE)
  }
  profile_cols <- as.character(profile_cols)
  if (length(profile_cols) < 1) {
    return(empty)
  }

  profile_ref[, profile_id := as.character(profile_ref[[id_col]])]
  profile_ref[, profile_protein_id := minimal_viewer_profile_protein_id(.SD, id_col)]
  profile_ref[, profile_feature_type := tolower(as.character(if ("feature_type" %in% names(profile_ref)) feature_type else NA_character_))]
  profile_ref <- profile_ref[
    profile_feature_type %in% c("protein", "proteoform") &
      !is.na(profile_id) & nzchar(profile_id) &
      !is.na(profile_protein_id) & nzchar(profile_protein_id)
  ]
  if (nrow(profile_ref) < 1) {
    return(empty)
  }

  profile_col_map <- data.table::data.table(
    profile_col = profile_cols,
    profile_index = seq_along(profile_cols)
  )
  sequence_col <- minimal_viewer_first_existing_column(source_dt, c("Sequence", "peptide_sequence", "sequence"))
  modified_col <- minimal_viewer_first_existing_column(source_dt, c("modified_sequence", "Modified.Sequence", "modified_peptide"))
  q_col <- minimal_viewer_first_existing_column(source_dt, c("q_value", "Q.Value", "qvalue", "Qvalue"))

  point_dt <- data.table::data.table(
    profile_col = as.character(source_dt[["profile_col"]]),
    protein_id = as.character(source_dt[["protein_id"]]),
    peptide_id = as.character(source_dt[["peptide_id"]]),
    peptide_sequence = if (!is.null(sequence_col)) as.character(source_dt[[sequence_col]]) else NA_character_,
    modified_sequence = if (!is.null(modified_col)) as.character(source_dt[[modified_col]]) else NA_character_,
    raw_intensity = if (!is.null(raw_col)) suppressWarnings(as.numeric(source_dt[[raw_col]])) else NA_real_,
    normalized_intensity = if (!is.null(norm_col)) suppressWarnings(as.numeric(source_dt[[norm_col]])) else NA_real_,
    q_value = if (!is.null(q_col)) suppressWarnings(as.numeric(source_dt[[q_col]])) else NA_real_
  )
  point_dt <- point_dt[
    !is.na(profile_col) & nzchar(profile_col) &
      !is.na(protein_id) & nzchar(protein_id) &
      !is.na(peptide_id) & nzchar(peptide_id)
  ]
  if (nrow(point_dt) < 1) {
    return(empty)
  }
  point_dt <- merge(point_dt, profile_col_map, by = "profile_col", all = FALSE, sort = FALSE)
  point_dt <- point_dt[protein_id %in% unique(profile_ref$profile_protein_id)]
  if (nrow(point_dt) < 1) {
    return(empty)
  }

  map_dt <- data.table::data.table(
    protein_id = character(),
    peptide_id = character(),
    proteoform_id = character(),
    map_peptide_sequence = character(),
    map_modified_sequence = character()
  )
  if (!is.null(peptide_map_dt) && nrow(peptide_map_dt) > 0 && all(c("protein_id", "peptide_id") %in% names(peptide_map_dt))) {
    peptide_map_ref <- data.table::as.data.table(peptide_map_dt)
    if (!"proteoform_id" %in% names(peptide_map_ref)) {
      peptide_map_ref[, proteoform_id := NA_character_]
    }
    if (!"peptide_sequence" %in% names(peptide_map_ref)) {
      peptide_map_ref[, peptide_sequence := NA_character_]
    }
    if (!"modified_sequence" %in% names(peptide_map_ref)) {
      peptide_map_ref[, modified_sequence := NA_character_]
    }
    map_dt <- unique(peptide_map_ref[
      !is.na(protein_id) & nzchar(protein_id) &
        !is.na(peptide_id) & nzchar(peptide_id),
      .(
        protein_id = as.character(protein_id),
        peptide_id = as.character(peptide_id),
        proteoform_id = as.character(proteoform_id),
        map_peptide_sequence = as.character(peptide_sequence),
        map_modified_sequence = as.character(modified_sequence)
      )
    ])
    label_dt <- map_dt[, .(
      map_peptide_sequence = minimal_viewer_first_non_empty_character(map_peptide_sequence),
      map_modified_sequence = minimal_viewer_first_non_empty_character(map_modified_sequence)
    ), by = .(protein_id, peptide_id)]
    point_dt <- merge(point_dt, label_dt, by = c("protein_id", "peptide_id"), all.x = TRUE, sort = FALSE)
    fill_sequence <- (!minimal_viewer_non_empty(point_dt$peptide_sequence)) & minimal_viewer_non_empty(point_dt$map_peptide_sequence)
    if (any(fill_sequence, na.rm = TRUE)) {
      point_dt[fill_sequence, peptide_sequence := map_peptide_sequence]
    }
    fill_modified <- (!minimal_viewer_non_empty(point_dt$modified_sequence)) & minimal_viewer_non_empty(point_dt$map_modified_sequence)
    if (any(fill_modified, na.rm = TRUE)) {
      point_dt[fill_modified, modified_sequence := map_modified_sequence]
    }
    point_dt[, c("map_peptide_sequence", "map_modified_sequence") := NULL]
  }

  point_dt[is.na(peptide_sequence) | !nzchar(peptide_sequence), peptide_sequence := peptide_id]
  point_dt[is.na(modified_sequence) | !nzchar(modified_sequence), modified_sequence := peptide_sequence]
  point_dt <- point_dt[, .(
    peptide_sequence = minimal_viewer_first_non_empty_character(peptide_sequence),
    modified_sequence = minimal_viewer_first_non_empty_character(modified_sequence),
    raw_intensity = sum(raw_intensity, na.rm = TRUE),
    normalized_intensity = sum(normalized_intensity, na.rm = TRUE),
    q_value = minimal_viewer_min_finite_numeric(q_value)
  ), by = .(profile_index, protein_id, peptide_id)]

  protein_ref <- unique(profile_ref[profile_feature_type == "protein", .(
    protein_id = profile_protein_id,
    profile_id
  )])
  protein_evidence <- if (nrow(protein_ref) > 0) {
    merge(point_dt, protein_ref, by = "protein_id", allow.cartesian = TRUE, sort = FALSE)
  } else {
    empty
  }

  proteoform_evidence <- empty
  proteoform_ref <- unique(profile_ref[profile_feature_type == "proteoform", .(
    profile_id,
    proteoform_id = profile_id
  )])
  if (nrow(proteoform_ref) > 0 && nrow(map_dt) > 0 && "proteoform_id" %in% names(map_dt)) {
    proteoform_map <- unique(map_dt[
      proteoform_id %in% proteoform_ref$proteoform_id,
      .(
        protein_id,
        peptide_id,
        proteoform_id
      )
    ])
    if (nrow(proteoform_map) > 0) {
      proteoform_evidence <- merge(point_dt, proteoform_map, by = c("protein_id", "peptide_id"), allow.cartesian = TRUE, sort = FALSE)
      proteoform_evidence <- merge(proteoform_evidence, proteoform_ref, by = "proteoform_id", all.x = TRUE, sort = FALSE)
    }
  }

  evidence_cols <- c("profile_id", "profile_index", "peptide_id", "peptide_sequence", "modified_sequence", "raw_intensity", "normalized_intensity", "q_value")
  out <- data.table::rbindlist(
    list(
      protein_evidence[, intersect(evidence_cols, names(protein_evidence)), with = FALSE],
      proteoform_evidence[, intersect(evidence_cols, names(proteoform_evidence)), with = FALSE]
    ),
    use.names = TRUE,
    fill = TRUE
  )
  if (nrow(out) < 1) {
    return(empty)
  }
  out <- out[!is.na(profile_id) & nzchar(profile_id)]
  out <- out[, .(
    peptide_sequence = minimal_viewer_first_non_empty_character(peptide_sequence),
    modified_sequence = minimal_viewer_first_non_empty_character(modified_sequence),
    raw_intensity = sum(raw_intensity, na.rm = TRUE),
    normalized_intensity = sum(normalized_intensity, na.rm = TRUE),
    q_value = minimal_viewer_min_finite_numeric(q_value)
  ), by = .(profile_id, profile_index, peptide_id)]
  data.table::setorder(out, profile_id, profile_index, peptide_sequence, modified_sequence, peptide_id)
  out[]
}

minimal_viewer_peptide_evidence_bucket <- function(profile_id, bucket_count) {
  bucket_count <- as.integer(bucket_count %||% 0L)
  profile_id <- as.character(profile_id %||% "")
  if (bucket_count < 1L) {
    return(rep(0L, length(profile_id)))
  }
  vapply(profile_id, function(value) {
    chars <- utf8ToInt(value %||% "")
    if (length(chars) < 1) {
      return(0L)
    }
    as.integer(sum(chars) %% bucket_count)
  }, integer(1), USE.NAMES = FALSE)
}

minimal_viewer_write_peptide_evidence_shards <- function(peptide_evidence_dt,
                                                         shard_dir,
                                                         bucket_count = 64L) {
  bucket_count <- as.integer(bucket_count %||% 64L)
  bucket_count <- min(max(bucket_count, 1L), 256L)
  ensure_dir_path(shard_dir)
  old_files <- list.files(
    shard_dir,
    pattern = "^profile_peptide_evidence_[0-9]+\\.tsv$",
    full.names = TRUE
  )
  if (length(old_files) > 0) {
    unlink(old_files, recursive = FALSE, force = TRUE)
  }

  files <- stats::setNames(vector("list", bucket_count), as.character(seq.int(0L, bucket_count - 1L)))
  if (nrow(peptide_evidence_dt) < 1 || !"profile_id" %in% names(peptide_evidence_dt)) {
    return(files)
  }

  dt <- data.table::copy(data.table::as.data.table(peptide_evidence_dt))
  dt[, .minimal_viewer_evidence_bucket := minimal_viewer_peptide_evidence_bucket(profile_id, bucket_count)]
  for (bucket in sort(unique(dt$.minimal_viewer_evidence_bucket))) {
    file_name <- sprintf("profile_peptide_evidence_%03d.tsv", as.integer(bucket))
    file_path <- file.path(shard_dir, file_name)
    out <- dt[.minimal_viewer_evidence_bucket == bucket]
    out[, .minimal_viewer_evidence_bucket := NULL]
    data.table::fwrite(out, file_path, sep = "\t")
    files[[as.character(bucket)]] <- file.path(basename(shard_dir), file_name)
  }
  files
}

minimal_viewer_profile_key_set <- function(dt, id_col = NULL) {
  if (is.null(dt) || nrow(dt) < 1) {
    return(character())
  }

  key_cols <- unique(c(
    id_col %||% NULL,
    "Viewer_ID",
    "id",
    "Accession",
    "Uniprot_ID",
    "protein_id",
    "proteoform_id",
    "peptide_id"
  ))
  key_cols <- key_cols[key_cols %in% names(dt)]
  if (length(key_cols) < 1) {
    return(character())
  }

  keys <- unique(as.character(unlist(dt[, key_cols, with = FALSE], use.names = FALSE)))
  keys[!is.na(keys) & nzchar(keys)]
}

minimal_viewer_filter_by_profile_keys <- function(dt, key_cols, profile_keys) {
  if (nrow(dt) < 1 || length(profile_keys) < 1) {
    return(dt)
  }

  key_cols <- key_cols[key_cols %in% names(dt)]
  if (length(key_cols) < 1) {
    return(dt)
  }

  keep <- Reduce(
    `|`,
    lapply(key_cols, function(col) as.character(dt[[col]]) %in% profile_keys)
  )
  if (any(keep, na.rm = TRUE)) {
    dt <- dt[keep %in% TRUE]
  }
  dt[]
}

minimal_viewer_standardize_peptide_annotation <- function(path) {
  empty <- data.table::data.table(
    protein_id = character(),
    gene_name = character(),
    protein_name = character(),
    proteoform_id = character(),
    proteoform_label = character(),
    peptide_feature_id = character(),
    peptide_id = character(),
    peptide_sequence = character(),
    modified_sequence = character(),
    start = numeric(),
    end = numeric(),
    protein_length = numeric(),
    protein_sequence = character(),
    cleavage_specificity_class = character(),
    is_semi_specific = logical(),
    semi_specific_side = character(),
    n_terminal_feature = character(),
    modification_class = character(),
    terminer_feature_type = character(),
    identified_ptm_summary = character(),
    identified_ptm_class = character(),
    has_identified_ptm = character(),
    overlaps_uniprot_processing_feature = character(),
    overlapping_processing_features = character(),
    contains_uniprot_modification_site = character(),
    contained_uniprot_modification_sites = character(),
    reference_uniprot_modification_sites = character(),
    reference_uniprot_modification_classes = character(),
    terminer_formylation_context = character(),
    annotation_warnings = character()
  )

  if (is.null(path) || !file.exists(path)) {
    return(empty)
  }

  dt <- minimal_viewer_read_table_or_rds(path)
  if (nrow(dt) < 1) {
    return(empty)
  }

  out <- data.table::data.table(
    condition = as.character(minimal_viewer_first_existing_value(dt, c("condition", "Condition"))),
    protein_id = as.character(minimal_viewer_first_existing_value(dt, c("protein_id", "Accession", "accession"))),
    gene_name = as.character(minimal_viewer_first_existing_value(dt, c("gene_name", "Gene", "gene"), default = NA_character_)),
    protein_name = as.character(minimal_viewer_first_existing_value(dt, c("protein_name", "Protein names", "protein_names", "Protein name", "protein_description"), default = NA_character_)),
    proteoform_id = as.character(minimal_viewer_first_existing_value(dt, c("proteoform_id", "entity_id"), default = NA_character_)),
    proteoform_label = as.character(minimal_viewer_first_existing_value(dt, c("proteoform_label", "proteoform_display_label"), default = NA_character_)),
    peptide_feature_id = as.character(minimal_viewer_first_existing_value(dt, c("peptide_feature_id", "feature_id"), default = NA_character_)),
    peptide_id = as.character(minimal_viewer_first_existing_value(dt, c("peptide_id", "profile_id", "id"), default = NA_character_)),
    peptide_sequence = as.character(minimal_viewer_first_existing_value(dt, c("peptide_sequence", "Sequence", "sequence", "terminer_peptide"), default = NA_character_)),
    modified_sequence = as.character(minimal_viewer_first_existing_value(dt, c("modified_sequence", "Modified.Sequence", "modified_peptide", "terminer_modified_sequence", "terminer_modified_sequence_input"), default = NA_character_)),
    start = suppressWarnings(as.numeric(minimal_viewer_first_existing_value(dt, c("start", "peptide_position_start", "PeptidePositionStart", "peptide_start_in_protein", "terminer_peptide_start"), default = NA_real_))),
    end = suppressWarnings(as.numeric(minimal_viewer_first_existing_value(dt, c("end", "peptide_position_end", "PeptidePositionEnd", "peptide_end_in_protein", "terminer_peptide_end"), default = NA_real_))),
    protein_length = suppressWarnings(as.numeric(minimal_viewer_first_existing_value(dt, c("protein_length", "terminer_protein_length"), default = NA_real_))),
    protein_sequence = as.character(minimal_viewer_first_existing_value(dt, c("protein_sequence", "terminer_protein_sequence"), default = NA_character_)),
    cleavage_specificity_class = as.character(minimal_viewer_first_existing_value(dt, c("cleavage_specificity_class", "terminer_specificity"), default = NA_character_)),
    is_semi_specific = as.character(minimal_viewer_first_existing_value(dt, c("is_semi_specific", "semi_specificity", "cleavage_specificity_class", "semi_specific_side"), default = NA_character_)),
    semi_specific_side = as.character(minimal_viewer_first_existing_value(dt, c("semi_specific_side"), default = NA_character_)),
    n_terminal_feature = as.character(minimal_viewer_first_existing_value(dt, c("n_terminal_feature", "peptide_n_term", "inferred_neo_n_terminus", "terminer_nterm_modif", "terminer_nterm_modif_peptide"), default = NA_character_)),
    modification_class = as.character(minimal_viewer_first_existing_value(dt, c("modification_class", "ptm_annotation", "ptm_sites", "ptm_localization", "ptm_summary", "terminer_assigned_modifications", "terminer_assigned_modifications_input"), default = NA_character_)),
    terminer_feature_type = as.character(minimal_viewer_first_existing_value(dt, c("terminer_feature_type", "processing_feature_source", "protein_feature_context"), default = NA_character_)),
    identified_ptm_summary = as.character(minimal_viewer_first_existing_value(dt, c("identified_ptm_summary", "ptm_summary"), default = NA_character_)),
    identified_ptm_class = as.character(minimal_viewer_first_existing_value(dt, c("identified_ptm_class", "ptm_class"), default = NA_character_)),
    has_identified_ptm = as.character(minimal_viewer_first_existing_value(dt, c("has_identified_ptm"), default = NA_character_)),
    overlaps_uniprot_processing_feature = as.character(minimal_viewer_first_existing_value(dt, c("overlaps_uniprot_processing_feature"), default = NA_character_)),
    overlapping_processing_features = as.character(minimal_viewer_first_existing_value(dt, c("overlapping_processing_features"), default = NA_character_)),
    contains_uniprot_modification_site = as.character(minimal_viewer_first_existing_value(dt, c("contains_uniprot_modification_site"), default = NA_character_)),
    contained_uniprot_modification_sites = as.character(minimal_viewer_first_existing_value(dt, c("contained_uniprot_modification_sites"), default = NA_character_)),
    reference_uniprot_modification_sites = as.character(minimal_viewer_first_existing_value(dt, c("reference_uniprot_modification_sites", "protein_uniprot_modification_sites", "uniprot_modification_sites"), default = NA_character_)),
    reference_uniprot_modification_classes = as.character(minimal_viewer_first_existing_value(dt, c("reference_uniprot_modification_classes", "reference_uniprot_modification_class"), default = NA_character_)),
    terminer_formylation_context = as.character(minimal_viewer_first_existing_value(dt, c("terminer_formylation_context"), default = NA_character_)),
    annotation_warnings = as.character(minimal_viewer_first_existing_value(dt, c("annotation_warnings", "ptm_annotation_warning", "uniprot_feature_annotation_warning"), default = NA_character_))
  )

  out[is.na(peptide_sequence) | !nzchar(peptide_sequence), peptide_sequence := peptide_id]
  out[is.na(modified_sequence) | !nzchar(modified_sequence), modified_sequence := peptide_sequence]
  blank_false_cols <- intersect(
    c(
      "n_terminal_feature",
      "modification_class",
      "terminer_feature_type",
      "identified_ptm_summary",
      "identified_ptm_class",
      "overlapping_processing_features",
      "contained_uniprot_modification_sites",
      "reference_uniprot_modification_sites",
      "reference_uniprot_modification_classes",
      "terminer_formylation_context",
      "annotation_warnings"
    ),
    names(out)
  )
  for (col in blank_false_cols) {
    data.table::set(out, j = col, value = minimal_viewer_blank_false_tokens(out[[col]]))
  }
  out[, identified_ptm_class := minimal_viewer_identified_ptm_class(
    modified_sequence = modified_sequence,
    peptide_sequence = peptide_sequence,
    n_terminal_feature = n_terminal_feature,
    modification_class = modification_class,
    identified_ptm_summary = identified_ptm_summary,
    terminer_formylation_context = terminer_formylation_context
  )]
  missing_reference_classes <- is.na(out$reference_uniprot_modification_classes) | !nzchar(out$reference_uniprot_modification_classes)
  out[missing_reference_classes, reference_uniprot_modification_classes := minimal_viewer_ptm_class_summary(reference_uniprot_modification_sites)]
  derived_proteoform_label <- minimal_viewer_proteoform_display_label(out$proteoform_id, out$gene_name, out$protein_id)
  replace_proteoform_label <- is.na(out$proteoform_label) |
    !nzchar(out$proteoform_label) |
    (
      minimal_viewer_non_empty(out$gene_name) &
        !is.na(out$proteoform_id) & nzchar(out$proteoform_id) &
        out$proteoform_label == out$proteoform_id
    )
  out[replace_proteoform_label, proteoform_label := derived_proteoform_label[replace_proteoform_label]]

  missing_feature_id <- is.na(out$peptide_feature_id) | !nzchar(out$peptide_feature_id)
  out[missing_feature_id & !is.na(protein_id) & nzchar(protein_id) & !is.na(peptide_id) & nzchar(peptide_id), peptide_feature_id := paste(protein_id, peptide_id, sep = "|")]
  missing_length <- !is.finite(out$protein_length) & !is.na(out$protein_sequence) & nzchar(out$protein_sequence)
  out[missing_length, protein_length := nchar(protein_sequence)]
  out[, is_semi_specific := {
    is_semi <- tolower(as.character(is_semi_specific)) %in% c("true", "1", "yes", "y", "semi", "semi-specific", "semi_specific")
    is_semi <- is_semi | grepl("semi", tolower(as.character(cleavage_specificity_class)), fixed = TRUE)
    side <- tolower(as.character(semi_specific_side))
    is_semi | (!is.na(side) & nzchar(side) & !side %in% c("none", "unknown"))
  }]
  out <- out[!is.na(protein_id) & nzchar(protein_id)]
  out <- unique(out, by = c("condition", "protein_id", "proteoform_id", "peptide_id", "modified_sequence", "start", "end"))
  data.table::setorder(out, protein_id, proteoform_id, start, end, peptide_id, na.last = TRUE)
  out[]
}

minimal_viewer_fill_missing_from_lookup <- function(dt, lookup, key_cols) {
  dt <- data.table::copy(data.table::as.data.table(dt))
  lookup <- data.table::as.data.table(lookup)
  key_cols <- intersect(key_cols, intersect(names(dt), names(lookup)))
  if (nrow(dt) < 1 || nrow(lookup) < 1 || length(key_cols) < 1) {
    return(dt)
  }
  lookup <- lookup[complete.cases(lookup[, key_cols, with = FALSE])]
  if (nrow(lookup) < 1) {
    return(dt)
  }
  lookup_cols <- setdiff(names(lookup), key_cols)
  if (length(lookup_cols) < 1) {
    return(dt)
  }
  lookup[, .minimal_viewer_lookup_score := rowSums(as.data.frame(lapply(.SD, function(x) {
    if (is.numeric(x) || is.integer(x)) {
      as.integer(is.finite(x))
    } else if (is.logical(x)) {
      as.integer(!is.na(x))
    } else {
      as.integer(!is.na(x) & nzchar(as.character(x)))
    }
  }))), .SDcols = lookup_cols]
  data.table::setorder(lookup, -.minimal_viewer_lookup_score)
  lookup <- unique(lookup[, c(key_cols, lookup_cols), with = FALSE], by = key_cols)
  original_cols <- names(dt)
  lookup_names <- paste0(".lookup_", lookup_cols)
  data.table::setnames(lookup, lookup_cols, lookup_names)
  dt <- merge(dt, lookup, by = key_cols, all.x = TRUE, sort = FALSE)

  for (i in seq_along(lookup_cols)) {
    target_col <- lookup_cols[[i]]
    source_col <- lookup_names[[i]]
    if (!source_col %in% names(dt)) {
      next
    }
    if (!target_col %in% original_cols) {
      data.table::setnames(dt, source_col, target_col)
      next
    }
    target <- dt[[target_col]]
    source <- dt[[source_col]]
    if (is.numeric(target) || is.integer(target) || is.logical(target)) {
      missing <- !is.finite(suppressWarnings(as.numeric(target))) & is.finite(suppressWarnings(as.numeric(source)))
    } else {
      missing <- (is.na(target) | !nzchar(as.character(target))) & !is.na(source) & nzchar(as.character(source))
    }
    if (any(missing, na.rm = TRUE)) {
      data.table::set(dt, i = which(missing), j = target_col, value = source[missing])
    }
    dt[, (source_col) := NULL]
  }
  dt[]
}

minimal_viewer_mod_res_field <- function(block, field) {
  out <- rep(NA_character_, length(block))
  pattern <- paste0(".*/", field, "=(\"+)(.*?)(\\1)(?=\\s*;?\\s*/[A-Za-z_]+=|\\s*$)")
  has_field <- grepl(paste0("/", field, "="), block)
  out[has_field] <- sub(pattern, "\\2", block[has_field], perl = TRUE)
  out[!nzchar(out)] <- NA_character_
  out
}

minimal_viewer_ptm_class <- function(...) {
  values <- list(...)
  if (length(values) < 1) {
    return(character())
  }
  n <- max(vapply(values, length, integer(1)), 0L)
  if (n < 1) {
    return(character())
  }
  values <- lapply(values, function(value) rep(as.character(value %||% ""), length.out = n))
  text <- tolower(do.call(paste, c(values, sep = " ")))
  out <- rep("", n)
  out[grepl("formyl|n\\[29\\]|\\[29\\]", text, perl = TRUE)] <- "formyl"
  out[out == "" & grepl("phospho|phosphoryl", text, perl = TRUE)] <- "phospho"
  other <- out == "" &
    nzchar(trimws(text)) &
    !grepl("carbamidomethyl|\\bfalse\\b|\\bnone\\b|\\bna\\b|\\bnull\\b", text, perl = TRUE)
  out[other] <- "other"
  out
}

minimal_viewer_identified_ptm_class <- function(modified_sequence,
                                                peptide_sequence = NULL,
                                                n_terminal_feature = NULL,
                                                modification_class = NULL,
                                                identified_ptm_summary = NULL,
                                                terminer_formylation_context = NULL) {
  modified_sequence <- as.character(modified_sequence %||% "")
  n <- length(modified_sequence)
  peptide_sequence <- rep(as.character(peptide_sequence %||% ""), length.out = n)
  n_terminal_feature <- rep(as.character(n_terminal_feature %||% ""), length.out = n)
  modification_class <- rep(as.character(modification_class %||% ""), length.out = n)
  identified_ptm_summary <- rep(as.character(identified_ptm_summary %||% ""), length.out = n)
  terminer_formylation_context <- rep(as.character(terminer_formylation_context %||% ""), length.out = n)

  has_modified_site <- grepl("\\[[^]]+\\]", modified_sequence, perl = TRUE)
  annotation_text <- tolower(paste(
    n_terminal_feature,
    modification_class,
    identified_ptm_summary,
    terminer_formylation_context
  ))
  sequence_text <- tolower(modified_sequence)
  out <- rep("", n)
  out[has_modified_site & (grepl("formyl", annotation_text, perl = TRUE) | grepl("^n\\[29\\]", sequence_text, perl = TRUE))] <- "formyl"
  out[out == "" & has_modified_site & (grepl("phospho|phosphoryl", annotation_text, perl = TRUE) | grepl("phospho|phosphoryl", sequence_text, perl = TRUE))] <- "phospho"
  out
}

minimal_viewer_collapse_unique <- function(x, sep = "; ") {
  x <- as.character(x)
  x <- trimws(x[!is.na(x) & nzchar(trimws(x))])
  x <- unique(x)
  if (length(x) < 1) "" else paste(x, collapse = sep)
}

minimal_viewer_ptm_display_class <- function(modification_name,
                                             modification_definition = NULL,
                                             unimod_id = NULL) {
  modification_name <- as.character(modification_name %||% "")
  n <- length(modification_name)
  modification_definition <- rep(as.character(modification_definition %||% ""), length.out = n)
  unimod_id <- rep(as.character(unimod_id %||% ""), length.out = n)
  text <- tolower(paste(modification_name, modification_definition, unimod_id))
  ignored <- grepl("carbamidomethyl|pyro[- ]?glu|ammonia[- ]?loss|\\bfalse\\b|\\bnone\\b|\\bna\\b|\\bnull\\b", text, perl = TRUE)
  out <- rep("", n)
  out[!ignored & grepl("formyl", text, perl = TRUE)] <- "formyl"
  out[out == "" & !ignored & grepl("phospho|phosphoryl", text, perl = TRUE)] <- "phospho"
  other <- out == "" & !ignored & nzchar(trimws(text))
  out[other] <- "other"
  out
}

minimal_viewer_prioritize_ptm_class <- function(x) {
  values <- unique(unlist(strsplit(paste(as.character(x %||% ""), collapse = ";"), ";", fixed = TRUE), use.names = FALSE))
  values <- trimws(values[!is.na(values) & nzchar(trimws(values))])
  if ("formyl" %in% values) return("formyl")
  if ("phospho" %in% values) return("phospho")
  if ("other" %in% values) return("other")
  ""
}

minimal_viewer_ptm_label <- function(modification_name,
                                     unimod_id = NULL,
                                     modified_residue = NULL,
                                     peptide_position = NULL,
                                     protein_position = NULL,
                                     observed_mass_shift = NULL) {
  modification_name <- as.character(modification_name %||% "")
  n <- length(modification_name)
  unimod_id <- rep(as.character(unimod_id %||% ""), length.out = n)
  modified_residue <- rep(as.character(modified_residue %||% ""), length.out = n)
  peptide_position <- suppressWarnings(as.numeric(rep(peptide_position %||% NA_real_, length.out = n)))
  protein_position <- suppressWarnings(as.numeric(rep(protein_position %||% NA_real_, length.out = n)))
  observed_mass_shift <- suppressWarnings(as.numeric(rep(observed_mass_shift %||% NA_real_, length.out = n)))
  residue <- ifelse(!is.na(modified_residue) & nzchar(modified_residue), modified_residue, "")
  site_suffix <- ifelse(
    nzchar(residue) & is.finite(peptide_position),
    as.character(as.integer(peptide_position)),
    ifelse(is.finite(protein_position), paste0("@", as.integer(protein_position)), ifelse(is.finite(peptide_position), paste0("@pep", as.integer(peptide_position)), ""))
  )
  paste0(
    modification_name,
    ifelse(!is.na(unimod_id) & nzchar(unimod_id), paste0(" (UniMod:", sub("^UniMod:", "", unimod_id), ")"), ""),
    ifelse(nzchar(residue), paste0(" ", residue, site_suffix), site_suffix),
    ifelse(is.finite(observed_mass_shift), paste0(" [", round(observed_mass_shift, 4), " Da]"), "")
  )
}

minimal_viewer_identified_ptm_table <- function(path) {
  empty <- data.table::data.table(
    peptide_feature_id = character(),
    protein_id = character(),
    peptide_id = character(),
    peptide_sequence = character(),
    modified_sequence = character(),
    identified_ptm_summary = character(),
    identified_ptm_class = character()
  )
  if (is.null(path) || !file.exists(path)) {
    return(empty)
  }

  dt <- minimal_viewer_read_table_or_rds(path)
  if (nrow(dt) < 1) {
    return(empty)
  }

  out <- data.table::data.table(
    peptide_feature_id = as.character(minimal_viewer_first_existing_value(dt, c("peptide_feature_id", "feature_id"), default = NA_character_)),
    protein_id = as.character(minimal_viewer_first_existing_value(dt, c("protein_id", "Accession", "accession"), default = NA_character_)),
    peptide_id = as.character(minimal_viewer_first_existing_value(dt, c("peptide_id", "id"), default = NA_character_)),
    peptide_sequence = as.character(minimal_viewer_first_existing_value(dt, c("peptide_sequence", "Sequence", "sequence"), default = NA_character_)),
    modified_sequence = as.character(minimal_viewer_first_existing_value(dt, c("modified_sequence", "Modified.Sequence", "modified_peptide"), default = NA_character_)),
    modification_name = as.character(minimal_viewer_first_existing_value(dt, c("modification_name", "identified_modification", "Modification"), default = NA_character_)),
    unimod_id = as.character(minimal_viewer_first_existing_value(dt, c("unimod_id", "modification_accession"), default = NA_character_)),
    observed_mass_shift = suppressWarnings(as.numeric(minimal_viewer_first_existing_value(dt, c("observed_mass_shift", "modification_mass"), default = NA_real_))),
    modification_definition = as.character(minimal_viewer_first_existing_value(dt, c("modification_definition"), default = NA_character_)),
    modified_residue = as.character(minimal_viewer_first_existing_value(dt, c("modified_residue"), default = NA_character_)),
    peptide_position = suppressWarnings(as.numeric(minimal_viewer_first_existing_value(dt, c("peptide_position"), default = NA_real_))),
    protein_position = suppressWarnings(as.numeric(minimal_viewer_first_existing_value(dt, c("protein_position"), default = NA_real_)))
  )
  out[, identified_ptm_class := minimal_viewer_ptm_display_class(modification_name, modification_definition, unimod_id)]
  out <- out[!is.na(identified_ptm_class) & nzchar(identified_ptm_class)]
  if (nrow(out) < 1) {
    return(empty)
  }
  out[, identified_ptm_summary := minimal_viewer_ptm_label(
    modification_name,
    unimod_id = unimod_id,
    modified_residue = modified_residue,
    peptide_position = peptide_position,
    protein_position = protein_position,
    observed_mass_shift = observed_mass_shift
  )]
  out[is.na(identified_ptm_summary) | !nzchar(identified_ptm_summary), identified_ptm_summary := modification_name]
  out[, intersect(names(empty), names(out)), with = FALSE]
}

minimal_viewer_summarize_identified_ptms <- function(ptm_dt, key_cols) {
  ptm_dt <- data.table::as.data.table(ptm_dt)
  key_cols <- intersect(key_cols, names(ptm_dt))
  if (nrow(ptm_dt) < 1 || length(key_cols) < 1) {
    return(data.table::data.table())
  }
  keep <- Reduce(`&`, lapply(key_cols, function(col) !is.na(ptm_dt[[col]]) & nzchar(as.character(ptm_dt[[col]]))))
  ptm_dt <- ptm_dt[keep %in% TRUE]
  if (nrow(ptm_dt) < 1) {
    return(data.table::data.table())
  }
  ptm_dt[, .(
    identified_ptm_summary = minimal_viewer_collapse_unique(identified_ptm_summary),
    identified_ptm_class = minimal_viewer_prioritize_ptm_class(identified_ptm_class),
    has_identified_ptm = "TRUE"
  ), by = key_cols]
}

minimal_viewer_apply_identified_ptms <- function(peptide_map_dt, identified_ptm_path = NULL) {
  out <- data.table::copy(data.table::as.data.table(peptide_map_dt))
  ptm <- minimal_viewer_identified_ptm_table(identified_ptm_path)
  if (nrow(out) < 1 || nrow(ptm) < 1) {
    return(out[])
  }

  for (col in c("identified_ptm_summary", "identified_ptm_class", "has_identified_ptm")) {
    if (!col %in% names(out)) out[, (col) := NA_character_]
  }
  out[, `:=`(
    identified_ptm_summary = NA_character_,
    identified_ptm_class = NA_character_,
    has_identified_ptm = "FALSE"
  )]
  out[, .minimal_viewer_row_id := .I]

  key_sets <- list(
    "peptide_feature_id",
    c("protein_id", "modified_sequence"),
    c("protein_id", "peptide_id")
  )
  for (key_cols in key_sets) {
    key_cols <- intersect(key_cols, intersect(names(out), names(ptm)))
    if (length(key_cols) < 1) next
    unresolved <- is.na(out$identified_ptm_class) | !nzchar(out$identified_ptm_class)
    if (!any(unresolved, na.rm = TRUE)) break
    candidates <- out[unresolved, c(".minimal_viewer_row_id", key_cols), with = FALSE]
    keep <- Reduce(`&`, lapply(key_cols, function(col) !is.na(candidates[[col]]) & nzchar(as.character(candidates[[col]]))))
    candidates <- candidates[keep %in% TRUE]
    lookup <- minimal_viewer_summarize_identified_ptms(ptm, key_cols)
    if (nrow(candidates) < 1 || nrow(lookup) < 1) next
    matches <- merge(candidates, lookup, by = key_cols, all = FALSE, sort = FALSE)
    if (nrow(matches) < 1) next
    matches <- matches[, .(
      identified_ptm_summary = minimal_viewer_collapse_unique(identified_ptm_summary),
      identified_ptm_class = minimal_viewer_prioritize_ptm_class(identified_ptm_class),
      has_identified_ptm = "TRUE"
    ), by = .minimal_viewer_row_id]
    rows <- match(matches$.minimal_viewer_row_id, out$.minimal_viewer_row_id)
    rows <- rows[!is.na(rows)]
    if (length(rows) < 1) next
    data.table::set(out, i = rows, j = "identified_ptm_summary", value = matches$identified_ptm_summary[seq_along(rows)])
    data.table::set(out, i = rows, j = "identified_ptm_class", value = matches$identified_ptm_class[seq_along(rows)])
    data.table::set(out, i = rows, j = "has_identified_ptm", value = matches$has_identified_ptm[seq_along(rows)])
  }

  out[, .minimal_viewer_row_id := NULL]
  out[is.na(identified_ptm_summary), identified_ptm_summary := ""]
  out[is.na(identified_ptm_class), identified_ptm_class := ""]
  out[is.na(has_identified_ptm) | !nzchar(has_identified_ptm), has_identified_ptm := "FALSE"]
  out[]
}

minimal_viewer_ptm_class_summary <- function(text) {
  text <- as.character(text %||% "")
  vapply(text, function(value) {
    parts <- unlist(strsplit(value, "MOD_RES", fixed = TRUE), use.names = FALSE)
    classes <- unique(minimal_viewer_ptm_class(parts))
    classes <- classes[nzchar(classes)]
    if (length(classes) < 1) "" else paste(classes, collapse = ";")
  }, character(1), USE.NAMES = FALSE)
}

minimal_viewer_proteoform_display_label <- function(proteoform_id, gene_name, protein_id) {
  id <- as.character(proteoform_id %||% "")
  gene <- as.character(gene_name %||% "")
  protein <- as.character(protein_id %||% "")
  suffix <- ifelse(grepl("_[0-9]+$", id), sub("^.*_([0-9]+)$", "\\1", id), "")
  base <- ifelse(minimal_viewer_non_empty(gene), gene, ifelse(minimal_viewer_non_empty(protein), protein, sub("_[0-9]+$", "", id)))
  label <- ifelse(
    minimal_viewer_non_empty(base) & nzchar(suffix),
    paste0(base, "_", suffix),
    ifelse(minimal_viewer_non_empty(id), id, "unassigned")
  )
  label[is.na(label) | !nzchar(label)] <- "unassigned"
  label
}

minimal_viewer_reference_mod_site_table <- function(path) {
  empty <- data.table::data.table(
    protein_id = character(),
    reference_uniprot_modification_sites = character(),
    reference_uniprot_modification_classes = character()
  )
  if (is.null(path) || !file.exists(path)) {
    return(empty)
  }

  dt <- minimal_viewer_read_table_or_rds(path)
  if (nrow(dt) < 1) {
    return(empty)
  }

  protein_id <- as.character(minimal_viewer_first_existing_value(dt, c("protein_id", "uniprot_accession", "Accession", "accession")))
  feature_type <- tolower(as.character(minimal_viewer_first_existing_value(dt, c("feature_type", "Feature type", "raw_uniprot_columns_preserved"), default = NA_character_)))
  description <- as.character(minimal_viewer_first_existing_value(dt, c("feature_description", "description", "feature", "raw_feature"), default = NA_character_))
  start <- suppressWarnings(as.numeric(minimal_viewer_first_existing_value(dt, c("feature_start", "start", "position", "feature_position"), default = NA_real_)))
  end <- suppressWarnings(as.numeric(minimal_viewer_first_existing_value(dt, c("feature_end", "end", "feature_position", "position"), default = NA_real_)))
  evidence <- as.character(minimal_viewer_first_existing_value(dt, c("feature_evidence", "evidence"), default = NA_character_))

  out <- data.table::data.table(
    protein_id = protein_id,
    feature_type = feature_type,
    description = description,
    start = start,
    end = end,
    evidence = evidence
  )
  out <- out[
    !is.na(protein_id) & nzchar(protein_id) &
      (
        grepl("modified residue", feature_type, fixed = TRUE) |
          grepl("mod_res", feature_type, fixed = TRUE) |
          grepl("MOD_RES", description, fixed = TRUE)
      )
  ]
  if (nrow(out) < 1) {
    return(empty)
  }

  out[!is.finite(end), end := start]
  out <- out[is.finite(start)]
  out[, reference_uniprot_modification_sites := fifelse(
    grepl("MOD_RES", description, fixed = TRUE),
    description,
    paste0(
      "MOD_RES ", as.integer(start),
      fifelse(is.finite(end) & end != start, paste0("..", as.integer(end)), ""),
      "; /note=\"", gsub("\"", "'", description %||% "", fixed = TRUE), "\"",
      fifelse(!is.na(evidence) & nzchar(evidence), paste0("; /evidence=\"", gsub("\"", "'", evidence, fixed = TRUE), "\""), "")
    )
  )]
  out[, reference_uniprot_modification_class := minimal_viewer_ptm_class(description)]
  out[, .(
    reference_uniprot_modification_sites = minimal_viewer_first_non_empty_character(
      paste(unique(reference_uniprot_modification_sites[!is.na(reference_uniprot_modification_sites) & nzchar(reference_uniprot_modification_sites)]), collapse = "; ")
    ),
    reference_uniprot_modification_classes = minimal_viewer_first_non_empty_character(
      paste(unique(reference_uniprot_modification_class[!is.na(reference_uniprot_modification_class) & nzchar(reference_uniprot_modification_class)]), collapse = ";")
    )
  ), by = protein_id]
}

minimal_viewer_add_reference_mod_sites <- function(peptide_map_dt, reference_feature_path = NULL) {
  out <- data.table::copy(data.table::as.data.table(peptide_map_dt))
  if (!"reference_uniprot_modification_sites" %in% names(out)) {
    out[, reference_uniprot_modification_sites := NA_character_]
  }
  if (!"reference_uniprot_modification_classes" %in% names(out)) {
    out[, reference_uniprot_modification_classes := NA_character_]
  }
  out[, `:=`(
    reference_uniprot_modification_sites = as.character(reference_uniprot_modification_sites),
    reference_uniprot_modification_classes = as.character(reference_uniprot_modification_classes)
  )]

  source_tables <- list()
  ref_dt <- minimal_viewer_reference_mod_site_table(reference_feature_path)
  if (nrow(ref_dt) > 0) {
    source_tables[[length(source_tables) + 1L]] <- ref_dt
  }
  if ("contained_uniprot_modification_sites" %in% names(out)) {
    contained <- out[
      !is.na(contained_uniprot_modification_sites) &
        nzchar(contained_uniprot_modification_sites) &
        grepl("MOD_RES", contained_uniprot_modification_sites, fixed = TRUE),
      .(
        reference_uniprot_modification_sites = minimal_viewer_first_non_empty_character(
          paste(unique(contained_uniprot_modification_sites), collapse = "; ")
        ),
        reference_uniprot_modification_classes = minimal_viewer_first_non_empty_character(
          paste(unique(minimal_viewer_ptm_class_summary(contained_uniprot_modification_sites)), collapse = ";")
        )
      ),
      by = protein_id
    ]
    if (nrow(ref_dt) > 0) {
      contained <- contained[!protein_id %in% ref_dt$protein_id]
    }
    if (nrow(contained) > 0) {
      source_tables[[length(source_tables) + 1L]] <- contained
    }
  }
  if (length(source_tables) < 1) {
    return(out[])
  }

  ref_all <- data.table::rbindlist(source_tables, use.names = TRUE, fill = TRUE)
  ref_all <- ref_all[
    !is.na(protein_id) & nzchar(protein_id) &
      !is.na(reference_uniprot_modification_sites) & nzchar(reference_uniprot_modification_sites),
    .(
      reference_uniprot_modification_sites = minimal_viewer_first_non_empty_character(
        paste(unique(reference_uniprot_modification_sites), collapse = "; ")
      ),
      reference_uniprot_modification_classes = minimal_viewer_first_non_empty_character(
        paste(unique(reference_uniprot_modification_classes[!is.na(reference_uniprot_modification_classes) & nzchar(reference_uniprot_modification_classes)]), collapse = ";")
      )
    ),
    by = protein_id
  ]
  out <- merge(out, ref_all, by = "protein_id", all.x = TRUE, sort = FALSE, suffixes = c("", ".reference"))
  fill <- (is.na(out$reference_uniprot_modification_sites) | !nzchar(out$reference_uniprot_modification_sites)) &
    !is.na(out$reference_uniprot_modification_sites.reference) & nzchar(out$reference_uniprot_modification_sites.reference)
  out[fill, reference_uniprot_modification_sites := reference_uniprot_modification_sites.reference]
  add <- !fill &
    !is.na(out$reference_uniprot_modification_sites.reference) & nzchar(out$reference_uniprot_modification_sites.reference) &
    !is.na(out$reference_uniprot_modification_sites) & nzchar(out$reference_uniprot_modification_sites) &
    out$reference_uniprot_modification_sites != out$reference_uniprot_modification_sites.reference
  out[add, reference_uniprot_modification_sites := paste(reference_uniprot_modification_sites, reference_uniprot_modification_sites.reference, sep = "; ")]
  out[, reference_uniprot_modification_sites.reference := NULL]

  fill_class <- (is.na(out$reference_uniprot_modification_classes) | !nzchar(out$reference_uniprot_modification_classes)) &
    !is.na(out$reference_uniprot_modification_classes.reference) & nzchar(out$reference_uniprot_modification_classes.reference)
  out[fill_class, reference_uniprot_modification_classes := reference_uniprot_modification_classes.reference]
  add_class <- !fill_class &
    !is.na(out$reference_uniprot_modification_classes.reference) & nzchar(out$reference_uniprot_modification_classes.reference) &
    !is.na(out$reference_uniprot_modification_classes) & nzchar(out$reference_uniprot_modification_classes) &
    out$reference_uniprot_modification_classes != out$reference_uniprot_modification_classes.reference
  out[add_class, reference_uniprot_modification_classes := paste(reference_uniprot_modification_classes, reference_uniprot_modification_classes.reference, sep = ";")]
  out[, reference_uniprot_modification_classes.reference := NULL]
  out[]
}

minimal_viewer_enrich_peptide_map <- function(peptide_map_dt, annotation_paths = character()) {
  out <- data.table::as.data.table(peptide_map_dt)
  paths <- unique(annotation_paths[!is.na(annotation_paths) & nzchar(annotation_paths)])
  for (path in paths) {
    ann <- minimal_viewer_standardize_peptide_annotation(path)
    if (nrow(ann) < 1) {
      next
    }
    # Annotation lookup supplies sequence metadata, never observation provenance.
    ann[, condition := NULL]
    out <- minimal_viewer_fill_missing_from_lookup(out, ann, "peptide_feature_id")
    out <- minimal_viewer_fill_missing_from_lookup(out, ann, c("protein_id", "peptide_id"))
    out <- minimal_viewer_fill_missing_from_lookup(out, ann, c("protein_id", "modified_sequence"))
    out <- minimal_viewer_fill_missing_from_lookup(out, ann, c("protein_id", "peptide_sequence", "start", "end"))
  }
  out[]
}

minimal_viewer_standardize_peptide_map <- function(path,
                                                   profile_dt = NULL,
                                                   id_col = NULL,
                                                   annotation_paths = character(),
                                                   reference_feature_path = NULL,
                                                   identified_ptm_path = NULL) {
  out <- minimal_viewer_standardize_peptide_annotation(path)
  if (nrow(out) < 1) {
    return(out)
  }
  out <- minimal_viewer_enrich_peptide_map(out, annotation_paths)
  out <- minimal_viewer_add_reference_mod_sites(out, reference_feature_path = reference_feature_path)
  out <- minimal_viewer_filter_by_profile_keys(
    out,
    c("protein_id", "proteoform_id", "peptide_id"),
    minimal_viewer_profile_key_set(profile_dt, id_col)
  )
  out <- out[is.na(proteoform_id) | !grepl("_0$", as.character(proteoform_id))]
  if (!is.null(identified_ptm_path) && file.exists(identified_ptm_path)) {
    out <- minimal_viewer_apply_identified_ptms(out, identified_ptm_path = identified_ptm_path)
  } else {
    out[, identified_ptm_class := minimal_viewer_identified_ptm_class(
      modified_sequence = modified_sequence,
      peptide_sequence = peptide_sequence,
      n_terminal_feature = n_terminal_feature,
      modification_class = modification_class,
      identified_ptm_summary = identified_ptm_summary,
      terminer_formylation_context = terminer_formylation_context
    )]
  }
  out[, proteoform_label := minimal_viewer_proteoform_display_label(proteoform_id, gene_name, protein_id)]
  data.table::setorder(out, protein_id, proteoform_id, start, end, peptide_id, na.last = TRUE)
  out[]
}

minimal_viewer_network_feature_type <- function(edge_resolution_class, node_id = NULL) {
  cls <- tolower(as.character(edge_resolution_class %||% ""))
  has_node_id <- !missing(node_id) && !is.null(node_id)
  node_id <- rep(as.character(node_id %||% ""), length.out = length(cls))
  out <- rep("protein", length(cls))
  out[grepl("proteoform", cls, fixed = TRUE)] <- "proteoform"
  out[grepl("shared", cls, fixed = TRUE)] <- "shared"
  mixed <- grepl("mixed", cls, fixed = TRUE)
  if (has_node_id) {
    mixed_protein_endpoint <- rep(FALSE, length(cls))
    mixed_protein_endpoint[mixed] <- !grepl("_[0-9]+$", node_id[mixed])
    out[mixed_protein_endpoint] <- "protein"
  } else {
    out[mixed] <- "proteoform"
  }
  out
}
minimal_viewer_standardize_network_edges <- function(path,
                                                     profile_dt = NULL,
                                                     id_col = NULL,
                                                     score_column = NULL,
                                                     max_edges = NULL) {
  empty <- data.table::data.table(
    edge_id = character(),
    source = character(),
    target = character(),
    source_protein = character(),
    target_protein = character(),
    source_gene = character(),
    target_gene = character(),
    complex_id = character(),
    apex = numeric(),
    apex_mw = numeric(),
    score = numeric(),
    qvalue = numeric(),
    edge_resolution_class = character(),
    edge_feature_type = character(),
    complex_calling_mode = character()
  )

  if (is.null(path) || !file.exists(path)) {
    return(empty)
  }

  dt <- minimal_viewer_read_table_or_rds(path)
  if (nrow(dt) < 1) {
    return(empty)
  }

  score_col <- if (!is.null(score_column) && as.character(score_column) %in% names(dt)) {
    as.character(score_column)
  } else {
    minimal_viewer_first_existing_column(
      dt,
      c("interaction_score", "ml_co_complex_edge_score", "score", "local_pearson_corr", "global_pearson_corr")
    )
  }
  score <- if (!is.null(score_col)) {
    suppressWarnings(as.numeric(dt[[score_col]]))
  } else {
    rep(NA_real_, nrow(dt))
  }

  source <- as.character(minimal_viewer_first_existing_value(dt, c("entity_id", "source", "from", "protein_id")))
  target <- as.character(minimal_viewer_first_existing_value(dt, c("entity_id_b", "target", "to", "protein_id_b")))
  source_protein_col <- minimal_viewer_first_existing_column(dt, c("protein_id", "source_protein"))
  target_protein_col <- minimal_viewer_first_existing_column(dt, c("protein_id_b", "target_protein"))
  out <- data.table::data.table(
    edge_id = as.character(minimal_viewer_first_existing_value(dt, c("pair_id", "edge_id"), default = NA_character_)),
    source = source,
    target = target,
    source_protein = if (!is.null(source_protein_col)) as.character(dt[[source_protein_col]]) else source,
    target_protein = if (!is.null(target_protein_col)) as.character(dt[[target_protein_col]]) else target,
    source_gene = as.character(minimal_viewer_first_existing_value(dt, c("gene_name", "source_gene"), default = NA_character_)),
    target_gene = as.character(minimal_viewer_first_existing_value(dt, c("gene_name_b", "target_gene"), default = NA_character_)),
    complex_id = as.character(minimal_viewer_first_existing_value(dt, c("complex_id", "complex_tmp_id"), default = NA_character_)),
    apex = suppressWarnings(as.numeric(minimal_viewer_first_existing_value(dt, c("peak_center_fraction", "apex"), default = NA_real_))),
    apex_mw = suppressWarnings(as.numeric(minimal_viewer_first_existing_value(dt, c("observed_complex_mw_kda", "apex_mw"), default = NA_real_))),
    score = score,
    qvalue = suppressWarnings(as.numeric(minimal_viewer_first_existing_value(dt, c("qvalue", "q_value", "adjusted_p_value"), default = NA_real_))),
    edge_resolution_class = as.character(minimal_viewer_first_existing_value(dt, c("edge_resolution_class"), default = NA_character_)),
    complex_calling_mode = as.character(minimal_viewer_first_existing_value(dt, c("complex_calling_mode"), default = NA_character_))
  )
  out[, edge_feature_type := minimal_viewer_network_feature_type(edge_resolution_class)]
  missing_edge_id <- is.na(out$edge_id) | !nzchar(out$edge_id)
  fallback_edge_ids <- paste(out$source, out$target, seq_len(nrow(out)), sep = "|")
  out[missing_edge_id, edge_id := fallback_edge_ids[missing_edge_id]]
  out <- out[
    !is.na(source) & nzchar(source) &
      !is.na(target) & nzchar(target) &
      source != target
  ]
  out <- minimal_viewer_filter_by_profile_keys(
    out,
    c("source", "target", "source_protein", "target_protein"),
    minimal_viewer_profile_key_set(profile_dt, id_col)
  )
  out[!is.finite(score), score := NA_real_]
  data.table::setorder(out, -score, qvalue, complex_id, source, target, na.last = TRUE)

  max_edges <- as.integer(max_edges %||% 10000L)
  if (is.finite(max_edges) && max_edges > 0L && nrow(out) > max_edges) {
    out <- out[seq_len(max_edges)]
  }
  out[]
}

minimal_viewer_build_network_nodes <- function(edges, profile_dt = NULL, id_col = NULL) {
  empty <- data.table::data.table(
    node_id = character(),
    protein_id = character(),
    gene_name = character(),
    label = character(),
    degree = integer(),
    node_feature_type = character(),
    n_called_features = integer(),
    n_protein_features = integer(),
    n_proteoform_features = integer()
  )

  edges <- data.table::as.data.table(edges)
  if (nrow(edges) < 1) {
    return(empty)
  }

  source_nodes <- data.table::data.table(
    node_id = edges$source,
    protein_id = edges$source_protein,
    gene_name = edges$source_gene,
    node_feature_type = minimal_viewer_network_feature_type(edges$edge_resolution_class, edges$source)
  )
  target_nodes <- data.table::data.table(
    node_id = edges$target,
    protein_id = edges$target_protein,
    gene_name = edges$target_gene,
    node_feature_type = minimal_viewer_network_feature_type(edges$edge_resolution_class, edges$target)
  )
  nodes_long <- data.table::rbindlist(list(source_nodes, target_nodes), fill = TRUE, use.names = TRUE)
  nodes_long <- nodes_long[!is.na(node_id) & nzchar(node_id)]
  type_priority <- c(shared = 3L, proteoform = 2L, protein = 1L)
  priority <- unname(type_priority[nodes_long$node_feature_type])
  priority[is.na(priority)] <- 1L
  nodes_long[, .type_priority := priority]
  nodes <- nodes_long[, .(
    protein_id = minimal_viewer_first_non_empty_character(protein_id),
    gene_name = minimal_viewer_first_non_empty_character(gene_name),
    node_feature_type = node_feature_type[which.max(.type_priority)]
  ), by = node_id]
  degree <- data.table::data.table(node_id = c(edges$source, edges$target))[, .(degree = .N), by = node_id]
  nodes <- merge(nodes, degree, by = "node_id", all.x = TRUE, sort = FALSE)

  feature_counts <- data.table::data.table(
    protein_id = character(),
    n_called_features = integer(),
    n_protein_features = integer(),
    n_proteoform_features = integer()
  )
  if (!is.null(profile_dt) && nrow(data.table::as.data.table(profile_dt)) > 0) {
    profile_dt <- data.table::as.data.table(profile_dt)
    profile_protein <- minimal_viewer_profile_protein_id(profile_dt, id_col)
    profile_feature_type <- tolower(as.character(if ("feature_type" %in% names(profile_dt)) profile_dt[["feature_type"]] else ""))
    profile_id <- as.character(if (!is.null(id_col) && id_col %in% names(profile_dt)) profile_dt[[id_col]] else if ("Viewer_ID" %in% names(profile_dt)) profile_dt[["Viewer_ID"]] else seq_len(nrow(profile_dt)))
    profile_features <- data.table::data.table(
      protein_id = profile_protein,
      profile_id = profile_id,
      feature_type = profile_feature_type
    )
    profile_features <- profile_features[!is.na(protein_id) & nzchar(protein_id) & feature_type %in% c("protein", "proteoform")]
    if (nrow(profile_features) > 0) {
      feature_counts <- profile_features[, .(
        n_called_features = data.table::uniqueN(profile_id),
        n_protein_features = data.table::uniqueN(profile_id[feature_type == "protein"]),
        n_proteoform_features = data.table::uniqueN(profile_id[feature_type == "proteoform"])
      ), by = protein_id]
    }
  }
  nodes <- merge(nodes, feature_counts, by = "protein_id", all.x = TRUE, sort = FALSE)
  for (col in c("n_called_features", "n_protein_features", "n_proteoform_features")) {
    nodes[is.na(get(col)), (col) := 0L]
  }
  nodes[, label := ifelse(!is.na(gene_name) & nzchar(gene_name), paste0(gene_name, "\n", protein_id), node_id)]
  data.table::setorder(nodes, -degree, label)
  nodes[]
}

minimal_viewer_format_count <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) < 1 || !is.finite(x[[1]])) {
    return("not available")
  }
  format(as.integer(round(x[[1]])), big.mark = ",", scientific = FALSE)
}

minimal_viewer_format_setting <- function(x, default = "not configured") {
  if (is.null(x) || length(x) < 1 || is.na(x[[1]])) {
    return(default)
  }
  x <- as.character(x[[1]])
  if (!nzchar(x)) default else x
}

minimal_viewer_fraction_count <- function(profile_cols) {
  fractions <- suppressWarnings(as.numeric(sub("^.*\\|", "", as.character(profile_cols))))
  fractions <- fractions[is.finite(fractions)]
  if (length(fractions) < 1) {
    return(length(profile_cols))
  }
  data.table::uniqueN(fractions)
}

minimal_viewer_sample_count <- function(profile_cols) {
  samples <- sub("\\|[^|]+$", "", as.character(profile_cols))
  samples <- samples[!is.na(samples) & nzchar(samples)]
  if (length(samples) < 1) {
    return(0L)
  }
  data.table::uniqueN(samples)
}

minimal_viewer_source_level_label <- function(source_level) {
  level <- tolower(as.character(source_level %||% "combined"))
  switch(
    level,
    combined = "protein/proteoform",
    proteoform = "proteoform",
    protein = "protein",
    peptide = "peptide",
    level
  )
}

minimal_viewer_feature_type_summary <- function(profile_dt) {
  dt <- data.table::as.data.table(profile_dt)
  if (!"feature_type" %in% names(dt)) {
    return(NULL)
  }
  feature_type <- tolower(as.character(dt$feature_type))
  counts <- stats::setNames(tabulate(match(feature_type, c("protein", "proteoform", "peptide")), nbins = 3), c("protein", "proteoform", "peptide"))
  parts <- c(
    if (counts[["protein"]] > 0) paste0(minimal_viewer_format_count(counts[["protein"]]), " protein"),
    if (counts[["proteoform"]] > 0) paste0(minimal_viewer_format_count(counts[["proteoform"]]), " proteoform"),
    if (counts[["peptide"]] > 0) paste0(minimal_viewer_format_count(counts[["peptide"]]), " peptide")
  )
  if (length(parts) < 1) NULL else paste(parts, collapse = "; ")
}

minimal_viewer_fraction_exclusion_count <- function(cfg) {
  paths <- character()
  prepared_dir <- cfg$prepared_dir %||% NULL
  if (!is.null(prepared_dir) && nzchar(as.character(prepared_dir))) {
    paths <- c(paths, file.path(prepared_dir, "fraction_exclusion_report.tsv"))
  }
  artifact_path <- tryCatch(artifact_file(cfg, "fraction_exclusion_report", must_exist = TRUE), error = function(e) NULL)
  paths <- unique(paths[!is.na(paths) & nzchar(paths)])
  if (!is.null(artifact_path)) {
    paths <- unique(c(artifact_path, paths))
  }

  for (path in paths) {
    if (!file.exists(path)) {
      next
    }
    report <- tryCatch(minimal_viewer_read_table_or_rds(path), error = function(e) NULL)
    if (is.null(report) || nrow(report) < 1 || !"excluded" %in% names(report)) {
      next
    }
    excluded <- report$excluded
    if (!is.logical(excluded)) {
      excluded <- tolower(as.character(excluded)) %in% c("true", "t", "1", "yes", "y")
    }
    return(sum(excluded, na.rm = TRUE))
  }
  NA_integer_
}

minimal_viewer_calibration_anchor_count <- function(cfg) {
  enabled <- isTRUE(cfg$mw_calibration$enabled %||% !is.null(cfg$paths$calibration_table %||% NULL))
  if (!enabled) {
    return(NA_integer_)
  }
  path <- cfg$paths$calibration_table %||% cfg$mw_calibration$calibration_table %||% NULL
  if (is.null(path) || !nzchar(as.character(path))) {
    return(NA_integer_)
  }
  path <- resolve_path_value(as.character(path), cfg$root_dir %||% getwd())
  if (!file.exists(path)) {
    return(NA_integer_)
  }
  calibration_dt <- tryCatch(data.table::fread(path, showProgress = FALSE), error = function(e) NULL)
  if (is.null(calibration_dt) || nrow(calibration_dt) < 1) {
    return(NA_integer_)
  }
  nrow(calibration_dt)
}

minimal_viewer_processing_legend <- function(cfg,
                                             profile_dt,
                                             profile_cols,
                                             id_col = NULL,
                                             source_level = NULL,
                                             peptide_map_dt = NULL,
                                             network_edges_dt = NULL) {
  viewer_cfg <- cfg$minimal_viewer %||% list()
  override <- viewer_cfg$processing_legend %||% viewer_cfg$dataset_legend %||% NULL
  if (!is.null(override) && length(override) > 0) {
    return(as.character(override))
  }

  dt <- data.table::as.data.table(profile_dt)
  n_fractions <- minimal_viewer_fraction_count(profile_cols)
  n_samples <- minimal_viewer_sample_count(profile_cols)
  n_features <- nrow(dt)
  protein_ids <- minimal_viewer_profile_protein_id(dt, id_col)
  n_proteins <- data.table::uniqueN(protein_ids[!is.na(protein_ids) & nzchar(protein_ids)])
  type_summary <- minimal_viewer_feature_type_summary(dt)
  source_label <- minimal_viewer_source_level_label(source_level %||% viewer_cfg$source_level %||% "combined")
  separation_label <- cfg$project$fractionation %||% cfg$project$separation_method %||% viewer_cfg$fractionation_label %||% "BN PAGE complexome fractionation"

  entries <- c(
    "MS intensity per standardized fraction versus fraction number.",
    paste0(
      separation_label,
      ", ", minimal_viewer_format_count(n_fractions), " post-exclusion fractions",
      if (n_samples > 1) paste0(" across ", minimal_viewer_format_count(n_samples), " samples") else "",
      "."
    ),
    paste0(
      "Displayed ", source_label, " dataset contains ", minimal_viewer_format_count(n_features), " features",
      if (is.finite(n_proteins) && n_proteins > 0) paste0(" from ", minimal_viewer_format_count(n_proteins), " proteins") else "",
      if (!is.null(type_summary)) paste0(" (", type_summary, ")") else "",
      "."
    )
  )

  input_mode <- tolower(as.character(cfg$input$mode %||% ""))
  if (input_mode %in% c("fragpipe", "fragpipe_psm", "fragpipe-psm", "psm_tsv", "psm-tsv")) {
    entries <- c(entries, paste0(
      "Search import: FragPipe PSMs filtered to unique, non-decoy, non-contaminant peptide evidence; q <= ",
      minimal_viewer_format_setting(cfg$fragpipe$q_value_max %||% 0.01),
      ", probability >= ", minimal_viewer_format_setting(cfg$fragpipe$probability_min %||% 0.9),
      "."
    ))
  }

  if (isTRUE(cfg$manual_fraction_filtering$enabled %||% FALSE)) {
    n_excluded <- minimal_viewer_fraction_exclusion_count(cfg)
    entries <- c(entries, paste0(
      "Faulty-fraction handling: ",
      if (is.finite(n_excluded)) paste0(minimal_viewer_format_count(n_excluded), " fractions excluded before normalization and MW calibration") else "manual/candidate exclusions applied before normalization and MW calibration",
      "; retained fractions renumbered contiguously."
    ))
  }

  if (isTRUE(cfg$normalization$enabled %||% TRUE)) {
    entries <- c(entries, paste0(
      "Run-to-run profile correction: loess normalization on post-exclusion peptide intensities; span = ",
      minimal_viewer_format_setting(cfg$normalization$loess_span %||% 0.1),
      "."
    ))
  }

  if (isTRUE(cfg$mw_calibration$enabled %||% !is.null(cfg$paths$calibration_table %||% NULL))) {
    n_anchors <- minimal_viewer_calibration_anchor_count(cfg)
    entries <- c(entries, paste0(
      "MW calibration: CCprofiler calibrateMW on selected reference MW anchors after fraction-exclusion remapping",
      if (is.finite(n_anchors)) paste0(" (", minimal_viewer_format_count(n_anchors), " anchors)") else "",
      "; predicted MW assigned to standardized fractions."
    ))
  }

  if (!is.null(cfg$feature_finding)) {
    entries <- c(entries, paste0(
      "Feature finding: CCprofiler protein-feature detection; correlation cutoff = ", minimal_viewer_format_setting(cfg$feature_finding$corr_cutoff),
      ", window_size = ", minimal_viewer_format_setting(cfg$feature_finding$window_size),
      ", collapse = ", minimal_viewer_format_setting(cfg$feature_finding$collapse_method),
      ", perturb cutoff = ", minimal_viewer_format_setting(cfg$feature_finding$perturb_cutoff),
      "."
    ))
  }

  if (!is.null(cfg$proteoform)) {
    entries <- c(entries, paste0(
      "Proteoform-aware calling: CCprofiler peptide clustering by ", minimal_viewer_format_setting(cfg$proteoform$cluster_method, "correlation"),
      " linkage; clusterN = ", minimal_viewer_format_setting(cfg$proteoform$cluster_n),
      ", min peptides per cluster = ", minimal_viewer_format_setting(cfg$proteoform$min_peptides_per_cluster),
      ", score cutoff = ", minimal_viewer_format_setting(cfg$proteoform$score_threshold),
      ", adjusted p <= ", minimal_viewer_format_setting(cfg$proteoform$adj_pval_cutoff),
      "."
    ))
  }

  if (!is.null(cfg$proteoform_calling$scoring)) {
    scoring <- cfg$proteoform_calling$scoring
    entries <- c(entries, paste0(
      "Strict proteoform QC: min score = ", minimal_viewer_format_setting(scoring$min_proteoform_score),
      ", min peak correlation = ", minimal_viewer_format_setting(scoring$min_peak_correlation),
      ", max peak q-value = ", minimal_viewer_format_setting(scoring$max_peak_q_value),
      "."
    ))
  }

  if (!is.null(cfg$protein_quantification)) {
    entries <- c(entries, paste0(
      "Quantification: topN = ", minimal_viewer_format_setting(cfg$protein_quantification$topN),
      ", quantLevel = ", minimal_viewer_format_setting(cfg$protein_quantification$quantLevel),
      ", topN selection = ", minimal_viewer_format_setting(cfg$protein_quantification$topN_selection_level),
      "."
    ))
  }

  if (!is.null(network_edges_dt) && nrow(data.table::as.data.table(network_edges_dt)) > 0) {
    entries <- c(entries, paste0(
      "Interaction view: ", minimal_viewer_format_count(nrow(network_edges_dt)),
      " exported score-ranked edges; score column = ", minimal_viewer_format_setting(viewer_cfg$network_score_column %||% "interaction_score"),
      "."
    ))
  }

  entries <- c(entries, paste0("Species: ", minimal_viewer_format_setting(cfg$project$species %||% cfg$protein_feature_annotation$organism %||% "not specified"), "."))
  entries[!is.na(entries) & nzchar(entries)]
}
minimal_viewer_legacy_html <- function() {
  c(
    "<!doctype html>",
    "<html lang=\"en\">",
    "<head>",
    "  <meta charset=\"utf-8\">",
    "  <meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">",
    "  <title>Complexome Viewer</title>",
    "  <style>",
    "    :root { color-scheme: light; --ink:#242526; --muted:#62656a; --line:#d7d3c8; --paper:#f7f6f1; --panel:#ffffff; --green:#2f7d5c; --blue:#2d6f98; --amber:#b98224; --red:#b54b42; }",
    "    * { box-sizing: border-box; }",
    "    body { margin: 0; font-family: Arial, Helvetica, sans-serif; background: var(--paper); color: var(--ink); }",
    "    header { padding: 18px 24px 12px; border-bottom: 1px solid var(--line); background: #ffffff; }",
    "    h1 { margin: 0; font-size: 22px; font-weight: 700; letter-spacing: 0; }",
    "    .subhead { margin-top: 6px; color: var(--muted); font-size: 13px; }",
    "    main { display: grid; grid-template-columns: minmax(260px, 360px) minmax(0, 1fr); min-height: calc(100vh - 76px); }",
    "    aside { border-right: 1px solid var(--line); background: #fbfaf6; padding: 16px; overflow: auto; }",
    "    section { padding: 16px 20px 24px; overflow: auto; }",
    "    label { display: block; margin: 0 0 6px; font-size: 12px; color: var(--muted); font-weight: 700; }",
    "    input, select, button { width: 100%; font: inherit; border: 1px solid var(--line); border-radius: 6px; background: #fff; color: var(--ink); }",
    "    input, select { padding: 9px 10px; }",
    "    select[multiple] { min-height: 280px; padding: 4px; }",
    "    option { padding: 5px 7px; }",
    "    button { padding: 9px 10px; cursor: pointer; background: #f0eee6; }",
    "    button:hover { background: #e7e3d8; }",
    "    .control { margin-bottom: 14px; }",
    "    .row { display: grid; grid-template-columns: repeat(4, minmax(0, 1fr)); gap: 10px; margin-bottom: 14px; }",
    "    .metric { background: var(--panel); border: 1px solid var(--line); border-radius: 8px; padding: 10px 12px; }",
    "    .metric strong { display: block; font-size: 20px; }",
    "    .metric span { color: var(--muted); font-size: 12px; }",
    "    #chartWrap { background: var(--panel); border: 1px solid var(--line); border-radius: 8px; min-height: 520px; padding: 12px; }",
    "    svg { width: 100%; height: 500px; display: block; }",
    "    .axis text { fill: var(--muted); font-size: 11px; }",
    "    .axis line, .axis path { stroke: var(--line); }",
    "    .legend { display: flex; flex-wrap: wrap; gap: 8px 14px; margin-top: 10px; font-size: 12px; color: var(--muted); }",
    "    .legend i { display: inline-block; width: 22px; height: 3px; margin-right: 6px; vertical-align: middle; }",
    "    table { width: 100%; border-collapse: collapse; margin-top: 14px; background: var(--panel); border: 1px solid var(--line); }",
    "    th, td { border-bottom: 1px solid var(--line); padding: 7px 8px; text-align: left; font-size: 12px; vertical-align: top; }",
    "    th { background: #efede5; color: var(--muted); font-weight: 700; }",
    "    .status { color: var(--muted); font-size: 13px; margin: 10px 0; }",
    "    .error { color: var(--red); font-weight: 700; }",
    "    @media (max-width: 860px) { main { grid-template-columns: 1fr; } aside { border-right: 0; border-bottom: 1px solid var(--line); } .row { grid-template-columns: repeat(2, minmax(0, 1fr)); } }",
    "  </style>",
    "</head>",
    "<body>",
    "  <header>",
    "    <h1 id=\"title\">Complexome Viewer</h1>",
    "    <div class=\"subhead\" id=\"subtitle\"></div>",
    "  </header>",
    "  <main>",
    "    <aside>",
    "      <div class=\"control\"><label for=\"search\">Search</label><input id=\"search\" type=\"search\" autocomplete=\"off\"></div>",
    "      <div class=\"control\"><label for=\"entitySelect\">Profiles</label><select id=\"entitySelect\" multiple></select></div>",
    "      <div class=\"control\"><label for=\"scale\">Scale</label><select id=\"scale\"><option value=\"linear\">Linear</option><option value=\"log10\">Log10 + 1</option></select></div>",
    "      <button id=\"clear\">Clear selection</button>",
    "      <div class=\"status\" id=\"status\">Loading data...</div>",
    "    </aside>",
    "    <section>",
    "      <div id=\"chartWrap\"><svg id=\"chart\" role=\"img\"></svg><div class=\"legend\" id=\"legend\"></div></div>",
    "      <table id=\"annotation\"><thead></thead><tbody></tbody></table>",
    "    </section>",
    "  </main>",
    "  <script>",
    "    const colors = ['#2f7d5c', '#2d6f98', '#b98224', '#8c5a9e', '#b54b42', '#536c35', '#595f72', '#9b5f2f'];",
    "    const state = { rows: [], meta: {}, headers: [], profileColumns: [], axis: [], idColumn: '', filtered: [], selectedIds: [] };",
    "    const $ = id => document.getElementById(id);",
    "    function parseTSV(text) {",
    "      const lines = text.replace(/\\r/g, '').split('\\n').filter(line => line.length > 0);",
    "      if (lines.length < 2) return { headers: [], rows: [] };",
    "      const headers = lines[0].split('\\t');",
    "      const rows = lines.slice(1).map(line => {",
    "        const parts = line.split('\\t');",
    "        const row = {};",
    "        headers.forEach((h, i) => { row[h] = parts[i] === undefined ? '' : parts[i]; });",
    "        return row;",
    "      });",
    "      return { headers, rows };",
    "    }",
    "    function numeric(value) { const n = Number(value); return Number.isFinite(n) ? n : 0; }",
    "    function escapeHTML(value) { return String(value ?? '').replace(/[&<>\"']/g, ch => ({'&':'&amp;','<':'&lt;','>':'&gt;','\"':'&quot;',\"'\":'&#39;'}[ch])); }",
    "    function rowId(row) { return String(row[state.idColumn] || row.Viewer_ID || row.id || row.protein_id || row.Accession || ''); }",
    "    function rowLabel(row) {",
    "      const gene = row.Gene || row.gene_name || row.gene || '';",
    "      const acc = row.Accession || row.protein_id || row.proteoform_id || rowId(row);",
    "      const name = row['Protein name'] || row.protein_name || '';",
    "      return [gene || acc, name].filter(Boolean).join(' | ');",
    "    }",
    "    function searchText(row) { return Object.keys(row).filter(k => !state.profileColumns.includes(k)).map(k => row[k]).join(' ').toLowerCase(); }",
    "    function initAxis() {",
    "      const mw = Array.isArray(state.meta.MW) ? state.meta.MW : [];",
    "      state.axis = state.profileColumns.map((name, i) => ({",
    "        name,",
    "        sample: name.replace(/\\|.*$/, ''),",
    "        fraction: Number(name.replace(/^.*\\|/, '')),",
    "        mw: mw[i] === undefined ? null : Number(mw[i])",
    "      }));",
    "    }",
    "    function setMetrics() {}",
    "    function refreshOptions() {",
    "      const query = $('search').value.trim().toLowerCase();",
    "      state.filtered = query ? state.rows.filter(row => searchText(row).includes(query)) : state.rows;",
    "      const selected = new Set(state.selectedIds);",
    "      const options = state.filtered.slice(0, 700).map(row => {",
    "        const id = rowId(row);",
    "        return `<option value=\"${escapeHTML(id)}\" ${selected.has(id) ? 'selected' : ''}>${escapeHTML(rowLabel(row))}</option>`;",
    "      }).join('');",
    "      $('entitySelect').innerHTML = options;",
    "      $('status').textContent = `${state.filtered.length.toLocaleString()} matching rows`;",
    "    }",
    "    function selectedRows() {",
    "      const selected = new Set(state.selectedIds);",
    "      let rows = state.rows.filter(row => selected.has(rowId(row)));",
    "      if (rows.length < 1 && state.rows.length > 0) rows = [state.rows[0]];",
    "      return rows.slice(0, 8);",
    "    }",
    "    function updateSelectionFromControl() {",
    "      state.selectedIds = Array.from($('entitySelect').selectedOptions).map(opt => opt.value);",
    "      draw();",
    "    }",
    "    function scaledValue(value) {",
    "      const v = numeric(value);",
    "      return $('scale').value === 'log10' ? Math.log10(v + 1) : v;",
    "    }",
    "    function draw() {",
    "      const svg = $('chart');",
    "      const rows = selectedRows();",
    "      const width = 980, height = 500, left = 58, right = 18, top = 22, bottom = 48;",
    "      svg.setAttribute('viewBox', `0 0 ${width} ${height}`);",
    "      svg.innerHTML = '';",
    "      if (state.profileColumns.length < 1 || rows.length < 1) return;",
    "      const values = rows.flatMap(row => state.profileColumns.map(col => scaledValue(row[col])));",
    "      const ymax = Math.max(...values, 1);",
    "      const x = i => left + (i / Math.max(state.profileColumns.length - 1, 1)) * (width - left - right);",
    "      const y = v => top + (1 - (v / ymax)) * (height - top - bottom);",
    "      const make = (name, attrs = {}) => { const el = document.createElementNS('http://www.w3.org/2000/svg', name); Object.entries(attrs).forEach(([k, v]) => el.setAttribute(k, v)); return el; };",
    "      const grid = make('g', { class: 'axis' });",
    "      for (let i = 0; i <= 4; i++) {",
    "        const yy = top + i * (height - top - bottom) / 4;",
    "        grid.appendChild(make('line', { x1: left, x2: width - right, y1: yy, y2: yy, stroke: '#d7d3c8' }));",
    "        const label = make('text', { x: 8, y: yy + 4 });",
    "        label.textContent = Math.round((ymax * (1 - i / 4)) * 100) / 100;",
    "        grid.appendChild(label);",
    "      }",
    "      const ticks = Array.from(new Set(state.axis.map((a, i) => i).filter(i => i === 0 || i === state.axis.length - 1 || i % Math.ceil(state.axis.length / 8) === 0)));",
    "      ticks.forEach(i => {",
    "        grid.appendChild(make('line', { x1: x(i), x2: x(i), y1: height - bottom, y2: height - bottom + 5, stroke: '#d7d3c8' }));",
    "        const label = make('text', { x: x(i), y: height - 18, 'text-anchor': 'middle' });",
    "        label.textContent = state.axis[i].fraction;",
    "        grid.appendChild(label);",
    "      });",
    "      svg.appendChild(grid);",
    "      rows.forEach((row, idx) => {",
    "        const points = state.profileColumns.map((col, i) => `${x(i)},${y(scaledValue(row[col]))}`).join(' ');",
    "        svg.appendChild(make('polyline', { points, fill: 'none', stroke: colors[idx % colors.length], 'stroke-width': 2.4, 'stroke-linejoin': 'round', 'stroke-linecap': 'round' }));",
    "      });",
    "      $('legend').innerHTML = rows.map((row, idx) => `<span><i style=\"background:${colors[idx % colors.length]}\"></i>${escapeHTML(rowLabel(row))}</span>`).join('');",
    "      drawAnnotation(rows);",
    "      setMetrics();",
    "    }",
    "    function drawAnnotation(rows) {",
    "      const skip = new Set(state.profileColumns);",
    "      const columns = state.headers.filter(h => !skip.has(h)).slice(0, 12);",
    "      $('annotation').querySelector('thead').innerHTML = '<tr>' + columns.map(c => `<th>${escapeHTML(c)}</th>`).join('') + '</tr>';",
    "      $('annotation').querySelector('tbody').innerHTML = rows.map(row => '<tr>' + columns.map(c => `<td>${escapeHTML(row[c] || '')}</td>`).join('') + '</tr>').join('');",
    "    }",
    "    async function boot() {",
    "      try {",
    "        const [profileText, meta] = await Promise.all([",
    "          fetch('profiles.tsv').then(r => { if (!r.ok) throw new Error('profiles.tsv not found'); return r.text(); }),",
    "          fetch('metadata.json').then(r => r.ok ? r.json() : {})",
    "        ]);",
    "        Object.assign(state, parseTSV(profileText));",
    "        state.meta = meta || {};",
    "        const profilePattern = state.meta.PROFILE_COLUMN_PATTERN ? new RegExp(state.meta.PROFILE_COLUMN_PATTERN) : /^[^|]+\\|[1-9][0-9]*$/;",
    "        state.profileColumns = state.headers.filter(h => profilePattern.test(h));",
    "        state.idColumn = state.meta.ID_COLUMN || ['Viewer_ID','id','protein_id','proteoform_id','peptide_id','Accession'].find(c => state.headers.includes(c));",
    "        if (!state.idColumn) throw new Error('No ID column found');",
    "        if (state.profileColumns.length < 1) throw new Error('No sample|fraction profile columns found');",
    "        initAxis();",
    "        $('title').textContent = state.meta.MAINTITLE || state.meta.PIPELINE || 'Complexome Viewer';",
    "        $('subtitle').textContent = [state.meta.SPECIES, state.meta.VERSION, state.meta.COMMENTS].filter(Boolean).join(' | ');",
    "        refreshOptions();",
    "        state.selectedIds = state.rows.length ? [rowId(state.rows[0])] : [];",
    "        refreshOptions();",
    "        draw();",
    "      } catch (error) {",
    "        $('status').innerHTML = `<span class=\"error\">${escapeHTML(error.message)}</span>`;",
    "      }",
    "    }",
    "    $('search').addEventListener('input', refreshOptions);",
    "    $('entitySelect').addEventListener('change', updateSelectionFromControl);",
    "    $('scale').addEventListener('change', draw);",
    "    $('clear').addEventListener('click', () => { state.selectedIds = []; refreshOptions(); draw(); });",
    "    window.addEventListener('resize', draw);",
    "    boot();",
    "  </script>",
    "</body>",
    "</html>"
  )
}

minimal_viewer_html <- function() {
  strsplit(r"---(<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>Complexome Viewer</title>
  <style>
    :root { color-scheme: light; --ink:#22252a; --muted:#666b74; --line:#d8dce2; --paper:#f5f7f8; --panel:#ffffff; --green:#2f7d5c; --blue:#2d6f98; --amber:#b98224; --red:#b54b42; --violet:#7756a4; --teal:#2f7f86; }
    * { box-sizing: border-box; }
    body { margin: 0; font-family: Arial, Helvetica, sans-serif; background: var(--paper); color: var(--ink); }
    header { padding: 16px 22px 12px; border-bottom: 1px solid var(--line); background: var(--panel); }
    h1 { margin: 0; font-size: 21px; font-weight: 700; letter-spacing: 0; }
    .subhead { margin-top: 5px; color: var(--muted); font-size: 13px; line-height: 1.35; }
    .related-viewers { display: none; gap: 8px; flex-wrap: wrap; padding: 8px 22px; background: #eef3f6; border-bottom: 1px solid var(--line); }
    .related-viewers a { color: var(--blue); font-size: 12px; font-weight: 700; text-decoration: none; border: 1px solid #b9ccd8; border-radius: 5px; padding: 5px 8px; background: #fff; }
    .related-viewers a:hover { background: #e1edf4; }
    main { display: grid; grid-template-columns: minmax(270px, 350px) minmax(0, 1fr); min-height: calc(100vh - 72px); }
    aside { border-right: 1px solid var(--line); background: #fbfcfd; padding: 14px; overflow: auto; display: flex; flex-direction: column; gap: 12px; }
    section { padding: 14px 18px 22px; overflow: auto; }
    label { display: block; margin: 0 0 5px; font-size: 12px; color: var(--muted); font-weight: 700; }
    input, select, button { width: 100%; font: inherit; border: 1px solid var(--line); border-radius: 6px; background: #fff; color: var(--ink); letter-spacing: 0; }
    input, select { padding: 8px 9px; }
    input[type="range"] { padding: 0; height: 30px; }
    option { padding: 5px 7px; }
    button { padding: 8px 10px; cursor: pointer; background: #edf0f2; }
    button:hover { background: #e2e7ea; }
    button.active { background: #dcebe4; border-color: #a8c9bb; color: #1f5d43; font-weight: 700; }
    .control { margin-bottom: 13px; }
    .split { display: grid; grid-template-columns: 1fr 1fr; gap: 9px; }
    .protein-filters { display: grid; gap: 6px; }
    .protein-filter { display: flex; align-items: center; gap: 7px; margin: 0; color: var(--ink); font-weight: 400; cursor: pointer; }
    .protein-filter input[type="checkbox"] { width: auto; margin: 0; padding: 0; }
    .metrics { display: grid; grid-template-columns: repeat(5, minmax(0, 1fr)); gap: 9px; margin-bottom: 12px; }
    .metric { background: var(--panel); border: 1px solid var(--line); border-radius: 8px; padding: 9px 11px; min-width: 0; }
    .metric strong { display: block; font-size: 19px; line-height: 1.1; overflow-wrap: anywhere; }
    .metric span { color: var(--muted); font-size: 12px; }
    .tabs { display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 12px; }
    .tabs button { width: auto; min-width: 110px; }
    .tab { display: none; }
    .tab.active { display: block; }
    .toolbar { display: grid; grid-template-columns: repeat(4, minmax(150px, 1fr)); gap: 10px; align-items: end; margin-bottom: 12px; }
    .peptide-toolbar { grid-template-columns: repeat(5, minmax(130px, 1fr)); }
    .wide2 { grid-column: span 2; }
    .viz { background: var(--panel); border: 1px solid var(--line); border-radius: 8px; min-height: 500px; padding: 12px; position: relative; }
    svg { width: 100%; height: 500px; display: block; }
    .peptide-viz { overflow-x: auto; overflow-y: hidden; scrollbar-gutter: stable; }
    .peptide-viz #peptideChart { max-width: none; }
    .peptide-navigation { color: var(--muted); font-size: 11px; line-height: 1.35; margin: -4px 0 8px; }
    .axis text { fill: var(--muted); font-size: 11px; }
    .axis line, .axis path { stroke: var(--line); }
    .legend { display: flex; flex-wrap: wrap; gap: 8px 14px; margin-top: 10px; font-size: 12px; color: var(--muted); }
    .legend i { display: inline-block; width: 22px; height: 3px; margin-right: 6px; vertical-align: middle; }
    .protein-table-wrap { max-height: 300px; overflow: auto; border: 1px solid var(--line); background: var(--panel); }
    .protein-table { margin: 0; border: 0; }
    .protein-table th, .protein-table td { padding: 5px 6px; font-size: 11px; white-space: nowrap; }
    .protein-table tr { cursor: pointer; }
    .protein-table tbody tr:hover { background: #eef5f2; }
    .protein-table tbody tr.selected { background: #dcebe4; }
    .selected-proteins { display: flex; flex-wrap: wrap; gap: 6px; margin-top: 8px; min-height: 0; }
    .selected-chip { display: inline-flex; align-items: center; gap: 5px; max-width: 100%; border: 1px solid #b9d4c8; border-radius: 4px; background: #eef6f2; color: #1f5d43; padding: 3px 5px 3px 7px; font-size: 11px; line-height: 1.2; }
    .selected-chip span { overflow: hidden; text-overflow: ellipsis; white-space: nowrap; max-width: 170px; }
    .selected-chip button { width: 14px; height: 14px; min-width: 14px; border: 0; border-radius: 3px; padding: 0; line-height: 12px; background: transparent; color: #1f5d43; opacity: 0; cursor: pointer; font-size: 12px; }
    .selected-chip:hover button, .selected-chip button:focus { opacity: 1; background: #d6e9df; }
    table { width: 100%; border-collapse: collapse; margin-top: 12px; background: var(--panel); border: 1px solid var(--line); }
    th, td { border-bottom: 1px solid var(--line); padding: 7px 8px; text-align: left; font-size: 12px; vertical-align: top; overflow-wrap: anywhere; }
    th { background: #eef1f3; color: var(--muted); font-weight: 700; }
    .status { color: var(--muted); font-size: 13px; margin: 9px 0; line-height: 1.35; }
    .dataset-notes { margin-top: auto; padding-top: 12px; border-top: 1px solid var(--line); color: var(--muted); font-size: 11.5px; line-height: 1.35; }
    .dataset-notes strong { display: block; color: var(--ink); font-size: 12px; margin-bottom: 6px; }
    .dataset-notes ul { margin: 0; padding-left: 16px; }
    .dataset-notes li { margin: 0 0 6px; }
    .error { color: var(--red); font-weight: 700; }
    .empty { fill: var(--muted); font-size: 14px; }
    #networkChart { touch-action: none; }
    .network-viz { min-height: 800px; }
    .network-viz svg { height: 780px; }
    .node { cursor: grab; touch-action: none; }
    .node.dragging { cursor: grabbing; }
    .network-label { pointer-events: none; user-select: none; }
    .network-edge-score { pointer-events: none; user-select: none; font-size: 9px; font-weight: 700; fill: #39424e; stroke: #ffffff; stroke-width: 3px; paint-order: stroke; stroke-linejoin: round; }
    .tooltip { position: absolute; display: none; max-width: 310px; pointer-events: none; z-index: 10; background: #22252a; color: #ffffff; border-radius: 6px; padding: 8px 10px; font-size: 12px; line-height: 1.4; box-shadow: 0 8px 24px rgba(20, 26, 32, 0.22); }
    .tooltip strong { display: block; margin-bottom: 4px; font-size: 12px; color: #ffffff; }
    .tooltip span { display: block; color: #edf0f2; }
    .evidence-head { display: flex; flex-wrap: wrap; align-items: baseline; justify-content: space-between; gap: 8px; margin: 14px 0 8px; }
    .evidence-head strong { font-size: 13px; }
    .evidence-head span { color: var(--muted); font-size: 12px; }
    .evidence-viz { min-height: 340px; overflow-x: auto; }
    .evidence-viz svg { height: 320px; min-width: 900px; }
    @media (max-width: 980px) { main { grid-template-columns: 1fr; } aside { border-right: 0; border-bottom: 1px solid var(--line); } .metrics { grid-template-columns: repeat(2, minmax(0, 1fr)); } .toolbar { grid-template-columns: repeat(2, minmax(0, 1fr)); } .wide2 { grid-column: span 2; } }
    @media (max-width: 560px) { .metrics, .toolbar, .split { grid-template-columns: 1fr; } .wide2 { grid-column: auto; } .protein-table-wrap { max-height: 230px; } }
  </style>
</head>
<body>
  <header>
    <h1 id="title">Complexome Viewer</h1>
    <div class="subhead" id="subtitle"></div>
  </header>
  <div id='relatedViewers' class='related-viewers'></div>
  <main>
    <aside>
      <div class="sidebar-controls">
        <div class="control"><label for="search">Search protein / gene ID</label><input id="search" type="search" autocomplete="off"></div>
        <div class="control">
          <label>Protein filters</label>
          <div class="protein-filters">
            <label class="protein-filter" for="phosphoOnly"><input id="phosphoOnly" type="checkbox"> Identified phosphosite(s)</label>
            <label class="protein-filter" for="multiProteoformOnly"><input id="multiProteoformOnly" type="checkbox"> Multiple proteoforms (&gt;1)</label>
          </div>
        </div>
        <div class="control">
          <label>Profiles</label>
          <div class="protein-table-wrap">
            <table class="protein-table" id="proteinTable"><thead></thead><tbody></tbody></table>
          </div>
          <div class="selected-proteins" id="selectedProteins"></div>
        </div>
        <div class="control"><label for="profileDetail">Profile detail</label><select id="profileDetail"><option value="proteoform">Proteoform profiles</option><option value="peptide">Peptide profiles</option><option value="protein">Protein sum</option></select></div>
        <div class="split">
          <div class="control"><label for="scale">Scale</label><select id="scale"><option value="linear">Linear</option><option value="log10">Log10 + 1</option></select></div>
          <div class="control"><label for="profileMode">Mode</label><select id="profileMode"><option value="raw">Raw</option><option value="relative">Relative</option></select></div>
        </div>
        <div class="control"><label for="smooth">Gaussian smoothing sigma <span id="smoothLabel">0</span></label><input id="smooth" type="range" min="0" max="4" step="0.25" value="0"></div>
        <button id="clear">Clear selection</button>
        <div class="status" id="status">Loading data...</div>
      </div>
      <div class="dataset-notes" id="datasetNotes" style="display:none"><strong>Dataset notes</strong><ul id="datasetNotesList"></ul></div>
    </aside>
    <section>
      <div class="tabs">
        <button class="tabButton active" data-tab="profiles">Profiles</button>
        <button class="tabButton" data-tab="peptides">Peptide Map</button>
        <button class="tabButton" data-tab="network">Network</button>
      </div>
      <div class="tab active" id="tab-profiles">
        <div class="toolbar">
          <div><label for="sampleFilter">Sample</label><select id="sampleFilter"></select></div>
          <div><label for="plotMode">Plot</label><select id="plotMode"><option value="line">Line</option><option value="points">Line + Points</option></select></div>
          <div><label for="maxProfiles">Max Profiles</label><input id="maxProfiles" type="number" min="1" max="24" value="8"></div>
        </div>
        <div class="viz"><svg id="profileChart" role="img"></svg><div class="tooltip" id="profileTooltip"></div><div class="legend" id="profileLegend"></div></div>
        <div class="evidence-head"><strong id="profileEvidenceTitle">Fraction peptide evidence</strong><span id="profileEvidenceStatus">No profile point selected</span></div>
        <div class="viz evidence-viz"><svg id="profileEvidenceChart" role="img"></svg></div>
      </div>
      <div class="tab" id="tab-peptides">
        <div class="toolbar peptide-toolbar">
          <div class="wide2"><label for="peptideProtein">Protein</label><select id="peptideProtein"></select></div>
          <div><label for="peptideProteoform">Proteoform</label><select id="peptideProteoform"></select></div>
          <div><label for="peptideColor">Peptide color</label><select id="peptideColor"><option value="proteoform">Proteoform</option><option value="uniform">Uniform</option></select></div>
          <div><label for="peptideScale">Map scale</label><select id="peptideScale"><option value="readable">Readable (scroll)</option><option value="fit">Fit whole protein</option></select></div>
        </div>
        <div class="peptide-navigation" id="peptideNavigation">Readable scale keeps long proteins and phosphosite markers large enough to inspect; scroll horizontally to move along the sequence.</div>
        <div class="viz peptide-viz" id="peptideViz"><svg id="peptideChart" role="img"></svg><div class="tooltip" id="peptideTooltip"></div></div>
        <div class="evidence-head"><strong>Peptide detail</strong><span id="peptideDetailStatus">Click a visualized peptide</span></div>
        <table id="peptideTable" style="display:none"><thead></thead><tbody></tbody></table>
      </div>
      <div class="tab" id="tab-network">
        <div class="toolbar">
          <div class="wide2"><label for="networkSearch">Network Search</label><input id="networkSearch" type="search" autocomplete="off"></div>
          <div><label for="minScore">Min Score <span id="minScoreLabel">0.00</span></label><input id="minScore" type="range" min="0" max="1" step="0.01" value="0"></div>
          <div><label for="networkMaxEdges">Top Edges</label><input id="networkMaxEdges" type="number" min="5" max="250" value="80"></div>
        </div>
        <div class="viz network-viz"><svg id="networkChart" role="img"></svg><div class="tooltip" id="networkTooltip"></div><div class="legend" id="networkLegend"></div></div>
      </div>
    </section>
  </main>
  <script>
    const colors = ["#2f7d5c", "#2d6f98", "#b98224", "#7756a4", "#b54b42", "#2f7f86", "#595f72", "#9b5f2f", "#4d7f3a", "#7d4f6a"];
    const state = { manifest: {}, rows: [], meta: {}, headers: [], profileColumns: [], axis: [], idColumn: "", proteinIndex: [], filtered: [], selectedIds: [], selectionClickTimer: null, peptideMap: [], referenceModSites: new Map(), selectedPeptideMapRow: null, selectedPeptideMapKey: "", pointStats: new Map(), peptideEvidence: new Map(), peptideEvidenceLoaded: false, peptideEvidenceLoading: null, peptideEvidenceLoadedBuckets: new Set(), selectedEvidencePoint: null, networkEdges: [], networkNodes: [], nodeLookup: new Map(), networkNodePositions: new Map(), networkFocusedNode: "", activeTab: "profiles" };
    const $ = id => document.getElementById(id);
    const escapeMap = {"&":"&amp;", "<":"&lt;", ">":"&gt;", "\"":"&quot;", "'":"&#39;"};

    function parseTSV(text) {
      const lines = String(text || "").replace(/\r/g, "").split("\n").filter(line => line.length > 0);
      if (lines.length < 1) return { headers: [], rows: [] };
      const headers = lines[0].split("\t");
      const rows = lines.slice(1).map(line => {
        const parts = line.split("\t");
        const row = {};
        headers.forEach((h, i) => { row[h] = parts[i] === undefined ? "" : parts[i]; });
        return row;
      });
      return { headers, rows };
    }
    function numeric(value, fallback = 0) { const n = Number(value); return Number.isFinite(n) ? n : fallback; }
    function escapeHTML(value) { return String(value == null ? "" : value).replace(/[&<>"'']/g, ch => escapeMap[ch]); }
    function processingLegendEntries() {
      const values = [];
      const addValue = value => {
        if (Array.isArray(value)) value.forEach(addValue);
        else if (typeof value === "string") value.split("|").forEach(part => { const item = part.trim().replace(/\|+$/, ""); if (item) values.push(item); });
      };
      addValue(state.meta.LEGEND || "");
      addValue(state.meta.PROCESSING_LEGEND || state.meta.PROCESSING_LEGEND_TEXT || "");
      return Array.from(new Set(values)).filter(Boolean);
    }
    function renderDatasetNotes() {
      const wrap = $("datasetNotes");
      const list = $("datasetNotesList");
      if (!wrap || !list) return;
      const entries = processingLegendEntries();
      if (entries.length < 1) { wrap.style.display = "none"; list.innerHTML = ""; return; }
      list.innerHTML = entries.map(entry => `<li>${escapeHTML(entry)}</li>`).join("");
      wrap.style.display = "block";
    }
    function unique(values) { return Array.from(new Set(values.filter(v => v != null && String(v).length > 0))); }
    function featureType(row) { return String(row.feature_type || row.type || "").toLowerCase(); }
    function stripProteoformSuffix(id) { return String(id || "").replace(/_[0-9]+$/, ""); }
    function rowId(row) { return String(row[state.idColumn] || row.Viewer_ID || row.id || row.protein_id || row.proteoform_id || row.peptide_id || row.Accession || ""); }
    function rowKeys(row) { return unique([rowId(row), row.Viewer_ID, row.id, row.Accession, row.Uniprot_ID, row.protein_id, row.proteoform_id, row.peptide_id, rowProtein(row)]); }
    function rowGene(row) { return String(row.Gene || row.gene_name || row.gene || ""); }
    function monomerMw(row) { return numeric(row["Pred. Protein MW [kDa]"] || row.monomer_mw_kda || row.monomer_mw || row.predicted_mw_kda, NaN); }
    function rowProtein(row) {
      const ft = featureType(row);
      if (row.protein_id) return String(row.protein_id);
      if (ft === "peptide") {
        if (row.Uniprot_ID) return String(row.Uniprot_ID);
        if (row.Accession) return stripProteoformSuffix(row.Accession);
      }
      if (row.Accession) return ft === "proteoform" ? String(row.Accession) : stripProteoformSuffix(row.Accession);
      if (row.Uniprot_ID) return String(row.Uniprot_ID);
      const id = rowId(row);
      return ft === "proteoform" ? stripProteoformSuffix(id) : id;
    }
    function rowLabel(row) {
      const gene = rowGene(row);
      const acc = row.Accession || row.protein_id || row.proteoform_id || rowId(row);
      const name = row["Protein name"] || row.protein_name || "";
      return [rowId(row), gene || acc, name].filter(Boolean).join(" | ");
    }
    function formatMw(value) {
      if (!Number.isFinite(value)) return "";
      return value >= 100 ? value.toFixed(0) : value.toFixed(1);
    }
    function proteinSearchText(item) { return [item.protein_id, item.gene_id].filter(Boolean).join(" ").toLowerCase(); }
    function selectedDetail() { return $("profileDetail") ? $("profileDetail").value : "proteoform"; }
    function rowsForProtein(protein, detail) {
      const rows = state.rows.filter(row => rowProtein(row) === protein && featureType(row) === detail);
      if (detail === "proteoform" && rows.length < 1) {
        return state.rows.filter(row => rowProtein(row) === protein && featureType(row) === "protein");
      }
      return rows;
    }
    function selectedRows(limit = null) {
      if (state.selectedIds.length < 1) return [];
      const detail = selectedDetail();
      let rows = state.selectedIds.flatMap(protein => rowsForProtein(protein, detail));
      rows.sort((a, b) => rowId(a).localeCompare(rowId(b), undefined, { numeric: true, sensitivity: "base" }));
      if (limit == null && detail === "proteoform" && state.selectedIds.length === 1) return rows;
      const maxProfiles = limit == null ? numeric($("maxProfiles").value, 8) : limit;
      return rows.slice(0, Math.max(1, maxProfiles));
    }
    function validProteoformId(value) {
      const id = String(value || "").trim();
      return id && !["NA", "null", "undefined", "unassigned"].includes(id) ? id : "";
    }
    function proteinProteoformColorMap(protein) {
      const proteinId = String(protein || "");
      const ids = [];
      state.rows
        .filter(row => rowProtein(row) === proteinId && featureType(row) === "proteoform")
        .sort((a, b) => rowId(a).localeCompare(rowId(b), undefined, { numeric: true, sensitivity: "base" }))
        .forEach(row => {
          const id = validProteoformId(row.proteoform_id || row.Accession || rowId(row));
          if (id && !ids.includes(id)) ids.push(id);
        });
      state.peptideMap
        .filter(row => String(row.protein_id || "") === proteinId)
        .forEach(row => {
          const id = validProteoformId(row.proteoform_id);
          if (id && !ids.includes(id)) ids.push(id);
        });
      return new Map(ids.map((id, idx) => [id, colors[idx % colors.length]]));
    }
    function peptideProfileProteoformIds(row) {
      const protein = rowProtein(row);
      const keys = new Set(rowKeys(row).map(value => String(value || "")));
      [
        row.peptide_id,
        row.peptide_sequence,
        row.Sequence,
        row.modified_sequence,
        row["Modified.Sequence"],
        rowId(row)
      ].forEach(value => {
        if (value != null && String(value).length > 0) keys.add(String(value));
      });
      return unique(state.peptideMap
        .filter(peptide => String(peptide.protein_id || "") === protein)
        .filter(peptide => keys.has(String(peptide.peptide_id || "")) || keys.has(String(peptide.peptide_sequence || "")) || keys.has(String(peptide.modified_sequence || "")))
        .map(peptide => validProteoformId(peptide.proteoform_id))
        .filter(Boolean));
    }
    function profileTraceColor(row, idx) {
      if (selectedDetail() !== "peptide") return colors[idx % colors.length];
      const colorMap = proteinProteoformColorMap(rowProtein(row));
      if (colorMap.size > 1) {
        const proteoformIds = peptideProfileProteoformIds(row);
        for (const id of proteoformIds) {
          if (colorMap.has(id)) return colorMap.get(id);
        }
      }
      return colors[0];
    }
    function profileLegendEntries(rows, series) {
      if (selectedDetail() !== "peptide") {
        return rows.map((row, idx) => ({ color: colors[idx % colors.length], label: rowLabel(row) }));
      }
      const proteins = unique(rows.map(rowProtein));
      const entries = [];
      proteins.forEach(protein => {
        const colorMap = proteinProteoformColorMap(protein);
        if (colorMap.size > 1) {
          const visibleIds = new Set();
          rows.filter(row => rowProtein(row) === protein).forEach(row => peptideProfileProteoformIds(row).forEach(id => visibleIds.add(id)));
          colorMap.forEach((color, id) => {
            if (!visibleIds.has(id)) return;
            const labelRows = state.peptideMap.filter(row => String(row.protein_id || "") === protein && validProteoformId(row.proteoform_id) === id);
            const label = proteoformLabelForId(id, labelRows);
            entries.push({ color, label: proteins.length > 1 ? `${proteinChipLabel(protein)} | ${label}` : label });
          });
        } else {
          entries.push({ color: colors[0], label: proteins.length > 1 ? `${proteinChipLabel(protein)} | peptides` : "Peptides" });
        }
      });
      return entries.length > 0 ? entries : rows.map(row => ({ color: colors[0], label: rowLabel(row) }));
    }
    function selectedKeySet() {
      const keys = new Set();
      state.selectedIds.forEach(k => keys.add(k));
      selectedRows(24).forEach(row => rowKeys(row).forEach(k => keys.add(k)));
      return keys;
    }
    function hasIdentifiedPhospho(row) {
      const text = [
        row.identified_ptm_class,
        row.identified_ptm_summary,
        row.modification_class,
        row.modified_sequence
      ].map(value => String(value || "")).join(" ");
      return /phospho|unimod:21/i.test(text);
    }
    function buildProteinIndex() {
      const byProtein = new Map();
      const ensure = protein => {
        const id = String(protein || "").trim();
        if (!id) return null;
        if (!byProtein.has(id)) {
          byProtein.set(id, { protein_id: id, gene_id: "", monomer_mw_kda: NaN, proteoforms: new Set(), proteinRows: new Set(), peptides: new Set(), has_phospho: false });
        }
        return byProtein.get(id);
      };
      state.rows.forEach(row => {
        const item = ensure(rowProtein(row));
        if (!item) return;
        if (!item.gene_id && rowGene(row)) item.gene_id = rowGene(row);
        const mw = monomerMw(row);
        if (!Number.isFinite(item.monomer_mw_kda) && Number.isFinite(mw) && mw > 0) item.monomer_mw_kda = mw;
        const ft = featureType(row);
        if (ft === "proteoform") item.proteoforms.add(rowId(row));
        if (ft === "protein") item.proteinRows.add(rowId(row));
        if (ft === "peptide") item.peptides.add(rowId(row));
        if (hasIdentifiedPhospho(row)) item.has_phospho = true;
      });
      state.peptideMap.forEach(row => {
        const item = ensure(row.protein_id);
        if (!item) return;
        if (!item.gene_id && row.gene_name) item.gene_id = String(row.gene_name);
        if (row.peptide_id) item.peptides.add(String(row.peptide_id));
        if (hasIdentifiedPhospho(row)) item.has_phospho = true;
      });
      state.proteinIndex = Array.from(byProtein.values()).map(item => ({
        protein_id: item.protein_id,
        gene_id: item.gene_id,
        n_proteoforms: item.proteoforms.size > 0 ? item.proteoforms.size : (item.proteinRows.size > 0 ? 1 : 0),
        n_peptides: item.peptides.size,
        has_phospho: item.has_phospho,
        monomer_mw_kda: Number.isFinite(item.monomer_mw_kda) ? item.monomer_mw_kda : null
      })).sort((a, b) => a.protein_id.localeCompare(b.protein_id));
    }
    function makeSvg(name, attrs = {}) {
      const el = document.createElementNS("http://www.w3.org/2000/svg", name);
      Object.entries(attrs).forEach(([k, v]) => el.setAttribute(k, v));
      return el;
    }
    async function fetchJSON(file, fallback = {}) {
      try {
        const r = await fetch(file);
        if (!r.ok) return fallback;
        return await r.json();
      } catch (error) {
        return fallback;
      }
    }
    async function fetchTextOptional(file) {
      if (!file) return "";
      try {
        const r = await fetch(file);
        if (!r.ok) return "";
        return await r.text();
      } catch (error) {
        return "";
      }
    }
    function fileName(key, fallback) {
      const files = state.manifest.files || {};
      return files[key] || fallback;
    }
    function pointStatsKey(profileId, profileCol) { return `${profileId}\u001f${profileCol}`; }
    function buildPointStats(rows) {
      state.pointStats = new Map();
      rows.forEach(row => {
        const profileId = String(row.profile_id || "");
        const profileCol = String(row.profile_col || "");
        if (profileId && profileCol) state.pointStats.set(pointStatsKey(profileId, profileCol), row);
      });
    }
    function pointStatsFor(row, profileCol) {
      const keys = rowKeys(row);
      for (const key of keys) {
        const hit = state.pointStats.get(pointStatsKey(key, profileCol));
        if (hit) return hit;
      }
      return null;
    }
    function profileIndexForColumn(col) {
      const idx = state.profileColumns.indexOf(col);
      return idx < 0 ? 0 : idx + 1;
    }
    function profileEvidenceKey(profileId, profileIndex) { return `${profileId}\u001f${profileIndex}`; }
    function buildPeptideEvidence(rows, reset = true) {
      if (reset) state.peptideEvidence = new Map();
      rows.forEach(row => {
        const profileId = String(row.profile_id || "");
        const profileIndex = String(row.profile_index || "");
        if (!profileId || !profileIndex) return;
        const key = profileEvidenceKey(profileId, profileIndex);
        if (!state.peptideEvidence.has(key)) state.peptideEvidence.set(key, []);
        state.peptideEvidence.get(key).push(row);
      });
      state.peptideEvidence.forEach(rowsForPoint => {
        rowsForPoint.sort((a, b) => String(a.modified_sequence || a.peptide_sequence || a.peptide_id || "").localeCompare(String(b.modified_sequence || b.peptide_sequence || b.peptide_id || ""), undefined, { sensitivity: "base" }));
      });
    }
    function peptideEvidenceShardFiles() {
      const files = state.manifest.files || {};
      return files.profile_peptide_evidence_shards || null;
    }
    function peptideEvidenceShardCount() {
      const files = state.manifest.files || {};
      const shards = peptideEvidenceShardFiles();
      const explicit = numeric(files.profile_peptide_evidence_shard_count, NaN);
      if (Number.isFinite(explicit) && explicit > 0) return Math.round(explicit);
      return shards ? Math.max(Object.keys(shards).length, 1) : 0;
    }
    function peptideEvidenceBucketForKey(key) {
      const count = peptideEvidenceShardCount();
      if (count < 1) return 0;
      let sum = 0;
      String(key || "").split("").forEach(ch => { sum += ch.charCodeAt(0); });
      return sum % count;
    }
    function peptideEvidenceBucketsForPoint(point) {
      if (!point) return [];
      return unique((point.profileKeys || []).map(key => String(peptideEvidenceBucketForKey(key))));
    }
    function peptideEvidenceShardFile(bucket) {
      const shards = peptideEvidenceShardFiles();
      if (!shards) return "";
      return shards[String(bucket)] || shards[Number(bucket)] || "";
    }
    function peptideEvidenceReady(point) {
      const shards = peptideEvidenceShardFiles();
      if (!shards) return state.peptideEvidenceLoaded;
      return peptideEvidenceBucketsForPoint(point).every(bucket => state.peptideEvidenceLoadedBuckets.has(String(bucket)));
    }
    function ensurePeptideEvidenceLoaded() {
      if (state.peptideEvidenceLoaded) return Promise.resolve();
      if (state.peptideEvidenceLoading) return state.peptideEvidenceLoading;
      const evidenceFile = fileName("profile_peptide_evidence", "profile_peptide_evidence.tsv");
      $("profileEvidenceStatus").textContent = "Loading peptide evidence";
      state.peptideEvidenceLoading = fetchTextOptional(evidenceFile).then(text => {
        buildPeptideEvidence(parseTSV(text).rows);
        state.peptideEvidenceLoaded = true;
        state.peptideEvidenceLoading = null;
      }).catch(() => {
        state.peptideEvidenceLoaded = true;
        state.peptideEvidenceLoading = null;
      });
      return state.peptideEvidenceLoading;
    }
    function ensurePeptideEvidenceForPoint(point) {
      const shards = peptideEvidenceShardFiles();
      if (!shards) return ensurePeptideEvidenceLoaded();
      const missingBuckets = peptideEvidenceBucketsForPoint(point).filter(bucket => !state.peptideEvidenceLoadedBuckets.has(String(bucket)));
      if (missingBuckets.length < 1) return Promise.resolve();
      $("profileEvidenceStatus").textContent = `Loading peptide evidence (${missingBuckets.length} shard${missingBuckets.length === 1 ? "" : "s"})`;
      return Promise.all(missingBuckets.map(bucket => {
        const file = peptideEvidenceShardFile(bucket);
        if (!file) {
          state.peptideEvidenceLoadedBuckets.add(String(bucket));
          return Promise.resolve();
        }
        return fetchTextOptional(file).then(text => {
          buildPeptideEvidence(parseTSV(text).rows, false);
          state.peptideEvidenceLoadedBuckets.add(String(bucket));
        }).catch(() => {
          state.peptideEvidenceLoadedBuckets.add(String(bucket));
        });
      }));
    }
    function evidenceRowsForPoint(point) {
      if (!point) return [];
      for (const key of point.profileKeys || []) {
        const rows = state.peptideEvidence.get(profileEvidenceKey(key, point.profileIndex));
        if (rows && rows.length > 0) return rows;
      }
      return [];
    }
    function resetProfileEvidence() {
      state.selectedEvidencePoint = null;
      drawProfileEvidence();
    }
    function selectProfilePoint(point) {
      state.selectedEvidencePoint = point;
      drawProfileEvidence();
      ensurePeptideEvidenceForPoint(point).then(drawProfileEvidence);
    }
    function formatTooltipNumber(value, digits = 4) {
      const n = Number(value);
      if (!Number.isFinite(n)) return "n/a";
      const abs = Math.abs(n);
      if ((abs > 0 && abs < 0.001) || abs >= 1000000) return n.toExponential(3);
      return n.toLocaleString(undefined, { maximumSignificantDigits: digits });
    }
    function showProfileTooltip(event, point) {
      const tooltip = $("profileTooltip");
      const wrap = tooltip.parentElement;
      const rect = wrap && wrap.getBoundingClientRect ? wrap.getBoundingClientRect() : { left: 0, top: 0, width: 1040, height: 500 };
      const left = Math.min(Math.max(8, (event.clientX || rect.left) - rect.left + 12), Math.max(8, rect.width - 320));
      const top = Math.min(Math.max(8, (event.clientY || rect.top) - rect.top + 12), Math.max(8, rect.height - 150));
      const mw = Number.isFinite(point.axis.mw) ? `${formatTooltipNumber(point.axis.mw, 4)} kDa` : "n/a";
      const peptides = Number.isFinite(point.nIdentifiedPeptides) ? Math.round(point.nIdentifiedPeptides).toLocaleString() : "n/a";
      tooltip.style.left = `${left}px`;
      tooltip.style.top = `${top}px`;
      tooltip.innerHTML = [
        `<strong>${escapeHTML(point.label)}</strong>`,
        `<span>Fraction: ${escapeHTML(point.axis.fraction || point.index + 1)}</span>`,
        `<span>Calculated MW: ${escapeHTML(mw)}</span>`,
        `<span>Identified peptides: ${escapeHTML(peptides)}</span>`,
        `<span>Normalized intensity: ${escapeHTML(formatTooltipNumber(point.normalizedIntensity))}</span>`,
        `<span>Raw intensity: ${escapeHTML(formatTooltipNumber(point.rawIntensity))}</span>`
      ].join("");
      tooltip.style.display = "block";
    }
    function hideProfileTooltip() {
      $("profileTooltip").style.display = "none";
    }
    function initAxis() {
      const mw = Array.isArray(state.meta.MW) ? state.meta.MW : [];
      state.axis = state.profileColumns.map((name, i) => {
        const parts = name.split("|");
        return { name, sample: parts.slice(0, -1).join("|") || name.replace(/\|.*$/, ""), fraction: Number(parts[parts.length - 1]), mw: mw[i] === undefined ? null : Number(mw[i]) };
      });
      const samples = unique(state.axis.map(a => a.sample));
      $("sampleFilter").innerHTML = `<option value="">All</option>` + samples.map(s => `<option value="${escapeHTML(s)}">${escapeHTML(s)}</option>`).join("");
    }
    function setMetrics() {}
    function refreshOptions() {
      const query = $("search").value.trim().toLowerCase();
      const phosphoOnly = $("phosphoOnly").checked;
      const multiProteoformOnly = $("multiProteoformOnly").checked;
      state.filtered = state.proteinIndex.filter(item => {
        if (query && !proteinSearchText(item).includes(query)) return false;
        if (phosphoOnly && !item.has_phospho) return false;
        if (multiProteoformOnly && item.n_proteoforms <= 1) return false;
        return true;
      });
      const selected = new Set(state.selectedIds);
      const table = $("proteinTable");
      table.querySelector("thead").innerHTML = "<tr><th>Protein ID</th><th>Gene ID</th><th>Proteoforms</th><th>Peptides</th><th>MW kDa</th></tr>";
      table.querySelector("tbody").innerHTML = state.filtered.slice(0, 1000).map(item => {
        const id = item.protein_id;
        const cls = selected.has(id) ? " class=\"selected\"" : "";
        return `<tr data-protein-id="${escapeHTML(id)}"${cls}><td>${escapeHTML(id)}</td><td>${escapeHTML(item.gene_id)}</td><td>${item.n_proteoforms.toLocaleString()}</td><td>${item.n_peptides.toLocaleString()}</td><td>${escapeHTML(formatMw(item.monomer_mw_kda))}</td></tr>`;
      }).join("");
      if (state.filtered.length < 1) {
        table.querySelector("tbody").innerHTML = "<tr><td colspan=\"5\">No matching proteins</td></tr>";
      }
      renderSelectedProteins();
      $("status").textContent = `${state.filtered.length.toLocaleString()} matching proteins`;
    }
    function proteinIdFromTableEvent(event) {
      const row = event.target.closest("tr[data-protein-id]");
      return row ? row.getAttribute("data-protein-id") : "";
    }
    function proteinChipLabel(id) {
      const item = state.proteinIndex.find(row => row.protein_id === id);
      if (!item) return id;
      return [item.gene_id, item.protein_id].filter(Boolean).join(" | ");
    }
    function renderSelectedProteins() {
      const wrap = $("selectedProteins");
      if (!wrap) return;
      wrap.innerHTML = state.selectedIds.map(id => {
        const label = proteinChipLabel(id);
        return `<div class="selected-chip" data-protein-id="${escapeHTML(id)}" title="${escapeHTML(label)}"><span>${escapeHTML(label)}</span><button type="button" data-remove-protein-id="${escapeHTML(id)}" aria-label="Remove ${escapeHTML(id)}">x</button></div>`;
      }).join("");
    }
    function applyProteinSelection(id, mode = "single") {
      if (!id) return;
      if (mode === "toggle") {
        state.selectedIds = state.selectedIds.includes(id) ? state.selectedIds.filter(v => v !== id) : state.selectedIds.concat(id);
      } else if (mode === "add") {
        if (!state.selectedIds.includes(id)) state.selectedIds = state.selectedIds.concat(id);
      } else {
        state.selectedIds = [id];
      }
      state.selectedEvidencePoint = null;
      refreshOptions();
      syncPeptideProteinWithSelection();
      drawAll();
    }
    function selectProteinRow(event) {
      if (event.detail > 1) return;
      const id = proteinIdFromTableEvent(event);
      if (!id) return;
      if (state.selectionClickTimer) clearTimeout(state.selectionClickTimer);
      const mode = (event.ctrlKey || event.metaKey) ? "toggle" : "single";
      state.selectionClickTimer = setTimeout(() => {
        state.selectionClickTimer = null;
        applyProteinSelection(id, mode);
      }, 260);
    }
    function addProteinRow(event) {
      const id = proteinIdFromTableEvent(event);
      if (!id) return;
      if (state.selectionClickTimer) {
        clearTimeout(state.selectionClickTimer);
        state.selectionClickTimer = null;
      }
      applyProteinSelection(id, "add");
    }
    function removeSelectedProtein(event) {
      const button = event.target.closest("[data-remove-protein-id]");
      if (!button) return;
      const id = button.getAttribute("data-remove-protein-id");
      state.selectedIds = state.selectedIds.filter(value => value !== id);
      state.selectedEvidencePoint = null;
      refreshOptions();
      syncPeptideProteinWithSelection();
      drawAll();
    }
    function axisForColumn(col) { return state.axis.find(a => a.name === col) || { name: col, fraction: null, mw: null }; }
    function mirrorColumnsByMw(cols) {
      const axes = cols.map(axisForColumn).filter(a => Number.isFinite(a.mw));
      if (axes.length > 1 && axes[0].mw < axes[axes.length - 1].mw) return cols.slice().reverse();
      return cols;
    }
    function mirroredSourceColumnsForDisplay(cols) {
      const sourceCols = cols.slice();
      const groups = new Map();
      cols.forEach((col, idx) => {
        const sample = axisForColumn(col).sample || "";
        if (!groups.has(sample)) groups.set(sample, []);
        groups.get(sample).push(idx);
      });
      groups.forEach(indices => {
        const reversed = indices.map(idx => cols[idx]).reverse();
        indices.forEach((idx, localIdx) => { sourceCols[idx] = reversed[localIdx]; });
      });
      return sourceCols;
    }
    function profileColumnsForView() {
      const sample = $("sampleFilter").value;
      const cols = sample ? state.axis.filter(a => a.sample === sample).map(a => a.name) : state.profileColumns;
      return mirrorColumnsByMw(cols);
    }
    function plotScaleValue(value) {
      const v = Number(value);
      if (!Number.isFinite(v)) return NaN;
      return $("scale").value === "log10" ? Math.log10(Math.max(v, 0) + 1) : v;
    }
    function indicesBySample(cols) {
      const groups = new Map();
      cols.forEach((col, idx) => {
        const sample = axisForColumn(col).sample || "";
        if (!groups.has(sample)) groups.set(sample, []);
        groups.get(sample).push(idx);
      });
      return Array.from(groups.values());
    }
    function gaussianSmoothValues(values, sigma) {
      const y = values.map(value => Number(value));
      const s = Math.min(Math.max(Number(sigma), 0), 4);
      if (!Number.isFinite(s) || s <= 0 || y.length < 3) return y;
      const radius = Math.max(1, Math.ceil(3 * s));
      const offsets = [];
      const weights = [];
      for (let offset = -radius; offset <= radius; offset++) {
        offsets.push(offset);
        weights.push(Math.exp(-(offset * offset) / (2 * s * s)));
      }
      return y.map((value, i) => {
        let weightedSum = 0;
        let weightSum = 0;
        offsets.forEach((offset, j) => {
          const idx = i + offset;
          if (idx < 0 || idx >= y.length || !Number.isFinite(y[idx])) return;
          weightedSum += y[idx] * weights[j];
          weightSum += weights[j];
        });
        return weightSum > 0 ? weightedSum / weightSum : value;
      });
    }
    function transformSeries(row, cols) {
      let values = cols.map(col => numeric(row[col], NaN));
      const sampleGroups = indicesBySample(cols);
      if ($("profileMode").value === "relative") {
        sampleGroups.forEach(indices => {
          const maxValue = Math.max(...indices.map(i => values[i]).filter(Number.isFinite), 0);
          if (maxValue > 0) indices.forEach(i => { values[i] = values[i] / maxValue; });
        });
      }
      const sigma = numeric($("smooth").value, 0);
      if (sigma > 0) {
        sampleGroups.forEach(indices => {
          const smoothed = gaussianSmoothValues(indices.map(i => values[i]), sigma);
          indices.forEach((idx, localIdx) => { values[idx] = smoothed[localIdx]; });
        });
      }
      return values.map(v => {
        const scaled = plotScaleValue(v);
        return Number.isFinite(scaled) ? scaled : 0;
      });
    }
    function drawProfile() {
      const svg = $("profileChart");
      hideProfileTooltip();
      const rows = selectedRows();
      const cols = profileColumnsForView();
      const sourceCols = mirroredSourceColumnsForDisplay(cols);
      const width = 1040, height = 500, left = 62, right = 20, top = 64, bottom = 56;
      svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
      svg.innerHTML = "";
      if (cols.length < 1 || rows.length < 1) {
        const label = makeSvg("text", { x: 24, y: 40, class: "empty" });
        label.textContent = `No ${selectedDetail()} profiles for the selected protein`;
        svg.appendChild(label);
        $("profileLegend").innerHTML = "";
        return;
      }
      const series = rows.map((row, idx) => ({
        row,
        color: profileTraceColor(row, idx),
        values: transformSeries(row, sourceCols),
        normalizedValues: sourceCols.map(col => numeric(row[col], NaN))
      }));
      const ymax = Math.max(...series.flatMap(s => s.values), 1);
      const x = i => left + (i / Math.max(cols.length - 1, 1)) * (width - left - right);
      const y = v => top + (1 - (v / ymax)) * (height - top - bottom);
      const grid = makeSvg("g", { class: "axis" });
      for (let i = 0; i <= 4; i++) {
        const yy = top + i * (height - top - bottom) / 4;
        grid.appendChild(makeSvg("line", { x1: left, x2: width - right, y1: yy, y2: yy, stroke: "#d8dce2" }));
        const label = makeSvg("text", { x: 8, y: yy + 4 });
        label.textContent = Math.round((ymax * (1 - i / 4)) * 100) / 100;
        grid.appendChild(label);
      }
      const labelStep = Math.max(1, Math.ceil(cols.length / 9));
      const ticks = Array.from(new Set(cols.map((_, i) => i).filter(i => i === 0 || i === cols.length - 1 || i % labelStep === 0)));
      const mwAxisY = top - 28;
      grid.appendChild(makeSvg("line", { x1: left, x2: width - right, y1: mwAxisY, y2: mwAxisY, stroke: "#d8dce2" }));
      cols.forEach((col, i) => {
        const axis = axisForColumn(col);
        if (Number.isFinite(axis.mw)) {
          grid.appendChild(makeSvg("line", { x1: x(i), x2: x(i), y1: mwAxisY, y2: mwAxisY - 3, stroke: "#d8dce2" }));
        }
      });
      ticks.forEach(i => {
        const axis = axisForColumn(cols[i]);
        grid.appendChild(makeSvg("line", { x1: x(i), x2: x(i), y1: height - bottom, y2: height - bottom + 5, stroke: "#d8dce2" }));
        const fractionLabel = makeSvg("text", { x: x(i), y: height - 20, "text-anchor": "middle" });
        fractionLabel.textContent = String(axis.fraction || i + 1);
        grid.appendChild(fractionLabel);
        if (Number.isFinite(axis.mw)) {
          grid.appendChild(makeSvg("line", { x1: x(i), x2: x(i), y1: mwAxisY, y2: mwAxisY + 5, stroke: "#d8dce2" }));
          const mwLabel = makeSvg("text", { x: x(i), y: mwAxisY - 8, "text-anchor": "middle" });
          mwLabel.textContent = Math.round(axis.mw).toLocaleString();
          grid.appendChild(mwLabel);
        }
      });
      const mwTitle = makeSvg("text", { x: left, y: 15, "text-anchor": "start" });
      mwTitle.textContent = "Predicted MW (kDa)";
      grid.appendChild(mwTitle);
      const fractionTitle = makeSvg("text", { x: width - right, y: height - 6, "text-anchor": "end" });
      fractionTitle.textContent = "Fraction";
      grid.appendChild(fractionTitle);
      svg.appendChild(grid);
      series.forEach((s, idx) => {
        const points = s.values.map((v, i) => `${x(i)},${y(v)}`).join(" ");
        svg.appendChild(makeSvg("polyline", { points, fill: "none", stroke: s.color, "stroke-width": 2.3, "stroke-linejoin": "round", "stroke-linecap": "round" }));
        if ($("plotMode").value === "points") {
          s.values.forEach((v, i) => svg.appendChild(makeSvg("circle", { cx: x(i), cy: y(v), r: 2.3, fill: s.color })));
        }
        s.values.forEach((v, i) => {
          const axis = axisForColumn(cols[i]);
          const sourceCol = sourceCols[i];
          const stats = pointStatsFor(s.row, sourceCol);
          const hit = makeSvg("circle", { cx: x(i), cy: y(v), r: 7, fill: "#ffffff", opacity: 0, "pointer-events": "all" });
          hit.addEventListener("mousemove", event => showProfileTooltip(event, {
            label: rowLabel(s.row),
            axis,
            index: i,
            normalizedIntensity: s.normalizedValues[i],
            rawIntensity: stats ? numeric(stats.raw_intensity, NaN) : (state.pointStats.size > 0 ? 0 : NaN),
            nIdentifiedPeptides: stats ? numeric(stats.n_identified_peptides, NaN) : (state.pointStats.size > 0 ? 0 : NaN)
          }));
          hit.addEventListener("click", event => {
            hideProfileTooltip();
            selectProfilePoint({
              label: rowLabel(s.row),
              profileId: rowId(s.row),
              profileKeys: rowKeys(s.row),
              profileIndex: profileIndexForColumn(sourceCol),
              profileCol: sourceCol,
              axis
            });
            if (event.stopPropagation) event.stopPropagation();
          });
          hit.addEventListener("mouseleave", hideProfileTooltip);
          svg.appendChild(hit);
        });
      });
      $("profileLegend").innerHTML = profileLegendEntries(rows, series).map(entry => `<span><i style="background:${entry.color}"></i>${escapeHTML(entry.label)}</span>`).join("");
    }
    function drawProfileEvidence() {
      const svg = $("profileEvidenceChart");
      if (!svg) return;
      const point = state.selectedEvidencePoint;
      const baseWidth = 1040, height = 320, left = 70, right = 20, top = 46, bottom = 94;
      svg.setAttribute("viewBox", `0 0 ${baseWidth} ${height}`);
      svg.style.width = "";
      svg.innerHTML = "";
      if (!point) {
        $("profileEvidenceTitle").textContent = "Fraction peptide evidence";
        $("profileEvidenceStatus").textContent = "No profile point selected";
        const label = makeSvg("text", { x: 24, y: 42, class: "empty" });
        label.textContent = "No profile point selected";
        svg.appendChild(label);
        return;
      }
      const pointMw = Number.isFinite(point.axis.mw) ? ` | MW ${formatTooltipNumber(point.axis.mw, 4)} kDa` : "";
      $("profileEvidenceTitle").textContent = "Fraction peptide evidence";
      $("profileEvidenceStatus").textContent = `${point.label} | fraction ${point.axis.fraction || ""}${pointMw}`;
      if (!peptideEvidenceReady(point)) {
        const label = makeSvg("text", { x: 24, y: 42, class: "empty" });
        label.textContent = "Loading peptide evidence";
        svg.appendChild(label);
        return;
      }
      const rows = evidenceRowsForPoint(point);
      if (rows.length < 1) {
        const label = makeSvg("text", { x: 24, y: 42, class: "empty" });
        label.textContent = "No peptide evidence for this profile point";
        svg.appendChild(label);
        return;
      }
      const width = Math.max(baseWidth, left + right + rows.length * 32);
      svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
      svg.style.width = `${width}px`;
      const layers = [
        { key: "raw_intensity", label: "Before loess", color: "#b98224", offset: -5 },
        { key: "normalized_intensity", label: "After loess", color: "#2d6f98", offset: 5 }
      ];
      const values = rows.flatMap(row => layers.map(layer => numeric(row[layer.key], NaN))).filter(v => Number.isFinite(v) && v > 0);
      if (values.length < 1) {
        const label = makeSvg("text", { x: 24, y: 42, class: "empty" });
        label.textContent = "No positive peptide intensity values for this profile point";
        svg.appendChild(label);
        return;
      }
      const logValues = values.map(v => Math.log10(Math.max(v, 1)));
      const observedMin = Math.min(...logValues);
      const observedMax = Math.max(...logValues);
      const observedRange = Math.max(observedMax - observedMin, 0.25);
      const yMin = Math.max(0, observedMin - observedRange * 0.12);
      const yMax = observedMax + observedRange * 0.12;
      const plotWidth = width - left - right;
      const x = i => left + ((i + 0.5) / Math.max(rows.length, 1)) * plotWidth;
      const y = value => top + (1 - ((Math.log10(Math.max(value, 1)) - yMin) / Math.max(yMax - yMin, 0.1))) * (height - top - bottom);
      const grid = makeSvg("g", { class: "axis" });
      for (let i = 0; i <= 4; i++) {
        const yy = top + i * (height - top - bottom) / 4;
        grid.appendChild(makeSvg("line", { x1: left, x2: width - right, y1: yy, y2: yy, stroke: "#d8dce2" }));
        const tick = makeSvg("text", { x: 8, y: yy + 4 });
        tick.textContent = (yMax - (yMax - yMin) * i / 4).toFixed(1);
        grid.appendChild(tick);
      }
      grid.appendChild(makeSvg("line", { x1: left, x2: width - right, y1: height - bottom, y2: height - bottom, stroke: "#d8dce2" }));
      const yTitle = makeSvg("text", { x: 16, y: top + (height - top - bottom) / 2, "text-anchor": "middle", transform: `rotate(-90 16 ${top + (height - top - bottom) / 2})` });
      yTitle.textContent = "log10 intensity";
      grid.appendChild(yTitle);
      const xTitle = makeSvg("text", { x: width - right, y: height - 8, "text-anchor": "end" });
      xTitle.textContent = "Modified peptide";
      grid.appendChild(xTitle);
      svg.appendChild(grid);
      layers.forEach((layer, idx) => {
        const lx = width - right - 220 + idx * 112;
        svg.appendChild(makeSvg("circle", { cx: lx, cy: 18, r: 4, fill: layer.color }));
        const label = makeSvg("text", { x: lx + 8, y: 22, fill: "#666b74", "font-size": 11 });
        label.textContent = layer.label;
        svg.appendChild(label);
      });
      rows.forEach((row, i) => {
        const modified = row.modified_sequence || row.peptide_sequence || row.peptide_id || "";
        const label = makeSvg("text", { x: x(i), y: height - bottom + 12, "text-anchor": "start", fill: "#666b74", "font-size": 7, transform: `rotate(55 ${x(i)} ${height - bottom + 12})` });
        label.textContent = modified;
        svg.appendChild(label);
        layers.forEach(layer => {
          const intensity = numeric(row[layer.key], NaN);
          if (!Number.isFinite(intensity) || intensity <= 0) return;
          const pointEl = makeSvg("circle", { cx: x(i) + layer.offset, cy: y(intensity), r: 3.2, fill: layer.color, opacity: 0.88 });
          pointEl.appendChild(makeSvg("title"));
          pointEl.querySelector("title").textContent = `${modified}\n${layer.label}: ${formatTooltipNumber(intensity, 5)}\nq-value: ${formatTooltipNumber(row.q_value, 4)}`;
          svg.appendChild(pointEl);
        });
      });
    }
    function drawAnnotation(rows) {
      const preferred = ["feature_type", "Viewer_ID", "Accession", "Uniprot_ID", "Gene", "Protein name", "Pred. Protein MW [kDa]"];
      const columns = preferred.filter(h => state.headers.includes(h));
      renderTable("annotation", rows, columns, 16);
    }
    function renderTable(id, rows, columns, maxRows = 200) {
      const table = $(id);
      table.querySelector("thead").innerHTML = "<tr>" + columns.map(c => `<th>${escapeHTML(c)}</th>`).join("") + "</tr>";
      table.querySelector("tbody").innerHTML = rows.slice(0, maxRows).map(row => "<tr>" + columns.map(c => `<td>${escapeHTML(row[c] == null ? "" : row[c])}</td>`).join("") + "</tr>").join("");
    }
    function peptideProteinLabel(protein) {
      const row = state.rows.find(r => rowKeys(r).includes(protein));
      if (row) return rowLabel(row);
      const hit = state.peptideMap.find(p => p.protein_id === protein);
      return [hit && hit.gene_name, protein].filter(Boolean).join(" | ");
    }
    function populatePeptideProteins() {
      const proteins = unique(state.peptideMap.map(p => p.protein_id)).sort();
      $("peptideProtein").innerHTML = proteins.slice(0, 3000).map(p => `<option value="${escapeHTML(p)}">${escapeHTML(peptideProteinLabel(p))}</option>`).join("");
      syncPeptideProteinWithSelection();
      populatePeptideProteoforms();
    }
    function syncPeptideProteinWithSelection() {
      const protein = state.selectedIds[0];
      if (!protein || !$("peptideProtein").options.length) return;
      const option = Array.from($("peptideProtein").options).find(opt => opt.value === protein);
      if (option) $("peptideProtein").value = option.value;
      populatePeptideProteoforms();
    }
    function peptidesForCurrentProtein() {
      const protein = $("peptideProtein").value;
      const proteoform = $("peptideProteoform").value;
      let rows = state.peptideMap.filter(p => p.protein_id === protein);
      if (proteoform) rows = rows.filter(p => p.proteoform_id === proteoform);
      return rows;
    }
    function populatePeptideProteoforms() {
      const protein = $("peptideProtein").value;
      const rows = state.peptideMap.filter(p => p.protein_id === protein);
      const proteoforms = unique(rows.map(p => p.proteoform_id)).sort();
      $("peptideProteoform").innerHTML = `<option value="">All</option>` + proteoforms.map(id => {
        const label = proteoformLabelForId(id, rows.filter(row => row.proteoform_id === id));
        return `<option value="${escapeHTML(id)}">${escapeHTML(label)}</option>`;
      }).join("");
    }
    function logicalTrue(value) {
      return ["true", "1", "yes", "y"].includes(String(value || "").toLowerCase());
    }
    function peptideAnnotationText(value) {
      const text = String(value || "").trim();
      if (!text) return "";
      if (["n", "no", "false", "0", "none", "na", "nan", "null"].includes(text.toLowerCase())) return "";
      return text;
    }
    function peptideIsSemiSpecific(row) {
      const side = String(row.semi_specific_side || "").toLowerCase();
      return logicalTrue(row.is_semi_specific) || String(row.cleavage_specificity_class || "").toLowerCase().includes("semi") || (side && !["none", "unknown", "false", "0"].includes(side));
    }
    function peptideIsFormylated(row) {
      return peptidePtmClass(row) === "formyl";
    }
    function peptideHasIdentifiedPtm(row) {
      return peptidePtmClass(row) !== "";
    }
    function peptideHasPotentialMod(row) {
      return logicalTrue(row.contains_uniprot_modification_site) || String(row.contained_uniprot_modification_sites || "").includes("MOD_RES");
    }
    function peptideCategory(row) {
      if (peptideIsFormylated(row)) return "formylation";
      if (peptideHasIdentifiedPtm(row)) return "identified_ptm";
      if (peptideIsSemiSpecific(row)) return "semi_specific";

      return "peptide";
    }
    function peptideCategoryLabel(row) {
      return {
        formylation: "Formylation",
        identified_ptm: "Identified PTM",
        semi_specific: "Semi-specific cleavage",
        potential_mod: "Potential UniProt MOD_RES",
        peptide: "Peptide"
      }[peptideCategory(row)];
    }
    function peptideSpecificity(row) {
      if (peptideIsSemiSpecific(row)) {
        const side = String(row.semi_specific_side || "").trim();
        return side && !["none", "unknown", "false", "0"].includes(side.toLowerCase()) ? `semi-specific ${side}` : "semi-specific";
      }
      const label = peptideAnnotationText(row.cleavage_specificity_class);
      return label || "specific";
    }
    function peptideColor(row, proteoformColors) {
      if ($("peptideColor").value === "proteoform") return proteoformColors.get(row.proteoform_id || "unassigned") || "#2d6f98";
      return "#2d6f98";
    }
    function ptmClassFromText(value) {
      const text = String(value || "").toLowerCase();
      if (text.includes("formyl") || text.includes("n[29]") || text.includes("[29]")) return "formyl";
      if (text.includes("phospho") || text.includes("phosphoryl") || text.includes("unimod:21")) return "phospho";
      if (text.includes("carbamidomethyl") || text.includes("unimod:4")) return "";
      if (text && !["false", "none", "na", "nan", "null"].includes(text) && !text.includes("carbamidomethyl")) return "other";
      return "";
    }
    function peptidePtmClass(row, modifiedSites = null) {
      const sites = modifiedSites || parseModifiedResiduePositions(row);
      const exported = peptideAnnotationText(row.identified_ptm_class).toLowerCase();
      if (["formyl", "phospho", "other"].includes(exported)) return exported;
      const annotationText = [row.n_terminal_feature, row.modification_class, row.terminer_formylation_context, row.identified_ptm_summary].join(" ");
      const sequenceText = String(row.modified_sequence || "");
      if (/formyl/i.test(annotationText) || /^n\[29\]/i.test(sequenceText)) return "formyl";
      if (/phospho|phosphoryl/i.test(annotationText) || sites.some(site => site.className === "phospho")) return "phospho";
      return "";
    }
    function ptmColor(className) {
      return { formyl: "#7cc7e8", phospho: "#f0cc45", other: "#9aa3ad" }[className] || "#9aa3ad";
    }
    function ptmLabel(className) {
      return { formyl: "Formyl", phospho: "Phospho", other: "PTM" }[className] || "PTM";
    }
    function modResField(body, field) {
      const pattern = new RegExp(`\\/${field}=("+)([\\s\\S]*?)\\1(?=\\s*;?\\s*\\/[A-Za-z_]+=|\\s*$)`);
      const match = String(body || "").match(pattern);
      return match ? match[2].replace(/""/g, "\"").trim() : "";
    }
    function parseUniprotModRes(text) {
      const out = [];
      const value = String(text || "");
      const pattern = /MOD_RES\s+<?(\d+)(?:\.\.>?(\d+))?;([^]*?)(?=\s*MOD_RES\s+<?\d+|$)/g;
      let match;
      while ((match = pattern.exec(value)) !== null) {
        const start = Number(match[1]);
        const end = Number(match[2] || match[1]);
        const body = match[3] || "";
        const note = modResField(body, "note") || "MOD_RES";
        const evidence = modResField(body, "evidence");
        const className = ptmClassFromText([note, evidence].join(" ")) || "other";
        out.push({ start, end, note, evidence, className, label: `${note}@${start === end ? start : `${start}-${end}`}` });
      }
      return out.filter(site => Number.isFinite(site.start) && Number.isFinite(site.end));
    }
    function buildReferenceModSites(rows) {
      state.referenceModSites = new Map();
      rows.forEach(row => {
        const protein = String(row.protein_id || row.uniprot_accession || "").trim();
        const value = row.reference_uniprot_modification_sites || row.feature_description || "";
        if (!protein || !String(value).includes("MOD_RES")) return;
        if (!state.referenceModSites.has(protein)) state.referenceModSites.set(protein, []);
        state.referenceModSites.get(protein).push(String(value));
      });
    }
    function referenceModResText(rows) {
      const protein = $("peptideProtein").value;
      const external = state.referenceModSites.get(protein) || [];
      const values = rows.flatMap(row => [row.reference_uniprot_modification_sites, row.contained_uniprot_modification_sites]).concat(external);
      return unique(values.filter(value => String(value || "").includes("MOD_RES"))).join("; ");
    }
    function parseModifiedResiduePositions(row) {
      const modified = String(row.modified_sequence || "");
      const start = numeric(row.start, NaN);
      if (!Number.isFinite(start)) return [];
      const out = [];
      let residueIndex = 0;
      for (let i = 0; i < modified.length; i++) {
        const ch = modified[i];
        if (!/[A-Z]/.test(ch)) continue;
        residueIndex += 1;
        let cursor = i + 1;
        while (cursor < modified.length && ["[", "("].includes(modified[cursor])) {
          const opener = modified[cursor];
          const closer = opener === "[" ? "]" : ")";
          const end = modified.indexOf(closer, cursor + 1);
          if (end < 0) break;
          const annotation = modified.slice(cursor + 1, end);
          const className = ptmClassFromText(annotation);
          if (className) {
            out.push({
              position: start + residueIndex - 1,
              peptidePosition: residueIndex,
              residue: ch,
              label: annotation,
              className
            });
          }
          cursor = end + 1;
          i = end;
        }
      }
      return out.filter(site => Number.isFinite(site.position));
    }
    function peptidePtmSites(row) {
      const modifiedSites = parseModifiedResiduePositions(row);
      const className = peptidePtmClass(row, modifiedSites);
      if (!className) return [];
      const summary = [row.identified_ptm_summary, row.modification_class, row.n_terminal_feature].join(" ");
      const start = numeric(row.start, NaN);
      const sitesByPosition = new Map();
      const addSite = (position, residue = "") => {
        if (!Number.isFinite(position)) return;
        const residueLabel = residue ? ` ${residue}${position}` : "";
        sitesByPosition.set(position, {
          position,
          className,
          label: `${ptmLabel(className)}${residueLabel}`
        });
      };
      const localPattern = /\b([A-Z])(\d+)\b/g;
      let match;
      while ((match = localPattern.exec(summary)) !== null) {
        const peptidePosition = Number(match[2]);
        if (Number.isFinite(start) && peptidePosition > 0) {
          addSite(start + peptidePosition - 1, match[1]);
        }
      }
      const atPattern = /(?:@|position\s+|pos\s+)(\d+)/gi;
      while ((match = atPattern.exec(summary)) !== null) addSite(Number(match[1]));
      modifiedSites
        .filter(site => site.className === className)
        .forEach(site => addSite(site.position, site.residue || ""));
      return Array.from(sitesByPosition.values());
    }
    function peptidePtmHoverHTML(row, site) {
      return [
        `<strong>${escapeHTML(site.label)}</strong>`,
        `<span>Protein: ${escapeHTML(row.protein_id || "")}</span>`,
        `<span>Gene: ${escapeHTML(row.gene_name || "n/a")}</span>`,
        `<span>Peptide: ${escapeHTML(row.peptide_sequence || "")}</span>`,
        `<span>Modified: ${escapeHTML(row.modified_sequence || "")}</span>`,
        `<span>PTM: ${escapeHTML(peptideAnnotationText(row.identified_ptm_summary) || peptideAnnotationText(row.modification_class) || site.label)}</span>`
      ].join("");
    }
    function referencePtmHoverHTML(site) {
      return [
        `<strong>${escapeHTML(site.note || "MOD_RES")} @ ${escapeHTML(site.start === site.end ? site.start : `${site.start}-${site.end}`)}</strong>`,
        `<span>Protein: ${escapeHTML($("peptideProtein").value || "")}</span>`,
        `<span>Reference protein MOD_RES</span>`,
        site.evidence ? `<span>Evidence: ${escapeHTML(site.evidence)}</span>` : "",
        `<span>Class: ${escapeHTML(ptmLabel(site.className))}</span>`
      ].filter(Boolean).join("");
    }    function peptideHoverHTML(row) {
      const details = [
        `<strong>${escapeHTML(row.modified_sequence || row.peptide_id || "")}</strong>`,
        `<span>Protein: ${escapeHTML(row.protein_id || "")}</span>`,
        `<span>Gene: ${escapeHTML(row.gene_name || "n/a")}</span>`,
        `<span>Peptide: ${escapeHTML(row.peptide_sequence || "")}</span>`,
        `<span>Modified: ${escapeHTML(row.modified_sequence || "")}</span>`,
        `<span>Position: ${escapeHTML(row.start || "")}-${escapeHTML(row.end || "")}</span>`,
        `<span>Type: ${escapeHTML(peptideCategoryLabel(row))}</span>`
      ];
      if (peptideIsSemiSpecific(row)) details.push(`<span>Semi-specific cleavage: ${escapeHTML(row.semi_specific_side || row.cleavage_specificity_class || "yes")}</span>`);
      const processing = peptideAnnotationText(row.terminer_feature_type);
      const ptm = peptidePtmSites(row).length > 0 ? (peptideAnnotationText(row.identified_ptm_summary) || peptideAnnotationText(row.modification_class) || peptideAnnotationText(row.n_terminal_feature)) : "";
      if (processing) details.push(`<span>Processing: ${escapeHTML(processing)}</span>`);
      if (ptm) details.push(`<span>PTM: ${escapeHTML(ptm)}</span>`);

      return details.join("");
    }
    function showPeptideTooltipHTML(event, html) {
      const tooltip = $("peptideTooltip");
      const wrap = tooltip.parentElement;
      const rect = wrap && wrap.getBoundingClientRect ? wrap.getBoundingClientRect() : { left: 0, top: 0, width: 1040, height: 500 };
      const left = (wrap ? wrap.scrollLeft : 0) + Math.min(Math.max(8, (event.clientX || rect.left) - rect.left + 12), Math.max(8, rect.width - 340));
      const top = (wrap ? wrap.scrollTop : 0) + Math.min(Math.max(8, (event.clientY || rect.top) - rect.top + 12), Math.max(8, rect.height - 190));
      tooltip.style.left = `${left}px`;
      tooltip.style.top = `${top}px`;
      tooltip.innerHTML = html;
      tooltip.style.display = "block";
    }
    function showPeptideTooltip(event, row) {
      showPeptideTooltipHTML(event, peptideHoverHTML(row));
    }
    function hidePeptideTooltip() {
      $("peptideTooltip").style.display = "none";
    }
    function renderPeptideDetail(row) {
      const table = $("peptideTable");
      const columns = [
        "protein_id", "gene_name", "protein_name", "proteoform", "peptide_sequence", "modified_sequence",
        "identified_ptm_summary", "ptm_class", "peptide_specificity"
      ];
      if (!row) {
        $("peptideDetailStatus").textContent = "Click a visualized peptide";
        table.style.display = "none";
        renderTable("peptideTable", [], columns, 0);
        return;
      }
      const detailRow = {
        protein_id: row.protein_id || "",
        gene_name: row.gene_name || "",
        protein_name: row.protein_name || row["Protein name"] || "",
        proteoform: row.proteoform_label || row.proteoform_id || "",
        peptide_sequence: row.peptide_sequence || "",
        modified_sequence: row.modified_sequence || "",
        identified_ptm_summary: peptideAnnotationText(row.identified_ptm_summary),
        ptm_class: peptideAnnotationText(row.identified_ptm_class),
        peptide_specificity: peptideSpecificity(row)
      };
      table.style.display = "";
      $("peptideDetailStatus").textContent = `${detailRow.protein_id} ${detailRow.gene_name ? `| ${detailRow.gene_name}` : ""} | ${row.start || ""}-${row.end || ""}`;
      renderTable("peptideTable", [detailRow], columns, 1);
    }
    function peptideMapRowKey(row) {
      if (!row) return "";
      return [row.protein_id, row.proteoform_id, row.peptide_id, row.modified_sequence, row.start, row.end].map(value => String(value || "")).join("||");
    }
    function selectPeptideMapRow(row) {
      state.selectedPeptideMapRow = row;
      state.selectedPeptideMapKey = peptideMapRowKey(row);
      renderPeptideDetail(row);
    }
    function clearPeptideMapSelection() {
      state.selectedPeptideMapRow = null;
      state.selectedPeptideMapKey = "";
      renderPeptideDetail(null);
    }
    function assignPeptideLanes(rows) {
      const lanes = [];
      return rows.map(row => {
        const start = numeric(row.start, 0);
        const end = numeric(row.end, start);
        let lane = lanes.findIndex(lastEnd => start > lastEnd + 2);
        if (lane < 0) {
          lane = lanes.length;
          lanes.push(end);
        } else {
          lanes[lane] = end;
        }
        return Object.assign({}, row, { lane });
      });
    }
    function proteoformDisplayId(row) {
      const value = String(row.proteoform_id || "").trim();
      return value && !["NA", "null", "undefined"].includes(value) ? value : "unassigned";
    }
    function proteoformLabelForId(id, rows = []) {
      const preferred = rows.map(row => String(row.proteoform_label || "").trim()).find(Boolean);
      if (preferred && !["NA", "null", "undefined"].includes(preferred)) return preferred;
      const value = String(id || "").trim();
      if (!value || value === "unassigned") return "Unassigned";
      const gene = rows.map(row => String(row.gene_name || "").trim()).find(Boolean);
      const suffix = value.match(/_([0-9]+)$/);
      if (gene && suffix) return `${gene}_${suffix[1]}`;
      return value;
    }
    function buildProteoformGroups(rows, maxRows = 900) {
      const limited = rows.slice(0, maxRows);
      const ids = unique(limited.map(proteoformDisplayId)).sort();
      return ids.map((id, index) => {
        const groupRows = limited.filter(row => proteoformDisplayId(row) === id);
        const mappedRows = assignPeptideLanes(groupRows);
        const maxLane = Math.max(...mappedRows.map(row => row.lane), 0);
        return { id, label: proteoformLabelForId(id, groupRows), index, rows: mappedRows, maxLane };
      }).filter(group => group.rows.length > 0);
    }
    function drawPeptideMap() {
      const svg = $("peptideChart");
      const viz = $("peptideViz");
      const rows = peptidesForCurrentProtein();
      const baseWidth = 1040, pixelsPerResidue = 1.45, left = 104, right = 26, peptideTop = 82, bottom = 88;
      svg.innerHTML = "";
      svg.style.height = "";
      svg.style.width = "";
      hidePeptideTooltip();
      if (rows.length < 1) {
        const width = Math.max(720, Math.round(viz.clientWidth - 24) || baseWidth), height = 500;
        svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
        svg.style.width = `${width}px`;
        const label = makeSvg("text", { x: 24, y: 40, class: "empty" });
        label.textContent = "No peptide map rows";
        svg.appendChild(label);
        renderPeptideDetail(null);
        return;
      }

      const orderedRows = rows
        .filter(p => Number.isFinite(numeric(p.start, NaN)) && Number.isFinite(numeric(p.end, NaN)))
        .sort((a, b) => numeric(a.start, 0) - numeric(b.start, 0) || numeric(a.end, 0) - numeric(b.end, 0) || String(a.modified_sequence || "").localeCompare(String(b.modified_sequence || "")));
      const groups = buildProteoformGroups(orderedRows);
      const proteinLength = Math.max(
        ...rows.map(p => numeric(p.protein_length, NaN)).filter(Number.isFinite),
        ...rows.map(p => numeric(p.end, NaN)).filter(Number.isFinite),
        1
      );
      const viewportWidth = Math.max(720, Math.round(viz.clientWidth - 24) || baseWidth);
      const scaleMode = $("peptideScale").value;
      const readableWidth = Math.max(viewportWidth, left + right + proteinLength * pixelsPerResidue);
      const width = scaleMode === "fit" ? viewportWidth : readableWidth;
      const laneHeight = 17;
      const groupHeader = 20;
      const groupGap = groups.length > 1 ? 32 : 20;
      let cursorY = peptideTop;
      groups.forEach(group => {
        group.y = cursorY;
        group.height = groupHeader + (group.maxLane + 1) * laneHeight + 10;
        cursorY += group.height + groupGap;
      });
      const referenceY = cursorY + 22;
      const height = Math.max(500, referenceY + bottom);
      svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
      svg.style.width = `${width}px`;
      svg.style.height = `${Math.min(960, height)}px`;
      $("peptideNavigation").textContent = scaleMode === "fit"
        ? `${Math.round(proteinLength).toLocaleString()} aa fitted into the viewing window. Choose Readable (scroll) to inspect peptides and sites at a consistent scale.`
        : `${Math.round(proteinLength).toLocaleString()} aa at ${pixelsPerResidue.toFixed(2)} px/residue. Scroll horizontally to move along the sequence; hover peptides and lollipops for details.`;
      const x = pos => left + ((numeric(pos, 0) - 1) / Math.max(proteinLength - 1, 1)) * (width - left - right);

      const axis = makeSvg("g", { class: "axis" });
      const tickCount = 8;
      for (let i = 0; i <= tickCount; i++) {
        const pos = Math.max(1, Math.round(1 + (proteinLength - 1) * i / tickCount));
        axis.appendChild(makeSvg("line", { x1: x(pos), x2: x(pos), y1: peptideTop - 22, y2: referenceY + 20, stroke: i === 0 || i === tickCount ? "#d8dce2" : "#eef1f3" }));
        const label = makeSvg("text", { x: x(pos), y: height - 18, "text-anchor": "middle" });
        label.textContent = pos;
        axis.appendChild(label);
      }
      svg.appendChild(axis);

      const colorByProteoform = new Map(groups.map((group, i) => [group.id, colors[i % colors.length]]));
      const legend = [
        { kind: "line", label: "semi-specific end", color: "#111827" },
        { kind: "dot", label: "formyl", color: ptmColor("formyl") },
        { kind: "dot", label: "phospho", color: ptmColor("phospho") },
        { kind: "dot", label: "Reference MOD_RES", color: ptmColor("other") }
      ];
      legend.forEach((entry, i) => {
        const lx = left + i * 135;
        if (entry.kind === "line") {
          svg.appendChild(makeSvg("line", { x1: lx, x2: lx + 13, y1: 31, y2: 18, stroke: entry.color, "stroke-width": 1.7 }));
        } else {
          svg.appendChild(makeSvg("line", { x1: lx + 6, x2: lx + 6, y1: 18, y2: 33, stroke: "#4b5563", "stroke-width": 1.1 }));
          svg.appendChild(makeSvg("circle", { cx: lx + 6, cy: 17, r: 4.2, fill: entry.color, stroke: "#4b5563", "stroke-width": 0.8 }));
        }
        const label = makeSvg("text", { x: lx + 19, y: 26, fill: "#666b74", "font-size": 10 });
        label.textContent = entry.label;
        svg.appendChild(label);
      });

      groups.forEach(group => {
        const bandFill = group.index % 2 === 0 ? "#ffffff" : "#f8fafb";
        svg.appendChild(makeSvg("rect", { x: 6, y: group.y - 4, width: width - 12, height: group.height + 8, fill: bandFill, stroke: "#eef1f3", "stroke-width": 0.8, rx: 4 }));
        const groupLabel = makeSvg("text", { x: 10, y: group.y + 10, fill: "#22252a", "font-size": 11, "font-weight": 700 });
        groupLabel.textContent = group.label;
        svg.appendChild(groupLabel);
        svg.appendChild(makeSvg("line", { x1: left, x2: width - right, y1: group.y + 16, y2: group.y + 16, stroke: colorByProteoform.get(group.id) || "#2d6f98", "stroke-width": 1.2, opacity: 0.45 }));
        group.rows.forEach(p => {
          const y = group.y + groupHeader + p.lane * laneHeight;
          const start = numeric(p.start, 0);
          const end = Math.max(numeric(p.end, start + 1), start + 1);
          const fill = peptideColor(p, colorByProteoform);
          const selected = state.selectedPeptideMapKey && peptideMapRowKey(p) === state.selectedPeptideMapKey;
          const rect = makeSvg("rect", { x: x(start), y, width: Math.max(2, x(end) - x(start)), height: 9, rx: 3, fill, opacity: 0.82, stroke: selected ? "#22252a" : "#ffffff", "stroke-width": selected ? 1.5 : 0.7 });
          rect.addEventListener("mousemove", event => showPeptideTooltip(event, p));
          rect.addEventListener("mouseleave", hidePeptideTooltip);
          rect.addEventListener("click", event => {
            selectPeptideMapRow(p);
            drawPeptideMap();
            if (event.stopPropagation) event.stopPropagation();
          });
          svg.appendChild(rect);

          if (peptideIsSemiSpecific(p)) {
            const side = String(p.semi_specific_side || "").toLowerCase();
            const sx = side.includes("c") ? x(end) : x(start);
            const slash = makeSvg("line", { x1: sx - 4, x2: sx + 4, y1: y + 11, y2: y - 2, stroke: "#111827", "stroke-width": 1.6 });
            slash.addEventListener("mousemove", event => showPeptideTooltip(event, p));
            slash.addEventListener("mouseleave", hidePeptideTooltip);
            svg.appendChild(slash);
          }

          const ptmSites = peptidePtmSites(p);
          ptmSites.forEach(site => {
            const cx = x(site.position);
            const color = ptmColor(site.className);
            const marker = makeSvg("g", { "pointer-events": "all" });
            marker.appendChild(makeSvg("line", { x1: cx, x2: cx, y1: y - 5, y2: y + 11, stroke: "#111827", "stroke-width": 1.15, opacity: 0.88 }));
            marker.appendChild(makeSvg("circle", { cx, cy: y - 7, r: 4.1, fill: color, stroke: "#111827", "stroke-width": 0.8 }));
            marker.addEventListener("mousemove", event => showPeptideTooltipHTML(event, peptidePtmHoverHTML(p, site)));
            marker.addEventListener("mouseleave", hidePeptideTooltip);
            svg.appendChild(marker);
          });
        });
      });

      const referenceLabel = makeSvg("text", { x: 10, y: referenceY + 4, fill: "#22252a", "font-size": 11, "font-weight": 700 });
      referenceLabel.textContent = "Reference protein";
      svg.appendChild(referenceLabel);
      svg.appendChild(makeSvg("line", { x1: left, x2: width - right, y1: referenceY, y2: referenceY, stroke: "#22252a", "stroke-width": 5.2, "stroke-linecap": "round", opacity: 0.88 }));
      const refLengthLabel = makeSvg("text", { x: left, y: referenceY + 28, fill: "#666b74", "font-size": 11 });
      refLengthLabel.textContent = `${Math.round(proteinLength).toLocaleString()} aa`;
      svg.appendChild(refLengthLabel);

      const modSiteMap = new Map();
      parseUniprotModRes(referenceModResText(rows)).forEach(site => {
        const key = `${site.start}|${site.end}|${site.note}|${site.evidence}`;
        if (!modSiteMap.has(key)) modSiteMap.set(key, site);
      });
      const referenceSites = Array.from(modSiteMap.values()).sort((a, b) => ((a.start + a.end) / 2) - ((b.start + b.end) / 2));
      const layerEndX = [];
      referenceSites.forEach(site => {
        const cx = x((site.start + site.end) / 2);
        let layer = layerEndX.findIndex(lastX => cx - lastX > 11);
        if (layer < 0) {
          layer = layerEndX.length;
          layerEndX.push(cx);
        } else {
          layerEndX[layer] = cx;
        }
        const dotY = referenceY - 15 - layer * 9;
        const color = ptmColor(site.className);
        const marker = makeSvg("g", { "pointer-events": "all" });
        marker.appendChild(makeSvg("line", { x1: cx, x2: cx, y1: referenceY - 6, y2: dotY + 3, stroke: "#4b5563", "stroke-width": 1.25, "stroke-linecap": "round" }));
        marker.appendChild(makeSvg("circle", { cx, cy: dotY, r: 3.7, fill: color, stroke: "#4b5563", "stroke-width": 0.9 }));
        marker.addEventListener("mousemove", event => showPeptideTooltipHTML(event, referencePtmHoverHTML(site)));
        marker.addEventListener("mouseleave", hidePeptideTooltip);
        svg.appendChild(marker);
      });

      const selectedRow = state.selectedPeptideMapKey ? rows.find(row => peptideMapRowKey(row) === state.selectedPeptideMapKey) : null;
      if (selectedRow) {
        state.selectedPeptideMapRow = selectedRow;
        renderPeptideDetail(selectedRow);
      } else {
        clearPeptideMapSelection();
      }
    }
    function buildNodeLookup() {
      state.nodeLookup = new Map();
      state.networkNodes.forEach(n => state.nodeLookup.set(n.node_id, n));
    }
    function edgeScore(edge) { return numeric(edge.score, 0); }
    function boundedNetworkScore(edge) { return Math.max(0, Math.min(1, edgeScore(edge))); }
    function networkFeatureTypeFromClass(value) {
      const text = String(value || "").toLowerCase();
      if (text.includes("shared")) return "shared";
      if (text.includes("proteoform")) return "proteoform";
      return "protein";
    }
    function networkEdgeClassLabel(value) {
      const text = String(value || "").toLowerCase();
      if (text.includes("shared")) return "shared proteoform feature";
      if (text.includes("mixed")) return "mixed proteoform/protein feature";
      if (text.includes("proteoform")) return "proteoform-specific feature";
      return "protein feature";
    }
    function networkFeatureTypeLabel(value) {
      return {
        protein: "protein feature",
        proteoform: "proteoform-specific feature",
        shared: "shared proteoform feature"
      }[value] || "protein feature";
    }
    function networkTypeColor(value) {
      return {
        protein: "#2d6f98",
        proteoform: "#2f7d5c",
        shared: "#b98224"
      }[value] || "#2d6f98";
    }
    function networkEndpointType(edge, nodeId) {
      const cls = String(edge.edge_resolution_class || edge.edge_feature_type || "").toLowerCase();
      const id = String(nodeId || "");
      if (cls.includes("shared")) return "shared";
      if (cls.includes("mixed")) return /_[0-9]+$/.test(id) ? "proteoform" : "protein";
      if (cls.includes("proteoform")) return "proteoform";
      return "protein";
    }
    function networkNodeTypeFromValues(values) {
      const priority = { shared: 3, proteoform: 2, protein: 1 };
      return values.reduce((best, value) => (priority[value] || 0) > (priority[best] || 0) ? value : best, "protein");
    }
    function edgeSearchText(edge) {
      return [
        edge.source, edge.target, edge.source_protein, edge.target_protein, edge.source_gene, edge.target_gene,
        edge.edge_resolution_class, edge.edge_feature_type, networkEdgeClassLabel(edge.edge_resolution_class || edge.edge_feature_type)
      ].join(" ").toLowerCase();
    }
    function networkEdgesForView() {
      const minScore = numeric($("minScore").value, 0);
      const query = $("networkSearch").value.trim().toLowerCase();
      let edges = state.networkEdges.filter(e => edgeScore(e) >= minScore);
      if (query) edges = edges.filter(e => edgeSearchText(e).includes(query));
      edges.sort((a, b) => edgeScore(b) - edgeScore(a));
      return edges.slice(0, Math.max(5, numeric($("networkMaxEdges").value, 80)));
    }
    function nodesForEdges(edges) {
      const degree = new Map();
      const types = new Map();
      edges.forEach(e => {
        [e.source, e.target].forEach(id => degree.set(id, (degree.get(id) || 0) + 1));
        const sourceType = networkEndpointType(e, e.source);
        const targetType = networkEndpointType(e, e.target);
        if (!types.has(e.source)) types.set(e.source, []);
        if (!types.has(e.target)) types.set(e.target, []);
        types.get(e.source).push(sourceType);
        types.get(e.target).push(targetType);
      });
      return Array.from(degree.keys()).map(id => {
        const ref = state.nodeLookup.get(id) || {};
        const type = networkNodeTypeFromValues(types.get(id) || [ref.node_feature_type || "protein"]);
        const protein = ref.protein_id || id.replace(/_[0-9]+$/, "");
        const gene = ref.gene_name || "";
        return {
          id,
          protein_id: protein,
          gene_name: gene,
          label: gene || protein || id,
          degree: degree.get(id),
          node_feature_type: type,
          n_called_features: numeric(ref.n_called_features, 0),
          n_protein_features: numeric(ref.n_protein_features, 0),
          n_proteoform_features: numeric(ref.n_proteoform_features, 0),
          x: 0,
          y: 0,
          vx: 0,
          vy: 0
        };
      });
    }
    function networkHash(value) {
      let h = 2166136261;
      String(value || "").split("").forEach(ch => {
        h ^= ch.charCodeAt(0);
        h = Math.imul(h, 16777619);
      });
      return h >>> 0;
    }
    function savedNetworkPosition(id) {
      const pos = state.networkNodePositions.get(id);
      return pos && Number.isFinite(pos.x) && Number.isFinite(pos.y) ? pos : null;
    }
    function saveNetworkPosition(node) {
      state.networkNodePositions.set(node.id, { x: node.x, y: node.y });
    }
    function layoutNetwork(nodes, edges, width, height) {
      const marginX = 82, marginY = 56;
      const cx = width / 2, cy = height / 2;
      const extentX = Math.max(180, width - marginX * 2);
      const extentY = Math.max(180, height - marginY * 2);
      nodes.forEach((n, i) => {
        const saved = savedNetworkPosition(n.id);
        if (saved) {
          n.x = Math.max(marginX, Math.min(width - marginX, saved.x));
          n.y = Math.max(marginY, Math.min(height - marginY, saved.y));
        } else {
          const h = networkHash(`${n.id}|${i}`);
          const angle = ((h % 4096) / 4096) * Math.PI * 2;
          const ring = 0.24 + (((h >>> 12) % 1000) / 1000) * 0.54;
          n.x = cx + Math.cos(angle) * extentX * ring;
          n.y = cy + Math.sin(angle) * extentY * ring;
        }
        n.vx = 0;
        n.vy = 0;
      });
      const byId = new Map(nodes.map(n => [n.id, n]));
      const iterations = Math.min(420, 160 + nodes.length * 5);
      for (let iter = 0; iter < iterations; iter++) {
        const alpha = 1 - iter / iterations;
        edges.forEach(e => {
          const a = byId.get(e.source), b = byId.get(e.target);
          if (!a || !b) return;
          let dx = b.x - a.x, dy = b.y - a.y;
          let dist = Math.hypot(dx, dy) || 0.01;
          const desired = 104 + (1 - boundedNetworkScore(e)) * 145;
          const force = (dist - desired) * (0.013 + boundedNetworkScore(e) * 0.018) * alpha;
          const fx = (dx / dist) * force;
          const fy = (dy / dist) * force;
          a.vx += fx;
          a.vy += fy;
          b.vx -= fx;
          b.vy -= fy;
        });
        for (let i = 0; i < nodes.length; i++) {
          for (let j = i + 1; j < nodes.length; j++) {
            const a = nodes[i], b = nodes[j];
            let dx = a.x - b.x, dy = a.y - b.y;
            let dist2 = dx * dx + dy * dy;
            if (dist2 < 0.01) {
              const angle = ((i + 1) * 2.399963) % (Math.PI * 2);
              dx = Math.cos(angle) * 0.1;
              dy = Math.sin(angle) * 0.1;
              dist2 = dx * dx + dy * dy;
            }
            const dist = Math.sqrt(dist2);
            const minDist = 30 + Math.sqrt(a.degree + b.degree) * 4.8;
            const charge = Math.min(9.5, (minDist * minDist) / dist2) * 0.55 * alpha;
            const fx = (dx / dist) * charge;
            const fy = (dy / dist) * charge;
            a.vx += fx;
            a.vy += fy;
            b.vx -= fx;
            b.vy -= fy;
          }
        }
        nodes.forEach(n => {
          n.vx += (cx - n.x) * 0.0012 * alpha;
          n.vy += (cy - n.y) * 0.0012 * alpha;
          n.vx *= 0.78;
          n.vy *= 0.78;
          n.x += n.vx;
          n.y += n.vy;
          if (n.x < marginX) { n.x = marginX; n.vx *= -0.25; }
          if (n.x > width - marginX) { n.x = width - marginX; n.vx *= -0.25; }
          if (n.y < marginY) { n.y = marginY; n.vy *= -0.25; }
          if (n.y > height - marginY) { n.y = height - marginY; n.vy *= -0.25; }
        });
      }
      return byId;
    }
    function showNetworkTooltipHTML(event, html) {
      const tooltip = $("networkTooltip");
      const wrap = tooltip.parentElement;
      const rect = wrap && wrap.getBoundingClientRect ? wrap.getBoundingClientRect() : { left: 0, top: 0, width: 1040, height: 600 };
      const left = Math.min(Math.max(8, (event.clientX || rect.left) - rect.left + 12), Math.max(8, rect.width - 360));
      const top = Math.min(Math.max(8, (event.clientY || rect.top) - rect.top + 12), Math.max(8, rect.height - 210));
      tooltip.style.left = `${left}px`;
      tooltip.style.top = `${top}px`;
      tooltip.innerHTML = html;
      tooltip.style.display = "block";
    }
    function hideNetworkTooltip() {
      const tooltip = $("networkTooltip");
      if (tooltip) tooltip.style.display = "none";
    }
    function networkNodeHoverHTML(node) {
      return [
        `<strong>${escapeHTML(node.label || node.id)}</strong>`,
        `<span>Protein ID: ${escapeHTML(node.protein_id || node.id)}</span>`,
        node.gene_name ? `<span>Gene ID: ${escapeHTML(node.gene_name)}</span>` : "",
        `<span>Node feature type: ${escapeHTML(networkFeatureTypeLabel(node.node_feature_type))}</span>`,
        `<span>Called features: ${Math.round(node.n_called_features).toLocaleString()}</span>`,
        `<span>Protein features: ${Math.round(node.n_protein_features).toLocaleString()} | Proteoform features: ${Math.round(node.n_proteoform_features).toLocaleString()}</span>`,
        `<span>Visible degree: ${node.degree.toLocaleString()}</span>`
      ].filter(Boolean).join("");
    }
    function networkEdgeHoverHTML(edge) {
      const score = formatTooltipNumber(edgeScore(edge), 4);
      const qvalue = Number.isFinite(numeric(edge.qvalue, NaN)) ? formatTooltipNumber(edge.qvalue, 4) : "n/a";
      const apex = Number.isFinite(numeric(edge.apex, NaN)) ? edge.apex : "n/a";
      const apexMw = Number.isFinite(numeric(edge.apex_mw, NaN)) ? `${formatTooltipNumber(edge.apex_mw, 4)} kDa` : "n/a";
      return [
        `<strong>${escapeHTML(edge.source_gene || edge.source)} - ${escapeHTML(edge.target_gene || edge.target)}</strong>`,
        `<span>${escapeHTML(edge.source_protein || edge.source)} -> ${escapeHTML(edge.target_protein || edge.target)}</span>`,
        `<span>Interaction feature: ${escapeHTML(networkEdgeClassLabel(edge.edge_resolution_class || edge.edge_feature_type))}</span>`,
        `<span>Connectivity score: ${escapeHTML(score)} | q-value: ${escapeHTML(qvalue)}</span>`,
        `<span>Apex: ${escapeHTML(apex)} | MW: ${escapeHTML(apexMw)}</span>`
      ].filter(Boolean).join("");
    }
    function selectNodeProfile(nodeId, mode = "add") {
      const ref = state.nodeLookup.get(nodeId) || {};
      const keys = unique([nodeId, ref.protein_id, ref.gene_name]).filter(Boolean);
      const hit = state.proteinIndex.find(item => keys.includes(item.protein_id) || keys.includes(item.gene_id));
      if (!hit) return "";
      if (mode === "toggle") {
        state.selectedIds = state.selectedIds.includes(hit.protein_id) ? state.selectedIds.filter(v => v !== hit.protein_id) : state.selectedIds.concat(hit.protein_id);
      } else if (mode === "single") {
        state.selectedIds = [hit.protein_id];
      } else if (!state.selectedIds.includes(hit.protein_id)) {
        state.selectedIds = state.selectedIds.concat(hit.protein_id);
      }
      state.selectedEvidencePoint = null;
      refreshOptions();
      syncPeptideProteinWithSelection();
      if (state.activeTab === "profiles") {
        drawProfile();
        drawProfileEvidence();
      } else if (state.activeTab === "peptides") {
        drawPeptideMap();
      }
      return hit.protein_id;
    }
    function drawNetwork() {
      $("minScoreLabel").textContent = Number($("minScore").value).toFixed(2);
      const svg = $("networkChart");
      hideNetworkTooltip();
      const edges = networkEdgesForView();
      const width = 1200, height = 820;
      const marginX = 96, marginY = 78;
      svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
      svg.innerHTML = "";
      if (edges.length < 1) {
        const label = makeSvg("text", { x: 24, y: 40, class: "empty" });
        label.textContent = "No network edges";
        svg.appendChild(label);
        $("networkLegend").innerHTML = "";
        return;
      }
      const nodes = nodesForEdges(edges);
      const byId = layoutNetwork(nodes, edges, width, height);
      const edgeElements = [];
      const nodeElements = [];
      const edgeLayer = makeSvg("g", { class: "network-edges" });
      const nodeLayer = makeSvg("g", { class: "network-nodes" });
      const directNeighbors = new Map();
      function addNetworkNeighbor(a, b) {
        if (!directNeighbors.has(a)) directNeighbors.set(a, new Set());
        directNeighbors.get(a).add(b);
      }
      edges.forEach(edge => {
        addNetworkNeighbor(edge.source, edge.target);
        addNetworkNeighbor(edge.target, edge.source);
      });
      if (state.networkFocusedNode && !byId.has(state.networkFocusedNode)) state.networkFocusedNode = "";
      function svgPoint(event) {
        const pt = svg.createSVGPoint();
        pt.x = event.clientX;
        pt.y = event.clientY;
        const matrix = svg.getScreenCTM();
        return matrix ? pt.matrixTransform(matrix.inverse()) : { x: pt.x, y: pt.y };
      }
      function clampNode(node) {
        node.x = Math.max(marginX, Math.min(width - marginX, node.x));
        node.y = Math.max(marginY, Math.min(height - marginY, node.y));
      }
      function moveRelatedNetworkNodes(sourceNode, dx, dy) {
        if (!dx && !dy) return;
        const direct = directNeighbors.get(sourceNode.id) || new Set();
        const second = new Set();
        direct.forEach(id => {
          (directNeighbors.get(id) || new Set()).forEach(next => {
            if (next !== sourceNode.id && !direct.has(next)) second.add(next);
          });
        });
        direct.forEach(id => {
          const node = byId.get(id);
          if (!node) return;
          node.x += dx * 0.58;
          node.y += dy * 0.58;
          clampNode(node);
          saveNetworkPosition(node);
        });
        second.forEach(id => {
          const node = byId.get(id);
          if (!node) return;
          node.x += dx * 0.22;
          node.y += dy * 0.22;
          clampNode(node);
          saveNetworkPosition(node);
        });
      }
      function updateNetworkGeometry() {
        edgeElements.forEach(item => {
          const a = byId.get(item.edge.source), b = byId.get(item.edge.target);
          if (!a || !b) return;
          item.el.setAttribute("x1", a.x);
          item.el.setAttribute("y1", a.y);
          item.el.setAttribute("x2", b.x);
          item.el.setAttribute("y2", b.y);
          if (item.label) {
            item.label.setAttribute("x", (a.x + b.x) / 2);
            item.label.setAttribute("y", (a.y + b.y) / 2 - 4);
          }
        });
        nodeElements.forEach(item => item.el.setAttribute("transform", `translate(${item.node.x},${item.node.y})`));
      }
      function setFocus(nodeId = "", edgeId = "") {
        const activeNode = nodeId || state.networkFocusedNode || "";
        edgeElements.forEach(item => {
          const incident = activeNode && (item.edge.source === activeNode || item.edge.target === activeNode);
          const selected = edgeId && item.edge.edge_id === edgeId;
          const visible = (!activeNode && !edgeId) || incident || selected;
          item.el.setAttribute("opacity", visible ? item.baseOpacity : 0.07);
          item.el.setAttribute("stroke-width", incident || selected ? item.baseWidth + 1.7 : item.baseWidth);
          if (item.label) item.label.setAttribute("opacity", visible ? 0.74 : 0.08);
        });
        nodeElements.forEach(item => {
          const incident = activeNode && item.node.id === activeNode;
          const connected = activeNode && (directNeighbors.get(activeNode) || new Set()).has(item.node.id);
          item.el.setAttribute("opacity", (!activeNode && !edgeId) || incident || connected ? 1 : 0.18);
          if (item.circle) {
            item.circle.setAttribute("stroke", incident ? "#202832" : "#ffffff");
            item.circle.setAttribute("stroke-width", incident ? 3.2 : 1.6);
          }
        });
      }
      function renderNetworkLegend() {
        const focused = state.networkFocusedNode && byId.get(state.networkFocusedNode);
        $("networkLegend").innerHTML = [
          `<span>${edges.length.toLocaleString()} top score-ranked edges</span>`,
          `<span>${nodes.length.toLocaleString()} nodes</span>`,
          `<span>drag pulls connected nodes</span>`,
          focused ? `<span>focused: ${escapeHTML(focused.label || focused.id)}</span>` : `<span>click a node to hold its hub highlight</span>`,
          `<span>double-click adds profile; Ctrl/cmd toggles</span>`,
          `<span><i style="background:${networkTypeColor("protein")}"></i>protein</span>`,
          `<span><i style="background:${networkTypeColor("proteoform")}"></i>proteoform-specific</span>`,
          `<span><i style="background:${networkTypeColor("shared")}"></i>shared</span>`
        ].join("");
      }
      edges.forEach(e => {
        const a = byId.get(e.source), b = byId.get(e.target);
        if (!a || !b) return;
        const score = boundedNetworkScore(e);
        const type = networkFeatureTypeFromClass(e.edge_feature_type || e.edge_resolution_class);
        const baseWidth = 0.8 + score * 3.4;
        const baseOpacity = 0.24 + score * 0.62;
        const line = makeSvg("line", { x1: a.x, y1: a.y, x2: b.x, y2: b.y, stroke: networkTypeColor(type), "stroke-width": baseWidth, opacity: baseOpacity, "pointer-events": "stroke" });
        const scoreText = makeSvg("text", { x: (a.x + b.x) / 2, y: (a.y + b.y) / 2 - 4, class: "network-edge-score", "text-anchor": "middle", opacity: 0.74 });
        scoreText.textContent = formatTooltipNumber(edgeScore(e), 3);
        line.addEventListener("mousemove", event => { setFocus("", e.edge_id); showNetworkTooltipHTML(event, networkEdgeHoverHTML(e)); });
        line.addEventListener("mouseleave", () => { setFocus(); hideNetworkTooltip(); });
        edgeLayer.appendChild(line);
        edgeLayer.appendChild(scoreText);
        edgeElements.push({ el: line, label: scoreText, edge: e, baseOpacity, baseWidth });
      });
      nodes.forEach(n => {
        const group = makeSvg("g", { class: "node", transform: `translate(${n.x},${n.y})` });
        const r = 6 + Math.min(12, Math.sqrt(n.degree) * 2.2);
        const circle = makeSvg("circle", { cx: 0, cy: 0, r, fill: networkTypeColor(n.node_feature_type), stroke: "#ffffff", "stroke-width": 1.6 });
        group.appendChild(circle);
        const geneText = makeSvg("text", { x: r + 5, y: -2, class: "network-label", fill: "#22252a", "font-size": 11, "font-weight": 700 });
        geneText.textContent = n.label || n.id;
        group.appendChild(geneText);
        if (n.protein_id && n.protein_id !== n.label) {
          const proteinText = makeSvg("text", { x: r + 5, y: 11, class: "network-label", fill: "#666b74", "font-size": 9 });
          proteinText.textContent = n.protein_id;
          group.appendChild(proteinText);
        }
        let dragState = null;
        group.addEventListener("pointerdown", event => {
          event.preventDefault();
          const p = svgPoint(event);
          dragState = { pointerId: event.pointerId, offsetX: n.x - p.x, offsetY: n.y - p.y, moved: false };
          group.classList.add("dragging");
          try { group.setPointerCapture(event.pointerId); } catch (err) {}
          setFocus(n.id, "");
          hideNetworkTooltip();
        });
        group.addEventListener("pointermove", event => {
          if (dragState && dragState.pointerId === event.pointerId) {
            const p = svgPoint(event);
            const oldX = n.x, oldY = n.y;
            n.x = p.x + dragState.offsetX;
            n.y = p.y + dragState.offsetY;
            clampNode(n);
            const dx = n.x - oldX;
            const dy = n.y - oldY;
            if (Math.hypot(dx, dy) > 0.5) dragState.moved = true;
            moveRelatedNetworkNodes(n, dx, dy);
            saveNetworkPosition(n);
            updateNetworkGeometry();
          } else {
            setFocus(n.id, "");
            showNetworkTooltipHTML(event, networkNodeHoverHTML(n));
          }
        });
        group.addEventListener("pointerup", event => {
          if (!dragState || dragState.pointerId !== event.pointerId) return;
          const didMove = dragState.moved;
          dragState = null;
          group.classList.remove("dragging");
          try { group.releasePointerCapture(event.pointerId); } catch (err) {}
          saveNetworkPosition(n);
          if (!didMove) {
            state.networkFocusedNode = state.networkFocusedNode === n.id ? "" : n.id;
            renderNetworkLegend();
          }
          setFocus();
        });
        group.addEventListener("dblclick", event => {
          event.preventDefault();
          event.stopPropagation();
          state.networkFocusedNode = n.id;
          selectNodeProfile(n.id, (event.ctrlKey || event.metaKey) ? "toggle" : "add");
          renderNetworkLegend();
          setFocus();
          hideNetworkTooltip();
        });
        group.addEventListener("pointercancel", event => {
          if (dragState && dragState.pointerId === event.pointerId) {
            dragState = null;
            group.classList.remove("dragging");
            setFocus();
          }
        });
        group.addEventListener("mouseleave", () => { if (!dragState) { setFocus(); hideNetworkTooltip(); } });
        nodeLayer.appendChild(group);
        nodeElements.push({ el: group, node: n, circle });
      });
      svg.appendChild(edgeLayer);
      svg.appendChild(nodeLayer);
      renderNetworkLegend();
      setFocus();
    }
    function drawAll() {
      $("smoothLabel").textContent = $("smooth").value;
      setMetrics();
      drawProfile();
      drawProfileEvidence();
      if (state.activeTab === "peptides") drawPeptideMap();
      if (state.activeTab === "network") drawNetwork();
    }
    function setTab(tab) {
      state.activeTab = tab;
      document.querySelectorAll(".tabButton").forEach(btn => btn.classList.toggle("active", btn.dataset.tab === tab));
      document.querySelectorAll(".tab").forEach(el => el.classList.toggle("active", el.id === `tab-${tab}`));
      drawAll();
    }
    function renderRelatedViewers() {
      const container = $('relatedViewers');
      const related = Array.isArray(state.meta.RELATED_VIEWERS) ? state.meta.RELATED_VIEWERS : [];
      container.innerHTML = '';
      related.filter(item => item && item.href).forEach(item => {
        const link = document.createElement('a');
        link.href = item.href;
        link.textContent = item.label || item.href;
        link.title = item.description || `Open ${link.textContent}`;
        container.appendChild(link);
      });
      container.style.display = container.children.length ? 'flex' : 'none';
    }
    async function boot() {
      try {
        state.manifest = await fetchJSON("viewer_manifest.json", {});
        const profileFile = fileName("profiles", "profiles.tsv");
        const metadataFile = fileName("metadata", "metadata.json");
        const [profileText, meta, peptideText, referenceModText, pointStatsText, edgeText, nodeText] = await Promise.all([
          fetch(profileFile).then(r => { if (!r.ok) throw new Error(`${profileFile} not found`); return r.text(); }),
          fetchJSON(metadataFile, {}),
          fetchTextOptional(fileName("peptide_map", "peptide_map.tsv")),
          fetchTextOptional(fileName("reference_mod_sites", "reference_mod_sites.tsv")),
          fetchTextOptional(fileName("profile_point_stats", "profile_point_stats.tsv")),
          fetchTextOptional(fileName("network_edges", "network_edges.tsv")),
          fetchTextOptional(fileName("network_nodes", "network_nodes.tsv"))
        ]);
        Object.assign(state, parseTSV(profileText));
        state.meta = meta || {};
        const profilePattern = state.meta.PROFILE_COLUMN_PATTERN ? new RegExp(state.meta.PROFILE_COLUMN_PATTERN) : /^[^|]+\|[1-9][0-9]*$/;
        state.profileColumns = state.headers.filter(h => profilePattern.test(h));
        state.idColumn = state.meta.ID_COLUMN || ["Viewer_ID", "id", "protein_id", "proteoform_id", "peptide_id", "Accession"].find(c => state.headers.includes(c));
        if (!state.idColumn) throw new Error("No ID column found");
        if (state.profileColumns.length < 1) throw new Error("No sample|fraction profile columns found");
        state.peptideMap = parseTSV(peptideText).rows;
        buildReferenceModSites(parseTSV(referenceModText).rows);
        buildPointStats(parseTSV(pointStatsText).rows);
        state.networkEdges = parseTSV(edgeText).rows;
        state.networkNodes = parseTSV(nodeText).rows;
        buildNodeLookup();
        initAxis();
        buildProteinIndex();
        $("title").textContent = state.meta.MAINTITLE || state.meta.PIPELINE || "Complexome Viewer";
        $("subtitle").textContent = [state.meta.SPECIES, state.meta.VERSION, state.meta.COMMENTS].filter(Boolean).join(" | ");
        renderDatasetNotes();
        renderRelatedViewers();
        const firstProteoform = state.rows.find(row => featureType(row) === "proteoform");
        state.selectedIds = firstProteoform ? [rowProtein(firstProteoform)] : (state.proteinIndex.length ? [state.proteinIndex[0].protein_id] : []);
        refreshOptions();
        populatePeptideProteins();
        drawAll();
      } catch (error) {
        $("status").innerHTML = `<span class="error">${escapeHTML(error.message)}</span>`;
      }
    }
    $("search").addEventListener("input", refreshOptions);
    $("phosphoOnly").addEventListener("change", refreshOptions);
    $("multiProteoformOnly").addEventListener("change", refreshOptions);
    $("proteinTable").addEventListener("click", selectProteinRow);
    $("proteinTable").addEventListener("dblclick", addProteinRow);
    $("selectedProteins").addEventListener("click", removeSelectedProtein);
    ["scale", "profileMode", "smooth", "plotMode", "maxProfiles"].forEach(id => $(id).addEventListener("input", drawAll));
    ["sampleFilter", "profileDetail"].forEach(id => $(id).addEventListener("input", () => { state.selectedEvidencePoint = null; drawAll(); }));
    $("clear").addEventListener("click", () => { state.selectedIds = []; state.selectedEvidencePoint = null; refreshOptions(); syncPeptideProteinWithSelection(); drawAll(); });
    $("peptideProtein").addEventListener("change", () => { clearPeptideMapSelection(); populatePeptideProteoforms(); drawPeptideMap(); });
    $("peptideProteoform").addEventListener("change", () => { clearPeptideMapSelection(); drawPeptideMap(); });
    $("peptideColor").addEventListener("change", drawPeptideMap);
    $("peptideScale").addEventListener("change", drawPeptideMap);
    ["networkSearch", "minScore", "networkMaxEdges"].forEach(id => $(id).addEventListener("input", drawNetwork));
    document.querySelectorAll(".tabButton").forEach(btn => btn.addEventListener("click", () => setTab(btn.dataset.tab)));
    window.addEventListener("resize", drawAll);
    boot();
  </script>
</body>
</html>)---", "\n", fixed = TRUE)[[1]]
}

write_minimal_complexome_viewer <- function(cfg,
                                            profile_tsv,
                                            metadata_json = NULL,
                                            source_level = NULL) {
  if (is.null(profile_tsv) || !file.exists(profile_tsv)) {
    stop("Minimal viewer profile TSV not found: ", profile_tsv)
  }
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Package `jsonlite` is required to write the minimal static viewer.")
  }

  viewer_cfg <- cfg$minimal_viewer %||% list()
  output_dir <- minimal_viewer_output_dir(cfg)
  ensure_dir_path(output_dir)

  dt <- data.table::fread(profile_tsv)
  profile_pattern <- viewer_cfg$profile_column_pattern %||% "^[^|]+\\|[1-9][0-9]*$"
  profile_cols <- minimal_viewer_profile_columns(dt, profile_pattern)
  if (length(profile_cols) < 1) {
    stop("Minimal viewer source table has no profile columns matching pattern: ", profile_pattern)
  }

  id_col <- minimal_viewer_choose_id_column(dt, cfg)
  original_rows <- nrow(dt)
  annotation_source <- resolve_minimal_viewer_annotation_source(cfg)
  dt <- minimal_viewer_enrich_profile_annotation(dt, annotation_source, id_col = id_col)
  dt <- minimal_viewer_limit_rows(dt, profile_cols, viewer_cfg$max_rows %||% NULL)

  peptide_map_source <- if (isTRUE(viewer_cfg$include_peptide_map %||% TRUE)) {
    resolve_minimal_viewer_peptide_map_source(cfg)
  } else {
    NULL
  }
  network_edges_source <- if (isTRUE(viewer_cfg$include_network %||% TRUE)) {
    resolve_minimal_viewer_network_edges_source(cfg)
  } else {
    NULL
  }
  identified_ptm_source <- resolve_minimal_viewer_identified_ptm_source(cfg)
  reference_feature_source <- resolve_minimal_viewer_reference_uniprot_feature_source(cfg)
  peptide_map_dt <- minimal_viewer_standardize_peptide_map(
    peptide_map_source,
    profile_dt = dt,
    id_col = id_col,
    annotation_paths = resolve_minimal_viewer_peptide_annotation_sources(cfg),
    reference_feature_path = reference_feature_source,
    identified_ptm_path = identified_ptm_source
  )
  peptide_map_dt <- minimal_viewer_enrich_peptide_protein_names(peptide_map_dt, annotation_source)
  reference_mod_sites_dt <- peptide_map_dt[
    !is.na(protein_id) & nzchar(protein_id) &
      !is.na(reference_uniprot_modification_sites) & nzchar(reference_uniprot_modification_sites),
    .(
      reference_uniprot_modification_sites = minimal_viewer_first_non_empty_character(
        paste(unique(reference_uniprot_modification_sites), collapse = "; ")
      ),
      reference_uniprot_modification_classes = minimal_viewer_first_non_empty_character(
        paste(unique(reference_uniprot_modification_classes[!is.na(reference_uniprot_modification_classes) & nzchar(reference_uniprot_modification_classes)]), collapse = ";")
      )
    ),
    by = protein_id
  ]
  if (nrow(reference_mod_sites_dt) < 1L) {
    reference_mod_sites_dt <- data.table::data.table(
      protein_id = character(),
      reference_uniprot_modification_sites = character(),
      reference_uniprot_modification_classes = character()
    )
  }
  peptide_map_dt[, `:=`(
    reference_uniprot_modification_sites = NA_character_,
    reference_uniprot_modification_classes = NA_character_
  )]
  point_stats_source <- resolve_minimal_viewer_point_stats_source(cfg)
  point_stats_dt <- minimal_viewer_build_point_stats(
    point_stats_source,
    profile_dt = dt,
    peptide_map_dt = peptide_map_dt,
    id_col = id_col
  )
  peptide_evidence_dt <- minimal_viewer_build_peptide_evidence(
    point_stats_source,
    profile_dt = dt,
    peptide_map_dt = peptide_map_dt,
    id_col = id_col,
    profile_cols = profile_cols
  )
  network_edges_dt <- minimal_viewer_standardize_network_edges(
    network_edges_source,
    profile_dt = dt,
    id_col = id_col,
    score_column = viewer_cfg$network_score_column %||% NULL,
    max_edges = viewer_cfg$max_network_edges %||% 10000L
  )
  network_nodes_dt <- minimal_viewer_build_network_nodes(network_edges_dt, profile_dt = dt, id_col = id_col)

  profile_out <- file.path(output_dir, "profiles.tsv")
  peptide_map_out <- file.path(output_dir, "peptide_map.tsv")
  reference_mod_sites_out <- file.path(output_dir, "reference_mod_sites.tsv")
  point_stats_out <- file.path(output_dir, "profile_point_stats.tsv")
  peptide_evidence_out <- file.path(output_dir, "profile_peptide_evidence.tsv")
  peptide_evidence_shard_dir <- file.path(output_dir, "profile_peptide_evidence_shards")
  network_edges_out <- file.path(output_dir, "network_edges.tsv")
  network_nodes_out <- file.path(output_dir, "network_nodes.tsv")
  metadata_out <- file.path(output_dir, "metadata.json")
  html_out <- file.path(output_dir, "index.html")
  manifest_out <- file.path(output_dir, "viewer_manifest.json")

  data.table::fwrite(dt, profile_out, sep = "\t")
  data.table::fwrite(peptide_map_dt, peptide_map_out, sep = "\t")
  data.table::fwrite(reference_mod_sites_dt, reference_mod_sites_out, sep = "\t")
  data.table::fwrite(point_stats_dt, point_stats_out, sep = "\t")
  data.table::fwrite(peptide_evidence_dt, peptide_evidence_out, sep = "\t")
  peptide_evidence_shard_count <- as.integer(viewer_cfg$profile_peptide_evidence_shard_count %||% 64L)
  peptide_evidence_shard_files <- minimal_viewer_write_peptide_evidence_shards(
    peptide_evidence_dt,
    peptide_evidence_shard_dir,
    bucket_count = peptide_evidence_shard_count
  )
  data.table::fwrite(network_edges_dt, network_edges_out, sep = "\t")
  data.table::fwrite(network_nodes_dt, network_nodes_out, sep = "\t")

  metadata <- minimal_viewer_read_metadata(metadata_json)
  metadata$MAINTITLE <- metadata$MAINTITLE %||% cfg$project$name %||% "Complexome Viewer"
  metadata$PIPELINE <- metadata$PIPELINE %||% cfg$project$name %||% cfg$project$id %||% "complexome_pipeline"
  metadata$SPECIES <- metadata$SPECIES %||% cfg$project$species %||% "not specified"
  metadata$VERSION <- metadata$VERSION %||% cfg$project$version %||% cfg$version %||% "v1.0"
  metadata$COMMENTS <- metadata$COMMENTS %||% "Minimal static viewer export."
  metadata$ID_COLUMN <- id_col
  metadata$PROFILE_COLUMN_PATTERN <- profile_pattern
  metadata$SOURCE_LEVEL <- source_level %||% viewer_cfg$source_level %||% "combined"
  metadata$N_ROWS <- nrow(dt)
  metadata$RELATED_VIEWERS <- metadata$RELATED_VIEWERS %||% viewer_cfg$related_viewers %||% list()
  metadata$N_SOURCE_ROWS <- original_rows
  metadata$N_PROFILE_COLUMNS <- length(profile_cols)
  metadata$N_PEPTIDE_MAP_ROWS <- nrow(peptide_map_dt)
  metadata$N_REFERENCE_MOD_SITE_PROTEINS <- nrow(reference_mod_sites_dt)
  metadata$N_PROFILE_POINT_STATS_ROWS <- nrow(point_stats_dt)
  metadata$N_PROFILE_PEPTIDE_EVIDENCE_ROWS <- nrow(peptide_evidence_dt)
  metadata$N_NETWORK_EDGES <- nrow(network_edges_dt)
  metadata$N_NETWORK_NODES <- nrow(network_nodes_dt)
  metadata$LEGEND <- metadata$LEGEND %||% "MS intensity per standardized fraction versus fraction number."
  if (is.null(metadata$PROCESSING_LEGEND)) {
    metadata$PROCESSING_LEGEND <- minimal_viewer_processing_legend(
      cfg = cfg,
      profile_dt = dt,
      profile_cols = profile_cols,
      id_col = id_col,
      source_level = metadata$SOURCE_LEVEL,
      peptide_map_dt = peptide_map_dt,
      network_edges_dt = network_edges_dt
    )
  }
  processing_legend_entries <- unlist(metadata$PROCESSING_LEGEND, use.names = FALSE)
  metadata$PROCESSING_LEGEND_TEXT <- metadata$PROCESSING_LEGEND_TEXT %||% paste(processing_legend_entries, collapse = " | ")
  metadata$SOURCE_PROFILE_FILE <- normalizePath(profile_tsv, winslash = "/", mustWork = FALSE)
  metadata$SOURCE_METADATA_FILE <- if (!is.null(metadata_json)) normalizePath(metadata_json, winslash = "/", mustWork = FALSE) else NULL
  metadata$SOURCE_ANNOTATION_FILE <- if (!is.null(annotation_source)) normalizePath(annotation_source, winslash = "/", mustWork = FALSE) else NULL
  metadata$SOURCE_PEPTIDE_MAP_FILE <- if (!is.null(peptide_map_source)) normalizePath(peptide_map_source, winslash = "/", mustWork = FALSE) else NULL
  metadata$SOURCE_IDENTIFIED_PTMS_FILE <- if (!is.null(identified_ptm_source)) normalizePath(identified_ptm_source, winslash = "/", mustWork = FALSE) else NULL
  metadata$SOURCE_REFERENCE_UNIPROT_FEATURES_FILE <- if (!is.null(reference_feature_source)) normalizePath(reference_feature_source, winslash = "/", mustWork = FALSE) else NULL
  metadata$SOURCE_PROFILE_POINT_STATS_FILE <- if (!is.null(point_stats_source)) normalizePath(point_stats_source, winslash = "/", mustWork = FALSE) else NULL
  metadata$SOURCE_PROFILE_PEPTIDE_EVIDENCE_FILE <- if (!is.null(point_stats_source)) normalizePath(point_stats_source, winslash = "/", mustWork = FALSE) else NULL
  metadata$SOURCE_NETWORK_EDGES_FILE <- if (!is.null(network_edges_source)) normalizePath(network_edges_source, winslash = "/", mustWork = FALSE) else NULL
  metadata$SIDECAR_FILES <- list(
    PEPTIDE_MAP = basename(peptide_map_out),
    REFERENCE_MOD_SITES = basename(reference_mod_sites_out),
    PROFILE_POINT_STATS = basename(point_stats_out),
    PROFILE_PEPTIDE_EVIDENCE = basename(peptide_evidence_out),
    PROFILE_PEPTIDE_EVIDENCE_SHARDS = peptide_evidence_shard_files,
    NETWORK_EDGES = basename(network_edges_out),
    NETWORK_NODES = basename(network_nodes_out)
  )

  jsonlite::write_json(metadata, metadata_out, pretty = TRUE, auto_unbox = TRUE, null = "null")
  writeLines(minimal_viewer_html(), html_out, useBytes = TRUE)

  manifest <- list(
    viewer = "minimal_complexome_viewer",
    created_at = as.character(Sys.time()),
    output_dir = output_dir,
    files = list(
      index = basename(html_out),
      profiles = basename(profile_out),
      metadata = basename(metadata_out),
      peptide_map = basename(peptide_map_out),
      reference_mod_sites = basename(reference_mod_sites_out),
      profile_point_stats = basename(point_stats_out),
      profile_peptide_evidence = basename(peptide_evidence_out),
      profile_peptide_evidence_shards = peptide_evidence_shard_files,
      profile_peptide_evidence_shard_count = length(peptide_evidence_shard_files),
      network_edges = basename(network_edges_out),
      network_nodes = basename(network_nodes_out),
      manifest = basename(manifest_out)
    ),
    source = list(
      profile_tsv = normalizePath(profile_tsv, winslash = "/", mustWork = FALSE),
      metadata_json = if (!is.null(metadata_json)) normalizePath(metadata_json, winslash = "/", mustWork = FALSE) else NULL,
      annotation_tsv = if (!is.null(annotation_source)) normalizePath(annotation_source, winslash = "/", mustWork = FALSE) else NULL,
      peptide_map_tsv = if (!is.null(peptide_map_source)) normalizePath(peptide_map_source, winslash = "/", mustWork = FALSE) else NULL,
      identified_ptms_tsv = if (!is.null(identified_ptm_source)) normalizePath(identified_ptm_source, winslash = "/", mustWork = FALSE) else NULL,
      reference_uniprot_features_tsv = if (!is.null(reference_feature_source)) normalizePath(reference_feature_source, winslash = "/", mustWork = FALSE) else NULL,
      profile_point_stats_source = if (!is.null(point_stats_source)) normalizePath(point_stats_source, winslash = "/", mustWork = FALSE) else NULL,
      profile_peptide_evidence_source = if (!is.null(point_stats_source)) normalizePath(point_stats_source, winslash = "/", mustWork = FALSE) else NULL,
      network_edges_tsv = if (!is.null(network_edges_source)) normalizePath(network_edges_source, winslash = "/", mustWork = FALSE) else NULL,
      source_level = source_level %||% viewer_cfg$source_level %||% "combined"
    ),
    rows = list(
      source = original_rows,
      exported = nrow(dt),
      peptide_map = nrow(peptide_map_dt),
      reference_mod_site_proteins = nrow(reference_mod_sites_dt),
      profile_point_stats = nrow(point_stats_dt),
      profile_peptide_evidence = nrow(peptide_evidence_dt),
      network_edges = nrow(network_edges_dt),
      network_nodes = nrow(network_nodes_dt)
    ),
    profile_columns = profile_cols,
    id_column = id_col,
    hosting = list(
      type = "static",
      required_files = c("index.html", "viewer_manifest.json", "profiles.tsv", "metadata.json", "peptide_map.tsv", "reference_mod_sites.tsv", "profile_point_stats.tsv", "profile_peptide_evidence.tsv", unlist(peptide_evidence_shard_files, use.names = FALSE), "network_edges.tsv", "network_nodes.tsv"),
      note = "Serve this directory over HTTP(S) from an institutional web server or static hosting location."
    )
  )
  jsonlite::write_json(manifest, manifest_out, pretty = TRUE, auto_unbox = TRUE, null = "null")

  list(
    index = html_out,
    profiles = profile_out,
    peptide_map = peptide_map_out,
    reference_mod_sites = reference_mod_sites_out,
    profile_point_stats = point_stats_out,
    profile_peptide_evidence = peptide_evidence_out,
    profile_peptide_evidence_shards = file.path(output_dir, unlist(peptide_evidence_shard_files, use.names = FALSE)),
    network_edges = network_edges_out,
    network_nodes = network_nodes_out,
    metadata = metadata_out,
    manifest = manifest_out,
    source = manifest$source,
    n_rows = nrow(dt),
    n_source_rows = original_rows,
    n_profile_columns = length(profile_cols),
    n_peptide_map_rows = nrow(peptide_map_dt),
    n_reference_mod_site_proteins = nrow(reference_mod_sites_dt),
    n_profile_point_stats_rows = nrow(point_stats_dt),
    n_profile_peptide_evidence_rows = nrow(peptide_evidence_dt),
    n_network_edges = nrow(network_edges_dt),
    n_network_nodes = nrow(network_nodes_dt)
  )
}

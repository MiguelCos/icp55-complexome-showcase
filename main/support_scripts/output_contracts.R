suppressPackageStartupMessages({
  library(data.table)
})

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

first_non_na <- function(x) {
  typed_missing <- function(template) {
    if (inherits(template, "Date")) {
      return(as.Date(NA))
    }
    if (inherits(template, "POSIXct")) {
      return(as.POSIXct(NA))
    }
    if (is.integer(template)) {
      return(NA_integer_)
    }
    if (is.numeric(template)) {
      return(NA_real_)
    }
    if (is.character(template)) {
      return(NA_character_)
    }
    if (is.logical(template)) {
      return(NA)
    }
    NA
  }

  if (length(x) == 0) {
    return(NA)
  }

  template <- x
  x <- x[!is.na(x)]

  if (is.character(x)) {
    x <- x[nzchar(x)]
  }

  if (length(x) == 0) {
    return(typed_missing(template))
  }

  x[[1]]
}

collapse_unique_text <- function(x, sort_values = FALSE) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]

  if (length(x) < 1) {
    return(NA_character_)
  }

  x <- unique(x)

  if (isTRUE(sort_values)) {
    x <- sort(x)
  }

  paste(x, collapse = ";")
}

collapse_numeric_text <- function(x, digits = 4) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]

  if (length(x) < 1) {
    return(NA_character_)
  }

  x <- unique(round(x, digits = digits))
  x <- sort(x)
  paste(x, collapse = ";")
}

ensure_dir_path <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }

  invisible(path)
}

pick_first_existing_column <- function(df, candidates, default = NA_character_) {
  hit <- candidates[candidates %in% names(df)][1]

  if (is.na(hit) || is.null(hit)) {
    return(rep(default, nrow(df)))
  }

  df[[hit]]
}

parse_accession <- function(x) {
  x <- as.character(x)
  x <- gsub("^sp\\||^tr\\|", "", x)
  x <- gsub("\\|.*$", "", x)
  x
}

collect_trace_annotation <- function(traces_list) {
  ann <- lapply(names(traces_list), function(sample_name) {
    trace_annotation <- copy(as.data.table(traces_list[[sample_name]]$trace_annotation))
    trace_annotation[, sample := sample_name]
    trace_annotation
  })

  ann <- data.table::rbindlist(ann, fill = TRUE, use.names = TRUE)
  annotation_cols <- setdiff(names(ann), "id")

  ann[, lapply(.SD, first_non_na), by = "id", .SDcols = annotation_cols]
}

build_profiles_wide <- function(traces_list) {
  sample_tables <- lapply(names(traces_list), function(sample_name) {
    traces_dt <- copy(as.data.table(traces_list[[sample_name]]$traces))
    fraction_cols <- setdiff(names(traces_dt), "id")

    data.table::setnames(
      traces_dt,
      old = fraction_cols,
      new = paste0(sample_name, "|", fraction_cols)
    )

    traces_dt
  })

  Reduce(function(left, right) merge(left, right, by = "id", all = TRUE, sort = FALSE), sample_tables)
}

derive_proteoform_traces_list <- function(peptide_list, group_col = "proteoform_id") {
  make_one <- function(one_sample) {
    traces_dt <- as.data.table(one_sample$traces)
    trace_annotation <- as.data.table(one_sample$trace_annotation)

    if (!group_col %in% names(trace_annotation)) {
      stop("Column `", group_col, "` not found in trace_annotation. Cannot derive proteoform-level profiles.")
    }

    fraction_cols <- setdiff(names(traces_dt), "id")
    merged_dt <- merge(traces_dt, trace_annotation, by = "id", all.x = TRUE, sort = FALSE)

    traces_out <- merged_dt[
      , lapply(.SD, function(x) sum(x, na.rm = TRUE)),
      by = group_col,
      .SDcols = fraction_cols
    ]
    data.table::setnames(traces_out, old = group_col, new = "id")

    annotation_cols <- setdiff(names(trace_annotation), c(group_col, "id"))
    annotation_out <- merged_dt[
      , lapply(.SD, first_non_na),
      by = group_col,
      .SDcols = annotation_cols
    ]
    data.table::setnames(annotation_out, old = group_col, new = "id")

    if (!"proteoform_id" %in% names(annotation_out)) {
      annotation_out[, proteoform_id := id]
    }
    if (!"protein_id" %in% names(annotation_out) && identical(group_col, "protein_id")) {
      annotation_out[, protein_id := id]
    }

    res <- list(
      traces = as.data.frame(traces_out),
      trace_type = "proteoform",
      trace_annotation = as.data.frame(annotation_out),
      fraction_annotation = one_sample$fraction_annotation
    )
    class(res) <- "traces"
    res
  }

  out <- lapply(peptide_list, make_one)
  names(out) <- names(peptide_list)
  class(out) <- "tracesList"
  out
}

load_protein_annotation <- function(path) {
  if (is.null(path) || !file.exists(path)) {
    message("Protein annotation file not found; continuing without UniProt enrichment")
    return(NULL)
  }

  if (!requireNamespace("readr", quietly = TRUE) || !requireNamespace("janitor", quietly = TRUE)) {
    stop("Packages `readr` and `janitor` are required to load protein annotation files.")
  }

  annotation_dt <- readr::read_tsv(path, show_col_types = FALSE)
  annotation_dt <- janitor::clean_names(annotation_dt)
  annotation_dt <- as.data.table(annotation_dt)
  n_rows <- nrow(annotation_dt)

  get_col <- function(col_name, default = NA) {
    if (col_name %in% names(annotation_dt)) {
      annotation_dt[[col_name]]
    } else {
      rep(default, n_rows)
    }
  }

  accession <- if ("entry" %in% names(annotation_dt)) {
    get_col("entry", NA_character_)
  } else {
    get_col("accession", NA_character_)
  }

  protein_annotation <- data.table::data.table(
    accession = accession,
    uniprot_entry_name = get_col("entry_name", NA_character_),
    gene_symbol = get_col("gene_names_primary", NA_character_),
    protein_name = get_col("protein_names", NA_character_),
    mass_kda = suppressWarnings(as.numeric(get_col("mass", NA_real_)) / 1000)
  )

  protein_annotation <- protein_annotation[!is.na(accession) & nzchar(accession)]
  unique(protein_annotation, by = "accession")
}

extract_mw_map <- function(traces_list) {
  fraction_annotation_all <- lapply(names(traces_list), function(sample_name) {
    fraction_annotation <- copy(as.data.table(traces_list[[sample_name]]$fraction_annotation))
    fraction_annotation[, sample := sample_name]
    fraction_annotation
  })

  fraction_annotation_all <- data.table::rbindlist(fraction_annotation_all, fill = TRUE, use.names = TRUE)

  if (!"id" %in% names(fraction_annotation_all)) {
    return(NULL)
  }

  mw_col <- names(fraction_annotation_all)[grepl("mw|weight", names(fraction_annotation_all), ignore.case = TRUE)][1]

  if (is.na(mw_col) || is.null(mw_col)) {
    return(NULL)
  }

  fraction_annotation_all[, id := as.integer(id)]
  fraction_annotation_all[, mw := suppressWarnings(as.numeric(get(mw_col)))]
  fraction_annotation_all <- fraction_annotation_all[is.finite(mw)]

  if (nrow(fraction_annotation_all) < 1) {
    return(NULL)
  }

  fraction_annotation_all[, .(mw = stats::median(mw, na.rm = TRUE)), by = .(sample, id)]
}

build_mw_vector_for_columns <- function(profile_columns, mw_map = NULL, mw_descending_left_to_right = TRUE) {
  if (!is.null(mw_map) && "sample" %in% names(mw_map)) {
    lookup <- setNames(mw_map$mw, paste(mw_map$sample, mw_map$id, sep = "|"))

    # Coordinates describe the native lane. Display mirroring belongs to the
    # viewer and must never reverse the calibration independently of profiles.
    return(as.character(as.numeric(lookup[profile_columns])))
  }

  fraction_ids <- suppressWarnings(as.integer(sub("^.*\\|", "", profile_columns)))
  fraction_ids <- fraction_ids[is.finite(fraction_ids)]
  fraction_ids <- sort(unique(fraction_ids))

  if (!is.null(mw_map) && nrow(mw_map) > 0) {
    lookup <- setNames(mw_map$mw, mw_map$id)
    mw_values <- as.numeric(lookup[as.character(fraction_ids)])
  } else {
    mw_values <- fraction_ids
  }

  mw_values[!is.finite(mw_values)] <- fraction_ids[!is.finite(mw_values)]

  if (isTRUE(mw_descending_left_to_right) && length(mw_values) > 1) {
    if (is.finite(mw_values[[1]]) && is.finite(mw_values[[length(mw_values)]]) && mw_values[[1]] < mw_values[[length(mw_values)]]) {
      mw_values <- rev(mw_values)
    }
  }

  as.character(round(mw_values, 2))
}

build_viewer_table <- function(traces_list, id_kind = c("peptide", "proteoform", "protein"), protein_annotation = NULL) {
  id_kind <- match.arg(id_kind)

  annotation_dt <- collect_trace_annotation(traces_list)
  profiles_dt <- build_profiles_wide(traces_list)
  out <- merge(annotation_dt, profiles_dt, by = "id", all.x = TRUE, sort = FALSE)

  if ("protein_id" %in% names(out)) {
    out[, Accession := parse_accession(protein_id)]
  } else {
    out[, Accession := parse_accession(id)]
  }

  # Keep biological identifiers independent from the legacy Accession display
  # field. Peptide exports historically reused Accession for proteoform IDs;
  # these hidden columns survive annotation joins without suffix ambiguity.
  out[, .viewer_protein_id__ := Accession]
  out[, .viewer_proteoform_id__ := if ("proteoform_id" %in% names(out)) {
    as.character(proteoform_id)
  } else {
    rep("", .N)
  }]
  out[, Accession_for_annotation := Accession]

  if (!is.null(protein_annotation)) {
    out <- merge(
      out,
      protein_annotation,
      by.x = "Accession_for_annotation",
      by.y = "accession",
      all.x = TRUE,
      sort = FALSE
    )
  }

  uniprot_values <- fcoalesce(
    as.character(pick_first_existing_column(out, c("uniprot_entry_name", "entry_name", "Uniprot_ID", "uniprot_id"))),
    as.character(pick_first_existing_column(out, c(".viewer_protein_id__", "protein_id", "feature_id", "Accession"))),
    out$Accession
  )

  gene_values <- fcoalesce(
    as.character(pick_first_existing_column(out, c("gene_id", "Gene", "gene", "gene_symbol", "gene_name", "GN"))),
    rep(NA_character_, nrow(out))
  )

  protein_name_values <- fcoalesce(
    as.character(pick_first_existing_column(out, c("protein_name", "protein_names", "protein_description", "Protein name"))),
    rep(NA_character_, nrow(out))
  )

  mass_values <- suppressWarnings(as.numeric(pick_first_existing_column(out, c("mass_kda", "Pred. Protein MW [kDa]"), default = NA_real_)))

  out[, Accession := if (id_kind == "peptide") {
    fifelse(
      !is.na(.viewer_proteoform_id__) & nzchar(.viewer_proteoform_id__),
      .viewer_proteoform_id__,
      Accession_for_annotation
    )
  } else {
    Accession_for_annotation
  }]
  out[, protein_id := .viewer_protein_id__]
  out[, proteoform_id := .viewer_proteoform_id__]
  out[, Uniprot_ID := uniprot_values]
  out[, Gene := gene_values]
  out[, `Protein name` := protein_name_values]
  out[, Viewer_ID := if (id_kind == "proteoform") {
    fifelse(nzchar(proteoform_id), proteoform_id, as.character(id))
  } else if (id_kind == "protein") {
    protein_id
  } else {
    as.character(id)
  }]

  if (id_kind %in% c("proteoform", "protein")) {
    out[, `Pred. Protein MW [kDa]` := mass_values]
  }

  profile_cols <- names(out)[grepl("^[^|]+\\|[0-9]+$", names(out))]

  identity_cols <- c("Viewer_ID", "protein_id", "proteoform_id", "Accession", "Uniprot_ID", "Gene", "Protein name")
  if (id_kind %in% c("proteoform", "protein")) {
    out <- out[, c(identity_cols, "Pred. Protein MW [kDa]", profile_cols), with = FALSE]
  } else {
    out <- out[, c(identity_cols, profile_cols), with = FALSE]
  }

  out[]
}

empty_protein_trace_features <- function() {
  data.table::data.table(
    protein_id = character(),
    entity_type = character(),
    entity_id = character(),
    proteoform_id = character(),
    n_features = integer(),
    n_detected_peaks = integer(),
    expected_monomer_mw_kda = numeric(),
    peak_apexes = character(),
    peak_left_bounds = character(),
    peak_right_bounds = character(),
    peak_apex_mw_kda = character(),
    feature_areas = character(),
    peak_correlations = character(),
    feature_completeness = character(),
    n_subunits_annotated = character(),
    n_subunits_detected = character(),
    subunits_annotated = character(),
    subunits_detected = character(),
    gaussian_peak_positions = character(),
    gaussian_peak_mw_kda = character(),
    n_gaussians = character()
  )
}

empty_peptide_trace_features <- function() {
  data.table::data.table(
    protein_id = character(),
    peptide_id = character(),
    profile_id = character(),
    proteoform_id = character(),
    peptide_sequence = character(),
    modified_sequence = character(),
    ptm_annotation = character(),
    ptm_sites = character(),
    ptm_localization = character(),
    semi_specificity = character(),
    peptide_position_start = numeric(),
    peptide_position_end = numeric(),
    peptide_n_term = character(),
    peptide_c_term = character(),
    is_proteotypic = logical()
  )
}

build_protein_trace_features_table <- function(features, entity_type = c("protein", "proteoform"), profile_id_column = NULL) {
  entity_type <- match.arg(entity_type)

  if (is.null(features) || nrow(features) < 1) {
    return(empty_protein_trace_features())
  }

  feature_dt <- as.data.table(features)

  if (!"protein_id" %in% names(feature_dt)) {
    stop("Protein trace feature scaffolds require a `protein_id` column.")
  }

  if (is.null(profile_id_column)) {
    profile_id_column <- if (entity_type == "proteoform" && "proteoform_id" %in% names(feature_dt)) {
      "proteoform_id"
    } else if (entity_type == "proteoform" && "proteoform_ids" %in% names(feature_dt)) {
      "proteoform_ids"
    } else {
      "protein_id"
    }
  }

  if (!profile_id_column %in% names(feature_dt)) {
    feature_dt[, entity_id := protein_id]
  } else {
    feature_dt[, entity_id := as.character(get(profile_id_column))]
  }

  feature_dt[, proteoform_id := if ("proteoform_id" %in% names(feature_dt)) {
    as.character(proteoform_id)
  } else if ("proteoform_ids" %in% names(feature_dt)) {
    as.character(proteoform_ids)
  } else {
    NA_character_
  }]
  feature_dt[, entity_type := entity_type]

  required_feature_cols <- c(
    "monomer_mw", "apex", "left_pp", "right_pp", "apex_mw", "area",
    "peak_corr", "completeness", "n_subunits_annotated", "n_subunits_detected",
    "subunits_annotated", "subunits_detected", "gaussian_peak_positions",
    "gaussian_peak_mw_kda", "n_gaussians"
  )

  for (col_name in setdiff(required_feature_cols, names(feature_dt))) {
    feature_dt[, (col_name) := NA]
  }

  feature_dt[
    , .(
      entity_id = first_non_na(entity_id),
      proteoform_id = collapse_unique_text(proteoform_id),
      n_features = .N,
      n_detected_peaks = .N,
      expected_monomer_mw_kda = suppressWarnings(as.numeric(first_non_na(monomer_mw))),
      peak_apexes = collapse_numeric_text(apex, digits = 0),
      peak_left_bounds = collapse_numeric_text(left_pp, digits = 0),
      peak_right_bounds = collapse_numeric_text(right_pp, digits = 0),
      peak_apex_mw_kda = collapse_numeric_text(apex_mw, digits = 4),
      feature_areas = collapse_numeric_text(area, digits = 4),
      peak_correlations = collapse_numeric_text(peak_corr, digits = 4),
      feature_completeness = collapse_numeric_text(completeness, digits = 4),
      n_subunits_annotated = collapse_numeric_text(n_subunits_annotated, digits = 0),
      n_subunits_detected = collapse_numeric_text(n_subunits_detected, digits = 0),
      subunits_annotated = collapse_unique_text(subunits_annotated),
      subunits_detected = collapse_unique_text(subunits_detected),
      gaussian_peak_positions = collapse_unique_text(gaussian_peak_positions),
      gaussian_peak_mw_kda = collapse_unique_text(gaussian_peak_mw_kda),
      n_gaussians = collapse_numeric_text(n_gaussians, digits = 0)
    ),
    by = .(protein_id, entity_type, entity_id)
  ][
    , .(
      protein_id,
      entity_type,
      entity_id,
      proteoform_id,
      n_features,
      n_detected_peaks,
      expected_monomer_mw_kda,
      peak_apexes,
      peak_left_bounds,
      peak_right_bounds,
      peak_apex_mw_kda,
      feature_areas,
      peak_correlations,
      feature_completeness,
      n_subunits_annotated,
      n_subunits_detected,
      subunits_annotated,
      subunits_detected,
      gaussian_peak_positions,
      gaussian_peak_mw_kda,
      n_gaussians
    )
  ]
}

build_peptide_trace_features_table <- function(traces_list, design_matrix = NULL) {
  annotation_dt <- data.table::rbindlist(lapply(names(traces_list), function(sample_name) {
    one <- traces_list[[sample_name]]

    annotation <- copy(as.data.table(one$trace_annotation))

    profile <- as.data.table(one$traces)

    fractions <- setdiff(names(profile), "id")

    present <- profile$id[rowSums(as.matrix(profile[, ..fractions]) > 0, na.rm = TRUE) > 0]

    annotation <- annotation[id %in% present]

    annotation[, source_sample := sample_name]

    annotation[, condition := if (is.null(design_matrix)) NA_character_ else
      as.character(design_matrix$Condition[match(sample_name, design_matrix$Sample_name)])]

    annotation
  }), fill = TRUE)

  if (nrow(annotation_dt) < 1) {
    return(empty_peptide_trace_features())
  }

  if (!"protein_id" %in% names(annotation_dt)) {
    stop("Peptide trace feature scaffolds require a `protein_id` column in trace_annotation.")
  }

  out <- data.table::data.table(
    condition = as.character(annotation_dt$condition),
    source_sample = as.character(annotation_dt$source_sample),
    protein_id = as.character(annotation_dt$protein_id),
    peptide_id = as.character(annotation_dt$id),
    profile_id = as.character(annotation_dt$id),
    proteoform_id = if ("proteoform_id" %in% names(annotation_dt)) as.character(annotation_dt$proteoform_id) else NA_character_,
    peptide_sequence = as.character(pick_first_existing_column(annotation_dt, c("Sequence", "sequence", "Stripped.Sequence", "stripped_sequence"))),
    modified_sequence = as.character(pick_first_existing_column(annotation_dt, c("Modified.Sequence", "modified_sequence", "FullPeptideName", "id"))),
    ptm_annotation = as.character(pick_first_existing_column(annotation_dt, c("Modification", "modification", "modifications", "ptm_annotation", "Modified.Sequence"))),
    ptm_sites = as.character(pick_first_existing_column(annotation_dt, c("ptm_site", "phosphosite", "ptm_sites", "ptm_positions"))),
    ptm_localization = as.character(pick_first_existing_column(annotation_dt, c("ptm_localization", "site_localization", "phosphosite", "ptm_site"))),
    semi_specificity = as.character(pick_first_existing_column(annotation_dt, c("semi_specificity", "SemiSpecificity", "enzymatic_specificity", "semiSpecificity"))),
    peptide_position_start = suppressWarnings(as.numeric(pick_first_existing_column(annotation_dt, c("PeptidePositionStart", "peptide_position_start"), default = NA_real_))),
    peptide_position_end = suppressWarnings(as.numeric(pick_first_existing_column(annotation_dt, c("PeptidePositionEnd", "peptide_position_end"), default = NA_real_))),
    peptide_n_term = as.character(pick_first_existing_column(annotation_dt, c("peptide_n_term", "N_term", "n_term"))),
    peptide_c_term = as.character(pick_first_existing_column(annotation_dt, c("peptide_c_term", "C_term", "c_term"))),
    is_proteotypic = suppressWarnings(as.logical(pick_first_existing_column(annotation_dt, c("is_proteotypic", "proteotypic", "isProteotypic"), default = NA)))
  )

  out[]
}

validate_viewer_export_table <- function(tbl, mw_vec = NULL, name = "dataset") {
  required_cols <- c("Viewer_ID", "Accession", "Uniprot_ID", "Gene", "Protein name")

  if (identical(name, "proteoform")) {
    required_cols <- c(required_cols, "Pred. Protein MW [kDa]")
  }

  missing_cols <- setdiff(required_cols, names(tbl))
  profile_cols <- grep("^[^|]+\\|[0-9]+$", names(tbl), value = TRUE)

  list(
    missing_columns = missing_cols,
    profile_columns = profile_cols,
    mw_length_matches = if (is.null(mw_vec)) NA else length(mw_vec) == length(profile_cols)
  )
}

validate_trace_feature_table <- function(tbl, level = c("protein", "peptide")) {
  level <- match.arg(level)

  required_cols <- if (identical(level, "protein")) {
    c("protein_id", "entity_type")
  } else {
    c("protein_id", "peptide_id")
  }

  setdiff(required_cols, names(tbl))
}

write_trace_feature_scaffolds <- function(cfg,
                                          peptide_traces_list,
                                          protein_features = NULL,
                                          proteoform_features = NULL) {
  if (!requireNamespace("readr", quietly = TRUE)) {
    stop("Package `readr` is required to write trace feature scaffold tables.")
  }

  trace_feature_cfg <- cfg$trace_features %||% list()
  root_dir <- cfg$root_dir %||% getwd()
  output_dir <- trace_feature_cfg$output_dir %||% file.path(root_dir, "r_project_files/data/trace_features")

  if (!grepl("^([A-Za-z]:|/)", output_dir)) {
    output_dir <- file.path(root_dir, output_dir)
  }

  ensure_dir_path(output_dir)

  protein_table <- build_protein_trace_features_table(
    features = protein_features,
    entity_type = trace_feature_cfg$protein$entity_type_label %||% "protein",
    profile_id_column = trace_feature_cfg$protein$entity_id_column %||% NULL
  )

  proteoform_table <- build_protein_trace_features_table(
    features = proteoform_features,
    entity_type = trace_feature_cfg$proteoform$entity_type_label %||% "proteoform",
    profile_id_column = trace_feature_cfg$proteoform$entity_id_column %||% NULL
  )

  protein_proteoform_table <- data.table::rbindlist(
    list(protein_table, proteoform_table),
    fill = TRUE,
    use.names = TRUE
  )

  design <- if (!is.null(cfg$artifacts$path_abs) && exists("load_rds_artifact", mode = "function")) {
    load_rds_artifact(cfg, "design_matrix")
  } else NULL

  peptide_table <- build_peptide_trace_features_table(peptide_traces_list, design)

  protein_file <- file.path(
    output_dir,
    trace_feature_cfg$filenames$protein_proteoform_table %||% "ccprofiler_trace_features_protein_proteoform.tsv"
  )
  peptide_file <- file.path(
    output_dir,
    trace_feature_cfg$filenames$peptide_table %||% "ccprofiler_trace_features_peptide.tsv"
  )

  readr::write_tsv(as.data.frame(protein_proteoform_table), protein_file)
  readr::write_tsv(as.data.frame(peptide_table), peptide_file)

  list(
    protein_proteoform = protein_proteoform_table,
    peptide = peptide_table,
    protein_proteoform_file = protein_file,
    peptide_file = peptide_file
  )
}

as_char_vec <- function(x, default = character(0)) {
  if (is.null(x) || length(x) == 0) {
    return(as.character(default))
  }

  as.character(unlist(x, use.names = FALSE))
}

as_num_vec <- function(x, default = numeric(0)) {
  if (is.null(x) || length(x) == 0) {
    return(as.numeric(default))
  }

  as.numeric(unlist(x, use.names = FALSE))
}

as_scalar_text <- function(x) {
  if (is.null(x) || length(x) == 0) {
    return(NA_character_)
  }

  if (is.list(x)) {
    x <- unlist(x, use.names = FALSE)
  }

  x <- x[!is.na(x)]

  if (length(x) == 0) {
    return(NA_character_)
  }

  paste(as.character(x), collapse = ",")
}

paste_nonempty <- function(..., sep = " | ") {
  values <- c(...)
  values <- values[!is.na(values)]
  values <- values[nzchar(trimws(values))]
  paste(values, collapse = sep)
}

expand_style <- function(x, n, default_value) {
  x <- x[!is.na(x)]

  if (length(x) == 0) {
    x <- default_value
  }

  rep_len(x, max(n, 1))
}

count_unique_non_missing <- function(x) {
  data.table::uniqueN(x[!is.na(x)])
}

mw_range_text <- function(mw_vec) {
  values <- suppressWarnings(as.numeric(mw_vec))
  values <- values[is.finite(values)]

  if (length(values) == 0) {
    return(NA_character_)
  }

  paste0(round(min(values), 1), " - ", round(max(values), 1))
}

merge_differential_abundance_summary <- function(proteoform_dataset, differential_abundance = NULL) {
  if (is.null(differential_abundance)) {
    return(list(dataset = proteoform_dataset, merged = FALSE))
  }

  if (is.character(differential_abundance) && length(differential_abundance) == 1) {
    if (!requireNamespace("readr", quietly = TRUE)) {
      stop("Package `readr` is required to load differential abundance tables.")
    }

    if (!file.exists(differential_abundance)) {
      return(list(dataset = proteoform_dataset, merged = FALSE))
    }

    differential_abundance <- as.data.table(readr::read_tsv(differential_abundance, show_col_types = FALSE))
  } else {
    differential_abundance <- as.data.table(differential_abundance)
  }

  if (!"Viewer_ID" %in% names(differential_abundance) && "proteoform_id" %in% names(differential_abundance)) {
    differential_abundance[, Viewer_ID := as.character(proteoform_id)]
  }

  if (!"Accession" %in% names(differential_abundance) && "feature_id" %in% names(differential_abundance)) {
    differential_abundance[, Accession := as.character(feature_id)]
  }

  if (!all(c("Viewer_ID", "Accession") %in% names(differential_abundance))) {
    return(list(dataset = proteoform_dataset, merged = FALSE))
  }

  merged_dataset <- merge(
    proteoform_dataset,
    differential_abundance,
    by = c("Viewer_ID", "Accession"),
    all = TRUE,
    sort = FALSE
  )

  list(dataset = merged_dataset, merged = TRUE)
}

build_combined_viewer_table <- function(peptide_dataset,
                                        proteoform_dataset,
                                        cfg,
                                        protein_dataset = NULL) {
  viewer_cfg <- cfg$viewer %||% list()
  feature_type_col <- viewer_cfg$combined_feature_type_column %||% "feature_type"
  proteoform_pattern <- viewer_cfg$proteoform_identifier_pattern %||% "_"

  peptide_dataset <- copy(as.data.table(peptide_dataset))
  proteoform_dataset <- copy(as.data.table(proteoform_dataset))

  peptide_dataset[, (feature_type_col) := "peptide"]
  if (identical(cfg$data_viewer$entity_level, "protein")) {
    proteoform_dataset[, (feature_type_col) := "protein"]

    datasets <- list(proteoform_dataset, peptide_dataset)
  } else if (is.null(protein_dataset)) {
    proteoform_dataset[
      , (feature_type_col) := ifelse(grepl(proteoform_pattern, as.character(Viewer_ID), fixed = TRUE), "proteoform", "protein")
    ]
    datasets <- list(proteoform_dataset, peptide_dataset)
  } else {
    protein_dataset <- copy(as.data.table(protein_dataset))
    proteoform_dataset[, (feature_type_col) := "proteoform"]
    protein_dataset[, (feature_type_col) := "protein"]
    datasets <- list(protein_dataset, proteoform_dataset, peptide_dataset)
  }

  combined_dataset <- data.table::rbindlist(
    datasets,
    fill = TRUE,
    use.names = TRUE
  )

  if ("apex" %in% names(combined_dataset) && !"Peak" %in% names(combined_dataset)) {
    data.table::setnames(combined_dataset, old = "apex", new = "Peak")
  }

  if ("medianLog2FC" %in% names(combined_dataset) && !"log2FC" %in% names(combined_dataset)) {
    data.table::setnames(combined_dataset, old = "medianLog2FC", new = "log2FC")
  }

  if ("pBHadj" %in% names(combined_dataset) && !"adjusted p-value" %in% names(combined_dataset)) {
    data.table::setnames(combined_dataset, old = "pBHadj", new = "adjusted p-value")
  }

  if (
    "caspsites_or_degrabase_cleavage_sites" %in% names(combined_dataset) &&
    !"CaspSites_or_Degrabase_Cleavage_Sites" %in% names(combined_dataset)
  ) {
    data.table::setnames(
      combined_dataset,
      old = "caspsites_or_degrabase_cleavage_sites",
      new = "CaspSites_or_Degrabase_Cleavage_Sites"
    )
  }

  if (
    "caspsites_or_degrabase_datasets" %in% names(combined_dataset) &&
    !"CaspSites_or_Degrabase_Cleavage_Datasets" %in% names(combined_dataset)
  ) {
    data.table::setnames(
      combined_dataset,
      old = "caspsites_or_degrabase_datasets",
      new = "CaspSites_or_Degrabase_Cleavage_Datasets"
    )
  }

  profile_cols <- names(combined_dataset)[grepl("^[^|]+\\|[0-9]+$", names(combined_dataset))]
  leading_cols <- c(
    feature_type_col,
    "Viewer_ID",
    "protein_id",
    "proteoform_id",
    "Accession",
    "Uniprot_ID",
    "Gene",
    "Protein name",
    "Pred. Protein MW [kDa]",
    "Peak",
    "log2FC",
    "adjusted p-value",
    "CaspSites_or_Degrabase_Cleavage_Sites",
    "CaspSites_or_Degrabase_Cleavage_Datasets"
  )
  keep_cols <- c(leading_cols[leading_cols %in% names(combined_dataset)], profile_cols)

  combined_dataset[, ..keep_cols]
}

write_viewer_exports <- function(cfg,
                                 peptide_traces_list,
                                 proteoform_traces_list = NULL,
                                 protein_traces_list = NULL,
                                 protein_annotation = NULL,
                                 differential_abundance = NULL) {
  if (!requireNamespace("readr", quietly = TRUE) || !requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Packages `readr` and `jsonlite` are required to write viewer exports.")
  }

  viewer_cfg <- cfg$viewer %||% list()

  if (!isTRUE(viewer_cfg$enabled %||% TRUE)) {
    return(NULL)
  }

  root_dir <- cfg$root_dir %||% getwd()
  output_dir <- viewer_cfg$output_dir %||% file.path(root_dir, "data/output/viewer")

  if (!grepl("^([A-Za-z]:|/)", output_dir)) {
    output_dir <- file.path(root_dir, output_dir)
  }

  output_subdir <- viewer_cfg$output_subdir %||% NULL
  if (!is.null(output_subdir) && nzchar(output_subdir)) {
    output_dir <- file.path(output_dir, output_subdir)
  }

  ensure_dir_path(output_dir)

  viewer_prefix_raw <-
    viewer_cfg$prefix %||%
    viewer_cfg$output_prefix %||%
    cfg$project$prefix %||%
    cfg$project$id %||%
    "pipeline"

  viewer_prefix_norm <- tolower(gsub("[^A-Za-z0-9]+", "_", as.character(viewer_prefix_raw)))
  viewer_prefix_norm <- gsub("^_+|_+$", "", viewer_prefix_norm)

  if (!nzchar(viewer_prefix_norm)) {
    viewer_prefix_norm <- "pipeline"
  }

  viewer_prefix_df <- if (startsWith(viewer_prefix_norm, "df_")) viewer_prefix_norm else paste0("df_", viewer_prefix_norm)
  viewer_prefix_short <- gsub("^df_", "", viewer_prefix_df)
  viewer_prefix_short_upper <- toupper(viewer_prefix_short)
  export_tag <- format(Sys.time(), "%Y_%m_%d_%H%M%S")
  short_tag <- gsub("[^A-Za-z0-9]", "", export_tag)

  if (is.character(protein_annotation) && length(protein_annotation) == 1) {
    protein_annotation <- load_protein_annotation(protein_annotation)
  }

  protein_only <- identical(cfg$data_viewer$entity_level, "protein")

  if (protein_only) {
    proteoform_traces_list <- protein_traces_list
  } else if (is.null(proteoform_traces_list)) {
    proteoform_traces_list <- derive_proteoform_traces_list(peptide_traces_list, group_col = "proteoform_id")
  }
  if (is.null(protein_traces_list)) {
    protein_traces_list <- derive_proteoform_traces_list(peptide_traces_list, group_col = "protein_id")
  }

  if (protein_only) proteoform_traces_list <- protein_traces_list

  peptide_dataset <- build_viewer_table(
    traces_list = peptide_traces_list,
    id_kind = "peptide",
    protein_annotation = protein_annotation
  )
  proteoform_dataset <- build_viewer_table(
    traces_list = proteoform_traces_list,
    id_kind = if (protein_only) "protein" else "proteoform",
    protein_annotation = protein_annotation
  )
  protein_dataset <- build_viewer_table(
    traces_list = protein_traces_list,
    id_kind = "protein",
    protein_annotation = protein_annotation
  )

  merged_da <- merge_differential_abundance_summary(proteoform_dataset, differential_abundance)
  proteoform_dataset_merged <- merged_da$dataset

  peptide_profile_cols <- names(peptide_dataset)[grepl("^[^|]+\\|[0-9]+$", names(peptide_dataset))]
  proteoform_profile_cols <- names(proteoform_dataset_merged)[grepl("^[^|]+\\|[0-9]+$", names(proteoform_dataset_merged))]

  mw_descending <- isTRUE(viewer_cfg$metadata$mw_descending_left_to_right %||% TRUE)
  peptide_mw <- build_mw_vector_for_columns(peptide_profile_cols, extract_mw_map(peptide_traces_list), mw_descending)
  proteoform_mw <- build_mw_vector_for_columns(proteoform_profile_cols, extract_mw_map(proteoform_traces_list), mw_descending)

  combined_dataset <- if (isTRUE(viewer_cfg$write_combined_table %||% TRUE)) {
    build_combined_viewer_table(
      peptide_dataset,
      proteoform_dataset_merged,
      cfg,
      protein_dataset = protein_dataset
    )
  } else {
    NULL
  }

  replicate_fraction_counts <- setNames(
    vapply(names(peptide_traces_list), function(sample_name) {
      traces_dt <- as.data.table(peptide_traces_list[[sample_name]]$traces)
      length(setdiff(names(traces_dt), "id"))
    }, FUN.VALUE = integer(1)),
    names(peptide_traces_list)
  )

  fraction_counts_unique <- sort(unique(as.integer(replicate_fraction_counts)))
  final_n_fractions <- if (length(fraction_counts_unique) == 1) fraction_counts_unique[[1]] else NA_integer_
  fractions_per_replicate <- as.list(replicate_fraction_counts)
  fractions_per_replicate_text <- paste(
    paste0(names(replicate_fraction_counts), "=", as.integer(replicate_fraction_counts)),
    collapse = "; "
  )

  viewer_meta_cfg <- viewer_cfg$metadata %||% list()
  project_name <- as.character(cfg$project$name %||% cfg$project$id %||% viewer_prefix_short_upper)
  project_species <- as.character(cfg$project$species %||% viewer_meta_cfg$species %||% "not specified")
  version_value <- as.character(viewer_meta_cfg$version %||% cfg$project$version %||% cfg$version %||% "v1.0")
  meta_legend <- as.character(viewer_meta_cfg$legend %||% "MS intensity per gel slice versus slice number.")

  default_colors <- c(
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
    "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"
  )
  meta_colors <- as_char_vec(viewer_meta_cfg$colors, default_colors)
  meta_lines <- as_char_vec(viewer_meta_cfg$lines, c("solid", "dot", "solid", "dot"))
  meta_widths <- as_num_vec(viewer_meta_cfg$widths, c(1, 1, 1, 1))

  profile_condition_labels <- unique(sub("\\|.*$", "", proteoform_profile_cols))
  profile_condition_labels <- profile_condition_labels[nzchar(profile_condition_labels)]
  n_profile_conditions <- length(profile_condition_labels)

  meta_colors_out <- as.character(expand_style(meta_colors, n_profile_conditions, "#1f77b4"))
  meta_lines_out <- as.character(expand_style(meta_lines, n_profile_conditions, "solid"))
  meta_widths_out <- as.numeric(expand_style(meta_widths, n_profile_conditions, 1))

  peptide_short <- as.character(
    viewer_meta_cfg$peptide$short %||%
      paste0(viewer_prefix_short_upper, "_", viewer_cfg$metadata_short_suffix_peptide %||% "ccprofiler_peptide")
  )
  proteoform_short <- as.character(
    viewer_meta_cfg$proteoform$short %||%
      paste0(viewer_prefix_short_upper, "_", viewer_cfg$metadata_short_suffix_proteoform %||% "ccprofiler_proteoform")
  )

  compiled_comments_core <- paste_nonempty(
    paste0("Standardized CCprofiler-based workflow export for ", project_name, "."),
    paste0("Species: ", project_species, "."),
    as.character(viewer_meta_cfg$comments %||% character(0)),
    if (!is.na(final_n_fractions)) {
      paste0("Fractions per replicate: ", final_n_fractions, ".")
    } else {
      paste0("Fractions per replicate: ", fractions_per_replicate_text, ".")
    },
    paste0("Version: ", version_value, ".")
  )

  peptide_comments <- paste_nonempty(
    compiled_comments_core,
    as.character(viewer_meta_cfg$peptide$comments %||% "Peptide-level profiles exported from tracesList outputs.")
  )
  proteoform_comments <- paste_nonempty(
    compiled_comments_core,
    as.character(viewer_meta_cfg$proteoform$comments %||% "Proteoform-level representative profiles exported from tracesList outputs.")
  )

  use_short_filenames <- isTRUE(viewer_cfg$short_filenames %||% TRUE)
  if (use_short_filenames) {
    peptide_tsv <- file.path(output_dir, paste0(viewer_prefix_df, "_pep_profiles_", export_tag, ".tsv"))
    proteoform_tsv <- file.path(output_dir, paste0(viewer_prefix_df, "_proteo_profiles_", export_tag, ".tsv"))
    combined_tsv <- file.path(output_dir, paste0(viewer_prefix_df, "_combined_profiles_", export_tag, ".tsv"))
    peptide_json <- file.path(output_dir, paste0(viewer_prefix_short, "_pep_meta_", export_tag, ".json"))
    proteoform_json <- file.path(output_dir, paste0(viewer_prefix_short, "_proteo_meta_", export_tag, ".json"))
    combined_json <- file.path(output_dir, paste0(viewer_prefix_short, "_combined_meta_", export_tag, ".json"))
  } else {
    peptide_tsv <- file.path(output_dir, paste0(viewer_prefix_df, "_ccprofiler_peptide_profiles_for_viewer_", export_tag, ".tsv"))
    proteoform_tsv <- file.path(output_dir, paste0(viewer_prefix_df, "_ccprofiler_proteoform_profiles_for_viewer_", export_tag, ".tsv"))
    combined_tsv <- file.path(output_dir, paste0(viewer_prefix_df, "_ccprofiler_combined_peptide_protein_proteoform_profiles_for_viewer_", export_tag, ".tsv"))
    peptide_json <- file.path(output_dir, paste0(viewer_prefix_short, "_ccprofiler_peptide_metadata_", export_tag, ".json"))
    proteoform_json <- file.path(output_dir, paste0(viewer_prefix_short, "_ccprofiler_proteoform_metadata_", export_tag, ".json"))
    combined_json <- file.path(output_dir, paste0(viewer_prefix_short, "_ccprofiler_combined_metadata_", export_tag, ".json"))
  }

  readr::write_tsv(as.data.frame(peptide_dataset), peptide_tsv)
  readr::write_tsv(as.data.frame(proteoform_dataset_merged), proteoform_tsv)
  if (!is.null(combined_dataset)) {
    readr::write_tsv(as.data.frame(combined_dataset), combined_tsv)
  }

  peptide_metadata <- list(
    MAINTITLE = as.character(viewer_meta_cfg$peptide$maintitle %||% "CCprofiler peptide-level complexome export"),
    File = basename(peptide_tsv),
    SHORT = paste0(peptide_short, "_", short_tag),
    COMMENTS = peptide_comments,
    LEGEND = meta_legend,
    VERSION = version_value,
    CREATION_DATE = as.character(Sys.Date()),
    CREATION_TIME = as.character(Sys.time()),
    SPECIES = project_species,
    PIPELINE = project_name,
    N_PEPTIDES = count_unique_non_missing(peptide_dataset$Viewer_ID),
    N_ROWS = nrow(peptide_dataset),
    N_FRACTIONS = final_n_fractions,
    N_FRACTIONS_PER_REPLICATE = fractions_per_replicate,
    COLORS = meta_colors_out,
    LINES = meta_lines_out,
    WIDTHS = meta_widths_out,
    MW = peptide_mw,
    MW_CALIBRATION = list(range_kda = mw_range_text(peptide_mw))
  )

  proteoform_metadata <- list(
    MAINTITLE = as.character(viewer_meta_cfg$proteoform$maintitle %||% "CCprofiler proteoform-level complexome export"),
    File = basename(proteoform_tsv),
    SHORT = paste0(proteoform_short, "_", short_tag),
    COMMENTS = proteoform_comments,
    LEGEND = meta_legend,
    VERSION = version_value,
    CREATION_DATE = as.character(Sys.Date()),
    CREATION_TIME = as.character(Sys.time()),
    SPECIES = project_species,
    PIPELINE = project_name,
    N_PROTEINS = count_unique_non_missing(proteoform_dataset_merged$Viewer_ID),
    N_ROWS = nrow(proteoform_dataset_merged),
    N_FRACTIONS = final_n_fractions,
    N_FRACTIONS_PER_REPLICATE = fractions_per_replicate,
    DA_MERGED = isTRUE(merged_da$merged),
    COLORS = meta_colors_out,
    LINES = meta_lines_out,
    WIDTHS = meta_widths_out,
    MW = proteoform_mw,
    MW_CALIBRATION = list(range_kda = mw_range_text(proteoform_mw))
  )

  jsonlite::write_json(peptide_metadata, peptide_json, pretty = TRUE, auto_unbox = TRUE)
  jsonlite::write_json(proteoform_metadata, proteoform_json, pretty = TRUE, auto_unbox = TRUE)

  combined_outputs <- NULL
  if (!is.null(combined_dataset)) {
    combined_metadata <- list(
      MAINTITLE = paste0(proteoform_metadata$MAINTITLE, " (combined peptide/proteoform summary)"),
      File = basename(combined_tsv),
      SHORT = paste0(viewer_prefix_short_upper, "_ccprofiler_combined_", short_tag),
      COMMENTS = paste_nonempty(
        compiled_comments_core,
        paste0("Combined table rows: ", nrow(combined_dataset), ".")
      ),
      LEGEND = meta_legend,
      VERSION = version_value,
      CREATION_DATE = as.character(Sys.Date()),
      CREATION_TIME = as.character(Sys.time()),
      SPECIES = project_species,
      PIPELINE = project_name,
      N_COMBINED_ROWS = nrow(combined_dataset),
      N_FRACTIONS = final_n_fractions,
      N_FRACTIONS_PER_REPLICATE = fractions_per_replicate,
      DA_MERGED = isTRUE(merged_da$merged),
      FEATURE_TYPE_COLUMN = viewer_cfg$combined_feature_type_column %||% "feature_type",
      COLORS = meta_colors_out,
      LINES = meta_lines_out,
      WIDTHS = meta_widths_out,
      MW = proteoform_mw,
      MW_CALIBRATION = list(range_kda = mw_range_text(proteoform_mw))
    )

    jsonlite::write_json(combined_metadata, combined_json, pretty = TRUE, auto_unbox = TRUE)
    combined_outputs <- list(tsv = combined_tsv, json = combined_json, data = combined_dataset, metadata = combined_metadata)
  }

  list(
    peptide = list(
      tsv = peptide_tsv,
      json = peptide_json,
      data = peptide_dataset,
      metadata = peptide_metadata,
      validation = validate_viewer_export_table(peptide_dataset, peptide_mw, name = "peptide")
    ),
    proteoform = list(
      tsv = proteoform_tsv,
      json = proteoform_json,
      data = proteoform_dataset_merged,
      metadata = proteoform_metadata,
      validation = validate_viewer_export_table(proteoform_dataset_merged, proteoform_mw, name = "proteoform")
    ),
    combined = combined_outputs
  )
}

prepared_data_contracts <- function() {
  list(
    standardized_search_table = standardized_search_required_columns(),
    pcp_data_for_ccprofiler = c("protein_id", "peptide_id", "filename", "intensity"),
    trace_annotation_enriched = trace_annotation_required_columns(),
    fraction_annotation_standardized = c(
      "filename", "fraction_number", "condition", "replicate", "sample",
      "raw_fraction_id", "standardized_fraction_id", "raw_fraction_number",
      "standardized_fraction_number"
    ),
    prepared_data_bundle = c(
      "pcp_data", "trace_annotation", "fraction_annotation",
      "standardized_search_table", "config_used", "provenance",
      "contract_version", "cache"
    )
  )
}

validate_prepared_data_contract <- function(object, contract_name) {
  contracts <- prepared_data_contracts()
  if (!contract_name %in% names(contracts)) {
    stop("Unknown prepared-data contract: ", contract_name)
  }

  required <- contracts[[contract_name]]
  available <- if (is.list(object) && !data.table::is.data.table(object) && !is.data.frame(object)) {
    names(object)
  } else {
    names(object)
  }

  data.table::data.table(
    contract = contract_name,
    required_column = required,
    present = required %in% available
  )
}

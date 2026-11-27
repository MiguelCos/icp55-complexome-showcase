suppressPackageStartupMessages({
  library(data.table)
})

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(x, y) {
    if (is.null(x)) y else x
  }
}

interaction_default_config <- function() {
  list(
    enabled = TRUE,
    entity_level = "proteoform",
    feature_artifact = "filtered_proteoform_features",
    traces_artifact = "proteoform_traces",
    output_dir = "data/output/interaction_scoring",
    peak_tolerance_slices = 2,
    correlation_window_slices = 12,
    mw_relative_tolerance_at_2sd = 0.5,
    stoich_log2_tolerance_at_2sd = 2,
    peak_shape_log2_tolerance_at_2sd = 2,
    global_profile_correlation = list(
      enabled = TRUE,
      smoothing_sigma = 1.25,
      min_correlation_hint = 0.65
    ),
    weights = list(
      peak_position = 0.25,
      local_correlation = 0.40,
      global_correlation = 0.35,
      peak_shape = 0.10,
      mw_consistency = 0.25,
      stoichiometry = 0.10
    ),
    min_interaction_score = 0,
    max_pairs = 1000000,
    exclude_same_protein = TRUE,
    exclude_decoys = TRUE,
    proteoform_feature_handling = list(
      shared_feature_policy = "collapse_to_protein",
      allow_shared_feature_splitting = FALSE,
      keep_shared_features_as_protein_evidence = TRUE
    ),
    network_proteoform_entity_filter = list(
      enabled = TRUE,
      temporary_downstream_override = TRUE,
      minor_relative_intensity_fraction = 0.05,
      min_minor_semi_specific_peptides = 1,
      min_minor_phosphopeptides = 1,
      protect_phosphopeptide_supported_entities = TRUE,
      collapse_protein_if_minor_without_support = TRUE
    ),
    low_peptide_profile_rescue = list(
      enabled = TRUE,
      entity_scope = "protein",
      min_peptides = 1,
      max_peptides = 2,
      require_no_existing_feature = TRUE,
      min_nonzero_fractions = 10,
      min_peakiness = 3,
      max_peak_width_slices = 36,
      min_local_signal_fraction = 0.25,
      boundary_height_fraction = 0.25,
      min_apex_height = 0,
      min_total_area = 0
    ),
    candidate_complex_grouping = list(
      enabled = TRUE,
      connected_components = list(
        enabled = TRUE,
        min_interaction_score = 0.85,
        peak_window_slices = 2,
        min_entities = 3,
        min_edges = 2
      ),
      hub_neighborhoods = list(
        enabled = TRUE,
        min_interaction_score = 0.85,
        peak_window_slices = 2,
        min_entities = 3,
        min_edges = 2,
        min_neighbors = 2,
        max_neighborhoods = 500,
        collapse_duplicate_members = TRUE
      ),
      biological_qc = list(
        enabled = TRUE,
        go_semantic_similarity = list(
          enabled = FALSE,
          method = "go_term_jaccard",
          threshold = 0.8,
          min_annotated_members = 2,
          annotation_file = NULL,
          id_column = NULL,
          gene_column = NULL,
          go_columns = NULL,
          use_go_ancestors_if_available = TRUE,
          orgdb_package = NULL,
          keytype = "GID",
          ontologies = c("BP", "MF"),
          measure = "Wang",
          combine = "BMA",
          ontology_combine = "max",
          fallback_to_go_term_jaccard = TRUE,
          baseline_from_known_complexes = list(
            enabled = FALSE,
            reference_file = NULL,
            statistic = "quantile",
            quantile = 0.25,
            min_pairwise_scores = 10
          )
        ),
        known_complex_overlap = list(
          enabled = TRUE,
          reference_file = NULL,
          min_reference_members = 2,
          min_jaccard_to_flag = 0.2,
          top_n_per_complex = 5
        )
      ),
      max_stoichiometry_integer = 12
    )
  )
}

interaction_cfg <- function(cfg) {
  defaults <- interaction_default_config()
  user_cfg <- cfg$interaction_scoring %||% list()
  if (exists("merge_recursive", mode = "function")) {
    merge_recursive(defaults, user_cfg)
  } else {
    utils::modifyList(defaults, user_cfg)
  }
}

interaction_output_dir <- function(cfg, params = interaction_cfg(cfg)) {
  out <- params$output_dir %||% file.path("data", "output", "interaction_scoring")
  if (grepl("^([A-Za-z]:|/)", out)) {
    normalizePath(out, winslash = "/", mustWork = FALSE)
  } else {
    base_dir <- cfg$root_dir %||% cfg$config_dir %||% dirname(cfg$config_path %||% getwd())
    normalizePath(file.path(base_dir, out), winslash = "/", mustWork = FALSE)
  }
}

interaction_artifact_path <- function(cfg, artifact_key, explicit_path = NULL, must_exist = TRUE) {
  path <- explicit_path
  if (is.null(path) && exists("artifact_file", mode = "function")) {
    path <- artifact_file(cfg, artifact_key, must_exist = FALSE)
  }
  if (is.null(path) || !nzchar(path)) {
    stop("No artifact path configured for interaction scoring artifact: ", artifact_key)
  }
  path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  if (isTRUE(must_exist) && !file.exists(path)) {
    stop("Required interaction scoring artifact not found: ", path)
  }
  path
}

interaction_safe_numeric <- function(x) {
  suppressWarnings(as.numeric(x))
}

interaction_first_non_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 1) {
    return(NA)
  }
  x[[1]]
}

interaction_collapse_unique <- function(x, sep = ";") {
  x <- unique(as.character(x))
  x <- x[!is.na(x) & nzchar(x)]
  paste(sort(x), collapse = sep)
}

interaction_feature_entity_id <- function(feature_row_id, entity_id) {
  paste(as.character(feature_row_id), as.character(entity_id), sep = "||")
}

interaction_clean_proteoform_ids <- function(proteoform_ids, protein_id) {
  ids <- trimws(unlist(strsplit(as.character(proteoform_ids %||% ""), ";", fixed = TRUE), use.names = FALSE))
  ids <- ids[!is.na(ids) & nzchar(ids) & !grepl("_0$", ids)]
  if (length(ids) < 1) {
    ids <- as.character(protein_id)
  }
  unique(ids)
}

interaction_is_specific_proteoform_id <- function(entity_id, protein_id) {
  entity_id <- as.character(entity_id)
  protein_id <- as.character(protein_id)
  !is.na(entity_id) & nzchar(entity_id) &
    !is.na(protein_id) & nzchar(protein_id) &
    entity_id != protein_id
}

interaction_feature_resolution_class <- function(entity_id, protein_id, n_proteoform_ids) {
  ifelse(
    is.finite(n_proteoform_ids) & n_proteoform_ids > 1,
    "shared_proteoform_feature",
    ifelse(
      is.finite(n_proteoform_ids) & n_proteoform_ids == 1 &
        interaction_is_specific_proteoform_id(entity_id, protein_id),
      "proteoform_specific_feature",
      "protein_feature"
    )
  )
}

interaction_is_decoy <- function(x) {
  x <- toupper(as.character(x))
  grepl("^(DECOY|REV_|REVERSE_)", x)
}

interaction_is_semi_specific <- function(dt) {
  dt <- as.data.table(dt)
  out <- rep(FALSE, nrow(dt))
  if ("is_semi_specific" %in% names(dt)) {
    out <- out | tolower(as.character(dt$is_semi_specific)) %in% c("true", "1", "yes")
  }
  if ("cleavage_specificity_class" %in% names(dt)) {
    out <- out | grepl("semi", tolower(as.character(dt$cleavage_specificity_class)), fixed = TRUE)
  }
  if ("semi_specific_side" %in% names(dt)) {
    side <- tolower(as.character(dt$semi_specific_side))
    out <- out | (!is.na(side) & nzchar(side) & !side %in% c("none", "unknown"))
  }
  out
}

interaction_is_phosphorylated <- function(dt) {
  dt <- as.data.table(dt)
  out <- rep(FALSE, nrow(dt))
  if ('has_phosphorylation' %in% names(dt)) {
    out <- out | tolower(as.character(dt$has_phosphorylation)) %in% c('true', '1', 'yes')
  }
  for (col in intersect(c('identified_ptm_summary', 'modified_sequence', 'peptide_id'), names(dt))) {
    out <- out | grepl('phosph|unimod:21', as.character(dt[[col]]), ignore.case = TRUE)
  }
  out
}

interaction_entity_metadata_from_traces <- function(traces_list, entity_level = "proteoform") {
  if (!inherits(traces_list, "tracesList")) {
    traces_list <- structure(list(sample = traces_list), class = "tracesList")
  }

  ann_list <- lapply(names(traces_list), function(sample_name) {
    ann <- as.data.table(traces_list[[sample_name]]$trace_annotation)
    if (!"protein_id" %in% names(ann)) {
      return(data.table())
    }
    if (!"proteoform_id" %in% names(ann)) {
      ann[, proteoform_id := as.character(protein_id)]
    }
    ann[, sample := sample_name]
    ann
  })
  ann <- rbindlist(ann_list, fill = TRUE)
  if (nrow(ann) < 1) {
    return(data.table(
      protein_id = character(),
      entity_id = character(),
      protein_n_called_proteoforms = integer(),
      protein_n_candidate_proteoforms = integer(),
      protein_n_quantifiable_proteoforms = integer(),
      protein_has_multiple_proteoforms = logical(),
      protein_has_low_abundance_proteoform = logical(),
      protein_has_semi_specific_peptide = logical(),
      entity_has_semi_specific_peptide = logical(),
      entity_n_semi_specific_peptides = integer(),
      entity_has_phosphopeptide = logical(),
      entity_n_phosphopeptides = integer(),
      entity_proteoform_relevance_class = character()
    ))
  }

  entity_col <- if (identical(entity_level, "proteoform") && "proteoform_id" %in% names(ann)) "proteoform_id" else "protein_id"
  ann[, entity_id := as.character(get(entity_col))]
  ann <- ann[!is.na(entity_id) & nzchar(entity_id) & !grepl("_0$", entity_id)]
  ann[, protein_id := as.character(protein_id)]
  if (!"gene_name" %in% names(ann)) ann[, gene_name := NA_character_]
  if (!"peptide_id" %in% names(ann)) ann[, peptide_id := NA_character_]
  if (!"peptide_sequence" %in% names(ann)) ann[, peptide_sequence := NA_character_]
  ann[, is_semi_specific_entity_row := interaction_is_semi_specific(.SD)]
  ann[, is_phosphorylated_entity_row := interaction_is_phosphorylated(.SD)]
  ann[, aggregated_semi_specific_peptide_count := if ("proteoform_n_semi_specific_peptides" %in% names(ann)) {
    as.integer(interaction_safe_numeric(proteoform_n_semi_specific_peptides))
  } else {
    0L
  }]
  ann[, aggregated_phosphopeptide_count := if ("proteoform_n_phosphopeptides" %in% names(ann)) {
    as.integer(interaction_safe_numeric(proteoform_n_phosphopeptides))
  } else {
    0L
  }]
  ann[is.na(aggregated_semi_specific_peptide_count), aggregated_semi_specific_peptide_count := 0L]
  ann[is.na(aggregated_phosphopeptide_count), aggregated_phosphopeptide_count := 0L]

  protein_meta <- ann[, .(
    protein_n_called_proteoforms = uniqueN(entity_id),
    protein_called_proteoform_ids = interaction_collapse_unique(entity_id),
    protein_has_multiple_proteoforms = uniqueN(entity_id) > 1,
    protein_has_semi_specific_peptide = any(is_semi_specific_entity_row, na.rm = TRUE),
    protein_n_candidate_proteoforms = {
      if (!"protein_n_candidate_proteoforms" %in% names(.SD)) NA_integer_ else {
        value <- interaction_safe_numeric(protein_n_candidate_proteoforms)
        value <- value[is.finite(value)]
        if (length(value) < 1) NA_integer_ else as.integer(max(value, na.rm = TRUE))
      }
    },
    protein_n_quantifiable_proteoforms = {
      if (!"protein_n_quantifiable_proteoforms_after_filter" %in% names(.SD) &&
          !"protein_n_quantifiable_proteoforms" %in% names(.SD)) {
        NA_integer_
      } else {
        col <- if ("protein_n_quantifiable_proteoforms_after_filter" %in% names(.SD)) {
          protein_n_quantifiable_proteoforms_after_filter
        } else {
          protein_n_quantifiable_proteoforms
        }
        value <- interaction_safe_numeric(col)
        value <- value[is.finite(value)]
        if (length(value) < 1) NA_integer_ else as.integer(max(value, na.rm = TRUE))
      }
    },
    protein_quantifiable_proteoform_ids = {
      if ("protein_quantifiable_proteoform_ids_after_filter" %in% names(.SD)) {
        interaction_collapse_unique(protein_quantifiable_proteoform_ids_after_filter)
      } else if ("protein_quantifiable_proteoform_ids" %in% names(.SD)) {
        interaction_collapse_unique(protein_quantifiable_proteoform_ids)
      } else {
        NA_character_
      }
    },
    protein_has_low_abundance_proteoform = {
      if (!"protein_has_low_abundance_proteoform" %in% names(.SD)) FALSE else {
        any(tolower(as.character(protein_has_low_abundance_proteoform)) %in% c("true", "1", "yes"), na.rm = TRUE)
      }
    }
  ), by = protein_id]

  entity_meta <- ann[, .(
    gene_name = as.character(interaction_first_non_na(gene_name)),
    entity_has_semi_specific_peptide = any(is_semi_specific_entity_row, na.rm = TRUE) ||
      any(aggregated_semi_specific_peptide_count > 0L, na.rm = TRUE),
    entity_n_semi_specific_peptides = max(
      uniqueN(peptide_id[is_semi_specific_entity_row & !is.na(peptide_id) & nzchar(peptide_id)]),
      aggregated_semi_specific_peptide_count,
      na.rm = TRUE
    ),
    entity_has_phosphopeptide = any(is_phosphorylated_entity_row, na.rm = TRUE) ||
      any(aggregated_phosphopeptide_count > 0L, na.rm = TRUE),
    entity_n_phosphopeptides = max(
      uniqueN(peptide_id[is_phosphorylated_entity_row & !is.na(peptide_id) & nzchar(peptide_id)]),
      aggregated_phosphopeptide_count,
      na.rm = TRUE
    ),
    entity_n_peptides = uniqueN(peptide_id[!is.na(peptide_id) & nzchar(peptide_id)]),
    entity_semi_specific_peptides = interaction_collapse_unique(peptide_sequence[is_semi_specific_entity_row]),
    entity_phosphopeptides = interaction_collapse_unique(peptide_id[is_phosphorylated_entity_row]),
    entity_proteoform_id_original = if ("proteoform_id_original" %in% names(.SD)) interaction_collapse_unique(proteoform_id_original) else NA_character_,
    entity_proteoform_relevance_class = if ("proteoform_relevance_class" %in% names(.SD)) interaction_collapse_unique(proteoform_relevance_class) else NA_character_,
    entity_proteoform_relevance_action = if ("proteoform_relevance_action" %in% names(.SD)) interaction_collapse_unique(proteoform_relevance_action) else NA_character_,
    entity_proteoform_relevance_reason = if ("proteoform_relevance_reason" %in% names(.SD)) interaction_collapse_unique(proteoform_relevance_reason) else NA_character_,
    entity_proteoform_intensity_fraction = if ("proteoform_intensity_fraction" %in% names(.SD)) {
      value <- interaction_safe_numeric(proteoform_intensity_fraction)
      value <- value[is.finite(value)]
      if (length(value) < 1) NA_real_ else max(value, na.rm = TRUE)
    } else NA_real_,
    entity_proteoform_total_intensity = if ("proteoform_total_intensity" %in% names(.SD)) {
      value <- interaction_safe_numeric(proteoform_total_intensity)
      value <- value[is.finite(value)]
      if (length(value) < 1) NA_real_ else max(value, na.rm = TRUE)
    } else NA_real_,
    entity_protein_total_intensity = if ("protein_total_intensity" %in% names(.SD)) {
      value <- interaction_safe_numeric(protein_total_intensity)
      value <- value[is.finite(value)]
      if (length(value) < 1) NA_real_ else max(value, na.rm = TRUE)
    } else NA_real_,
    entity_proteoform_quantifiable_before_collapse = if ("proteoform_quantifiable_before_collapse" %in% names(.SD)) {
      any(tolower(as.character(proteoform_quantifiable_before_collapse)) %in% c("true", "1", "yes"), na.rm = TRUE)
    } else FALSE
  ), by = .(protein_id, entity_id)]

  out <- merge(entity_meta, protein_meta, by = "protein_id", all.x = TRUE, sort = FALSE)
  out[]
}

interaction_add_entity_metadata_defaults <- function(dt) {
  dt <- as.data.table(dt)
  logical_cols <- c(
    "protein_has_multiple_proteoforms",
    "protein_has_low_abundance_proteoform",
    "protein_has_semi_specific_peptide",
    "entity_has_semi_specific_peptide",
    'entity_has_phosphopeptide',
    "entity_proteoform_quantifiable_before_collapse"
  )
  integer_cols <- c(
    "protein_n_called_proteoforms",
    "protein_n_candidate_proteoforms",
    "protein_n_quantifiable_proteoforms",
    "entity_n_semi_specific_peptides",
    'entity_n_phosphopeptides',
    "entity_n_peptides"
  )
  numeric_cols <- c(
    "entity_proteoform_intensity_fraction",
    "entity_proteoform_total_intensity",
    "entity_protein_total_intensity"
  )
  character_cols <- c(
    "protein_called_proteoform_ids",
    "protein_quantifiable_proteoform_ids",
    "entity_semi_specific_peptides",
    'entity_phosphopeptides',
    "entity_proteoform_id_original",
    "entity_proteoform_relevance_class",
    "entity_proteoform_relevance_action",
    "entity_proteoform_relevance_reason"
  )

  for (suffix in c("", "_b")) {
    for (col in paste0(logical_cols, suffix)) {
      if (!col %in% names(dt)) {
        dt[, (col) := FALSE]
      } else {
        dt[, (col) := tolower(as.character(get(col))) %in% c("true", "1", "yes")]
      }
      dt[is.na(get(col)), (col) := FALSE]
    }
    for (col in paste0(integer_cols, suffix)) {
      if (!col %in% names(dt)) {
        dt[, (col) := NA_integer_]
      } else {
        dt[, (col) := as.integer(interaction_safe_numeric(get(col)))]
      }
    }
    for (col in paste0(numeric_cols, suffix)) {
      if (!col %in% names(dt)) {
        dt[, (col) := NA_real_]
      } else {
        dt[, (col) := interaction_safe_numeric(get(col))]
      }
    }
    for (col in paste0(character_cols, suffix)) {
      if (!col %in% names(dt)) {
        dt[, (col) := NA_character_]
      } else {
        dt[, (col) := as.character(get(col))]
      }
    }
  }
  dt[]
}

interaction_low_support_minor_protein_table <- function(entity_metadata,
                                                        filter_cfg = interaction_default_config()$network_proteoform_entity_filter) {
  meta <- copy(as.data.table(entity_metadata %||% data.table()))
  filter_cfg <- utils::modifyList(
    interaction_default_config()$network_proteoform_entity_filter,
    filter_cfg %||% list()
  )
  if (!isTRUE(filter_cfg$enabled %||% TRUE) ||
      !isTRUE(filter_cfg$collapse_protein_if_minor_without_support %||% TRUE) ||
      nrow(meta) < 1 ||
      !all(c("protein_id", "entity_id") %in% names(meta))) {
    return(data.table(
      protein_id = character(),
      network_collapse_to_protein = logical(),
      network_collapse_reason = character(),
      network_collapse_minor_entities = character()
    ))
  }

  for (col in c("entity_proteoform_intensity_fraction", "entity_n_semi_specific_peptides", "entity_n_phosphopeptides")) {
    if (!col %in% names(meta)) {
      meta[, (col) := NA_real_]
    }
  }
  if (!"entity_has_semi_specific_peptide" %in% names(meta)) {
    meta[, entity_has_semi_specific_peptide := FALSE]
  }
  if (!'entity_has_phosphopeptide' %in% names(meta)) {
    meta[, entity_has_phosphopeptide := FALSE]
  }

  meta[, protein_id := as.character(protein_id)]
  meta[, entity_id := as.character(entity_id)]
  meta <- meta[!is.na(protein_id) & nzchar(protein_id)]
  meta[, is_candidate_proteoform_entity := !is.na(entity_id) & nzchar(entity_id) & entity_id != protein_id & !grepl("_0$", entity_id)]

  threshold <- suppressWarnings(as.numeric(filter_cfg$minor_relative_intensity_fraction %||% 0.05))
  if (!is.finite(threshold)) threshold <- 0.05
  min_semi <- suppressWarnings(as.integer(filter_cfg$min_minor_semi_specific_peptides %||% 1L))
  if (!is.finite(min_semi)) min_semi <- 1L
  min_phospho <- suppressWarnings(as.integer(filter_cfg$min_minor_phosphopeptides %||% 1L))
  if (!is.finite(min_phospho)) min_phospho <- 1L
  meta[, has_phosphopeptide_support := isTRUE(filter_cfg$protect_phosphopeptide_supported_entities %||% TRUE) &
    (tolower(as.character(entity_has_phosphopeptide)) %in% c('true', '1', 'yes') |
       (is.finite(interaction_safe_numeric(entity_n_phosphopeptides)) &
          interaction_safe_numeric(entity_n_phosphopeptides) >= min_phospho))]

  meta[, minor_without_support := is_candidate_proteoform_entity &
    is.finite(interaction_safe_numeric(entity_proteoform_intensity_fraction)) &
    interaction_safe_numeric(entity_proteoform_intensity_fraction) < threshold &
    !(tolower(as.character(entity_has_semi_specific_peptide)) %in% c("true", "1", "yes")) &
    (!is.finite(interaction_safe_numeric(entity_n_semi_specific_peptides)) |
       interaction_safe_numeric(entity_n_semi_specific_peptides) < min_semi) &
    !has_phosphopeptide_support]

  meta[, n_candidate_proteoform_entities_for_network := sum(is_candidate_proteoform_entity, na.rm = TRUE), by = protein_id]

  out <- meta[minor_without_support %in% TRUE & n_candidate_proteoform_entities_for_network >= 2, .(
    network_collapse_to_protein = TRUE,
    network_collapse_reason = paste0(
      "minor_sibling_below_",
      format(threshold, trim = TRUE, scientific = FALSE),
      "_without_diagnostic_support"
    ),
    network_collapse_minor_entities = interaction_collapse_unique(entity_id)
  ), by = protein_id]
  unique(out, by = "protein_id")
}

interaction_apply_network_proteoform_filter <- function(feature_dt,
                                                        entity_metadata,
                                                        filter_cfg = interaction_default_config()$network_proteoform_entity_filter) {
  features <- copy(as.data.table(feature_dt))
  if (nrow(features) < 1) {
    return(features)
  }
  collapse_table <- interaction_low_support_minor_protein_table(entity_metadata, filter_cfg)
  if (nrow(collapse_table) < 1) {
    if (!"network_proteoform_filter_applied" %in% names(features)) {
      features[, network_proteoform_filter_applied := FALSE]
    }
    if (!"network_proteoform_filter_reason" %in% names(features)) {
      features[, network_proteoform_filter_reason := NA_character_]
    }
    if (!"network_minor_proteoform_entities" %in% names(features)) {
      features[, network_minor_proteoform_entities := NA_character_]
    }
    return(features)
  }

  features <- merge(features, collapse_table, by = "protein_id", all.x = TRUE, sort = FALSE)
  features[is.na(network_collapse_to_protein), network_collapse_to_protein := FALSE]
  for (col in c("entity_proteoform_relevance_class", "entity_proteoform_relevance_action", "entity_proteoform_relevance_reason")) {
    if (!col %in% names(features)) {
      features[, (col) := NA_character_]
    }
  }
  collapse_rows <- features$network_collapse_to_protein %in% TRUE &
    features$feature_resolution_class == "proteoform_specific_feature"
  if (any(collapse_rows, na.rm = TRUE)) {
    features[collapse_rows, `:=`(
      entity_id = as.character(protein_id),
      entity_profile_id = as.character(protein_id),
      feature_resolution_class = "protein_feature",
      is_proteoform_specific_feature = FALSE,
      is_shared_proteoform_feature = FALSE,
      entity_proteoform_relevance_class = "network_collapsed_to_parent_protein",
      entity_proteoform_relevance_action = "network_collapse_to_parent_low_support_minor_sibling",
      entity_proteoform_relevance_reason = network_collapse_reason
    )]
  }
  features[, `:=`(
    network_proteoform_filter_applied = network_collapse_to_protein,
    network_proteoform_filter_reason = network_collapse_reason,
    network_minor_proteoform_entities = network_collapse_minor_entities,
    network_collapse_to_protein = NULL,
    network_collapse_reason = NULL,
    network_collapse_minor_entities = NULL
  )]
  features[, feature_entity_id := interaction_feature_entity_id(feature_row_id, entity_id)]
  features[]
}

interaction_squash_merged_columns <- function(dt, cols) {
  dt <- as.data.table(dt)
  for (col in cols) {
    x_col <- paste0(col, ".x")
    y_col <- paste0(col, ".y")
    if (y_col %in% names(dt)) {
      dt[, (col) := get(y_col)]
    } else if (x_col %in% names(dt)) {
      dt[, (col) := get(x_col)]
    }
    drop_cols <- intersect(c(x_col, y_col), names(dt))
    if (length(drop_cols) > 0) {
      dt[, (drop_cols) := NULL]
    }
  }
  dt[]
}

interaction_monomer_mw_table <- function(trace_annotation) {
  ann <- as.data.table(trace_annotation)
  if (!"protein_id" %in% names(ann)) {
    return(data.table(
      protein_id = character(),
      gene_name = character(),
      protein_name = character(),
      monomer_mw_kda = numeric()
    ))
  }

  mass_col <- intersect(c("Mass.y", "Mass.x", "Mass", "monomer_mw", "monomer_mw_kda"), names(ann))[1]
  gene_col <- intersect(c("gene_name", "Gene Names (primary)", "gene_id"), names(ann))[1]
  name_col <- intersect(c("protein_name", "Protein names", "Entry Name"), names(ann))[1]

  ann[, .(
    gene_name = if (!is.na(gene_col)) as.character(interaction_first_non_na(get(gene_col))) else NA_character_,
    protein_name = if (!is.na(name_col)) as.character(interaction_first_non_na(get(name_col))) else NA_character_,
    monomer_mw_kda = {
      value <- if (!is.na(mass_col)) interaction_safe_numeric(get(mass_col)) else NA_real_
      value <- value[is.finite(value) & value > 0]
      if (length(value) < 1) {
        NA_real_
      } else {
        median(value, na.rm = TRUE) / ifelse(median(value, na.rm = TRUE) > 1000, 1000, 1)
      }
    }
  ), by = protein_id]
}

interaction_feature_table <- function(features,
                                      monomer_mw,
                                      entity_metadata = NULL,
                                      entity_level = "proteoform",
                                      exclude_decoys = TRUE,
                                      proteoform_feature_handling = interaction_default_config()$proteoform_feature_handling,
                                      network_proteoform_entity_filter = interaction_default_config()$network_proteoform_entity_filter) {
  dt <- copy(as.data.table(features))
  required <- c("protein_id", "apex", "left_pp", "right_pp", "area")
  missing <- setdiff(required, names(dt))
  if (length(missing) > 0) {
    stop("Feature table is missing required columns: ", paste(missing, collapse = ", "))
  }

  for (col in intersect(c("apex", "left_pp", "right_pp", "apex_mw", "area", "peak_corr", "qvalue", "pvalue", "coelution_score"), names(dt))) {
    dt[, (col) := interaction_safe_numeric(get(col))]
  }
  if (!"feature_detection_class" %in% names(dt)) {
    dt[, feature_detection_class := "ccprofiler_feature"]
  }
  if (!"feature_rescue_status" %in% names(dt)) {
    dt[, feature_rescue_status := NA_character_]
  }
  if (!"feature_rescue_reason" %in% names(dt)) {
    dt[, feature_rescue_reason := NA_character_]
  }

  if (isTRUE(exclude_decoys)) {
    dt <- dt[!interaction_is_decoy(protein_id)]
    if ("decoy" %in% names(dt)) {
      dt <- dt[is.na(decoy) | interaction_safe_numeric(decoy) == 0]
    }
  }

  if (!"proteoform_ids" %in% names(dt)) {
    dt[, proteoform_ids := as.character(protein_id)]
  }
  dt[, proteoform_ids := as.character(proteoform_ids)]
  dt[is.na(proteoform_ids) | !nzchar(proteoform_ids), proteoform_ids := as.character(protein_id)]

  feature_proteoform_ids <- Map(
    interaction_clean_proteoform_ids,
    dt$proteoform_ids,
    dt$protein_id
  )
  dt[, proteoform_ids := vapply(feature_proteoform_ids, interaction_collapse_unique, character(1))]
  dt[, n_proteoform_ids := lengths(feature_proteoform_ids)]

  dt[, feature_row_id := paste(
    protein_id,
    proteoform_ids,
    paste0("apex", apex),
    paste0(left_pp, "-", right_pp),
    sep = "|"
  )]

  # Distinct migration windows have stable identities when rows are reordered.
  # Exact duplicate calls represent one feature; conflicting duplicates fail.
  dt <- unique(dt)

  if (anyDuplicated(dt$feature_row_id)) {
    stop("Conflicting feature calls share a protein, group and migration window.")
  }

  proteoform_feature_handling <- utils::modifyList(
    interaction_default_config()$proteoform_feature_handling,
    proteoform_feature_handling %||% list()
  )
  shared_feature_policy <- as.character(proteoform_feature_handling$shared_feature_policy %||% "collapse_to_protein")
  allow_shared_feature_splitting <- isTRUE(proteoform_feature_handling$allow_shared_feature_splitting %||% FALSE)
  keep_shared_features_as_protein_evidence <- isTRUE(proteoform_feature_handling$keep_shared_features_as_protein_evidence %||% TRUE)

  if (identical(entity_level, "proteoform") && "proteoform_ids" %in% names(dt)) {
    if (identical(shared_feature_policy, "split") || isTRUE(allow_shared_feature_splitting)) {
      exploded <- dt[, .(
        entity_id = unlist(strsplit(as.character(proteoform_ids %||% protein_id), ";", fixed = TRUE))
      ), by = names(dt)]
      exploded[, entity_id := trimws(as.character(entity_id))]
    } else {
      exploded <- copy(dt)
      exploded[, entity_id := {
        ids <- interaction_clean_proteoform_ids(proteoform_ids, protein_id)
        if (length(ids) == 1 && interaction_is_specific_proteoform_id(ids[[1]], protein_id)) {
          ids[[1]]
        } else if (isTRUE(keep_shared_features_as_protein_evidence)) {
          as.character(protein_id)
        } else {
          NA_character_
        }
      }, by = feature_row_id]
    }
  } else {
    exploded <- copy(dt)
    exploded[, entity_id := as.character(protein_id)]
  }

  exploded <- exploded[!is.na(entity_id) & nzchar(entity_id)]
  exploded <- exploded[!grepl("_0$", entity_id)]
  exploded[, entity_level := entity_level]
  exploded[, feature_resolution_class := interaction_feature_resolution_class(entity_id, protein_id, interaction_safe_numeric(n_proteoform_ids))]
  exploded[, is_proteoform_specific_feature := feature_resolution_class == "proteoform_specific_feature"]
  exploded[, is_shared_proteoform_feature := feature_resolution_class == "shared_proteoform_feature"]
  exploded[, entity_profile_id := ifelse(
    feature_resolution_class == "proteoform_specific_feature",
    as.character(entity_id),
    as.character(protein_id)
  )]
  exploded[, feature_entity_id := interaction_feature_entity_id(feature_row_id, entity_id)]

  if ("protein_name" %in% names(exploded)) {
    setnames(exploded, "protein_name", "feature_protein_name")
  }
  if ("gene_name" %in% names(exploded)) {
    setnames(exploded, "gene_name", "feature_gene_name")
  }
  if ("monomer_mw_kda" %in% names(exploded)) {
    setnames(exploded, "monomer_mw_kda", "feature_monomer_mw_kda")
  }

  mw <- copy(as.data.table(monomer_mw))
  if (nrow(mw) > 0) {
    exploded <- merge(exploded, mw, by = "protein_id", all.x = TRUE, sort = FALSE)
  } else {
    exploded[, `:=`(gene_name = NA_character_, protein_name = NA_character_, monomer_mw_kda = NA_real_)]
  }

  entity_metadata <- copy(as.data.table(entity_metadata %||% data.table()))
  protein_metadata <- data.table()
  if (nrow(entity_metadata) > 0 && all(c("protein_id", "entity_id") %in% names(entity_metadata))) {
    protein_metadata <- unique(entity_metadata[, intersect(
      c(
        "protein_id", "protein_n_called_proteoforms", "protein_called_proteoform_ids",
        "protein_has_multiple_proteoforms", "protein_has_semi_specific_peptide",
        "protein_n_candidate_proteoforms", "protein_n_quantifiable_proteoforms",
        "protein_quantifiable_proteoform_ids", "protein_has_low_abundance_proteoform"
      ),
      names(entity_metadata)
    ), with = FALSE], by = "protein_id")
    if ("gene_name" %in% names(entity_metadata)) {
      setnames(entity_metadata, "gene_name", "entity_gene_name")
    }
    exploded <- merge(
      exploded,
      entity_metadata,
      by = c("protein_id", "entity_id"),
      all.x = TRUE,
      sort = FALSE
    )
    if ("entity_gene_name" %in% names(exploded)) {
      exploded[
        (is.na(gene_name) | !nzchar(as.character(gene_name))) &
          !is.na(entity_gene_name) & nzchar(as.character(entity_gene_name)),
        gene_name := entity_gene_name
      ]
    }
  }
  if (nrow(protein_metadata) > 0) {
    idx <- match(as.character(exploded$protein_id), as.character(protein_metadata$protein_id))
    for (col in setdiff(names(protein_metadata), "protein_id")) {
      if (!col %in% names(exploded)) {
        exploded[, (col) := protein_metadata[[col]][idx]]
      } else {
        missing_value <- is.na(exploded[[col]]) |
          (!is.logical(exploded[[col]]) & !nzchar(as.character(exploded[[col]])))
        replacement <- protein_metadata[[col]][idx]
        exploded[missing_value & !is.na(replacement), (col) := replacement[missing_value & !is.na(replacement)]]
      }
    }
  }

  exploded <- interaction_apply_network_proteoform_filter(
    exploded,
    entity_metadata = entity_metadata,
    filter_cfg = network_proteoform_entity_filter
  )

  for (col in c(
    "protein_has_multiple_proteoforms", "protein_has_semi_specific_peptide",
    "entity_has_semi_specific_peptide", "protein_has_low_abundance_proteoform",
    "entity_proteoform_quantifiable_before_collapse"
  )) {
    if (!col %in% names(exploded)) {
      exploded[, (col) := FALSE]
    }
    exploded[is.na(get(col)), (col) := FALSE]
  }
  exploded[entity_id == protein_id & feature_resolution_class != "proteoform_specific_feature", `:=`(
    entity_has_semi_specific_peptide = protein_has_semi_specific_peptide
  )]
  for (col in c(
    "protein_n_called_proteoforms", "protein_n_candidate_proteoforms",
    "protein_n_quantifiable_proteoforms", "entity_n_semi_specific_peptides",
    "entity_n_peptides"
  )) {
    if (!col %in% names(exploded)) {
      exploded[, (col) := NA_integer_]
    }
  }
  for (col in c(
    "protein_called_proteoform_ids", "protein_quantifiable_proteoform_ids",
    "entity_semi_specific_peptides", "entity_proteoform_id_original",
    "entity_proteoform_relevance_class", "entity_proteoform_relevance_action",
    "entity_proteoform_relevance_reason"
  )) {
    if (!col %in% names(exploded)) {
      exploded[, (col) := NA_character_]
    }
  }
  for (col in c(
    "entity_proteoform_intensity_fraction", "entity_proteoform_total_intensity",
    "entity_protein_total_intensity"
  )) {
    if (!col %in% names(exploded)) {
      exploded[, (col) := NA_real_]
    }
  }

  if (!"apex_mw" %in% names(exploded)) {
    exploded[, apex_mw := NA_real_]
  }

  setcolorder(
    exploded,
    intersect(
      c(
        "feature_entity_id", "feature_row_id", "entity_level", "entity_id",
        "entity_profile_id", "feature_resolution_class",
        "feature_detection_class", "feature_rescue_status", "feature_rescue_reason",
        "rescued_entity_id", "rescued_entity_scope", "rescued_entity_n_peptides",
        "rescued_profile_apex_height", "rescued_profile_total_area",
        "rescued_profile_local_area", "rescued_profile_nonzero_fractions",
        "rescued_profile_peakiness", "rescued_profile_peak_width_slices",
        "rescued_profile_local_signal_fraction",
        "is_proteoform_specific_feature", "is_shared_proteoform_feature",
        "network_proteoform_filter_applied", "network_proteoform_filter_reason",
        "network_minor_proteoform_entities",
        "protein_id", "gene_name", "protein_name", "monomer_mw_kda",
        "protein_n_called_proteoforms", "protein_has_multiple_proteoforms",
        "protein_called_proteoform_ids", "protein_has_semi_specific_peptide",
        "protein_n_candidate_proteoforms", "protein_n_quantifiable_proteoforms",
        "protein_quantifiable_proteoform_ids", "protein_has_low_abundance_proteoform",
        "entity_has_semi_specific_peptide", "entity_n_semi_specific_peptides",
        "entity_n_peptides", "entity_semi_specific_peptides",
        "entity_proteoform_id_original", "entity_proteoform_relevance_class",
        "entity_proteoform_relevance_action", "entity_proteoform_relevance_reason",
        "entity_proteoform_intensity_fraction", "entity_proteoform_total_intensity",
        "entity_protein_total_intensity", "entity_proteoform_quantifiable_before_collapse",
        "feature_gene_name", "feature_protein_name", "feature_monomer_mw_kda",
        "apex", "apex_mw", "left_pp", "right_pp", "area", "peak_corr",
        "proteoform_ids", "n_proteoform_ids", "qvalue", "coelution_score"
      ),
      names(exploded)
    )
  )
  exploded[]
}

interaction_profiles_from_traces <- function(traces_list,
                                             entity_level = "proteoform",
                                             sample_aggregation = "mean",
                                             include_protein_profiles = identical(entity_level, "proteoform")) {
  if (!inherits(traces_list, "tracesList")) {
    traces_list <- structure(list(sample = traces_list), class = "tracesList")
  }

  long_list <- lapply(names(traces_list), function(sample_name) {
    one <- traces_list[[sample_name]]
    traces <- as.data.table(one$traces)
    ann <- as.data.table(one$trace_annotation)
    if (!"id" %in% names(traces) || !"id" %in% names(ann)) {
      return(data.table())
    }

    profile_cols <- setdiff(names(traces), "id")
    if (length(profile_cols) < 1) {
      return(data.table())
    }

    entity_col <- if (identical(entity_level, "proteoform") && "proteoform_id" %in% names(ann)) "proteoform_id" else "protein_id"
    if (!entity_col %in% names(ann)) {
      entity_col <- "id"
    }
    map <- unique(ann[, .(
      id = as.character(id),
      entity_id = as.character(get(entity_col)),
      entity_profile_class = if (identical(entity_col, "proteoform_id")) "proteoform_profile" else "protein_profile"
    )])
    if (isTRUE(include_protein_profiles) && "protein_id" %in% names(ann)) {
      protein_map <- unique(ann[, .(
        id = as.character(id),
        entity_id = as.character(protein_id),
        entity_profile_class = "protein_profile"
      )])
      map <- unique(rbindlist(list(map, protein_map), use.names = TRUE, fill = TRUE))
    }
    map <- map[!is.na(entity_id) & nzchar(entity_id) & !grepl("_0$", entity_id)]
    traces <- merge(map, traces, by = "id", all.x = TRUE, sort = FALSE)
    long <- melt(
      traces,
      id.vars = c("id", "entity_id", "entity_profile_class"),
      measure.vars = profile_cols,
      variable.name = "fraction",
      value.name = "intensity",
      variable.factor = FALSE
    )
    long[, sample := sample_name]
    long[, fraction := interaction_safe_numeric(fraction)]
    long[, intensity := interaction_safe_numeric(intensity)]
    long[]
  })

  long <- rbindlist(long_list, fill = TRUE)
  if (nrow(long) < 1) {
    return(list(long = data.table(), matrix = matrix(numeric(), nrow = 0, ncol = 0), fractions = numeric()))
  }

  by_sample <- long[, .(intensity = sum(intensity, na.rm = TRUE)), by = .(sample, entity_id, fraction)]
  if (identical(sample_aggregation, "sum")) {
    collapsed <- by_sample[, .(intensity = sum(intensity, na.rm = TRUE)), by = .(entity_id, fraction)]
  } else {
    collapsed <- by_sample[, .(intensity = mean(intensity, na.rm = TRUE)), by = .(entity_id, fraction)]
  }

  wide <- dcast(collapsed, entity_id ~ fraction, value.var = "intensity", fill = 0)
  fractions <- interaction_safe_numeric(setdiff(names(wide), "entity_id"))
  fraction_cols <- setdiff(names(wide), "entity_id")[order(fractions)]
  fractions <- sort(fractions)
  mat <- as.matrix(wide[, ..fraction_cols])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- wide$entity_id

  list(long = collapsed, matrix = mat, fractions = fractions)
}

interaction_low_peptide_rescue_cfg <- function(params) {
  utils::modifyList(
    interaction_default_config()$low_peptide_profile_rescue,
    (params$low_peptide_profile_rescue %||% list())
  )
}

interaction_profile_rescue_candidates <- function(entity_metadata, rescue_cfg) {
  meta <- copy(as.data.table(entity_metadata %||% data.table()))
  if (nrow(meta) < 1 || !"protein_id" %in% names(meta)) {
    return(data.table())
  }
  if (!"entity_id" %in% names(meta)) {
    meta[, entity_id := protein_id]
  }
  if (!"gene_name" %in% names(meta)) {
    meta[, gene_name := NA_character_]
  }
  if (!"entity_n_peptides" %in% names(meta)) {
    meta[, entity_n_peptides := NA_integer_]
  }
  if (!"entity_has_semi_specific_peptide" %in% names(meta)) {
    meta[, entity_has_semi_specific_peptide := FALSE]
  }
  if (!"entity_n_semi_specific_peptides" %in% names(meta)) {
    meta[, entity_n_semi_specific_peptides := 0L]
  }

  scope <- tolower(as.character(rescue_cfg$entity_scope %||% "protein"))
  if (!scope %in% c("protein", "entity", "both")) {
    scope <- "protein"
  }

  out <- list()
  if (scope %in% c("protein", "both")) {
    protein_meta <- meta[, .(
      entity_id = as.character(protein_id[1]),
      entity_scope = "protein",
      gene_name = as.character(interaction_first_non_na(gene_name)),
      entity_n_peptides = {
        vals <- interaction_safe_numeric(entity_n_peptides)
        vals <- vals[is.finite(vals)]
        if (length(vals) < 1) NA_integer_ else as.integer(sum(vals, na.rm = TRUE))
      },
      entity_has_semi_specific_peptide = any(tolower(as.character(entity_has_semi_specific_peptide)) %in% c("true", "1", "yes"), na.rm = TRUE),
      entity_n_semi_specific_peptides = {
        vals <- interaction_safe_numeric(entity_n_semi_specific_peptides)
        vals <- vals[is.finite(vals)]
        if (length(vals) < 1) 0L else as.integer(sum(vals, na.rm = TRUE))
      }
    ), by = protein_id]
    out[[length(out) + 1L]] <- protein_meta
  }

  if (scope %in% c("entity", "both")) {
    entity_meta <- meta[, .(
      entity_scope = "entity",
      gene_name = as.character(interaction_first_non_na(gene_name)),
      entity_n_peptides = {
        vals <- interaction_safe_numeric(entity_n_peptides)
        vals <- vals[is.finite(vals)]
        if (length(vals) < 1) NA_integer_ else as.integer(max(vals, na.rm = TRUE))
      },
      entity_has_semi_specific_peptide = any(tolower(as.character(entity_has_semi_specific_peptide)) %in% c("true", "1", "yes"), na.rm = TRUE),
      entity_n_semi_specific_peptides = {
        vals <- interaction_safe_numeric(entity_n_semi_specific_peptides)
        vals <- vals[is.finite(vals)]
        if (length(vals) < 1) 0L else as.integer(max(vals, na.rm = TRUE))
      }
    ), by = .(protein_id, entity_id)]
    entity_meta <- entity_meta[entity_id != protein_id]
    out[[length(out) + 1L]] <- entity_meta
  }

  candidates <- rbindlist(out, fill = TRUE)
  candidates[, protein_id := as.character(protein_id)]
  candidates[, entity_id := as.character(entity_id)]
  candidates <- candidates[!is.na(protein_id) & nzchar(protein_id)]
  candidates <- candidates[!is.na(entity_id) & nzchar(entity_id) & !grepl("_0$", entity_id)]
  unique(candidates, by = c("protein_id", "entity_id", "entity_scope"))
}

interaction_profile_peak_metrics <- function(profile_matrix,
                                             fractions,
                                             entity_ids,
                                             boundary_height_fraction = 0.25) {
  mat <- as.matrix(profile_matrix)
  fractions <- interaction_safe_numeric(fractions)
  if (nrow(mat) < 1 || ncol(mat) < 1 || length(fractions) != ncol(mat)) {
    return(data.table(entity_id = entity_ids)[, `:=`(
      rescue_profile_status = "profile_matrix_unavailable"
    )])
  }

  boundary_height_fraction <- interaction_safe_numeric(boundary_height_fraction)[1]
  if (!is.finite(boundary_height_fraction) || boundary_height_fraction <= 0 || boundary_height_fraction >= 1) {
    boundary_height_fraction <- 0.25
  }

  rbindlist(lapply(as.character(entity_ids), function(entity_id) {
    if (!entity_id %in% rownames(mat)) {
      return(data.table(
        entity_id = entity_id,
        rescue_profile_status = "profile_missing"
      ))
    }
    y <- interaction_safe_numeric(mat[entity_id, ])
    y[!is.finite(y)] <- 0
    positive <- y > 0
    if (!any(positive)) {
      return(data.table(
        entity_id = entity_id,
        rescue_profile_status = "profile_all_zero"
      ))
    }

    apex_idx <- which.max(y)
    apex_height <- y[[apex_idx]]
    threshold <- apex_height * boundary_height_fraction
    left_idx <- apex_idx
    while (left_idx > 1 && y[[left_idx - 1L]] >= threshold) {
      left_idx <- left_idx - 1L
    }
    right_idx <- apex_idx
    while (right_idx < length(y) && y[[right_idx + 1L]] >= threshold) {
      right_idx <- right_idx + 1L
    }
    peak_keep <- seq.int(left_idx, right_idx)
    total_area <- sum(y, na.rm = TRUE)
    local_area <- sum(y[peak_keep], na.rm = TRUE)
    background <- mean(y[positive & seq_along(y) < left_idx | positive & seq_along(y) > right_idx], na.rm = TRUE)
    if (!is.finite(background) || background <= 0) {
      background <- mean(y[positive], na.rm = TRUE)
    }
    if (!is.finite(background) || background <= 0) {
      background <- 1e-6
    }
    peak_width_slices <- abs(fractions[[right_idx]] - fractions[[left_idx]]) + 1
    data.table(
      entity_id = entity_id,
      rescue_profile_status = "profile_available",
      apex = fractions[[apex_idx]],
      left_pp = fractions[[left_idx]],
      right_pp = fractions[[right_idx]],
      area = local_area,
      rescue_profile_total_area = total_area,
      rescue_profile_local_area = local_area,
      rescue_profile_apex_height = apex_height,
      rescue_profile_nonzero_fractions = sum(positive, na.rm = TRUE),
      rescue_profile_peakiness = apex_height / max(background, 1e-6),
      rescue_profile_peak_width_slices = peak_width_slices,
      rescue_profile_local_signal_fraction = local_area / max(total_area, 1e-6)
    )
  }), fill = TRUE)
}

interaction_rescue_low_peptide_profile_features <- function(features,
                                                            profiles,
                                                            entity_metadata,
                                                            monomer_mw,
                                                            params) {
  rescue_cfg <- interaction_low_peptide_rescue_cfg(params)
  empty <- list(
    features = as.data.table(features)[0],
    raw_features = data.table(),
    report = data.table(
      low_peptide_profile_rescue_enabled = isTRUE(rescue_cfg$enabled %||% FALSE),
      rescue_status = "disabled",
      n_profiles_evaluated = 0L,
      n_profiles_passing = 0L,
      n_rescued_features = 0L,
      n_rescued_proteins = 0L
    )
  )
  if (!isTRUE(rescue_cfg$enabled %||% FALSE)) {
    return(empty)
  }

  feature_dt <- copy(as.data.table(features))
  candidates <- interaction_profile_rescue_candidates(entity_metadata, rescue_cfg)
  if (nrow(candidates) < 1) {
    empty$report[, rescue_status := "no_candidate_metadata"]
    return(empty)
  }

  min_peptides <- as.integer(interaction_safe_numeric(rescue_cfg$min_peptides %||% 2)[1])
  max_peptides <- as.integer(interaction_safe_numeric(rescue_cfg$max_peptides %||% 2)[1])
  if (!is.finite(min_peptides) || min_peptides < 1) min_peptides <- 1L
  if (!is.finite(max_peptides) || max_peptides < min_peptides) max_peptides <- min_peptides
  candidates[, entity_n_peptides := as.integer(interaction_safe_numeric(entity_n_peptides))]
  candidates[, rescue_peptide_count_pass := is.finite(entity_n_peptides) &
    entity_n_peptides >= min_peptides &
    entity_n_peptides <= max_peptides]

  if (isTRUE(rescue_cfg$require_no_existing_feature %||% TRUE) && nrow(feature_dt) > 0) {
    existing_proteins <- unique(as.character(feature_dt$protein_id))
    existing_entities <- unique(as.character(c(feature_dt$entity_id, feature_dt$entity_profile_id)))
    candidates[, rescue_no_existing_feature_pass := fifelse(
      entity_scope == "protein",
      !protein_id %in% existing_proteins,
      !entity_id %in% existing_entities
    )]
  } else {
    candidates[, rescue_no_existing_feature_pass := TRUE]
  }

  metrics <- interaction_profile_peak_metrics(
    profiles$matrix,
    profiles$fractions,
    candidates$entity_id,
    boundary_height_fraction = rescue_cfg$boundary_height_fraction %||% 0.25
  )
  candidates <- merge(candidates, metrics, by = "entity_id", all.x = TRUE, sort = FALSE)

  for (col in c(
    "rescue_profile_nonzero_fractions", "rescue_profile_peakiness",
    "rescue_profile_peak_width_slices", "rescue_profile_local_signal_fraction",
    "rescue_profile_apex_height", "rescue_profile_total_area"
  )) {
    if (!col %in% names(candidates)) {
      candidates[, (col) := NA_real_]
    }
  }

  candidates[, rescue_quality_pass := rescue_profile_status == "profile_available" &
    is.finite(apex) &
    is.finite(area) &
    rescue_profile_nonzero_fractions >= (rescue_cfg$min_nonzero_fractions %||% 3) &
    rescue_profile_peakiness >= (rescue_cfg$min_peakiness %||% 3) &
    rescue_profile_peak_width_slices <= (rescue_cfg$max_peak_width_slices %||% 36) &
    rescue_profile_local_signal_fraction >= (rescue_cfg$min_local_signal_fraction %||% 0.25) &
    rescue_profile_apex_height >= (rescue_cfg$min_apex_height %||% 0) &
    rescue_profile_total_area >= (rescue_cfg$min_total_area %||% 0)]

  candidates[, rescue_selected := rescue_peptide_count_pass &
    rescue_no_existing_feature_pass &
    rescue_quality_pass]
  candidates[, rescue_rejection_reason := fifelse(
    rescue_selected,
    NA_character_,
    fifelse(!rescue_peptide_count_pass, "outside_low_peptide_count_range",
      fifelse(!rescue_no_existing_feature_pass, "existing_feature_present",
        fifelse(!rescue_quality_pass, paste0("profile_quality_failed:", rescue_profile_status), "not_selected")
      )
    )
  )]

  selected <- candidates[rescue_selected %in% TRUE]
  if (nrow(selected) < 1) {
    return(list(
      features = feature_dt[0],
      raw_features = data.table(),
      report = candidates[, .(
        low_peptide_profile_rescue_enabled = TRUE,
        rescue_status = "no_profiles_passing",
        n_profiles_evaluated = .N,
        n_profiles_passing = 0L,
        n_rescued_features = 0L,
        n_rescued_proteins = 0L,
        n_failed_peptide_count = sum(!rescue_peptide_count_pass, na.rm = TRUE),
        n_failed_existing_feature = sum(rescue_peptide_count_pass & !rescue_no_existing_feature_pass, na.rm = TRUE),
        n_failed_profile_quality = sum(rescue_peptide_count_pass & rescue_no_existing_feature_pass & !rescue_quality_pass, na.rm = TRUE)
      )],
      candidate_report = candidates
    ))
  }

  raw_rescue <- selected[, .(
    protein_id = protein_id,
    apex = interaction_safe_numeric(apex),
    left_pp = interaction_safe_numeric(left_pp),
    right_pp = interaction_safe_numeric(right_pp),
    area = interaction_safe_numeric(area),
    apex_mw = NA_real_,
    peak_corr = NA_real_,
    qvalue = NA_real_,
    coelution_score = NA_real_,
    proteoform_ids = fifelse(entity_scope == "protein", as.character(protein_id), as.character(entity_id)),
    feature_detection_class = "rescued_low_peptide_profile",
    feature_rescue_status = "rescued_low_peptide_profile",
    feature_rescue_reason = paste0(
      "low_peptide_profile_rescue;entity_scope=", entity_scope,
      ";n_peptides=", entity_n_peptides,
      ";peakiness=", signif(rescue_profile_peakiness, 4),
      ";local_signal_fraction=", signif(rescue_profile_local_signal_fraction, 4)
    ),
    rescued_entity_id = entity_id,
    rescued_entity_scope = entity_scope,
    rescued_entity_n_peptides = entity_n_peptides,
    rescued_profile_apex_height = rescue_profile_apex_height,
    rescued_profile_total_area = rescue_profile_total_area,
    rescued_profile_local_area = rescue_profile_local_area,
    rescued_profile_nonzero_fractions = rescue_profile_nonzero_fractions,
    rescued_profile_peakiness = rescue_profile_peakiness,
    rescued_profile_peak_width_slices = rescue_profile_peak_width_slices,
    rescued_profile_local_signal_fraction = rescue_profile_local_signal_fraction
  )]

  rescued_features <- interaction_feature_table(
    raw_rescue,
    monomer_mw = monomer_mw,
    entity_metadata = entity_metadata,
    entity_level = params$entity_level %||% "proteoform",
    exclude_decoys = isTRUE(params$exclude_decoys %||% TRUE),
    proteoform_feature_handling = params$proteoform_feature_handling %||%
      interaction_default_config()$proteoform_feature_handling,
    network_proteoform_entity_filter = params$network_proteoform_entity_filter %||%
      interaction_default_config()$network_proteoform_entity_filter
  )
  for (col in setdiff(names(feature_dt), names(rescued_features))) {
    rescued_features[, (col) := NA]
  }
  for (col in setdiff(names(rescued_features), names(feature_dt))) {
    feature_dt[, (col) := NA]
  }
  rescued_features <- rescued_features[, names(feature_dt), with = FALSE]

  list(
    features = rescued_features,
    raw_features = raw_rescue,
    report = selected[, .(
      low_peptide_profile_rescue_enabled = TRUE,
      rescue_status = "rescued_profiles",
      n_profiles_evaluated = nrow(candidates),
      n_profiles_passing = .N,
      n_rescued_features = .N,
      n_rescued_proteins = uniqueN(protein_id),
      n_failed_peptide_count = sum(!candidates$rescue_peptide_count_pass, na.rm = TRUE),
      n_failed_existing_feature = sum(candidates$rescue_peptide_count_pass & !candidates$rescue_no_existing_feature_pass, na.rm = TRUE),
      n_failed_profile_quality = sum(candidates$rescue_peptide_count_pass & candidates$rescue_no_existing_feature_pass & !candidates$rescue_quality_pass, na.rm = TRUE)
    )],
    candidate_report = candidates
  )
}

interaction_gaussian_smooth_vector <- function(y, sigma = 1.25) {
  y <- interaction_safe_numeric(y)
  sigma <- interaction_safe_numeric(sigma)[1]
  if (!is.finite(sigma) || sigma <= 0 || length(y) < 3) {
    return(y)
  }

  radius <- max(1L, ceiling(3 * sigma))
  offsets <- seq.int(-radius, radius)
  weights <- exp(-(offsets^2) / (2 * sigma^2))
  out <- numeric(length(y))
  for (i in seq_along(y)) {
    idx <- i + offsets
    in_bounds <- idx >= 1 & idx <= length(y)
    keep <- in_bounds & is.finite(y[pmax(1, pmin(length(y), idx))])
    if (!any(keep)) {
      out[[i]] <- y[[i]]
    } else {
      valid_idx <- idx[keep]
      w <- weights[keep]
      out[[i]] <- sum(y[valid_idx] * w, na.rm = TRUE) / sum(w)
    }
  }
  out
}

interaction_smooth_profile_matrix <- function(profile_matrix, sigma = 1.25) {
  mat <- as.matrix(profile_matrix)
  if (nrow(mat) < 1 || ncol(mat) < 1) {
    return(mat)
  }
  smoothed <- t(apply(mat, 1, interaction_gaussian_smooth_vector, sigma = sigma))
  rownames(smoothed) <- rownames(mat)
  colnames(smoothed) <- colnames(mat)
  smoothed
}

interaction_profile_correlation <- function(profile_matrix, entity_a, entity_b) {
  if (!entity_a %in% rownames(profile_matrix) || !entity_b %in% rownames(profile_matrix)) {
    return(NA_real_)
  }
  x <- as.numeric(profile_matrix[entity_a, ])
  y <- as.numeric(profile_matrix[entity_b, ])
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3 || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) {
    return(NA_real_)
  }
  suppressWarnings(stats::cor(x[ok], y[ok], method = "pearson"))
}

interaction_window_correlation <- function(profile_matrix,
                                           fractions,
                                           entity_a,
                                           entity_b,
                                           center_fraction,
                                           window_slices = 6) {
  if (!entity_a %in% rownames(profile_matrix) || !entity_b %in% rownames(profile_matrix)) {
    return(NA_real_)
  }
  keep <- fractions >= (center_fraction - window_slices) & fractions <= (center_fraction + window_slices)
  if (sum(keep, na.rm = TRUE) < 3) {
    return(NA_real_)
  }
  x <- as.numeric(profile_matrix[entity_a, keep])
  y <- as.numeric(profile_matrix[entity_b, keep])
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3 || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) {
    return(NA_real_)
  }
  suppressWarnings(stats::cor(x[ok], y[ok], method = "pearson"))
}

interaction_profile_point_value <- function(profile_matrix,
                                            fractions,
                                            entity_id,
                                            fraction) {
  if (!entity_id %in% rownames(profile_matrix)) {
    return(NA_real_)
  }
  fraction <- interaction_safe_numeric(fraction)[1]
  if (!is.finite(fraction) || length(fractions) < 1) {
    return(NA_real_)
  }
  idx <- which.min(abs(fractions - fraction))
  value <- interaction_safe_numeric(profile_matrix[entity_id, idx])[1]
  if (!is.finite(value)) NA_real_ else value
}

interaction_geometric_mean <- function(scores, weights) {
  score_names <- names(weights)
  scores <- scores[, ..score_names]
  weights <- unlist(weights, use.names = TRUE)
  weights <- weights[score_names]
  eps <- 1e-6
  values <- as.matrix(scores)
  valid <- is.finite(values)
  invalid_weights <- !is.finite(weights) | weights <= 0
  valid[, invalid_weights] <- FALSE
  values[!valid] <- 1
  weights[invalid_weights] <- 0
  weighted_log_sum <- rowSums(sweep(log(pmax(values, eps)), 2L, weights, "*"))
  available_weight_sum <- rowSums(sweep(valid, 2L, weights, "*"))
  out <- exp(weighted_log_sum / available_weight_sum)
  out[available_weight_sum <= 0] <- NA_real_
  out
}

interaction_candidate_pairs <- function(feature_dt,
                                        profile_matrix,
                                        fractions,
                                        peak_tolerance_slices = 2,
                                        correlation_window_slices = 12,
                                        mw_relative_tolerance_at_2sd = 0.5,
                                        stoich_log2_tolerance_at_2sd = 2,
                                        peak_shape_log2_tolerance_at_2sd = 2,
                                        weights = interaction_default_config()$weights,
                                        global_profile_correlation = interaction_default_config()$global_profile_correlation,
                                        exclude_same_protein = TRUE,
                                        max_pairs = 1000000) {
  features <- copy(as.data.table(feature_dt))
  features <- features[is.finite(apex)]
  features[, feature_index := seq_len(.N)]
  features[, apex_round := as.integer(round(apex))]

  left_cols <- c(
    "feature_index", "feature_entity_id", "feature_row_id", "entity_id",
    "entity_profile_id", "feature_resolution_class",
    "is_proteoform_specific_feature", "is_shared_proteoform_feature",
    "feature_detection_class", "feature_rescue_status", "feature_rescue_reason",
    "rescued_entity_id", "rescued_entity_scope", "rescued_entity_n_peptides",
    "rescued_profile_apex_height", "rescued_profile_total_area",
    "rescued_profile_local_area", "rescued_profile_nonzero_fractions",
    "rescued_profile_peakiness", "rescued_profile_peak_width_slices",
    "rescued_profile_local_signal_fraction",
    "network_proteoform_filter_applied", "network_proteoform_filter_reason",
    "network_minor_proteoform_entities",
    "protein_id", "gene_name", "monomer_mw_kda", "apex", "apex_mw",
    "left_pp", "right_pp", "area", "peak_corr", "proteoform_ids", "qvalue"
  )
  left_cols <- c(
    left_cols,
    "protein_n_called_proteoforms", "protein_has_multiple_proteoforms",
    "protein_called_proteoform_ids", "protein_has_semi_specific_peptide",
    "protein_n_candidate_proteoforms", "protein_n_quantifiable_proteoforms",
    "protein_quantifiable_proteoform_ids", "protein_has_low_abundance_proteoform",
    "entity_has_semi_specific_peptide", "entity_n_semi_specific_peptides",
    "entity_n_peptides", "entity_semi_specific_peptides",
    "entity_proteoform_id_original", "entity_proteoform_relevance_class",
    "entity_proteoform_relevance_action", "entity_proteoform_relevance_reason",
    "entity_proteoform_intensity_fraction", "entity_proteoform_total_intensity",
    "entity_protein_total_intensity", "entity_proteoform_quantifiable_before_collapse"
  )
  left_cols <- intersect(left_cols, names(features))
  right <- copy(features[, c(left_cols, "apex_round"), with = FALSE])
  setnames(right, old = left_cols, new = paste0(left_cols, "_b"))
  setnames(right, "apex_round", "candidate_apex_round")

  offsets <- seq.int(-as.integer(peak_tolerance_slices), as.integer(peak_tolerance_slices))
  expanded <- features[, c(left_cols, "apex_round"), with = FALSE]
  expanded <- expanded[, .(candidate_apex_round = apex_round + offsets), by = left_cols]

  pairs <- merge(expanded, right, by = "candidate_apex_round", allow.cartesian = TRUE)
  pairs <- pairs[feature_index < feature_index_b]
  pairs <- pairs[entity_id != entity_id_b]
  if (isTRUE(exclude_same_protein)) {
    pairs <- pairs[protein_id != protein_id_b]
  }
  if (nrow(pairs) > max_pairs) {
    pairs[, peak_delta_slices := abs(apex - apex_b)]
    setorder(pairs, peak_delta_slices)
    pairs <- pairs[seq_len(max_pairs)]
  }

  if (nrow(pairs) < 1) {
    return(data.table())
  }

  global_profile_correlation <- utils::modifyList(
    interaction_default_config()$global_profile_correlation,
    global_profile_correlation %||% list()
  )

  pairs[, peak_delta_slices := abs(apex - apex_b)]
  pairs[, peak_position_score := exp(-0.5 * (peak_delta_slices / max(peak_tolerance_slices, 1e-6))^2)]
  pairs[, peak_center_fraction := round((apex + apex_b) / 2)]
  pairs[is.na(entity_profile_id) | !nzchar(as.character(entity_profile_id)), entity_profile_id := as.character(entity_id)]
  pairs[is.na(entity_profile_id_b) | !nzchar(as.character(entity_profile_id_b)), entity_profile_id_b := as.character(entity_id_b)]

  pairs[, local_pearson_corr := mapply(
    interaction_window_correlation,
    entity_a = entity_profile_id,
    entity_b = entity_profile_id_b,
    center_fraction = peak_center_fraction,
    MoreArgs = list(
      profile_matrix = profile_matrix,
      fractions = fractions,
      window_slices = correlation_window_slices
    )
  )]
  pairs[, local_correlation_score := pmax(0, pmin(1, (local_pearson_corr + 1) / 2))]
  pairs[!is.finite(local_correlation_score), local_correlation_score := 0]

  if (isTRUE(global_profile_correlation$enabled %||% FALSE)) {
    global_matrix <- interaction_smooth_profile_matrix(
      profile_matrix,
      sigma = global_profile_correlation$smoothing_sigma %||% 1.25
    )
    pairs[, global_pearson_corr := mapply(
      interaction_profile_correlation,
      entity_a = entity_profile_id,
      entity_b = entity_profile_id_b,
      MoreArgs = list(profile_matrix = global_matrix)
    )]
    pairs[, global_correlation_score := pmax(0, pmin(1, (global_pearson_corr + 1) / 2))]
    pairs[!is.finite(global_correlation_score), global_correlation_score := 0]
    pairs[, global_correlation_pass_hint := is.finite(global_pearson_corr) &
      global_pearson_corr >= (global_profile_correlation$min_correlation_hint %||% 0.65)]
  } else {
    pairs[, `:=`(
      global_pearson_corr = NA_real_,
      global_correlation_score = NA_real_,
      global_correlation_pass_hint = NA
    )]
  }

  pairs[, observed_complex_mw_kda := rowMeans(cbind(interaction_safe_numeric(apex_mw), interaction_safe_numeric(apex_mw_b)), na.rm = TRUE)]
  pairs[!is.finite(observed_complex_mw_kda), observed_complex_mw_kda := NA_real_]
  pairs[, expected_pair_mw_kda := interaction_safe_numeric(monomer_mw_kda) + interaction_safe_numeric(monomer_mw_kda_b)]

  mw_sigma <- log(1 + mw_relative_tolerance_at_2sd) / 2
  pairs[, mw_log_ratio := log(observed_complex_mw_kda / expected_pair_mw_kda)]
  pairs[!is.finite(mw_log_ratio), mw_log_ratio := NA_real_]
  pairs[, mw_z_abs := abs(mw_log_ratio) / mw_sigma]
  pairs[, mw_within_2sd := is.finite(mw_z_abs) & mw_z_abs <= 2]
  pairs[, mw_consistency_score := exp(-0.5 * mw_z_abs^2)]
  pairs[!is.finite(mw_consistency_score), mw_consistency_score := NA_real_]

  stoich_sigma <- stoich_log2_tolerance_at_2sd / 2
  pairs[, area_log2_ratio_abs := abs(log2(interaction_safe_numeric(area) / interaction_safe_numeric(area_b)))]
  pairs[!is.finite(area_log2_ratio_abs), area_log2_ratio_abs := NA_real_]
  pairs[, stoichiometry_score := exp(-0.5 * (area_log2_ratio_abs / stoich_sigma)^2)]
  pairs[!is.finite(stoichiometry_score), stoichiometry_score := NA_real_]

  pairs[, peak_width_slices := pmax(
    1,
    interaction_safe_numeric(right_pp) - interaction_safe_numeric(left_pp) + 1
  )]
  pairs[, peak_width_slices_b := pmax(
    1,
    interaction_safe_numeric(right_pp_b) - interaction_safe_numeric(left_pp_b) + 1
  )]
  pairs[!is.finite(peak_width_slices), peak_width_slices := NA_real_]
  pairs[!is.finite(peak_width_slices_b), peak_width_slices_b := NA_real_]

  pairs[, apex_height := mapply(
    interaction_profile_point_value,
    entity_id = entity_profile_id,
    fraction = apex,
    MoreArgs = list(profile_matrix = profile_matrix, fractions = fractions)
  )]
  pairs[, apex_height_b := mapply(
    interaction_profile_point_value,
    entity_id = entity_profile_id_b,
    fraction = apex_b,
    MoreArgs = list(profile_matrix = profile_matrix, fractions = fractions)
  )]

  pairs[, effective_peak_width := interaction_safe_numeric(area) / pmax(interaction_safe_numeric(apex_height), 1e-6)]
  pairs[, effective_peak_width_b := interaction_safe_numeric(area_b) / pmax(interaction_safe_numeric(apex_height_b), 1e-6)]
  pairs[!is.finite(effective_peak_width) | effective_peak_width <= 0, effective_peak_width := NA_real_]
  pairs[!is.finite(effective_peak_width_b) | effective_peak_width_b <= 0, effective_peak_width_b := NA_real_]

  peak_shape_sigma <- interaction_safe_numeric(peak_shape_log2_tolerance_at_2sd)[1] / 2
  if (!is.finite(peak_shape_sigma) || peak_shape_sigma <= 0) {
    peak_shape_sigma <- 1
  }
  pairs[, peak_width_log2_ratio_abs := abs(log2(peak_width_slices / peak_width_slices_b))]
  pairs[, effective_peak_width_log2_ratio_abs := abs(log2(effective_peak_width / effective_peak_width_b))]
  pairs[!is.finite(peak_width_log2_ratio_abs), peak_width_log2_ratio_abs := NA_real_]
  pairs[!is.finite(effective_peak_width_log2_ratio_abs), effective_peak_width_log2_ratio_abs := NA_real_]
  pairs[, peak_width_score := exp(-0.5 * (peak_width_log2_ratio_abs / peak_shape_sigma)^2)]
  pairs[, effective_peak_width_score := exp(-0.5 * (effective_peak_width_log2_ratio_abs / peak_shape_sigma)^2)]
  pairs[!is.finite(peak_width_score), peak_width_score := NA_real_]
  pairs[!is.finite(effective_peak_width_score), effective_peak_width_score := NA_real_]
  pairs[, peak_shape_score := sqrt(peak_width_score * effective_peak_width_score)]
  pairs[!is.finite(peak_shape_score), peak_shape_score := NA_real_]

  pairs[, is_proteoform_specific_edge := is_proteoform_specific_feature %in% TRUE |
    is_proteoform_specific_feature_b %in% TRUE]
  pairs[, is_both_proteoform_specific_edge := is_proteoform_specific_feature %in% TRUE &
    is_proteoform_specific_feature_b %in% TRUE]
  pairs[, has_shared_proteoform_feature := is_shared_proteoform_feature %in% TRUE |
    is_shared_proteoform_feature_b %in% TRUE]
  pairs[, edge_resolution_class := fifelse(
    is_both_proteoform_specific_edge,
    "proteoform_specific_pair",
    fifelse(
      is_proteoform_specific_edge,
      "mixed_proteoform_specific_pair",
      fifelse(
        has_shared_proteoform_feature,
        "shared_proteoform_feature_pair",
        "protein_feature_pair"
      )
    )
  )]

  score_cols <- c(
    peak_position = "peak_position_score",
    local_correlation = "local_correlation_score",
    global_correlation = "global_correlation_score",
    peak_shape = "peak_shape_score",
    mw_consistency = "mw_consistency_score",
    stoichiometry = "stoichiometry_score"
  )
  active_score_names <- intersect(names(weights), names(score_cols))
  active_score_cols <- score_cols[active_score_names]
  active_score_cols <- active_score_cols[active_score_cols %in% names(pairs)]
  score_dt <- pairs[, ..active_score_cols]
  setnames(score_dt, names(score_dt), names(active_score_cols))
  weights <- weights[names(active_score_cols)]
  pairs[, interaction_score := interaction_geometric_mean(score_dt, weights)]

  pairs[, pair_id := paste(
    pmin(feature_entity_id, feature_entity_id_b),
    pmax(feature_entity_id, feature_entity_id_b),
    sep = "<->"
  )]

  out_cols <- c(
    "pair_id",
    "entity_id", "entity_id_b",
    "entity_profile_id", "entity_profile_id_b",
    "protein_id", "protein_id_b",
    "gene_name", "gene_name_b",
    "feature_entity_id", "feature_entity_id_b",
    "feature_row_id", "feature_row_id_b",
    "feature_resolution_class", "feature_resolution_class_b",
    "feature_detection_class", "feature_detection_class_b",
    "feature_rescue_status", "feature_rescue_status_b",
    "feature_rescue_reason", "feature_rescue_reason_b",
    "rescued_entity_id", "rescued_entity_id_b",
    "rescued_entity_scope", "rescued_entity_scope_b",
    "rescued_entity_n_peptides", "rescued_entity_n_peptides_b",
    "rescued_profile_apex_height", "rescued_profile_apex_height_b",
    "rescued_profile_total_area", "rescued_profile_total_area_b",
    "rescued_profile_local_area", "rescued_profile_local_area_b",
    "rescued_profile_nonzero_fractions", "rescued_profile_nonzero_fractions_b",
    "rescued_profile_peakiness", "rescued_profile_peakiness_b",
    "rescued_profile_peak_width_slices", "rescued_profile_peak_width_slices_b",
    "rescued_profile_local_signal_fraction", "rescued_profile_local_signal_fraction_b",
    "is_proteoform_specific_feature", "is_proteoform_specific_feature_b",
    "is_shared_proteoform_feature", "is_shared_proteoform_feature_b",
    "network_proteoform_filter_applied", "network_proteoform_filter_applied_b",
    "network_proteoform_filter_reason", "network_proteoform_filter_reason_b",
    "network_minor_proteoform_entities", "network_minor_proteoform_entities_b",
    "edge_resolution_class", "is_proteoform_specific_edge",
    "is_both_proteoform_specific_edge", "has_shared_proteoform_feature",
    "apex", "apex_b", "peak_delta_slices", "peak_center_fraction",
    "left_pp", "right_pp", "left_pp_b", "right_pp_b",
    "apex_mw", "apex_mw_b", "observed_complex_mw_kda",
    "monomer_mw_kda", "monomer_mw_kda_b", "expected_pair_mw_kda",
    "mw_log_ratio", "mw_z_abs", "mw_within_2sd",
    "area", "area_b", "area_log2_ratio_abs",
    "peak_corr", "peak_corr_b", "local_pearson_corr",
    "global_pearson_corr", "global_correlation_pass_hint",
    "peak_width_slices", "peak_width_slices_b",
    "apex_height", "apex_height_b",
    "effective_peak_width", "effective_peak_width_b",
    "peak_width_log2_ratio_abs", "effective_peak_width_log2_ratio_abs",
    "peak_position_score", "local_correlation_score", "global_correlation_score", "mw_consistency_score",
    "stoichiometry_score", "peak_shape_score", "interaction_score",
    "protein_n_called_proteoforms", "protein_n_called_proteoforms_b",
    "protein_has_multiple_proteoforms", "protein_has_multiple_proteoforms_b",
    "protein_called_proteoform_ids", "protein_called_proteoform_ids_b",
    "protein_has_semi_specific_peptide", "protein_has_semi_specific_peptide_b",
    "protein_n_candidate_proteoforms", "protein_n_candidate_proteoforms_b",
    "protein_n_quantifiable_proteoforms", "protein_n_quantifiable_proteoforms_b",
    "protein_quantifiable_proteoform_ids", "protein_quantifiable_proteoform_ids_b",
    "protein_has_low_abundance_proteoform", "protein_has_low_abundance_proteoform_b",
    "entity_has_semi_specific_peptide", "entity_has_semi_specific_peptide_b",
    "entity_n_semi_specific_peptides", "entity_n_semi_specific_peptides_b",
    "entity_n_peptides", "entity_n_peptides_b",
    "entity_semi_specific_peptides", "entity_semi_specific_peptides_b",
    "entity_proteoform_id_original", "entity_proteoform_id_original_b",
    "entity_proteoform_relevance_class", "entity_proteoform_relevance_class_b",
    "entity_proteoform_relevance_action", "entity_proteoform_relevance_action_b",
    "entity_proteoform_relevance_reason", "entity_proteoform_relevance_reason_b",
    "entity_proteoform_intensity_fraction", "entity_proteoform_intensity_fraction_b",
    "entity_proteoform_total_intensity", "entity_proteoform_total_intensity_b",
    "entity_protein_total_intensity", "entity_protein_total_intensity_b",
    "entity_proteoform_quantifiable_before_collapse", "entity_proteoform_quantifiable_before_collapse_b",
    "proteoform_ids", "proteoform_ids_b", "qvalue", "qvalue_b"
  )
  out_cols <- intersect(out_cols, names(pairs))
  out <- pairs[, ..out_cols]
  setorder(out, -interaction_score, peak_delta_slices, -local_pearson_corr)
  out[]
}

interaction_add_feature_node_ids <- function(pair_scores) {
  dt <- copy(as.data.table(pair_scores))
  if (!"feature_entity_id" %in% names(dt) && all(c("feature_row_id", "entity_id") %in% names(dt))) {
    dt[, feature_entity_id := interaction_feature_entity_id(feature_row_id, entity_id)]
  }
  if (!"feature_entity_id_b" %in% names(dt) && all(c("feature_row_id_b", "entity_id_b") %in% names(dt))) {
    dt[, feature_entity_id_b := interaction_feature_entity_id(feature_row_id_b, entity_id_b)]
  }
  dt[]
}

interaction_connected_components <- function(edges, from_col, to_col) {
  edges <- as.data.table(edges)
  nodes <- unique(c(as.character(edges[[from_col]]), as.character(edges[[to_col]])))
  nodes <- nodes[!is.na(nodes) & nzchar(nodes)]
  if (length(nodes) < 1) {
    return(data.table(node = character(), component_index = integer()))
  }

  parent <- stats::setNames(nodes, nodes)
  find_root <- function(x) {
    while (!identical(parent[[x]], x)) {
      parent[[x]] <<- parent[[parent[[x]]]]
      x <- parent[[x]]
    }
    x
  }
  union_nodes <- function(a, b) {
    root_a <- find_root(a)
    root_b <- find_root(b)
    if (!identical(root_a, root_b)) {
      parent[[root_b]] <<- root_a
    }
  }

  from <- as.character(edges[[from_col]])
  to <- as.character(edges[[to_col]])
  for (i in seq_along(from)) {
    if (!is.na(from[[i]]) && nzchar(from[[i]]) && !is.na(to[[i]]) && nzchar(to[[i]])) {
      union_nodes(from[[i]], to[[i]])
    }
  }

  roots <- vapply(nodes, find_root, character(1))
  root_levels <- unique(roots)
  data.table(node = nodes, component_index = match(roots, root_levels))
}

interaction_stoichiometry_formula <- function(entity_id, gene_name, stoich_integer) {
  suffix <- sub("^.*(_[0-9]+)$", "\\1", as.character(entity_id))
  suffix[is.na(suffix) | suffix == as.character(entity_id)] <- ""
  label_base <- ifelse(!is.na(gene_name) & nzchar(gene_name), gene_name, entity_id)
  label <- paste0(label_base, suffix)
  stoich_integer <- ifelse(is.na(stoich_integer), "?", as.character(stoich_integer))
  paste(paste0(label, ":", stoich_integer), collapse = ";")
}

interaction_resolve_optional_path <- function(cfg, path_value) {
  if (is.null(path_value) || !is.character(path_value) || length(path_value) != 1 || !nzchar(path_value)) {
    return("")
  }
  if (grepl("^([A-Za-z]:|/|\\\\\\\\)", path_value)) {
    return(normalizePath(path_value, winslash = "/", mustWork = FALSE))
  }
  bases <- unique(c(cfg$root_dir %||% getwd(), cfg$config_dir %||% getwd(), getwd()))
  candidates <- normalizePath(file.path(bases, path_value), winslash = "/", mustWork = FALSE)
  hit <- candidates[file.exists(candidates)][1]
  if (!is.na(hit) && nzchar(hit)) hit else candidates[[1]]
}

interaction_first_existing_path <- function(paths) {
  paths <- unique(as.character(paths))
  paths <- paths[!is.na(paths) & nzchar(paths)]
  hit <- paths[file.exists(paths)][1]
  if (!is.na(hit) && nzchar(hit)) hit else ""
}

interaction_split_multi_values <- function(x) {
  x <- unlist(strsplit(as.character(x), "[;|,]", perl = TRUE), use.names = FALSE)
  x <- trimws(x)
  unique(x[!is.na(x) & nzchar(x)])
}

interaction_extract_go_ids <- function(x) {
  x <- as.character(x)
  hits <- regmatches(x, gregexpr("GO:[0-9]{7}", x, perl = TRUE))
  unique(unlist(hits, use.names = FALSE))
}

interaction_load_go_annotations <- function(cfg, go_cfg = list()) {
  configured_path <- interaction_resolve_optional_path(cfg, go_cfg$annotation_file %||% "")
  candidate_paths <- configured_path

  if (!nzchar(configured_path)) {
    feature_files <- if (isTRUE(cfg$protein_feature_annotation$enabled)) {
      c(
        cfg$protein_feature_annotation$file,
        cfg$output_contracts$prepared_artifacts$protein_features_uniprot
      )
    }

    candidate_paths <- c(feature_files, cfg$paths$protein_annotation)
  }
  candidate_paths <- vapply(candidate_paths, function(path) interaction_resolve_optional_path(cfg, path), character(1))
  annotation_path <- interaction_first_existing_path(candidate_paths)
  if (!nzchar(annotation_path)) {
    return(list(
      annotations = data.table(),
      status = "missing_go_annotation_file",
      source_file = "",
      method = "not_available"
    ))
  }

  dt <- tryCatch(data.table::fread(annotation_path), error = function(e) data.table())
  if (nrow(dt) < 1) {
    return(list(
      annotations = data.table(),
      status = "empty_go_annotation_file",
      source_file = annotation_path,
      method = "not_available"
    ))
  }

  id_col <- go_cfg$id_column %||% NA_character_
  if (is.na(id_col) || !id_col %in% names(dt)) {
    id_col <- intersect(c("protein_id", "Entry", "entry", "uniprot_accession", "accession", "Accession"), names(dt))[1]
  }
  gene_col <- go_cfg$gene_column %||% NA_character_
  if (is.na(gene_col) || !gene_col %in% names(dt)) {
    gene_col <- intersect(c("gene_name", "Gene Names (primary)", "Gene Names", "gene", "primary_gene_name"), names(dt))[1]
  }
  if (is.na(id_col) && is.na(gene_col)) {
    return(list(
      annotations = data.table(),
      status = "missing_protein_or_gene_identifier_column",
      source_file = annotation_path,
      method = "not_available"
    ))
  }

  go_columns <- go_cfg$go_columns %||% character()
  go_columns <- intersect(as.character(go_columns), names(dt))
  if (length(go_columns) < 1) {
    go_columns <- grep("go|gene ontology", names(dt), ignore.case = TRUE, value = TRUE)
  }
  if (length(go_columns) < 1) {
    has_go <- vapply(dt, function(col) any(grepl("GO:[0-9]{7}", as.character(col), perl = TRUE), na.rm = TRUE), logical(1))
    go_columns <- names(dt)[has_go]
  }
  if (length(go_columns) < 1) {
    return(list(
      annotations = data.table(),
      status = "no_go_columns_detected",
      source_file = annotation_path,
      method = "not_available"
    ))
  }

  ann <- dt[, .(
    protein_id = if (!is.na(id_col)) as.character(get(id_col)) else NA_character_,
    gene_name = if (!is.na(gene_col)) as.character(get(gene_col)) else NA_character_,
    go_text = do.call(paste, c(.SD, sep = ";"))
  ), .SDcols = go_columns]
  ann[, gene_name := vapply(strsplit(as.character(gene_name), "\\s+"), function(x) {
    x <- x[!is.na(x) & nzchar(x)]
    if (length(x) < 1) NA_character_ else x[[1]]
  }, character(1))]
  ann[, go_terms := vapply(go_text, function(x) paste(interaction_extract_go_ids(x), collapse = ";"), character(1))]
  ann <- ann[nzchar(go_terms) & (!is.na(protein_id) | !is.na(gene_name))]
  if (nrow(ann) < 1) {
    return(list(
      annotations = data.table(),
      status = "no_go_terms_detected",
      source_file = annotation_path,
      method = "not_available"
    ))
  }
  ann <- ann[, .(
    go_terms = interaction_collapse_unique(unlist(strsplit(go_terms, ";", fixed = TRUE), use.names = FALSE))
  ), by = .(protein_id, gene_name)]
  list(
    annotations = ann,
    status = "ok",
    source_file = annotation_path,
    method = if (isTRUE(go_cfg$use_go_ancestors_if_available %||% TRUE) &&
      requireNamespace("GO.db", quietly = TRUE) &&
      requireNamespace("AnnotationDbi", quietly = TRUE)) "go_ancestor_jaccard" else "go_term_jaccard"
  )
}

interaction_go_expand_terms <- function(go_terms, use_ancestors = TRUE) {
  go_terms <- unique(as.character(go_terms))
  go_terms <- go_terms[!is.na(go_terms) & nzchar(go_terms)]
  if (length(go_terms) < 1 || !isTRUE(use_ancestors)) {
    return(go_terms)
  }
  if (!requireNamespace("GO.db", quietly = TRUE) || !requireNamespace("AnnotationDbi", quietly = TRUE)) {
    return(go_terms)
  }
  ancestor_terms <- go_terms
  for (map_name in c("GOBPANCESTOR", "GOMFANCESTOR", "GOCCANCESTOR")) {
    map <- tryCatch(getExportedValue("GO.db", map_name), error = function(e) NULL)
    if (is.null(map)) next
    vals <- tryCatch(as.list(map[go_terms]), error = function(e) list())
    ancestor_terms <- c(ancestor_terms, unlist(vals, use.names = FALSE))
  }
  ancestor_terms <- unique(as.character(ancestor_terms))
  ancestor_terms[!is.na(ancestor_terms) & nzchar(ancestor_terms)]
}

interaction_set_jaccard <- function(a, b) {
  a <- unique(as.character(a))
  b <- unique(as.character(b))
  a <- a[!is.na(a) & nzchar(a)]
  b <- b[!is.na(b) & nzchar(b)]
  if (length(a) < 1 || length(b) < 1) {
    return(NA_real_)
  }
  length(intersect(a, b)) / length(union(a, b))
}

interaction_load_orgdb <- function(go_cfg = list()) {
  pkg <- as.character(go_cfg$orgdb_package %||% "")
  if (!nzchar(pkg)) {
    return(list(orgdb = NULL, package = "", status = "missing_orgdb_package_config"))
  }
  if (!requireNamespace(pkg, quietly = TRUE)) {
    return(list(orgdb = NULL, package = pkg, status = "orgdb_package_not_installed"))
  }
  if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
    return(list(orgdb = NULL, package = pkg, status = "annotationdbi_not_installed"))
  }
  orgdb <- tryCatch(getExportedValue(pkg, pkg), error = function(e) NULL)
  if (is.null(orgdb)) {
    ns <- tryCatch(asNamespace(pkg), error = function(e) NULL)
    if (!is.null(ns) && exists(pkg, envir = ns, inherits = FALSE)) {
      orgdb <- get(pkg, envir = ns)
    }
  }
  if (is.null(orgdb)) {
    return(list(orgdb = NULL, package = pkg, status = "orgdb_object_not_found"))
  }
  list(orgdb = orgdb, package = pkg, status = "ok")
}

interaction_orgdb_keytype <- function(orgdb, requested_keytype = NULL) {
  available <- tryCatch(AnnotationDbi::keytypes(orgdb), error = function(e) character())
  requested_keytype <- as.character(requested_keytype %||% "")
  if (nzchar(requested_keytype) && requested_keytype %in% available) {
    return(requested_keytype)
  }
  fallback <- intersect(c("GID", "UNIPROT", "UNIPROTKB", "SYMBOL", "LOCUS"), available)[1]
  if (is.na(fallback)) "" else fallback
}

interaction_orgdb_select_safe <- function(orgdb, keys, keytype, columns) {
  keys <- unique(as.character(keys))
  keys <- keys[!is.na(keys) & nzchar(keys)]
  columns <- unique(as.character(columns))
  columns <- columns[!is.na(columns) & nzchar(columns)]
  if (length(keys) < 1 || !nzchar(keytype) || length(columns) < 1) {
    return(data.table())
  }
  out <- tryCatch(
    suppressMessages(suppressWarnings(AnnotationDbi::select(orgdb, keys = keys, keytype = keytype, columns = columns))),
    error = function(e) data.frame()
  )
  as.data.table(out)
}

interaction_map_members_to_orgdb <- function(members, go_cfg = list()) {
  loaded <- interaction_load_orgdb(go_cfg)
  if (!identical(loaded$status, "ok")) {
    return(list(members = data.table(), orgdb = loaded$orgdb, package = loaded$package, keytype = "", status = loaded$status))
  }
  orgdb <- loaded$orgdb
  keytype <- interaction_orgdb_keytype(orgdb, go_cfg$keytype %||% "GID")
  if (!nzchar(keytype)) {
    return(list(members = data.table(), orgdb = orgdb, package = loaded$package, keytype = "", status = "no_supported_orgdb_keytype"))
  }
  available_columns <- tryCatch(AnnotationDbi::columns(orgdb), error = function(e) character())
  wanted_columns <- unique(c(keytype, "SYMBOL", "GOALL", "ONTOLOGYALL", "GO", "ONTOLOGY"))
  wanted_columns <- intersect(wanted_columns, available_columns)
  if (!keytype %in% wanted_columns) {
    wanted_columns <- c(keytype, wanted_columns)
  }

  member_keys <- unique(as.data.table(members)[, .(
    complex_id = as.character(complex_id),
    entity_id = as.character(entity_id),
    protein_id = as.character(protein_id),
    gene_name = as.character(gene_name)
  )])

  by_protein <- interaction_orgdb_select_safe(orgdb, member_keys$protein_id, keytype, wanted_columns)
  if (nrow(by_protein) > 0) {
    setnames(by_protein, keytype, "go_key", skip_absent = TRUE)
    by_protein <- unique(by_protein[, .(
      protein_id = as.character(go_key),
      go_key = as.character(go_key),
      orgdb_symbol = if ("SYMBOL" %in% names(by_protein)) as.character(SYMBOL) else NA_character_,
      go_id = if ("GOALL" %in% names(by_protein)) as.character(GOALL) else if ("GO" %in% names(by_protein)) as.character(GO) else NA_character_,
      go_ontology = if ("ONTOLOGYALL" %in% names(by_protein)) as.character(ONTOLOGYALL) else if ("ONTOLOGY" %in% names(by_protein)) as.character(ONTOLOGY) else NA_character_
    )])
    by_protein <- by_protein[!is.na(protein_id) & nzchar(protein_id)]
  } else {
    by_protein <- data.table(protein_id = character(), go_key = character(), orgdb_symbol = character(), go_id = character(), go_ontology = character())
  }

  by_gene <- data.table()
  if ("SYMBOL" %in% tryCatch(AnnotationDbi::keytypes(orgdb), error = function(e) character())) {
    by_gene <- interaction_orgdb_select_safe(orgdb, member_keys$gene_name, "SYMBOL", wanted_columns)
    if (nrow(by_gene) > 0 && keytype %in% names(by_gene)) {
      by_gene <- unique(by_gene[, .(
        gene_name = as.character(SYMBOL),
        go_key = as.character(get(keytype)),
        orgdb_symbol = as.character(SYMBOL),
        go_id = if ("GOALL" %in% names(by_gene)) as.character(GOALL) else if ("GO" %in% names(by_gene)) as.character(GO) else NA_character_,
        go_ontology = if ("ONTOLOGYALL" %in% names(by_gene)) as.character(ONTOLOGYALL) else if ("ONTOLOGY" %in% names(by_gene)) as.character(ONTOLOGY) else NA_character_
      )])
      by_gene <- by_gene[!is.na(gene_name) & nzchar(gene_name) & !is.na(go_key) & nzchar(go_key)]
    } else {
      by_gene <- data.table()
    }
  }
  if (nrow(by_gene) < 1) {
    by_gene <- data.table(gene_name = character(), go_key = character(), orgdb_symbol = character(), go_id = character(), go_ontology = character())
  }

  protein_map <- by_protein[, .(
    go_key = as.character(interaction_first_non_na(go_key)),
    orgdb_symbol = as.character(interaction_first_non_na(orgdb_symbol)),
    go_terms = interaction_collapse_unique(go_id),
    go_ontologies = interaction_collapse_unique(go_ontology)
  ), by = protein_id]
  gene_map <- by_gene[, .(
    go_key_by_gene = as.character(interaction_first_non_na(go_key)),
    orgdb_symbol_by_gene = as.character(interaction_first_non_na(orgdb_symbol)),
    go_terms_by_gene = interaction_collapse_unique(go_id),
    go_ontologies_by_gene = interaction_collapse_unique(go_ontology)
  ), by = gene_name]

  member_keys <- merge(member_keys, protein_map, by = "protein_id", all.x = TRUE, sort = FALSE)
  member_keys <- merge(member_keys, gene_map, by = "gene_name", all.x = TRUE, sort = FALSE)
  member_keys[, `:=`(
    go_key = fifelse(!is.na(go_key) & nzchar(go_key), go_key, go_key_by_gene),
    orgdb_symbol = fifelse(!is.na(orgdb_symbol) & nzchar(orgdb_symbol), orgdb_symbol, orgdb_symbol_by_gene),
    go_terms = fifelse(!is.na(go_terms) & nzchar(go_terms), go_terms, go_terms_by_gene),
    go_ontologies = fifelse(!is.na(go_ontologies) & nzchar(go_ontologies), go_ontologies, go_ontologies_by_gene)
  )]
  member_keys[, c("go_key_by_gene", "orgdb_symbol_by_gene", "go_terms_by_gene", "go_ontologies_by_gene") := NULL]
  member_keys[, go_n_terms := lengths(strsplit(fifelse(is.na(go_terms), "", go_terms), ";", fixed = TRUE))]
  member_keys[is.na(go_terms) | !nzchar(go_terms), go_n_terms := 0L]
  member_keys[, go_mapping_status := fifelse(!is.na(go_key) & nzchar(go_key), "mapped", "unmapped")]
  list(members = member_keys, orgdb = orgdb, package = loaded$package, keytype = keytype, status = "ok")
}

interaction_gosemsim_semdata <- function(orgdb, ontologies, keytype, measure = "Wang") {
  ontologies <- unique(toupper(as.character(ontologies)))
  ontologies <- intersect(ontologies, c("BP", "MF", "CC"))
  if (length(ontologies) < 1) ontologies <- c("BP", "MF")
  compute_ic <- !identical(tolower(as.character(measure %||% "Wang")), "wang")
  out <- list()
  for (ont in ontologies) {
    out[[ont]] <- tryCatch(
      suppressMessages(GOSemSim::godata(orgdb, ont = ont, keytype = keytype, computeIC = compute_ic)),
      error = function(e) NULL
    )
  }
  out[!vapply(out, is.null, logical(1))]
}

interaction_combine_similarity_values <- function(values, method = "max") {
  values <- interaction_safe_numeric(values)
  values <- values[is.finite(values)]
  if (length(values) < 1) return(NA_real_)
  method <- tolower(as.character(method %||% "max"))
  if (identical(method, "mean")) return(mean(values))
  if (identical(method, "median")) return(stats::median(values))
  if (identical(method, "min")) return(min(values))
  max(values)
}

interaction_gosemsim_pairwise_for_group <- function(member_dt,
                                                    semdata_by_ontology,
                                                    measure = "Wang",
                                                    combine = "BMA",
                                                    ontology_combine = "max") {
  one <- unique(as.data.table(member_dt)[!is.na(go_key) & nzchar(go_key), .(
    complex_id = as.character(complex_id),
    entity_id = as.character(entity_id),
    protein_id = as.character(protein_id),
    gene_name = as.character(gene_name),
    go_key = as.character(go_key),
    go_terms = as.character(go_terms)
  )], by = "entity_id")
  if (nrow(one) < 2 || length(semdata_by_ontology) < 1) {
    return(data.table())
  }
  combos <- utils::combn(seq_len(nrow(one)), 2)
  pair_dt <- data.table(
    complex_id = one$complex_id[[1]],
    entity_id_a = one$entity_id[combos[1, ]],
    entity_id_b = one$entity_id[combos[2, ]],
    protein_id_a = one$protein_id[combos[1, ]],
    protein_id_b = one$protein_id[combos[2, ]],
    gene_name_a = one$gene_name[combos[1, ]],
    gene_name_b = one$gene_name[combos[2, ]],
    go_key_a = one$go_key[combos[1, ]],
    go_key_b = one$go_key[combos[2, ]]
  )
  ont_cols <- character()
  unique_keys <- unique(one$go_key)
  for (ont in names(semdata_by_ontology)) {
    sim_mat <- tryCatch(
      suppressMessages(GOSemSim::mgeneSim(unique_keys, semData = semdata_by_ontology[[ont]], measure = measure, combine = combine)),
      error = function(e) NULL
    )
    col <- paste0("go_similarity_", tolower(ont))
    ont_cols <- c(ont_cols, col)
    if (is.null(sim_mat) || length(sim_mat) < 1) {
      pair_dt[, (col) := NA_real_]
      next
    }
    sim_mat <- as.matrix(sim_mat)
    pair_dt[, (col) := vapply(seq_len(.N), function(i) {
      a <- go_key_a[[i]]
      b <- go_key_b[[i]]
      if (!a %in% rownames(sim_mat) || !b %in% colnames(sim_mat)) return(NA_real_)
      as.numeric(sim_mat[a, b])
    }, numeric(1))]
  }
  pair_dt[, go_similarity := apply(.SD, 1, interaction_combine_similarity_values, method = ontology_combine), .SDcols = ont_cols]
  pair_dt[, `:=`(
    go_similarity_method = paste0("GOSemSim_", measure),
    go_similarity_ontology_combine = ontology_combine,
    go_similarity_ontologies = paste(names(semdata_by_ontology), collapse = ";")
  )]
  pair_dt[]
}

interaction_gosemsim_member_scores <- function(pairwise) {
  pairwise <- as.data.table(pairwise)
  if (nrow(pairwise) < 1) {
    return(data.table())
  }
  member_score <- rbindlist(list(
    pairwise[, .(complex_id, entity_id = entity_id_a, go_similarity)],
    pairwise[, .(complex_id, entity_id = entity_id_b, go_similarity)]
  ), fill = TRUE)
  member_score[, .(
    go_member_median_similarity = if (all(is.na(go_similarity))) NA_real_ else stats::median(go_similarity, na.rm = TRUE)
  ), by = .(complex_id, entity_id)]
}

interaction_gosemsim_baseline_from_reference <- function(cfg,
                                                         go_cfg,
                                                         semdata_by_ontology,
                                                         orgdb,
                                                         keytype,
                                                         measure = "Wang",
                                                         combine = "BMA",
                                                         ontology_combine = "max") {
  base_cfg <- go_cfg$baseline_from_known_complexes %||% list()
  if (!isTRUE(base_cfg$enabled %||% FALSE)) {
    return(list(threshold = NA_real_, status = "disabled", pairwise = data.table(), member_scores = data.table()))
  }
  ref_cfg <- list(
    reference_file = base_cfg$reference_file %||% (go_cfg$known_complex_reference_file %||% NULL),
    min_reference_members = base_cfg$min_reference_members %||% 2
  )
  if (is.null(ref_cfg$reference_file) && !is.null(go_cfg$reference_file)) {
    ref_cfg$reference_file <- go_cfg$reference_file
  }
  loaded <- interaction_load_known_complex_reference(cfg, ref_cfg)
  ref <- as.data.table(loaded$reference)
  if (nrow(ref) < 1) {
    return(list(threshold = NA_real_, status = loaded$status, pairwise = data.table(), member_scores = data.table()))
  }
  ref_members <- unique(ref[, .(
    complex_id = as.character(reference_complex_id),
    entity_id = fifelse(!is.na(reference_protein_id) & nzchar(reference_protein_id), as.character(reference_protein_id), as.character(reference_gene_name)),
    protein_id = as.character(reference_protein_id),
    gene_name = as.character(reference_gene_name)
  )])
  mapped <- interaction_map_members_to_orgdb(ref_members, go_cfg)
  ref_keys <- mapped$members
  if (nrow(ref_keys) < 1) {
    return(list(threshold = NA_real_, status = paste0("reference_", mapped$status), pairwise = data.table(), member_scores = data.table()))
  }
  pairwise_list <- lapply(split(ref_keys, ref_keys$complex_id), function(one) {
    interaction_gosemsim_pairwise_for_group(
      one,
      semdata_by_ontology = semdata_by_ontology,
      measure = measure,
      combine = combine,
      ontology_combine = ontology_combine
    )
  })
  pairwise <- rbindlist(pairwise_list, fill = TRUE)
  member_scores <- interaction_gosemsim_member_scores(pairwise)
  values <- member_scores$go_member_median_similarity
  values <- values[is.finite(values)]
  min_scores <- as.integer(interaction_safe_numeric(base_cfg$min_pairwise_scores %||% 10)[1])
  if (!is.finite(min_scores) || min_scores < 1) min_scores <- 10L
  if (length(values) < min_scores) {
    return(list(threshold = NA_real_, status = "insufficient_reference_similarity_scores", pairwise = pairwise, member_scores = member_scores))
  }
  statistic <- tolower(as.character(base_cfg$statistic %||% "quantile"))
  threshold <- if (identical(statistic, "median")) {
    stats::median(values, na.rm = TRUE)
  } else if (identical(statistic, "mean")) {
    mean(values, na.rm = TRUE)
  } else {
    q <- interaction_safe_numeric(base_cfg$quantile %||% 0.25)[1]
    if (!is.finite(q)) q <- 0.25
    q <- max(0, min(1, q))
    as.numeric(stats::quantile(values, probs = q, na.rm = TRUE, names = FALSE))
  }
  list(
    threshold = threshold,
    status = "ok",
    pairwise = pairwise,
    member_scores = member_scores,
    n_reference_complexes = uniqueN(ref_keys$complex_id),
    n_reference_pairwise_scores = nrow(pairwise),
    n_reference_member_scores = length(values),
    baseline_statistic = statistic,
    baseline_quantile = interaction_safe_numeric(base_cfg$quantile %||% NA_real_)[1]
  )
}

interaction_go_min_annotated_members <- function(go_cfg) {
  minimum <- as.integer(interaction_safe_numeric(go_cfg$min_annotated_members %||% 2)[1])
  if (is.finite(minimum) && minimum >= 2L) minimum else 2L
}

interaction_gosemsim_similarity_qc <- function(complexes, cfg, go_cfg = list()) {
  summary <- data.table::copy(as.data.table(complexes$summary %||% data.table()))
  members <- data.table::copy(as.data.table(complexes$members %||% data.table()))
  if (nrow(summary) < 1 || nrow(members) < 1 || !"complex_id" %in% names(members)) {
    return(list(summary = summary, members = members, pairwise = data.table(), baseline = data.table(), status = "no_candidate_complexes"))
  }
  if (!requireNamespace("GOSemSim", quietly = TRUE)) {
    return(list(summary = summary, members = members, pairwise = data.table(), baseline = data.table(), status = "gosemsim_not_installed"))
  }
  mapped <- interaction_map_members_to_orgdb(members, go_cfg)
  if (!identical(mapped$status, "ok")) {
    return(list(summary = summary, members = members, pairwise = data.table(), baseline = data.table(), status = mapped$status))
  }
  member_keys <- mapped$members
  orgdb <- mapped$orgdb
  keytype <- mapped$keytype
  measure <- as.character(go_cfg$measure %||% "Wang")
  combine <- as.character(go_cfg$combine %||% "BMA")
  ontology_combine <- as.character(go_cfg$ontology_combine %||% "max")
  semdata_by_ontology <- interaction_gosemsim_semdata(
    orgdb,
    ontologies = go_cfg$ontologies %||% c("BP", "MF"),
    keytype = keytype,
    measure = measure
  )
  if (length(semdata_by_ontology) < 1) {
    return(list(summary = summary, members = members, pairwise = data.table(), baseline = data.table(), status = "no_gosemsim_semdata"))
  }

  min_annotated <- interaction_go_min_annotated_members(go_cfg)

  annotated_members <- member_keys[go_mapping_status == "mapped" & go_n_terms > 0]

  pairwise_list <- lapply(split(annotated_members, annotated_members$complex_id), function(one) {
    if (nrow(one) < min_annotated) return(data.table())

    interaction_gosemsim_pairwise_for_group(
      one,
      semdata_by_ontology = semdata_by_ontology,
      measure = measure,
      combine = combine,
      ontology_combine = ontology_combine
    )
  })
  pairwise <- rbindlist(pairwise_list, fill = TRUE)
  member_scores <- interaction_gosemsim_member_scores(pairwise)
  if (nrow(member_scores) > 0) {
    member_keys <- merge(member_keys, member_scores, by = c("complex_id", "entity_id"), all.x = TRUE, sort = FALSE)
  } else {
    member_keys[, go_member_median_similarity := NA_real_]
  }

  baseline <- interaction_gosemsim_baseline_from_reference(
    cfg,
    go_cfg,
    semdata_by_ontology = semdata_by_ontology,
    orgdb = orgdb,
    keytype = keytype,
    measure = measure,
    combine = combine,
    ontology_combine = ontology_combine
  )
  fallback_threshold <- interaction_safe_numeric(go_cfg$threshold %||% 0.8)[1]
  if (!is.finite(fallback_threshold)) fallback_threshold <- 0.8
  threshold <- baseline$threshold
  threshold_source <- if (is.finite(threshold)) "known_complex_baseline" else "configured_fallback"
  if (!is.finite(threshold)) threshold <- fallback_threshold

  member_keys[, go_member_similarity_pass := go_member_median_similarity >= threshold]
  member_keys[, go_member_qc_action := fifelse(
    go_mapping_status != "mapped" | go_n_terms < 1L,
    "go_not_available",
    fifelse(!is.finite(go_member_median_similarity), "insufficient_member_similarity", fifelse(go_member_similarity_pass %in% TRUE, "pass", "exclude_low_go_similarity"))
  )]

  member_update <- member_keys[, .(
    complex_id,
    entity_id,
    go_key,
    orgdb_symbol,
    go_terms,
    go_ontologies,
    go_n_terms,
    go_mapping_status,
    go_member_median_similarity,
    go_member_similarity_pass,
    go_member_qc_action
  )]
  members <- merge(members, member_update, by = c("complex_id", "entity_id"), all.x = TRUE, sort = FALSE, suffixes = c("", "_qc"))
  for (col in c("go_key", "orgdb_symbol", "go_terms", "go_ontologies", "go_n_terms", "go_mapping_status", "go_member_median_similarity", "go_member_similarity_pass", "go_member_qc_action")) {
    qc_col <- paste0(col, "_qc")
    if (qc_col %in% names(members)) {
      missing <- is.na(members[[col]]) | !nzchar(as.character(members[[col]]))
      data.table::set(members, i = which(missing), j = col, value = members[[qc_col]][missing])
      members[, (qc_col) := NULL]
    }
  }

  go_summary <- member_keys[, .(
    go_similarity_status = if (sum(go_mapping_status == "mapped" & go_n_terms > 0L) < min_annotated) "insufficient_annotated_members" else "ok",
    go_similarity_method = paste0("GOSemSim_", measure),
    go_annotation_source = mapped$package,
    go_similarity_keytype = keytype,
    go_similarity_ontologies = paste(names(semdata_by_ontology), collapse = ";"),
    go_similarity_threshold = threshold,
    go_similarity_threshold_source = threshold_source,
    go_baseline_status = baseline$status %||% NA_character_,
    go_baseline_threshold = baseline$threshold %||% NA_real_,
    go_baseline_n_reference_complexes = baseline$n_reference_complexes %||% NA_integer_,
    go_baseline_n_reference_member_scores = baseline$n_reference_member_scores %||% NA_integer_,
    go_n_annotated_members = sum(go_mapping_status == "mapped" & go_n_terms > 0L),
    go_median_pairwise_similarity = {
      vals <- if (nrow(pairwise) > 0) pairwise[complex_id == .BY$complex_id]$go_similarity else NA_real_
      vals <- vals[is.finite(vals)]
      if (length(vals) < 1) NA_real_ else stats::median(vals, na.rm = TRUE)
    },
    go_min_member_median_similarity = {
      vals <- go_member_median_similarity[is.finite(go_member_median_similarity)]
      if (length(vals) < 1) NA_real_ else min(vals, na.rm = TRUE)
    },
    go_low_similarity_members = interaction_collapse_unique(entity_id[go_member_qc_action == "exclude_low_go_similarity"]),
    go_qc_retained_entities = interaction_collapse_unique(entity_id[go_member_qc_action != "exclude_low_go_similarity"]),
    go_qc_excluded_entities = interaction_collapse_unique(entity_id[go_member_qc_action == "exclude_low_go_similarity"])
  ), by = complex_id]

  go_summary[
    go_similarity_status == "ok" & !is.finite(go_median_pairwise_similarity),
    go_similarity_status := "insufficient_member_similarity"
  ]

  go_summary[, go_qc_action := fifelse(
    go_similarity_status != "ok",
    "go_not_available",
    fifelse(nzchar(go_low_similarity_members), "review_low_go_similarity", "pass_go_similarity")
  )]
  summary <- merge(summary, go_summary, by = "complex_id", all.x = TRUE, sort = FALSE)
  summary[is.na(go_similarity_status), `:=`(
    go_similarity_status = "not_evaluated",
    go_similarity_method = paste0("GOSemSim_", measure),
    go_annotation_source = mapped$package,
    go_similarity_keytype = keytype,
    go_similarity_ontologies = paste(names(semdata_by_ontology), collapse = ";"),
    go_similarity_threshold = threshold,
    go_similarity_threshold_source = threshold_source,
    go_baseline_status = baseline$status %||% NA_character_,
    go_baseline_threshold = baseline$threshold %||% NA_real_,
    go_n_annotated_members = 0L,
    go_qc_action = "go_not_available"
  )]
  baseline_table <- data.table(
    go_baseline_status = baseline$status %||% NA_character_,
    go_baseline_threshold = baseline$threshold %||% NA_real_,
    go_baseline_statistic = baseline$baseline_statistic %||% NA_character_,
    go_baseline_quantile = baseline$baseline_quantile %||% NA_real_,
    go_baseline_n_reference_complexes = baseline$n_reference_complexes %||% NA_integer_,
    go_baseline_n_reference_pairwise_scores = baseline$n_reference_pairwise_scores %||% NA_integer_,
    go_baseline_n_reference_member_scores = baseline$n_reference_member_scores %||% NA_integer_
  )
  list(summary = summary, members = members, pairwise = pairwise, baseline = baseline_table, status = "ok")
}

interaction_go_filtered_complexes <- function(complexes, min_entities = 2) {
  summary <- data.table::copy(as.data.table(complexes$summary %||% data.table()))
  members <- data.table::copy(as.data.table(complexes$members %||% data.table()))
  if (nrow(summary) < 1 || nrow(members) < 1 || !"go_member_qc_action" %in% names(members)) {
    return(list(summary = data.table(), members = data.table()))
  }
  min_entities <- as.integer(interaction_safe_numeric(min_entities)[1])
  if (!is.finite(min_entities) || min_entities < 2) min_entities <- 2L

  complex_qc_cols <- intersect(
    c(
      "complex_id", "go_qc_excluded_entities", "go_similarity_threshold",
      "go_similarity_threshold_source", "go_baseline_threshold",
      "go_baseline_status", "go_median_pairwise_similarity",
      "go_min_member_median_similarity"
    ),
    names(summary)
  )
  if (length(complex_qc_cols) > 1) {
    members <- merge(
      members,
      summary[, ..complex_qc_cols],
      by = "complex_id",
      all.x = TRUE,
      sort = FALSE
    )
  }

  scored_complexes <- summary[
    go_similarity_status == "ok" & is.finite(go_median_pairwise_similarity),
    complex_id
  ]

  filtered_members <- members[
    complex_id %in% scored_complexes & !go_member_qc_action %in% "exclude_low_go_similarity"
  ]
  if (nrow(filtered_members) < 1) {
    return(list(summary = data.table(), members = data.table()))
  }
  filtered_summary <- filtered_members[, .(
    parent_complex_id = complex_id[[1]],
    complex_calling_mode = as.character(interaction_first_non_na(complex_calling_mode)),
    n_entities = uniqueN(entity_id),
    n_proteins = uniqueN(protein_id),
    n_feature_nodes = .N,
    n_go_retained_entities = uniqueN(entity_id),
    n_go_excluded_entities = {
      original <- unique(members[complex_id == .BY$complex_id]$entity_id)
      retained <- unique(entity_id)
      length(setdiff(original, retained))
    },
    genes = interaction_collapse_unique(gene_name),
    proteins = interaction_collapse_unique(protein_id),
    entities = interaction_collapse_unique(entity_id),
    go_filter_status = {
      original <- uniqueN(members[complex_id == .BY$complex_id]$entity_id)
      if (uniqueN(entity_id) == original) "unchanged_after_go_filter" else "member_excluded_by_go_filter"
    },
    go_qc_excluded_entities = as.character(interaction_first_non_na(go_qc_excluded_entities)),
    go_similarity_threshold = as.numeric(interaction_first_non_na(go_similarity_threshold)),
    go_similarity_threshold_source = as.character(interaction_first_non_na(go_similarity_threshold_source)),
    go_baseline_threshold = as.numeric(interaction_first_non_na(go_baseline_threshold)),
    go_baseline_status = as.character(interaction_first_non_na(go_baseline_status)),
    go_median_pairwise_similarity = as.numeric(interaction_first_non_na(go_median_pairwise_similarity)),
    go_min_member_median_similarity = as.numeric(interaction_first_non_na(go_min_member_median_similarity))
  ), by = complex_id]
  filtered_summary[, go_filtered_complex_id := paste0(complex_id, "_go_filtered")]
  filtered_summary <- filtered_summary[n_entities >= min_entities]
  if (nrow(filtered_summary) < 1) {
    return(list(summary = data.table(), members = data.table()))
  }
  filtered_members <- merge(
    filtered_members,
    filtered_summary[, .(complex_id, go_filtered_complex_id)],
    by = "complex_id",
    all = FALSE,
    sort = FALSE
  )
  setcolorder(filtered_summary, intersect(
    c(
      "go_filtered_complex_id", "parent_complex_id", "complex_id", "complex_calling_mode",
      "n_entities", "n_proteins", "n_feature_nodes", "n_go_retained_entities",
      "n_go_excluded_entities", "go_filter_status", "go_qc_excluded_entities",
      "go_similarity_threshold", "go_similarity_threshold_source", "go_baseline_threshold",
      "go_baseline_status", "go_median_pairwise_similarity", "go_min_member_median_similarity",
      "genes", "proteins", "entities"
    ),
    names(filtered_summary)
  ))
  list(summary = filtered_summary, members = filtered_members)
}

interaction_go_similarity_qc <- function(complexes, cfg, go_cfg = list()) {
  summary <- data.table::copy(as.data.table(complexes$summary %||% data.table()))
  members <- data.table::copy(as.data.table(complexes$members %||% data.table()))
  if (nrow(summary) < 1 || nrow(members) < 1 || !"complex_id" %in% names(members)) {
    return(list(summary = summary, members = members, pairwise = data.table(), status = "no_candidate_complexes"))
  }

  method <- tolower(as.character(go_cfg$method %||% "go_term_jaccard"))
  if (identical(method, "gosemsim") || nzchar(as.character(go_cfg$orgdb_package %||% ""))) {
    gosem <- interaction_gosemsim_similarity_qc(complexes, cfg, go_cfg)
    if (identical(gosem$status, "ok")) return(gosem)

    if (!isTRUE(go_cfg$fallback_to_go_term_jaccard %||% TRUE)) {
      gosem$summary[, `:=`(
        go_similarity_status = gosem$status,
        go_qc_action = "go_not_available"
      )]

      gosem$members[, go_member_qc_action := "go_not_available"]

      return(gosem)
    }
  }

  threshold <- interaction_safe_numeric(go_cfg$threshold %||% 0.8)[1]
  if (!is.finite(threshold)) threshold <- 0.8
  min_annotated <- interaction_go_min_annotated_members(go_cfg)

  go_loaded <- interaction_load_go_annotations(cfg, go_cfg)
  go_ann <- as.data.table(go_loaded$annotations)
  if (nrow(go_ann) < 1) {
    members[, `:=`(
      go_terms = NA_character_,
      go_n_terms = NA_integer_,
      go_member_median_similarity = NA_real_,
      go_member_similarity_pass = NA,
      go_member_qc_action = "go_not_available"
    )]

    summary[, `:=`(
      go_similarity_status = go_loaded$status,
      go_similarity_method = go_loaded$method,
      go_annotation_source = go_loaded$source_file,
      go_similarity_threshold = threshold,
      go_n_annotated_members = 0L,
      go_median_pairwise_similarity = NA_real_,
      go_min_member_median_similarity = NA_real_,
      go_low_similarity_members = NA_character_,
      go_qc_action = "go_not_available"
    )]
    return(list(summary = summary, members = members, pairwise = data.table(), status = go_loaded$status))
  }

  member_keys <- unique(members[, .(
    complex_id,
    entity_id = as.character(entity_id),
    protein_id = as.character(protein_id),
    gene_name = as.character(gene_name)
  )])
  # Each observed identifier contributes one GO term set to a candidate member.
  terms_by_protein <- go_ann[
    !is.na(protein_id) & nzchar(trimws(protein_id)),
    .(go_terms_by_protein = interaction_collapse_unique(interaction_split_multi_values(go_terms))),
    by = protein_id
  ]

  terms_by_gene <- go_ann[
    !is.na(gene_name) & nzchar(trimws(gene_name)),
    .(go_terms_by_gene = interaction_collapse_unique(interaction_split_multi_values(go_terms))),
    by = gene_name
  ]

  member_keys <- merge(
    member_keys,
    terms_by_protein,
    by = "protein_id",
    all.x = TRUE,
    sort = FALSE
  )

  member_keys <- merge(
    member_keys,
    terms_by_gene,
    by = "gene_name",
    all.x = TRUE,
    sort = FALSE
  )
  member_keys[, go_terms := fifelse(
    !is.na(go_terms_by_protein) & nzchar(go_terms_by_protein),
    go_terms_by_protein,
    go_terms_by_gene
  )]
  member_keys[, go_terms_by_protein := NULL]
  member_keys[, go_terms_by_gene := NULL]
  member_keys[, go_n_terms := lengths(strsplit(fifelse(is.na(go_terms), "", go_terms), ";", fixed = TRUE))]
  member_keys[is.na(go_terms) | !nzchar(go_terms), go_n_terms := 0L]

  use_ancestors <- isTRUE(go_cfg$use_go_ancestors_if_available %||% TRUE)
  member_keys[, go_term_set := lapply(strsplit(fifelse(is.na(go_terms), "", go_terms), ";", fixed = TRUE), function(x) {
    interaction_go_expand_terms(x, use_ancestors = use_ancestors)
  })]

  pairwise_list <- list()
  member_score_list <- list()
  for (cid in unique(member_keys$complex_id)) {
    one <- member_keys[complex_id == cid & go_n_terms > 0]
    if (nrow(one) < min_annotated) next
    combos <- utils::combn(seq_len(nrow(one)), 2)
    pair_dt <- data.table(
      complex_id = cid,
      entity_id_a = one$entity_id[combos[1, ]],
      entity_id_b = one$entity_id[combos[2, ]],
      protein_id_a = one$protein_id[combos[1, ]],
      protein_id_b = one$protein_id[combos[2, ]],
      gene_name_a = one$gene_name[combos[1, ]],
      gene_name_b = one$gene_name[combos[2, ]],
      go_similarity = vapply(seq_len(ncol(combos)), function(i) {
        interaction_set_jaccard(one$go_term_set[[combos[1, i]]], one$go_term_set[[combos[2, i]]])
      }, numeric(1))
    )
    pairwise_list[[cid]] <- pair_dt
    member_score <- rbindlist(list(
      pair_dt[, .(entity_id = entity_id_a, go_similarity)],
      pair_dt[, .(entity_id = entity_id_b, go_similarity)]
    ), fill = TRUE)
    member_score <- member_score[, .(
      go_member_median_similarity = if (all(is.na(go_similarity))) NA_real_ else stats::median(go_similarity, na.rm = TRUE)
    ), by = entity_id]
    member_score[, complex_id := cid]
    member_score_list[[cid]] <- member_score
  }

  pairwise <- rbindlist(pairwise_list, fill = TRUE)
  member_scores <- rbindlist(member_score_list, fill = TRUE)
  if (nrow(member_scores) > 0) {
    member_keys <- merge(member_keys, member_scores, by = c("complex_id", "entity_id"), all.x = TRUE, sort = FALSE)
  } else {
    member_keys[, go_member_median_similarity := NA_real_]
  }
  member_keys[, go_member_similarity_pass := go_member_median_similarity >= threshold]
  member_keys[, go_member_qc_action := fcase(
    go_n_terms < 1, "go_not_available",
    !is.finite(go_member_median_similarity), "insufficient_member_similarity",
    go_member_similarity_pass, "pass",
    default = "exclude_low_go_similarity"
  )]

  member_update <- member_keys[, .(
    complex_id,
    entity_id,
    go_terms,
    go_n_terms,
    go_member_median_similarity,
    go_member_similarity_pass,
    go_member_qc_action
  )]
  members[member_update, on = .(complex_id, entity_id), `:=`(
    go_terms = i.go_terms,
    go_n_terms = i.go_n_terms,
    go_member_median_similarity = i.go_member_median_similarity,
    go_member_similarity_pass = i.go_member_similarity_pass,
    go_member_qc_action = i.go_member_qc_action
  )]

  go_summary <- member_keys[, .(
    go_similarity_status = if (.N < min_annotated || sum(go_n_terms > 0, na.rm = TRUE) < min_annotated) "insufficient_annotated_members" else "ok",
    go_similarity_method = go_loaded$method,
    go_annotation_source = go_loaded$source_file,
    go_similarity_threshold = threshold,
    go_similarity_threshold_source = "configured",
    go_baseline_threshold = NA_real_,
    go_baseline_status = NA_character_,
    go_n_annotated_members = sum(go_n_terms > 0, na.rm = TRUE),
    go_median_pairwise_similarity = {
      vals <- if (nrow(pairwise) > 0) pairwise[complex_id == .BY$complex_id]$go_similarity else NA_real_
      vals <- vals[is.finite(vals)]
      if (length(vals) < 1) NA_real_ else stats::median(vals, na.rm = TRUE)
    },
    go_min_member_median_similarity = {
      vals <- go_member_median_similarity[is.finite(go_member_median_similarity)]
      if (length(vals) < 1) NA_real_ else min(vals, na.rm = TRUE)
    },
    go_low_similarity_members = interaction_collapse_unique(entity_id[go_member_qc_action == "exclude_low_go_similarity"]),
    go_qc_retained_entities = interaction_collapse_unique(entity_id[go_member_qc_action != "exclude_low_go_similarity"]),
    go_qc_excluded_entities = interaction_collapse_unique(entity_id[go_member_qc_action == "exclude_low_go_similarity"])
  ), by = complex_id]
  go_summary[, go_qc_action := fifelse(
    go_similarity_status != "ok",
    "go_not_available",
    fifelse(nzchar(go_low_similarity_members), "review_low_go_similarity", "pass_go_similarity")
  )]
  summary <- merge(summary, go_summary, by = "complex_id", all.x = TRUE, sort = FALSE)
  summary[is.na(go_similarity_status), `:=`(
    go_similarity_status = "not_evaluated",
    go_similarity_method = go_loaded$method,
    go_annotation_source = go_loaded$source_file,
    go_similarity_threshold = threshold,
    go_n_annotated_members = 0L,
    go_qc_action = "go_not_available"
  )]

  list(summary = summary, members = members, pairwise = pairwise, status = "ok")
}

interaction_load_known_complex_reference <- function(cfg, ref_cfg = list()) {
  configured_path <- interaction_resolve_optional_path(cfg, ref_cfg$reference_file %||% "")
  candidate_paths <- c(
    configured_path,
    file.path(cfg$root_dir %||% getwd(), "reports", "manual_known_complex_mapping", "complex_portal_ecoli_members_with_synechocystis_gene_name_matches.tsv"),
    file.path(cfg$root_dir %||% getwd(), "data", "output", "known_complexes", "known_complex_hypotheses_enriched.tsv"),
    file.path(cfg$root_dir %||% getwd(), "data", "output", "known_complexes", "known_complex_hypotheses_ccprofiler.tsv")
  )
  reference_path <- interaction_first_existing_path(candidate_paths)
  if (!nzchar(reference_path)) {
    return(list(reference = data.table(), source_file = "", status = "missing_reference_file"))
  }
  dt <- tryCatch(data.table::fread(reference_path), error = function(e) data.table())
  if (nrow(dt) < 1) {
    return(list(reference = data.table(), source_file = reference_path, status = "empty_reference_file"))
  }

  complex_id_col <- intersect(c("complex_id", "source_complex_id", "reference_complex_id"), names(dt))[1]
  complex_name_col <- intersect(c("complex_name", "source_complex_name", "reference_complex_name"), names(dt))[1]
  if (is.na(complex_id_col)) {
    return(list(reference = data.table(), source_file = reference_path, status = "missing_reference_complex_id_column"))
  }
  if (is.na(complex_name_col)) {
    dt[, reference_complex_name_fallback := as.character(get(complex_id_col))]
    complex_name_col <- "reference_complex_name_fallback"
  }

  if (all(c("synechocystis_gene_match_uniprot", "synechocystis_gene_match_primary_gene") %in% names(dt))) {
    ref <- dt[!is.na(synechocystis_gene_match_uniprot) & nzchar(as.character(synechocystis_gene_match_uniprot)), .(
      reference_complex_id = as.character(get(complex_id_col)),
      reference_complex_name = as.character(get(complex_name_col)),
      reference_protein_id = as.character(synechocystis_gene_match_uniprot),
      reference_gene_name = as.character(synechocystis_gene_match_primary_gene)
    )]
  } else if ("protein_id" %in% names(dt)) {
    ref <- dt[, .(
      reference_complex_id = as.character(get(complex_id_col)),
      reference_complex_name = as.character(get(complex_name_col)),
      reference_protein_id = as.character(protein_id),
      reference_gene_name = if ("gene_name" %in% names(dt)) as.character(gene_name) else NA_character_
    )]
  } else if ("synechocystis_gene_name_match_genes" %in% names(dt)) {
    rows <- lapply(seq_len(nrow(dt)), function(i) {
      genes <- interaction_split_multi_values(dt[["synechocystis_gene_name_match_genes"]][[i]])
      if (length(genes) < 1) {
        return(NULL)
      }
      data.table(
        reference_complex_id = as.character(dt[[complex_id_col]][[i]]),
        reference_complex_name = as.character(dt[[complex_name_col]][[i]]),
        reference_gene_name = genes,
        reference_protein_id = NA_character_
      )
    })
    ref <- rbindlist(rows, fill = TRUE)
  } else {
    return(list(reference = data.table(), source_file = reference_path, status = "unsupported_reference_columns"))
  }

  min_members <- as.integer(interaction_safe_numeric(ref_cfg$min_reference_members %||% 2)[1])
  if (!is.finite(min_members) || min_members < 2) min_members <- 2L
  ref <- unique(ref[(!is.na(reference_protein_id) & nzchar(reference_protein_id)) | (!is.na(reference_gene_name) & nzchar(reference_gene_name))])
  if (nrow(ref) < 1) {
    return(list(reference = data.table(), source_file = reference_path, status = "no_reference_members_after_parsing"))
  }
  ref_counts <- ref[, .(
    n_reference_proteins = uniqueN(reference_protein_id[!is.na(reference_protein_id) & nzchar(reference_protein_id)]),
    n_reference_genes = uniqueN(reference_gene_name[!is.na(reference_gene_name) & nzchar(reference_gene_name)])
  ), by = .(reference_complex_id, reference_complex_name)]
  ref_counts <- ref_counts[pmax(n_reference_proteins, n_reference_genes, na.rm = TRUE) >= min_members]
  ref <- merge(ref, ref_counts, by = c("reference_complex_id", "reference_complex_name"), all = FALSE, sort = FALSE)
  list(reference = ref, source_file = reference_path, status = if (nrow(ref) > 0) "ok" else "no_reference_complexes_after_filter")
}

interaction_known_complex_overlap_qc <- function(complexes, cfg, ref_cfg = list()) {
  summary <- data.table::copy(as.data.table(complexes$summary %||% data.table()))
  members <- data.table::copy(as.data.table(complexes$members %||% data.table()))
  if (nrow(summary) < 1 || nrow(members) < 1 || !"complex_id" %in% names(members)) {
    return(list(summary = summary, overlaps = data.table(), status = "no_candidate_complexes"))
  }
  loaded <- interaction_load_known_complex_reference(cfg, ref_cfg)
  ref <- as.data.table(loaded$reference)
  if (nrow(ref) < 1) {
    summary[, `:=`(
      known_complex_overlap_status = loaded$status,
      known_complex_reference_source = loaded$source_file,
      known_complex_best_id = NA_character_,
      known_complex_best_name = NA_character_,
      known_complex_best_jaccard = NA_real_,
      known_complex_best_overlap_count = 0L,
      known_complex_best_overlap_basis = NA_character_,
      known_complex_best_overlap_members = NA_character_
    )]
    return(list(summary = summary, overlaps = data.table(), status = loaded$status))
  }

  cand <- unique(members[, .(
    complex_id = as.character(complex_id),
    protein_id = as.character(protein_id),
    gene_name = as.character(gene_name)
  )])
  cand_sets <- cand[, .(
    candidate_proteins = list(unique(protein_id[!is.na(protein_id) & nzchar(protein_id)])),
    candidate_genes = list(unique(gene_name[!is.na(gene_name) & nzchar(gene_name)]))
  ), by = complex_id]
  ref_sets <- ref[, .(
    reference_complex_name = as.character(interaction_first_non_na(reference_complex_name)),
    reference_proteins = list(unique(reference_protein_id[!is.na(reference_protein_id) & nzchar(reference_protein_id)])),
    reference_genes = list(unique(reference_gene_name[!is.na(reference_gene_name) & nzchar(reference_gene_name)]))
  ), by = reference_complex_id]

  overlap_list <- vector("list", nrow(cand_sets))
  for (i in seq_len(nrow(cand_sets))) {
    candidate <- cand_sets[i]
    one <- ref_sets[, {
      protein_overlap <- intersect(candidate$candidate_proteins[[1]], reference_proteins[[1]])
      protein_union <- union(candidate$candidate_proteins[[1]], reference_proteins[[1]])
      gene_overlap <- intersect(candidate$candidate_genes[[1]], reference_genes[[1]])
      gene_union <- union(candidate$candidate_genes[[1]], reference_genes[[1]])
      protein_jaccard <- if (length(protein_union) > 0) length(protein_overlap) / length(protein_union) else NA_real_
      gene_jaccard <- if (length(gene_union) > 0) length(gene_overlap) / length(gene_union) else NA_real_
      if (is.finite(protein_jaccard) && (!is.finite(gene_jaccard) || protein_jaccard >= gene_jaccard)) {
        list(
          known_complex_jaccard = protein_jaccard,
          known_complex_overlap_count = length(protein_overlap),
          known_complex_overlap_basis = "protein_id",
          known_complex_overlap_members = paste(sort(protein_overlap), collapse = ";")
        )
      } else {
        list(
          known_complex_jaccard = gene_jaccard,
          known_complex_overlap_count = length(gene_overlap),
          known_complex_overlap_basis = "gene_name",
          known_complex_overlap_members = paste(sort(gene_overlap), collapse = ";")
        )
      }
    }, by = .(reference_complex_id, reference_complex_name)]
    one[, complex_id := candidate$complex_id]
    overlap_list[[i]] <- one
  }
  overlaps <- rbindlist(overlap_list, fill = TRUE)
  overlaps <- overlaps[is.finite(known_complex_jaccard) & known_complex_overlap_count > 0]
  if (nrow(overlaps) > 0) {
    setorder(overlaps, complex_id, -known_complex_jaccard, -known_complex_overlap_count, reference_complex_id)
    top_n <- as.integer(interaction_safe_numeric(ref_cfg$top_n_per_complex %||% 5)[1])
    if (!is.finite(top_n) || top_n < 1) top_n <- 5L
    overlaps[, overlap_rank := seq_len(.N), by = complex_id]
    overlaps <- overlaps[overlap_rank <= top_n]
  }
  if (nrow(overlaps) > 0) {
    best <- overlaps[overlap_rank == 1, .(
      complex_id,
      known_complex_overlap_status = "ok",
      known_complex_reference_source = loaded$source_file,
      known_complex_best_id = reference_complex_id,
      known_complex_best_name = reference_complex_name,
      known_complex_best_jaccard = known_complex_jaccard,
      known_complex_best_overlap_count = known_complex_overlap_count,
      known_complex_best_overlap_basis = known_complex_overlap_basis,
      known_complex_best_overlap_members = known_complex_overlap_members
    )]
  } else {
    best <- data.table(
      complex_id = character(),
      known_complex_overlap_status = character(),
      known_complex_reference_source = character(),
      known_complex_best_id = character(),
      known_complex_best_name = character(),
      known_complex_best_jaccard = numeric(),
      known_complex_best_overlap_count = integer(),
      known_complex_best_overlap_basis = character(),
      known_complex_best_overlap_members = character()
    )
  }
  summary <- merge(summary, best, by = "complex_id", all.x = TRUE, sort = FALSE)
  summary[is.na(known_complex_overlap_status), `:=`(
    known_complex_overlap_status = if (loaded$status == "ok") "no_overlap" else loaded$status,
    known_complex_reference_source = loaded$source_file,
    known_complex_best_id = NA_character_,
    known_complex_best_name = NA_character_,
    known_complex_best_jaccard = NA_real_,
    known_complex_best_overlap_count = 0L,
    known_complex_best_overlap_basis = NA_character_,
    known_complex_best_overlap_members = NA_character_
  )]
  flag_threshold <- interaction_safe_numeric(ref_cfg$min_jaccard_to_flag %||% 0.2)[1]
  if (!is.finite(flag_threshold)) flag_threshold <- 0.2
  summary[, known_complex_overlap_qc_action := fifelse(
    is.finite(known_complex_best_jaccard) & known_complex_best_jaccard >= flag_threshold,
    "matches_expected_complex_prior",
    fifelse(known_complex_best_overlap_count > 0, "weak_expected_complex_overlap", "no_expected_complex_overlap")
  )]
  list(summary = summary, overlaps = overlaps, status = "ok")
}

interaction_apply_complex_biological_qc <- function(complexes, qc_params = list(), cfg) {
  complexes$go_similarity <- data.table()
  complexes$go_similarity_baseline <- data.table()
  complexes$go_filtered_summary <- data.table()
  complexes$go_filtered_members <- data.table()
  complexes$known_complex_overlap <- data.table()

  if (!isTRUE(qc_params$enabled)) return(complexes)

  go_params <- qc_params$go_semantic_similarity %||% list()
  if (isTRUE(go_params$enabled)) {
    go_qc <- interaction_go_similarity_qc(complexes, cfg, go_params)
    complexes$summary <- go_qc$summary
    complexes$members <- go_qc$members
    complexes$go_similarity <- go_qc$pairwise
    complexes$go_similarity_baseline <- go_qc$baseline %||% data.table()
    if (identical(go_qc$status, "ok")) {
      go_filtered <- interaction_go_filtered_complexes(
        complexes = complexes,
        min_entities = go_params$min_filtered_entities %||% 2
      )

      complexes$go_filtered_summary <- go_filtered$summary
      complexes$go_filtered_members <- go_filtered$members
    }
  }

  ref_params <- qc_params$known_complex_overlap %||% list()
  if (isTRUE(ref_params$enabled %||% TRUE)) {
    overlap_qc <- interaction_known_complex_overlap_qc(complexes, cfg, ref_params)
    complexes$summary <- overlap_qc$summary
    complexes$known_complex_overlap <- overlap_qc$overlaps
  }
  complexes
}

interaction_candidate_complex_groups <- function(pair_scores,
                                                 min_interaction_score = 0.85,
                                                 peak_window_slices = 2,
                                                 min_entities = 3,
                                                 min_edges = 2,
                                                 max_stoichiometry_integer = 12) {
  edges <- interaction_add_feature_node_ids(pair_scores)
  if (nrow(edges) < 1) {
    empty_summary <- data.table()
    return(list(summary = empty_summary, members = data.table(), edges = data.table()))
  }

  min_interaction_score <- interaction_safe_numeric(min_interaction_score)[1]
  if (!is.finite(min_interaction_score)) min_interaction_score <- 0.85
  peak_window_slices <- as.integer(interaction_safe_numeric(peak_window_slices)[1])
  if (!is.finite(peak_window_slices) || peak_window_slices < 0) peak_window_slices <- 2L
  min_entities <- as.integer(interaction_safe_numeric(min_entities)[1])
  if (!is.finite(min_entities) || min_entities < 2) min_entities <- 2L
  min_edges <- as.integer(interaction_safe_numeric(min_edges)[1])
  if (!is.finite(min_edges) || min_edges < 1) min_edges <- 1L
  max_stoichiometry_integer <- as.integer(interaction_safe_numeric(max_stoichiometry_integer)[1])
  if (!is.finite(max_stoichiometry_integer) || max_stoichiometry_integer < 1) max_stoichiometry_integer <- 12L

  edges <- edges[
    is.finite(interaction_score) &
      interaction_score >= min_interaction_score &
      !is.na(feature_entity_id) & nzchar(feature_entity_id) &
      !is.na(feature_entity_id_b) & nzchar(feature_entity_id_b) &
      is.finite(peak_center_fraction)
  ]
  if (nrow(edges) < 1) {
    return(list(summary = data.table(), members = data.table(), edges = data.table()))
  }

  window_width <- max(1L, 2L * peak_window_slices + 1L)
  edges[, complex_peak_bin := floor((peak_center_fraction - 1) / window_width)]
  edges[, `:=`(
    complex_window_start = complex_peak_bin * window_width + 1,
    complex_window_end = complex_peak_bin * window_width + window_width
  )]

  complex_edge_list <- list()
  for (bin in sort(unique(edges$complex_peak_bin))) {
    one <- edges[complex_peak_bin == bin]
    components <- interaction_connected_components(one, "feature_entity_id", "feature_entity_id_b")
    if (nrow(components) < 1) next

    from_components <- components[, .(feature_entity_id = node, component_index)]
    to_components <- components[, .(feature_entity_id_b = node, component_index_b = component_index)]
    one <- merge(one, from_components, by = "feature_entity_id", all.x = TRUE, sort = FALSE)
    one <- merge(one, to_components, by = "feature_entity_id_b", all.x = TRUE, sort = FALSE)
    one <- one[component_index == component_index_b]
    if (nrow(one) < 1) next
    one[, complex_tmp_id := paste0("bin", bin, "_component", component_index)]
    complex_edge_list[[as.character(bin)]] <- one
  }

  complex_edges <- rbindlist(complex_edge_list, fill = TRUE)
  if (nrow(complex_edges) < 1) {
    return(list(summary = data.table(), members = data.table(), edges = data.table()))
  }
  complex_edges <- interaction_add_entity_metadata_defaults(complex_edges)

  left_members <- complex_edges[, .(
    complex_tmp_id,
    feature_entity_id,
    entity_id,
    entity_profile_id,
    feature_resolution_class,
    is_proteoform_specific_feature,
    is_shared_proteoform_feature,
    protein_id,
    gene_name,
    protein_n_called_proteoforms,
    protein_has_multiple_proteoforms,
    protein_called_proteoform_ids,
    protein_has_semi_specific_peptide,
    protein_n_candidate_proteoforms,
    protein_n_quantifiable_proteoforms,
    protein_quantifiable_proteoform_ids,
    protein_has_low_abundance_proteoform,
    entity_has_semi_specific_peptide,
    entity_n_semi_specific_peptides,
    entity_n_peptides,
    entity_semi_specific_peptides,
    entity_proteoform_id_original,
    entity_proteoform_relevance_class,
    entity_proteoform_relevance_action,
    entity_proteoform_relevance_reason,
    entity_proteoform_intensity_fraction,
    entity_proteoform_total_intensity,
    entity_protein_total_intensity,
    entity_proteoform_quantifiable_before_collapse,
    feature_row_id,
    apex,
    apex_mw,
    left_pp,
    right_pp,
    area,
    monomer_mw_kda
  )]
  right_members <- complex_edges[, .(
    complex_tmp_id,
    feature_entity_id = feature_entity_id_b,
    entity_id = entity_id_b,
    entity_profile_id = entity_profile_id_b,
    feature_resolution_class = feature_resolution_class_b,
    is_proteoform_specific_feature = is_proteoform_specific_feature_b,
    is_shared_proteoform_feature = is_shared_proteoform_feature_b,
    protein_id = protein_id_b,
    gene_name = gene_name_b,
    protein_n_called_proteoforms = protein_n_called_proteoforms_b,
    protein_has_multiple_proteoforms = protein_has_multiple_proteoforms_b,
    protein_called_proteoform_ids = protein_called_proteoform_ids_b,
    protein_has_semi_specific_peptide = protein_has_semi_specific_peptide_b,
    protein_n_candidate_proteoforms = protein_n_candidate_proteoforms_b,
    protein_n_quantifiable_proteoforms = protein_n_quantifiable_proteoforms_b,
    protein_quantifiable_proteoform_ids = protein_quantifiable_proteoform_ids_b,
    protein_has_low_abundance_proteoform = protein_has_low_abundance_proteoform_b,
    entity_has_semi_specific_peptide = entity_has_semi_specific_peptide_b,
    entity_n_semi_specific_peptides = entity_n_semi_specific_peptides_b,
    entity_n_peptides = entity_n_peptides_b,
    entity_semi_specific_peptides = entity_semi_specific_peptides_b,
    entity_proteoform_id_original = entity_proteoform_id_original_b,
    entity_proteoform_relevance_class = entity_proteoform_relevance_class_b,
    entity_proteoform_relevance_action = entity_proteoform_relevance_action_b,
    entity_proteoform_relevance_reason = entity_proteoform_relevance_reason_b,
    entity_proteoform_intensity_fraction = entity_proteoform_intensity_fraction_b,
    entity_proteoform_total_intensity = entity_proteoform_total_intensity_b,
    entity_protein_total_intensity = entity_protein_total_intensity_b,
    entity_proteoform_quantifiable_before_collapse = entity_proteoform_quantifiable_before_collapse_b,
    feature_row_id = feature_row_id_b,
    apex = apex_b,
    apex_mw = apex_mw_b,
    left_pp = left_pp_b,
    right_pp = right_pp_b,
    area = area_b,
    monomer_mw_kda = monomer_mw_kda_b
  )]
  members <- unique(
    rbindlist(list(left_members, right_members), fill = TRUE),
    by = c("complex_tmp_id", "feature_entity_id")
  )

  member_counts <- members[, .(
    n_feature_nodes = .N,
    n_entities = uniqueN(entity_id),
    n_proteins = uniqueN(protein_id),
    n_proteoform_specific_feature_nodes = sum(is_proteoform_specific_feature %in% TRUE, na.rm = TRUE),
    n_shared_proteoform_feature_nodes = sum(is_shared_proteoform_feature %in% TRUE, na.rm = TRUE),
    n_protein_feature_nodes = sum(feature_resolution_class == "protein_feature", na.rm = TRUE),
    n_low_abundance_proteoform_evidence_nodes = sum(grepl("low_abundance", as.character(entity_proteoform_relevance_class)), na.rm = TRUE),
    n_collapsed_proteoform_evidence_nodes = sum(grepl("collapsed_to_parent", as.character(entity_proteoform_relevance_class)), na.rm = TRUE),
    n_multiform_entities = uniqueN(entity_id[protein_has_multiple_proteoforms %in% TRUE]),
    n_semi_specific_entities = uniqueN(entity_id[entity_has_semi_specific_peptide %in% TRUE]),
    n_semi_specific_proteins = uniqueN(protein_id[protein_has_semi_specific_peptide %in% TRUE]),
    multi_proteoform_proteins = interaction_collapse_unique(protein_id[protein_has_multiple_proteoforms %in% TRUE]),
    semi_specific_entities = interaction_collapse_unique(entity_id[entity_has_semi_specific_peptide %in% TRUE])
  ), by = complex_tmp_id]

  edge_summary <- complex_edges[, .(
    n_edges = .N,
    min_interaction_score = min(interaction_score, na.rm = TRUE),
    mean_interaction_score = mean(interaction_score, na.rm = TRUE),
    max_interaction_score = max(interaction_score, na.rm = TRUE),
    median_peak_center_fraction = as.numeric(stats::median(peak_center_fraction, na.rm = TRUE)),
    min_peak_center_fraction = as.numeric(min(peak_center_fraction, na.rm = TRUE)),
    max_peak_center_fraction = as.numeric(max(peak_center_fraction, na.rm = TRUE)),
    observed_complex_mw_kda = stats::median(observed_complex_mw_kda, na.rm = TRUE),
    complex_window_start = as.numeric(min(complex_window_start, na.rm = TRUE)),
    complex_window_end = as.numeric(max(complex_window_end, na.rm = TRUE))
  ), by = complex_tmp_id]

  complex_summary <- merge(edge_summary, member_counts, by = "complex_tmp_id", all.x = TRUE, sort = FALSE)
  complex_summary <- complex_summary[n_entities >= min_entities & n_edges >= min_edges]
  if (nrow(complex_summary) < 1) {
    return(list(summary = data.table(), members = data.table(), edges = data.table()))
  }

  setorder(complex_summary, -max_interaction_score, -n_entities, median_peak_center_fraction)
  complex_summary[, complex_rank := seq_len(.N)]
  complex_summary[, complex_calling_mode := "connected_component"]
  complex_summary[, complex_id := sprintf("cc_%03d_apex%s", complex_rank, round(median_peak_center_fraction))]

  id_map <- complex_summary[, .(complex_tmp_id, complex_id)]
  members <- merge(members, id_map, by = "complex_tmp_id", all = FALSE, sort = FALSE)
  complex_edges <- merge(complex_edges, id_map, by = "complex_tmp_id", all = FALSE, sort = FALSE)
  members[, complex_calling_mode := "connected_component"]
  complex_edges[, complex_calling_mode := "connected_component"]

  entity_stoich <- members[, .(
    area_for_stoichiometry = {
      value <- interaction_safe_numeric(area)
      value <- value[is.finite(value) & value > 0]
      if (length(value) < 1) NA_real_ else stats::median(value, na.rm = TRUE)
    },
    monomer_mw_kda = {
      value <- interaction_safe_numeric(monomer_mw_kda)
      value <- value[is.finite(value) & value > 0]
      if (length(value) < 1) NA_real_ else stats::median(value, na.rm = TRUE)
    },
    gene_name = as.character(interaction_first_non_na(gene_name)),
    protein_id = as.character(interaction_first_non_na(protein_id)),
    protein_n_called_proteoforms = {
      value <- interaction_safe_numeric(protein_n_called_proteoforms)
      value <- value[is.finite(value)]
      if (length(value) < 1) NA_integer_ else as.integer(max(value, na.rm = TRUE))
    },
    protein_has_multiple_proteoforms = any(protein_has_multiple_proteoforms, na.rm = TRUE),
    protein_called_proteoform_ids = interaction_collapse_unique(protein_called_proteoform_ids),
    protein_has_semi_specific_peptide = any(protein_has_semi_specific_peptide, na.rm = TRUE),
    entity_has_semi_specific_peptide = any(entity_has_semi_specific_peptide, na.rm = TRUE),
    entity_n_semi_specific_peptides = {
      value <- interaction_safe_numeric(entity_n_semi_specific_peptides)
      value <- value[is.finite(value)]
      if (length(value) < 1) NA_integer_ else as.integer(max(value, na.rm = TRUE))
    },
    entity_n_peptides = {
      value <- interaction_safe_numeric(entity_n_peptides)
      value <- value[is.finite(value)]
      if (length(value) < 1) NA_integer_ else as.integer(max(value, na.rm = TRUE))
    },
    entity_semi_specific_peptides = interaction_collapse_unique(entity_semi_specific_peptides),
    n_feature_nodes_for_entity = .N
  ), by = .(complex_id, entity_id)]

  entity_stoich[, min_area := {
    value <- area_for_stoichiometry[is.finite(area_for_stoichiometry) & area_for_stoichiometry > 0]
    if (length(value) < 1) NA_real_ else min(value)
  }, by = complex_id]
  entity_stoich[, stoichiometry_ratio := area_for_stoichiometry / min_area]
  entity_stoich[!is.finite(stoichiometry_ratio) | stoichiometry_ratio <= 0, stoichiometry_ratio := NA_real_]
  entity_stoich[, stoichiometry_integer := as.integer(pmax(1, round(stoichiometry_ratio)))]
  entity_stoich[is.na(stoichiometry_integer), stoichiometry_integer := NA_integer_]
  entity_stoich[!is.na(stoichiometry_integer) & stoichiometry_integer > max_stoichiometry_integer, stoichiometry_integer := max_stoichiometry_integer]
  entity_stoich[, min_area := NULL]

  stoich_summary <- entity_stoich[, .(
    stoichiometry_formula = interaction_stoichiometry_formula(entity_id, gene_name, stoichiometry_integer),
    stoich_expected_complex_mw_kda = {
      ok <- is.finite(monomer_mw_kda) & !is.na(stoichiometry_integer)
      if (!any(ok)) NA_real_ else sum(monomer_mw_kda[ok] * stoichiometry_integer[ok], na.rm = TRUE)
    },
    monomer_mw_sum_kda = {
      value <- monomer_mw_kda[is.finite(monomer_mw_kda)]
      if (length(value) < 1) NA_real_ else sum(value, na.rm = TRUE)
    },
    entities = interaction_collapse_unique(entity_id),
    proteins = interaction_collapse_unique(protein_id),
    genes = interaction_collapse_unique(gene_name)
  ), by = complex_id]

  members <- merge(
    members,
    entity_stoich[, .(
      complex_id,
      entity_id,
      area_for_stoichiometry,
      stoichiometry_ratio,
      stoichiometry_integer,
      protein_n_called_proteoforms,
      protein_has_multiple_proteoforms,
      protein_called_proteoform_ids,
      protein_has_semi_specific_peptide,
      entity_has_semi_specific_peptide,
      entity_n_semi_specific_peptides,
      entity_n_peptides,
      entity_semi_specific_peptides,
      n_feature_nodes_for_entity
    )],
    by = c("complex_id", "entity_id"),
    all.x = TRUE,
    sort = FALSE
  )
  members <- interaction_squash_merged_columns(
    members,
    c(
      "protein_n_called_proteoforms",
      "protein_has_multiple_proteoforms",
      "protein_called_proteoform_ids",
      "protein_has_semi_specific_peptide",
      "entity_has_semi_specific_peptide",
      "entity_n_semi_specific_peptides",
      "entity_n_peptides",
      "entity_semi_specific_peptides"
    )
  )

  complex_summary <- merge(complex_summary, stoich_summary, by = "complex_id", all.x = TRUE, sort = FALSE)
  complex_summary[, stoich_mw_log_ratio := log(observed_complex_mw_kda / stoich_expected_complex_mw_kda)]
  complex_summary[!is.finite(stoich_mw_log_ratio), stoich_mw_log_ratio := NA_real_]
  complex_summary[, stoich_mw_ratio := observed_complex_mw_kda / stoich_expected_complex_mw_kda]
  complex_summary[!is.finite(stoich_mw_ratio), stoich_mw_ratio := NA_real_]
  complex_summary[, complex_tmp_id := NULL]
  setcolorder(
    complex_summary,
    intersect(
      c(
        "complex_id", "complex_rank", "n_entities", "n_proteins", "n_feature_nodes", "n_edges",
        "complex_calling_mode",
        "n_proteoform_specific_feature_nodes", "n_shared_proteoform_feature_nodes",
        "n_protein_feature_nodes", "n_low_abundance_proteoform_evidence_nodes",
        "n_collapsed_proteoform_evidence_nodes",
        "n_multiform_entities", "n_semi_specific_entities", "n_semi_specific_proteins",
        "multi_proteoform_proteins", "semi_specific_entities",
        "median_peak_center_fraction", "min_peak_center_fraction", "max_peak_center_fraction",
        "complex_window_start", "complex_window_end", "observed_complex_mw_kda",
        "monomer_mw_sum_kda", "stoich_expected_complex_mw_kda", "stoich_mw_ratio",
        "stoichiometry_formula", "genes", "proteins", "entities",
        "min_interaction_score", "mean_interaction_score", "max_interaction_score"
      ),
      names(complex_summary)
    )
  )
  setorder(complex_summary, complex_rank)
  setorder(members, complex_id, entity_id, apex)
  setorder(complex_edges, complex_id, -interaction_score)

  list(summary = complex_summary, members = members, edges = complex_edges)
}

interaction_hub_neighborhood_complexes <- function(pair_scores,
                                                   min_interaction_score = 0.85,
                                                   peak_window_slices = 2,
                                                   min_entities = 3,
                                                   min_edges = 2,
                                                   min_neighbors = 2,
                                                   max_neighborhoods = 500,
                                                   collapse_duplicate_members = TRUE,
                                                   max_stoichiometry_integer = 12) {
  edges <- interaction_add_feature_node_ids(pair_scores)
  min_interaction_score <- interaction_safe_numeric(min_interaction_score)[1]
  if (!is.finite(min_interaction_score)) min_interaction_score <- 0.85
  peak_window_slices <- as.integer(interaction_safe_numeric(peak_window_slices)[1])
  if (!is.finite(peak_window_slices) || peak_window_slices < 0) peak_window_slices <- 2L
  min_entities <- as.integer(interaction_safe_numeric(min_entities)[1])
  if (!is.finite(min_entities) || min_entities < 2) min_entities <- 2L
  min_edges <- as.integer(interaction_safe_numeric(min_edges)[1])
  if (!is.finite(min_edges) || min_edges < 1) min_edges <- 1L
  min_neighbors <- as.integer(interaction_safe_numeric(min_neighbors)[1])
  if (!is.finite(min_neighbors) || min_neighbors < 1) min_neighbors <- 1L
  max_neighborhoods <- as.integer(interaction_safe_numeric(max_neighborhoods)[1])
  if (!is.finite(max_neighborhoods) || max_neighborhoods < 1) max_neighborhoods <- 500L
  max_stoichiometry_integer <- as.integer(interaction_safe_numeric(max_stoichiometry_integer)[1])
  if (!is.finite(max_stoichiometry_integer) || max_stoichiometry_integer < 1) max_stoichiometry_integer <- 12L

  edges <- edges[
    is.finite(interaction_score) &
      interaction_score >= min_interaction_score &
      !is.na(feature_entity_id) & nzchar(feature_entity_id) &
      !is.na(feature_entity_id_b) & nzchar(feature_entity_id_b) &
      is.finite(peak_center_fraction)
  ]
  if (nrow(edges) < 1) {
    return(list(summary = data.table(), members = data.table(), edges = data.table()))
  }

  window_width <- max(1L, 2L * peak_window_slices + 1L)
  edges[, complex_peak_bin := floor((peak_center_fraction - 1) / window_width)]
  edges[, `:=`(
    complex_window_start = complex_peak_bin * window_width + 1,
    complex_window_end = complex_peak_bin * window_width + window_width
  )]

  left_oriented <- edges[, .(
    hub_feature_entity_id = feature_entity_id,
    neighbor_feature_entity_id = feature_entity_id_b,
    hub_entity_id = entity_id,
    neighbor_entity_id = entity_id_b,
    complex_peak_bin,
    interaction_score
  )]
  right_oriented <- edges[, .(
    hub_feature_entity_id = feature_entity_id_b,
    neighbor_feature_entity_id = feature_entity_id,
    hub_entity_id = entity_id_b,
    neighbor_entity_id = entity_id,
    complex_peak_bin,
    interaction_score
  )]
  oriented <- rbindlist(list(left_oriented, right_oriented), use.names = TRUE, fill = TRUE)
  hub_summary <- oriented[, .(
    n_edges = .N,
    n_neighbors = uniqueN(neighbor_feature_entity_id),
    n_entities = uniqueN(c(hub_entity_id, neighbor_entity_id)),
    mean_interaction_score = mean(interaction_score, na.rm = TRUE),
    max_interaction_score = max(interaction_score, na.rm = TRUE)
  ), by = .(hub_feature_entity_id, hub_entity_id, complex_peak_bin)]
  hub_summary <- hub_summary[n_edges >= min_edges & n_neighbors >= min_neighbors & n_entities >= min_entities]
  if (nrow(hub_summary) < 1) {
    return(list(summary = data.table(), members = data.table(), edges = data.table()))
  }

  setorder(hub_summary, -max_interaction_score, -n_neighbors, -n_entities)
  hub_summary <- hub_summary[seq_len(min(.N, max_neighborhoods))]
  hub_summary[, complex_tmp_id := sprintf("hubtmp_%s_%s", complex_peak_bin, seq_len(.N))]

  hub_edge_list <- vector("list", nrow(hub_summary))
  for (i in seq_len(nrow(hub_summary))) {
    hub <- hub_summary[i]
    one <- edges[
      complex_peak_bin == hub$complex_peak_bin &
        (feature_entity_id == hub$hub_feature_entity_id | feature_entity_id_b == hub$hub_feature_entity_id)
    ]
    one[, `:=`(
      complex_tmp_id = hub$complex_tmp_id,
      hub_feature_entity_id = hub$hub_feature_entity_id,
      hub_entity_id = hub$hub_entity_id
    )]
    hub_edge_list[[i]] <- one
  }
  complex_edges <- rbindlist(hub_edge_list, fill = TRUE)
  complex_edges <- interaction_add_entity_metadata_defaults(complex_edges)

  left_members <- complex_edges[, .(
    complex_tmp_id,
    hub_feature_entity_id,
    feature_entity_id,
    entity_id,
    entity_profile_id,
    feature_resolution_class,
    is_proteoform_specific_feature,
    is_shared_proteoform_feature,
    protein_id,
    gene_name,
    protein_n_called_proteoforms,
    protein_has_multiple_proteoforms,
    protein_called_proteoform_ids,
    protein_has_semi_specific_peptide,
    protein_n_candidate_proteoforms,
    protein_n_quantifiable_proteoforms,
    protein_quantifiable_proteoform_ids,
    protein_has_low_abundance_proteoform,
    entity_has_semi_specific_peptide,
    entity_n_semi_specific_peptides,
    entity_n_peptides,
    entity_semi_specific_peptides,
    entity_proteoform_id_original,
    entity_proteoform_relevance_class,
    entity_proteoform_relevance_action,
    entity_proteoform_relevance_reason,
    entity_proteoform_intensity_fraction,
    entity_proteoform_total_intensity,
    entity_protein_total_intensity,
    entity_proteoform_quantifiable_before_collapse,
    feature_row_id,
    apex,
    apex_mw,
    left_pp,
    right_pp,
    area,
    monomer_mw_kda
  )]
  right_members <- complex_edges[, .(
    complex_tmp_id,
    hub_feature_entity_id,
    feature_entity_id = feature_entity_id_b,
    entity_id = entity_id_b,
    entity_profile_id = entity_profile_id_b,
    feature_resolution_class = feature_resolution_class_b,
    is_proteoform_specific_feature = is_proteoform_specific_feature_b,
    is_shared_proteoform_feature = is_shared_proteoform_feature_b,
    protein_id = protein_id_b,
    gene_name = gene_name_b,
    protein_n_called_proteoforms = protein_n_called_proteoforms_b,
    protein_has_multiple_proteoforms = protein_has_multiple_proteoforms_b,
    protein_called_proteoform_ids = protein_called_proteoform_ids_b,
    protein_has_semi_specific_peptide = protein_has_semi_specific_peptide_b,
    protein_n_candidate_proteoforms = protein_n_candidate_proteoforms_b,
    protein_n_quantifiable_proteoforms = protein_n_quantifiable_proteoforms_b,
    protein_quantifiable_proteoform_ids = protein_quantifiable_proteoform_ids_b,
    protein_has_low_abundance_proteoform = protein_has_low_abundance_proteoform_b,
    entity_has_semi_specific_peptide = entity_has_semi_specific_peptide_b,
    entity_n_semi_specific_peptides = entity_n_semi_specific_peptides_b,
    entity_n_peptides = entity_n_peptides_b,
    entity_semi_specific_peptides = entity_semi_specific_peptides_b,
    entity_proteoform_id_original = entity_proteoform_id_original_b,
    entity_proteoform_relevance_class = entity_proteoform_relevance_class_b,
    entity_proteoform_relevance_action = entity_proteoform_relevance_action_b,
    entity_proteoform_relevance_reason = entity_proteoform_relevance_reason_b,
    entity_proteoform_intensity_fraction = entity_proteoform_intensity_fraction_b,
    entity_proteoform_total_intensity = entity_proteoform_total_intensity_b,
    entity_protein_total_intensity = entity_protein_total_intensity_b,
    entity_proteoform_quantifiable_before_collapse = entity_proteoform_quantifiable_before_collapse_b,
    feature_row_id = feature_row_id_b,
    apex = apex_b,
    apex_mw = apex_mw_b,
    left_pp = left_pp_b,
    right_pp = right_pp_b,
    area = area_b,
    monomer_mw_kda = monomer_mw_kda_b
  )]
  members <- unique(
    rbindlist(list(left_members, right_members), fill = TRUE),
    by = c("complex_tmp_id", "feature_entity_id")
  )
  members[, is_hub := feature_entity_id == hub_feature_entity_id]

  member_counts <- members[, .(
    n_feature_nodes = .N,
    n_entities = uniqueN(entity_id),
    n_proteins = uniqueN(protein_id),
    n_proteoform_specific_feature_nodes = sum(is_proteoform_specific_feature %in% TRUE, na.rm = TRUE),
    n_shared_proteoform_feature_nodes = sum(is_shared_proteoform_feature %in% TRUE, na.rm = TRUE),
    n_protein_feature_nodes = sum(feature_resolution_class == "protein_feature", na.rm = TRUE),
    n_low_abundance_proteoform_evidence_nodes = sum(grepl("low_abundance", as.character(entity_proteoform_relevance_class)), na.rm = TRUE),
    n_collapsed_proteoform_evidence_nodes = sum(grepl("collapsed_to_parent", as.character(entity_proteoform_relevance_class)), na.rm = TRUE),
    n_multiform_entities = uniqueN(entity_id[protein_has_multiple_proteoforms %in% TRUE]),
    n_semi_specific_entities = uniqueN(entity_id[entity_has_semi_specific_peptide %in% TRUE]),
    n_semi_specific_proteins = uniqueN(protein_id[protein_has_semi_specific_peptide %in% TRUE]),
    multi_proteoform_proteins = interaction_collapse_unique(protein_id[protein_has_multiple_proteoforms %in% TRUE]),
    semi_specific_entities = interaction_collapse_unique(entity_id[entity_has_semi_specific_peptide %in% TRUE]),
    member_signature = interaction_collapse_unique(feature_entity_id)
  ), by = complex_tmp_id]

  edge_summary <- complex_edges[, .(
    n_edges = .N,
    min_interaction_score = min(interaction_score, na.rm = TRUE),
    mean_interaction_score = mean(interaction_score, na.rm = TRUE),
    max_interaction_score = max(interaction_score, na.rm = TRUE),
    median_peak_center_fraction = as.numeric(stats::median(peak_center_fraction, na.rm = TRUE)),
    min_peak_center_fraction = as.numeric(min(peak_center_fraction, na.rm = TRUE)),
    max_peak_center_fraction = as.numeric(max(peak_center_fraction, na.rm = TRUE)),
    observed_complex_mw_kda = stats::median(observed_complex_mw_kda, na.rm = TRUE),
    complex_window_start = as.numeric(min(complex_window_start, na.rm = TRUE)),
    complex_window_end = as.numeric(max(complex_window_end, na.rm = TRUE)),
    hub_feature_entity_id = as.character(interaction_first_non_na(hub_feature_entity_id)),
    hub_entity_id = as.character(interaction_first_non_na(hub_entity_id))
  ), by = complex_tmp_id]

  complex_summary <- merge(edge_summary, member_counts, by = "complex_tmp_id", all.x = TRUE, sort = FALSE)
  complex_summary <- complex_summary[n_entities >= min_entities & n_edges >= min_edges]
  if (nrow(complex_summary) < 1) {
    return(list(summary = data.table(), members = data.table(), edges = data.table()))
  }

  if (isTRUE(collapse_duplicate_members)) {
    setorder(complex_summary, -max_interaction_score, -n_edges, -n_entities)
    complex_summary <- complex_summary[!duplicated(member_signature)]
  }

  setorder(complex_summary, -max_interaction_score, -n_entities, median_peak_center_fraction)
  complex_summary[, complex_rank := seq_len(.N)]
  complex_summary[, complex_calling_mode := "hub_neighborhood"]
  complex_summary[, complex_id := sprintf("hub_%03d_apex%s", complex_rank, round(median_peak_center_fraction))]

  id_map <- complex_summary[, .(complex_tmp_id, complex_id)]
  members <- merge(members, id_map, by = "complex_tmp_id", all = FALSE, sort = FALSE)
  complex_edges <- merge(complex_edges, id_map, by = "complex_tmp_id", all = FALSE, sort = FALSE)
  members[, complex_calling_mode := "hub_neighborhood"]
  complex_edges[, complex_calling_mode := "hub_neighborhood"]

  entity_stoich <- members[, .(
    area_for_stoichiometry = {
      value <- interaction_safe_numeric(area)
      value <- value[is.finite(value) & value > 0]
      if (length(value) < 1) NA_real_ else stats::median(value, na.rm = TRUE)
    },
    monomer_mw_kda = {
      value <- interaction_safe_numeric(monomer_mw_kda)
      value <- value[is.finite(value) & value > 0]
      if (length(value) < 1) NA_real_ else stats::median(value, na.rm = TRUE)
    },
    gene_name = as.character(interaction_first_non_na(gene_name)),
    protein_id = as.character(interaction_first_non_na(protein_id)),
    protein_n_called_proteoforms = {
      value <- interaction_safe_numeric(protein_n_called_proteoforms)
      value <- value[is.finite(value)]
      if (length(value) < 1) NA_integer_ else as.integer(max(value, na.rm = TRUE))
    },
    protein_has_multiple_proteoforms = any(protein_has_multiple_proteoforms, na.rm = TRUE),
    protein_called_proteoform_ids = interaction_collapse_unique(protein_called_proteoform_ids),
    protein_has_semi_specific_peptide = any(protein_has_semi_specific_peptide, na.rm = TRUE),
    entity_has_semi_specific_peptide = any(entity_has_semi_specific_peptide, na.rm = TRUE),
    entity_n_semi_specific_peptides = {
      value <- interaction_safe_numeric(entity_n_semi_specific_peptides)
      value <- value[is.finite(value)]
      if (length(value) < 1) NA_integer_ else as.integer(max(value, na.rm = TRUE))
    },
    entity_n_peptides = {
      value <- interaction_safe_numeric(entity_n_peptides)
      value <- value[is.finite(value)]
      if (length(value) < 1) NA_integer_ else as.integer(max(value, na.rm = TRUE))
    },
    entity_semi_specific_peptides = interaction_collapse_unique(entity_semi_specific_peptides),
    n_feature_nodes_for_entity = .N,
    is_hub_entity = any(is_hub)
  ), by = .(complex_id, entity_id)]

  entity_stoich[, min_area := {
    value <- area_for_stoichiometry[is.finite(area_for_stoichiometry) & area_for_stoichiometry > 0]
    if (length(value) < 1) NA_real_ else min(value)
  }, by = complex_id]
  entity_stoich[, stoichiometry_ratio := area_for_stoichiometry / min_area]
  entity_stoich[!is.finite(stoichiometry_ratio) | stoichiometry_ratio <= 0, stoichiometry_ratio := NA_real_]
  entity_stoich[, stoichiometry_integer := as.integer(pmax(1, round(stoichiometry_ratio)))]
  entity_stoich[is.na(stoichiometry_integer), stoichiometry_integer := NA_integer_]
  entity_stoich[!is.na(stoichiometry_integer) & stoichiometry_integer > max_stoichiometry_integer, stoichiometry_integer := max_stoichiometry_integer]
  entity_stoich[, min_area := NULL]

  stoich_summary <- entity_stoich[, .(
    stoichiometry_formula = interaction_stoichiometry_formula(entity_id, gene_name, stoichiometry_integer),
    stoich_expected_complex_mw_kda = {
      ok <- is.finite(monomer_mw_kda) & !is.na(stoichiometry_integer)
      if (!any(ok)) NA_real_ else sum(monomer_mw_kda[ok] * stoichiometry_integer[ok], na.rm = TRUE)
    },
    monomer_mw_sum_kda = {
      value <- monomer_mw_kda[is.finite(monomer_mw_kda)]
      if (length(value) < 1) NA_real_ else sum(value, na.rm = TRUE)
    },
    entities = interaction_collapse_unique(entity_id),
    proteins = interaction_collapse_unique(protein_id),
    genes = interaction_collapse_unique(gene_name),
    hub_entities = interaction_collapse_unique(entity_id[is_hub_entity])
  ), by = complex_id]

  members <- merge(
    members,
    entity_stoich[, .(
      complex_id,
      entity_id,
      area_for_stoichiometry,
      stoichiometry_ratio,
      stoichiometry_integer,
      protein_n_called_proteoforms,
      protein_has_multiple_proteoforms,
      protein_called_proteoform_ids,
      protein_has_semi_specific_peptide,
      entity_has_semi_specific_peptide,
      entity_n_semi_specific_peptides,
      entity_n_peptides,
      entity_semi_specific_peptides,
      n_feature_nodes_for_entity,
      is_hub_entity
    )],
    by = c("complex_id", "entity_id"),
    all.x = TRUE,
    sort = FALSE
  )
  members <- interaction_squash_merged_columns(
    members,
    c(
      "protein_n_called_proteoforms",
      "protein_has_multiple_proteoforms",
      "protein_called_proteoform_ids",
      "protein_has_semi_specific_peptide",
      "entity_has_semi_specific_peptide",
      "entity_n_semi_specific_peptides",
      "entity_n_peptides",
      "entity_semi_specific_peptides",
      "is_hub_entity"
    )
  )

  complex_summary <- merge(complex_summary, stoich_summary, by = "complex_id", all.x = TRUE, sort = FALSE)
  complex_summary[, stoich_mw_log_ratio := log(observed_complex_mw_kda / stoich_expected_complex_mw_kda)]
  complex_summary[!is.finite(stoich_mw_log_ratio), stoich_mw_log_ratio := NA_real_]
  complex_summary[, stoich_mw_ratio := observed_complex_mw_kda / stoich_expected_complex_mw_kda]
  complex_summary[!is.finite(stoich_mw_ratio), stoich_mw_ratio := NA_real_]
  complex_summary[, complex_tmp_id := NULL]
  setcolorder(
    complex_summary,
    intersect(
      c(
        "complex_id", "complex_rank", "complex_calling_mode", "hub_entities",
        "n_entities", "n_proteins", "n_feature_nodes", "n_edges",
        "n_proteoform_specific_feature_nodes", "n_shared_proteoform_feature_nodes",
        "n_protein_feature_nodes", "n_low_abundance_proteoform_evidence_nodes",
        "n_collapsed_proteoform_evidence_nodes",
        "n_multiform_entities", "n_semi_specific_entities", "n_semi_specific_proteins",
        "multi_proteoform_proteins", "semi_specific_entities",
        "median_peak_center_fraction", "min_peak_center_fraction", "max_peak_center_fraction",
        "complex_window_start", "complex_window_end", "observed_complex_mw_kda",
        "monomer_mw_sum_kda", "stoich_expected_complex_mw_kda", "stoich_mw_ratio",
        "stoichiometry_formula", "genes", "proteins", "entities",
        "min_interaction_score", "mean_interaction_score", "max_interaction_score"
      ),
      names(complex_summary)
    )
  )
  setorder(complex_summary, complex_rank)
  setorder(members, complex_id, -is_hub, entity_id, apex)
  setorder(complex_edges, complex_id, -interaction_score)

  list(summary = complex_summary, members = members, edges = complex_edges)
}

interaction_combine_complex_sets <- function(...) {
  sets <- list(...)
  summaries <- rbindlist(lapply(sets, `[[`, "summary"), fill = TRUE)
  members <- rbindlist(lapply(sets, `[[`, "members"), fill = TRUE)
  edges <- rbindlist(lapply(sets, `[[`, "edges"), fill = TRUE)
  list(summary = summaries, members = members, edges = edges)
}

run_interaction_feature_scoring <- function(cfg, params = interaction_cfg(cfg), write_outputs = TRUE) {
  if (!isTRUE(params$enabled %||% TRUE)) {
    stop("interaction_scoring.enabled is FALSE.")
  }

  feature_key <- params$feature_artifact %||% "filtered_proteoform_features"
  traces_key <- params$traces_artifact %||% "proteoform_traces"
  feature_path <- interaction_artifact_path(cfg, feature_key, params$feature_rds %||% NULL, must_exist = TRUE)
  traces_path <- interaction_artifact_path(cfg, traces_key, params$traces_rds %||% NULL, must_exist = TRUE)
  annotation_path <- interaction_artifact_path(cfg, "trace_annotation_enriched", params$trace_annotation_rds %||% NULL, must_exist = TRUE)

  features_raw <- readRDS(feature_path)
  traces <- readRDS(traces_path)
  trace_annotation <- readRDS(annotation_path)

  monomer_mw <- interaction_monomer_mw_table(trace_annotation)
  # Summarized protein profiles no longer carry all peptide identities. A
  # separate native peptide source preserves support counts for rescue rules.
  metadata_traces <- if (!is.null(params$peptide_support_traces_rds)) {
    readRDS(params$peptide_support_traces_rds)
  } else {
    traces
  }
  entity_metadata <- interaction_entity_metadata_from_traces(
    metadata_traces,
    entity_level = params$entity_level %||% "proteoform"
  )
  features <- interaction_feature_table(
    features_raw,
    monomer_mw = monomer_mw,
    entity_metadata = entity_metadata,
    entity_level = params$entity_level %||% "proteoform",
    exclude_decoys = isTRUE(params$exclude_decoys %||% TRUE),
    proteoform_feature_handling = params$proteoform_feature_handling %||%
      interaction_default_config()$proteoform_feature_handling,
    network_proteoform_entity_filter = params$network_proteoform_entity_filter %||%
      interaction_default_config()$network_proteoform_entity_filter
  )

  profiles <- interaction_profiles_from_traces(
    traces,
    entity_level = params$entity_level %||% "proteoform",
    sample_aggregation = params$sample_aggregation %||% "mean",
    include_protein_profiles = TRUE
  )

  low_peptide_rescue <- interaction_rescue_low_peptide_profile_features(
    features = features,
    profiles = profiles,
    entity_metadata = entity_metadata,
    monomer_mw = monomer_mw,
    params = params
  )
  if (nrow(low_peptide_rescue$features) > 0) {
    for (col in setdiff(names(low_peptide_rescue$features), names(features))) {
      features[, (col) := NA]
    }
    for (col in setdiff(names(features), names(low_peptide_rescue$features))) {
      low_peptide_rescue$features[, (col) := NA]
    }
    low_peptide_rescue$features <- low_peptide_rescue$features[, names(features), with = FALSE]
    features <- rbindlist(list(features, low_peptide_rescue$features), use.names = TRUE, fill = TRUE)
  }

  pair_scores <- interaction_candidate_pairs(
    feature_dt = features,
    profile_matrix = profiles$matrix,
    fractions = profiles$fractions,
    peak_tolerance_slices = params$peak_tolerance_slices %||% 2,
    correlation_window_slices = params$correlation_window_slices %||% 12,
    mw_relative_tolerance_at_2sd = params$mw_relative_tolerance_at_2sd %||% 0.5,
    stoich_log2_tolerance_at_2sd = params$stoich_log2_tolerance_at_2sd %||% 2,
    peak_shape_log2_tolerance_at_2sd = params$peak_shape_log2_tolerance_at_2sd %||% 2,
    weights = params$weights %||% interaction_default_config()$weights,
    global_profile_correlation = params$global_profile_correlation %||% interaction_default_config()$global_profile_correlation,
    exclude_same_protein = isTRUE(params$exclude_same_protein %||% TRUE),
    max_pairs = params$max_pairs %||% 1000000
  )

  min_score <- params$min_interaction_score %||% 0
  if (is.finite(min_score) && min_score > 0 && nrow(pair_scores) > 0) {
    pair_scores <- pair_scores[interaction_score >= min_score]
  }
  pair_scores <- interaction_add_feature_node_ids(pair_scores)

  complex_params <- params$candidate_complex_grouping %||% list()
  connected_params <- complex_params$connected_components %||% complex_params
  hub_params <- complex_params$hub_neighborhoods %||% list()
  connected_complexes <- if (isTRUE(complex_params$enabled %||% TRUE) && isTRUE(connected_params$enabled %||% TRUE)) {
    interaction_candidate_complex_groups(
      pair_scores,
      min_interaction_score = connected_params$min_interaction_score %||% complex_params$min_interaction_score %||% 0.85,
      peak_window_slices = connected_params$peak_window_slices %||% complex_params$peak_window_slices %||% 2,
      min_entities = connected_params$min_entities %||% complex_params$min_entities %||% 3,
      min_edges = connected_params$min_edges %||% complex_params$min_edges %||% 2,
      max_stoichiometry_integer = complex_params$max_stoichiometry_integer %||% 12
    )
  } else {
    list(summary = data.table(), members = data.table(), edges = data.table())
  }
  hub_complexes <- if (isTRUE(complex_params$enabled %||% TRUE) && isTRUE(hub_params$enabled %||% FALSE)) {
    interaction_hub_neighborhood_complexes(
      pair_scores,
      min_interaction_score = hub_params$min_interaction_score %||% connected_params$min_interaction_score %||% complex_params$min_interaction_score %||% 0.85,
      peak_window_slices = hub_params$peak_window_slices %||% connected_params$peak_window_slices %||% complex_params$peak_window_slices %||% 2,
      min_entities = hub_params$min_entities %||% connected_params$min_entities %||% complex_params$min_entities %||% 3,
      min_edges = hub_params$min_edges %||% connected_params$min_edges %||% complex_params$min_edges %||% 2,
      min_neighbors = hub_params$min_neighbors %||% 2,
      max_neighborhoods = hub_params$max_neighborhoods %||% 500,
      collapse_duplicate_members = isTRUE(hub_params$collapse_duplicate_members %||% TRUE),
      max_stoichiometry_integer = complex_params$max_stoichiometry_integer %||% 12
    )
  } else {
    list(summary = data.table(), members = data.table(), edges = data.table())
  }
  candidate_complexes <- interaction_combine_complex_sets(connected_complexes, hub_complexes)
  biological_qc_params <- complex_params$biological_qc %||% list()
  candidate_complexes <- interaction_apply_complex_biological_qc(candidate_complexes, biological_qc_params, cfg)

  summary <- data.table(
    feature_artifact = feature_key,
    traces_artifact = traces_key,
    entity_level = params$entity_level %||% "proteoform",
    n_feature_rows_raw = nrow(as.data.table(features_raw)),
    n_feature_entity_rows = nrow(features),
    n_low_peptide_profile_rescued_features = if ("feature_detection_class" %in% names(features)) sum(features$feature_detection_class == "rescued_low_peptide_profile", na.rm = TRUE) else 0L,
    n_low_peptide_profile_rescued_proteins = if ("feature_detection_class" %in% names(features)) uniqueN(features[feature_detection_class == "rescued_low_peptide_profile"]$protein_id) else 0L,
    n_pairs_with_low_peptide_profile_rescue = if (nrow(pair_scores) > 0 && "feature_detection_class" %in% names(pair_scores)) sum(pair_scores$feature_detection_class == "rescued_low_peptide_profile" | pair_scores$feature_detection_class_b == "rescued_low_peptide_profile", na.rm = TRUE) else 0L,
    n_proteoform_specific_feature_rows = if ("is_proteoform_specific_feature" %in% names(features)) sum(features$is_proteoform_specific_feature, na.rm = TRUE) else 0L,
    n_shared_proteoform_feature_rows = if ("is_shared_proteoform_feature" %in% names(features)) sum(features$is_shared_proteoform_feature, na.rm = TRUE) else 0L,
    n_protein_feature_rows = if ("feature_resolution_class" %in% names(features)) sum(features$feature_resolution_class == "protein_feature", na.rm = TRUE) else NA_integer_,
    n_network_collapsed_feature_rows = if ("network_proteoform_filter_applied" %in% names(features)) sum(features$network_proteoform_filter_applied %in% TRUE, na.rm = TRUE) else 0L,
    n_network_collapsed_proteins = if ("network_proteoform_filter_applied" %in% names(features)) uniqueN(features[network_proteoform_filter_applied %in% TRUE]$protein_id) else 0L,
    n_profile_entities = nrow(profiles$matrix),
    n_candidate_pairs = nrow(pair_scores),
    n_proteoform_specific_pairs = if (nrow(pair_scores) > 0 && "is_proteoform_specific_edge" %in% names(pair_scores)) sum(pair_scores$is_proteoform_specific_edge, na.rm = TRUE) else 0L,
    n_both_proteoform_specific_pairs = if (nrow(pair_scores) > 0 && "is_both_proteoform_specific_edge" %in% names(pair_scores)) sum(pair_scores$is_both_proteoform_specific_edge, na.rm = TRUE) else 0L,
    n_pairs_with_shared_proteoform_features = if (nrow(pair_scores) > 0 && "has_shared_proteoform_feature" %in% names(pair_scores)) sum(pair_scores$has_shared_proteoform_feature, na.rm = TRUE) else 0L,
    n_pairs_with_local_corr = if (nrow(pair_scores) > 0) sum(is.finite(pair_scores$local_pearson_corr)) else 0L,
    n_pairs_with_global_corr = if (nrow(pair_scores) > 0 && "global_pearson_corr" %in% names(pair_scores)) sum(is.finite(pair_scores$global_pearson_corr)) else 0L,
    n_pairs_global_corr_pass_hint = if (nrow(pair_scores) > 0 && "global_correlation_pass_hint" %in% names(pair_scores)) sum(pair_scores$global_correlation_pass_hint, na.rm = TRUE) else 0L,
    n_pairs_with_mw_score = if (nrow(pair_scores) > 0) sum(is.finite(pair_scores$mw_consistency_score)) else 0L,
    n_pairs_with_peak_shape_score = if (nrow(pair_scores) > 0 && "peak_shape_score" %in% names(pair_scores)) sum(is.finite(pair_scores$peak_shape_score)) else 0L,
    n_pairs_with_multiform_left = if (nrow(pair_scores) > 0 && "protein_has_multiple_proteoforms" %in% names(pair_scores)) sum(pair_scores$protein_has_multiple_proteoforms, na.rm = TRUE) else 0L,
    n_pairs_with_multiform_right = if (nrow(pair_scores) > 0 && "protein_has_multiple_proteoforms_b" %in% names(pair_scores)) sum(pair_scores$protein_has_multiple_proteoforms_b, na.rm = TRUE) else 0L,
    n_pairs_with_semi_specific_left = if (nrow(pair_scores) > 0 && "entity_has_semi_specific_peptide" %in% names(pair_scores)) sum(pair_scores$entity_has_semi_specific_peptide, na.rm = TRUE) else 0L,
    n_pairs_with_semi_specific_right = if (nrow(pair_scores) > 0 && "entity_has_semi_specific_peptide_b" %in% names(pair_scores)) sum(pair_scores$entity_has_semi_specific_peptide_b, na.rm = TRUE) else 0L,
    n_candidate_complexes = nrow(candidate_complexes$summary),
    n_candidate_complex_members = nrow(candidate_complexes$members),
    n_connected_component_complexes = nrow(connected_complexes$summary),
    n_hub_neighborhood_complexes = nrow(hub_complexes$summary),
    peak_tolerance_slices = params$peak_tolerance_slices %||% 2,
    correlation_window_slices = params$correlation_window_slices %||% 12,
    mw_relative_tolerance_at_2sd = params$mw_relative_tolerance_at_2sd %||% 0.5,
    stoich_log2_tolerance_at_2sd = params$stoich_log2_tolerance_at_2sd %||% 2,
    peak_shape_log2_tolerance_at_2sd = params$peak_shape_log2_tolerance_at_2sd %||% 2,
    global_profile_correlation_enabled = isTRUE((params$global_profile_correlation %||% list())$enabled %||% TRUE),
    global_profile_correlation_smoothing_sigma = (params$global_profile_correlation %||% interaction_default_config()$global_profile_correlation)$smoothing_sigma %||% 1.25,
    global_profile_correlation_hint = (params$global_profile_correlation %||% interaction_default_config()$global_profile_correlation)$min_correlation_hint %||% 0.65,
    low_peptide_profile_rescue_enabled = isTRUE((params$low_peptide_profile_rescue %||% interaction_default_config()$low_peptide_profile_rescue)$enabled %||% TRUE),
    low_peptide_profile_rescue_entity_scope = (params$low_peptide_profile_rescue %||% interaction_default_config()$low_peptide_profile_rescue)$entity_scope %||% "protein",
    low_peptide_profile_rescue_min_peptides = (params$low_peptide_profile_rescue %||% interaction_default_config()$low_peptide_profile_rescue)$min_peptides %||% 2,
    low_peptide_profile_rescue_max_peptides = (params$low_peptide_profile_rescue %||% interaction_default_config()$low_peptide_profile_rescue)$max_peptides %||% 2,
    candidate_complex_min_score = connected_params$min_interaction_score %||% complex_params$min_interaction_score %||% 0.85,
    candidate_complex_peak_window_slices = connected_params$peak_window_slices %||% complex_params$peak_window_slices %||% 2,
    candidate_complex_min_entities = connected_params$min_entities %||% complex_params$min_entities %||% 3,
    hub_neighborhood_min_score = hub_params$min_interaction_score %||% connected_params$min_interaction_score %||% complex_params$min_interaction_score %||% 0.85,
    hub_neighborhood_min_neighbors = hub_params$min_neighbors %||% 2,
    biological_qc_enabled = isTRUE(biological_qc_params$enabled %||% FALSE),
    go_semantic_similarity_enabled = isTRUE(complex_params$enabled %||% TRUE) &&
      isTRUE(biological_qc_params$enabled) && isTRUE(biological_qc_params$go_semantic_similarity$enabled),
    go_semantic_similarity_threshold = (biological_qc_params$go_semantic_similarity %||% list())$threshold %||% 0.8,
    go_semantic_similarity_effective_threshold = if ("go_similarity_threshold" %in% names(candidate_complexes$summary)) interaction_first_non_na(candidate_complexes$summary$go_similarity_threshold) else NA_real_,
    go_semantic_similarity_threshold_source = if ("go_similarity_threshold_source" %in% names(candidate_complexes$summary)) interaction_first_non_na(candidate_complexes$summary$go_similarity_threshold_source) else NA_character_,
    go_semantic_similarity_baseline_status = if ("go_baseline_status" %in% names(candidate_complexes$summary)) interaction_first_non_na(candidate_complexes$summary$go_baseline_status) else NA_character_,
    known_complex_overlap_qc_enabled = isTRUE((biological_qc_params$known_complex_overlap %||% list())$enabled %||% TRUE),
    known_complex_overlap_min_jaccard_to_flag = (biological_qc_params$known_complex_overlap %||% list())$min_jaccard_to_flag %||% 0.2,
    n_candidate_complexes_go_pass = if ("go_qc_action" %in% names(candidate_complexes$summary)) sum(candidate_complexes$summary$go_qc_action == "pass_go_similarity", na.rm = TRUE) else 0L,
    n_candidate_complexes_go_review = if ("go_qc_action" %in% names(candidate_complexes$summary)) sum(candidate_complexes$summary$go_qc_action == "review_low_go_similarity", na.rm = TRUE) else 0L,
    n_candidate_complexes_with_known_overlap = if ("known_complex_best_overlap_count" %in% names(candidate_complexes$summary)) sum(candidate_complexes$summary$known_complex_best_overlap_count > 0, na.rm = TRUE) else 0L,
    shared_feature_policy = (params$proteoform_feature_handling %||% interaction_default_config()$proteoform_feature_handling)$shared_feature_policy %||% "collapse_to_protein",
    allow_shared_feature_splitting = isTRUE((params$proteoform_feature_handling %||% list())$allow_shared_feature_splitting %||% FALSE),
    network_proteoform_filter_enabled = isTRUE((params$network_proteoform_entity_filter %||% interaction_default_config()$network_proteoform_entity_filter)$enabled %||% TRUE),
    network_minor_relative_intensity_fraction = (params$network_proteoform_entity_filter %||% interaction_default_config()$network_proteoform_entity_filter)$minor_relative_intensity_fraction %||% 0.05
  )

  output_paths <- list()
  if (isTRUE(write_outputs)) {
    out_dir <- interaction_output_dir(cfg, params)
    if (exists("ensure_dir_path", mode = "function")) {
      ensure_dir_path(out_dir)
    } else {
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    }

    output_paths$feature_table_tsv <- file.path(out_dir, "interaction_feature_table.tsv")
    output_paths$pair_scores_tsv <- file.path(out_dir, "interaction_pair_scores.tsv")
    output_paths$pair_scores_rds <- file.path(out_dir, "interaction_pair_scores.rds")
    output_paths$feature_network_edges_tsv <- file.path(out_dir, "interaction_feature_network_edges.tsv")
    output_paths$candidate_complexes_tsv <- file.path(out_dir, "interaction_candidate_complexes.tsv")
    output_paths$candidate_complex_members_tsv <- file.path(out_dir, "interaction_candidate_complex_members.tsv")
    output_paths$candidate_complex_edges_tsv <- file.path(out_dir, "interaction_candidate_complex_edges.tsv")
    output_paths$candidate_complex_go_similarity_tsv <- file.path(out_dir, "interaction_candidate_complex_go_similarity.tsv")
    output_paths$candidate_complex_go_similarity_baseline_tsv <- file.path(out_dir, "interaction_candidate_complex_go_similarity_baseline.tsv")
    output_paths$candidate_complex_go_filtered_tsv <- file.path(out_dir, "interaction_candidate_complexes_go_filtered.tsv")
    output_paths$candidate_complex_go_filtered_members_tsv <- file.path(out_dir, "interaction_candidate_complex_members_go_filtered.tsv")
    output_paths$candidate_complex_known_overlap_tsv <- file.path(out_dir, "interaction_candidate_complex_known_overlap.tsv")
    output_paths$candidate_complexes_rds <- file.path(out_dir, "interaction_candidate_complexes.rds")
    output_paths$summary_tsv <- file.path(out_dir, "interaction_scoring_summary.tsv")
    output_paths$low_peptide_profile_rescue_report_tsv <- file.path(out_dir, "low_peptide_profile_rescue_report.tsv")
    output_paths$low_peptide_profile_rescue_candidates_tsv <- file.path(out_dir, "low_peptide_profile_rescue_candidates.tsv")

    fwrite(features, output_paths$feature_table_tsv, sep = "\t")
    fwrite(pair_scores, output_paths$pair_scores_tsv, sep = "\t")
    saveRDS(pair_scores, output_paths$pair_scores_rds)
    fwrite(pair_scores, output_paths$feature_network_edges_tsv, sep = "\t")
    fwrite(candidate_complexes$summary, output_paths$candidate_complexes_tsv, sep = "\t")
    fwrite(candidate_complexes$members, output_paths$candidate_complex_members_tsv, sep = "\t")
    fwrite(candidate_complexes$edges, output_paths$candidate_complex_edges_tsv, sep = "\t")
    fwrite(candidate_complexes$go_similarity %||% data.table(), output_paths$candidate_complex_go_similarity_tsv, sep = "\t")
    fwrite(candidate_complexes$go_similarity_baseline %||% data.table(), output_paths$candidate_complex_go_similarity_baseline_tsv, sep = "\t")
    fwrite(candidate_complexes$go_filtered_summary %||% data.table(), output_paths$candidate_complex_go_filtered_tsv, sep = "\t")
    fwrite(candidate_complexes$go_filtered_members %||% data.table(), output_paths$candidate_complex_go_filtered_members_tsv, sep = "\t")
    fwrite(candidate_complexes$known_complex_overlap %||% data.table(), output_paths$candidate_complex_known_overlap_tsv, sep = "\t")
    saveRDS(candidate_complexes, output_paths$candidate_complexes_rds)
    fwrite(summary, output_paths$summary_tsv, sep = "\t")
    fwrite(low_peptide_rescue$report, output_paths$low_peptide_profile_rescue_report_tsv, sep = "\t")
    if (!is.null(low_peptide_rescue$candidate_report)) {
      fwrite(low_peptide_rescue$candidate_report, output_paths$low_peptide_profile_rescue_candidates_tsv, sep = "\t")
    }
  }

  list(
    params = params,
    feature_table = features,
    profiles = profiles,
    low_peptide_profile_rescue = low_peptide_rescue,
    pair_scores = pair_scores,
    candidate_complexes = candidate_complexes,
    summary = summary,
    output_paths = output_paths
  )
}

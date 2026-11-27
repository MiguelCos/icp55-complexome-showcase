# Portal-transfer exporter for the shared complexome web viewer.
#
# This is deliberately separate from the nested Parquet/JSON static bundle.
# It converts the same canonical tables into a flat, data-only, validated
# transfer package owned by contract version 1.0.

data_viewer_portal_contract_version <- "1.0"
data_viewer_portal_viewer <- "extended_complexome_viewer"

if (!exists("data_viewer_portal_load_dictionary", mode = "function")) {
  .data_viewer_portal_root <- dirname(normalizePath(
    getOption("standard_pipeline.main_dir", default = file.path(getwd(), "main")),
    winslash = "/", mustWork = FALSE
  ))
  source(file.path(.data_viewer_portal_root, "data_viewer", "R", "portal_schema.R"), local = FALSE)
  rm(.data_viewer_portal_root)
}

data_viewer_portal_require <- function() {
  required <- c("data.table", "digest", "jsonlite")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Portal packaging requires R packages: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

data_viewer_portal_mode <- function(value) {
  value <- tolower(trimws(as.character(value %||% "")[[1L]]))
  aliases <- c(
    network = "network",
    `network-focused` = "network",
    network_focused = "network",
    basic = "network",
    minimal = "network",
    quantitative = "quantitative",
    `quantitative-focused` = "quantitative",
    quantitative_focused = "quantitative",
    quant = "quantitative"
  )
  if (!nzchar(value) || !value %in% names(aliases)) {
    stop("Portal dataset mode must be `network` or `quantitative`.", call. = FALSE)
  }
  unname(aliases[[value]])
}

data_viewer_portal_timestamp <- function(time = Sys.time()) {
  value <- format(time, "%Y-%m-%dT%H:%M:%S%z")
  sub("([+-][0-9]{2})([0-9]{2})$", "\\1:\\2", value)
}

data_viewer_portal_scalar <- function(value, default = "") {
  if (is.null(value) || !length(value) || all(is.na(value))) return(default)
  value <- as.character(unlist(value, use.names = FALSE))
  value <- value[!is.na(value) & nzchar(trimws(value))]
  if (!length(value)) default else value[[1L]]
}

data_viewer_portal_text <- function(value, default = "") {
  if (is.null(value) || !length(value)) return(default)
  value <- as.character(unlist(value, use.names = FALSE))
  value <- value[!is.na(value) & nzchar(trimws(value))]
  if (!length(value)) return(default)
  paste(unique(trimws(value)), collapse = " | ")
}

data_viewer_portal_text_entries <- function(value) {
  if (is.null(value) || !length(value)) return(character())
  value <- as.character(unlist(value, use.names = FALSE))
  value <- trimws(value[!is.na(value) & nzchar(trimws(value))])
  unique(value)
}

data_viewer_portal_column <- function(dt, candidates, default = "") {
  column <- candidates[candidates %in% names(dt)][1L]
  if (is.na(column)) {
    if (length(default) == nrow(dt)) default else rep(default, length.out = nrow(dt))
  } else {
    dt[[column]]
  }
}

data_viewer_portal_character <- function(value) {
  value <- as.character(value)
  value[is.na(value)] <- ""
  value <- enc2utf8(value)
  value <- gsub("[\\t\\r\\n]+", " | ", value, perl = TRUE)
  trimws(value)
}

data_viewer_portal_sanitize_table <- function(dt) {
  dt <- data.table::copy(data.table::as.data.table(dt))
  if (any(grepl("[\\t\\r\\n]", names(dt), perl = TRUE))) {
    stop("Portal TSV column names cannot contain tabs or line breaks.", call. = FALSE)
  }
  for (column in names(dt)) {
    value <- dt[[column]]
    if (is.list(value) && !inherits(value, c("POSIXct", "POSIXlt"))) {
      stop("Portal TSV column `", column, "` is a list column.", call. = FALSE)
    }
    if (is.logical(value)) {
      value <- ifelse(is.na(value), "", ifelse(value, "true", "false"))
    } else if (is.factor(value) || is.character(value) || inherits(value, c("Date", "POSIXct", "POSIXlt"))) {
      value <- data_viewer_portal_character(value)
    } else if (is.numeric(value)) {
      value[!is.finite(value)] <- NA
    }
    data.table::set(dt, j = column, value = value)
  }
  dt
}

data_viewer_portal_write_tsv <- function(dt, path) {
  if (!data.table::is.data.table(dt)) dt <- data.table::as.data.table(dt)
  ensure_dir_path(dirname(path))
  batch_size <- 100000L
  # A zero-row input still writes its header in one batch.
  for (first in seq.int(1L, max(1L, nrow(dt)), by = batch_size)) {
    row_count <- min(batch_size, nrow(dt) - first + 1L)
    rows <- first - 1L + seq_len(row_count)
    batch <- data_viewer_portal_sanitize_table(dt[rows])
    data.table::fwrite(
      batch,
      path,
      sep = "\t",
      eol = "\n",
      na = "",
      quote = FALSE,
      bom = FALSE,
      append = first > 1L,
      col.names = first == 1L
    )
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

data_viewer_portal_sha256 <- function(path) {
  paste0("sha256:", data_viewer_file_digest(file = path, algo = "sha256", serialize = FALSE))
}

data_viewer_portal_safe_path <- function(path) {
  is.character(path) && length(path) == 1L && !is.na(path) && nzchar(path) &&
    !grepl("[\\x00-\\x1f]", path, perl = TRUE) &&
    !grepl("^[A-Za-z]:", path) &&
    !startsWith(path, "/") && !startsWith(path, "\\") &&
    !grepl("\\\\", path) &&
    !grepl("^[A-Za-z][A-Za-z0-9+.-]*://", path) &&
    !any(strsplit(gsub("\\\\", "/", path), "/", fixed = TRUE)[[1L]] == "..")
}

# Reproduce JavaScript String.charCodeAt(), including surrogate-pair code units.
data_viewer_portal_utf16_sum <- function(value) {
  vapply(data_viewer_portal_character(value), function(item) {
    points <- utf8ToInt(item)
    if (!length(points)) return(0)
    sum(vapply(points, function(point) {
      if (point <= 0xffffL) return(as.double(point))
      adjusted <- as.double(point) - 0x10000
      high <- 0xd800 + floor(adjusted / 0x400)
      low <- 0xdc00 + (adjusted %% 0x400)
      high + low
    }, numeric(1)))
  }, numeric(1))
}

data_viewer_portal_bucket <- function(value, shard_count) {
  value <- data_viewer_portal_character(value)
  unique_value <- unique(value)
  unique_bucket <- as.integer(
    data_viewer_portal_utf16_sum(unique_value) %% as.integer(shard_count)
  )
  unique_bucket[match(value, unique_value)]
}

data_viewer_portal_prepare_profiles <- function(wide, profile_columns) {
  if (!data.table::is.data.table(wide)) wide <- data.table::as.data.table(wide)
  required_identity <- c("entity_key", "entity_type")
  missing <- setdiff(c(required_identity, profile_columns), names(wide))
  if (length(missing)) {
    stop("Cannot build portal profiles; missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  value <- function(candidates, default = "") data_viewer_portal_column(wide, candidates, default)
  profiles <- data.table::data.table(
    feature_type = tolower(data_viewer_portal_character(value(c("entity_type", "feature_type"), "protein"))),
    Viewer_ID = data_viewer_portal_character(wide$entity_key),
    entity_id = data_viewer_portal_character(value(c("entity_id", "Viewer_ID"))),
    Accession = data_viewer_portal_character(value(c("protein_id", "Accession", "Uniprot_ID"))),
    Uniprot_ID = data_viewer_portal_character(value(c("protein_id", "Uniprot_ID", "Accession"))),
    Gene = data_viewer_portal_character(value(c("gene_name", "Gene"))),
    `Protein name` = data_viewer_portal_character(value(c("protein_name", "Protein name"))),
    `Pred. Protein MW [kDa]` = suppressWarnings(as.numeric(value(c("predicted_mw_kda", "Pred. Protein MW [kDa]"), NA_real_))),
    protein_id = data_viewer_portal_character(value(c("protein_id", "Accession", "Uniprot_ID"))),
    proteoform_id = data_viewer_portal_character(value(c("proteoform_id"))),
    peptide_id = data_viewer_portal_character(value(c("peptide_id")))
  )
  if ("proteoform_ids_by_sample" %in% names(wide)) {
    profiles[
      ,
      proteoform_ids_by_sample := data_viewer_portal_character(wide$proteoform_ids_by_sample)
    ]
  }

  profile_values <- data.table::copy(wide[, ..profile_columns])
  for (column in profile_columns) {
    data.table::set(profile_values, j = column, value = suppressWarnings(as.numeric(profile_values[[column]])))
  }
  cbind(profiles, profile_values)
}

data_viewer_portal_prepare_samples <- function(fractions, profile_columns) {
  fractions <- data.table::copy(data.table::as.data.table(fractions))
  if (!"profile_column" %in% names(fractions)) stop("Fraction table requires `profile_column`.", call. = FALSE)
  index <- match(profile_columns, data_viewer_portal_character(fractions$profile_column))
  if (anyNA(index)) stop("Fraction table does not cover every profile column.", call. = FALSE)
  fractions <- fractions[index]
  prefix <- sub("\\|[^|]+$", "", profile_columns, perl = TRUE)
  fractions[, profile_prefix := prefix]
  if (!"sample" %in% names(fractions)) fractions[, sample := profile_prefix]
  if (!"condition" %in% names(fractions)) fractions[, condition := sample]
  if (!"replicate" %in% names(fractions)) fractions[, replicate := 1L]
  if (!"calibrated_mw" %in% names(fractions)) fractions[, calibrated_mw := NA_real_]
  samples <- unique(fractions[, .(
    sample_id = data_viewer_portal_character(sample),
    profile_prefix = data_viewer_portal_character(profile_prefix),
    condition = data_viewer_portal_character(condition),
    replicate = suppressWarnings(as.integer(replicate))
  )], by = "profile_prefix")
  samples[is.na(replicate), replicate := 1L]
  list(fractions = fractions, samples = samples)
}

data_viewer_portal_first_text <- function(value) {
  value <- data_viewer_portal_character(value)
  value <- value[nzchar(value)]
  if (length(value)) value[[1L]] else ""
}

data_viewer_portal_prepare_network <- function(edges) {
  edges <- data.table::as.data.table(edges)
  if (!nrow(edges)) {
    return(list(edges = data.table::data.table(), nodes = data.table::data.table(), warnings = character()))
  }
  value <- function(candidates, default = "") data_viewer_portal_column(edges, candidates, default)
  raw_id <- data_viewer_portal_character(value(c("edge_id", "pair_id")))
  result <- data.table::data.table(
    source_edge_id = raw_id,
    source = data_viewer_portal_character(value(c("source_entity_key", "source", "source_id", "entity_id"))),
    target = data_viewer_portal_character(value(c("target_entity_key", "target", "target_id", "entity_id_b"))),
    score = suppressWarnings(as.numeric(value(c("interaction_score", "score"), NA_real_))),
    condition = data_viewer_portal_character(value(c("condition", "Condition"))),
    source_protein = data_viewer_portal_character(value(c("source_protein", "protein_id"))),
    target_protein = data_viewer_portal_character(value(c("target_protein", "protein_id_b"))),
    source_gene = data_viewer_portal_character(value(c("source_gene", "gene_name"))),
    target_gene = data_viewer_portal_character(value(c("target_gene", "gene_name_b"))),
    source_feature_id = data_viewer_portal_character(value(c("source_feature_id", "feature_entity_id"))),
    target_feature_id = data_viewer_portal_character(value(c("target_feature_id", "feature_entity_id_b"))),
    source_node_class = data_viewer_portal_character(value(c("source_node_class"))),
    target_node_class = data_viewer_portal_character(value(c("target_node_class"))),
    qvalue = suppressWarnings(as.numeric(value(c("qvalue", "q_value"), NA_real_))),
    source_peak_qvalue = suppressWarnings(as.numeric(value("source_peak_qvalue", NA_real_))),
    target_peak_qvalue = suppressWarnings(as.numeric(value("target_peak_qvalue", NA_real_))),
    source_apex = suppressWarnings(as.numeric(value("source_apex", NA_real_))),
    target_apex = suppressWarnings(as.numeric(value("target_apex", NA_real_))),
    source_apex_mw = suppressWarnings(as.numeric(value("source_apex_mw", NA_real_))),
    target_apex_mw = suppressWarnings(as.numeric(value("target_apex_mw", NA_real_))),
    source_feature_status = data_viewer_portal_character(value("source_feature_status")),
    target_feature_status = data_viewer_portal_character(value("target_feature_status")),
    edge_resolution_class = data_viewer_portal_character(value(c("edge_resolution_class", "feature_resolution_class")))
  )
  warnings <- character()
  incomplete <- !nzchar(result$source) | !nzchar(result$target)
  if (any(incomplete)) {
    warnings <- c(warnings, paste(sum(incomplete), "network rows with empty endpoints were omitted."))
    result <- result[!incomplete]
  }
  self <- result$source == result$target
  if (any(self)) {
    warnings <- c(warnings, paste(sum(self), "network self-edges were omitted."))
    result <- result[!self]
  }
  result <- unique(result)
  semantic <- paste(
    result$condition, result$source, result$target,
    result$source_feature_id, result$target_feature_id,
    format(result$score, scientific = FALSE, digits = 17),
    format(result$qvalue, scientific = FALSE, digits = 17),
    sep = "||"
  )
  candidate <- ifelse(nzchar(result$source_edge_id), result$source_edge_id, semantic)
  duplicated_id <- duplicated(candidate) | duplicated(candidate, fromLast = TRUE)
  if (any(duplicated_id)) {
    suffix <- vapply(semantic[duplicated_id], function(item) {
      substr(digest::digest(item, algo = "sha256", serialize = FALSE), 1L, 16L)
    }, character(1))
    candidate[duplicated_id] <- paste(candidate[duplicated_id], suffix, sep = "||")
  }
  if (anyDuplicated(candidate)) stop("Network rows cannot be assigned stable unique edge IDs.", call. = FALSE)
  result[, edge_id := candidate]
  data.table::setcolorder(result, c(
    "edge_id", "source", "target", "score", "condition", "source_edge_id",
    setdiff(names(result), c("edge_id", "source", "target", "score", "condition", "source_edge_id"))
  ))

  endpoint_rows <- data.table::rbindlist(list(
    result[, .(
      node_id = source, protein_id = source_protein, gene_name = source_gene,
      node_feature_type = source_node_class,
      apex = source_apex, apex_mw = source_apex_mw,
      peak_qvalue = source_peak_qvalue, feature_status = source_feature_status,
      feature_id = ifelse(nzchar(source_feature_id), source_feature_id, source),
      edge_id,
      condition
    )],
    result[, .(
      node_id = target, protein_id = target_protein, gene_name = target_gene,
      node_feature_type = target_node_class,
      apex = target_apex, apex_mw = target_apex_mw,
      peak_qvalue = target_peak_qvalue, feature_status = target_feature_status,
      feature_id = ifelse(nzchar(target_feature_id), target_feature_id, target),
      edge_id,
      condition
    )]
  ), use.names = TRUE)
  nodes <- endpoint_rows[, .(
    protein_id = data_viewer_portal_first_text(protein_id),
    gene_name = data_viewer_portal_first_text(gene_name),
    node_feature_type = data_viewer_portal_first_text(node_feature_type),
    apex = apex[[1L]],
    apex_mw = apex_mw[[1L]],
    peak_qvalue = peak_qvalue[[1L]],
    feature_status = data_viewer_portal_first_text(feature_status),
    condition = paste(sort(unique(condition[nzchar(condition)])), collapse = ";"),
    degree = data.table::uniqueN(edge_id),
    n_called_features = data.table::uniqueN(feature_id[nzchar(feature_id)]),
    n_protein_features = data.table::uniqueN(feature_id[node_feature_type %in% c("protein", "protein_level", "single_proteoform") & nzchar(feature_id)]),
    n_proteoform_features = data.table::uniqueN(feature_id[grepl("proteoform", node_feature_type, fixed = TRUE) & nzchar(feature_id)])
  ), by = node_id]
  nodes[, label := ifelse(
    nzchar(gene_name) & nzchar(protein_id),
    paste(gene_name, protein_id, sep = " | "),
    ifelse(nzchar(gene_name), gene_name, ifelse(nzchar(protein_id), protein_id, node_id))
  )]
  list(edges = result, nodes = nodes, warnings = warnings)
}

data_viewer_portal_result_ids <- function(result_id, semantic) {
  candidate <- data_viewer_portal_character(result_id)
  candidate[!nzchar(candidate)] <- vapply(semantic[!nzchar(candidate)], function(item) {
    paste0("result::", substr(digest::digest(item, algo = "sha256", serialize = FALSE), 1L, 24L))
  }, character(1))
  duplicated_id <- duplicated(candidate) | duplicated(candidate, fromLast = TRUE)
  if (any(duplicated_id)) {
    candidate[duplicated_id] <- paste0(candidate[duplicated_id], "::", vapply(
      semantic[duplicated_id],
      function(item) substr(digest::digest(item, algo = "sha256", serialize = FALSE), 1L, 16L),
      character(1)
    ))
  }
  if (anyDuplicated(candidate)) stop("Differential rows cannot be assigned stable result IDs.", call. = FALSE)
  candidate
}

data_viewer_portal_prepare_differential <- function(
    results,
    adjusted_p_cutoff = 0.05,
    absolute_log2fc_cutoff = 0) {
  if (length(adjusted_p_cutoff) != 1L || !is.finite(adjusted_p_cutoff) || adjusted_p_cutoff < 0 || adjusted_p_cutoff > 1) {
    stop("Adjusted p-value cutoff must be a finite number in [0,1].", call. = FALSE)
  }
  if (length(absolute_log2fc_cutoff) != 1L || !is.finite(absolute_log2fc_cutoff) || absolute_log2fc_cutoff < 0) {
    stop("Absolute log2 fold-change cutoff must be a finite non-negative number.", call. = FALSE)
  }
  results <- data.table::as.data.table(results)
  empty <- list(abundance = data.table::data.table(), profile = data.table::data.table())
  if (!nrow(results)) return(empty)
  value <- function(candidates, default = "") data_viewer_portal_column(results, candidates, default)
  method <- tolower(data_viewer_portal_character(value(c("method"))))
  contrast <- data_viewer_portal_character(value(c("contrast", "contrast_id")))
  profile_id <- data_viewer_portal_character(value(c("entity_key", "profile_id", "Viewer_ID")))
  analysis_unit_raw <- data_viewer_portal_character(value(c("analysis_unit_id", "feature_id", "entity_id")))
  apex <- suppressWarnings(as.numeric(value(c("apex", "apex_fraction"), NA_real_)))
  apex_token <- ifelse(is.finite(apex), format(apex, scientific = FALSE, trim = TRUE, digits = 15), "global")
  analysis_unit <- paste(
    method,
    profile_id,
    ifelse(nzchar(analysis_unit_raw), analysis_unit_raw, "profile"),
    apex_token,
    sep = "::"
  )
  result_id <- paste(analysis_unit, contrast, sep = "||")
  adjusted <- suppressWarnings(as.numeric(value(c("adjusted_p_value", "q_value", "qvalue"), NA_real_)))
  p_value <- suppressWarnings(as.numeric(value(c("p_value"), NA_real_)))
  q_value <- suppressWarnings(as.numeric(value(c("q_value", "qvalue", "adjusted_p_value"), NA_real_)))
  effect_name <- data_viewer_portal_character(value(c("effect_name")))
  effect_value <- suppressWarnings(as.numeric(value(c("effect_value"), NA_real_)))
  log2fc <- suppressWarnings(as.numeric(value(c("log2fc", "log2_fold_change"), NA_real_)))
  is_profile <- method %in% c("manhattan", "profile_distance", "profile-distance") |
    grepl("distance", tolower(effect_name), fixed = TRUE)
  abundance <- data.table::data.table(
    result_id = result_id[!is_profile],
    analysis_unit_id = analysis_unit[!is_profile],
    profile_id = profile_id[!is_profile],
    contrast_id = contrast[!is_profile],
    method = method[!is_profile],
    feature_type = tolower(data_viewer_portal_character(value(c("entity_level", "feature_type"), "protein"))[!is_profile]),
    protein_id = data_viewer_portal_character(value(c("protein_id")))[!is_profile],
    apex = apex[!is_profile],
    log2_fold_change = log2fc[!is_profile],
    p_value = p_value[!is_profile],
    adjusted_p_value = adjusted[!is_profile],
    q_value = q_value[!is_profile],
    effect_name = effect_name[!is_profile],
    effect_value = effect_value[!is_profile],
    analysis_status = data_viewer_portal_character(value(c("test_status", "analysis_status"), "ok"))[!is_profile],
    is_exploratory = data_viewer_truthy(value(c("is_exploratory"), FALSE))[!is_profile]
  )
  if (nrow(abundance)) {
    abundance[, significant :=
      is.finite(adjusted_p_value) & adjusted_p_value <= adjusted_p_cutoff &
        is.finite(log2_fold_change) & abs(log2_fold_change) >= absolute_log2fc_cutoff]
    abundance[, direction := data.table::fcase(
      is.na(adjusted_p_value), "not_tested",
      !significant, "not_significant",
      is.finite(log2_fold_change) & log2_fold_change > 0, "up",
      is.finite(log2_fold_change) & log2_fold_change < 0, "down",
      default = "not_significant"
    )]
  }
  profile <- data.table::data.table(
    result_id = result_id[is_profile],
    analysis_unit_id = analysis_unit[is_profile],
    profile_id = profile_id[is_profile],
    contrast_id = contrast[is_profile],
    method = method[is_profile],
    feature_type = tolower(data_viewer_portal_character(value(c("entity_level", "feature_type"), "protein"))[is_profile]),
    protein_id = data_viewer_portal_character(value(c("protein_id")))[is_profile],
    apex = apex[is_profile],
    effect_name = effect_name[is_profile],
    effect_value = effect_value[is_profile],
    p_value = p_value[is_profile],
    adjusted_p_value = adjusted[is_profile],
    q_value = q_value[is_profile],
    mean_between = suppressWarnings(as.numeric(value(c("manhattan_mean_between"), NA_real_)))[is_profile],
    mean_within = suppressWarnings(as.numeric(value(c("manhattan_mean_within"), NA_real_)))[is_profile],
    distance_delta = suppressWarnings(as.numeric(value(c("manhattan_delta"), NA_real_)))[is_profile],
    distance_ratio = suppressWarnings(as.numeric(value(c("manhattan_ratio"), NA_real_)))[is_profile],
    log2_distance_ratio = suppressWarnings(as.numeric(value(c("manhattan_log2_ratio", "effect_value"), NA_real_)))[is_profile],
    analysis_status = data_viewer_portal_character(value(c("test_status", "analysis_status"), "ok"))[is_profile],
    is_exploratory = data_viewer_truthy(value(c("is_exploratory"), TRUE))[is_profile]
  )
  list(abundance = unique(abundance), profile = unique(profile))
}

data_viewer_portal_infer_contrast <- function(contrast_id, cfg, explicit = list()) {
  if (length(explicit)) {
    for (item in explicit) {
      if (identical(data_viewer_portal_scalar(item$contrast_id), contrast_id)) {
        return(list(
          contrast_id = contrast_id,
          numerator = data_viewer_portal_scalar(item$numerator),
          denominator = data_viewer_portal_scalar(item$denominator),
          label = data_viewer_portal_scalar(item$label, contrast_id)
        ))
      }
    }
  }
  match <- regexec("^(.+?)[._ -]+vs[._ -]+(.+)$", contrast_id, ignore.case = TRUE, perl = TRUE)
  pieces <- regmatches(contrast_id, match)[[1L]]
  numerator <- if (length(pieces) == 3L) pieces[[2L]] else data_viewer_portal_scalar(
    cfg$differential_abundance$contrast_numerator %||% cfg$conditions$treatment
  )
  denominator <- if (length(pieces) == 3L) pieces[[3L]] else data_viewer_portal_scalar(
    cfg$differential_abundance$contrast_denominator %||% cfg$conditions$control
  )
  if (!nzchar(numerator) || !nzchar(denominator)) {
    stop("Cannot infer numerator and denominator for contrast `", contrast_id, "`.", call. = FALSE)
  }
  list(
    contrast_id = contrast_id,
    numerator = numerator,
    denominator = denominator,
    label = paste(numerator, "versus", denominator)
  )
}

data_viewer_portal_contrasts <- function(differential, cfg, portal_cfg) {
  ids <- unique(c(
    data_viewer_portal_character(differential$abundance$contrast_id %||% character()),
    data_viewer_portal_character(differential$profile$contrast_id %||% character())
  ))
  ids <- sort(ids[nzchar(ids)])
  lapply(ids, data_viewer_portal_infer_contrast, cfg = cfg, explicit = portal_cfg$contrasts %||% list())
}

data_viewer_portal_prepare_peptides <- function(peptides, cfg = list()) {
  peptides <- data.table::copy(data.table::as.data.table(peptides))
  if (!nrow(peptides)) return(peptides)
  required <- list(
    protein_id = c("protein_id", "Accession", "Uniprot_ID"),
    peptide_sequence = c("peptide_sequence", "sequence"),
    start = c("start", "peptide_position_start"),
    end = c("end", "peptide_position_end"),
    modified_sequence = c("modified_sequence", "Modified.Sequence"),
    peptide_id = c("peptide_id", "peptide_feature_id"),
    proteoform_id = c("proteoform_id"),
    protein_length = c("protein_length")
  )
  for (target in names(required)) {
    if (target %in% names(peptides)) next
    source <- required[[target]][required[[target]] %in% names(peptides)][1L]
    if (!is.na(source)) {
      peptides[, (target) := get(source)]
    } else {
      peptides[, (target) := if (target %in% c("start", "end", "protein_length")) NA_integer_ else ""]
    }
  }
  for (column in c("start", "end", "protein_length")) {
    peptides[, (column) := suppressWarnings(as.integer(get(column)))]
  }
  if (exists("data_viewer_fill_peptide_protein_length", mode = "function")) {
    peptides <- data_viewer_fill_peptide_protein_length(peptides, cfg)
  }
  data.table::setcolorder(peptides, c(names(required), setdiff(names(peptides), names(required))))
  peptides
}

data_viewer_portal_prepare_point_stats <- function(stats, profiles, profile_columns) {
  if (!data.table::is.data.table(stats)) stats <- data.table::as.data.table(stats)
  if (!nrow(stats)) return(data.table::data.table())
  value <- function(candidates, default = "") data_viewer_portal_column(stats, candidates, default)
  result <- data.table::data.table(
    profile_id = data_viewer_portal_character(value(c("entity_key", "profile_id", "Viewer_ID"))),
    profile_col = data_viewer_portal_character(value(c("profile_column", "profile_col"))),
    n_identified_peptides = suppressWarnings(as.integer(value(c("n_identified_peptides", "n_peptides"), 0L))),
    raw_intensity = suppressWarnings(as.numeric(value(c("raw_intensity", "Intensity_raw"), NA_real_))),
    normalized_intensity = suppressWarnings(as.numeric(value(c("normalized_intensity", "Intensity_loess"), NA_real_)))
  )
  if (anyDuplicated(result, by = c("profile_id", "profile_col"))) {
    stop("Point-stat `(profile_id, profile_col)` keys must be unique.", call. = FALSE)
  }
  profile_row <- match(result$profile_id, profiles$Viewer_ID)
  result[, profile_intensity := NA_real_]
  for (column in intersect(unique(result$profile_col), profile_columns)) {
    index <- which(result$profile_col == column & !is.na(profile_row))
    data.table::set(
      result, i = index, j = "profile_intensity",
      value = suppressWarnings(as.numeric(profiles[[column]][profile_row[index]]))
    )
  }
  result
}

data_viewer_portal_prepare_evidence <- function(evidence, profile_columns) {
  if (!data.table::is.data.table(evidence)) evidence <- data.table::as.data.table(evidence)
  if (!nrow(evidence)) return(data.table::data.table())
  value <- function(candidates, default = "") data_viewer_portal_column(evidence, candidates, default)
  profile_col <- data_viewer_portal_character(value(c("profile_column", "profile_col")))
  supplied_index <- suppressWarnings(as.integer(value(c("profile_index"), NA_integer_)))
  derived_index <- match(profile_col, profile_columns)
  unknown_column <- nzchar(profile_col) & is.na(derived_index)
  if (any(unknown_column)) {
    stop("Peptide evidence references profile columns absent from the exported profile matrix.", call. = FALSE)
  }
  inconsistent <- nzchar(profile_col) & !is.na(supplied_index) & supplied_index != derived_index
  if (any(inconsistent)) {
    stop("Peptide evidence profile_index disagrees with profile_column.", call. = FALSE)
  }
  profile_index <- data.table::copy(supplied_index)
  profile_index[is.na(profile_index)] <- derived_index[is.na(profile_index)]
  rm(profile_col, supplied_index, derived_index, unknown_column, inconsistent)
  # Assemble owned columns once to avoid a second full-table copy.
  result <- list(
    profile_id = data_viewer_portal_character(value(c("entity_key", "profile_id", "Viewer_ID"))),
    profile_index = profile_index,
    peptide_id = data_viewer_portal_character(value(c("peptide_id"))),
    peptide_sequence = data_viewer_portal_character(value(c("peptide_sequence", "sequence"))),
    modified_sequence = data_viewer_portal_character(value(c("modified_sequence"))),
    raw_intensity = data.table::copy(suppressWarnings(as.numeric(value(c("raw_intensity", "Intensity_raw"), NA_real_)))),
    normalized_intensity = data.table::copy(suppressWarnings(as.numeric(value(c("normalized_intensity", "Intensity_loess"), NA_real_)))),
    q_value = data.table::copy(suppressWarnings(as.numeric(value(c("q_value", "qvalue", "Q.Value"), NA_real_))))
  )
  data.table::setDT(result)
  result
}

data_viewer_portal_metadata <- function(cfg, metadata_source, project, dataset_id, mode, profile_columns, fractions, samples, differential, portal_cfg) {
  mw <- suppressWarnings(as.numeric(fractions$calibrated_mw))
  if (length(mw) != length(profile_columns) || any(!is.finite(mw))) {
    stop("Portal metadata requires one finite calibrated MW value per profile column.", call. = FALSE)
  }
  profile_types <- portal_cfg$source_level %||% metadata_source$SOURCE_LEVEL %||% "combined"
  taxonomy_id <- suppressWarnings(as.integer(
    portal_cfg$taxonomy_id %||% cfg$project$taxonomy_id %||% metadata_source$TAXONOMY_ID %||% NA_integer_
  ))
  if (length(taxonomy_id) != 1L || is.na(taxonomy_id) || taxonomy_id < 1L) {
    stop("Portal metadata requires a positive integer TAXONOMY_ID.", call. = FALSE)
  }
  metadata_cfg <- portal_cfg$metadata %||% list()
  metadata <- list(
    MAINTITLE = data_viewer_portal_scalar(metadata_cfg$maintitle, data_viewer_portal_scalar(metadata_source$MAINTITLE, data_viewer_portal_scalar(project$title, dataset_id))),
    SHORT = data_viewer_portal_scalar(
      metadata_cfg$short,
      data_viewer_portal_scalar(
        metadata_source$SHORT,
        data_viewer_portal_scalar(project$id, toupper(dataset_id))
      )
    ),
    COMMENTS = data_viewer_portal_text(metadata_cfg$comments, data_viewer_portal_text(metadata_source$COMMENTS, "Portal-ready complexome viewer transfer package.")),
    LEGEND = data_viewer_portal_text(metadata_cfg$legend, data_viewer_portal_text(metadata_source$LEGEND %||% portal_cfg$legend, "MS intensity per fraction versus fraction number.")),
    VERSION = data_viewer_portal_scalar(metadata_cfg$version, data_viewer_portal_scalar(metadata_source$VERSION, data_viewer_portal_scalar(project$version, ""))),
    SPECIES = data_viewer_portal_scalar(metadata_cfg$species, data_viewer_portal_scalar(metadata_source$SPECIES, data_viewer_portal_scalar(project$species, ""))),
    TAXONOMY_ID = taxonomy_id,
    PIPELINE = data_viewer_portal_scalar(metadata_cfg$pipeline, data_viewer_portal_scalar(metadata_source$PIPELINE, "complexProteoformTerminomics")),
    SOURCE_LEVEL = data_viewer_portal_scalar(profile_types, "combined"),
    ID_COLUMN = "Viewer_ID",
    FEATURE_TYPE_COLUMN = "feature_type",
    PROFILE_COLUMN_PATTERN = "^[^|]+\\|[1-9][0-9]*$",
    MW = unname(as.list(mw)),
    dataset_mode = mode,
    samples = lapply(seq_len(nrow(samples)), function(index) as.list(samples[index]))
  )
  processing_legend <- data_viewer_portal_text_entries(
    metadata_cfg$processing_legend %||%
      metadata_source$processing_legend %||%
      metadata_source$PROCESSING_LEGEND
  )
  if (length(processing_legend)) {
    metadata$processing_legend <- unname(as.list(processing_legend))
  }
  contrasts <- data_viewer_portal_contrasts(differential, cfg, portal_cfg)
  if (length(contrasts)) {
    metadata$quantitative_analysis <- list(
      abundance_measure = data_viewer_portal_scalar(portal_cfg$quantitative_analysis$abundance_measure, "normalized profile abundance"),
      normalization = data_viewer_portal_scalar(portal_cfg$quantitative_analysis$normalization, cfg$normalization$method %||% "pipeline normalized"),
      missing_value_policy = data_viewer_portal_scalar(portal_cfg$quantitative_analysis$missing_value_policy, "not imputed unless declared by the producing method"),
      statistical_methods = unname(as.list(sort(unique(data_viewer_portal_character(differential$abundance$method))))),
      multiple_testing_method = data_viewer_portal_scalar(portal_cfg$quantitative_analysis$multiple_testing_method, "BH"),
      significance_defaults = list(
        adjusted_p_value = as.numeric(portal_cfg$significance$adjusted_p_value %||% 0.05),
        absolute_log2_fold_change = as.numeric(portal_cfg$significance$absolute_log2_fold_change %||% 0)
      ),
      contrasts = contrasts
    )
  }
  metadata
}

data_viewer_portal_collect_paths <- function(files) {
  paths <- character()
  for (name in names(files)) {
    value <- files[[name]]
    if (is.character(value)) {
      paths <- c(paths, unname(value))
    } else if (identical(name, "profile_peptide_evidence_shards") && is.list(value)) {
      paths <- c(paths, unname(unlist(value, use.names = FALSE)))
    }
  }
  unique(paths[nzchar(paths)])
}

data_viewer_portal_validate_tables <- function(
    tables,
    metadata,
    mode,
    profile_columns,
    dictionary = data_viewer_portal_load_dictionary()) {
  errors <- character()
  warnings <- character()
  metadata_schema <- data_viewer_portal_validate_metadata_schema(metadata, dictionary, mode)
  errors <- c(errors, metadata_schema$errors)
  warnings <- c(warnings, metadata_schema$warnings)
  for (artifact in setdiff(names(dictionary$artifacts), "metadata")) {
    table <- tables[[artifact]]
    required <- data_viewer_portal_artifact_required(dictionary, artifact, mode)
    if (is.null(table) || (!nrow(table) && !required)) next
    schema_validation <- data_viewer_portal_validate_table_schema(
      table,
      artifact,
      dictionary,
      mode,
      profile_columns,
      require_nonempty = required || nrow(table) > 0L
    )
    errors <- c(errors, schema_validation$errors)
    warnings <- c(warnings, schema_validation$warnings)
  }
  relational_validation <- data_viewer_portal_validate_foreign_keys(
    c(tables, list(metadata = metadata)),
    dictionary,
    profile_columns = profile_columns
  )
  errors <- c(errors, relational_validation$errors)
  warnings <- c(warnings, relational_validation$warnings)
  profiles <- tables$profiles
  profile_ids <- data_viewer_portal_character(profiles$Viewer_ID)
  if (!nrow(profiles)) errors <- c(errors, "profiles.tsv has no data rows.")
  if (any(!nzchar(profile_ids))) errors <- c(errors, "profiles.tsv has empty Viewer_ID values.")
  if (anyDuplicated(profile_ids)) errors <- c(errors, "profiles.tsv Viewer_ID values are not unique.")
  invalid_type <- setdiff(unique(tolower(data_viewer_portal_character(profiles$feature_type))), c("protein", "proteoform", "peptide"))
  if (length(invalid_type)) errors <- c(errors, paste("profiles.tsv has unsupported feature types:", paste(invalid_type, collapse = ", ")))
  if (!length(profile_columns) || !identical(profile_columns, intersect(names(profiles), profile_columns))) {
    errors <- c(errors, "Profile columns are absent or not in declared order.")
  }
  if (length(profile_columns)) {
    pattern_ok <- grepl("^[^|]+\\|[1-9][0-9]*$", profile_columns, perl = TRUE)
    if (any(!pattern_ok)) errors <- c(errors, "Profile column names do not follow <profile_prefix>|<positive_fraction>.")
    negative_values <- vapply(profile_columns, function(column) {
      any(suppressWarnings(as.numeric(profiles[[column]])) < 0, na.rm = TRUE)
    }, logical(1))
    if (any(negative_values)) errors <- c(errors, "profiles.tsv contains negative abundance values.")
  }
  if (length(metadata$MW) != length(profile_columns) || any(!is.finite(as.numeric(metadata$MW)))) {
    errors <- c(errors, "metadata.json MW must contain one finite value per profile column.")
  }
  if (!identical(data_viewer_portal_scalar(metadata$ID_COLUMN), "Viewer_ID")) {
    errors <- c(errors, "metadata.json ID_COLUMN must be Viewer_ID.")
  }

  network <- tables$network_edges
  if (identical(mode, "network") && !nrow(network)) {
    errors <- c(errors, "Network mode requires a nonempty network_edges.tsv.")
  }
  if (nrow(network)) {
    if (any(!nzchar(network$edge_id)) || anyDuplicated(network$edge_id)) errors <- c(errors, "Network edge IDs must be nonempty and unique.")
    if (any(!nzchar(network$source)) || any(!nzchar(network$target))) errors <- c(errors, "Network endpoints must be nonempty.")
    if (any(network$source == network$target)) errors <- c(errors, "Network self-edges are not permitted.")
    if (any(!is.finite(network$score) | network$score < 0 | network$score > 1)) errors <- c(errors, "Network scores must be finite and in [0,1].")
    finite_q <- is.finite(network$qvalue)
    if (any(network$qvalue[finite_q] < 0 | network$qvalue[finite_q] > 1)) errors <- c(errors, "Network q-values must be in [0,1].")
    if (nrow(tables$network_nodes)) {
      endpoints <- unique(c(network$source, network$target))
      missing_nodes <- setdiff(endpoints, tables$network_nodes$node_id)
      if (length(missing_nodes)) errors <- c(errors, "network_nodes.tsv does not cover every edge endpoint.")
      if (anyDuplicated(tables$network_nodes$node_id)) errors <- c(errors, "Network node IDs must be unique.")
      indirect_nodes <- setdiff(endpoints, profile_ids)
      if (length(indirect_nodes)) {
        indirect <- tables$network_nodes[node_id %in% indirect_nodes]
        resolvable <- indirect$protein_id %in% unique(data_viewer_portal_character(profiles$protein_id))
        if (any(resolvable)) {
          warnings <- c(
            warnings,
            paste(
              sum(resolvable),
              "network feature node IDs require network_nodes.protein_id fallback to select a profile."
            )
          )
        }
        if (any(!resolvable)) {
          errors <- c(
            errors,
            paste(
              sum(!resolvable),
              "network nodes have neither a direct Viewer_ID nor a protein_id fallback in profiles.tsv."
            )
          )
        }
      }
    }
  }

  abundance <- tables$differential_abundance
  if (identical(mode, "quantitative") && !nrow(abundance)) {
    errors <- c(errors, "Quantitative mode requires nonempty differential_abundance.tsv results.")
  }
  contrasts <- vapply(metadata$quantitative_analysis$contrasts %||% list(), function(item) {
    data_viewer_portal_scalar(item$contrast_id)
  }, character(1))
  for (name in c("differential_abundance", "profile_differential")) {
    dt <- tables[[name]]
    if (!nrow(dt)) next
    if (any(!nzchar(dt$result_id)) || anyDuplicated(dt$result_id)) {
      errors <- c(errors, paste0(name, " result_id values must be nonempty and unique."))
    }
    if (any(!nzchar(dt$analysis_unit_id)) || anyDuplicated(dt, by = c("analysis_unit_id", "contrast_id"))) {
      errors <- c(errors, paste0(name, " `(analysis_unit_id, contrast_id)` keys must be nonempty and unique."))
    }
    missing_profiles <- setdiff(unique(dt$profile_id), profile_ids)
    if (length(missing_profiles)) errors <- c(errors, paste0(name, " has profile_id values absent from profiles.tsv."))
    missing_contrasts <- setdiff(unique(dt$contrast_id), contrasts)
    if (length(missing_contrasts)) errors <- c(errors, paste0(name, " has undeclared contrast IDs."))
    for (column in intersect(c("p_value", "adjusted_p_value", "q_value"), names(dt))) {
      value <- suppressWarnings(as.numeric(dt[[column]]))
      finite <- is.finite(value)
      if (any(value[finite] < 0 | value[finite] > 1)) errors <- c(errors, paste0(name, " has ", column, " outside [0,1]."))
    }
  }
  if (identical(mode, "quantitative") && !length(contrasts)) {
    errors <- c(errors, "Quantitative mode requires at least one declared contrast.")
  }

  peptides <- tables$peptide_map
  if (nrow(peptides)) {
    finite <- !is.na(peptides$start) & !is.na(peptides$end) & !is.na(peptides$protein_length)
    invalid <- finite & (peptides$start < 1L | peptides$end < peptides$start | peptides$end > peptides$protein_length)
    if (any(invalid)) errors <- c(errors, "peptide_map.tsv contains invalid one-based inclusive coordinates.")
    missing_protein <- setdiff(unique(peptides$protein_id[nzchar(peptides$protein_id)]), unique(profiles$protein_id))
    if (length(missing_protein)) errors <- c(errors, paste(length(missing_protein), "peptide-map proteins have no profile row."))
  }

  point_stats <- tables$profile_point_stats
  if (nrow(point_stats)) {
    if (anyDuplicated(point_stats, by = c("profile_id", "profile_col"))) errors <- c(errors, "Point-stat keys are not unique.")
    if (length(setdiff(unique(point_stats$profile_id), profile_ids))) errors <- c(errors, "Point stats reference unknown profiles.")
    if (length(setdiff(unique(point_stats$profile_col), profile_columns))) errors <- c(errors, "Point stats reference unknown profile columns.")
    if (any(point_stats$n_identified_peptides < 0, na.rm = TRUE)) errors <- c(errors, "Point-stat peptide counts must be nonnegative.")
    profile_row <- match(point_stats$profile_id, profiles$Viewer_ID)
    mismatch_count <- 0L
    for (column in intersect(unique(point_stats$profile_col), profile_columns)) {
      index <- which(point_stats$profile_col == column)
      expected <- suppressWarnings(as.numeric(profiles[[column]][profile_row[index]]))
      observed <- suppressWarnings(as.numeric(point_stats$profile_intensity[index]))
      comparable <- is.finite(expected) & is.finite(observed)
      tolerance <- 1e-8 + 1e-6 * abs(expected)
      mismatch <- comparable & abs(observed - expected) > tolerance
      missing_mismatch <- xor(is.finite(expected), is.finite(observed))
      mismatch_count <- mismatch_count + sum(mismatch | missing_mismatch)
    }
    if (mismatch_count > 0L) {
      errors <- c(errors, paste(mismatch_count, "point-stat profile intensities differ from profiles.tsv."))
    }
  }

  evidence <- tables$profile_peptide_evidence
  if (nrow(evidence)) {
    if (length(setdiff(unique(evidence$profile_id), profile_ids))) errors <- c(errors, "Peptide evidence references unknown profiles.")
    if (any(is.na(evidence$profile_index) | evidence$profile_index < 1L | evidence$profile_index > length(profile_columns))) {
      errors <- c(errors, "Peptide evidence profile_index values are outside the profile-column range.")
    }
    finite_q <- is.finite(evidence$q_value)
    if (any(evidence$q_value[finite_q] < 0 | evidence$q_value[finite_q] > 1)) errors <- c(errors, "Evidence q-values must be in [0,1].")
  }
  list(valid = !length(errors), errors = unique(errors), warnings = unique(warnings))
}

data_viewer_portal_capabilities <- function(tables) {
  list(
    profiles = nrow(tables$profiles) > 0,
    network = nrow(tables$network_edges) > 0,
    network_nodes = nrow(tables$network_nodes) > 0,
    differential_abundance = nrow(tables$differential_abundance) > 0,
    differential_profile = nrow(tables$profile_differential) > 0,
    peptide_map = nrow(tables$peptide_map) > 0,
    point_stats = nrow(tables$profile_point_stats) > 0,
    peptide_evidence = nrow(tables$profile_peptide_evidence) > 0,
    sample_annotations = nrow(tables$sample_annotations) > 0
  )
}

data_viewer_portal_write_evidence_shards <- function(evidence, directory, shard_count) {
  if (!nrow(evidence)) return(list(paths = list(), rows = integer()))
  if (!is.finite(shard_count) || shard_count < 1L) stop("Evidence shard count must be a positive integer.", call. = FALSE)
  shard_count <- as.integer(shard_count)
  width <- max(3L, nchar(as.character(shard_count - 1L)))
  bucket <- data_viewer_portal_bucket(evidence$profile_id, shard_count)
  present <- sort(unique(bucket))
  paths <- list()
  row_counts <- integer()
  ensure_dir_path(directory)
  if (!dir.exists(directory)) {
    stop("Could not create the peptide-evidence shard directory: ", directory, call. = FALSE)
  }
  for (index in present) {
    filename <- sprintf(paste0("profile_peptide_evidence_%0", width, "d.tsv"), index)
    path <- file.path(directory, filename)
    rows <- evidence[bucket == index]
    data_viewer_portal_write_tsv(rows, path)
    paths[[as.character(index)]] <- file.path("profile_peptide_evidence_shards", filename)
    row_counts[[as.character(index)]] <- nrow(rows)
  }
  list(paths = paths, rows = row_counts)
}

data_viewer_portal_json <- function(value, path) {
  ensure_dir_path(dirname(path))
  jsonlite::write_json(
    value,
    path,
    pretty = TRUE,
    auto_unbox = TRUE,
    null = "null",
    na = "null",
    digits = NA
  )
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

data_viewer_portal_promote_set <- function(staged_paths, target_paths, remove_targets = character()) {
  if (!length(staged_paths) || length(staged_paths) != length(target_paths)) {
    stop("Portal promotion requires matching nonempty staged and target path sets.", call. = FALSE)
  }
  if (anyDuplicated(target_paths)) stop("Portal promotion targets must be unique.", call. = FALSE)
  old_targets <- unique(c(target_paths, remove_targets))
  backups <- paste0(old_targets, ".previous-", Sys.getpid(), "-", seq_along(old_targets))
  moved_old <- rep(FALSE, length(old_targets))
  moved_new <- rep(FALSE, length(target_paths))
  complete <- FALSE
  on.exit({
    if (!complete) {
      for (index in which(moved_new)) {
        if (file.exists(target_paths[[index]])) unlink(target_paths[[index]], recursive = TRUE, force = TRUE)
      }
      for (index in rev(which(moved_old))) {
        if (file.exists(backups[[index]])) file.rename(backups[[index]], old_targets[[index]])
      }
    }
  }, add = TRUE)

  for (index in seq_along(old_targets)) {
    target <- old_targets[[index]]
    if (!file.exists(target)) next
    if (file.exists(backups[[index]])) unlink(backups[[index]], recursive = TRUE, force = TRUE)
    if (!file.rename(target, backups[[index]])) {
      stop("Could not move existing portal artifact aside: ", target, call. = FALSE)
    }
    moved_old[[index]] <- TRUE
  }
  for (index in seq_along(target_paths)) {
    if (!file.rename(staged_paths[[index]], target_paths[[index]])) {
      stop("Could not atomically promote portal artifact: ", target_paths[[index]], call. = FALSE)
    }
    moved_new[[index]] <- TRUE
  }
  complete <- TRUE
  unlink(backups[moved_old], recursive = TRUE, force = TRUE)
  vapply(target_paths, normalizePath, character(1), winslash = "/", mustWork = TRUE)
}

data_viewer_portal_zip <- function(package_dir, zip_path) {
  executable <- Sys.which("zip")
  if (!nzchar(executable)) stop("Creating a portal ZIP requires the `zip` command-line utility.", call. = FALSE)
  package_dir <- normalizePath(package_dir, winslash = "/", mustWork = TRUE)
  zip_path <- normalizePath(zip_path, winslash = "/", mustWork = FALSE)
  ensure_dir_path(dirname(zip_path))
  temporary <- paste0(zip_path, ".tmp-", Sys.getpid())
  unlink(temporary, force = TRUE)
  files <- list.files(package_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE, include.dirs = FALSE)
  if (!length(files)) stop("Cannot ZIP an empty portal package.", call. = FALSE)
  old <- setwd(package_dir)
  on.exit(setwd(old), add = TRUE)
  status <- system2(executable, c("-q", "-X", shQuote(temporary), vapply(files, shQuote, character(1))))
  if (!identical(status, 0L) || !file.exists(temporary)) stop("Portal ZIP creation failed.", call. = FALSE)
  if (file.exists(zip_path)) unlink(zip_path, force = TRUE)
  if (!file.rename(temporary, zip_path)) stop("Could not promote the portal ZIP.", call. = FALSE)
  normalizePath(zip_path, winslash = "/", mustWork = TRUE)
}

write_complexome_portal_package <- function(
    tables,
    profile_wide,
    profile_columns,
    fractions,
    cfg,
    metadata_source = list(),
    project = list(),
    output_dir,
    dataset_mode,
    portal_cfg = list(),
    create_zip = TRUE) {
  data_viewer_portal_require()
  dictionary <- data_viewer_portal_load_dictionary()
  dictionary_identity <- data_viewer_portal_dictionary_identity(dictionary)
  mode <- data_viewer_portal_mode(dataset_mode)
  dataset_id <- data_viewer_portal_scalar(portal_cfg$dataset_id, data_viewer_portal_scalar(project$id, cfg$project$id %||% ""))
  if (!grepl("^[a-z0-9][a-z0-9._-]*$", dataset_id)) {
    stop("Portal dataset_id must be a lowercase portable slug.", call. = FALSE)
  }
  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)
  ensure_dir_path(dirname(output_dir))
  # Keep the atomic staging basename short. The final portal layout can already
  # approach the legacy Windows MAX_PATH ceiling once the evidence directory
  # and shard filename are appended.
  staging_dir <- tempfile(".portal-staging-", tmpdir = dirname(output_dir))
  dir.create(staging_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(staging_dir)) stop("Could not create the portal staging directory.", call. = FALSE)
  temporary_companions <- character()
  promoted <- FALSE
  on.exit({
    if (!promoted) unlink(c(staging_dir, temporary_companions), recursive = TRUE, force = TRUE)
  }, add = TRUE)

  profiles <- data_viewer_portal_prepare_profiles(profile_wide, profile_columns)
  sample_data <- data_viewer_portal_prepare_samples(fractions, profile_columns)
  network <- data_viewer_portal_prepare_network(tables$interaction_edges %||% data.table::data.table())
  differential <- data_viewer_portal_prepare_differential(
    tables$differential_results %||% data.table::data.table(),
    adjusted_p_cutoff = as.numeric(portal_cfg$significance$adjusted_p_value %||% 0.05),
    absolute_log2fc_cutoff = as.numeric(portal_cfg$significance$absolute_log2_fold_change %||% 0)
  )
  profile_id_set <- unique(data_viewer_portal_character(profiles$Viewer_ID))
  omissions <- list()
  differential_warnings <- character()
  for (name in names(differential)) {
    unresolved <- !differential[[name]]$profile_id %in% profile_id_set
    if (!any(unresolved)) next
    omissions[[paste0(name, "_unresolved_profile_rows")]] <- sum(unresolved)
    omissions[[paste0(name, "_unresolved_profile_ids")]] <- data.table::uniqueN(differential[[name]]$profile_id[unresolved])
    differential_warnings <- c(
      differential_warnings,
      paste(
        sum(unresolved), name, "rows for",
        data.table::uniqueN(differential[[name]]$profile_id[unresolved]),
        "profiles absent from profiles.tsv were omitted from the transfer package."
      )
    )
    differential[[name]] <- differential[[name]][!unresolved]
  }
  prepared <- list(
    profiles = profiles,
    network_edges = network$edges,
    network_nodes = network$nodes,
    differential_abundance = differential$abundance,
    profile_differential = differential$profile,
    peptide_map = data_viewer_portal_prepare_peptides(
      tables$peptides %||% data.table::data.table(),
      cfg = cfg
    ),
    profile_point_stats = data_viewer_portal_prepare_point_stats(
      tables$profile_point_stats %||% data.table::data.table(),
      profiles,
      profile_columns
    ),
    profile_peptide_evidence = data_viewer_portal_prepare_evidence(
      tables$fraction_peptide_evidence %||% data.table::data.table(),
      profile_columns
    ),
    sample_annotations = sample_data$samples
  )
  for (artifact in intersect(names(prepared), names(dictionary$artifacts))) {
    # These large evidence tables were constructed specifically for this package.
    prepared[[artifact]] <- data_viewer_portal_conform_table(
      prepared[[artifact]], artifact, dictionary,
      copy_table = !artifact %in% c("profile_point_stats", "profile_peptide_evidence")
    )
  }
  metadata <- data_viewer_portal_metadata(
    cfg, metadata_source, project, dataset_id, mode, profile_columns,
    sample_data$fractions, sample_data$samples, differential, portal_cfg
  )
  table_validation <- data_viewer_portal_validate_tables(
    prepared,
    metadata,
    mode,
    profile_columns,
    dictionary = dictionary
  )
  table_validation$warnings <- unique(c(network$warnings, differential_warnings, table_validation$warnings))
  if (!table_validation$valid) {
    stop("Portal table validation failed:\n- ", paste(table_validation$errors, collapse = "\n- "), call. = FALSE)
  }

  files <- list(
    metadata = data_viewer_portal_artifact_path(dictionary, "metadata"),
    profiles = data_viewer_portal_artifact_path(dictionary, "profiles")
  )
  rows <- list(profiles = nrow(prepared$profiles))
  data_viewer_portal_json(metadata, file.path(staging_dir, files$metadata))
  data_viewer_portal_write_tsv(prepared$profiles, file.path(staging_dir, files$profiles))
  optional_names <- setdiff(
    names(dictionary$artifacts)[vapply(
      dictionary$artifacts,
      function(spec) identical(as.character(spec$format), "tsv"),
      logical(1)
    )],
    "profiles"
  )
  optional <- stats::setNames(
    vapply(optional_names, function(artifact) {
      data_viewer_portal_artifact_path(dictionary, artifact)
    }, character(1)),
    optional_names
  )
  for (name in names(optional)) {
    dt <- prepared[[name]]
    if (!nrow(dt)) next
    files[[name]] <- optional[[name]]
    rows[[name]] <- nrow(dt)
    data_viewer_portal_write_tsv(dt, file.path(staging_dir, optional[[name]]))
  }
  shard_count <- as.integer(portal_cfg$evidence$shard_count %||% 64L)
  evidence_shards <- data_viewer_portal_write_evidence_shards(
    prepared$profile_peptide_evidence,
    file.path(staging_dir, "profile_peptide_evidence_shards"),
    shard_count
  )
  if (length(evidence_shards$paths)) {
    files$profile_peptide_evidence_shards <- evidence_shards$paths
    files$profile_peptide_evidence_shard_count <- shard_count
    rows$profile_peptide_evidence <- nrow(prepared$profile_peptide_evidence)
  }

  capabilities <- data_viewer_portal_capabilities(prepared)
  physical_paths <- data_viewer_portal_collect_paths(files)
  checksums <- stats::setNames(
    lapply(file.path(staging_dir, physical_paths), data_viewer_portal_sha256),
    physical_paths
  )
  manifest <- list(
    viewer = data_viewer_portal_viewer,
    contract_version = data_viewer_portal_contract_version,
    data_dictionary = dictionary_identity,
    dataset_id = dataset_id,
    dataset_mode = mode,
    presentation = list(
      default_view = mode,
      application = "shared_web_viewer",
      compatibility_entrypoint = if (identical(mode, "quantitative")) "quant_viewer" else "minimal_viewer",
      profile_x_axis = data_viewer_profile_x_axis(cfg)
    ),
    created_at = data_viewer_portal_timestamp(),
    files = files,
    capabilities = capabilities,
    id_column = "Viewer_ID",
    profile_columns = unname(as.list(profile_columns)),
    rows = rows,
    checksums = checksums,
    evidence_sharding = if (length(evidence_shards$paths)) list(
      algorithm = "javascript-utf16-code-unit-sum-v1",
      key = "profile_id",
      shard_count = shard_count
    ) else NULL,
    source_bundle_contract = data_viewer_contract_version %||% "complexome-viewer-v1"
  )
  if (identical(cfg$data_viewer$entity_level, "protein")) {
    if (any(prepared$profiles$feature_type == "proteoform")) {
      stop("Protein-only portal packages cannot contain proteoform profiles.")
    }

    manifest$presentation$entity_level <- "protein"
  }

  if (length(omissions)) manifest$omissions <- omissions
  manifest_path <- file.path(staging_dir, "viewer_manifest.json")
  data_viewer_portal_json(manifest, manifest_path)

  rm(prepared, profiles, dt)
  validation <- validate_complexome_portal_package(staging_dir, deep = TRUE)
  validation$warnings <- unique(c(table_validation$warnings, validation$warnings))
  if (!validation$valid) {
    stop("Written portal-package validation failed:\n- ", paste(validation$errors, collapse = "\n- "), call. = FALSE)
  }
  report_path <- paste0(output_dir, "_validation_report.json")
  admin_path <- paste0(output_dir, "_admin_parameters.json")
  final_zip_path <- paste0(output_dir, ".zip")
  staged_report <- tempfile(".portal-report-staging-", tmpdir = dirname(report_path), fileext = ".json")
  staged_admin <- tempfile(".portal-admin-staging-", tmpdir = dirname(admin_path), fileext = ".json")
  temporary_companions <- c(staged_report, staged_admin)
  staged_zip <- NULL
  if (isTRUE(create_zip)) {
    # A dot-prefixed ZIP can retain its Windows Hidden attribute after promotion.
    staged_zip <- tempfile(
      "portal-zip-staging-",
      tmpdir = dirname(final_zip_path),
      fileext = ".zip"
    )

    temporary_companions <- c(temporary_companions, staged_zip)
    data_viewer_portal_zip(staging_dir, staged_zip)
  }

  validation$package_dir <- output_dir
  validation$validated_at <- data_viewer_portal_timestamp()
  if (!is.null(staged_zip)) {
    validation$zip <- list(
      path = final_zip_path,
      size_bytes = unname(file.info(staged_zip)$size),
      sha256 = data_viewer_portal_sha256(staged_zip)
    )
  }
  data_viewer_portal_json(validation, staged_report)
  data_viewer_portal_json(list(
    MAINTITLE = metadata$MAINTITLE,
    SHORT = metadata$SHORT,
    COMMENTS = metadata$COMMENTS,
    LEGEND = metadata$LEGEND,
    VIEWER_FOLDER = dataset_id,
    DATASET_MODE = mode,
    CONTRACT_VERSION = data_viewer_portal_contract_version
  ), staged_admin)

  staged_paths <- c(staging_dir, staged_report, staged_admin, staged_zip %||% character())
  target_paths <- c(output_dir, report_path, admin_path, if (!is.null(staged_zip)) final_zip_path else character())
  data_viewer_portal_promote_set(
    staged_paths,
    target_paths,
    remove_targets = if (is.null(staged_zip)) final_zip_path else character()
  )
  promoted <- TRUE
  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  report_path <- normalizePath(report_path, winslash = "/", mustWork = TRUE)
  admin_path <- normalizePath(admin_path, winslash = "/", mustWork = TRUE)
  zip_path <- if (!is.null(staged_zip)) normalizePath(final_zip_path, winslash = "/", mustWork = TRUE) else NULL
  list(
    output_dir = output_dir,
    manifest = file.path(output_dir, "viewer_manifest.json"),
    zip = zip_path,
    validation_report = report_path,
    admin_parameters = admin_path,
    dataset_mode = mode,
    capabilities = capabilities,
    rows = rows
  )
}

data_viewer_portal_has_cr <- function(path, chunk_size = 1048576L) {
  connection <- file(path, open = "rb")
  on.exit(close(connection), add = TRUE)
  repeat {
    bytes <- readBin(connection, what = "raw", n = chunk_size)
    if (!length(bytes)) return(FALSE)
    if (any(bytes == as.raw(13L))) return(TRUE)
  }
}

data_viewer_portal_read_tsv <- function(
    path,
    select = NULL,
    warnings_are_errors = FALSE,
    character_columns = character()) {
  read <- function() {
    character_columns <- as.character(character_columns)
    column_classes <- NULL
    if (length(character_columns)) {
      header <- names(data.table::fread(
        path,
        sep = "\t",
        header = TRUE,
        nrows = 0L,
        quote = "",
        encoding = "UTF-8",
        showProgress = FALSE
      ))
      character_columns <- intersect(character_columns, header)
      if (length(character_columns)) column_classes <- list(character = character_columns)
    }
    data.table::fread(
      path,
      sep = "\t",
      header = TRUE,
      na.strings = "",
      quote = "",
      select = select,
      colClasses = column_classes,
      encoding = "UTF-8",
      showProgress = FALSE
    )
  }
  if (!isTRUE(warnings_are_errors)) return(read())
  withCallingHandlers(
    read(),
    warning = function(warning) {
      stop("TSV parser warning: ", conditionMessage(warning), call. = FALSE)
    }
  )
}

validate_complexome_portal_package <- function(package_dir, deep = TRUE) {
  data_viewer_portal_require()
  dictionary <- data_viewer_portal_load_dictionary()
  dictionary_identity <- data_viewer_portal_dictionary_identity(dictionary)
  package_dir <- normalizePath(package_dir, winslash = "/", mustWork = FALSE)
  errors <- character()
  warnings <- character()
  manifest_path <- file.path(package_dir, "viewer_manifest.json")
  if (!file.exists(manifest_path)) {
    return(list(
      contract_version = data_viewer_portal_contract_version,
      dataset_id = "",
      valid = FALSE,
      errors = "viewer_manifest.json is missing.",
      warnings = character(),
      summary = list()
    ))
  }
  manifest <- tryCatch(
    jsonlite::read_json(manifest_path, simplifyVector = FALSE),
    error = function(error) error
  )
  if (inherits(manifest, "error")) {
    return(list(
      contract_version = data_viewer_portal_contract_version,
      dataset_id = "",
      valid = FALSE,
      errors = paste("viewer_manifest.json is invalid JSON:", conditionMessage(manifest)),
      warnings = character(),
      summary = list()
    ))
  }
  if (!identical(data_viewer_portal_scalar(manifest$viewer), data_viewer_portal_viewer)) errors <- c(errors, "Manifest viewer identifier is invalid.")
  if (!identical(data_viewer_portal_scalar(manifest$contract_version), data_viewer_portal_contract_version)) errors <- c(errors, "Manifest contract version is unsupported.")
  required_top_level <- c(
    "viewer", "contract_version", "data_dictionary", "dataset_id", "dataset_mode", "presentation",
    "created_at", "files", "capabilities", "id_column", "profile_columns", "rows", "checksums"
  )
  missing_top_level <- setdiff(required_top_level, names(manifest))
  if (length(missing_top_level)) {
    errors <- c(errors, paste("Manifest is missing required fields:", paste(missing_top_level, collapse = ", ")))
  }
  declared_dictionary <- manifest$data_dictionary
  if (!is.list(declared_dictionary) ||
      !identical(data_viewer_portal_scalar(declared_dictionary$id), dictionary_identity$id) ||
      !identical(data_viewer_portal_scalar(declared_dictionary$version), dictionary_identity$version) ||
      !identical(data_viewer_portal_scalar(declared_dictionary$sha256), dictionary_identity$sha256)) {
    errors <- c(errors, "Manifest data_dictionary identity does not match the installed contract dictionary.")
  }
  mode <- data_viewer_portal_scalar(manifest$dataset_mode)
  if (!mode %in% c("network", "quantitative")) {
    errors <- c(errors, "Manifest dataset_mode must be exactly network or quantitative.")
    mode <- ""
  }
  dataset_id <- data_viewer_portal_scalar(manifest$dataset_id)
  if (!grepl("^[a-z0-9][a-z0-9._-]*$", dataset_id)) errors <- c(errors, "Manifest dataset_id is not a portable lowercase slug.")
  created_at <- data_viewer_portal_scalar(manifest$created_at)
  if (!grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}[+-][0-9]{2}:[0-9]{2}$", created_at)) {
    errors <- c(errors, "Manifest created_at must be an ISO 8601 timestamp with a numeric timezone.")
  }
  if (!identical(data_viewer_portal_scalar(manifest$id_column), "Viewer_ID")) {
    errors <- c(errors, "Manifest id_column must be Viewer_ID.")
  }
  profile_columns <- data_viewer_portal_character(unlist(manifest$profile_columns %||% list(), use.names = FALSE))
  if (!length(profile_columns) || any(!grepl("^[^|]+\\|[1-9][0-9]*$", profile_columns, perl = TRUE)) || anyDuplicated(profile_columns)) {
    errors <- c(errors, "Manifest profile_columns must be nonempty, unique, and follow <profile_prefix>|<positive_fraction>.")
  }
  presentation <- manifest$presentation
  expected_entrypoint <- if (identical(mode, "quantitative")) "quant_viewer" else "minimal_viewer"
  if (!is.list(presentation)) {
    errors <- c(errors, "Manifest presentation is missing or invalid.")
  } else {
    if (!identical(data_viewer_portal_scalar(presentation$default_view), mode)) {
      errors <- c(errors, "Manifest presentation.default_view must equal dataset_mode.")
    }
    if (!identical(data_viewer_portal_scalar(presentation$application), "shared_web_viewer")) {
      errors <- c(errors, "Manifest presentation.application must be shared_web_viewer.")
    }
    if (!identical(data_viewer_portal_scalar(presentation$compatibility_entrypoint), expected_entrypoint)) {
      errors <- c(errors, "Manifest presentation.compatibility_entrypoint is inconsistent with dataset_mode.")
    }
    errors <- c(errors, data_viewer_profile_x_axis_errors(presentation$profile_x_axis, required = FALSE))
    if (!is.null(presentation$entity_level) && !identical(presentation$entity_level, "protein")) {
      errors <- c(errors, "Manifest presentation.entity_level must be protein when supplied.")
    }
  }
  files <- manifest$files %||% list()
  if (!is.list(files)) {
    errors <- c(errors, "Manifest files must be an object.")
    files <- list()
  }
  allowed_file_keys <- unique(c(
    vapply(dictionary$artifacts, function(spec) as.character(spec$manifest_file_key), character(1)),
    "profile_peptide_evidence_shard_count"
  ))
  unknown_file_keys <- setdiff(names(files), allowed_file_keys)
  if (length(unknown_file_keys)) errors <- c(errors, paste("Manifest contains unknown file keys:", paste(unknown_file_keys, collapse = ", ")))
  fixed_specs <- dictionary$artifacts[vapply(
    dictionary$artifacts,
    function(spec) nzchar(as.character(spec[["path"]] %||% "")),
    logical(1)
  )]
  fixed_file_paths <- stats::setNames(
    vapply(fixed_specs, function(spec) as.character(spec[["path"]]), character(1)),
    vapply(fixed_specs, function(spec) as.character(spec$manifest_file_key), character(1))
  )
  for (key in intersect(names(fixed_file_paths), names(files))) {
    if (!identical(data_viewer_portal_scalar(files[[key]]), unname(fixed_file_paths[[key]]))) {
      errors <- c(errors, paste0("Manifest file `", key, "` must use reserved path `", fixed_file_paths[[key]], "`."))
    }
  }
  physical_paths <- data_viewer_portal_collect_paths(files)
  path_is_safe <- vapply(physical_paths, data_viewer_portal_safe_path, logical(1))
  unsafe <- physical_paths[!path_is_safe]
  if (length(unsafe)) errors <- c(errors, paste("Manifest contains unsafe runtime paths:", paste(unsafe, collapse = ", ")))
  safe_paths <- physical_paths[path_is_safe]
  missing <- safe_paths[!file.exists(file.path(package_dir, safe_paths))]
  if (length(missing)) errors <- c(errors, paste("Manifest-declared files are missing:", paste(head(missing, 10L), collapse = ", ")))
  existing_safe_paths <- setdiff(safe_paths, missing)
  package_root <- normalizePath(package_dir, winslash = "/", mustWork = TRUE)
  within_package <- vapply(existing_safe_paths, function(relative) {
    resolved <- normalizePath(file.path(package_dir, relative), winslash = "/", mustWork = TRUE)
    startsWith(resolved, paste0(package_root, "/"))
  }, logical(1))
  escaped_paths <- existing_safe_paths[!within_package]
  if (length(escaped_paths)) errors <- c(errors, paste("Manifest paths escape the package through symlinks:", paste(escaped_paths, collapse = ", ")))
  readable_paths <- setdiff(existing_safe_paths, escaped_paths)

  required_artifacts <- names(dictionary$artifacts)[vapply(
    names(dictionary$artifacts),
    function(artifact) data_viewer_portal_artifact_required(dictionary, artifact, mode),
    logical(1)
  )]
  required <- vapply(
    dictionary$artifacts[required_artifacts],
    function(spec) as.character(spec$manifest_file_key),
    character(1)
  )
  missing_keys <- setdiff(required, names(files))
  if (length(missing_keys)) errors <- c(errors, paste("Manifest is missing mode-required file keys:", paste(missing_keys, collapse = ", ")))
  capabilities <- manifest$capabilities %||% list()
  if (!is.list(capabilities)) {
    errors <- c(errors, "Manifest capabilities must be an object.")
    capabilities <- list()
  }
  expected_capability_names <- unique(Filter(nzchar, vapply(
    dictionary$artifacts,
    function(spec) as.character(spec$presence$capability %||% ""),
    character(1)
  )))
  if (!setequal(names(capabilities), expected_capability_names) ||
      any(!vapply(capabilities, function(value) is.logical(value) && length(value) == 1L && !is.na(value), logical(1)))) {
    errors <- c(errors, "Manifest capabilities must contain exactly the contract boolean declarations.")
  }
  capability_specs <- dictionary$artifacts[vapply(
    dictionary$artifacts,
    function(spec) nzchar(as.character(spec$presence$capability %||% "")) &&
      !identical(as.character(spec$presence$capability), "profiles"),
    logical(1)
  )]
  capability_files <- stats::setNames(
    vapply(capability_specs, function(spec) as.character(spec$manifest_file_key), character(1)),
    vapply(capability_specs, function(spec) as.character(spec$presence$capability), character(1))
  )
  for (capability in names(capability_files)) {
    declared <- isTRUE(capabilities[[capability]])
    present <- capability_files[[capability]] %in% names(files)
    if (!identical(declared, present)) errors <- c(errors, paste0("Capability/file mismatch for `", capability, "`."))
  }
  if (!isTRUE(capabilities$profiles)) errors <- c(errors, "profiles capability must be true.")

  declared_rows <- manifest$rows %||% list()
  if (!is.list(declared_rows)) {
    errors <- c(errors, "Manifest rows must be an object.")
    declared_rows <- list()
  }
  row_values <- suppressWarnings(as.numeric(unlist(declared_rows, use.names = FALSE)))
  if (!length(row_values) || !"profiles" %in% names(declared_rows) || any(!is.finite(row_values) | row_values < 0 | row_values != floor(row_values))) {
    errors <- c(errors, "Manifest rows must include profiles and contain non-negative integer counts.")
  }
  expected_row_keys <- Filter(nzchar, vapply(dictionary$artifacts, function(spec) {
    file_key <- as.character(spec$manifest_file_key)
    row_key <- as.character(spec$manifest_row_key %||% "")
    if (file_key %in% names(files)) row_key else ""
  }, character(1)))
  if (!setequal(names(declared_rows), expected_row_keys)) {
    errors <- c(errors, "Manifest row-count keys must exactly match the declared logical data artifacts.")
  }

  checksums <- manifest$checksums %||% list()
  if (!is.list(checksums)) {
    errors <- c(errors, "Manifest checksums must be an object.")
    checksums <- list()
  }
  checksum_paths <- names(checksums)
  if (!setequal(checksum_paths, physical_paths)) errors <- c(errors, "Checksum keys must exactly match physical data files.")
  for (relative in intersect(checksum_paths, readable_paths)) {
    expected <- data_viewer_portal_scalar(checksums[[relative]])
    if (!grepl("^sha256:[0-9a-f]{64}$", expected)) {
      errors <- c(errors, paste("Invalid SHA-256 declaration for", relative))
      next
    }
    path <- file.path(package_dir, relative)
    if (file.exists(path) && !identical(expected, data_viewer_portal_sha256(path))) {
      errors <- c(errors, paste("Checksum mismatch for", relative))
    }
  }

  tsv_paths <- readable_paths[grepl("\\.tsv$", readable_paths)]
  for (relative in tsv_paths) {
    path <- file.path(package_dir, relative)
    if (data_viewer_portal_has_cr(path)) errors <- c(errors, paste(relative, "contains CR bytes; LF-only serialization is required."))
    parsed <- tryCatch(data_viewer_portal_read_tsv(path, warnings_are_errors = TRUE), error = function(error) error)
    if (inherits(parsed, "error")) errors <- c(errors, paste(relative, "is not a rectangular TSV:", conditionMessage(parsed)))
  }

  metadata <- NULL
  metadata_relative <- files$metadata
  if (is.character(metadata_relative) && length(metadata_relative) == 1L && file.exists(file.path(package_dir, metadata_relative))) {
    metadata <- tryCatch(jsonlite::read_json(file.path(package_dir, metadata_relative), simplifyVector = FALSE), error = function(error) error)
    if (inherits(metadata, "error") || !is.list(metadata)) {
      errors <- c(errors, "metadata.json is invalid.")
      metadata <- NULL
    }
  }
  if (!is.null(metadata)) {
    metadata_validation <- data_viewer_portal_validate_metadata_schema(metadata, dictionary, mode)
    errors <- c(errors, metadata_validation$errors)
    warnings <- c(warnings, metadata_validation$warnings)
    if (!identical(data_viewer_portal_scalar(metadata$ID_COLUMN), "Viewer_ID")) errors <- c(errors, "metadata.json ID_COLUMN must be Viewer_ID.")
    if (!identical(data_viewer_portal_scalar(metadata$FEATURE_TYPE_COLUMN), "feature_type")) errors <- c(errors, "metadata.json FEATURE_TYPE_COLUMN must be feature_type.")
    if (!identical(data_viewer_portal_scalar(metadata$PROFILE_COLUMN_PATTERN), "^[^|]+\\|[1-9][0-9]*$")) errors <- c(errors, "metadata.json PROFILE_COLUMN_PATTERN is invalid.")
    if (!identical(data_viewer_portal_scalar(metadata$dataset_mode), mode)) errors <- c(errors, "metadata.json dataset_mode must match the manifest.")
    mw <- suppressWarnings(as.numeric(unlist(metadata$MW %||% list(), use.names = FALSE)))
    if (length(mw) != length(profile_columns) || any(!is.finite(mw))) errors <- c(errors, "metadata.json MW does not match profile columns.")
    samples <- metadata$samples %||% list()
    if (!is.list(samples)) {
      errors <- c(errors, "metadata.json samples must be an array.")
      samples <- list()
    }
    prefixes <- vapply(samples, function(item) data_viewer_portal_scalar(item$profile_prefix), character(1))
    if (length(prefixes) && (any(!nzchar(prefixes)) || anyDuplicated(prefixes))) errors <- c(errors, "metadata sample profile_prefix values must be nonempty and unique.")
    if (length(prefixes) && any(!vapply(prefixes, function(prefix) any(startsWith(profile_columns, paste0(prefix, "|"))), logical(1)))) {
      errors <- c(errors, "metadata sample prefixes do not resolve to profile columns.")
    }
  }

  read_declared_table <- function(artifact, require_nonempty = NULL) {
    spec <- data_viewer_portal_artifact_spec(dictionary, artifact)
    key <- as.character(spec$manifest_file_key)
    relative <- files[[key]]
    if (is.null(relative)) return(NULL)
    if (!is.character(relative) || length(relative) != 1L || !file.exists(file.path(package_dir, relative))) return(NULL)
    if (!relative %in% readable_paths) return(NULL)
    value <- tryCatch(
      data_viewer_portal_read_tsv(
        file.path(package_dir, relative),
        warnings_are_errors = TRUE,
        character_columns = data_viewer_portal_columns_by_type(dictionary, artifact, "boolean")
      ),
      error = function(error) error
    )
    if (inherits(value, "error")) {
      errors <<- c(errors, paste0(relative, " could not be read: ", conditionMessage(value)))
      return(NULL)
    }
    if (is.null(require_nonempty)) {
      require_nonempty <- data_viewer_portal_artifact_required(dictionary, artifact, mode) || nrow(value) > 0L
    }
    schema_validation <- data_viewer_portal_validate_table_schema(
      value,
      artifact,
      dictionary,
      mode,
      profile_columns,
      require_nonempty = require_nonempty
    )
    errors <<- c(errors, schema_validation$errors)
    warnings <<- c(warnings, schema_validation$warnings)
    row_key <- as.character(spec$manifest_row_key %||% "")
    expected_rows <- suppressWarnings(as.numeric(declared_rows[[row_key]] %||% NA_real_))
    if (length(expected_rows) != 1L || !is.finite(expected_rows) || nrow(value) != expected_rows) {
      errors <<- c(errors, paste(relative, "row count does not match the manifest."))
    }
    value
  }

  profiles <- read_declared_table("profiles")
  profile_ids <- character()
  if (!is.null(profiles)) {
    profile_ids <- unique(data_viewer_portal_character(profiles$Viewer_ID))
    if (any(!nzchar(profile_ids)) || anyDuplicated(profiles$Viewer_ID)) errors <- c(errors, "profiles.tsv Viewer_ID values must be nonempty and unique.")
    feature_types <- tolower(data_viewer_portal_character(profiles$feature_type))
    invalid_types <- setdiff(unique(feature_types), c("protein", "proteoform", "peptide"))
    if (length(invalid_types)) errors <- c(errors, paste("profiles.tsv has unsupported feature types:", paste(invalid_types, collapse = ", ")))
    protein_rows <- feature_types == "protein"
    if (any(protein_rows)) {
      protein_names <- data_viewer_portal_character(profiles[["Protein name"]][protein_rows])
      missing_protein_names <- sum(!nzchar(protein_names))
      if (missing_protein_names == length(protein_names)) {
        warnings <- c(warnings, "profiles.tsv contains protein rows but no populated long protein names/descriptions.")
      } else if (missing_protein_names > 0L) {
        warnings <- c(
          warnings,
          paste(missing_protein_names, "protein rows have no populated long protein name/description.")
        )
      }
    }
    if (!identical(profile_columns, names(profiles)[names(profiles) %in% profile_columns])) errors <- c(errors, "Manifest profile-column order does not match profiles.tsv.")
    for (column in profile_columns) {
      raw <- profiles[[column]]
      numeric_value <- suppressWarnings(as.numeric(raw))
      if (any(!is.na(raw) & is.na(numeric_value))) errors <- c(errors, paste("profiles.tsv has nonnumeric values in", column))
      if (any(numeric_value < 0, na.rm = TRUE)) errors <- c(errors, paste("profiles.tsv has negative abundance values in", column))
    }
  }

  nodes <- read_declared_table("network_nodes")
  network <- read_declared_table("network_edges")
  if (!is.null(network)) {
    if (any(!nzchar(data_viewer_portal_character(network$edge_id))) || anyDuplicated(network$edge_id)) errors <- c(errors, "network_edges.tsv edge_id values must be nonempty and unique.")
    if (any(!nzchar(data_viewer_portal_character(network$source))) || any(!nzchar(data_viewer_portal_character(network$target)))) errors <- c(errors, "network_edges.tsv endpoints must be nonempty.")
    if (any(network$source == network$target)) errors <- c(errors, "network_edges.tsv contains self-edges.")
    score <- suppressWarnings(as.numeric(network$score))
    if (any(!is.finite(score) | score < 0 | score > 1)) errors <- c(errors, "network_edges.tsv scores are outside [0,1].")
    if ("qvalue" %in% names(network)) {
      qvalue <- suppressWarnings(as.numeric(network$qvalue))
      finite_q <- is.finite(qvalue)
      if (any(qvalue[finite_q] < 0 | qvalue[finite_q] > 1)) errors <- c(errors, "network_edges.tsv q-values are outside [0,1].")
    }
    if (!is.null(nodes) && length(setdiff(unique(c(network$source, network$target)), nodes$node_id))) errors <- c(errors, "Network nodes do not cover every edge endpoint.")
  }
  if (!is.null(nodes)) {
    if (any(!nzchar(data_viewer_portal_character(nodes$node_id))) || anyDuplicated(nodes$node_id)) errors <- c(errors, "network_nodes.tsv node_id values must be nonempty and unique.")
    for (column in c("degree", "n_called_features", "n_protein_features", "n_proteoform_features")) {
      value <- suppressWarnings(as.numeric(nodes[[column]]))
      if (any(!is.finite(value) | value < 0 | value != floor(value))) errors <- c(errors, paste("network_nodes.tsv has invalid", column, "values."))
    }
    direct <- nodes$node_id %in% profile_ids
    profile_proteins <- if (!is.null(profiles) && "protein_id" %in% names(profiles)) {
      unique(data_viewer_portal_character(profiles$protein_id))
    } else {
      character()
    }
    fallback <- nzchar(data_viewer_portal_character(nodes$protein_id)) & nodes$protein_id %in% profile_proteins
    unresolved_nodes <- !direct & !fallback
    if (any(unresolved_nodes)) {
      errors <- c(errors, paste(sum(unresolved_nodes), "network nodes have neither a direct Viewer_ID nor a protein_id fallback in profiles.tsv."))
    }
    if (any(!direct & fallback)) {
      warnings <- c(warnings, paste(sum(!direct & fallback), "network feature node IDs require network_nodes.protein_id fallback to select a profile."))
    }
  }

  quantitative <- if (!is.null(metadata) && is.list(metadata$quantitative_analysis)) metadata$quantitative_analysis else list()
  contrast_items <- quantitative$contrasts %||% list()
  if (!is.list(contrast_items)) contrast_items <- list()
  contrasts <- vapply(contrast_items, function(item) data_viewer_portal_scalar(item$contrast_id), character(1))
  if (identical(mode, "quantitative") && (!length(contrasts) || any(!nzchar(contrasts)))) errors <- c(errors, "Quantitative mode requires nonempty metadata contrast declarations.")
  differential_tables <- list()
  for (key in c("differential_abundance", "profile_differential")) {
    differential <- read_declared_table(key)
    if (is.null(differential)) next
    differential_tables[[key]] <- differential
    if (any(!nzchar(data_viewer_portal_character(differential$result_id))) || anyDuplicated(differential$result_id)) errors <- c(errors, paste(key, "result IDs must be nonempty and unique."))
    if (any(!nzchar(data_viewer_portal_character(differential$analysis_unit_id))) || anyDuplicated(differential, by = c("analysis_unit_id", "contrast_id"))) errors <- c(errors, paste(key, "analysis-unit/contrast keys must be nonempty and unique."))
    if (length(profile_ids) && length(setdiff(unique(differential$profile_id), profile_ids))) errors <- c(errors, paste(key, "references unknown profiles."))
    if (length(setdiff(unique(differential$contrast_id), contrasts))) errors <- c(errors, paste(key, "references undeclared contrasts."))
    for (column in intersect(c("p_value", "adjusted_p_value", "q_value"), names(differential))) {
      value <- suppressWarnings(as.numeric(differential[[column]]))
      finite <- is.finite(value)
      if (any(value[finite] < 0 | value[finite] > 1)) errors <- c(errors, paste(key, "has", column, "outside [0,1]."))
    }
    if (identical(key, "differential_abundance") &&
        all(c("significant", "direction", "log2_fold_change", "adjusted_p_value") %in% names(differential))) {
      thresholds <- quantitative$significance_defaults %||% list()
      adjusted_cutoff <- suppressWarnings(as.numeric(thresholds$adjusted_p_value %||% NA_real_))
      effect_cutoff <- suppressWarnings(as.numeric(thresholds$absolute_log2_fold_change %||% NA_real_))
      thresholds_valid <- length(adjusted_cutoff) == 1L && is.finite(adjusted_cutoff) &&
        length(effect_cutoff) == 1L && is.finite(effect_cutoff)
      if (thresholds_valid) {
        adjusted <- suppressWarnings(as.numeric(differential$adjusted_p_value))
        effect <- suppressWarnings(as.numeric(differential$log2_fold_change))
        expected_significant <- is.finite(adjusted) & is.finite(effect) &
          adjusted <= adjusted_cutoff & abs(effect) >= effect_cutoff
        declared_significant <- tolower(data_viewer_portal_character(differential$significant)) == "true"
        if (any(declared_significant != expected_significant)) {
          errors <- c(errors, "differential_abundance significant values do not match metadata thresholds.")
        }
        expected_direction <- ifelse(
          !is.finite(adjusted),
          "not_tested",
          ifelse(!expected_significant, "not_significant", ifelse(effect > 0, "up", ifelse(effect < 0, "down", "not_significant")))
        )
        if (any(data_viewer_portal_character(differential$direction) != expected_direction)) {
          errors <- c(errors, "differential_abundance direction values do not match effect signs and significance.")
        }
      }
    }
  }

  points <- read_declared_table("profile_point_stats")
  if (!is.null(points)) {
    if (anyDuplicated(points, by = c("profile_id", "profile_col"))) errors <- c(errors, "Point-stat keys are not unique.")
    if (length(profile_ids) && length(setdiff(unique(points$profile_id), profile_ids))) errors <- c(errors, "Point stats reference unknown profiles.")
    if (length(setdiff(unique(points$profile_col), profile_columns))) errors <- c(errors, "Point stats reference unknown profile columns.")
    peptide_counts <- suppressWarnings(as.numeric(points$n_identified_peptides))
    if (any(!is.finite(peptide_counts) | peptide_counts < 0 | peptide_counts != floor(peptide_counts))) errors <- c(errors, "Point-stat peptide counts must be non-negative integers.")
    if (!is.null(profiles) && nrow(points) && all(c("profile_id", "profile_col", "profile_intensity") %in% names(points))) {
      profile_row <- match(points$profile_id, profiles$Viewer_ID)
      expected <- rep(NA_real_, nrow(points))
      for (column in intersect(unique(points$profile_col), profile_columns)) {
        index <- which(points$profile_col == column & !is.na(profile_row))
        expected[index] <- suppressWarnings(as.numeric(profiles[[column]][profile_row[index]]))
      }
      observed <- suppressWarnings(as.numeric(points$profile_intensity))
      comparable <- is.finite(expected) & is.finite(observed)
      tolerance <- 1e-8 + 1e-6 * abs(expected)
      mismatch <- comparable & abs(observed - expected) > tolerance
      missing_mismatch <- xor(is.finite(expected), is.finite(observed))
      if (any(mismatch | missing_mismatch)) {
        errors <- c(errors, paste(sum(mismatch | missing_mismatch), "point-stat profile intensities differ from profiles.tsv."))
      }
    }
  }
  peptides <- read_declared_table("peptide_map")
  if (!is.null(peptides)) {
    start <- suppressWarnings(as.numeric(peptides$start))
    end <- suppressWarnings(as.numeric(peptides$end))
    protein_length <- suppressWarnings(as.numeric(peptides$protein_length))
    finite <- is.finite(start) & is.finite(end) & is.finite(protein_length)
    if (any(finite & (start < 1 | end < start | end > protein_length))) errors <- c(errors, "Peptide coordinates are invalid.")
  }
  sample_annotations <- read_declared_table("sample_annotations")
  if (!is.null(sample_annotations)) {
    sample_prefixes <- data_viewer_portal_character(sample_annotations$profile_prefix)
    if (any(!nzchar(sample_prefixes)) || anyDuplicated(sample_prefixes)) errors <- c(errors, "sample_annotations.tsv profile_prefix values must be nonempty and unique.")
    if (any(!vapply(sample_prefixes, function(prefix) any(startsWith(profile_columns, paste0(prefix, "|"))), logical(1)))) errors <- c(errors, "sample_annotations.tsv has unresolved profile prefixes.")
  }

  loaded_tables <- c(list(
    metadata = metadata,
    profiles = profiles,
    network_edges = network,
    network_nodes = nodes,
    peptide_map = peptides,
    profile_point_stats = points,
    sample_annotations = sample_annotations
  ), differential_tables)
  relational_validation <- data_viewer_portal_validate_foreign_keys(
    loaded_tables,
    dictionary,
    profile_columns = profile_columns
  )
  errors <- c(errors, relational_validation$errors)
  warnings <- c(warnings, relational_validation$warnings)

  if (isTRUE(capabilities$peptide_evidence)) {
    shard_map <- files$profile_peptide_evidence_shards
    shard_count <- suppressWarnings(as.integer(files$profile_peptide_evidence_shard_count %||% NA_integer_))
    sharding <- manifest$evidence_sharding
    evidence_rows_declared <- suppressWarnings(as.numeric(declared_rows$profile_peptide_evidence %||% NA_real_))
    if (!is.list(shard_map) || !length(shard_map) || length(shard_count) != 1L || !is.finite(shard_count) || shard_count < 1L ||
        length(evidence_rows_declared) != 1L || !is.finite(evidence_rows_declared) || evidence_rows_declared < 1) {
      errors <- c(errors, "Evidence sharding declaration is invalid.")
    } else {
      shard_keys <- suppressWarnings(as.integer(names(shard_map)))
      shard_paths <- unname(unlist(shard_map, use.names = FALSE))
      path_keys <- suppressWarnings(as.integer(sub("^.*_([0-9]+)\\.tsv$", "\\1", shard_paths)))
      if (anyDuplicated(shard_paths) || anyNA(shard_keys) || any(shard_keys < 0L | shard_keys >= shard_count) || anyNA(path_keys) || !identical(shard_keys, path_keys)) {
        errors <- c(errors, "Evidence shard keys, file names, or bucket range are inconsistent.")
      }
      if (!is.list(sharding) ||
          !identical(data_viewer_portal_scalar(sharding$algorithm), "javascript-utf16-code-unit-sum-v1") ||
          !identical(data_viewer_portal_scalar(sharding$key), "profile_id") ||
          !identical(as.integer(sharding$shard_count %||% NA_integer_), shard_count)) {
        errors <- c(errors, "Manifest evidence_sharding metadata is inconsistent.")
      }
      evidence_rows <- 0
      for (index in seq_along(shard_paths)) {
        relative <- shard_paths[[index]]
        if (!relative %in% readable_paths) next
        shard <- tryCatch(
          data_viewer_portal_read_tsv(
            file.path(package_dir, relative),
            warnings_are_errors = TRUE,
            character_columns = data_viewer_portal_columns_by_type(
              dictionary,
              "profile_peptide_evidence",
              "boolean"
            )
          ),
          error = function(error) error
        )
        if (inherits(shard, "error")) {
          errors <- c(errors, paste(relative, "could not be read as evidence."))
          next
        }
        evidence_validation <- data_viewer_portal_validate_table_schema(
          shard,
          "profile_peptide_evidence",
          dictionary,
          mode,
          profile_columns,
          require_nonempty = TRUE
        )
        if (length(evidence_validation$errors)) {
          errors <- c(errors, paste0(relative, ": ", evidence_validation$errors))
        }
        warnings <- c(warnings, evidence_validation$warnings)
        absent <- setdiff(
          data_viewer_portal_required_columns(dictionary, "profile_peptide_evidence", mode),
          names(shard)
        )
        if (length(absent)) {
          next
        }
        if (anyDuplicated(shard, by = names(shard))) {
          errors <- c(errors, paste(relative, "contains duplicate evidence rows."))
        }
        evidence_rows <- evidence_rows + nrow(shard)
        profile_index <- suppressWarnings(as.integer(shard$profile_index))
        if (any(is.na(profile_index) | profile_index < 1L | profile_index > length(profile_columns))) errors <- c(errors, paste(relative, "has out-of-range profile indexes."))
        qvalue <- suppressWarnings(as.numeric(shard$q_value))
        finite_q <- is.finite(qvalue)
        if (any(qvalue[finite_q] < 0 | qvalue[finite_q] > 1)) errors <- c(errors, paste(relative, "has q-values outside [0,1]."))
        if (isTRUE(deep)) {
          evidence_relations <- data_viewer_portal_validate_foreign_keys(
            list(profile_peptide_evidence = shard, profiles = profiles),
            dictionary,
            artifact = "profile_peptide_evidence",
            profile_columns = profile_columns
          )
          if (length(evidence_relations$errors)) {
            errors <- c(errors, paste0(relative, ": ", evidence_relations$errors))
          }
          warnings <- c(warnings, evidence_relations$warnings)
          if (any(data_viewer_portal_bucket(shard$profile_id, shard_count) != shard_keys[[index]])) errors <- c(errors, paste(relative, "contains rows assigned to another shard."))
        }
      }
      if (!identical(as.numeric(evidence_rows), evidence_rows_declared)) errors <- c(errors, "Evidence shard union row count does not match the manifest.")
    }
  }

  reserved <- unique(Filter(nzchar, vapply(
    dictionary$artifacts,
    function(spec) as.character(spec[["path"]] %||% ""),
    character(1)
  )))
  undeclared <- setdiff(reserved[file.exists(file.path(package_dir, reserved))], physical_paths)
  if (length(undeclared)) errors <- c(errors, paste("Reserved artifacts are present but undeclared:", paste(undeclared, collapse = ", ")))
  package_files <- list.files(package_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE, include.dirs = FALSE)
  unexpected_files <- setdiff(gsub("\\\\", "/", package_files), c("viewer_manifest.json", physical_paths))
  if (length(unexpected_files)) errors <- c(errors, paste("Portal package contains undeclared files:", paste(head(unexpected_files, 10L), collapse = ", ")))
  sidecars <- list.files(package_dir, pattern = ":Zone\\.Identifier$", recursive = TRUE, full.names = FALSE)
  if (length(sidecars)) errors <- c(errors, "Windows Zone.Identifier sidecars are forbidden in portal packages.")

  list(
    contract_version = data_viewer_portal_contract_version,
    data_dictionary = dictionary_identity,
    dataset_id = dataset_id,
    dataset_mode = mode,
    valid = !length(errors),
    errors = unique(errors),
    warnings = unique(warnings),
    summary = manifest$rows %||% list(),
    capabilities = capabilities
  )
}

data_viewer_portal_verify_source_file <- function(bundle_dir, manifest, relative) {
  if (!data_viewer_portal_safe_path(relative)) stop("Static bundle declares an unsafe source path: ", relative, call. = FALSE)
  path <- file.path(bundle_dir, relative)
  if (!file.exists(path)) stop("Static bundle source file is missing: ", path, call. = FALSE)
  root <- normalizePath(bundle_dir, winslash = "/", mustWork = TRUE)
  resolved <- normalizePath(path, winslash = "/", mustWork = TRUE)
  if (!startsWith(resolved, paste0(root, "/"))) stop("Static bundle source path escapes through a symlink: ", relative, call. = FALSE)
  expected <- tolower(data_viewer_portal_scalar(manifest$checksums[[relative]]))
  if (!nzchar(expected)) stop("Static bundle has no checksum for source file: ", relative, call. = FALSE)
  actual <- if (grepl("^sha256:[0-9a-f]{64}$", expected)) {
    data_viewer_portal_sha256(path)
  } else if (grepl("^[0-9a-f]{64}$", expected)) {
    data_viewer_file_digest(file = path, algo = "sha256", serialize = FALSE)
  } else if (grepl("^[0-9a-f]{32}$", expected)) {
    data_viewer_file_digest(file = path, algo = "md5", serialize = FALSE)
  } else {
    stop("Static bundle has an unsupported checksum declaration for: ", relative, call. = FALSE)
  }
  if (!identical(tolower(actual), expected)) stop("Static bundle source checksum mismatch: ", relative, call. = FALSE)
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

data_viewer_portal_read_parquet <- function(bundle_dir, manifest, key, required = FALSE) {
  relative <- manifest$canonical_tables[[key]] %||% NULL
  if (is.null(relative)) {
    if (required) stop("Static bundle does not declare canonical table `", key, "`.", call. = FALSE)
    return(data.table::data.table())
  }
  relative <- data_viewer_portal_scalar(relative)
  path <- data_viewer_portal_verify_source_file(bundle_dir, manifest, relative)
  data.table::as.data.table(arrow::read_parquet(path, as_data_frame = TRUE))
}

write_complexome_portal_package_from_bundle <- function(
    bundle_dir,
    output_dir,
    dataset_mode,
    cfg = list(),
    portal_cfg = list(),
    create_zip = TRUE) {
  data_viewer_portal_require()
  if (!requireNamespace("arrow", quietly = TRUE)) stop("Repackaging canonical Parquet requires package `arrow`.", call. = FALSE)
  bundle_dir <- normalizePath(bundle_dir, winslash = "/", mustWork = TRUE)
  manifest_path <- file.path(bundle_dir, "viewer_manifest.json")
  if (!file.exists(manifest_path)) stop("Static viewer manifest is missing: ", manifest_path, call. = FALSE)
  manifest <- jsonlite::read_json(manifest_path, simplifyVector = FALSE)
  if (!identical(data_viewer_portal_scalar(manifest$schema_version), data_viewer_contract_version)) {
    stop("Unsupported source static-viewer contract.", call. = FALSE)
  }
  fractions <- data_viewer_portal_read_parquet(bundle_dir, manifest, "fractions", required = TRUE)
  entities <- data_viewer_portal_read_parquet(bundle_dir, manifest, "entities", required = TRUE)
  profile_values <- data_viewer_portal_read_parquet(bundle_dir, manifest, "profiles", required = TRUE)
  required_profile_columns <- c("entity_key", "profile_column", "value")
  missing_profile_fields <- setdiff(required_profile_columns, names(profile_values))
  if (length(missing_profile_fields)) {
    stop("Canonical profile table is missing fields: ", paste(missing_profile_fields, collapse = ", "), call. = FALSE)
  }
  requested_value_type <- data_viewer_portal_scalar(manifest$column_mappings$profile_value_type)
  if (nzchar(requested_value_type)) {
    if (!"value_type" %in% names(profile_values)) {
      stop("Static manifest declares a profile value type, but canonical profiles have no value_type column.", call. = FALSE)
    }
    selected <- !is.na(profile_values$value_type) & profile_values$value_type == requested_value_type
    if (!any(selected)) stop("Canonical profiles contain no rows for declared value type `", requested_value_type, "`.", call. = FALSE)
    if (!all(selected)) profile_values <- profile_values[selected]
    rm(selected)
  }
  profile_columns <- data_viewer_portal_character(unlist(manifest$column_mappings$profile_columns %||% list(), use.names = FALSE))
  if (!length(profile_columns)) profile_columns <- data_viewer_portal_character(fractions$profile_column)
  unknown_profile_columns <- setdiff(unique(data_viewer_portal_character(profile_values$profile_column)), profile_columns)
  if (length(unknown_profile_columns)) {
    stop("Canonical profiles contain columns absent from the static manifest: ", paste(head(unknown_profile_columns, 10L), collapse = ", "), call. = FALSE)
  }
  if (anyDuplicated(profile_values, by = c("entity_key", "profile_column"))) {
    stop("Canonical profiles contain duplicate `(entity_key, profile_column)` values; refusing implicit aggregation.", call. = FALSE)
  }
  profile_values[, profile_column := factor(profile_column, levels = profile_columns)]
  wide_values <- data.table::dcast(profile_values, entity_key ~ profile_column, value.var = "value", fill = NA_real_, drop = FALSE)
  identity_columns <- intersect(c(
    "entity_key", "entity_id", "entity_type", "protein_id", "gene_name", "protein_name",
    "proteoform_id", "peptide_id", "predicted_mw_kda", "condition", "proteoform_ids_by_sample"
  ), names(entities))
  identity <- unique(entities[entity_key %in% wide_values$entity_key, ..identity_columns], by = "entity_key")
  identity[, .portal_order__ := match(entity_key, wide_values$entity_key)]
  profile_wide <- merge(identity, wide_values, by = "entity_key", all.y = TRUE, sort = FALSE)
  data.table::setorder(profile_wide, .portal_order__)
  profile_wide[, .portal_order__ := NULL]
  missing_profile_columns <- setdiff(profile_columns, names(profile_wide))
  if (length(missing_profile_columns)) stop("Canonical profiles are missing declared fractions.", call. = FALSE)
  data.table::setcolorder(profile_wide, c(identity_columns, profile_columns))
  rm(profile_values, wide_values)

  canonical <- list(
    interaction_edges = data_viewer_portal_read_parquet(bundle_dir, manifest, "interaction_edges"),
    differential_results = data_viewer_portal_read_parquet(bundle_dir, manifest, "differential_results"),
    peptides = data_viewer_portal_read_parquet(bundle_dir, manifest, "peptides"),
    profile_point_stats = data_viewer_portal_read_parquet(bundle_dir, manifest, "profile_point_stats"),
    fraction_peptide_evidence = data_viewer_portal_read_parquet(bundle_dir, manifest, "fraction_peptide_evidence")
  )
  browser_metadata_relative <- data_viewer_portal_scalar(manifest$files$metadata, "browser/metadata.json")
  browser_metadata_path <- data_viewer_portal_verify_source_file(bundle_dir, manifest, browser_metadata_relative)
  browser_metadata <- if (file.exists(browser_metadata_path)) {
    jsonlite::read_json(browser_metadata_path, simplifyVector = FALSE)
  } else list()
  project <- manifest$project %||% browser_metadata$project %||% list()
  legacy_metadata <- list(
    MAINTITLE = browser_metadata$title %||% project$title,
    SHORT = project$id,
    COMMENTS = browser_metadata$comments,
    LEGEND = browser_metadata$legend,
    processing_legend = browser_metadata$processing_legend %||%
      browser_metadata$PROCESSING_LEGEND,
    VERSION = project$version,
    SPECIES = project$species,
    PIPELINE = "complexProteoformTerminomics",
    SOURCE_LEVEL = "combined"
  )
  cfg$data_viewer$entity_level <- manifest$presentation$entity_level %||% cfg$data_viewer$entity_level

  write_complexome_portal_package(
    tables = canonical,
    profile_wide = profile_wide,
    profile_columns = profile_columns,
    fractions = fractions,
    cfg = cfg,
    metadata_source = legacy_metadata,
    project = project,
    output_dir = output_dir,
    dataset_mode = dataset_mode,
    portal_cfg = portal_cfg,
    create_zip = create_zip
  )
}

# Marcin-style Manhattan differential analysis
#
# This module is deliberately independent of the pipeline runner. It accepts
# CCprofiler traces/tracesList objects or ordinary profile tables and returns
# data.tables that the differential-abundance stage can persist or merge into
# viewer exports.

manhattan_null_coalesce <- function(x, fallback) {
  if (is.null(x) || length(x) < 1L) fallback else x
}

manhattan_scalar_character <- function(x, fallback = NULL) {
  x <- manhattan_null_coalesce(x, fallback)
  if (is.null(x) || length(x) < 1L || is.na(x[[1L]]) || !nzchar(as.character(x[[1L]]))) {
    return(fallback)
  }
  as.character(x[[1L]])
}

manhattan_scalar_numeric <- function(x, fallback) {
  value <- suppressWarnings(as.numeric(manhattan_null_coalesce(x, fallback))[[1L]])
  if (!is.finite(value)) fallback else value
}

manhattan_differential_cfg <- function(cfg) {
  nested <- NULL
  if (is.list(cfg$differential_abundance)) {
    nested <- cfg$differential_abundance$manhattan
  }
  params <- manhattan_null_coalesce(nested, cfg$manhattan_differential)
  if (isTRUE(params)) {
    params <- list(enabled = TRUE)
  }
  if (!is.list(params)) {
    params <- list()
  }

  numerator <- manhattan_scalar_character(
    params$contrast_numerator,
    manhattan_scalar_character(cfg$conditions$treatment, NULL)
  )
  denominator <- manhattan_scalar_character(
    params$contrast_denominator,
    manhattan_scalar_character(cfg$conditions$control, NULL)
  )
  expected_replicates <- params$expected_replicates_per_condition
  if (!is.null(expected_replicates)) {
    expected_names <- names(expected_replicates)
    expected_replicates <- suppressWarnings(as.integer(expected_replicates))
    names(expected_replicates) <- expected_names
    if (anyNA(expected_replicates) || any(expected_replicates < 1L)) {
      stop("`expected_replicates_per_condition` must contain positive integers.")
    }
  }

  list(
    enabled = isTRUE(manhattan_null_coalesce(params$enabled, FALSE)),
    numerator = numerator,
    denominator = denominator,
    sample_column = manhattan_scalar_character(params$sample_column, NULL),
    condition_column = manhattan_scalar_character(params$condition_column, NULL),
    missing_fraction_value = manhattan_scalar_numeric(params$missing_fraction_value, 0),
    min_replicates_per_condition = as.integer(manhattan_scalar_numeric(
      params$min_replicates_per_condition,
      2
    )),
    require_complete_replicates = isTRUE(manhattan_null_coalesce(params$require_complete_replicates, TRUE)),
    expected_replicates_per_condition = expected_replicates,
    area_pseudocount = manhattan_scalar_numeric(params$area_pseudocount, 0),
    allow_negative = isTRUE(manhattan_null_coalesce(params$allow_negative, FALSE)),
    normalization = tolower(manhattan_scalar_character(
      params$normalization,
      "paired_replicate_max"
    )),
    impute_missing_profiles = isTRUE(manhattan_null_coalesce(
      params$impute_missing_profiles,
      TRUE
    )),
    include_zero_profiles = isTRUE(manhattan_null_coalesce(
      params$include_zero_profiles,
      TRUE
    )),
    p_adjust_method = manhattan_scalar_character(params$p_adjust_method, "BH"),
    keep_pairwise_distances = isTRUE(manhattan_null_coalesce(params$keep_pairwise_distances, TRUE))
  )
}

manhattan_match_column <- function(column_names,
                                   explicit = NULL,
                                   candidates = character(),
                                   required = TRUE,
                                   label = "column") {
  if (!is.null(explicit) && length(explicit) > 0L && !is.na(explicit[[1L]])) {
    explicit <- as.character(explicit[[1L]])
    if (!explicit %in% column_names) {
      stop("Configured ", label, " `", explicit, "` was not found.")
    }
    return(explicit)
  }

  exact <- candidates[candidates %in% column_names]
  if (length(exact) > 0L) {
    return(exact[[1L]])
  }
  lower_names <- tolower(column_names)
  lower_candidates <- tolower(candidates)
  hit <- match(lower_candidates, lower_names, nomatch = 0L)
  hit <- hit[hit > 0L]
  if (length(hit) > 0L) {
    return(column_names[[hit[[1L]]]])
  }
  if (isTRUE(required)) {
    stop("Could not identify the ", label, ". Tried: ", paste(candidates, collapse = ", "), ".")
  }
  NULL
}

manhattan_column_override <- function(column_map, key) {
  if (!is.list(column_map)) {
    return(NULL)
  }
  column_map[[key]]
}

manhattan_design_map <- function(design_matrix,
                                 sample_column = NULL,
                                 condition_column = NULL) {
  if (is.null(design_matrix)) {
    return(NULL)
  }
  if (is.atomic(design_matrix) && !is.null(names(design_matrix))) {
    out <- data.table::data.table(
      sample_id = as.character(names(design_matrix)),
      condition = as.character(design_matrix),
      replicate = NA_character_
    )
    return(out[!is.na(sample_id) & nzchar(sample_id)])
  }

  design <- data.table::copy(data.table::as.data.table(design_matrix))
  sample_col <- manhattan_match_column(
    names(design),
    explicit = sample_column,
    candidates = c("Sample_name", "Sample", "sample_name", "sample", "sample_id", "filename"),
    label = "design sample column"
  )
  condition_col <- manhattan_match_column(
    names(design),
    explicit = condition_column,
    candidates = c("Condition", "condition", "Group", "group"),
    label = "design condition column"
  )
  replicate_col <- manhattan_match_column(
    names(design),
    candidates = c("Replicate", "replicate", "bio_replicate"),
    required = FALSE,
    label = "design replicate column"
  )

  out <- data.table::data.table(
    sample_id = as.character(design[[sample_col]]),
    condition = as.character(design[[condition_col]])
  )
  if (!is.null(replicate_col)) {
    out[, replicate := as.character(design[[replicate_col]])]
  } else {
    out[, replicate := NA_character_]
  }
  out <- unique(out[!is.na(sample_id) & nzchar(sample_id)])
  conflicts <- out[, data.table::uniqueN(condition), by = sample_id][V1 > 1L, sample_id]
  if (length(conflicts) > 0L) {
    stop("Design assigns multiple conditions to sample(s): ", paste(conflicts, collapse = ", "), ".")
  }
  out[]
}

manhattan_canonicalize_long <- function(profile_long) {
  dt <- data.table::copy(data.table::as.data.table(profile_long))
  required <- c("differential_level", "entity_id", "protein_id", "sample_id", "condition", "fraction", "intensity")
  missing <- setdiff(required, names(dt))
  if (length(missing) > 0L) {
    stop("Canonical Manhattan profiles are missing: ", paste(missing, collapse = ", "), ".")
  }

  dt[, differential_level := as.character(differential_level)]
  dt[, entity_id := as.character(entity_id)]
  dt[, protein_id := as.character(protein_id)]
  dt[, sample_id := as.character(sample_id)]
  dt[, condition := as.character(condition)]
  dt[, fraction := as.character(fraction)]
  dt[, intensity := suppressWarnings(as.numeric(intensity))]
  dt <- dt[
    !is.na(differential_level) & nzchar(differential_level) &
      !is.na(entity_id) & nzchar(entity_id) &
      !is.na(sample_id) & nzchar(sample_id) &
      !is.na(condition) & nzchar(condition) &
      !is.na(fraction) & nzchar(fraction)
  ]

  metadata <- unique(dt[, list(differential_level, entity_id, protein_id)])
  conflicts <- metadata[
    !is.na(protein_id) & nzchar(protein_id),
    data.table::uniqueN(protein_id),
    by = list(differential_level, entity_id)
  ][V1 > 1L]
  if (nrow(conflicts) > 0L) {
    stop("At least one entity maps to multiple protein identifiers.")
  }

  summed <- dt[, list(
    intensity = if (any(is.nan(intensity))) {
      NaN
    } else if (all(is.na(intensity))) {
      NA_real_
    } else {
      sum(intensity, na.rm = TRUE)
    },
    protein_id = {
      value <- protein_id[!is.na(protein_id) & nzchar(protein_id)]
      if (length(value) < 1L) NA_character_ else value[[1L]]
    }
  ), by = list(differential_level, entity_id, sample_id, condition, fraction)]
  data.table::setorderv(
    summed,
    c("differential_level", "entity_id", "sample_id", "fraction")
  )
  summed[]
}

manhattan_traces_to_long <- function(traces,
                                     design_matrix = NULL,
                                     level = "peptide",
                                     column_map = list(),
                                     fraction_columns = NULL,
                                     sample_column = NULL,
                                     condition_column = NULL) {
  if (inherits(traces, "traces")) {
    traces <- structure(list(sample_1 = traces), class = "tracesList")
  }
  if (!inherits(traces, "tracesList")) {
    stop("`traces` must inherit from `traces` or `tracesList`.")
  }
  if (length(traces) < 1L) {
    stop("The traces object is empty.")
  }
  sample_names <- names(traces)
  if (is.null(sample_names) || any(!nzchar(sample_names))) {
    sample_names <- paste0("sample_", seq_along(traces))
  }
  design <- manhattan_design_map(design_matrix, sample_column, condition_column)

  output <- vector("list", length(traces))
  for (sample_index in seq_along(traces)) {
    one <- traces[[sample_index]]
    trace_dt <- data.table::copy(data.table::as.data.table(one$traces))
    if (nrow(trace_dt) < 1L) {
      next
    }
    trace_id_col <- manhattan_match_column(
      names(trace_dt),
      explicit = manhattan_column_override(column_map, "trace_id"),
      candidates = c("id", "entity_id"),
      label = "trace identifier column"
    )
    value_cols <- fraction_columns
    if (is.null(value_cols)) {
      value_cols <- setdiff(names(trace_dt), trace_id_col)
    }
    missing_value_cols <- setdiff(value_cols, names(trace_dt))
    if (length(missing_value_cols) > 0L) {
      stop("Configured fraction columns were not found: ", paste(missing_value_cols, collapse = ", "), ".")
    }
    if (length(value_cols) < 1L) {
      stop("No fraction columns were found in traces for sample `", sample_names[[sample_index]], "`.")
    }

    annotation <- data.table::as.data.table(one$trace_annotation)
    trace_ids <- as.character(trace_dt[[trace_id_col]])
    annotation_index <- rep(NA_integer_, length(trace_ids))
    if (nrow(annotation) > 0L) {
      annotation_id_col <- manhattan_match_column(
        names(annotation),
        explicit = manhattan_column_override(column_map, "annotation_id"),
        candidates = c("id", "entity_id"),
        required = FALSE,
        label = "trace annotation identifier column"
      )
      if (!is.null(annotation_id_col)) {
        annotation_index <- match(trace_ids, as.character(annotation[[annotation_id_col]]))
      }
    }

    level <- tolower(as.character(level[[1L]]))
    entity_override <- manhattan_column_override(column_map, "entity")
    entity_candidates <- switch(
      level,
      peptide = c("id", "peptide_feature_id", "peptide_id"),
      proteoform = c("proteoform_id", "id"),
      protein = c("protein_id", "id"),
      c("entity_id", paste0(level, "_id"), "id")
    )
    entity_col <- if (nrow(annotation) > 0L) {
      manhattan_match_column(
        names(annotation),
        explicit = entity_override,
        candidates = entity_candidates,
        required = FALSE,
        label = paste0(level, " entity column")
      )
    } else {
      NULL
    }
    entity_ids <- trace_ids
    if (!is.null(entity_col)) {
      annotated <- as.character(annotation[[entity_col]][annotation_index])
      use_annotated <- !is.na(annotated) & nzchar(annotated)
      entity_ids[use_annotated] <- annotated[use_annotated]
    }

    protein_col <- if (nrow(annotation) > 0L) {
      manhattan_match_column(
        names(annotation),
        explicit = manhattan_column_override(column_map, "protein"),
        candidates = c("protein_id", "ProteinName", "Accession", "accession"),
        required = FALSE,
        label = "protein identifier column"
      )
    } else {
      NULL
    }
    protein_ids <- if (!is.null(protein_col)) {
      as.character(annotation[[protein_col]][annotation_index])
    } else if (identical(level, "protein")) {
      entity_ids
    } else {
      rep(NA_character_, length(entity_ids))
    }

    sample_id <- sample_names[[sample_index]]
    condition <- NA_character_
    if (!is.null(design)) {
      design_index <- match(sample_id, design$sample_id)
      if (!is.na(design_index)) {
        condition <- design$condition[[design_index]]
      }
    }
    if (is.na(condition) || !nzchar(condition)) {
      fraction_annotation <- data.table::as.data.table(one$fraction_annotation)
      condition_col <- if (nrow(fraction_annotation) > 0L) {
        manhattan_match_column(
          names(fraction_annotation),
          candidates = c("Condition", "condition", "Group", "group"),
          required = FALSE,
          label = "fraction-annotation condition column"
        )
      } else {
        NULL
      }
      if (!is.null(condition_col)) {
        values <- unique(as.character(fraction_annotation[[condition_col]]))
        values <- values[!is.na(values) & nzchar(values)]
        if (length(values) == 1L) {
          condition <- values[[1L]]
        }
      }
    }
    if (is.na(condition) || !nzchar(condition)) {
      stop("No condition could be assigned to traces sample `", sample_id, "`.")
    }

    trace_dt[, .trace_row_index := seq_len(.N)]
    long <- data.table::melt(
      trace_dt,
      id.vars = c(".trace_row_index", trace_id_col),
      measure.vars = value_cols,
      variable.name = "fraction",
      value.name = "intensity",
      variable.factor = FALSE
    )
    long[, differential_level := level]
    long[, entity_id := entity_ids[.trace_row_index]]
    long[, protein_id := protein_ids[.trace_row_index]]
    long[, sample_id := sample_id]
    long[, condition := condition]
    output[[sample_index]] <- long[, list(
      differential_level,
      entity_id,
      protein_id,
      sample_id,
      condition,
      fraction = as.character(fraction),
      intensity = suppressWarnings(as.numeric(intensity))
    )]
  }

  manhattan_canonicalize_long(data.table::rbindlist(output, use.names = TRUE, fill = TRUE))
}

manhattan_table_to_long <- function(profiles,
                                    design_matrix = NULL,
                                    level = "peptide",
                                    column_map = list(),
                                    fraction_columns = NULL,
                                    sample_column = NULL,
                                    condition_column = NULL) {
  dt <- data.table::copy(data.table::as.data.table(profiles))
  if (nrow(dt) < 1L) {
    stop("The profile table is empty.")
  }
  entity_candidates <- switch(
    tolower(level),
    peptide = c("entity_id", "peptide_feature_id", "peptide_id", "id"),
    proteoform = c("entity_id", "proteoform_id", "id"),
    protein = c("entity_id", "protein_id", "id"),
    c("entity_id", paste0(level, "_id"), "id")
  )
  entity_col <- manhattan_match_column(
    names(dt),
    explicit = manhattan_column_override(column_map, "entity"),
    candidates = entity_candidates,
    label = paste0(level, " entity column")
  )
  sample_col <- manhattan_match_column(
    names(dt),
    explicit = manhattan_null_coalesce(manhattan_column_override(column_map, "sample"), sample_column),
    candidates = c("sample_id", "Sample_name", "Sample", "sample_name", "sample", "filename"),
    label = "profile sample column"
  )
  condition_col <- manhattan_match_column(
    names(dt),
    explicit = manhattan_null_coalesce(manhattan_column_override(column_map, "condition"), condition_column),
    candidates = c("condition", "Condition", "group", "Group"),
    required = FALSE,
    label = "profile condition column"
  )
  protein_col <- manhattan_match_column(
    names(dt),
    explicit = manhattan_column_override(column_map, "protein"),
    candidates = c("protein_id", "ProteinName", "Accession", "accession"),
    required = FALSE,
    label = "profile protein column"
  )
  fraction_col <- manhattan_match_column(
    names(dt),
    explicit = manhattan_column_override(column_map, "fraction"),
    candidates = c("fraction", "fraction_id", "fraction_number", "Fraction"),
    required = FALSE,
    label = "profile fraction column"
  )
  intensity_col <- manhattan_match_column(
    names(dt),
    explicit = manhattan_column_override(column_map, "intensity"),
    candidates = c("intensity", "value", "abundance", "Intensity"),
    required = FALSE,
    label = "profile intensity column"
  )

  design <- manhattan_design_map(design_matrix, sample_column, condition_column)
  base <- data.table::data.table(
    differential_level = tolower(as.character(level)),
    entity_id = as.character(dt[[entity_col]]),
    protein_id = if (is.null(protein_col)) NA_character_ else as.character(dt[[protein_col]]),
    sample_id = as.character(dt[[sample_col]])
  )
  if (!is.null(condition_col)) {
    base[, condition := as.character(dt[[condition_col]])]
  } else if (!is.null(design)) {
    base[, condition := design$condition[match(sample_id, design$sample_id)]]
  } else {
    stop("Profile tables without a condition column require `design_matrix`.")
  }

  if (!is.null(fraction_col) && !is.null(intensity_col)) {
    base[, fraction := as.character(dt[[fraction_col]])]
    base[, intensity := suppressWarnings(as.numeric(dt[[intensity_col]]))]
    return(manhattan_canonicalize_long(base))
  }
  if (xor(is.null(fraction_col), is.null(intensity_col))) {
    stop("Long profile input must provide both fraction and intensity columns.")
  }

  if (is.null(fraction_columns)) {
    metadata_cols <- unique(c(entity_col, sample_col, condition_col, protein_col))
    candidates <- setdiff(names(dt), metadata_cols)
    is_fraction <- grepl("^[0-9]+(?:\\.[0-9]+)?$|^(?:fraction|frac|f)[_.-]?[0-9]+$", candidates, ignore.case = TRUE)
    fraction_columns <- candidates[is_fraction]
  }
  if (length(fraction_columns) < 1L) {
    stop("Wide profile input requires `fraction_columns` or numeric/fraction-like column names.")
  }
  missing_fraction_cols <- setdiff(fraction_columns, names(dt))
  if (length(missing_fraction_cols) > 0L) {
    stop("Configured fraction columns were not found: ", paste(missing_fraction_cols, collapse = ", "), ".")
  }

  base[, .row_index := seq_len(.N)]
  value_table <- data.table::copy(dt[, ..fraction_columns])
  value_table[, .row_index := seq_len(.N)]
  melted <- data.table::melt(
    value_table,
    id.vars = ".row_index",
    variable.name = "fraction",
    value.name = "intensity",
    variable.factor = FALSE
  )
  melted[, differential_level := base$differential_level[.row_index]]
  melted[, entity_id := base$entity_id[.row_index]]
  melted[, protein_id := base$protein_id[.row_index]]
  melted[, sample_id := base$sample_id[.row_index]]
  melted[, condition := base$condition[.row_index]]
  manhattan_canonicalize_long(melted[, list(
    differential_level,
    entity_id,
    protein_id,
    sample_id,
    condition,
    fraction = as.character(fraction),
    intensity = suppressWarnings(as.numeric(intensity))
  )])
}

manhattan_profiles_to_long <- function(profiles,
                                       design_matrix = NULL,
                                       level = "peptide",
                                       column_map = list(),
                                       fraction_columns = NULL,
                                       sample_column = NULL,
                                       condition_column = NULL) {
  if (inherits(profiles, "traces") || inherits(profiles, "tracesList")) {
    return(manhattan_traces_to_long(
      profiles,
      design_matrix = design_matrix,
      level = level,
      column_map = column_map,
      fraction_columns = fraction_columns,
      sample_column = sample_column,
      condition_column = condition_column
    ))
  }
  manhattan_table_to_long(
    profiles,
    design_matrix = design_matrix,
    level = level,
    column_map = column_map,
    fraction_columns = fraction_columns,
    sample_column = sample_column,
    condition_column = condition_column
  )
}

manhattan_fraction_order <- function(fractions) {
  numeric_fraction <- suppressWarnings(as.numeric(fractions))
  order(is.na(numeric_fraction), numeric_fraction, fractions, na.last = TRUE)
}

manhattan_pair_table <- function(sample_map, numerator, denominator) {
  numerator_samples <- sample_map[condition == numerator, sample_id]
  denominator_samples <- sample_map[condition == denominator, sample_id]
  between <- data.table::CJ(
    sample_a = numerator_samples,
    sample_b = denominator_samples,
    sorted = FALSE,
    unique = TRUE
  )
  between[, pair_class := "between"]
  between[, condition_a := numerator]
  between[, condition_b := denominator]

  within_one <- function(samples, condition) {
    if (length(samples) < 2L) {
      return(data.table::data.table())
    }
    combinations <- utils::combn(samples, 2L)
    data.table::data.table(
      sample_a = combinations[1L, ],
      sample_b = combinations[2L, ],
      pair_class = "within",
      condition_a = condition,
      condition_b = condition
    )
  }
  pairs <- data.table::rbindlist(
    list(
      between,
      within_one(numerator_samples, numerator),
      within_one(denominator_samples, denominator)
    ),
    use.names = TRUE,
    fill = TRUE
  )
  pairs[, pair_id := paste(pair_class, sample_a, sample_b, sep = "|")]
  pairs[]
}

# This is the normalization used by Marcin's ICP55 script: for each biological
# replicate, the WT and ICP55 vectors of an entity share one divisor, their
# joint maximum intensity. Direct Manhattan distance is then calculated on
# these scaled profiles, retaining both elution-shape and relative-abundance
# differences between the two paired condition profiles.
manhattan_paired_replicate_max_normalize <- function(profile_matrices,
                                                      sample_map,
                                                      numerator,
                                                      denominator) {
  sample_map <- data.table::as.data.table(sample_map)
  if (any(is.na(sample_map$replicate) | !nzchar(as.character(sample_map$replicate)))) {
    stop("Paired-replicate max normalization requires a non-missing replicate column in the design matrix.")
  }

  output <- lapply(profile_matrices, function(x) x)
  replicate_values <- unique(as.character(sample_map$replicate))
  for (replicate_value in replicate_values) {
    in_replicate <- which(as.character(sample_map$replicate) == replicate_value)
    numerator_index <- in_replicate[sample_map$condition[in_replicate] == numerator]
    denominator_index <- in_replicate[sample_map$condition[in_replicate] == denominator]
    if (length(numerator_index) != 1L || length(denominator_index) != 1L) {
      stop(
        "Paired-replicate max normalization requires exactly one ", numerator,
        " and one ", denominator, " sample for replicate `", replicate_value, "`."
      )
    }

    shared_max <- pmax(
      apply(profile_matrices[[numerator_index]], 1L, max, na.rm = TRUE),
      apply(profile_matrices[[denominator_index]], 1L, max, na.rm = TRUE)
    )
    shared_max[!is.finite(shared_max) | shared_max == 0] <- 1
    output[[numerator_index]] <- profile_matrices[[numerator_index]] / shared_max
    output[[denominator_index]] <- profile_matrices[[denominator_index]] / shared_max
  }
  output
}

manhattan_row_mean <- function(matrix_value) {
  count <- rowSums(is.finite(matrix_value))
  value <- rowSums(matrix_value, na.rm = TRUE) / count
  value[count < 1L] <- NA_real_
  value
}

manhattan_row_variance <- function(matrix_value, count = rowSums(is.finite(matrix_value))) {
  clean <- matrix_value
  clean[!is.finite(clean)] <- 0
  sums <- rowSums(clean)
  sums_squared <- rowSums(clean ^ 2)
  variance <- (sums_squared - (sums ^ 2) / count) / (count - 1)
  variance[count < 2L] <- NA_real_
  variance[is.finite(variance) & variance < 0 & variance > -1e-12] <- 0
  variance
}

manhattan_welch_p_values <- function(between_matrix, within_matrix) {
  n_between <- rowSums(is.finite(between_matrix))
  n_within <- rowSums(is.finite(within_matrix))
  mean_between <- manhattan_row_mean(between_matrix)
  mean_within <- manhattan_row_mean(within_matrix)
  variance_between <- manhattan_row_variance(between_matrix, n_between)
  variance_within <- manhattan_row_variance(within_matrix, n_within)
  delta <- mean_between - mean_within
  se2 <- variance_between / n_between + variance_within / n_within
  denominator <- (variance_between / n_between) ^ 2 / (n_between - 1) +
    (variance_within / n_within) ^ 2 / (n_within - 1)
  degrees_freedom <- se2 ^ 2 / denominator
  p_value <- rep(NA_real_, length(delta))
  eligible <- n_between >= 2L & n_within >= 2L
  ordinary <- eligible & is.finite(se2) & se2 > 0 & is.finite(degrees_freedom) & degrees_freedom > 0
  statistic <- delta[ordinary] / sqrt(se2[ordinary])
  p_value[ordinary] <- 2 * stats::pt(-abs(statistic), df = degrees_freedom[ordinary])

  zero_se <- eligible & is.finite(se2) & se2 == 0
  tolerance <- sqrt(.Machine$double.eps) * pmax(1, abs(mean_between), abs(mean_within))
  p_value[zero_se & abs(delta) <= tolerance] <- 1
  p_value[zero_se & abs(delta) > tolerance] <- 0
  pmin(1, pmax(0, p_value))
}

manhattan_area_log2fc <- function(numerator_mean, denominator_mean, pseudocount = 0) {
  out <- rep(NA_real_, length(numerator_mean))
  valid <- is.finite(numerator_mean) & is.finite(denominator_mean) &
    numerator_mean >= 0 & denominator_mean >= 0
  if (pseudocount > 0) {
    out[valid] <- log2((numerator_mean[valid] + pseudocount) /
      (denominator_mean[valid] + pseudocount))
    return(out)
  }
  both_positive <- valid & numerator_mean > 0 & denominator_mean > 0
  out[both_positive] <- log2(numerator_mean[both_positive] / denominator_mean[both_positive])
  out[valid & numerator_mean > 0 & denominator_mean == 0] <- Inf
  out[valid & numerator_mean == 0 & denominator_mean > 0] <- -Inf
  out
}

manhattan_analyze_long <- function(profile_long,
                                   design_matrix = NULL,
                                   numerator,
                                   denominator,
                                   sample_column = NULL,
                                   condition_column = NULL,
                                   missing_fraction_value = 0,
                                   min_replicates_per_condition = 2L,
                                   require_complete_replicates = TRUE,
                                   expected_replicates_per_condition = NULL,
                                   area_pseudocount = 0,
                                   allow_negative = FALSE,
                                   normalization = "paired_replicate_max",
                                   impute_missing_profiles = TRUE,
                                   include_zero_profiles = TRUE,
                                   p_adjust_method = "BH",
                                   keep_pairwise_distances = TRUE) {
  dt <- manhattan_canonicalize_long(profile_long)
  levels <- unique(dt$differential_level)
  if (length(levels) != 1L) {
    stop("`manhattan_analyze_long()` requires exactly one differential level.")
  }
  numerator <- as.character(numerator[[1L]])
  denominator <- as.character(denominator[[1L]])
  if (!nzchar(numerator) || !nzchar(denominator) || identical(numerator, denominator)) {
    stop("Numerator and denominator must be two distinct, non-empty condition labels.")
  }
  if (!is.finite(missing_fraction_value) || missing_fraction_value < 0) {
    stop("`missing_fraction_value` must be a finite, non-negative number.")
  }
  min_replicates_per_condition <- as.integer(min_replicates_per_condition)
  if (is.na(min_replicates_per_condition) || min_replicates_per_condition < 2L) {
    stop("Welch testing requires `min_replicates_per_condition >= 2`.")
  }
  if (!p_adjust_method %in% stats::p.adjust.methods) {
    stop("Unknown p-value adjustment method: ", p_adjust_method)
  }
  normalization <- tolower(as.character(normalization[[1L]]))
  if (!identical(normalization, "paired_replicate_max")) {
    stop("Unsupported Manhattan normalization `", normalization,
         "`. Use `paired_replicate_max`.")
  }

  design <- manhattan_design_map(design_matrix, sample_column, condition_column)
  if (is.null(design)) {
    design <- unique(dt[, list(sample_id, condition)])
    design[, replicate := NA_character_]
  }
  design <- unique(design[condition %in% c(numerator, denominator), list(sample_id, condition, replicate)])
  if (nrow(design) < 1L) {
    stop("The requested contrast has no samples in the design/profile table.")
  }
  design_conflicts <- design[, data.table::uniqueN(condition), by = sample_id][V1 > 1L]
  if (nrow(design_conflicts) > 0L) {
    stop("At least one sample maps to both contrast conditions.")
  }
  counts_by_condition <- design[, .N, by = condition]
  n_numerator <- counts_by_condition[condition == numerator, N]
  n_denominator <- counts_by_condition[condition == denominator, N]
  if (length(n_numerator) < 1L || length(n_denominator) < 1L ||
      n_numerator < min_replicates_per_condition || n_denominator < min_replicates_per_condition) {
    stop("Each contrast condition requires at least ", min_replicates_per_condition, " design samples.")
  }
  if (!is.null(expected_replicates_per_condition)) {
    expected_names <- names(expected_replicates_per_condition)
    expected <- suppressWarnings(as.integer(expected_replicates_per_condition))
    names(expected) <- expected_names
    if (length(expected) == 1L) {
      expected <- rep(expected, 2L)
    } else if (!is.null(names(expected))) {
      expected <- expected[c(numerator, denominator)]
    }
    if (length(expected) != 2L || anyNA(expected) ||
        n_numerator != expected[[1L]] || n_denominator != expected[[2L]]) {
      stop(
        "Contrast design has ", n_numerator, " ", numerator, " and ", n_denominator, " ", denominator,
        " samples, which does not match `expected_replicates_per_condition`."
      )
    }
  }

  dt <- dt[condition %in% c(numerator, denominator) & sample_id %in% design$sample_id]
  design_condition <- design$condition[match(dt$sample_id, design$sample_id)]
  condition_conflict <- !is.na(design_condition) & dt$condition != design_condition
  if (any(condition_conflict)) {
    stop("Profile condition labels conflict with the supplied design matrix.")
  }
  metadata <- unique(dt[, list(entity_id, protein_id)])
  metadata <- metadata[, list(
    protein_id = {
      value <- protein_id[!is.na(protein_id) & nzchar(protein_id)]
      if (length(value) < 1L) NA_character_ else value[[1L]]
    }
  ), by = entity_id]
  entity_ids <- metadata$entity_id
  fractions <- unique(dt$fraction)
  fractions <- fractions[manhattan_fraction_order(fractions)]
  sample_ids <- design$sample_id
  n_entities <- length(entity_ids)
  n_fractions <- length(fractions)
  n_samples <- length(sample_ids)

  profile_matrices <- vector("list", n_samples)
  names(profile_matrices) <- sample_ids
  present <- matrix(FALSE, nrow = n_entities, ncol = n_samples, dimnames = list(entity_ids, sample_ids))
  zero_profile <- present
  non_finite_profile <- present
  negative_profile <- present
  valid_profile <- present
  areas <- matrix(NA_real_, nrow = n_entities, ncol = n_samples, dimnames = list(entity_ids, sample_ids))
  imputed_fraction_count <- matrix(0L, nrow = n_entities, ncol = n_samples)

  for (sample_index in seq_along(sample_ids)) {
    sample_id <- sample_ids[[sample_index]]
    sample_rows <- which(dt[["sample_id"]] == sample_id)
    one <- dt[sample_rows]
    row_index <- match(one$entity_id, entity_ids)
    column_index <- match(one$fraction, fractions)
    values <- one$intensity
    seen_count <- tabulate(row_index, nbins = n_entities)
    present[, sample_index] <- seen_count > 0L
    explicit_missing <- is.na(values) & !is.nan(values)
    explicit_non_finite <- is.nan(values) | is.infinite(values)
    explicit_negative <- !is.na(values) & is.finite(values) & values < 0
    non_finite_profile[, sample_index] <- tabulate(
      row_index[explicit_non_finite],
      nbins = n_entities
    ) > 0L
    negative_profile[, sample_index] <- tabulate(
      row_index[explicit_negative],
      nbins = n_entities
    ) > 0L
    imputed_fraction_count[, sample_index] <- pmax(0L, n_fractions - seen_count) +
      tabulate(row_index[explicit_missing], nbins = n_entities)

    values[explicit_missing] <- missing_fraction_value
    values[explicit_non_finite] <- 0
    profile_matrix <- matrix(
      missing_fraction_value,
      nrow = n_entities,
      ncol = n_fractions,
      dimnames = list(entity_ids, fractions)
    )
    if (length(values) > 0L) {
      profile_matrix[cbind(row_index, column_index)] <- values
    }
    profile_abs_total <- rowSums(abs(profile_matrix))
    zero_profile[, sample_index] <- profile_abs_total == 0
    invalid <- non_finite_profile[, sample_index] |
      (!isTRUE(allow_negative) & negative_profile[, sample_index])
    valid <- !invalid & (present[, sample_index] | isTRUE(impute_missing_profiles))
    if (!isTRUE(include_zero_profiles)) {
      valid <- valid & !zero_profile[, sample_index]
    }
    valid_profile[, sample_index] <- valid
    profile_matrices[[sample_index]] <- profile_matrix
  }

  profile_matrices <- manhattan_paired_replicate_max_normalize(
    profile_matrices,
    design,
    numerator,
    denominator
  )
  for (sample_index in seq_along(sample_ids)) {
    profile_matrix <- profile_matrices[[sample_index]]
    profile_matrix[!valid_profile[, sample_index], ] <- NA_real_
    profile_matrices[[sample_index]] <- profile_matrix
    sample_area <- rowSums(profile_matrix)
    sample_area[!valid_profile[, sample_index]] <- NA_real_
    areas[, sample_index] <- sample_area
  }

  pairs <- manhattan_pair_table(design, numerator, denominator)
  distance_matrix <- matrix(
    NA_real_,
    nrow = n_entities,
    ncol = nrow(pairs),
    dimnames = list(entity_ids, pairs$pair_id)
  )
  for (pair_index in seq_len(nrow(pairs))) {
    a <- match(pairs$sample_a[[pair_index]], sample_ids)
    b <- match(pairs$sample_b[[pair_index]], sample_ids)
    pair_valid <- valid_profile[, a] & valid_profile[, b]
    distance <- rowSums(abs(profile_matrices[[a]] - profile_matrices[[b]]))
    distance[!pair_valid] <- NA_real_
    distance_matrix[, pair_index] <- distance
  }

  between_columns <- which(pairs$pair_class == "between")
  within_columns <- which(pairs$pair_class == "within")
  between_matrix <- distance_matrix[, between_columns, drop = FALSE]
  within_matrix <- distance_matrix[, within_columns, drop = FALSE]
  observed_between <- rowSums(is.finite(between_matrix))
  observed_within <- rowSums(is.finite(within_matrix))
  expected_between <- length(between_columns)
  expected_within <- length(within_columns)
  mean_between <- manhattan_row_mean(between_matrix)
  mean_within <- manhattan_row_mean(within_matrix)
  distance_delta <- mean_between - mean_within
  distance_ratio <- mean_between / mean_within
  both_zero_distance <- is.finite(mean_between) & is.finite(mean_within) &
    mean_between == 0 & mean_within == 0
  distance_ratio[both_zero_distance] <- 1
  log2_distance_ratio <- log2(distance_ratio)

  numerator_columns <- which(design$condition == numerator)
  denominator_columns <- which(design$condition == denominator)
  valid_numerator <- rowSums(valid_profile[, numerator_columns, drop = FALSE])
  valid_denominator <- rowSums(valid_profile[, denominator_columns, drop = FALSE])
  complete <- valid_numerator == length(numerator_columns) &
    valid_denominator == length(denominator_columns)
  enough <- valid_numerator >= min_replicates_per_condition &
    valid_denominator >= min_replicates_per_condition
  all_zero <- rowSums(zero_profile) == n_samples
  included <- enough & (!isTRUE(require_complete_replicates) | complete) & !all_zero

  p_value <- manhattan_welch_p_values(between_matrix, within_matrix)
  p_value[!included] <- NA_real_
  mean_between[!included] <- NA_real_
  mean_within[!included] <- NA_real_
  distance_delta[!included] <- NA_real_
  distance_ratio[!included] <- NA_real_
  log2_distance_ratio[!included] <- NA_real_

  numerator_area <- manhattan_row_mean(areas[, numerator_columns, drop = FALSE])
  denominator_area <- manhattan_row_mean(areas[, denominator_columns, drop = FALSE])
  area_log2fc <- manhattan_area_log2fc(numerator_area, denominator_area, area_pseudocount)

  missing_profile <- rowSums(!present) > 0L
  has_non_finite <- rowSums(non_finite_profile) > 0L
  has_negative <- rowSums(negative_profile) > 0L
  has_zero <- rowSums(zero_profile) > 0L
  status <- rep("ok", n_entities)
  status[!complete & enough & !isTRUE(require_complete_replicates)] <- "ok_partial"
  status[!enough] <- "insufficient_valid_profiles"
  if (isTRUE(include_zero_profiles)) {
    status[has_zero & !all_zero] <- "ok_zero_profile"
  } else {
    status[has_zero] <- "zero_profile"
  }
  if (isTRUE(impute_missing_profiles)) {
    status[missing_profile & !all_zero] <- "ok_imputed_profile"
  } else {
    status[missing_profile] <- "missing_profile"
  }
  status[has_negative & !isTRUE(allow_negative)] <- "negative_intensity"
  status[has_non_finite] <- "non_finite_intensity"
  status[all_zero & !has_non_finite & !(has_negative & !isTRUE(allow_negative))] <- "all_zero_profiles"

  contrast <- paste0(numerator, ".vs.", denominator)
  summary <- data.table::data.table(
    differential_level = levels[[1L]],
    entity_id = entity_ids,
    protein_id = metadata$protein_id,
    method = "manhattan",
    contrast = contrast,
    contrast_numerator = numerator,
    contrast_denominator = denominator,
    test = "welch_two_sided_direct_manhattan_exploratory",
    profile_normalization = normalization,
    missing_profile_policy = if (isTRUE(impute_missing_profiles)) "zero_fill" else "exclude",
    zero_profile_policy = if (isTRUE(include_zero_profiles)) "include" else "exclude",
    included_in_test = included,
    status = status,
    n_profiles_numerator = length(numerator_columns),
    n_profiles_denominator = length(denominator_columns),
    n_valid_profiles_numerator = valid_numerator,
    n_valid_profiles_denominator = valid_denominator,
    n_between_expected = expected_between,
    n_between = observed_between,
    n_within_expected = expected_within,
    n_within = observed_within,
    n_imputed_fraction_values = rowSums(imputed_fraction_count),
    mean_distance_between = mean_between,
    mean_distance_within = mean_within,
    distance_delta = distance_delta,
    distance_ratio = distance_ratio,
    log2_distance_ratio = log2_distance_ratio,
    profile_area_mean_numerator = numerator_area,
    profile_area_mean_denominator = denominator_area,
    profile_area_log2FC = area_log2fc,
    p_value = p_value,
    p_adjusted = stats::p.adjust(p_value, method = p_adjust_method),
    p_adjust_method = p_adjust_method
  )

  distance_details <- data.table::data.table()
  if (isTRUE(keep_pairwise_distances)) {
    distance_details <- data.table::rbindlist(lapply(seq_len(nrow(pairs)), function(pair_index) {
      data.table::data.table(
        differential_level = levels[[1L]],
        entity_id = entity_ids,
        protein_id = metadata$protein_id,
        method = "manhattan",
        contrast = contrast,
        pair_id = pairs$pair_id[[pair_index]],
        pair_class = pairs$pair_class[[pair_index]],
        condition_a = pairs$condition_a[[pair_index]],
        sample_a = pairs$sample_a[[pair_index]],
        condition_b = pairs$condition_b[[pair_index]],
        sample_b = pairs$sample_b[[pair_index]],
        distance = distance_matrix[, pair_index]
      )
    }), use.names = TRUE)
  }

  list(summary = summary[], distances = distance_details[])
}

run_manhattan_differential <- function(profiles,
                                       design_matrix = NULL,
                                       numerator,
                                       denominator,
                                       level = "peptide",
                                       column_map = list(),
                                       fraction_columns = NULL,
                                       sample_column = NULL,
                                       condition_column = NULL,
                                       missing_fraction_value = 0,
                                       min_replicates_per_condition = 2L,
                                       require_complete_replicates = TRUE,
                                       expected_replicates_per_condition = NULL,
                                       area_pseudocount = 0,
                                       allow_negative = FALSE,
                                       normalization = "paired_replicate_max",
                                       impute_missing_profiles = TRUE,
                                       include_zero_profiles = TRUE,
                                       p_adjust_method = "BH",
                                       keep_pairwise_distances = TRUE) {
  is_level_list <- is.list(profiles) &&
    !inherits(profiles, c("data.frame", "data.table", "traces", "tracesList"))
  if (is_level_list) {
    if (is.null(names(profiles)) || any(!nzchar(names(profiles)))) {
      stop("A list of profile objects must be named by differential level.")
    }
    profile_objects <- profiles
    profile_levels <- names(profiles)
  } else {
    profile_objects <- list(profiles)
    profile_levels <- level
  }

  results <- vector("list", length(profile_objects))
  for (index in seq_along(profile_objects)) {
    this_level <- tolower(profile_levels[[index]])
    this_column_map <- column_map
    if (is.list(column_map[[this_level]])) {
      this_column_map <- column_map[[this_level]]
    }
    this_fraction_columns <- fraction_columns
    if (is.list(fraction_columns) && !is.null(fraction_columns[[this_level]])) {
      this_fraction_columns <- fraction_columns[[this_level]]
    }
    long <- manhattan_profiles_to_long(
      profile_objects[[index]],
      design_matrix = design_matrix,
      level = this_level,
      column_map = this_column_map,
      fraction_columns = this_fraction_columns,
      sample_column = sample_column,
      condition_column = condition_column
    )
    results[[index]] <- manhattan_analyze_long(
      long,
      design_matrix = design_matrix,
      numerator = numerator,
      denominator = denominator,
      sample_column = sample_column,
      condition_column = condition_column,
      missing_fraction_value = missing_fraction_value,
      min_replicates_per_condition = min_replicates_per_condition,
      require_complete_replicates = require_complete_replicates,
      expected_replicates_per_condition = expected_replicates_per_condition,
      area_pseudocount = area_pseudocount,
      allow_negative = allow_negative,
      normalization = normalization,
      impute_missing_profiles = impute_missing_profiles,
      include_zero_profiles = include_zero_profiles,
      p_adjust_method = p_adjust_method,
      keep_pairwise_distances = keep_pairwise_distances
    )
  }

  out <- list(
    summary = data.table::rbindlist(lapply(results, `[[`, "summary"), use.names = TRUE, fill = TRUE),
    distances = data.table::rbindlist(lapply(results, `[[`, "distances"), use.names = TRUE, fill = TRUE)
  )
  class(out) <- c("manhattan_differential_result", "list")
  out
}

run_manhattan_differential_from_config <- function(cfg,
                                                   profiles,
                                                   design_matrix,
                                                   level = "peptide",
                                                   column_map = list(),
                                                   fraction_columns = NULL) {
  params <- manhattan_differential_cfg(cfg)
  if (!isTRUE(params$enabled)) {
    return(structure(
      list(enabled = FALSE, summary = data.table::data.table(), distances = data.table::data.table()),
      class = c("manhattan_differential_result", "list")
    ))
  }
  if (is.null(params$numerator) || is.null(params$denominator)) {
    stop("Manhattan differential analysis requires contrast numerator and denominator conditions.")
  }
  result <- run_manhattan_differential(
    profiles = profiles,
    design_matrix = design_matrix,
    numerator = params$numerator,
    denominator = params$denominator,
    level = level,
    column_map = column_map,
    fraction_columns = fraction_columns,
    sample_column = params$sample_column,
    condition_column = params$condition_column,
    missing_fraction_value = params$missing_fraction_value,
    min_replicates_per_condition = params$min_replicates_per_condition,
    require_complete_replicates = params$require_complete_replicates,
    expected_replicates_per_condition = params$expected_replicates_per_condition,
    area_pseudocount = params$area_pseudocount,
    allow_negative = params$allow_negative,
    normalization = params$normalization,
    impute_missing_profiles = params$impute_missing_profiles,
    include_zero_profiles = params$include_zero_profiles,
    p_adjust_method = params$p_adjust_method,
    keep_pairwise_distances = params$keep_pairwise_distances
  )
  result$enabled <- TRUE
  result
}

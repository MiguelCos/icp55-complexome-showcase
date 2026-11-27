format_fraction_id <- function(x) {
  x_num <- suppressWarnings(as.integer(x))
  out <- as.character(x)
  valid <- !is.na(x_num)
  out[valid] <- sprintf("F%02d", x_num[valid])
  out
}

standardize_fraction_annotation_contract <- function(annotation_dt) {
  dt <- data.table::copy(annotation_dt)

  if (!"sample" %in% names(dt) && all(c("condition", "replicate") %in% names(dt))) {
    dt[, sample := paste0(condition, replicate)]
  }

  if (!"raw_fraction_number" %in% names(dt)) {
    dt[, raw_fraction_number := suppressWarnings(as.integer(fraction_number))]
  }

  if (!"raw_fraction_id" %in% names(dt)) {
    dt[, raw_fraction_id := format_fraction_id(raw_fraction_number)]
  }

  if (!"standardized_fraction_number" %in% names(dt)) {
    dt[, standardized_fraction_number := suppressWarnings(as.integer(fraction_number))]
  }

  if (!"standardized_fraction_id" %in% names(dt)) {
    dt[, standardized_fraction_id := format_fraction_id(standardized_fraction_number)]
  }

  if (!"run_name" %in% names(dt)) {
    dt[, run_name := sample]
  }

  if (!"sample_name" %in% names(dt)) {
    dt[, sample_name := sample]
  }

  dt[]
}

exclusion_table_from_config <- function(cfg) {
  exclusions <- cfg$manual_fraction_filtering$exclusions %||% list()
  if (length(exclusions) < 1) {
    return(data.table::data.table())
  }

  data.table::rbindlist(lapply(exclusions, data.table::as.data.table), fill = TRUE, use.names = TRUE)
}

auto_fraction_exclusion_candidates <- function(annotation_dt, prepared_dt, cfg) {
  filter_cfg <- cfg$manual_fraction_filtering %||% list()
  suggestion_cfg <- filter_cfg$candidate_suggestions %||% list()
  suggestions_enabled <- isTRUE(suggestion_cfg$enabled %||% TRUE)
  apply_suggestions <- isTRUE(filter_cfg$apply_candidate_suggestions %||% suggestion_cfg$apply %||% FALSE)

  if (!isTRUE(suggestions_enabled)) {
    return(data.table::data.table())
  }

  shift_dt <- build_loess_shift_diagnostics(
    prepared_dt = prepared_dt,
    annotation_dt = annotation_dt,
    value_col = "Intensity",
    span = cfg$normalization$loess_span %||% 0.1
  )
  candidates <- suggest_fraction_exclusions_from_loess(
    shift_dt = shift_dt,
    annotation_dt = annotation_dt,
    cfg = cfg
  )
  candidates[, auto_apply := isTRUE(apply_suggestions) & suggested_exclusion == TRUE]
  candidates[]
}

matches_one_exclusion <- function(annotation_dt, exclusion_row) {
  match_cols <- intersect(
    c("filename", "run_name", "sample_name", "sample", "condition", "replicate", "raw_fraction_id", "standardized_fraction_id", "raw_fraction_number", "fraction_number"),
    names(exclusion_row)
  )
  match_cols <- match_cols[!match_cols %in% "reason"]
  match_cols <- match_cols[!vapply(match_cols, function(col) is.na(exclusion_row[[col]][[1]]) || !nzchar(as.character(exclusion_row[[col]][[1]])), logical(1))]

  if (length(match_cols) < 1) {
    return(rep(FALSE, nrow(annotation_dt)))
  }

  keep <- rep(TRUE, nrow(annotation_dt))
  for (col in match_cols) {
    if (!col %in% names(annotation_dt)) {
      keep <- rep(FALSE, nrow(annotation_dt))
      break
    }
    keep <- keep & as.character(annotation_dt[[col]]) == as.character(exclusion_row[[col]][[1]])
  }
  keep
}

apply_manual_fraction_exclusions_and_renumbering <- function(annotation_dt, prepared_dt, cfg) {
  before <- standardize_fraction_annotation_contract(annotation_dt)
  prepared <- data.table::copy(prepared_dt)
  filter_cfg <- cfg$manual_fraction_filtering %||% list()
  enabled <- isTRUE(filter_cfg$enabled %||% FALSE)
  apply_manual_exclusions <- isTRUE(filter_cfg$apply_manual_exclusions %||% TRUE)
  manual_exclusions <- exclusion_table_from_config(cfg)
  auto_candidates <- if (isTRUE(enabled)) {
    auto_fraction_exclusion_candidates(before, prepared, cfg)
  } else {
    data.table::data.table()
  }

  before[, excluded := FALSE]
  before[, exclusion_reason := NA_character_]
  before[, exclusion_source := NA_character_]

  append_exclusion <- function(hit, reason, source) {
    before[hit, excluded := TRUE]
    before[hit & is.na(exclusion_reason), exclusion_reason := reason]
    before[hit & !is.na(exclusion_reason) & !grepl(reason, exclusion_reason, fixed = TRUE), exclusion_reason := paste(exclusion_reason, reason, sep = "; ")]
    before[hit & is.na(exclusion_source), exclusion_source := source]
    before[hit & !is.na(exclusion_source) & !grepl(source, exclusion_source, fixed = TRUE), exclusion_source := paste(exclusion_source, source, sep = "; ")]
  }

  if (isTRUE(enabled) && isTRUE(apply_manual_exclusions) && nrow(manual_exclusions) > 0) {
    for (i in seq_len(nrow(manual_exclusions))) {
      hit <- matches_one_exclusion(before, manual_exclusions[i])
      reason <- manual_exclusions$reason[[i]] %||% "manual exclusion"
      append_exclusion(hit = hit, reason = reason, source = "manual_config")
    }
  }

  if (isTRUE(enabled) && nrow(auto_candidates) > 0 && "auto_apply" %in% names(auto_candidates)) {
    auto_exclusions <- auto_candidates[auto_apply == TRUE]
    if (nrow(auto_exclusions) > 0) {
      for (i in seq_len(nrow(auto_exclusions))) {
        hit <- matches_one_exclusion(before, auto_exclusions[i, .(filename)])
        reason <- auto_exclusions$suggestion_reason[[i]] %||% "loess shift candidate"
        append_exclusion(hit = hit, reason = reason, source = "loess_shift_candidate")
      }
    }
  }

  after <- before[excluded == FALSE]

  renumber_cfg <- filter_cfg$renumbering %||% list()
  if (isTRUE(enabled) && isTRUE(renumber_cfg$enabled %||% FALSE)) {
    strategy <- renumber_cfg$strategy %||% "contiguous_within_run"
    if (!identical(strategy, "contiguous_within_run")) {
      stop("Unsupported manual_fraction_filtering.renumbering.strategy: ", strategy)
    }

    group_col <- renumber_cfg$within_column %||% "run_name"
    if (!group_col %in% names(after)) {
      group_col <- "sample"
    }

    data.table::setorderv(after, c(group_col, "raw_fraction_number", "filename"))
    after[, standardized_fraction_number := seq_len(.N), by = group_col]
    after[, standardized_fraction_id := format_fraction_id(standardized_fraction_number)]
    after[, fraction_number := standardized_fraction_number]
  }

  if (nrow(after) < 1) {
    stop("Manual fraction filtering removed all fractions. Check manual_fraction_filtering.exclusions in the YAML config.")
  }

  prepared_after <- prepared[filename %in% after$filename]
  out <- list(
    annotation_before = before,
    annotation_after = after,
    prepared_after = prepared_after,
    exclusion_report = before[, .(
      filename,
      run_name,
      sample_name,
      condition,
      replicate,
      raw_fraction_number,
      raw_fraction_id,
      standardized_fraction_number,
      standardized_fraction_id,
      excluded,
      exclusion_reason,
      exclusion_source
    )]
  )
  out$auto_exclusion_candidates <- auto_candidates
  out$manual_exclusions <- manual_exclusions
  out
}

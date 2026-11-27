protein_filtering_defaults <- function() {
  list(
    list = list(
      enabled = FALSE,
      file = NULL,
      mode = "exclude",
      protein_id_column = "protein_id"
    ),
    tags = list(
      enabled = TRUE,
      match = "prefix",
      case_sensitive = FALSE,
      contaminant_tags = character(),
      reverse_tags = c("REV_", "REVERSE_", "DECOY_")
    )
  )
}

protein_filtering_cfg <- function(cfg = list()) {
  merge_recursive(protein_filtering_defaults(), cfg$protein_filtering %||% list())
}

protein_filtering_normalize_id <- function(x) {
  if (exists("normalize_protein_id", mode = "function")) return(normalize_protein_id(x))
  out <- trimws(as.character(x))
  out <- gsub("^1/", "", out)
  gsub(".*\\|([^|]+)\\|.*", "\\1", out)
}

protein_filtering_resolve_list_file <- function(cfg, params = protein_filtering_cfg(cfg)) {
  path <- params$list$file %||% NULL
  if (is.null(path) || !length(path) || is.na(path[[1]]) || !nzchar(as.character(path[[1]]))) return(NULL)
  resolve_path_value(as.character(path[[1]]), cfg$root_dir %||% cfg$config_dir %||% getwd())
}

protein_filtering_empty_report <- function() {
  data.table::data.table(
    protein_id = character(),
    protein_id_original = character(),
    filter_type = character(),
    matched_value = character(),
    list_mode = character(),
    action = character(),
    n_rows_removed = integer()
  )
}

protein_filtering_matching_tag <- function(ids, tags, match = "prefix", case_sensitive = FALSE) {
  ids <- as.character(ids)
  ids[is.na(ids)] <- ""
  tags <- as.character(unlist(tags %||% character(), use.names = FALSE))
  tags <- tags[!is.na(tags) & nzchar(tags)]
  out <- rep(NA_character_, length(ids))
  if (!length(tags)) return(out)

  match <- tolower(as.character(match %||% "prefix")[[1]])
  if (!match %in% c("prefix", "contains")) stop("protein_filtering.tags.match must be `prefix` or `contains`.")
  ids_cmp <- if (isTRUE(case_sensitive)) ids else tolower(ids)
  tags_cmp <- if (isTRUE(case_sensitive)) tags else tolower(tags)
  for (i in seq_along(tags_cmp)) {
    hit <- if (identical(match, "prefix")) startsWith(ids_cmp, tags_cmp[[i]]) else grepl(tags_cmp[[i]], ids_cmp, fixed = TRUE)
    out[is.na(out) & hit] <- tags[[i]]
  }
  out
}

protein_filtering_read_list <- function(cfg, params = protein_filtering_cfg(cfg)) {
  if (!isTRUE(params$list$enabled %||% FALSE)) return(data.table::data.table(protein_id = character()))
  path <- protein_filtering_resolve_list_file(cfg, params)
  if (is.null(path) || !file.exists(path)) stop("protein_filtering.list.enabled is TRUE but the list file does not exist: ", path %||% "<missing>")
  protein_col <- as.character(params$list$protein_id_column %||% "protein_id")[[1]]
  list_dt <- data.table::fread(path)
  if (!protein_col %in% names(list_dt)) stop("Protein filter list is missing the configured protein ID column: ", protein_col)
  list_dt[, protein_id := protein_filtering_normalize_id(get(protein_col))]
  unique(list_dt[!is.na(protein_id) & nzchar(protein_id)], by = "protein_id")
}

protein_filtering_apply <- function(search_dt, cfg = list()) {
  dt <- data.table::copy(data.table::as.data.table(search_dt))
  params <- protein_filtering_cfg(cfg)
  if (!"protein_id" %in% names(dt)) stop("Protein filtering requires a `protein_id` column.")
  dt[, protein_id := protein_filtering_normalize_id(protein_id)]
  raw_id <- if ("protein_id_original" %in% names(dt)) as.character(dt$protein_id_original) else as.character(dt$protein_id)
  raw_id[is.na(raw_id) | !nzchar(raw_id)] <- as.character(dt$protein_id[is.na(raw_id) | !nzchar(raw_id)])

  row_report <- data.table::data.table(
    protein_id = as.character(dt$protein_id), protein_id_original = raw_id,
    filter_type = NA_character_, matched_value = NA_character_, list_mode = NA_character_, action = "retain"
  )
  tags <- params$tags %||% list()
  if (isTRUE(tags$enabled %||% TRUE)) {
    contaminant_tag <- protein_filtering_matching_tag(raw_id, tags$contaminant_tags, tags$match, isTRUE(tags$case_sensitive %||% FALSE))
    reverse_tag <- protein_filtering_matching_tag(raw_id, tags$reverse_tags, tags$match, isTRUE(tags$case_sensitive %||% FALSE))
    contaminant_hit <- !is.na(contaminant_tag)
    reverse_hit <- !is.na(reverse_tag)
    row_report[contaminant_hit, `:=`(filter_type = "contaminant_tag", matched_value = contaminant_tag[contaminant_hit], action = "exclude")]
    row_report[!contaminant_hit & reverse_hit, `:=`(filter_type = "reverse_tag", matched_value = reverse_tag[!contaminant_hit & reverse_hit], action = "exclude")]
  }

  list_dt <- protein_filtering_read_list(cfg, params)
  if (isTRUE(params$list$enabled %||% FALSE)) {
    mode <- tolower(as.character(params$list$mode %||% "exclude")[[1]])
    if (!mode %in% c("include", "exclude")) stop("protein_filtering.list.mode must be `include` or `exclude`.")
    in_list <- dt$protein_id %in% list_dt$protein_id
    list_hit <- if (identical(mode, "include")) !in_list else in_list
    replace_action <- row_report$action != "exclude" & list_hit
    row_report[replace_action, `:=`(
      filter_type = if (identical(mode, "include")) "not_in_include_list" else "in_exclude_list",
      matched_value = if (identical(mode, "include")) NA_character_ else protein_id[replace_action],
      list_mode = mode,
      action = "exclude"
    )]
  }

  keep <- row_report$action != "exclude"
  removed <- row_report[!keep]
  report <- if (nrow(removed)) {
    removed[, .(n_rows_removed = .N), by = .(protein_id, protein_id_original, filter_type, matched_value, list_mode, action)]
  } else protein_filtering_empty_report()
  summary <- data.table::data.table(
    metric = c("input_rows", "retained_rows", "removed_rows", "input_proteins", "retained_proteins", "removed_proteins"),
    value = c(nrow(dt), sum(keep), sum(!keep), data.table::uniqueN(dt$protein_id), data.table::uniqueN(dt$protein_id[keep]), data.table::uniqueN(dt$protein_id[!keep]))
  )
  list(data = dt[keep], report = report, summary = summary, params = params)
}

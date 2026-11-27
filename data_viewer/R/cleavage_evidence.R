# Scientific downloads use standard TSV quoting: a quoted double quote is doubled.
# Some data.table releases preserve that pair after removing surrounding field quotes.
data_viewer_read_cleavage_tsv <- function(path, select = NULL) {
  values <- data.table::fread(path, select = select, na.strings = c("", "NA"))

  probe <- data.table::fread(text = 'value\n"a""b"\n', header = TRUE)$value[1L]

  if (identical(probe, 'a""b')) {
    for (column in names(values)[vapply(values, is.character, logical(1))]) {
      escaped <- which(grepl('""', values[[column]], fixed = TRUE))

      if (length(escaped)) {
        original <- gsub('""', '"', values[[column]][escaped], fixed = TRUE)

        data.table::set(values, i = escaped, j = column, value = original)
      }
    }
  }

  values
}

# Package scientific cleavage tables. Each browser shard is fetched on demand.
data_viewer_cleavage_files <- function(cfg, viewer_cfg, output_dir, bucket_count, max_bytes) {
  settings <- viewer_cfg$cleavage_features

  if (!isTRUE(cfg$cleavage_migration$enabled) || !isTRUE(settings$enabled)) return(NULL)

  input_dir <- settings$input_dir

  if (is.null(input_dir)) input_dir <- file.path(cfg$output_dir, "cleavage_migration", "cleavage_evidence")

  input_dir <- data_viewer_resolve_path(input_dir, cfg)

  if (is.null(input_dir) || !dir.exists(input_dir) || !length(list.files(input_dir))) return(NULL)

  names <- c(index = "cleavage_index", axis = "cleavage_axis",
    prioritized_network = "cleavage_prioritized_network", pairs = "cleavage_pair_shards",
    peaks = "cleavage_peak_shards", profiles = "cleavage_profile_shards", conditions = "cleavage_condition_shards",
    membership = "cleavage_membership_shards", differential = "cleavage_da_shards",
    network = "cleavage_network_shards", network_lanes = "cleavage_network_lane_shards")

  source_files <- file.path(input_dir, paste0(names(names), ".tsv"))

  if (!all(file.exists(source_files))) {
    stop("Incomplete cleavage evidence export: ", paste(basename(source_files[!file.exists(source_files)]), collapse = ", "))
  }

  index <- data_viewer_read_cleavage_tsv(source_files[1L])

  required <- c("feature_key", "molecular_key", "protein_id", "peptide_id", "orientation", "priority_rank")

  if (!all(required %in% names(index)) || anyNA(index$feature_key) || anyDuplicated(index$feature_key)) {
    stop("The cleavage index must identify every mapped boundary exactly once.")
  }

  if (!nrow(index)) return(NULL)

  overlay <- data_viewer_read_cleavage_tsv(source_files[3L],
    select = c("feature_key", "condition", "node_id", "partner_node_id", "prioritized", "exclusive", "baseline_status"))

  edge_id <- c("feature_key", "condition", "node_id", "partner_node_id")

  if (anyDuplicated(overlay, by = edge_id) || anyNA(overlay[, ..edge_id]) ||
      any(!overlay$prioritized | (overlay$exclusive & overlay$baseline_status != "no_counterpart"))) {
    stop("Invalid prioritized cleavage network overlay.")
  }

  downloads <- file.path("cleavage", paste0(names(names), ".tsv"))

  ensure_dir_path(file.path(output_dir, "cleavage"))

  copied <- file.copy(source_files, file.path(output_dir, downloads), overwrite = FALSE)

  if (!all(copied)) stop("Unable to copy complete scientific cleavage tables to the viewer.")

  files <- list()
  counts <- list()

  for (i in seq_along(names)) {
    id <- names(names)[i]

    table <- data_viewer_read_cleavage_tsv(source_files[i])

    counts[[id]] <- nrow(table)

    if (id != "axis" && (!"feature_key" %in% names(table) || anyNA(table$feature_key) ||
        !all(table$feature_key %in% index$feature_key))) stop("Unknown cleavage feature in ", id)

    if (id == "network") {
      focused <- table[prioritized == TRUE, ..edge_id]

      if (!data.table::fsetequal(focused, overlay[, ..edge_id])) {
        stop("Prioritized overlay does not reproduce the complete scientific edge selection.")
      }
    }

    if (id %in% c("axis", "index", "prioritized_network")) {
      file <- paste0("browser/cleavage-", gsub("_", "-", id, fixed = TRUE), ".json")

      data_viewer_write_columnar_json(table, file.path(output_dir, file))

      files[[names[[i]]]] <- file
    } else {
      folder <- paste0("cleavage-", gsub("_", "-", id, fixed = TRUE))

      prefix <- file.path("browser", "shards", folder, folder)

      result <- data_viewer_write_shards(
        table, "feature_key", file.path(output_dir, "browser", "shards", folder),
        folder, bucket_count, max_bytes
      )

      descriptor <- list(path_template = paste0(prefix, "-{bucket}.json"),
        part_path_template = paste0(prefix, "-{bucket}-part-{part}.json"),
        key = "feature_key", present_buckets = unname(as.list(result$present_buckets)),
        bucket_width = result$bucket_width, part_width = result$part_width)

      if (length(result$part_counts)) descriptor$part_counts <- as.list(result$part_counts)

      files[[names[[i]]]] <- descriptor
    }

    rm(table)
  }

  list(files = files, counts = counts, downloads = as.list(stats::setNames(downloads, names(names))))
}

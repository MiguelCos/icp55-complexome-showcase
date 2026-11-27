empty_ptm_table <- function() {
  data.table::data.table(
    peptide_feature_id = character(),
    peptide_id = character(),
    peptide_sequence = character(),
    modified_sequence = character(),
    protein_id = character(),
    gene_name = character(),
    source_engine = character(),
    raw_file = character(),
    run_name = character(),
    raw_fraction_id = character(),
    standardized_fraction_id = character(),
    assigned_modifications = character(),
    modification_source_value = character(),
    modification_name = character(),
    modification_accession = character(),
    unimod_id = character(),
    observed_mass_shift = numeric(),
    modification_mass = numeric(),
    modification_average_mass = numeric(),
    modification_definition = character(),
    modified_residue = character(),
    peptide_position = numeric(),
    protein_position = numeric(),
    localization_confidence = character(),
    localization_source = character(),
    ptm_parse_status = character(),
    ptm_parse_warning = character()
  )
}

unimod_static_modifications <- function() {
  data.table::data.table(
    unimod_id = c("1", "4", "7", "21", "27", "28", "35", "122", "385"),
    modification_name = c(
      "Acetyl",
      "Carbamidomethyl",
      "Deamidated",
      "Phospho",
      "Glu->pyro-Glu",
      "Gln->pyro-Glu",
      "Oxidation",
      "Formyl",
      "Ammonia-loss"
    ),
    modification_definition = c(
      "Acetylation.",
      "Carbamidomethylation.",
      "Deamidation.",
      "Phosphorylation.",
      "Formation of pyro-glutamate from glutamate.",
      "Formation of pyro-glutamate from glutamine.",
      "Oxidation.",
      "Formylation.",
      "Ammonia loss."
    ),
    monoisotopic_mass = c(42.010565, 57.021464, 0.984016, 79.966331, -18.010565, -17.026549, 15.994915, 27.994915, -17.026549),
    average_mass = c(42.0367, 57.0513, 0.9848, 79.9799, -18.0153, -17.0305, 15.9994, 27.9949, -17.0305),
    record_source = "static_pipeline_unimod_subset"
  )
}

ptm_unimod_lookup <- function() {
  dt <- data.table::copy(unimod_static_modifications())
  dt[, modification_mass := monoisotopic_mass]
  dt[, modification_class := tolower(gsub("[^A-Za-z0-9]+", "_", modification_name))]
  dt[]
}

extract_unimod_def_summary <- function(def_line) {
  def_line <- as.character(def_line %||% NA_character_)
  if (length(def_line) != 1L || is.na(def_line) || !nzchar(def_line)) {
    return(NA_character_)
  }
  value <- sub('^def:\\s*"', "", def_line)
  value <- sub('"\\s*\\[.*$', "", value)
  value <- trimws(value)
  if (!nzchar(value)) NA_character_ else value
}

parse_unimod_property_number <- function(lines, property_names) {
  hits <- lines[grepl(paste(property_names, collapse = "|"), lines, ignore.case = TRUE)]
  if (length(hits) < 1) {
    return(NA_real_)
  }
  value <- regmatches(hits[[1]], regexpr("-?\\d+(?:\\.\\d+)?", hits[[1]], perl = TRUE))
  suppressWarnings(as.numeric(value))
}

parse_unimod_obo <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) {
    stop("UniMod OBO file not found: ", path)
  }
  lines <- readLines(path, warn = FALSE)
  starts <- which(trimws(lines) == "[Term]")
  if (length(starts) < 1) {
    return(data.table::data.table())
  }
  ends <- c(starts[-1] - 1L, length(lines))
  rows <- vector("list", length(starts))
  for (i in seq_along(starts)) {
    block <- lines[starts[[i]]:ends[[i]]]
    id_line <- block[grepl("^id:\\s*UNIMOD:", block, ignore.case = TRUE)][1]
    if (is.na(id_line)) {
      next
    }
    name_line <- block[grepl("^name:", block, ignore.case = TRUE)][1]
    def_line <- block[grepl("^def:", block, ignore.case = TRUE)][1]
    unimod_id <- sub(".*UNIMOD:([0-9]+).*", "\\1", id_line, ignore.case = TRUE)
    rows[[i]] <- data.table::data.table(
      unimod_id = as.character(unimod_id),
      modification_name = trimws(sub("^name:\\s*", "", name_line, ignore.case = TRUE)),
      modification_definition = extract_unimod_def_summary(def_line),
      monoisotopic_mass = parse_unimod_property_number(block, c("delta_mono_mass", "mono_mass", "monoisotopic")),
      average_mass = parse_unimod_property_number(block, c("delta_avge_mass", "avge_mass", "average")),
      record_source = normalizePath(path, winslash = "/", mustWork = FALSE)
    )
  }
  out <- data.table::rbindlist(rows, fill = TRUE)
  out <- out[!is.na(unimod_id) & nzchar(unimod_id)]
  out[]
}

standardize_unimod_lookup <- function(unimod_dt) {
  dt <- data.table::as.data.table(unimod_dt)
  required <- names(unimod_static_modifications())
  for (col in setdiff(required, names(dt))) {
    if (col %in% c("monoisotopic_mass", "average_mass")) {
      dt[, (col) := NA_real_]
    } else {
      dt[, (col) := NA_character_]
    }
  }
  dt[, required, with = FALSE]
}

load_unimod_lookup <- function(cfg = list()) {
  ptm_cfg <- cfg$ptm_annotation %||% list()
  obo_path <- ptm_cfg$unimod_obo_file %||% ptm_cfg$unimod_obo_path %||% NULL
  if (!is.null(obo_path) && nzchar(as.character(obo_path))) {
    if (exists("resolve_path_value", mode = "function") && !grepl("^([A-Za-z]:|/|\\\\)", obo_path)) {
      obo_path <- resolve_path_value(obo_path, cfg$root_dir %||% getwd())
    }
    if (file.exists(obo_path)) {
      parsed <- parse_unimod_obo(obo_path)
      if (nrow(parsed) > 0) {
        return(standardize_unimod_lookup(parsed))
      }
    } else if (isTRUE(ptm_cfg$require_unimod_obo %||% FALSE)) {
      stop("ptm_annotation.require_unimod_obo is true, but the UniMod OBO file was not found: ", obo_path)
    }
  }
  standardize_unimod_lookup(unimod_static_modifications())
}

match_unimod_by_mass <- function(mass, unimod_lookup, tolerance_da = 0.01) {
  mass <- suppressWarnings(as.numeric(mass))
  lookup <- data.table::as.data.table(unimod_lookup)
  if (!"monoisotopic_mass" %in% names(lookup)) {
    lookup <- standardize_unimod_lookup(lookup)
  }
  if (!is.finite(mass) || nrow(lookup) < 1 || !"monoisotopic_mass" %in% names(lookup)) {
    return(NULL)
  }
  masses <- suppressWarnings(as.numeric(lookup[["monoisotopic_mass"]]))
  ok <- !is.na(masses) & is.finite(masses)
  if (!any(ok)) {
    return(NULL)
  }
  errors <- abs(masses - mass)
  hit_idx <- which(ok & errors <= tolerance_da)
  if (length(hit_idx) < 1) {
    return(NULL)
  }
  hit_idx <- hit_idx[order(errors[hit_idx], suppressWarnings(as.integer(lookup[["unimod_id"]][hit_idx])))]
  lookup[hit_idx[[1]]]
}

ptm_first_row_value <- function(dt, i, candidates, default = NA_character_) {
  dt <- data.table::as.data.table(dt)
  for (candidate in candidates) {
    if (candidate %in% names(dt)) {
      value <- dt[[candidate]][[i]]
      if (!is.null(value) && length(value) > 0) {
        return(value)
      }
    }
  }
  default
}

ptm_first_non_missing <- function(x, default = NA_character_) {
  if (is.null(x) || length(x) < 1) {
    return(default)
  }
  if (is.numeric(x) || is.integer(x)) {
    vals <- x[!is.na(x) & is.finite(x)]
    if (length(vals) < 1) {
      return(if (is.numeric(default)) default else NA_real_)
    }
    return(vals[[1]])
  }
  vals <- as.character(x)
  vals <- vals[!is.na(vals) & nzchar(vals)]
  if (length(vals) < 1) {
    return(default)
  }
  vals[[1]]
}

collapse_search_for_ptm_parsing <- function(search_dt) {
  dt <- data.table::as.data.table(search_dt)
  if (!"modified_sequence" %in% names(dt)) {
    return(dt[0])
  }

  for (col in c(
    "peptide_feature_id", "peptide_id", "peptide_sequence", "protein_id",
    "gene_name", "source_engine", "raw_file", "run_name", "raw_fraction_id",
    "standardized_fraction_id", "assigned_modifications", "peptide_start_in_protein"
  )) {
    if (!col %in% names(dt)) {
      if (identical(col, "peptide_start_in_protein")) {
        dt[, (col) := NA_real_]
      } else {
        dt[, (col) := NA_character_]
      }
    }
  }

  if (all(c("peptide_feature_id", "modified_sequence") %in% names(dt))) {
    key_cols <- c("peptide_feature_id", "modified_sequence")
  } else if (all(c("protein_id", "peptide_id", "modified_sequence") %in% names(dt))) {
    key_cols <- c("protein_id", "peptide_id", "modified_sequence")
  } else {
    key_cols <- "modified_sequence"
  }

  desired_cols <- c(
    "peptide_feature_id", "peptide_id", "peptide_sequence", "modified_sequence",
    "protein_id", "gene_name", "source_engine", "raw_file", "run_name",
    "raw_fraction_id", "standardized_fraction_id", "assigned_modifications", "peptide_start_in_protein"
  )
  value_cols <- setdiff(desired_cols, key_cols)
  out <- dt[, lapply(.SD, ptm_first_non_missing), by = key_cols, .SDcols = value_cols]

  for (col in setdiff(desired_cols, names(out))) {
    if (identical(col, "peptide_start_in_protein")) {
      out[, (col) := NA_real_]
    } else {
      out[, (col) := NA_character_]
    }
  }
  data.table::setcolorder(out, desired_cols)

  out <- out[!is.na(modified_sequence) & nzchar(modified_sequence)]
  out[]
}

infer_ptm_name <- function(token) {
  token <- as.character(token)
  token_lower <- tolower(token)
  out <- rep("unknown_modification", length(token))
  out[grepl("oxid|unimod:35|\\+15\\.99|15\\.994", token_lower)] <- "Oxidation"
  out[grepl("phosph|unimod:21|\\+79\\.96|79\\.966", token_lower)] <- "Phospho"
  out[grepl("acetyl|unimod:1|\\+42\\.01|42\\.010", token_lower)] <- "Acetyl"
  out[grepl("formyl|unimod:122|\\+27\\.99|27\\.994", token_lower)] <- "Formyl"
  out[grepl("carbamidomethyl|unimod:4|\\+57\\.02|57\\.021", token_lower)] <- "Carbamidomethyl"
  out[grepl("deamid|unimod:7|\\+0\\.98|0\\.984", token_lower)] <- "Deamidated"
  out
}

infer_ptm_name_from_mass <- function(mass) {
  mass <- suppressWarnings(as.numeric(mass))
  out <- rep("unknown_mass_shift", length(mass))
  out[is.finite(mass) & abs(mass - 15.994915) <= 0.02] <- "Oxidation"
  out[is.finite(mass) & abs(mass - 27.994915) <= 0.02] <- "Formyl"
  out[is.finite(mass) & abs(mass - 57.021464) <= 0.02] <- "Carbamidomethyl"
  out[is.finite(mass) & abs(mass - 79.966331) <= 0.02] <- "Phospho"
  out[is.finite(mass) & abs(mass - 42.010565) <= 0.02] <- "Acetyl"
  out[is.finite(mass) & abs(mass + 17.026549) <= 0.02] <- "Gln->pyro-Glu_or_ammonia_loss"
  out[is.finite(mass) & abs(mass + 18.010565) <= 0.02] <- "Glu->pyro-Glu"
  out
}

infer_unimod_id <- function(token) {
  token <- as.character(token)
  match <- regmatches(token, regexpr("(?i)(?<=unimod:)\\d+", token, perl = TRUE))
  out <- ifelse(length(match) == 0, NA_character_, match)
  out <- rep(NA_character_, length(token))
  has <- grepl("(?i)unimod:\\d+", token, perl = TRUE)
  out[has] <- sub(".*(?i)unimod:(\\d+).*", "\\1", token[has], perl = TRUE)
  out
}

unimod_hit_to_values <- function(hit, observed_mass = NA_real_, fallback_name = "unknown_mass_shift") {
  if (is.null(hit) || nrow(hit) < 1) {
    return(list(
      modification_name = fallback_name,
      modification_accession = NA_character_,
      unimod_id = NA_character_,
      modification_mass = observed_mass,
      modification_average_mass = NA_real_,
      modification_definition = NA_character_,
      warning = paste0("No UniMod mass match within tolerance for observed mass: ", observed_mass)
    ))
  }
  list(
    modification_name = as.character(hit$modification_name[[1]]),
    modification_accession = paste0("UniMod:", as.character(hit$unimod_id[[1]])),
    unimod_id = as.character(hit$unimod_id[[1]]),
    modification_mass = suppressWarnings(as.numeric(hit$monoisotopic_mass[[1]])),
    modification_average_mass = suppressWarnings(as.numeric(hit$average_mass[[1]])),
    modification_definition = as.character(hit$modification_definition[[1]]),
    warning = NA_character_
  )
}

parse_modified_sequence_ptms <- function(modified_sequence, peptide_sequence = NA_character_, unimod_lookup = ptm_unimod_lookup()) {
  modified_sequence <- as.character(modified_sequence %||% NA_character_)
  peptide_sequence <- as.character(peptide_sequence %||% NA_character_)
  if (length(modified_sequence) != 1L || is.na(modified_sequence) || !nzchar(modified_sequence)) {
    return(data.table::data.table())
  }

  pattern <- "(\\[[^\\]]+\\]|\\([^\\)]+\\))"
  matches <- gregexpr(pattern, modified_sequence, perl = TRUE)[[1]]
  if (identical(matches[[1]], -1L)) {
    return(data.table::data.table())
  }

  tokens <- regmatches(modified_sequence, list(matches))[[1]]
  starts <- as.integer(matches)
  widths <- attr(matches, "match.length")
  rows <- vector("list", length(tokens))

  for (i in seq_along(tokens)) {
    token <- gsub("^\\[|\\]$|^\\(|\\)$", "", tokens[[i]])
    prefix <- substr(modified_sequence, 1L, max(0L, starts[[i]] - 1L))
    prefix_no_mods <- gsub(pattern, "", prefix, perl = TRUE)
    aa_before <- gsub("[^A-Za-z]", "", prefix_no_mods)
    peptide_position <- nchar(aa_before)
    residue <- if (peptide_position > 0 && nzchar(peptide_sequence)) {
      substr(peptide_sequence, peptide_position, peptide_position)
    } else if (peptide_position > 0) {
      residue_candidates <- strsplit(aa_before, "", fixed = TRUE)[[1]]
      tail(residue_candidates, 1)
    } else {
      "N-term"
    }

    unimod_id <- infer_unimod_id(token)
    lookup <- standardize_unimod_lookup(unimod_lookup)
    mod_name <- infer_ptm_name(token)
    mod_mass <- suppressWarnings(as.numeric(regmatches(token, regexpr("[+-]?\\d+\\.\\d+", token, perl = TRUE))))
    mod_average_mass <- NA_real_
    mod_definition <- NA_character_
    warning <- NA_character_
    if (!is.na(unimod_id)) {
      uid <- as.character(unimod_id)
      hit <- lookup[as.character(lookup[["unimod_id"]]) == uid]
      if (nrow(hit) > 0) {
        mod_name <- hit$modification_name[[1]]
        mod_mass <- hit$monoisotopic_mass[[1]]
        mod_average_mass <- hit$average_mass[[1]]
        mod_definition <- hit$modification_definition[[1]]
      } else {
        warning <- paste0("UniMod accession was parsed but not found in lookup: ", unimod_id)
      }
    } else {
      warning <- paste0("No UniMod accession parsed from modified-sequence token: ", token)
    }

    rows[[i]] <- data.table::data.table(
      modification_name = mod_name,
      modification_accession = ifelse(is.na(unimod_id), NA_character_, paste0("UniMod:", unimod_id)),
      unimod_id = unimod_id,
      observed_mass_shift = ifelse(is.finite(mod_mass), mod_mass, NA_real_),
      modification_mass = ifelse(is.finite(mod_mass), mod_mass, NA_real_),
      modification_average_mass = ifelse(is.finite(mod_average_mass), mod_average_mass, NA_real_),
      modification_definition = mod_definition,
      modified_residue = residue,
      peptide_position = as.numeric(peptide_position),
      localization_confidence = "sequence_derived_ambiguous",
      localization_source = "modified_sequence_parser",
      ptm_parse_status = "parsed",
      ptm_parse_warning = warning
    )
  }

  data.table::rbindlist(rows, fill = TRUE)
}

parse_fragpipe_assigned_modifications <- function(
    assigned_modifications,
    peptide_sequence = NA_character_,
    unimod_lookup = ptm_unimod_lookup(),
    mass_tolerance_da = 0.01) {
  assigned_modifications <- as.character(assigned_modifications %||% NA_character_)
  peptide_sequence <- as.character(peptide_sequence %||% NA_character_)
  if (length(assigned_modifications) != 1L || is.na(assigned_modifications) || !nzchar(assigned_modifications)) {
    return(data.table::data.table())
  }

  tokens <- trimws(strsplit(assigned_modifications, ",", fixed = TRUE)[[1]])
  tokens <- tokens[nzchar(tokens)]
  rows <- vector("list", length(tokens))
  token_pattern <- "^(N-term|C-term|([0-9]+)([A-Za-z]))\\((-?[0-9]+(?:\\.[0-9]+)?)\\)$"

  for (i in seq_along(tokens)) {
    token <- tokens[[i]]
    match <- regexec(token_pattern, token, perl = TRUE)
    parts <- regmatches(token, match)[[1]]
    if (length(parts) < 2) {
      rows[[i]] <- data.table::data.table(
        modification_source_value = token,
        modification_name = "unparsed_fragpipe_modification",
        modification_accession = NA_character_,
        unimod_id = NA_character_,
        observed_mass_shift = NA_real_,
        modification_mass = NA_real_,
        modification_average_mass = NA_real_,
        modification_definition = NA_character_,
        modified_residue = NA_character_,
        peptide_position = NA_real_,
        localization_confidence = "unparsed",
        localization_source = "fragpipe_assigned_modifications",
        ptm_parse_status = "unparsed",
        ptm_parse_warning = paste0("Could not parse FragPipe Assigned Modifications token: ", token)
      )
      next
    }

    site <- parts[[2]]
    peptide_position <- if (identical(site, "N-term")) {
      1
    } else if (identical(site, "C-term")) {
      nchar(peptide_sequence)
    } else {
      suppressWarnings(as.numeric(parts[[3]]))
    }
    residue <- if (identical(site, "N-term") || identical(site, "C-term")) {
      site
    } else {
      parts[[4]]
    }
    observed_mass <- suppressWarnings(as.numeric(parts[[5]]))
    hit <- match_unimod_by_mass(observed_mass, unimod_lookup, tolerance_da = mass_tolerance_da)
    fallback_name <- infer_ptm_name_from_mass(observed_mass)
    values <- unimod_hit_to_values(hit, observed_mass = observed_mass, fallback_name = fallback_name)

    rows[[i]] <- data.table::data.table(
      modification_source_value = token,
      modification_name = values$modification_name,
      modification_accession = values$modification_accession,
      unimod_id = values$unimod_id,
      observed_mass_shift = observed_mass,
      modification_mass = values$modification_mass,
      modification_average_mass = values$modification_average_mass,
      modification_definition = values$modification_definition,
      modified_residue = residue,
      peptide_position = as.numeric(peptide_position),
      localization_confidence = "assigned_modifications_position",
      localization_source = "fragpipe_assigned_modifications",
      ptm_parse_status = ifelse(is.na(values$unimod_id), "parsed_mass_unmatched", "parsed_mass_matched_unimod"),
      ptm_parse_warning = values$warning
    )
  }

  data.table::rbindlist(rows, fill = TRUE)
}

standardize_ptm_table <- function(ptm_dt) {
  required <- names(empty_ptm_table())
  if (is.null(ptm_dt) || nrow(ptm_dt) < 1) {
    return(empty_ptm_table())
  }
  dt <- data.table::as.data.table(ptm_dt)
  for (col in setdiff(required, names(dt))) {
    dt[, (col) := NA]
  }
  dt[, required, with = FALSE]
}

extract_fragpipe_ptms <- function(search_dt, cfg = list()) {
  original_n <- nrow(data.table::as.data.table(search_dt))
  dt <- collapse_search_for_ptm_parsing(search_dt)
  if (!"assigned_modifications" %in% names(dt)) {
    return(empty_ptm_table())
  }
  dt <- dt[!is.na(assigned_modifications) & nzchar(assigned_modifications)]
  unimod_lookup <- load_unimod_lookup(cfg)
  mass_tolerance_da <- suppressWarnings(as.numeric((cfg$ptm_annotation %||% list())$mass_tolerance_da %||% 0.01))
  if (!is.finite(mass_tolerance_da)) {
    mass_tolerance_da <- 0.01
  }

  msg <- paste0(
    "Parsing FragPipe PTMs from ",
    nrow(dt),
    " peptide-feature rows with Assigned Modifications instead of ",
    original_n,
    " search rows."
  )
  if (exists("log_msg", mode = "function")) {
    log_msg(msg)
  } else {
    message(msg)
  }

  if (nrow(dt) < 1) {
    return(empty_ptm_table())
  }

  peptide_feature_id_v <- as.character(dt[["peptide_feature_id"]])
  peptide_id_v <- as.character(dt[["peptide_id"]])
  peptide_sequence_v <- as.character(dt[["peptide_sequence"]])
  modified_sequence_v <- as.character(dt[["modified_sequence"]])
  protein_id_v <- as.character(dt[["protein_id"]])
  gene_name_v <- as.character(dt[["gene_name"]])
  source_engine_v <- as.character(dt[["source_engine"]])
  raw_file_v <- as.character(dt[["raw_file"]])
  run_name_v <- as.character(dt[["run_name"]])
  raw_fraction_id_v <- as.character(dt[["raw_fraction_id"]])
  standardized_fraction_id_v <- as.character(dt[["standardized_fraction_id"]])
  assigned_modifications_v <- as.character(dt[["assigned_modifications"]])
  peptide_start_v <- suppressWarnings(as.numeric(dt[["peptide_start_in_protein"]]))

  rows <- vector("list", nrow(dt))
  for (i in seq_len(nrow(dt))) {
    parsed <- parse_fragpipe_assigned_modifications(
      assigned_modifications = assigned_modifications_v[[i]],
      peptide_sequence = peptide_sequence_v[[i]],
      unimod_lookup = unimod_lookup,
      mass_tolerance_da = mass_tolerance_da
    )
    if (nrow(parsed) < 1) {
      next
    }
    meta <- data.table::data.table(
      peptide_feature_id = peptide_feature_id_v[[i]],
      peptide_id = peptide_id_v[[i]],
      peptide_sequence = peptide_sequence_v[[i]],
      modified_sequence = modified_sequence_v[[i]],
      protein_id = protein_id_v[[i]],
      gene_name = gene_name_v[[i]],
      source_engine = source_engine_v[[i]],
      raw_file = raw_file_v[[i]],
      run_name = run_name_v[[i]],
      raw_fraction_id = raw_fraction_id_v[[i]],
      standardized_fraction_id = standardized_fraction_id_v[[i]],
      assigned_modifications = assigned_modifications_v[[i]],
      modification_source_value = parsed$modification_source_value
    )
    parsed[, modification_source_value := NULL]
    parsed <- cbind(meta[rep(1L, nrow(parsed))], parsed)
    start_pos <- peptide_start_v[[i]]
    parsed[, protein_position := ifelse(is.finite(start_pos) & is.finite(peptide_position) & peptide_position > 0, start_pos + peptide_position - 1, NA_real_)]
    rows[[i]] <- parsed
  }
  ptms <- standardize_ptm_table(data.table::rbindlist(rows, fill = TRUE))
  done_msg <- paste0("Parsed ", nrow(ptms), " PTM rows from ", data.table::uniqueN(ptms$peptide_feature_id), " peptide features.")
  if (exists("log_msg", mode = "function")) {
    log_msg(done_msg)
  } else {
    message(done_msg)
  }
  ptms
}

parse_diann_ptms_vectorized <- function(dt, unimod_lookup, ignored_unimod_ids = character()) {
  dt <- data.table::as.data.table(dt)
  if (nrow(dt) < 1) return(empty_ptm_table())
  token_pattern <- '(\\[[^\\]]+\\]|\\([^\\)]+\\))'
  match_list <- gregexpr(token_pattern, as.character(dt$modified_sequence), perl = TRUE)
  token_list <- regmatches(as.character(dt$modified_sequence), match_list)
  counts <- lengths(token_list)
  if (sum(counts) < 1) return(empty_ptm_table())
  row_index <- rep.int(seq_len(nrow(dt)), counts)
  raw_tokens <- unlist(token_list, use.names = FALSE)
  starts <- unlist(lapply(match_list, function(x) {
    if (length(x) < 1 || identical(x[[1]], -1L)) integer() else as.integer(x)
  }), use.names = FALSE)
  tokens <- gsub('^\\[|\\]$|^\\(|\\)$', '', raw_tokens)
  unimod_id <- infer_unimod_id(tokens)
  keep <- is.na(unimod_id) | !as.character(unimod_id) %in% ignored_unimod_ids
  row_index <- row_index[keep]
  raw_tokens <- raw_tokens[keep]
  tokens <- tokens[keep]
  starts <- starts[keep]
  unimod_id <- unimod_id[keep]
  if (length(row_index) < 1) return(empty_ptm_table())

  modified_sequence <- as.character(dt$modified_sequence[row_index])
  peptide_sequence <- as.character(dt$peptide_sequence[row_index])
  prefixes <- substring(modified_sequence, 1L, pmax(0L, starts - 1L))
  prefix_no_mods <- gsub(token_pattern, '', prefixes, perl = TRUE)
  peptide_position <- nchar(gsub('[^A-Za-z]', '', prefix_no_mods))
  token_lower <- tolower(tokens)
  explicit_n_term <- grepl('(^|[^a-z])n[-_ ]?term([^a-z]|$)|^nterm:', token_lower, perl = TRUE)
  explicit_c_term <- grepl('(^|[^a-z])c[-_ ]?term([^a-z]|$)|^cterm:', token_lower, perl = TRUE)
  peptide_position[explicit_n_term] <- 1
  peptide_position[explicit_c_term] <- nchar(peptide_sequence[explicit_c_term])
  modified_residue <- ifelse(
    peptide_position > 0,
    substring(peptide_sequence, peptide_position, peptide_position),
    'N-term'
  )
  modified_residue[explicit_n_term] <- 'N-term'
  modified_residue[explicit_c_term] <- 'C-term'

  lookup <- standardize_unimod_lookup(unimod_lookup)
  modification_name <- infer_ptm_name(tokens)
  known_unimod_ids <- c(
    Acetyl = '1',
    Phospho = '21',
    Oxidation = '35',
    Carbamidomethyl = '4',
    Deamidated = '7',
    Formyl = '122'
  )
  inferred_ids <- unname(known_unimod_ids[modification_name])
  use_inferred_id <- is.na(unimod_id) & !is.na(inferred_ids)
  unimod_id[use_inferred_id] <- inferred_ids[use_inferred_id]
  lookup_index <- match(as.character(unimod_id), as.character(lookup$unimod_id))
  has_lookup <- !is.na(lookup_index)
  modification_name[has_lookup] <- as.character(lookup$modification_name[lookup_index[has_lookup]])
  observed_mass_shift <- rep(NA_real_, length(tokens))
  mass_match <- regexpr('[+-]?\\d+\\.\\d+', tokens, perl = TRUE)
  has_mass <- mass_match > 0
  if (any(has_mass)) {
    observed_mass_shift[has_mass] <- suppressWarnings(as.numeric(regmatches(tokens[has_mass], mass_match[has_mass])))
  }
  modification_mass <- rep(NA_real_, length(tokens))
  modification_average_mass <- rep(NA_real_, length(tokens))
  modification_definition <- rep(NA_character_, length(tokens))
  modification_mass[has_lookup] <- suppressWarnings(as.numeric(lookup$monoisotopic_mass[lookup_index[has_lookup]]))
  modification_average_mass[has_lookup] <- suppressWarnings(as.numeric(lookup$average_mass[lookup_index[has_lookup]]))
  modification_definition[has_lookup] <- as.character(lookup$modification_definition[lookup_index[has_lookup]])
  ptm_parse_warning <- ifelse(
    is.na(unimod_id),
    paste0('No UniMod accession parsed from modified-sequence token: ', tokens),
    ifelse(has_lookup, NA_character_, paste0('UniMod accession was parsed but not found in lookup: ', unimod_id))
  )
  peptide_start <- suppressWarnings(as.numeric(dt$peptide_start_in_protein[row_index]))

  standardize_ptm_table(data.table::data.table(
    peptide_feature_id = as.character(dt$peptide_feature_id[row_index]),
    peptide_id = as.character(dt$peptide_id[row_index]),
    peptide_sequence = peptide_sequence,
    modified_sequence = modified_sequence,
    protein_id = as.character(dt$protein_id[row_index]),
    gene_name = as.character(dt$gene_name[row_index]),
    source_engine = as.character(dt$source_engine[row_index]),
    raw_file = as.character(dt$raw_file[row_index]),
    run_name = as.character(dt$run_name[row_index]),
    raw_fraction_id = as.character(dt$raw_fraction_id[row_index]),
    standardized_fraction_id = as.character(dt$standardized_fraction_id[row_index]),
    assigned_modifications = as.character(dt$assigned_modifications[row_index]),
    modification_source_value = raw_tokens,
    modification_name = modification_name,
    modification_accession = ifelse(is.na(unimod_id), NA_character_, paste0('UniMod:', unimod_id)),
    unimod_id = as.character(unimod_id),
    observed_mass_shift = observed_mass_shift,
    modification_mass = modification_mass,
    modification_average_mass = modification_average_mass,
    modification_definition = modification_definition,
    modified_residue = modified_residue,
    peptide_position = as.numeric(peptide_position),
    protein_position = ifelse(is.finite(peptide_start) & peptide_position > 0, peptide_start + peptide_position - 1, NA_real_),
    localization_confidence = ifelse(
      explicit_n_term | explicit_c_term,
      'explicit_terminal_label',
      'sequence_derived_ambiguous'
    ),
    localization_source = ifelse(
      explicit_n_term | explicit_c_term,
      'modified_sequence_terminal_label',
      'modified_sequence_parser'
    ),
    ptm_parse_status = 'parsed',
    ptm_parse_warning = ptm_parse_warning
  ))
}

extract_diann_ptms <- function(search_dt, cfg = list()) {
  original_n <- nrow(data.table::as.data.table(search_dt))
  dt <- collapse_search_for_ptm_parsing(search_dt)
  if (!"modified_sequence" %in% names(dt)) {
    return(empty_ptm_table())
  }
  modification_pattern <- "(?i)(unimod:\\d+|\\[[^\\]]+\\]|\\([^\\)]+\\))"
  ignored_unimod_ids <- as.character(unlist((cfg$ptm_annotation %||% list())$ignore_unimod_ids %||% character(), use.names = FALSE))
  modified_for_filter <- as.character(dt$modified_sequence)
  for (unimod_id in ignored_unimod_ids) {
    modified_for_filter <- gsub(
      paste0('(?i)\\(unimod:', unimod_id, '\\)|\\[unimod:', unimod_id, '\\]'),
      '',
      modified_for_filter,
      perl = TRUE
    )
  }
  dt <- dt[grepl(modification_pattern, modified_for_filter, perl = TRUE)]
  unimod_lookup <- load_unimod_lookup(cfg)
  source_engines <- unique(na.omit(as.character(dt$source_engine)))
  parser_label <- if (any(grepl('dia[-_ ]?nn|diann', source_engines, ignore.case = TRUE))) {
    'DIA-NN'
  } else {
    'modified-sequence'
  }

  msg <- paste0(
    "Parsing ", parser_label, " PTMs from ",
    nrow(dt),
    " modified peptide-feature rows instead of ",
    original_n,
    " search rows."
  )
  if (exists("log_msg", mode = "function")) {
    log_msg(msg)
  } else {
    message(msg)
  }

  if (nrow(dt) < 1) {
    return(empty_ptm_table())
  }

  ptms <- parse_diann_ptms_vectorized(
    dt,
    unimod_lookup = unimod_lookup,
    ignored_unimod_ids = ignored_unimod_ids
  )
  done_msg <- paste0(
    "Parsed ", nrow(ptms), " ", parser_label, " PTM rows from ",
    data.table::uniqueN(ptms$peptide_feature_id), " peptide features."
  )
  if (exists("log_msg", mode = "function")) {
    log_msg(done_msg)
  } else {
    message(done_msg)
  }
  ptms
}

parse_unimod_modifications <- function(modified_sequence) {
  parse_modified_sequence_ptms(modified_sequence)
}

extract_search_ptms <- function(search_dt, cfg = list()) {
  ptm_cfg <- cfg$ptm_annotation %||% list()
  if (!isTRUE(ptm_cfg$enabled %||% TRUE)) {
    return(list(ptms = empty_ptm_table(), summary = summarize_ptm_annotation(empty_ptm_table())))
  }
  dt <- data.table::as.data.table(search_dt)
  engine <- unique(na.omit(as.character(dt$source_engine %||% character())))
  if (length(engine) < 1) {
    engine <- get_prepare_input_mode(cfg) %||% "unknown"
  }
  assigned_values <- if ('assigned_modifications' %in% names(dt)) {
    as.character(dt[['assigned_modifications']])
  } else {
    character()
  }
  has_assigned_modifications <- any(!is.na(assigned_values) & nzchar(assigned_values))
  modified_values <- if ('modified_sequence' %in% names(dt)) {
    as.character(dt[['modified_sequence']])
  } else {
    character()
  }
  has_modified_sequence_tokens <- any(
    !is.na(modified_values) &
      grepl('(\\[[^\\]]+\\]|\\([^\\)]+\\))', modified_values, perl = TRUE)
  )
  use_modified_sequence_parser <-
    any(grepl('dia[-_ ]?nn|diann', engine, ignore.case = TRUE)) ||
    (!has_assigned_modifications && has_modified_sequence_tokens)
  parser <- if (isTRUE(use_modified_sequence_parser)) extract_diann_ptms else extract_fragpipe_ptms
  ptms <- parser(dt, cfg = cfg)
  list(ptms = ptms, summary = summarize_ptm_annotation(ptms))
}

summarize_ptm_annotation <- function(ptm_dt) {
  dt <- standardize_ptm_table(ptm_dt)
  if (nrow(dt) < 1) {
    return(data.table::data.table(
      metric = c("n_ptm_rows", "n_modified_peptide_features", "n_formylation", "n_oxidation", "n_phosphorylation", "n_acetylation"),
      value = c(0, 0, 0, 0, 0, 0)
    ))
  }
  data.table::data.table(
    metric = c("n_ptm_rows", "n_modified_peptide_features", "n_formylation", "n_oxidation", "n_phosphorylation", "n_acetylation"),
    value = c(
      nrow(dt),
      data.table::uniqueN(dt$peptide_feature_id),
      sum(grepl("formyl", dt$modification_name, ignore.case = TRUE), na.rm = TRUE),
      sum(grepl("oxid", dt$modification_name, ignore.case = TRUE), na.rm = TRUE),
      sum(grepl("phosph", dt$modification_name, ignore.case = TRUE), na.rm = TRUE),
      sum(grepl("acetyl", dt$modification_name, ignore.case = TRUE), na.rm = TRUE)
    )
  )
}

join_ptms_to_peptides <- function(peptide_dt, ptm_dt) {
  pep <- data.table::copy(data.table::as.data.table(peptide_dt))
  ptm <- standardize_ptm_table(ptm_dt)
  summary_cols <- c(
    "identified_ptm_count", "identified_ptm_summary", "identified_unimod_ids",
    "has_identified_ptm", "has_formylation", "has_oxidation",
    "has_phosphorylation", "has_acetylation", "ptm_annotation_warning"
  )
  pep[, (intersect(summary_cols, names(pep))) := NULL]
  if (nrow(ptm) < 1) {
    pep[, identified_ptm_count := 0L]
    pep[, identified_ptm_summary := NA_character_]
    pep[, identified_unimod_ids := NA_character_]
    pep[, has_identified_ptm := FALSE]
    pep[, has_formylation := FALSE]
    pep[, has_oxidation := FALSE]
    pep[, has_phosphorylation := FALSE]
    pep[, has_acetylation := FALSE]
    pep[, ptm_annotation_warning := NA_character_]
    return(pep[])
  }
  key_col <- if ("peptide_feature_id" %in% names(pep)) "peptide_feature_id" else "peptide_id"
  ptm_summary <- ptm[, .(
    identified_ptm_count = .N,
    identified_ptm_summary = paste(unique(na.omit(modification_name)), collapse = "; "),
    identified_unimod_ids = paste(unique(na.omit(unimod_id)), collapse = "; "),
    has_identified_ptm = TRUE,
    has_formylation = any(grepl("formyl", modification_name, ignore.case = TRUE), na.rm = TRUE),
    has_oxidation = any(grepl("oxid", modification_name, ignore.case = TRUE), na.rm = TRUE),
    has_phosphorylation = any(grepl("phosph", modification_name, ignore.case = TRUE), na.rm = TRUE),
    has_acetylation = any(grepl("acetyl", modification_name, ignore.case = TRUE), na.rm = TRUE),
    ptm_annotation_warning = paste(unique(na.omit(ptm_parse_warning)), collapse = "; ")
  ), by = key_col]
  pep <- merge(pep, ptm_summary, by = key_col, all.x = TRUE, sort = FALSE)
  pep[is.na(identified_ptm_count), identified_ptm_count := 0L]
  pep[is.na(has_identified_ptm), has_identified_ptm := FALSE]
  pep[is.na(has_formylation), has_formylation := FALSE]
  pep[is.na(has_oxidation), has_oxidation := FALSE]
  pep[is.na(has_phosphorylation), has_phosphorylation := FALSE]
  pep[is.na(has_acetylation), has_acetylation := FALSE]
  pep[]
}

validate_ptm_annotation_contract <- function(ptm_dt) {
  missing <- setdiff(names(empty_ptm_table()), names(data.table::as.data.table(ptm_dt)))
  if (length(missing) > 0) {
    stop("PTM annotation table is missing columns: ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

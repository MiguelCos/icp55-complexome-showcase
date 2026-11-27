terminer_annotation_columns <- function() {
  c(
    "termini_annotation_status",
    "cleavage_specificity_class",
    "is_semi_specific",
    "semi_specific_side",
    "peptide_start_in_protein",
    "peptide_end_in_protein",
    "n_terminal_context",
    "c_terminal_context",
    "inferred_neo_n_terminus",
    "inferred_neo_c_terminus",
    "terminer_version",
    "terminer_annotation_run_id",
    "terminer_feature_type",
    "terminer_signal_peptide_overlap",
    "terminer_transit_peptide_overlap",
    "terminer_propeptide_overlap",
    "terminer_formylation_context",
    "known_processing_feature_match",
    "processing_feature_source",
    "protein_feature_context",
    "ptm_summary",
    "modification_class",
    "annotation_warnings"
  )
}

empty_terminer_annotation_values <- function(n, status = "not_run", warning = NA_character_) {
  data.table::data.table(
    termini_annotation_status = rep(status, n),
    cleavage_specificity_class = rep("unknown", n),
    is_semi_specific = rep(NA, n),
    semi_specific_side = rep("unknown", n),
    peptide_start_in_protein = rep(NA_real_, n),
    peptide_end_in_protein = rep(NA_real_, n),
    n_terminal_context = rep(NA_character_, n),
    c_terminal_context = rep(NA_character_, n),
    inferred_neo_n_terminus = rep(NA, n),
    inferred_neo_c_terminus = rep(NA, n),
    terminer_version = rep(NA_character_, n),
    terminer_annotation_run_id = rep(NA_character_, n),
    terminer_feature_type = rep(NA_character_, n),
    terminer_signal_peptide_overlap = rep(NA, n),
    terminer_transit_peptide_overlap = rep(NA, n),
    terminer_propeptide_overlap = rep(NA, n),
    terminer_formylation_context = rep(NA_character_, n),
    known_processing_feature_match = rep(NA_character_, n),
    processing_feature_source = rep(NA_character_, n),
    protein_feature_context = rep(NA_character_, n),
    ptm_summary = rep(NA_character_, n),
    modification_class = rep(NA_character_, n),
    annotation_warnings = rep(warning, n)
  )
}

terminer_install_message <- function() {
  paste(
    "Install TermineR manually, for example:",
    "if (!requireNamespace('remotes', quietly = TRUE)) install.packages('remotes');",
    "remotes::install_github('MiguelCos/TermineR')"
  )
}

check_or_install_terminer <- function(cfg) {
  semi_cfg <- cfg$semi_specific_annotation %||% list()
  install_cfg <- semi_cfg$terminer_install %||% cfg$terminer_install %||% list()
  reinstall <- isTRUE(semi_cfg$reinstall_terminer %||% FALSE)
  method <- tolower(as.character(install_cfg$method %||% "none"))

  if (isTRUE(reinstall)) {
    if (identical(method, "local")) {
      local_path <- install_cfg$local_path %||% NULL
      if (is.null(local_path) || !nzchar(local_path)) {
        stop("semi_specific_annotation.reinstall_terminer is true, but terminer_install.local_path is not set.")
      }
      local_path <- resolve_path_value(local_path, cfg$root_dir)
      if (!dir.exists(local_path)) {
        stop("Configured TermineR local path does not exist: ", local_path)
      }
      if (!requireNamespace("remotes", quietly = TRUE)) {
        stop("Package `remotes` is required to install TermineR from a local path. Run: install.packages('remotes')")
      }
      remotes::install_local(local_path, upgrade = "never", dependencies = TRUE)
    } else if (identical(method, "github")) {
      repo <- install_cfg$github_repo %||% "MiguelCos/TermineR"
      if (!requireNamespace("remotes", quietly = TRUE)) {
        stop("Package `remotes` is required to install TermineR from GitHub. Run: install.packages('remotes')")
      }
      remotes::install_github(repo, upgrade = "never", dependencies = TRUE)
    } else if (!identical(method, "none")) {
      stop("Unsupported terminer_install.method: ", method)
    } else {
      stop(
        "semi_specific_annotation.reinstall_terminer is true, but terminer_install.method is `none`. ",
        "Set method to `local` or `github`, or set reinstall_terminer: false. ",
        terminer_install_message()
      )
    }
  }

  if (!requireNamespace("TermineR", quietly = TRUE)) {
    stop(
      "semi_specific_annotation.enabled is true, but package `TermineR` is not installed or not loadable. ",
      terminer_install_message(),
      " Alternatively set semi_specific_annotation.enabled: false, or set allow_missing_terminer: true for placeholder columns."
    )
  }

  list(
    package = "TermineR",
    version = as.character(utils::packageVersion("TermineR")),
    install_method = method,
    reinstall_requested = reinstall,
    source = install_cfg$github_repo %||% install_cfg$local_path %||% NA_character_
  )
}

terminer_enzyme_defaults <- function(enzyme = "trypsin") {
  enzyme <- tolower(as.character(enzyme %||% "trypsin"))

  if (enzyme %in% c("trypsin", "trypsin/p", "lys-c/trypsin")) {
    return(list(sense = "C", specificity = "K|R"))
  }

  if (enzyme %in% c("lysc", "lys-c")) {
    return(list(sense = "C", specificity = "K"))
  }

  if (enzyme %in% c("argc", "arg-c")) {
    return(list(sense = "C", specificity = "R"))
  }

  list(sense = "C", specificity = "K|R")
}

infer_nterm_modification <- function(modified_sequence, assigned_modifications = NA_character_) {
  modified_sequence <- as.character(modified_sequence)
  assigned_modifications <- as.character(assigned_modifications)
  modified_lower <- tolower(modified_sequence)
  assigned_lower <- tolower(assigned_modifications)
  combined <- paste(modified_lower, assigned_lower, sep = " ")

  out <- rep("n", length(combined))

  has_nterm_evidence <- grepl("n-term|^n\\[", assigned_lower) | grepl("^n\\[", modified_lower)
  out[has_nterm_evidence & grepl("acetyl|42\\.0106|42\\.011", combined)] <- "Acetyl"
  out[has_nterm_evidence & grepl("dimethyl|28\\.031|36\\.075|34\\.063", combined)] <- "Dimethyl"
  out[has_nterm_evidence & grepl("formyl|27\\.994|27\\.995|^n\\[29\\]", combined)] <- "Formyl"
  out[has_nterm_evidence & grepl("tmt|229\\.16|304\\.20|304\\.207", assigned_lower)] <- "TMT"
  out
}

terminer_feature_input_from_search <- function(search_dt) {
  dt <- data.table::copy(search_dt)

  required <- c("peptide_feature_id", "protein_id", "peptide_id", "peptide_sequence")
  missing_cols <- setdiff(required, names(dt))
  if (length(missing_cols) > 0) {
    stop("Cannot build TermineR input; missing columns: ", paste(missing_cols, collapse = ", "))
  }

  if (!"modified_sequence" %in% names(dt)) {
    dt[, modified_sequence := peptide_id]
  }
  if (!"assigned_modifications" %in% names(dt)) {
    dt[, assigned_modifications := NA_character_]
  }

  feature_dt <- unique(
    dt[, .(
      peptide_feature_id,
      protein = normalize_protein_id(protein_id),
      peptide = strip_peptide_modifications(peptide_sequence),
      modified_sequence = as.character(modified_sequence),
      peptide_id = as.character(peptide_id),
      assigned_modifications = as.character(assigned_modifications)
    )],
    by = "peptide_feature_id"
  )

  feature_dt[, nterm_modif := infer_nterm_modification(modified_sequence, assigned_modifications)]
  feature_dt[, nterm_modif_peptide := paste(nterm_modif, peptide, protein, sep = "_")]
  feature_dt <- feature_dt[!is.na(protein) & nzchar(protein) & !is.na(peptide) & nzchar(peptide)]

  data.table::setcolorder(
    feature_dt,
    c("nterm_modif_peptide", "nterm_modif", "peptide", "protein", "peptide_feature_id", "peptide_id", "modified_sequence", "assigned_modifications")
  )
  feature_dt[]
}

minimal_terminer_annotation_input <- function(terminer_input) {
  dt <- data.table::as.data.table(terminer_input)
  required <- c("nterm_modif", "peptide", "protein")
  missing_cols <- setdiff(required, names(dt))
  if (length(missing_cols) > 0) {
    stop("Cannot build minimal TermineR annotation input; missing columns: ", paste(missing_cols, collapse = ", "))
  }

  if (!"nterm_modif_peptide" %in% names(dt)) {
    dt[, nterm_modif_peptide := paste(nterm_modif, peptide, protein, sep = "_")]
  }

  minimal <- unique(dt[, .(
    nterm_modif_peptide = as.character(nterm_modif_peptide),
    nterm_modif = as.character(nterm_modif),
    peptide = as.character(peptide),
    protein = as.character(protein)
  )])
  minimal <- minimal[!is.na(protein) & nzchar(protein) & !is.na(peptide) & nzchar(peptide)]
  minimal[]
}

run_terminer_annotation <- function(terminer_input, cfg) {
  semi_cfg <- cfg$semi_specific_annotation %||% list()
  enzyme_defaults <- terminer_enzyme_defaults(semi_cfg$enzyme %||% "trypsin")
  sense <- semi_cfg$sense %||% semi_cfg$sense_protease %||% enzyme_defaults$sense
  specificity <- semi_cfg$specificity %||% semi_cfg$specificity_protease %||% enzyme_defaults$specificity
  organism <- semi_cfg$organism %||% semi_cfg$organism_annotation %||% cfg$project$organism %||% cfg$project$species %||% NULL
  fasta_file <- cfg$paths$fasta_file %||% cfg$input$files$fasta %||% NULL

  if (is.null(fasta_file) || !file.exists(fasta_file)) {
    stop("TermineR annotation requires a FASTA file at paths.fasta_file or input.files.fasta.")
  }

  dependency <- attr(terminer_input, "terminer_dependency", exact = TRUE) %||% check_or_install_terminer(cfg)
  annotation_input <- minimal_terminer_annotation_input(terminer_input)

  msg <- paste0(
    "Submitting minimal TermineR annotation input: ",
    nrow(annotation_input),
    " rows from ",
    nrow(terminer_input),
    " peptide features."
  )
  if (exists("log_msg", mode = "function")) {
    log_msg(msg)
  } else {
    message(msg)
  }

  annotate_fun <- getExportedValue("TermineR", "annotate_neo_termini")
  annotated <- annotate_fun(
    peptides_df = as.data.frame(annotation_input),
    fasta_location = fasta_file,
    sense = sense,
    specificity = specificity,
    organism = organism,
    pssm_prediction = isTRUE(semi_cfg$pssm_prediction %||% FALSE),
    pssm_protease_ids = semi_cfg$pssm_protease_ids %||% NULL,
    pssm_top_n = semi_cfg$pssm_top_n %||% 5
  )

  annotated <- data.table::as.data.table(annotated)
  attr(annotated, "terminer_dependency") <- dependency
  attr(annotated, "terminer_input_rows") <- nrow(terminer_input)
  attr(annotated, "terminer_minimal_input_rows") <- nrow(annotation_input)
  annotated
}

first_existing_column <- function(dt, candidates, default = NA) {
  hit <- candidates[candidates %in% names(dt)][1]
  if (is.na(hit) || is.null(hit)) {
    return(rep(default, nrow(dt)))
  }
  dt[[hit]]
}

map_specificity_side <- function(specificity) {
  specificity <- as.character(specificity)
  out <- rep("unknown", length(specificity))
  out[grepl("semi_Nterm|semi_N|Nterm", specificity, ignore.case = TRUE)] <- "N_terminal"
  out[grepl("semi_Cterm|semi_C|Cterm", specificity, ignore.case = TRUE)] <- "C_terminal"
  out[grepl("^specific$|fully", specificity, ignore.case = TRUE)] <- "none"
  out
}

map_terminer_output_to_trace_annotation <- function(annotated_dt, original_input) {
  ann <- data.table::as.data.table(annotated_dt)
  original <- data.table::as.data.table(original_input)

  if (!"nterm_modif_peptide" %in% names(original)) {
    original[, nterm_modif_peptide := paste(nterm_modif, peptide, protein, sep = "_")]
  }
  if (!"nterm_modif_peptide" %in% names(ann) && all(c("nterm_modif", "peptide", "protein") %in% names(ann))) {
    ann[, nterm_modif_peptide := paste(nterm_modif, peptide, protein, sep = "_")]
  }

  original_feature_map <- unique(
    original[, .(
      nterm_modif_peptide,
      peptide_feature_id,
      nterm_modif,
      peptide,
      protein,
      nterm_modif_input = nterm_modif,
      modified_sequence_input = modified_sequence,
      assigned_modifications_input = assigned_modifications
    )],
    by = "peptide_feature_id"
  )

  if ("peptide_feature_id" %in% names(ann)) {
    ann <- merge(
      ann,
      original_feature_map[, .(
        peptide_feature_id,
        nterm_modif_peptide_input = nterm_modif_peptide,
        nterm_modif_input,
        modified_sequence_input,
        assigned_modifications_input
      )],
      by = "peptide_feature_id",
      all.x = TRUE,
      sort = FALSE
    )
  } else if (all(c("nterm_modif", "peptide", "protein") %in% names(ann))) {
    ann <- merge(
      ann,
      original_feature_map,
      by = c("nterm_modif", "peptide", "protein"),
      all.x = TRUE,
      sort = FALSE,
      allow.cartesian = TRUE
    )
  } else if ("nterm_modif_peptide" %in% names(ann)) {
    ann <- merge(
      ann,
      original_feature_map,
      by = "nterm_modif_peptide",
      all.x = TRUE,
      sort = FALSE,
      allow.cartesian = TRUE
    )
  } else {
    stop("Cannot map TermineR output back to peptide features; output lacks peptide_feature_id or annotation key columns.")
  }

  if (!"nterm_modif_input" %in% names(ann) && "nterm_modif" %in% names(ann)) {
    ann[, nterm_modif_input := nterm_modif]
  }
  if (!"modified_sequence_input" %in% names(ann)) {
    ann[, modified_sequence_input := NA_character_]
  }
  if (!"assigned_modifications_input" %in% names(ann)) {
    ann[, assigned_modifications_input := NA_character_]
  }

  specificity <- as.character(first_existing_column(ann, c("specificity", "cleavage_specificity"), default = NA_character_))
  peptide_start <- suppressWarnings(as.numeric(first_existing_column(ann, c("peptide_start", "start_position", "PeptidePositionStart"), default = NA_real_)))
  peptide_end <- suppressWarnings(as.numeric(first_existing_column(ann, c("peptide_end", "end_position", "PeptidePositionEnd"), default = NA_real_)))
  neo_status <- as.character(first_existing_column(ann, c("neo_termini_status", "neo_termini", "termini_status"), default = NA_character_))
  semi_side <- map_specificity_side(specificity)

  out <- data.table::data.table(
    peptide_feature_id = as.character(ann$peptide_feature_id),
    termini_annotation_status = data.table::fifelse(!is.na(peptide_start), "terminer_annotated", "terminer_unmapped"),
    cleavage_specificity_class = specificity,
    is_semi_specific = grepl("semi", specificity, ignore.case = TRUE),
    semi_specific_side = semi_side,
    peptide_start_in_protein = peptide_start,
    peptide_end_in_protein = peptide_end,
    n_terminal_context = as.character(first_existing_column(ann, c("aa_before", "prev_aa", "nterm", "cleavage_sequence"), default = NA_character_)),
    c_terminal_context = as.character(first_existing_column(ann, c("aa_after", "next_aa", "last_aa", "cleavage_sequence"), default = NA_character_)),
    inferred_neo_n_terminus = grepl("neo", neo_status, ignore.case = TRUE) & semi_side == "N_terminal",
    inferred_neo_c_terminus = grepl("neo", neo_status, ignore.case = TRUE) & semi_side == "C_terminal",
    terminer_version = as.character(utils::packageVersion("TermineR")),
    terminer_annotation_run_id = paste0("terminer_", format(Sys.time(), "%Y%m%d%H%M%S")),
    terminer_feature_type = as.character(first_existing_column(ann, c("terminer_feature_type", "processing_type", "uniprot_processing_type", "processing_type_targetp"), default = NA_character_)),
    terminer_signal_peptide_overlap = as.logical(first_existing_column(ann, c("signal_peptide_overlap", "terminer_signal_peptide_overlap"), default = NA)),
    terminer_transit_peptide_overlap = as.logical(first_existing_column(ann, c("transit_peptide_overlap", "terminer_transit_peptide_overlap"), default = NA)),
    terminer_propeptide_overlap = as.logical(first_existing_column(ann, c("propeptide_overlap", "terminer_propeptide_overlap"), default = NA)),
    terminer_formylation_context = as.character(first_existing_column(ann, c("formylation_context", "terminer_formylation_context"), default = NA_character_)),
    known_processing_feature_match = as.character(first_existing_column(ann, c("matches_p1_prime", "targetp_matches_p1_prime", "uniprot_processing_type"), default = NA_character_)),
    processing_feature_source = as.character(first_existing_column(ann, c("source_processing_annotation", "processing_type_targetp", "processing_type_terminer"), default = NA_character_)),
    protein_feature_context = as.character(first_existing_column(ann, c("processing_type", "uniprot_processing_type", "protein_length"), default = NA_character_)),
    ptm_summary = as.character(first_existing_column(ann, c("nterm_modif", "modification_class", "nterm_modif_input", "modified_sequence", "modified_sequence_input"), default = NA_character_)),
    modification_class = as.character(first_existing_column(ann, c("nterm_modif", "modification_class", "nterm_modif_input"), default = NA_character_)),
    annotation_warnings = NA_character_
  )

  extra_cols <- setdiff(names(ann), names(out))
  extra_cols <- extra_cols[extra_cols != "peptide_feature_id"]
  if (length(extra_cols) > 0) {
    extra <- ann[, c("peptide_feature_id", extra_cols), with = FALSE]
    data.table::setnames(extra, old = extra_cols, new = paste0("terminer_", extra_cols))
    out <- merge(out, extra, by = "peptide_feature_id", all.x = TRUE, sort = FALSE)
  }

  out[]
}

placeholder_terminer_feature_annotation <- function(terminer_input, status, warning) {
  ann <- empty_terminer_annotation_values(nrow(terminer_input), status = status, warning = warning)
  ann[, ptm_summary := terminer_input$nterm_modif]
  ann[, modification_class := terminer_input$nterm_modif]
  ann[, terminer_annotation_run_id := paste0("terminer_placeholder_", format(Sys.time(), "%Y%m%d%H%M%S"))]
  data.table::as.data.table(cbind(terminer_input[, .(peptide_feature_id)], ann))
}

annotate_search_table_with_termini <- function(search_dt, cfg) {
  dt <- data.table::copy(search_dt)
  semi_cfg <- cfg$semi_specific_annotation %||% list()
  terminer_input <- terminer_feature_input_from_search(dt)

  if (!isTRUE(semi_cfg$enabled %||% FALSE)) {
    warning_msg <- "semi-specific annotation disabled in config"
    return(list(
      data = dt,
      terminer_input = terminer_input,
      feature_annotation = placeholder_terminer_feature_annotation(terminer_input, "disabled", warning_msg),
      provenance = list(method = "disabled", used_terminer = FALSE, warning = warning_msg)
    ))
  }

  dependency <- tryCatch(check_or_install_terminer(cfg), error = function(err) err)
  if (inherits(dependency, "error")) {
    if (!isTRUE(semi_cfg$allow_missing_terminer %||% FALSE)) {
      stop(dependency)
    }

    warning_msg <- paste("TermineR unavailable; placeholder annotation columns generated because allow_missing_terminer is true:", conditionMessage(dependency))
    return(list(
      data = dt,
      terminer_input = terminer_input,
      feature_annotation = placeholder_terminer_feature_annotation(terminer_input, "terminer_missing_placeholder", warning_msg),
      provenance = list(
        method = semi_cfg$method %||% "terminer",
        used_terminer = FALSE,
        allow_missing_terminer = TRUE,
        warning = warning_msg
      )
    ))
  }
  attr(terminer_input, "terminer_dependency") <- dependency

  annotated <- tryCatch(
    run_terminer_annotation(terminer_input, cfg),
    error = function(err) {
      if (!isTRUE(semi_cfg$allow_missing_terminer %||% FALSE)) {
        stop(err)
      }
      warning_msg <- paste("TermineR annotation unavailable:", conditionMessage(err))
      return(structure(list(error_message = warning_msg), class = "terminer_annotation_error"))
    }
  )

  if (inherits(annotated, "terminer_annotation_error")) {
    return(list(
      data = dt,
      terminer_input = terminer_input,
      feature_annotation = placeholder_terminer_feature_annotation(terminer_input, "terminer_unavailable_placeholder", annotated$error_message),
      provenance = list(
        method = semi_cfg$method %||% "terminer",
        used_terminer = FALSE,
        allow_missing_terminer = TRUE,
        warning = annotated$error_message
      )
    ))
  }

  feature_annotation <- map_terminer_output_to_trace_annotation(annotated, terminer_input)

  list(
    data = dt,
    terminer_input = terminer_input,
    terminer_output = annotated,
    feature_annotation = feature_annotation,
    provenance = list(
      method = semi_cfg$method %||% "terminer",
      used_terminer = TRUE,
      terminer_version = as.character(utils::packageVersion("TermineR")),
      install_source = (semi_cfg$terminer_install %||% cfg$terminer_install %||% list())$github_repo %||%
        (semi_cfg$terminer_install %||% cfg$terminer_install %||% list())$local_path %||% NA_character_,
      n_features_available_for_mapping = nrow(terminer_input),
      n_minimal_annotation_rows_submitted = attr(annotated, "terminer_minimal_input_rows", exact = TRUE) %||% NA_integer_,
      n_features_annotated = nrow(feature_annotation)
    )
  )
}

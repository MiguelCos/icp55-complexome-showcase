# This stage reads measured peptide rows and completed conventional calls. None
# of its candidates or scores enter the conventional caller or its cache.
cleavage_migration_settings <- function(cfg) {
  settings <- merge_recursive(list(
    enabled = FALSE, paired_replicates = FALSE, numerator = NULL, denominator = NULL, min_reference_sequences = 3L,
    peaks = list(), network = list(), patterns = list(),
    priority = list(min_abs_log2 = 1, min_concordant_pairs = 3L)
  ), cfg$cleavage_migration %||% list())

  settings$numerator <- settings$numerator %||% cfg$differential_abundance$contrast_numerator
  settings$denominator <- settings$denominator %||% cfg$differential_abundance$contrast_denominator

  if (isTRUE(settings$enabled)) {
    contrast <- c(settings$denominator, settings$numerator)
    if (length(contrast) > 0L && (length(contrast) != 2L || anyNA(contrast) || any(!nzchar(contrast)) || anyDuplicated(contrast))) {
      stop("Set both cleavage contrast conditions, or omit both for condition-level evidence.")
    }

    if (!length(contrast)) settings$paired_replicates <- FALSE

    minimum <- settings$min_reference_sequences
    if (length(minimum) != 1L || !is.finite(minimum) || minimum < 1 || minimum != floor(minimum)) {
      stop("min_reference_sequences must be a positive whole number.")
    }

    if (xor(is.null(settings$scientific_run), is.null(settings$evidence_run))) {
      stop("For a frozen replay set both scientific_run and evidence_run. Omit both for a native run.")
    }

    settings$peaks <- semispecific_peak_parameters(settings$peaks)
    settings$network <- semispecific_network_parameters(settings$network)
  }

  settings
}

cleavage_native_inputs <- function(cfg, settings, fasta) {
  normalized <- isTRUE(cfg$normalization$enabled %||% TRUE)
  quant_key <- if (normalized) "normalized_input_long" else "prepared_input_long_post_exclusion"
  required_artifact <- function(key) {
    path <- artifact_file(cfg, key, must_exist = TRUE)
    if (is.null(path)) stop("Cleavage migration requires the completed native artifact: ", key)
    path
  }

  paths <- c(
    quantification = required_artifact(quant_key),
    annotation = required_artifact("trace_annotation_enriched"),
    design = required_artifact("fraction_annotation_post_exclusion"),
    calibration = artifact_file(cfg, "protein_traces_independent"),
    filtered_peaks = file.path(condition_feature_output_dir(cfg), "condition_filtered_proteoform_features.tsv"),
    conventional = file.path(condition_interaction_output_dir(cfg, interaction_cfg(cfg)), "interaction_feature_table.tsv")
  )

  quant <- data.table::as.data.table(readRDS(paths[["quantification"]]))
  intensity_column <- if (normalized) "Intensity_loess" else "Intensity"
  source <- quant[, .(filename, protein_id, peptide_id, Sequence, Intensity = get(intensity_column))]

  # These IDs already reflect any configured analytical pooling. Rejoining
  # individual source intensities here would count the pooled measurements twice.
  peptides <- unique(source[, .(protein_id, peptide_id, sequence = as.character(Sequence))])
  peptides[, source_shared := data.table::uniqueN(protein_id) > 1L, by = sequence]
  peptides[, source_shared := source_shared | data.table::uniqueN(sequence) > 1L, by = peptide_id]

  annotation <- data.table::as.data.table(readRDS(paths[["annotation"]]))
  descriptors <- unique(annotation[, .(protein_id, peptide_id, specificity = cleavage_specificity_class, modified_sequence)])
  if (anyDuplicated(descriptors, by = c("protein_id", "peptide_id"))) {
    stop("Multiple chemical or specificity annotations for one native analysis peptide ID.")
  }
  peptides <- merge(peptides, descriptors, by = c("protein_id", "peptide_id"), all.x = TRUE)
  peptides[, chemistry := proteolytic_chemistry(sequence, modified_sequence)]
  peptides[, `:=`(source_peptide_ids = peptide_id, n_source_peptides = 1L)]

  if (length(peptide_ptm_policy(cfg)$pool)) {
    paths <- c(paths, source_membership = required_artifact("standardized_search_table"))
    search <- data.table::as.data.table(readRDS(paths[["source_membership"]]))
    pooled <- unique(search[, .(protein_id, analysis_peptide_id, peptide_id)])
    membership <- pooled[, .(source_peptide_ids = paste(sort(peptide_id), collapse = ";"),
      n_source_peptides = .N), by = .(protein_id, analysis_peptide_id)]
    peptides[membership, on = .(protein_id, peptide_id = analysis_peptide_id),
      `:=`(source_peptide_ids = i.source_peptide_ids, n_source_peptides = i.n_source_peptides)]
    # A pooled trace cannot certify that adjacent partners shared a single chemistry.
    peptides[n_source_peptides > 1L, chemistry := NA_character_]
  }

  inventory <- proteolytic_fasta_inventory(peptides, fasta)
  support <- proteolytic_source_support(source, data.table::as.data.table(readRDS(paths[["design"]])))
  semispecific_inputs_from_measurements(inventory, support, paths, settings$min_reference_sequences)
}

cleavage_native_membership <- function(paths, lanes) {
  result <- data.table::copy(lanes[, .(protein_id, peptide_id, sample, condition, replicate, n_positive)])
  for (phase in c("prior", "final")) {
    path <- unname(paths[phase])
    available <- length(path) == 1L && !is.na(path) && file.exists(path)
    result[, (paste0(phase, "_available")) := available]
    traces <- if (available) readRDS(path) else list()
    maps <- data.table::rbindlist(lapply(names(traces), function(lane) {
      ann <- data.table::as.data.table(traces[[lane]]$trace_annotation)
      if (!all(c("id", "protein_id", "proteoform_id") %in% names(ann))) return(NULL)
      values <- function(field, default) if (field %in% names(ann)) ann[[field]] else default
      unique(ann[, .(protein_id, peptide_id = as.character(id), sample = lane,
        group_id = as.character(proteoform_id), cluster = as.integer(values("cluster", NA_integer_)),
        n_proteoforms = as.integer(values("n_proteoforms", NA_integer_)),
        relevance_action = as.character(values("proteoform_relevance_action", NA_character_)),
        relevance_reason = as.character(values("proteoform_relevance_reason", NA_character_)))])
    }))
    if (!ncol(maps)) {
      maps <- data.table::data.table(protein_id = character(), peptide_id = character(), sample = character(),
        group_id = character(), cluster = integer(), n_proteoforms = integer(), relevance_action = character(),
        relevance_reason = character())
    }
    keys <- c("protein_id", "peptide_id", "sample")
    fields <- setdiff(names(maps), keys)
    maps[, ambiguous := .N > 1L, by = keys]
    maps[ambiguous == TRUE, (fields) := NA]
    maps <- unique(maps)
    fields <- c(fields, "ambiguous")
    data.table::setnames(maps, fields, paste(phase, fields, sep = "_"))
    result <- merge(result, maps, by = keys, all.x = TRUE)
  }

  result[, group_status := data.table::fcase(
    n_positive == 0L, "no measured lane",
    !prior_available | !final_available, "native membership unavailable",
    prior_ambiguous %in% TRUE | final_ambiguous %in% TRUE, "ambiguous native assignment",
    final_cluster == 100L & final_n_proteoforms > 0L, "outlier",
    !is.na(final_group_id) & final_group_id == protein_id, "parent protein",
    !is.na(final_group_id), "native peptide group",
    prior_cluster == 100L & prior_n_proteoforms > 0L, "outlier excluded from final groups",
    !is.na(prior_group_id), "absent from final group",
    default = "no native group assignment"
  )]
  result[]
}

cleavage_write_tables <- function(tables, directory) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables)) {
    if (is.data.frame(tables[[name]])) {
      data.table::fwrite(tables[[name]], file.path(directory, paste0(name, ".tsv")), sep = "\t", na = "")
    }
  }
}

stage_cleavage_migration <- function(cfg, force = FALSE) {
  settings <- cleavage_migration_settings(cfg)
  if (!isTRUE(settings$enabled)) return(list(enabled = FALSE))

  target <- file.path(cfg$output_dir, "cleavage_migration")
  parent_config <- cfg[intersect(names(cfg), c("root_dir", "paths", "artifacts", "ptm_policy", "normalization",
    "condition_feature_calling", "interaction_scoring", "differential_abundance", "fragpipe", "conversion", "existing_pcp"))]
  stage_sources <- file.path(cfg$main_dir, "support_scripts", c(
    "pipeline/stages/cleavage_migration.R", "pipeline/semispecific_network_inputs.R",
    "science/differential/cleavage_amounts.R", "science/migration_features/cleavage_inventory.R",
    "science/migration_features/cleavage_identification.R",
    "science/migration_features/semispecific_peaks.R", "science/networks/semispecific_network.R",
    "science/networks/semispecific_reference_profiles.R", "science/evidence_qualification/cleavage_feature_evidence.R",
    "pipeline/stages/cleavage_evidence_tables.R"
  ))
  current_hashes <- function(paths) unname(vapply(paths, function(p) digest::digest(file = p, algo = "sha256"), character(1)))
  if (dir.exists(target)) {
    receipt <- file.path(target, "stage_receipt.rds")
    if (!isTRUE(force) && file.exists(receipt)) {
      prior <- readRDS(receipt)
      expected <- c(prior$inputs$file, stage_sources, file.path(target, prior$outputs$file))
      if (identical(settings, prior$settings) && identical(parent_config, prior$parent_config) &&
          !any(file.exists(prior$unavailable_inputs)) && all(file.exists(expected)) &&
          identical(current_hashes(expected), unname(c(prior$inputs$sha256, prior$source_sha256, prior$outputs$sha256)))) {
        return(list(enabled = TRUE, output_dir = target, evidence_dir = file.path(target, "cleavage_evidence"),
          summary = data.table::fread(file.path(target, "stage_summary.tsv"))))
      }
    }
    stop("Existing cleavage migration output has a different or unverified identity; use a fresh run: ", target)
  }

  fasta_path <- cfg$paths$fasta_file
  if (is.null(fasta_path) || !file.exists(fasta_path)) stop("Cleavage migration requires the exact search FASTA.")
  fasta <- Biostrings::readAAStringSet(fasta_path)
  frozen <- !is.null(settings$scientific_run)
  if (frozen) {
    scientific <- normalizePath(resolve_path_value(settings$scientific_run, cfg$root_dir), winslash = "/", mustWork = TRUE)
    evidence <- normalizePath(resolve_path_value(settings$evidence_run, cfg$root_dir), winslash = "/", mustWork = TRUE)
    new_root <- normalizePath(cfg$root_dir, winslash = "/", mustWork = TRUE)
    if (new_root %in% c(scientific, evidence)) stop("Write a frozen replay to a distinct run root.")

    # The evidence inventory was mapped against the scientific parent's search FASTA.
    expected <- data.table::fread(file.path(scientific, "scientific_inputs.tsv"))
    expected <- expected[grepl("[.](fa|fasta|faa)([.]gz)?$", relative_project_path, ignore.case = TRUE)]
    digest <- digest::digest(file = fasta_path, algo = "sha256")
    if (nrow(expected) != 1L || !identical(digest, expected$sha256)) stop("The supplied FASTA does not match the frozen scientific input receipt.")
    inputs <- semispecific_network_inputs(scientific, evidence, settings$min_reference_sequences)

    membership_paths <- c(prior = file.path(scientific, "rds", "tracesList_location.rds"),
      final = file.path(scientific, "rds", "traces_list_pepClusters.rds"))
    id_paths <- c(standardized_search = file.path(scientific, "rds", "standardized_search_table.rds"),
      trace_annotation = file.path(scientific, "rds", "trace_annotation_enriched.rds"),
      parent_recipe = file.path(scientific, "reports", "resolved_pipeline_config.yaml"))
    identification_cfg <- yaml::read_yaml(id_paths[["parent_recipe"]])
    da_file <- file.path(scientific, "data", "output", "differential_abundance", "differential_results_long.tsv")
  } else {
    inputs <- cleavage_native_inputs(cfg, settings, fasta)
    id_paths <- c(standardized_search = artifact_file(cfg, "standardized_search_table", must_exist = TRUE),
      trace_annotation = artifact_file(cfg, "trace_annotation_enriched", must_exist = TRUE))
    identification_cfg <- cfg
    membership_paths <- c(prior = artifact_file(cfg, "peptide_traces"),
      final = artifact_file(cfg, "traces_list_pep_clusters"))
    da_file <- file.path(differential_abundance_cfg(cfg)$output_dir, "differential_results_long.tsv")
  }

  contrast <- c(settings$denominator, settings$numerator)
  inputs$inventory <- cleavage_bond_context(inputs$inventory, fasta)
  rm(fasta)
  if (!all(contrast %in% inputs$design$condition)) stop("Both contrast conditions must occur in the native design.")
  conditions <- if (length(contrast)) contrast else unique(inputs$design$condition)

  # Stage within the same filesystem. An incomplete attempt cannot appear at
  # the final export path and the existing conventional run is never rewritten.
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  pending <- tempfile(".cleavage_migration-", tmpdir = cfg$output_dir)
  if (!dir.create(pending)) stop("Could not create a staging directory.")
  annotation_dir <- file.path(pending, "cleavage")
  dir.create(annotation_dir)
  log_msg("Cleavage migration staging:", pending)

  write_tables <- function(tables, folder) cleavage_write_tables(tables, file.path(pending, folder))
  source_paths <- c(inputs$input_paths, fasta = fasta_path, membership_paths, id_paths)
  source_paths <- c(source_paths, differential = da_file)
  baseline_dir <- dirname(inputs$input_paths[["conventional"]])
  graph_inputs <- file.path(baseline_dir, c("interaction_pair_scores.tsv", "interaction_scoring_summary.tsv",
    "interaction_feature_table.tsv", "interaction_feature_network_nodes.tsv", "interaction_feature_network_edges.tsv",
    "interaction_candidate_complex_edges.tsv", "interaction_candidate_complex_members.tsv", "interaction_candidate_complexes.tsv"))
  source_paths <- c(source_paths, graph_inputs)
  unavailable_inputs <- unique(unname(source_paths[!file.exists(source_paths)]))
  source_manifest <- data.table::data.table(file = unique(unname(source_paths[file.exists(source_paths)])))
  source_manifest[, sha256 := vapply(file, function(p) digest::digest(file = p, algo = "sha256"), character(1))]
  data.table::fwrite(source_manifest, file.path(pending, "inputs.tsv"), sep = "\t")
  yaml::write_yaml(settings, file.path(pending, "settings.yaml"))

  identification <- cleavage_identification(
    inputs$inventory, data.table::as.data.table(readRDS(id_paths[["standardized_search"]])),
    data.table::as.data.table(readRDS(id_paths[["trace_annotation"]])), inputs$design, identification_cfg
  )
  inventory <- identification$inventory
  support <- inputs$support[condition %in% conditions]
  ids <- unique(inventory[, .(protein_id, peptide_id)])
  lanes <- proteolytic_lane_support(support, ids, list(
    min_consecutive_fractions = settings$peaks$min_consecutive,
    min_replicates = settings$peaks$min_replicates,
    min_overlap_fractions = 1L
  ))

  inventory[, digest_compatible_arg := specificity %in% "specific" & start > 1L & n_bond_p1 %in% "R"]
  inventory[, include_arg_singleton := FALSE]
  arg_singletons <- cleavage_arg_singletons(inventory, lanes, settings$patterns)
  inventory[arg_singletons, on = .(protein_id, peptide_id), include_arg_singleton := TRUE]
  pairs <- cleavage_adjacent_pairs(inventory, lanes)
  candidates <- unique(data.table::rbindlist(list(
    inventory[specificity %in% c("semi_Nterm", "semi_Cterm") & globally_unique == TRUE & source_shared == FALSE,
      .(protein_id, peptide_id)],
    inventory[include_arg_singleton == TRUE, .(protein_id, peptide_id)],
    pairs[, .(protein_id, peptide_id = intermediate_id)],
    pairs[, .(protein_id, peptide_id = mature_id)]
  )))

  # Export eligibility for undetected condition/replicate cells as explicit zero
  # counts. Scientific intensities always remain at their measured source values.
  grid <- merge(as.data.frame(candidates), as.data.frame(unique(inputs$design[condition %in% conditions,
    .(sample, condition, replicate)])), by = NULL)
  lanes <- merge(data.table::as.data.table(grid), lanes,
    by = c("protein_id", "peptide_id", "sample", "condition", "replicate"), all.x = TRUE)
  lanes[is.na(n_positive), `:=`(n_positive = 0L, longest_stretch = 0L, support_eligible_lane = FALSE)]

  native_membership <- cleavage_native_membership(membership_paths, lanes)
  refs <- data.table::copy(inventory)
  refs[, reference_eligible := FALSE]
  refs[inputs$reference_peptides[is.na(exclusion)], on = .(protein_id, peptide_id), reference_eligible := TRUE]
  amounts <- cleavage_measured_amounts(candidates, support, refs, pairs, settings, inputs$design)

  write_tables(list(inventory = inventory, identification_confidence = identification$scores,
    lane_support = lanes, pairs = pairs, paired_amounts = amounts,
    native_membership = native_membership, axis = inputs$design), "cleavage")
  saveRDS(support, file.path(annotation_dir, "native_support.rds"), compress = FALSE)

  peak <- semispecific_peak_analysis(inventory, support, inputs$design, settings$numerator, settings$denominator,
    settings$peaks, paired_replicates = settings$paired_replicates)
  write_tables(peak, "peaks")
  write_tables(inputs[setdiff(names(inputs), c("inventory", "support", "input_paths"))], "conventional")

  # Keep all conventional endpoints in their inventory. A site comparison
  # requires physical bounds shared across the lanes of that condition.
  conventional_nodes <- inputs$nodes[condition %in% conditions & is.finite(apex) & is.finite(left) & is.finite(right)]
  conventional_traces <- inputs$traces[conventional_nodes[, .(condition, node_id)], on = .(condition, node_id), nomatch = NULL]
  nodes <- data.table::rbindlist(list(peak$nodes, conventional_nodes), use.names = TRUE, fill = TRUE)
  traces <- data.table::rbindlist(list(peak$traces, conventional_traces), use.names = TRUE, fill = TRUE)
  network <- score_semispecific_network(nodes, traces, inputs$parent_traces[condition %in% conditions], settings$network,
    contrast = if (isTRUE(settings$paired_replicates)) contrast else NULL)
  network$coverage[, conventional_network_available := all(file.exists(c(inputs$input_paths[["filtered_peaks"]],
    inputs$input_paths[["conventional"]])))]
  write_tables(network, "network")

  write_cleavage_evidence_tables(
    migration_dir = pending, annotation_dir = annotation_dir, baseline_dir = baseline_dir,
    output_dir = file.path(pending, "cleavage_evidence"), patterns = settings$patterns,
    contrast = contrast, priority = settings$priority, native_da_file = if (file.exists(da_file)) da_file else NULL,
    native_membership_file = file.path(annotation_dir, "native_membership.tsv")
  )

  counts <- data.table::data.table(measure = c("inventory", "source_cells", "candidate_forms", "observed_adjacent_pairs",
    "supported_adjacent_pairs", "condition_peaks", "evaluable_network_pairs"), n = c(nrow(inventory), nrow(support),
      nrow(candidates), nrow(pairs), sum(pairs$pair_supported), nrow(peak$peaks), sum(is.finite(network$edges$score))))
  data.table::fwrite(counts, file.path(pending, "stage_summary.tsv"), sep = "\t")
  source_code <- data.table::data.table(file = stage_sources, sha256 = current_hashes(stage_sources))
  data.table::fwrite(source_code, file.path(pending, "source_files.tsv"), sep = "\t")
  produced <- list.files(pending, full.names = FALSE, recursive = TRUE)
  output_manifest <- data.table::data.table(file = produced, sha256 = current_hashes(file.path(pending, produced)))
  data.table::fwrite(output_manifest, file.path(pending, "outputs.tsv"), sep = "\t")
  saveRDS(list(settings = settings, parent_config = parent_config, unavailable_inputs = unavailable_inputs, inputs = source_manifest, source_sha256 = source_code$sha256,
    outputs = output_manifest), file.path(pending, "stage_receipt.rds"))
  if (!file.rename(pending, target)) stop("Could not promote staged cleavage output: ", pending)
  list(enabled = TRUE, output_dir = target, evidence_dir = file.path(target, "cleavage_evidence"), summary = counts)
}

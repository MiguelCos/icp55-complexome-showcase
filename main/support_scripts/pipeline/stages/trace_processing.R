prepare_native_peptide_traces <- function(cfg, force = FALSE) {
  require_pkgs(c("CCprofiler", "data.table"))

  fasta_file <- cfg$paths$fasta_file %||% NULL
  if (is.null(fasta_file) || !file.exists(fasta_file)) {
    stop("Trace processing requires `paths$fasta_file`.")
  }

  input_bundle <- resolve_ccprofiler_input_table(cfg, force = force)
  ccprofiler_input <- data.table::as.data.table(input_bundle$input)
  annotation_dt <- data.table::as.data.table(input_bundle$annotation)

  design_matrix <- run_or_load_named_artifact(
    cfg,
    "design_matrix",
    create_design_matrix(annotation_dt),
    force = force
  )

  pep_traces_raw_import_only <- run_or_load_named_artifact(
    cfg,
    "pep_traces_raw_import_only",
    import_multiple_conditions_from_diann_safe(
      data = ccprofiler_input,
      annotation_table = annotation_dt,
      verbose = isTRUE(cfg$runtime$verbose)
    ),
    force = force
  )

  calibration <- run_or_load_named_artifact(
    cfg,
    "calibration",
    {
      models <- lapply(names(pep_traces_raw_import_only), function(sample_name) {
        condition <- design_matrix[Sample_name == sample_name, Condition][[1L]]

        anchors <- prepare_calibration_table(
          cfg,
          annotation_dt = annotation_dt[sample == sample_name],
          condition = condition
        )

        CCprofiler::calibrateMW(
          anchors,
          PDF = FALSE,
          plot = FALSE
        )
      })

      stats::setNames(models, names(pep_traces_raw_import_only))
    },
    force = force
  )

  pep_traces_raw <- run_or_load_named_artifact(
    cfg,
    "pep_traces_raw",
    {
      traces_list <- annotate_traces_with_optional_metadata(
        pep_traces_raw_import_only,
        read_optional_trace_annotation(cfg)
      )
      traces_list <- sanitize_protein_ids_in_traces(traces_list)
      for (sample_name in names(traces_list)) {
        traces_list[[sample_name]] <- CCprofiler::annotateMolecularWeight(
          traces_list[[sample_name]],
          calibration[[sample_name]]
        )
      }
      update_traces_fraction_safe(traces_list)
    },
    force = force
  )

  traces_integrated_iso_pos <- run_or_load_named_artifact(
    cfg,
    "traces_integrated_iso_pos",
    {
      traces_integrated <- combine_discovery_traces(pep_traces_raw)
      annotate_peptide_sequences_safe(traces_integrated, fasta_file = fasta_file)
    },
    force = force
  )

  representative_cfg <- representative_peptide_selection_cfg(cfg)
  traces_integrated_start_end <- run_or_load_named_artifact(
    cfg,
    "traces_integrated_start_end",
    summarize_alternative_peptide_sequences_safe(
      traces_integrated_iso_pos,
      topN = representative_cfg$topN,
      start = "PeptidePositionStart",
      end = "PeptidePositionEnd",
      verbose = isTRUE(cfg$runtime$verbose),
      mode = representative_cfg$mode,
      biological_unimod_ids = representative_cfg$biological_unimod_ids,
      protect_semi_specific_peptides = representative_cfg$protect_semi_specific_peptides,
      protect_modified_peptides = representative_cfg$protect_modified_peptides,
      protect_identified_ptms = representative_cfg$protect_identified_ptms,
      protect_processing_annotations = representative_cfg$protect_processing_annotations
    ),
    force = force
  )

  pep_traces_representative_peps <- run_or_load_named_artifact(
    cfg,
    "pep_traces_representative_peps",
    build_representative_peptide_traces(pep_traces_raw, traces_integrated_start_end),
    force = force
  )

  filtered_outputs <- build_filtered_peptide_traces(pep_traces_representative_peps)
  pep_traces_cons_ids <- run_or_load_named_artifact(
    cfg,
    "pep_traces_cons_ids",
    filtered_outputs$pep_traces_cons_ids,
    force = force
  )
  pep_traces_cons_ids_multi_pep <- run_or_load_named_artifact(
    cfg,
    "pep_traces_cons_ids_multi_pep",
    filtered_outputs$pep_traces_cons_ids_multi_pep,
    force = force
  )
  pep_traces_filtered <- run_or_load_named_artifact(
    cfg,
    "pep_traces_filtered",
    filtered_outputs$pep_traces_filtered,
    force = force
  )

  list(
    input_source = input_bundle$source,
    design_matrix = design_matrix,
    pep_traces_filtered = pep_traces_filtered
  )
}

stage_trace_processing_calibrated <- function(cfg, force = FALSE) {
  cfg <- apply_entity_mode(cfg)

  native <- prepare_native_peptide_traces(cfg, force = force)

  design_matrix <- native$design_matrix

  pep_traces_filtered <- native$pep_traces_filtered

  traces_scored <- run_or_load_named_artifact(
    cfg,
    "traces_scored",
    {
      if (isFALSE(cfg$proteoform_calling$enabled)) {
        parent_traces <- combine_discovery_traces(pep_traces_filtered)

        parent_traces$trace_annotation[, `:=`(
          proteoform_id = as.character(protein_id),
          cluster = 100L,
          n_proteoforms = 0L
        )]

        parent_traces
      } else {
        pep_traces_c <- integrate_replicates_safe(
          pep_traces_filtered,
          design_matrix = design_matrix,
          integrate_within = "Condition",
          repPepCorr_cutoff = cfg$proteoform$rep_pep_corr_cutoff %||% 0
        )

        if (inherits(pep_traces_c, "tracesList")) {
          pep_traces_c <- combine_discovery_traces(pep_traces_c)
        }
        traces_corr <- CCprofiler::calculateGeneCorrMatrices(pep_traces_c)
        traces_clustered <- CCprofiler::clusterPeptides(
          traces_corr,
          method = cfg$proteoform$cluster_method %||% "average",
          plot = FALSE,
          PDF = FALSE,
          name = "ProteoformClusters"
        )
        traces_clustered_in_n <- CCprofiler::cutClustersInNreal(
          traces_clustered,
          clusterN = cfg$proteoform$cluster_n %||% 2,
          min_peptides_per_cluster = cfg$proteoform$min_peptides_per_cluster %||% 2
        )
        traces_scored_out <- calculate_proteoform_score_safe(traces_clustered_in_n)
        traces_scored_out$trace_annotation[, proteoform_score := ifelse(is.na(proteoform_score), 0, proteoform_score)]
        traces_scored_out$trace_annotation[, proteoform_score_pval_adj := ifelse(is.na(proteoform_score_pval_adj), 1, proteoform_score_pval_adj)]
        traces_scored_out
      }
    },
    force = force
  )

  traces_location <- run_or_load_named_artifact(
    cfg,
    "traces_location",
    {
      scored_annotation <- data.table::as.data.table(traces_scored$trace_annotation)
      split_clusters <- suppressWarnings(as.integer(scored_annotation$cluster))
      has_split_candidate <- any(is.finite(split_clusters) & split_clusters != 100L)
      if (!has_split_candidate) {
        log_msg(
          "No supported split-proteoform cluster was detected;",
          "skipping proteoform-location evaluation."
        )
        traces_scored$trace_annotation[, `:=`(
          n_proteoforms = 0L,
          proteoform_id = as.character(protein_id)
        )]
        traces_scored
      } else {
        traces_proteoforms <- CCprofiler::annotateTracesWithProteoforms(
          traces_scored,
          score_cutoff = 0,
          adj_pval_cutoff = 1
        )
        CCprofiler::evaluateProteoformLocation(traces_proteoforms)
      }
    },
    force = force
  )

  peptide_traces <- run_or_load_named_artifact(
    cfg,
    "peptide_traces",
    build_peptide_traces_with_proteoform_annotations(pep_traces_filtered, traces_location),
    force = force
  )

  summary_dt <- summarize_traces_list(peptide_traces)
  report_file <- write_stage_table(cfg, "trace_processing_summary.tsv", summary_dt)

  list(
    input_source = native$input_source,
    summary = summary_dt,
    report_file = report_file,
    peptide_traces = peptide_traces,
    peptide_traces_file = artifact_file(cfg, "peptide_traces", must_exist = TRUE),
    traces_location_file = artifact_file(cfg, "traces_location", must_exist = TRUE)
  )
}

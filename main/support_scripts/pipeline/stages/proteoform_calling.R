stage_proteoform_calling_calibrated <- function(cfg, force = FALSE) {
  require_pkgs(c("CCprofiler", "data.table"))

  cfg <- apply_entity_mode(cfg)

  protein_only <- isFALSE(cfg$proteoform_calling$enabled)

  trace_outputs <- stage_trace_processing(cfg, force = force)
  peptide_traces <- trace_outputs$peptide_traces %||% load_rds_artifact(cfg, "peptide_traces")
  if (is.null(peptide_traces)) {
    stop("Trace processing did not produce `tracesList_location.rds`.")
  }

  protein_traces_independent <- run_or_load_named_artifact(
    cfg,
    "protein_traces_independent",
    {
      pre_calling_traces <- load_rds_artifact(cfg, "pep_traces_filtered")

      if (is.null(pre_calling_traces)) {
        stop("Independent protein quantification requires `pepTracesList_filtered.rds`.")
      }

      quantify_protein_traces(
        traces = pre_calling_traces,
        cfg = cfg
      )
    },
    force = force
  )

  traces_list_pep_clusters <- run_or_load_named_artifact(
    cfg,
    "traces_list_pep_clusters",
    {
      if (protein_only) {
        peptide_traces
      } else {
        out <- lapply(peptide_traces, function(one_sample) {
          one_sample <- remove_outlier_peptides(one_sample)
          filter_proteoforms_by_threshold(
            one_sample,
            score_threshold = cfg$proteoform$score_threshold %||% 0.1,
            adj_pval_cutoff = cfg$proteoform$adj_pval_cutoff %||% 0.1
          )
        })
        class(out) <- "tracesList"
        relevance_result <- apply_proteoform_entity_relevance_filter(out, cfg)
        evidence_design <- load_rds_artifact(cfg, "design_matrix")

        evidence_conditions <- stats::setNames(
          as.character(evidence_design$Condition),
          as.character(evidence_design$Sample_name)
        )

        evidence_result <- apply_proteoform_evidence_qc(
          traces_list = relevance_result$traces,
          cfg = cfg,
          measured_traces = load_rds_artifact(cfg, "pep_traces_representative_peps"),
          conditions = evidence_conditions
        )

        write_proteoform_evidence_qc(evidence_result, cfg)
        if (isTRUE((relevance_result$config %||% list())$write_report %||% TRUE)) {
          if (nrow(relevance_result$report) > 0) {
            write_stage_table(cfg, "proteoform_entity_relevance_report.tsv", relevance_result$report)
          }
          if (nrow(relevance_result$summary) > 0) {
            write_stage_table(cfg, "proteoform_entity_relevance_summary.tsv", relevance_result$summary)
          }
          if (requireNamespace("yaml", quietly = TRUE)) {
            yaml::write_yaml(
              relevance_result$config,
              file.path(cfg$reports_dir, "proteoform_entity_relevance_thresholds.yaml")
            )
          }
        }
        update_traces_fraction_safe(evidence_result$traces)
      }
    },
    force = force
  )

  condition_feature_calls <- NULL

  condition_feature_output_paths <- NULL

  if (isTRUE(cfg$condition_feature_calling$enabled %||% FALSE)) {
    condition_feature_calls <- run_or_load_named_artifact(
      cfg,
      "condition_feature_calls",
      call_ccprofiler_features_by_condition(
        traces_list = traces_list_pep_clusters,
        design_matrix = load_rds_artifact(cfg, "design_matrix"),
        cfg = cfg
      ),
      force = force
    )

    condition_feature_output_paths <- write_condition_feature_calling_outputs(
      condition_feature_calls,
      cfg = cfg
    )
  }

  native_features <- !is.null(condition_feature_calls) &&
    !isTRUE(cfg$differential_abundance$enabled %||% FALSE)

  if (!native_features) assert_matching_native_axes(traces_list_pep_clusters)

  traces_sum_pep_clusters <- run_or_load_named_artifact(
    cfg,
    "traces_sum_pep_clusters",
    if (native_features) NULL else CCprofiler::integrateTraceIntensities(
      traces_list_pep_clusters,
      design_matrix = NULL,
      integrate_within = NULL,
      aggr_fun = "sum"
    ),
    force = force
  )

  protein_features <- run_or_load_named_artifact(
    cfg,
    "protein_features",
    if (native_features) condition_feature_calls$protein_features else configured_feature_finder(cfg)(
      traces = traces_sum_pep_clusters,
      corr_cutoff = cfg$feature_finding$corr_cutoff %||% 0.9,
      window_size = cfg$feature_finding$window_size %||% 7,
      parallelized = cfg$feature_finding$parallelized %||% TRUE,
      n_cores = cfg$feature_finding$n_cores %||% cfg$runtime$n_cores %||% 1,
      collapse_method = cfg$feature_finding$collapse_method %||% "apex_only",
      perturb_cutoff = cfg$feature_finding$perturb_cutoff %||% "5%",
      rt_height = cfg$feature_finding$rt_height %||% 1,
      smoothing_length = cfg$feature_finding$smoothing_length %||% 7,
      useRandomDecoyModel = cfg$feature_finding$useRandomDecoyModel %||% TRUE,
      quantLevel = cfg$feature_finding$quantLevel %||% "protein_id"
    ),
    force = force
  )

  proteoform_features <- run_or_load_named_artifact(
    cfg,
    "proteoform_features",
    {
      if (native_features) {
        condition_feature_calls$proteoform_features
      } else if (protein_only) {
        protein_features
      } else {
        CCprofiler::resolveProteoformSpecificFeatures(
          features = protein_features,
          traces = traces_sum_pep_clusters,
          minProteoformIntensityRatio = cfg$feature_resolution$minProteoformIntensityRatio %||% 0.1,
          perturb_cutoff = cfg$feature_resolution$perturb_cutoff %||% "5%"
        )
      }
    },
    force = force
  )

  filtered_proteoform_features <- run_or_load_named_artifact(
    cfg,
    "filtered_proteoform_features",
    {
      if (native_features) {
        condition_feature_calls$filtered_proteoform_features
      } else {
        scored_features <- score_features_safe(
          proteoform_features,
          FDR = cfg$feature_scoring$FDR %||% 0.05
        )
        if (protein_only) {
          scored_features
        } else {
          rescue_result <- rescue_low_peak_count_proteoform_features(
            raw_features = proteoform_features,
            scored_features = scored_features,
            cfg = cfg
          )
          strict_result <- apply_strict_proteoform_feature_filter(rescue_result$features, cfg)

          strict_result$rescue_report <- rescue_result$report

          strict_result$rescued_features <- rescue_result$rescued
          write_proteoform_strict_filter_outputs(cfg, strict_result)
          strict_result$filtered
        }
      }
    },
    force = force
  )

  proteoform_traces <- run_or_load_named_artifact(
    cfg,
    "proteoform_traces",
    if (protein_only) NULL else quantify_traces_list_topn_by_level(
      traces = traces_list_pep_clusters,
      topN = cfg$protein_quantification$topN %||% 4,
      keep_less = cfg$protein_quantification$keep_less %||% TRUE,
      rm_decoys = cfg$protein_quantification$rm_decoys %||% TRUE,
      quantLevel = cfg$protein_quantification$quantLevel %||% "proteoform_id",
      topN_selection_level = cfg$protein_quantification$topN_selection_level %||% cfg$protein_quantification$quantLevel %||% "proteoform_id",
      verbose = cfg$protein_quantification$verbose %||% TRUE
    ),
    force = force
  )

  protein_traces <- run_or_load_named_artifact(
    cfg,
    "protein_traces",
    quantify_protein_traces(
      traces = traces_list_pep_clusters,
      cfg = cfg
    ),
    force = force
  )

  summaries <- list(
    summarize_feature_table(protein_features, "protein_features"),
    summarize_feature_table(proteoform_features, "proteoform_features"),
    data.table::data.table(
      table_name = "proteoform_traces",
      n_rows = sum(vapply(proteoform_traces, function(one_sample) nrow(data.table::as.data.table(one_sample$trace_annotation)), integer(1))),
      n_proteins = data.table::uniqueN(unlist(lapply(proteoform_traces, function(one_sample) as.character(one_sample$trace_annotation$protein_id)), use.names = FALSE)),
      n_entities = data.table::uniqueN(unlist(lapply(proteoform_traces, function(one_sample) as.character(one_sample$trace_annotation$proteoform_id)), use.names = FALSE)),
      n_proteoforms = data.table::uniqueN(unlist(lapply(proteoform_traces, function(one_sample) as.character(one_sample$trace_annotation$proteoform_id)), use.names = FALSE))
    ),
    data.table::data.table(
      table_name = "protein_traces",
      n_rows = sum(vapply(protein_traces, function(one_sample) nrow(data.table::as.data.table(one_sample$trace_annotation)), integer(1))),
      n_proteins = data.table::uniqueN(unlist(lapply(protein_traces, function(one_sample) as.character(one_sample$trace_annotation$protein_id)), use.names = FALSE)),
      n_entities = data.table::uniqueN(unlist(lapply(protein_traces, function(one_sample) as.character(one_sample$trace_annotation$protein_id)), use.names = FALSE)),
      n_proteoforms = NA_integer_
    ),
    data.table::data.table(
      table_name = "protein_traces_independent",
      n_rows = sum(vapply(
        protein_traces_independent,
        function(one_sample) nrow(data.table::as.data.table(one_sample$trace_annotation)),
        integer(1)
      )),
      n_proteins = data.table::uniqueN(unlist(
        lapply(protein_traces_independent, function(one_sample) as.character(one_sample$trace_annotation$protein_id)),
        use.names = FALSE
      )),
      n_entities = data.table::uniqueN(unlist(
        lapply(protein_traces_independent, function(one_sample) as.character(one_sample$trace_annotation$protein_id)),
        use.names = FALSE
      )),
      n_proteoforms = NA_integer_
    )
  )
  if (!is.null(condition_feature_calls)) {
    summaries[[length(summaries) + 1L]] <- data.table::data.table(
      table_name = "condition_filtered_proteoform_features",
      n_rows = nrow(data.table::as.data.table(condition_feature_calls$filtered_proteoform_features)),
      n_proteins = if ("protein_id" %in% names(condition_feature_calls$filtered_proteoform_features)) {
        data.table::uniqueN(condition_feature_calls$filtered_proteoform_features$protein_id)
      } else {
        NA_integer_
      },
      n_entities = if ("condition_feature_id" %in% names(condition_feature_calls$filtered_proteoform_features)) {
        data.table::uniqueN(condition_feature_calls$filtered_proteoform_features$condition_feature_id)
      } else {
        nrow(data.table::as.data.table(condition_feature_calls$filtered_proteoform_features))
      },
      n_proteoforms = if ("proteoform_id" %in% names(condition_feature_calls$filtered_proteoform_features)) {
        data.table::uniqueN(condition_feature_calls$filtered_proteoform_features$proteoform_id)
      } else {
        NA_integer_
      }
    )
  }

  summary_dt <- data.table::rbindlist(summaries, fill = TRUE, use.names = TRUE)
  report_file <- write_stage_table(cfg, "proteoform_calling_summary.tsv", summary_dt)

  list(
    summary = summary_dt,
    report_file = report_file,
    protein_features = protein_features,
    proteoform_features = proteoform_features,
    filtered_proteoform_features = filtered_proteoform_features,
    proteoform_traces = proteoform_traces,
    protein_traces = protein_traces,
    protein_traces_independent = protein_traces_independent,
    condition_feature_calls = condition_feature_calls,
    condition_feature_output_paths = condition_feature_output_paths,
    protein_features_file = artifact_file(cfg, "protein_features", must_exist = TRUE),
    proteoform_features_file = artifact_file(cfg, "proteoform_features", must_exist = TRUE),
    proteoform_traces_file = artifact_file(cfg, "proteoform_traces", must_exist = TRUE),
    protein_traces_file = artifact_file(cfg, "protein_traces", must_exist = TRUE),
    protein_traces_independent_file = artifact_file(cfg, "protein_traces_independent", must_exist = TRUE)
  )
}

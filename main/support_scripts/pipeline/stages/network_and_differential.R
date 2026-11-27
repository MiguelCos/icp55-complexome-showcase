stage_interaction_scoring_calibrated <- function(cfg, force = FALSE) {
  cfg <- apply_entity_mode(cfg)

  cfg$interaction_scoring$peptide_support_traces_rds <- cfg$interaction_scoring$peptide_support_traces_rds %||% artifact_file(
    cfg,
    "traces_list_pep_clusters",
    must_exist = TRUE
  )

  if (!isTRUE(cfg$interaction_scoring$enabled %||% TRUE)) {
    log_msg("Interaction-scoring stage is disabled.")
    return(list(enabled = FALSE))
  }
  if (!isTRUE(cfg$condition_feature_calling$enabled %||% FALSE)) {
    return(run_interaction_feature_scoring(cfg, write_outputs = TRUE))
  }

  condition_feature_calls <- load_rds_artifact(cfg, "condition_feature_calls")
  traces_key <- cfg$interaction_scoring$traces_artifact %||% "proteoform_traces"
  traces_list <- load_rds_artifact(cfg, traces_key)
  design_matrix <- load_rds_artifact(cfg, "design_matrix")
  trace_annotation <- load_rds_artifact(cfg, "trace_annotation_enriched")
  run_condition_stratified_interaction_scoring(
    cfg = cfg,
    condition_features = condition_feature_calls,
    traces_list = traces_list,
    design_matrix = design_matrix,
    trace_annotation = trace_annotation,
    params = interaction_cfg(cfg),
    write_outputs = TRUE,
    error_policy = cfg$condition_feature_calling$error_policy %||% "stop"
  )
}

stage_differential_abundance_calibrated <- function(cfg, force = FALSE) {
  run_differential_abundance_analysis(cfg, force = force)
}

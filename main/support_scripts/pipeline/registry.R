standardized_pipeline_stage_registry <- function() {
  list(
    contracts = stage_contracts,
    analysis_decision = stage_analysis_decision,
    annotation_qc = stage_annotation_qc,
    prepare_data = stage_prepare_data,
    apply_fraction_exclusions = stage_apply_fraction_exclusions,
    cross_run_normalization = stage_cross_run_normalization,
    trace_processing = stage_trace_processing,
    proteoform_calling = stage_proteoform_calling,
    differential_abundance = stage_differential_abundance,
    interaction_scoring = stage_interaction_scoring,
    cleavage_migration = stage_cleavage_migration,
    terminal_exports = stage_terminal_exports,
    data_viewer = stage_data_viewer,
    minimal_viewer = stage_minimal_viewer,
    explorer_app = stage_explorer_app
  )
}

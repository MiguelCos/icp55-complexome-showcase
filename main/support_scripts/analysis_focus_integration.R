if (!exists("analysis_focus_decision", mode = "function")) {
  source(file.path(main_dir_local, "support_scripts", "analysis_focus.R"), local = FALSE)
}

stage_contracts <- function(cfg, force = FALSE) {
  decision <- cfg$analysis_focus$resolved_decision %||% analysis_focus_decision(cfg)
  contract_paths <- analysis_focus_write_contract(cfg, decision)
  result <- stage_contracts_without_focus(cfg, force = force)

  focus_path_status <- decision$input_status[, .(
    path_name = input_key,
    path,
    exists
  )]
  result$path_status <- unique(data.table::rbindlist(
    list(result$path_status, focus_path_status),
    use.names = TRUE,
    fill = TRUE
  ), by = "path_name")
  data.table::fwrite(result$path_status, result$report_file, sep = "\t")

  focus_summary <- data.table::data.table(
    item = c(
      "pipeline_runnable", "analysis_focus", "quantitative_eligible",
      "calibration_pass", "condition_count",
      "minimum_replicates_per_condition", "viewer_focus",
      "network_profile_scope", "require_peptide_map"
    ),
    value = c(
      as.character(decision$runnable),
      decision$analysis$focus,
      as.character(decision$analysis$quantitative_eligible),
      decision$calibration$pass,
      as.character(decision$design$n_conditions),
      as.character(decision$design$min_replicates_per_condition),
      decision$viewer$focus,
      decision$modules$network_profile_scope,
      as.character(decision$viewer$require_peptide_map)
    )
  )
  result$summary <- data.table::rbindlist(
    list(result$summary, focus_summary),
    use.names = TRUE,
    fill = TRUE
  )
  result$analysis_focus <- decision
  result$analysis_focus_contract <- contract_paths
  result
}

stage_analysis_decision <- function(cfg, force = FALSE) {
  decision <- cfg$analysis_focus$resolved_decision %||% analysis_focus_decision(cfg)
  paths <- analysis_focus_write_contract(cfg, decision)
  summary <- data.table::data.table(
    item = c(
      "runnable", "analysis_focus", "quantitative_eligible", "calibration_pass",
      "condition_count", "minimum_replicates_per_condition", "viewer_focus",
      "network_profile_scope", "ccprofiler_differential", "manhattan_differential",
      "condition_feature_calling", "empirical_network", "require_peptide_map"
    ),
    value = c(
      as.character(decision$runnable),
      decision$analysis$focus,
      as.character(decision$analysis$quantitative_eligible),
      decision$calibration$pass,
      as.character(decision$design$n_conditions),
      as.character(decision$design$min_replicates_per_condition),
      decision$viewer$focus,
      decision$modules$network_profile_scope,
      as.character(decision$modules$ccprofiler_differential),
      as.character(decision$modules$manhattan_differential),
      as.character(decision$modules$condition_feature_calling),
      as.character(decision$modules$empirical_network),
      as.character(decision$viewer$require_peptide_map)
    )
  )
  report_file <- write_stage_table(cfg, "analysis_focus_summary.tsv", summary)
  list(
    decision = decision,
    contract = paths,
    summary = summary,
    report_file = report_file
  )
}

install_pipeline_stage_memoization <- function(stage_function_names, envir = .GlobalEnv) {
  cache <- new.env(parent = emptyenv())
  originals <- lapply(stage_function_names, get, envir = envir, mode = "function")
  names(originals) <- stage_function_names

  for (stage_function_name in stage_function_names) {
    wrapper <- local({
      function_name <- stage_function_name
      name <- sub("^stage_", "", function_name)
      original <- originals[[stage_function_name]]
      function(...) {
        args <- list(...)
        key_args <- if (length(args)) args[-1L] else args
        key_args$force <- NULL
        key <- paste0(name, ":", digest::digest(key_args, serialize = TRUE))
        if (exists(key, envir = cache, inherits = FALSE)) {
          log_msg("REUSE", name, "from current pipeline run")
          return(get(key, envir = cache, inherits = FALSE))
        }
        value <- original(...)
        assign(key, value, envir = cache)
        value
      }
    })
    assign(stage_function_name, wrapper, envir = envir)
  }

  function() {
    for (stage_function_name in names(originals)) {
      assign(stage_function_name, originals[[stage_function_name]], envir = envir)
    }
    invisible(NULL)
  }
}

write_stage_execution_plan <- function(cfg, requested_stages, selected_stages) {
  plan <- data.table::data.table(
    execution_order = seq_along(selected_stages),
    stage = selected_stages,
    requested = selected_stages %in% requested_stages,
    routing_reason = ifelse(
      selected_stages %in% requested_stages,
      "requested",
      ifelse(selected_stages == "analysis_decision", "required decision contract", "router inserted")
    )
  )
  write_stage_table(cfg, "stage_execution_plan.tsv", plan)
  plan
}

list_standardized_pipeline_stages <- function() {
  descriptions <- c(
    contracts = "Validate minimum input files and config paths.",
    analysis_decision = "Resolve calibration pass, quantitative-versus-network focus, modules, and viewer handoff.",
    annotation_qc = "Validate fraction annotation content and coverage before downstream execution.",
    prepare_data = "Prepare standardized input tables from DIA-NN, FragPipe, or an existing PCP table.",
    apply_fraction_exclusions = "Apply configured fraction exclusions and contiguous renumbering.",
    cross_run_normalization = "Apply optional cross-run LOESS normalization.",
    trace_processing = "Generate uncalibrated first-pass profiles or calibrated peptide trace artifacts.",
    proteoform_calling = "Generate calibrated protein/proteoform features and traces.",
    differential_abundance = "Run quantitative CCprofiler and Manhattan contrast analysis when eligible.",
    interaction_scoring = "Build empirical interaction networks directly or from mean profiles per condition.",
    cleavage_migration = "Measure semi-specific native peaks, candidate protein associations and paired cleavage evidence.",
    terminal_exports = "Write portable wide profiles, metadata, and evidence tables.",
    data_viewer = "Build the static viewer bundle with analysis-focus handoff metadata.",
    minimal_viewer = "Deprecated alias for the static data-viewer minimal target.",
    explorer_app = "Deprecated alias for the static data-viewer extended target."
  )
  stages <- names(standardized_pipeline_stage_registry())
  data.table::data.table(
    stage = stages,
    description = unname(descriptions[stages])
  )
}

run_standardized_pipeline <- function(cfg, stages = NULL, force = FALSE) {
  decision <- analysis_focus_decision(cfg)
  cfg <- analysis_focus_apply_config(cfg, decision)
  contract_paths <- analysis_focus_write_contract(cfg, decision)
  cfg$analysis_focus$contract_paths <- contract_paths
  analysis_focus_stop_if_invalid(decision)

  initial_registry <- standardized_pipeline_stage_registry()
  restore_stage_functions <- install_pipeline_stage_memoization(
    paste0("stage_", names(initial_registry))
  )
  on.exit(restore_stage_functions(), add = TRUE)
  registry <- standardized_pipeline_stage_registry()
  default_stages <- setdiff(names(registry), c("minimal_viewer", "explorer_app"))
  selected_stages <- stages %||% cfg$steps$run %||% default_stages
  selected_stages <- unique(as.character(selected_stages))

  stage_aliases <- c(
    loess_normalization = "cross_run_normalization",
    apply_fraction_exclusions_and_renumbering = "apply_fraction_exclusions"
  )
  selected_stages <- ifelse(
    selected_stages %in% names(stage_aliases),
    unname(stage_aliases[selected_stages]),
    selected_stages
  )
  # Enabling the optional science on a full recipe inserts it after the
  # conventional network and before the terminal consumer. A bounded stage
  # request or a viewer-only rebuild retains its original scope.
  if (isTRUE(cfg$cleavage_migration$enabled) && is.null(stages) &&
      any(c("trace_processing", "proteoform_calling", "interaction_scoring") %in% selected_stages) &&
      !"cleavage_migration" %in% selected_stages) {
    before_outputs <- setdiff(selected_stages, c("terminal_exports", "data_viewer", "minimal_viewer", "explorer_app"))
    selected_stages <- append(selected_stages, "cleavage_migration", after = max(match(before_outputs, selected_stages)))
  }
  if (!isTRUE(cfg$cleavage_migration$enabled)) selected_stages <- setdiff(selected_stages, "cleavage_migration")
  requested_stages <- unique(selected_stages)
  selected_stages <- if (identical(requested_stages, "cleavage_migration")) {
    requested_stages
  } else analysis_focus_route_stages(
    requested_stages,
    decision,
    enabled = isTRUE((analysis_focus_cfg(cfg)$stage_routing %||% list())$enabled %||% TRUE)
  )

  unknown_stages <- setdiff(selected_stages, names(registry))
  if (length(unknown_stages)) {
    stop("Unknown pipeline stages: ", paste(unknown_stages, collapse = ", "))
  }

  stage_execution_plan <- write_stage_execution_plan(
    cfg,
    requested_stages = requested_stages,
    selected_stages = selected_stages
  )

  results <- list()
  for (stage_name in selected_stages) {
    results[[stage_name]] <- run_step(
      stage_name,
      registry[[stage_name]](cfg = cfg, force = force)
    )
  }
  attr(results, "analysis_focus") <- decision
  attr(results, "analysis_focus_contract") <- contract_paths
  attr(results, "stage_execution_plan") <- stage_execution_plan
  results
}

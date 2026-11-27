.complexome_cli_usage <- function() {
  paste(
    "complexProteoformTerminomics - executable integrative complexome pipeline",
    "",
    "Usage:",
    "  complexome --config PATH [--stage NAME|--stages A,B] [--force]",
    "  complexome --config PATH --validate",
    "  complexome --config PATH --viewer [--force]",
    "  complexome --list-stages",
    "",
    "The supported production runtime is the pinned container. Native package",
    "execution is intended for development and uses the same subprocess API.",
    sep = "\n"
  )
}

.complexome_parse_cli <- function(args) {
  output <- list(
    config = NULL,
    stages = NULL,
    force = FALSE,
    validate_only = FALSE,
    viewer = FALSE,
    list_stages = FALSE,
    help = FALSE,
    runtime_root = NULL,
    project_dir = Sys.getenv("COMPLEXOME_PROJECT_ROOT", unset = "")
  )
  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    if (arg %in% c("--help", "-h")) {
      output$help <- TRUE
    } else if (arg == "--list-stages") {
      output$list_stages <- TRUE
    } else if (arg == "--force") {
      output$force <- TRUE
    } else if (arg == "--validate") {
      output$validate_only <- TRUE
    } else if (arg == "--viewer") {
      output$viewer <- TRUE
    } else if (startsWith(arg, "--config=")) {
      output$config <- sub("^--config=", "", arg)
    } else if (arg == "--config" && i < length(args)) {
      i <- i + 1L
      output$config <- args[[i]]
    } else if (startsWith(arg, "--stage=")) {
      output$stages <- strsplit(sub("^--stage=", "", arg), ",", fixed = TRUE)[[1L]]
    } else if (startsWith(arg, "--stages=")) {
      output$stages <- strsplit(sub("^--stages=", "", arg), ",", fixed = TRUE)[[1L]]
    } else if (arg %in% c("--stage", "--stages") && i < length(args)) {
      i <- i + 1L
      output$stages <- strsplit(args[[i]], ",", fixed = TRUE)[[1L]]
    } else if (startsWith(arg, "--runtime-root=")) {
      output$runtime_root <- sub("^--runtime-root=", "", arg)
    } else if (startsWith(arg, "--project-dir=")) {
      output$project_dir <- sub("^--project-dir=", "", arg)
    } else if (arg %in% c("--all", "--write-report")) {
      # Preserved CLI compatibility. All stages and reports are already the
      # package-runner defaults.
    } else {
      stop("Unknown command-line argument: ", arg, call. = FALSE)
    }
    i <- i + 1L
  }
  output
}

#' Execute the installed command-line interface
#'
#' @param args Command-line arguments, normally `commandArgs(trailingOnly=TRUE)`.
#' @return An integer process status, invisibly.
#' @export
complexome_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  parsed <- .complexome_parse_cli(args)
  if (parsed$help) {
    cat(.complexome_cli_usage(), "\n")
    return(invisible(0L))
  }
  if (parsed$list_stages) {
    print(complexome_list_stages(), row.names = FALSE)
    return(invisible(0L))
  }
  if (is.null(parsed$config)) {
    stop("`--config PATH` is required.\n\n", .complexome_cli_usage(), call. = FALSE)
  }
  project_dir <- if (nzchar(parsed$project_dir)) parsed$project_dir else NULL
  if (parsed$validate_only) {
    validation <- complexome_validate_config(
      parsed$config,
      project_dir = project_dir
    )
    print(validation)
    return(invisible(if (validation$valid) 0L else 2L))
  }

  run <- if (parsed$viewer) {
    complexome_build_viewer(
      config = parsed$config,
      force = parsed$force,
      runtime_root = parsed$runtime_root,
      project_dir = project_dir
    )
  } else {
    complexome_run(
      config = parsed$config,
      stages = parsed$stages,
      force = parsed$force,
      runtime_root = parsed$runtime_root,
      project_dir = project_dir
    )
  }
  print(run)
  invisible(run$exit_status)
}


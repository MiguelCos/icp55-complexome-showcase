#!/usr/bin/env Rscript

# Capture host-level details that are not available from an OCI image digest.
# Run this before complexome_run(); its JSON is then included in the final
# artifact manifest under the configured reports directory.

parse_args <- function(args) {
  output <- list(reports_dir = NULL, config = NULL)
  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    if (arg %in% c("--reports-dir", "--config") && i < length(args)) {
      i <- i + 1L
      output[[gsub("-", "_", sub("^--", "", arg))]] <- args[[i]]
    } else if (startsWith(arg, "--reports-dir=")) {
      output$reports_dir <- sub("^--reports-dir=", "", arg)
    } else if (startsWith(arg, "--config=")) {
      output$config <- sub("^--config=", "", arg)
    } else {
      stop("Usage: Rscript scripts/write_native_runtime_provenance.R --reports-dir PATH [--config PATH]", call. = FALSE)
    }
    i <- i + 1L
  }
  if (is.null(output$reports_dir) || !nzchar(output$reports_dir)) {
    stop("--reports-dir is required.", call. = FALSE)
  }
  output
}

command_output <- function(command, args = character()) {
  executable <- Sys.which(command)
  if (!nzchar(executable)) return(NULL)
  output <- tryCatch(
    system2(executable, args, stdout = TRUE, stderr = TRUE),
    error = function(...) NULL
  )
  if (is.null(output)) return(NULL)
  paste(output, collapse = "\n")
}

file_md5 <- function(path) {
  if (!file.exists(path)) return(NULL)
  unname(tools::md5sum(path))
}

all_args <- commandArgs(trailingOnly = FALSE)
file_arg <- all_args[startsWith(all_args, "--file=")][1L]
script_path <- sub("^--file=", "", file_arg)
repo_root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
args <- parse_args(commandArgs(trailingOnly = TRUE))
reports_dir <- normalizePath(args$reports_dir, winslash = "/", mustWork = FALSE)
dir.create(reports_dir, recursive = TRUE, showWarnings = FALSE)

config_path <- if (is.null(args$config)) NULL else normalizePath(args$config, winslash = "/", mustWork = FALSE)
conda_exe <- Sys.getenv("CONDA_EXE", unset = Sys.which("conda"))
if (!nzchar(conda_exe)) conda_exe <- NULL

manifest <- list(
  schema_version = "complexome-native-runtime-provenance-v1",
  captured_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
  execution_mode = "native-linux-conda",
  config = if (is.null(config_path)) NULL else list(path = config_path, md5 = file_md5(config_path)),
  repository = list(
    root = repo_root,
    git_commit = command_output("git", c("-C", repo_root, "rev-parse", "HEAD")),
    git_status_porcelain = command_output("git", c("-C", repo_root, "status", "--porcelain=v1")),
    lockfile_md5 = file_md5(file.path(repo_root, "renv.lock")),
    upstream_pins_md5 = file_md5(file.path(repo_root, "dependencies", "upstream-pins.yaml"))
  ),
  host = list(
    sys_info = as.list(Sys.info()),
    uname = command_output("uname", "-a"),
    os_release = if (file.exists("/etc/os-release")) paste(readLines("/etc/os-release", warn = FALSE), collapse = "\n") else NULL,
    glibc = command_output("ldd", "--version")
  ),
  conda = list(
    prefix = Sys.getenv("CONDA_PREFIX", unset = ""),
    default_env = Sys.getenv("CONDA_DEFAULT_ENV", unset = ""),
    executable = conda_exe,
    version = if (is.null(conda_exe)) NULL else command_output(conda_exe, "--version"),
    explicit_packages = if (is.null(conda_exe)) NULL else command_output(conda_exe, c("list", "--explicit"))
  ),
  r = list(
    version = R.version.string,
    platform = R.version$platform,
    home = R.home(),
    library_paths = .libPaths(),
    session_info = paste(utils::capture.output(sessionInfo()), collapse = "\n")
  )
)

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Package `jsonlite` is required; install the Conda environment first.", call. = FALSE)
}

output_path <- file.path(reports_dir, "native_runtime_provenance.json")
jsonlite::write_json(manifest, output_path, pretty = TRUE, auto_unbox = TRUE, null = "null")
message(normalizePath(output_path, winslash = "/", mustWork = TRUE))

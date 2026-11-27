\name{complexome_run}
\alias{complexome_run}
\alias{complexome_build_viewer}
\alias{print.complexome_run}
\title{Execute the complexome pipeline}
\usage{
complexome_run(
  config,
  stages = NULL,
  force = FALSE,
  write_report = TRUE,
  runtime_root = NULL,
  project_dir = NULL,
  validate = TRUE,
  rscript = file.path(R.home("bin"), "Rscript")
)

complexome_build_viewer(
  config,
  force = FALSE,
  write_report = TRUE,
  runtime_root = NULL,
  project_dir = NULL,
  validate = TRUE,
  rscript = file.path(R.home("bin"), "Rscript")
)

\method{print}{complexome_run}(x, ...)
}
\arguments{
\item{config}{Path to a pipeline YAML configuration.}
\item{stages}{Optional vector of canonical stage names.}
\item{force}{Recompute requested stages.}
\item{write_report}{Write resolved configuration and session reports.}
\item{runtime_root}{Optional repository/runtime root.}
\item{project_dir}{Optional safe write boundary.}
\item{validate}{Validate mandatory inputs before execution.}
\item{rscript}{Rscript executable used for the child process.}
\item{x}{A completed run object.}
\item{...}{Unused.}
}
\value{A \code{complexome_run} object.}
\description{
Runs the private scientific runtime in a child R process and records stable
provenance and artifact manifests.
}


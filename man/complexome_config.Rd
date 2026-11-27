\name{complexome_validate_config}
\alias{complexome_validate_config}
\alias{complexome_resolve_config}
\alias{print.complexome_validation}
\title{Resolve and validate a complexome pipeline project}
\usage{
complexome_resolve_config(config)

complexome_validate_config(
  config,
  project_dir = NULL,
  require_inputs = TRUE,
  enforce_project_boundary = TRUE
)

\method{print}{complexome_validation}(x, ...)
}
\arguments{
\item{config}{Path to a pipeline YAML configuration.}
\item{project_dir}{Optional mounted project boundary.}
\item{require_inputs}{Require all mandatory public input files.}
\item{enforce_project_boundary}{Require all write targets to stay within the project.}
\item{x}{A validation object.}
\item{...}{Unused.}
}
\value{
\code{complexome_resolve_config()} returns normalized public configuration
fields. \code{complexome_validate_config()} returns a
\code{complexome_validation} object.
}
\description{
Resolve YAML inheritance and validate input paths, input mode, and safe write
boundaries without executing scientific stages.
}


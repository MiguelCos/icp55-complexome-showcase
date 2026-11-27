\name{complexome_artifact_manifest}
\alias{complexome_artifact_manifest}
\alias{complexome_validate_artifacts}
\title{Create and validate portable artifact manifests}
\usage{
complexome_artifact_manifest(
  config,
  status = "complete",
  output_path = NULL
)

complexome_validate_artifacts(config, manifest = NULL)
}
\arguments{
\item{config}{Path to a pipeline YAML configuration.}
\item{status}{Run status stored in the manifest.}
\item{output_path}{Optional explicit manifest path.}
\item{manifest}{Optional existing manifest path.}
}
\value{
The manifest path or an artifact-validation result.
}
\description{
Inventory portable outputs using semantic keys, sizes, media types, and SHA-256
content hashes.
}


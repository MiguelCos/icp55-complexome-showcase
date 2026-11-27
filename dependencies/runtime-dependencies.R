# Production CLI, scientific-stage, and static-viewer dependencies. Developer
# tooling and Quarto report rendering intentionally live outside this runtime.
runtime_packages <- c(
  "AnnotationDbi",
  "arrow",
  "Biostrings",
  "CCprofiler",
  "data.table",
  "digest",
  "dplyr",
  "foreach",
  "ggplot2",
  "glmnet",
  "GOSemSim",
  "here",
  "igraph",
  "janitor",
  "jsonlite",
  "minpack.lm",
  "OmaDB",
  "ranger",
  "readr",
  "seqinr",
  "TermineR",
  "tidyselect",
  "yaml"
)

invisible(runtime_packages)

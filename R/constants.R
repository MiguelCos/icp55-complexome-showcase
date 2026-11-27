.complexome_version <- "0.1.0"

.complexome_stages <- c(
  "contracts",
  "analysis_decision",
  "annotation_qc",
  "prepare_data",
  "apply_fraction_exclusions",
  "cross_run_normalization",
  "trace_processing",
  "proteoform_calling",
  "differential_abundance",
  "interaction_scoring",
  "terminal_exports",
  "data_viewer"
)

.complexome_stage_descriptions <- c(
  "Validate minimum input files and project paths.",
  "Resolve calibration pass, analysis focus, modules, and viewer handoff.",
  "Validate fraction annotation content and search-run coverage.",
  "Adapt search results and prepare canonical portable input tables.",
  "Apply reviewed exclusions and contiguous fraction renumbering.",
  "Apply optional cross-run LOESS normalization.",
  "Build first-pass protein profiles or calibrated peptide traces.",
  "Call calibrated protein and proteoform features.",
  "Run eligible CCprofiler and Manhattan differential analyses.",
  "Build condition-wise empirical networks and candidate complexes.",
  "Write portable profile, metadata, and evidence exports.",
  "Build the static minimal and quantitative viewer bundle."
)

.complexome_null_coalesce <- function(x, y) {
  if (is.null(x) || length(x) == 0L) y else x
}

.complexome_now <- function() {
  format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3%z")
}

#' Return the executable product version
#'
#' @return A scalar package/product version.
#' @export
complexome_version <- function() {
  package_version <- tryCatch(
    as.character(utils::packageVersion("complexProteoformTerminomics")),
    error = function(e) .complexome_version
  )
  unname(package_version)
}

#' List supported pipeline stages
#'
#' @return A data frame with canonical stage names and descriptions.
#' @export
complexome_list_stages <- function() {
  data.frame(
    stage = .complexome_stages,
    description = .complexome_stage_descriptions,
    stringsAsFactors = FALSE
  )
}


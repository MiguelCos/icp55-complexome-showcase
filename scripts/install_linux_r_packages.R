#!/usr/bin/env Rscript

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0L || is.na(x[[1L]]) || !nzchar(x[[1L]])) y else x
}

options(
  repos = c(CRAN = Sys.getenv("R_CRAN_REPO", "https://cloud.r-project.org")),
  Ncpus = as.integer(Sys.getenv("R_INSTALL_NCPUS", "2"))
)

message("R executable: ", file.path(R.home("bin"), "R"))
message("R version: ", R.version.string)
message("Library paths:\n  ", paste(.libPaths(), collapse = "\n  "))

cleanup_locks <- function() {
  locks <- unlist(lapply(.libPaths(), list.files, pattern = "^00LOCK", full.names = TRUE), use.names = FALSE)
  if (length(locks) > 0L) {
    message("Removing stale install locks:\n  ", paste(locks, collapse = "\n  "))
    unlink(locks, recursive = TRUE, force = TRUE)
  }
}

cleanup_locks()

install_cran <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) == 0L) {
    return(invisible(character()))
  }
  message("Installing CRAN packages: ", paste(missing, collapse = ", "))
  install.packages(missing, dependencies = c("Depends", "Imports", "LinkingTo"))
  invisible(missing)
}

install_bioc <- function(pkgs) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install_cran("BiocManager")
  }
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) == 0L) {
    return(invisible(character()))
  }
  message("Installing Bioconductor packages: ", paste(missing, collapse = ", "))
  BiocManager::install(missing, ask = FALSE, update = FALSE, dependencies = c("Depends", "Imports", "LinkingTo"))
  invisible(missing)
}

github_matches <- function(pkg, repo, ref = NULL) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    return(FALSE)
  }
  desc <- utils::packageDescription(pkg)
  repo_ok <- is.null(desc$GithubRepo) || identical(desc$GithubRepo, sub(".*/", "", repo))
  ref_ok <- is.null(ref) || identical(desc$GithubRef %||% NA_character_, ref)
  isTRUE(repo_ok && ref_ok)
}

install_github_pkg <- function(pkg, repo, ref = NULL) {
  if (github_matches(pkg, repo, ref)) {
    return(invisible(FALSE))
  }
  if (!requireNamespace("remotes", quietly = TRUE)) {
    install_cran("remotes")
  }
  spec <- repo
  if (!is.null(ref)) {
    spec <- paste0(spec, "@", ref)
  }
  message("Installing GitHub package: ", spec)
  remotes::install_github(
    repo,
    ref = ref,
    dependencies = c("Depends", "Imports", "LinkingTo"),
    upgrade = "never",
    build_vignettes = FALSE
  )
  invisible(TRUE)
}

install_arrow <- function() {
  if (requireNamespace("arrow", quietly = TRUE)) {
    return(TRUE)
  }
  if (!identical(tolower(Sys.getenv("INSTALL_ARROW", "true")), "true")) {
    message("Skipping arrow because INSTALL_ARROW is not true.")
    return(FALSE)
  }
  message("Installing arrow from CRAN with LIBARROW_BINARY=true.")
  Sys.setenv(
    LIBARROW_BINARY = Sys.getenv("LIBARROW_BINARY", "true"),
    NOT_CRAN = Sys.getenv("NOT_CRAN", "true")
  )
  result <- tryCatch(
    {
      install.packages("arrow", dependencies = c("Depends", "Imports", "LinkingTo"))
      requireNamespace("arrow", quietly = TRUE)
    },
    error = function(err) {
      message("arrow install failed: ", conditionMessage(err))
      FALSE
    }
  )
  if (!isTRUE(result)) {
    message(
      "arrow is still unavailable. DIA-NN TSV and FragPipe modes can run, ",
      "but DIA-NN parquet input will require resolving arrow separately."
    )
  }
  isTRUE(result)
}

cran_required <- c(
  "BiocManager",
  "data.table",
  "yaml",
  "jsonlite",
  "readr",
  "readxl",
  "janitor",
  "shiny",
  "DT",
  "ggplot2",
  "plotly",
  "visNetwork",
  "tidyverse",
  "seqinr",
  "remotes",
  "devtools",
  "glmnet",
  "ranger",
  "kernlab",
  "igraph",
  "here",
  "minpack.lm",
  "ggrepel",
  "foreach",
  "castor",
  "expm",
  "phytools",
  "viridis"
)

bioc_required <- c(
  "AnnotationDbi",
  "Biostrings",
  "GO.db",
  "GOSemSim",
  "OmaDB"
)

install_cran(cran_required)
install_bioc(bioc_required)

install_github_pkg("evobiR", "coleoguy/evobiR")
install_github_pkg("diann", "vdemichev/diann-rpackage")
install_github_pkg(
  "CCprofiler",
  "CCprofiler/CCprofiler",
  ref = "proteoformLocationMapping"
)
install_github_pkg("TermineR", "MiguelCos/TermineR")

arrow_ok <- install_arrow()

required <- c(cran_required, bioc_required, "evobiR", "diann", "CCprofiler", "TermineR")
status <- data.frame(
  package = c(required, "arrow"),
  installed = vapply(c(required, "arrow"), requireNamespace, logical(1), quietly = TRUE),
  version = vapply(
    c(required, "arrow"),
    function(pkg) {
      if (!requireNamespace(pkg, quietly = TRUE)) {
        return(NA_character_)
      }
      as.character(utils::packageVersion(pkg))
    },
    character(1)
  ),
  stringsAsFactors = FALSE
)
print(status, row.names = FALSE)

missing_required <- status$package[!status$installed & status$package != "arrow"]
if (length(missing_required) > 0L) {
  stop("Required packages missing after installation: ", paste(missing_required, collapse = ", "))
}
if (!isTRUE(arrow_ok)) {
  warning("arrow did not install; parquet input remains unavailable.")
}

message("linux_r_package_install_ok")

#!/usr/bin/env Rscript

required <- c("renv", "yaml")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Missing lockfile tooling: ", paste(missing, collapse = ", "))
}

source("dependencies/runtime-dependencies.R", local = TRUE)
source("scripts/validate_lockfile.R", local = TRUE)
pins <- yaml::read_yaml("dependencies/upstream-pins.yaml")

if (!identical(as.character(getRversion()), pins$r_version)) {
  stop(
    "Lockfile updates require R ", pins$r_version,
    "; current R is ", as.character(getRversion()), "."
  )
}

renv::snapshot(
  project = ".",
  lockfile = "renv.lock",
  packages = runtime_packages,
  prompt = FALSE,
  force = TRUE
)

for (package in names(pins$github)) {
  pin <- pins$github[[package]]
  renv::record(
    paste0(pin$repository, "@", pin$sha),
    project = ".",
    lockfile = "renv.lock"
  )
}

lock <- renv::lockfile_read("renv.lock")
if (!identical(lock$R$Version, pins$r_version)) {
  stop("Generated lockfile has the wrong R version.")
}
for (package in names(pins$github)) {
  expected <- pins$github[[package]]$sha
  observed <- lock$Packages[[package]]$RemoteSha
  if (!identical(observed, expected)) {
    stop(package, " lockfile SHA mismatch: ", observed, " != ", expected)
  }
}

validate_lockfile_dependencies("renv.lock")

message("renv.lock updated and upstream pins verified.")


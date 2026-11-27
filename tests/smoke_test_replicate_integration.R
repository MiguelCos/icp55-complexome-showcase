suppressPackageStartupMessages(library(data.table))

source("main/support_scripts/pipeline_utils.R")
source("main/support_scripts/calibration_first_pass.R")

# Unequal peptide coverage across replicates exercises the package correlation path.
make_lane <- function(replicate, scale, molecular_weight) {
  profiles <- data.table(
    id = c("pep_a", "pep_b", "pep_c", "pep_d"),
    `1` = c(1, 2, 2, 1),
    `2` = c(4, 1, 3, 2),
    `3` = c(2, 3, 1, 4),
    `4` = c(1, 5, 2, 7)
  )

  if (replicate == 3L) {
    profiles <- profiles[id != "pep_c"]
    profiles[id == "pep_d", c("1", "2", "3", "4") := list(7, 4, 2, 1)]
  }

  fractions <- as.character(seq_along(molecular_weight))

  profiles[, (fractions) := lapply(.SD, "*", scale), .SDcols = fractions]
  setcolorder(profiles, c(fractions, "id"))

  structure(
    list(
      traces = profiles,
      trace_type = "peptide",
      trace_annotation = data.table(id = profiles$id, protein_id = "P1"),
      fraction_annotation = data.table(
        id = seq_along(molecular_weight),
        molecular_weight = molecular_weight
      )
    ),
    class = "traces"
  )
}

design <- data.table(
  Sample_name = c("WT1", "WT2", "WT3", "ICP551", "ICP552", "ICP553"),
  Condition = rep(c("WT", "ICP55"), each = 3),
  Replicate = rep(1:3, 2)
)

wt_mw <- c(400, 280, 190, 100)

icp55_mw <- c(410, 290, 200, 110)

lanes <- list(
  WT1 = make_lane(1L, 1, wt_mw),
  WT2 = make_lane(2L, 2, wt_mw),
  WT3 = make_lane(3L, 3, wt_mw),
  ICP551 = make_lane(1L, 4, icp55_mw),
  ICP552 = make_lane(2L, 5, icp55_mw),
  ICP553 = make_lane(3L, 6, icp55_mw)
)

class(lanes) <- "tracesList"

integrate_design <- function(selected_design) {
  integrate_replicates_safe(
    traces = lanes,
    design_matrix = selected_design,
    integrate_within = "Condition",
    repPepCorr_cutoff = 0
  )
}

# Compare the wrapper with CCprofiler on the complete replicated design.
expected <- CCprofiler::integrateReplicates(
  traces = lanes,
  design_matrix = design,
  integrate_within = "Condition",
  repPepCorr_cutoff = 0
)

replicated <- integrate_design(design)

stopifnot(
  inherits(replicated, "tracesList"),
  identical(names(replicated), names(expected))
)

for (condition in names(expected)) {
  stopifnot(
    inherits(replicated[[condition]], "traces"),
    identical(replicated[[condition]], expected[[condition]]),
    identical(replicated[[condition]]$traces$id, replicated[[condition]]$trace_annotation$id)
  )
}

stopifnot(
  identical(replicated$WT$fraction_annotation$molecular_weight, wt_mw),
  identical(replicated$ICP55$fraction_annotation$molecular_weight, icp55_mw),
  replicated$WT$traces[id == "pep_a", `2`] == mean(c(4, 8, 12))
)

single_lane <- integrate_design(design[Sample_name == "WT1"])

single_condition <- integrate_design(design[Condition == "WT"])

singletons <- integrate_design(design[Replicate == 1L])

mixed <- integrate_design(design[Condition == "ICP55" | Sample_name == "WT1"])

stopifnot(
  identical(single_lane, lanes$WT1),
  identical(single_condition, expected$WT),
  inherits(singletons, "tracesList"),
  identical(names(singletons), c("WT", "ICP55")),
  identical(singletons$WT, lanes$WT1),
  identical(singletons$ICP55, lanes$ICP551),
  inherits(mixed, "tracesList"),
  identical(names(mixed), c("WT", "ICP55")),
  identical(mixed$WT, lanes$WT1),
  identical(mixed$ICP55, expected$ICP55)
)

cat("Replicated and singleton condition traces passed\n")

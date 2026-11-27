source("main/support_scripts/pipeline_utils.R")
source("main/support_scripts/science/differential/differential_abundance.R")

design <- data.table(
  Sample_name = c("WT1", "WT2", "WT3", "ICP551", "ICP552", "ICP553"),
  Condition = rep(c("WT", "ICP55"), each = 3L),
  Replicate = rep(1:3, 2L)
)

# A similar profile and a shifted profile give qvalue both weak and strong tests.
feature_values <- CJ(
  id = c("stable", "shifted"),
  Condition = c("WT", "ICP55"),
  Replicate = 1:3,
  fraction = 1:4
)

feature_values[, `:=`(
  feature_id = id,
  apex = 3L,
  imputedFraction = FALSE,
  intensity = c(10, 18, 27)[Replicate] + c(1, 4, 5, 2)[fraction]
)]

feature_values[Condition == "ICP55", intensity := intensity +
  c(0, -1, 2)[Replicate] + c(2, -3, 1, 1)[fraction]]

feature_values[id == "shifted" & Condition == "ICP55", intensity := 3 * intensity]

feature_values[, global_intensity := sum(intensity), by = .(id, Condition, Replicate)]

feature_values[, global_intensity_imputed := global_intensity + Replicate^2]

installed_test <- CCprofiler::testDifferentialExpression

replicated <- differential_load_functions(
  params = list(),
  design_matrix = design
)

single_replicate <- differential_load_functions(
  params = list(),
  design_matrix = design[Replicate == 1L]
)

# Load both designs before testing to catch an overwritten or shared binding.
replicated_result <- replicated$testDifferentialExpression(
  featureVals = feature_values,
  level = "peptide",
  measuredOnly = FALSE
)

replicate_sums <- feature_values[id == "shifted", .(
  peak_intensity = sum(intensity),
  global_imputed = unique(global_intensity_imputed)
), by = .(Condition, Replicate)]

peak_test <- stats::t.test(
  log(replicate_sums[Condition == "WT", peak_intensity]),
  log(replicate_sums[Condition == "ICP55", peak_intensity])
)

global_test <- stats::t.test(
  log(replicate_sums[Condition == "WT", global_imputed]),
  log(replicate_sums[Condition == "ICP55", global_imputed])
)

stopifnot(
  setequal(replicated_result$id, c("shifted", "stable")),
  isTRUE(all.equal(replicated_result[id == "shifted", pVal], peak_test$p.value)),
  isTRUE(all.equal(replicated_result[id == "shifted", global_pVal], global_test$p.value))
)

# The package's one-replicate branch pairs fractions within each feature.
first_replicate <- feature_values[Replicate == 1L]

single_result <- single_replicate$testDifferentialExpression(
  featureVals = first_replicate,
  level = "peptide",
  measuredOnly = FALSE
)

paired_test <- stats::t.test(
  first_replicate[id == "shifted" & Condition == "WT", intensity],
  first_replicate[id == "shifted" & Condition == "ICP55", intensity],
  paired = TRUE
)

stopifnot(
  isTRUE(all.equal(single_result[id == "shifted", pVal], paired_test$p.value)),
  all(single_result$global_pVal == 1),
  identical(CCprofiler::testDifferentialExpression, installed_test),
  !exists("design_matrix", envir = .GlobalEnv, inherits = FALSE)
)

# A project-supplied function keeps its own helpers and its own sample design.
project_file <- tempfile(fileext = ".R")

writeLines(
  c(
    "t.test <- function(...) design_matrix$Sample_name",
    "testDifferentialExpression <- function(...) t.test()"
  ),
  con = project_file
)

project_functions <- differential_load_functions(
  params = list(function_file = project_file),
  design_matrix = design
)

unlink(project_file)

stopifnot(identical(project_functions$testDifferentialExpression(), design$Sample_name))

cat("Differential tests use the submitted design and preserve project overrides\n")

suppressPackageStartupMessages(library(data.table))

source("main/support_scripts/pipeline_utils.R")

source("main/support_scripts/interaction_feature_scoring.R")

set.seed(101L)

scores <- as.data.table(matrix(runif(400), ncol = 4L))

scores[1L, V1 := NA_real_]

scores[2L, V2 := 0]

scores[3L, V3 := Inf]

weights <- list(V1 = 1, V2 = 2, V3 = 0, V4 = 3)

reference <- vapply(seq_len(nrow(scores)), function(index) {
  values <- unlist(scores[index], use.names = FALSE)

  weight <- unlist(weights)

  valid <- is.finite(values) & is.finite(weight) & weight > 0

  exp(sum(weight[valid] * log(pmax(values[valid], 1e-6))) / sum(weight[valid]))
}, numeric(1))

stopifnot(isTRUE(all.equal(interaction_geometric_mean(scores, weights), reference, tolerance = 1e-14)))

cat("PASS: vectorized network geometric mean matches the previous formula.\n")

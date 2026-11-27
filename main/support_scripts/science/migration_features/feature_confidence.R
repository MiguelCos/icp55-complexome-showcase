score_features_safe <- function(features, FDR = 0.05) {
  coelution_score <- getFromNamespace("calculateCoelutionScore", "CCprofiler")
  calculate_qvalue <- getFromNamespace("calculateQvalue", "CCprofiler")
  scored <- coelution_score(data.table::copy(data.table::as.data.table(features)))
  qvalue_scored <- calculate_qvalue(scored, plot = FALSE, PDF = FALSE)

  if (!inherits(qvalue_scored, c("data.frame", "data.table")) ||
      !"qvalue" %in% names(qvalue_scored)) {
    log_msg(
      "Target-decoy feature scores did not support empirical q-value estimation;",
      "retaining raw features but returning no q-value-qualified features.",
      level = "WARN"
    )
    target_rows <- !grepl("DECOY", as.character(scored$protein_id), ignore.case = TRUE)
    empty <- data.table::copy(scored[target_rows][0])
    empty[, `:=`(pvalue = numeric(), qvalue = numeric())]
    return(empty[])
  }

  qvalue_scored[is.finite(qvalue) & qvalue <= FDR]
}

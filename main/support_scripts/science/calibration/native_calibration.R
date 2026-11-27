prepare_calibration_table <- function(cfg, annotation_dt = NULL, condition = NULL) {
  path <- cfg$paths$calibration_table %||% NULL
  if (is.null(path) || !file.exists(path)) {
    stop("Trace processing requires `paths$calibration_table`.")
  }

  calibration_dt <- data.table::fread(path)
  if ("condition" %in% names(calibration_dt) && !is.null(condition)) {
    selected_condition <- condition

    calibration_dt <- calibration_dt[condition == selected_condition]
  }
  if (all(c("predicted_mw_kda", "slice_n") %in% names(calibration_dt))) {
    data.table::setnames(
      calibration_dt,
      old = c("predicted_mw_kda", "slice_n"),
      new = c("std_weights_kDa", "std_elu_fractions")
    )
  }

  required_cols <- c("std_elu_fractions", "std_weights_kDa")
  missing_cols <- setdiff(required_cols, names(calibration_dt))
  if (length(missing_cols) > 0) {
    stop("Calibration table is missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  calibration_dt[, std_weights_kDa := as.numeric(std_weights_kDa)]
  calibration_dt[, std_elu_fractions := as.numeric(std_elu_fractions)]

  if (!is.null(annotation_dt)) {
    ann <- data.table::as.data.table(annotation_dt)
    if (!"raw_fraction_number" %in% names(ann) && "fraction_number" %in% names(ann)) {
      ann[, raw_fraction_number := suppressWarnings(as.integer(fraction_number))]
    }
    if (!"standardized_fraction_number" %in% names(ann) && "fraction_number" %in% names(ann)) {
      ann[, standardized_fraction_number := suppressWarnings(as.integer(fraction_number))]
    }

    if (all(c("raw_fraction_number", "standardized_fraction_number") %in% names(ann))) {
      fraction_map <- unique(ann[, .(
        raw_fraction_number = suppressWarnings(as.numeric(raw_fraction_number)),
        standardized_fraction_number = suppressWarnings(as.numeric(standardized_fraction_number))
      )])
      fraction_map <- fraction_map[
        is.finite(raw_fraction_number) &
          is.finite(standardized_fraction_number)
      ]
      if (nrow(fraction_map) > 0) {
        fraction_map <- fraction_map[, .(
          standardized_fraction_number = stats::median(standardized_fraction_number, na.rm = TRUE)
        ), by = raw_fraction_number]
        data.table::setorder(fraction_map, raw_fraction_number)

        calibration_dt[, raw_std_elu_fractions := std_elu_fractions]
        calibration_dt[, standardized_fraction_number := stats::approx(
          x = fraction_map$raw_fraction_number,
          y = fraction_map$standardized_fraction_number,
          xout = raw_std_elu_fractions,
          rule = 1,
          ties = mean
        )$y]

        integer_anchor <- is.finite(calibration_dt$raw_std_elu_fractions) &
          abs(calibration_dt$raw_std_elu_fractions - round(calibration_dt$raw_std_elu_fractions)) < 1e-8
        excluded_integer_anchor <- integer_anchor &
          !round(calibration_dt$raw_std_elu_fractions) %in% fraction_map$raw_fraction_number
        calibration_dt[excluded_integer_anchor, standardized_fraction_number := NA_real_]

        dropped <- calibration_dt[!is.finite(standardized_fraction_number)]
        if (nrow(dropped) > 0) {
          log_msg(
            "Dropping MW calibration anchors whose raw fractions were excluded or unmapped:",
            paste(dropped$raw_std_elu_fractions, collapse = ", "),
            level = "WARN"
          )
        }

        calibration_dt <- calibration_dt[is.finite(standardized_fraction_number)]
        calibration_dt[, std_elu_fractions := standardized_fraction_number]
        calibration_dt[, standardized_fraction_number := NULL]
      }
    }
  }

  calibration_dt <- calibration_dt[
    is.finite(std_elu_fractions) &
      is.finite(std_weights_kDa) &
      std_weights_kDa > 0
  ]
  if (nrow(calibration_dt) < 2) {
    stop("MW calibration requires at least two finite positive calibration anchors after fraction exclusion/remapping.")
  }

  calibration_dt
}

options(stringsAsFactors = FALSE)

main_dir <- file.path(getwd(), "main")
source(file.path(main_dir, "support_scripts", "pipeline_stages.R"), local = FALSE)

tmp <- tempfile("mw_calibration_remap_")
dir.create(tmp, recursive = TRUE, showWarnings = FALSE)

write_calibration <- function(rows) {
  path <- file.path(tmp, paste0("calibration_", length(list.files(tmp)), ".tsv"))
  data.table::fwrite(data.table::as.data.table(rows), path, sep = "\t")
  path
}

annotation_dt <- data.table::data.table(
  raw_fraction_number = c(1L, 3L, 4L, 5L),
  standardized_fraction_number = c(1L, 2L, 3L, 4L)
)

calibration_path <- write_calibration(data.table::data.table(
  std_elu_fractions = c(1, 3, 5),
  std_weights_kDa = c(10, 30, 50)
))

remapped <- prepare_calibration_table(
  list(paths = list(calibration_table = calibration_path)),
  annotation_dt = annotation_dt
)

stopifnot(identical(remapped$raw_std_elu_fractions, c(1, 3, 5)))
stopifnot(identical(remapped$std_elu_fractions, c(1, 2, 4)))
stopifnot(identical(remapped$std_weights_kDa, c(10, 30, 50)))

fractional_path <- write_calibration(data.table::data.table(
  std_elu_fractions = c(1, 3.5, 5),
  std_weights_kDa = c(10, 35, 50)
))

fractional <- prepare_calibration_table(
  list(paths = list(calibration_table = fractional_path)),
  annotation_dt = annotation_dt
)

stopifnot(identical(fractional$raw_std_elu_fractions, c(1, 3.5, 5)))
stopifnot(isTRUE(all.equal(fractional$std_elu_fractions, c(1, 2.5, 4))))
stopifnot(identical(fractional$std_weights_kDa, c(10, 35, 50)))

dropped_path <- write_calibration(data.table::data.table(
  std_elu_fractions = c(1, 2, 5),
  std_weights_kDa = c(10, 20, 50)
))

dropped <- prepare_calibration_table(
  list(paths = list(calibration_table = dropped_path)),
  annotation_dt = annotation_dt
)

stopifnot(identical(dropped$raw_std_elu_fractions, c(1, 5)))
stopifnot(identical(dropped$std_elu_fractions, c(1, 4)))
stopifnot(identical(dropped$std_weights_kDa, c(10, 50)))

cat("mw_calibration_remap_smoke_ok\n")

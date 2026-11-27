script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]
script_file <- sub("^--file=", "", script_arg)
fixture_dir <- dirname(normalizePath(script_file, mustWork = TRUE))

fraction_count <- 15L
fractions <- seq_len(fraction_count)
base_fraction_positions <- seq(1, fraction_count, length.out = 7L)
profiles <- list(
  P001 = c(10, 45, 100, 65, 25, 8, 2),
  P002 = c(70, 55, 35, 20, 65, 110, 40)
)
peptides <- list(
  P001 = c(ACDEF = 1, GHIKL = 0.92, MNPQS = 1.05),
  P002 = c(TVWYA = 1, CDEFG = 0.93, HIKLM = 1.08)
)

fraction_annotation <- do.call(rbind, lapply(seq_len(2L), function(replicate_id) {
  data.frame(
    filename = sprintf("SYN_R%d_F%02d", replicate_id, fractions),
    fraction_number = fractions,
    condition = "SYN",
    replicate = replicate_id
  )
}))

rows <- list()
row_index <- 0L
for (replicate_id in seq_len(2L)) {
  replicate_factor <- if (replicate_id == 1L) 1 else 1.08
  for (fraction_id in fractions) {
    for (protein_id in names(peptides)) {
      protein_profile <- stats::approx(
        base_fraction_positions,
        profiles[[protein_id]],
        xout = fraction_id,
        method = "linear"
      )$y
      for (peptide_id in names(peptides[[protein_id]])) {
        row_index <- row_index + 1L
        rows[[row_index]] <- data.frame(
          protein_id = protein_id,
          peptide_id = peptide_id,
          filename = sprintf("SYN_R%d_F%02d", replicate_id, fraction_id),
          intensity = round(protein_profile * peptides[[protein_id]][[peptide_id]] * replicate_factor),
          peptide_sequence = peptide_id
        )
      }
    }
  }
}

write.table(
  fraction_annotation,
  file.path(fixture_dir, "data", "annotation", "fraction_annotation.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
write.table(
  data.frame(std_elu_fractions = c(1L, fraction_count), std_weights_kDa = c(660, 66)),
  file.path(fixture_dir, "data", "annotation", "calibration_table.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
write.table(
  do.call(rbind, rows),
  file.path(fixture_dir, "data", "input", "existing_pcp.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

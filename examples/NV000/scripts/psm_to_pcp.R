# Reconstruct the six R5 long-table columns from the final FragPipe PSM table.
# Usage: Rscript psm_to_pcp.R psm.tsv sample_info.tsv output.tsv
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L || file.exists(args[3])) stop("Supply a PSM table, sample map and new output path.")
psms <- read_tsv(args[1], col_types = cols_only(
  `Spectrum File` = col_character(), Peptide = col_character(), Intensity = col_double(),
  `Assigned Modifications` = col_character(), `Protein ID` = col_character()
))
samples <- read_tsv(args[2], show_col_types = FALSE)
stopifnot(!anyDuplicated(samples[c("run", "heavy_light")]))
labelled <- psms %>%
  mutate(run = basename(chartr("\\", "/", `Spectrum File`)),
         run = str_remove(run, "\\.pep\\.xml$"),
         run = str_remove(run, "^interact-"),
         run = str_remove(run, "\\.mod"),
         run = str_remove(run, "_rank\\d+$")) %>%
    mutate(
      nterm_modif = case_when(
        str_detect(`Assigned Modifications`, "N-term\\(304.207[0-9]\\)") ~ "TMT",
        str_detect(`Assigned Modifications`, "N-term\\(229.162[0-9]\\)") ~ "TMT",
        str_detect(`Assigned Modifications`, "N-term\\(42.010[0-9]\\)") ~ "Acetyl",
        str_detect(`Assigned Modifications`, "N-term\\(28.031[0-9]\\)") ~ "Dimethyl",
        str_detect(`Assigned Modifications`, "N-term\\(36.075[0-9]\\)") ~ "Dimethyl",
        str_detect(`Assigned Modifications`, "N-term\\(34.063[0-9]\\)") ~ "Dimethyl",
        str_detect(`Assigned Modifications`, "N-term\\(7.947[0-9]\\)") ~ "Acetyl", # when dimethyl 34 is set as fixed N-term modif
        str_detect(`Assigned Modifications`, "N-term\\(89.030[0-9]\\)") ~ "2PCA",
        str_detect(`Assigned Modifications`, "Q\\(\\-17.026[0-9]\\)") ~ "Pyro-Glu",
        str_detect(`Assigned Modifications`, "E\\(\\-18.010[0-9]\\)") ~ "Pyro-Glu",
        TRUE ~ "n"
      ),
      heavy_light = case_when(
        str_detect(`Assigned Modifications`, "K\\(8.014[0-9]\\)") | 
            str_detect(`Assigned Modifications`, "R\\(10.008[0-9]\\)")~ "Heavy",
        TRUE ~ "Light"
      )
    ) %>%
    mutate(
      nterm_modif_peptide = paste(
        nterm_modif,
        Peptide,
        sep = "_"
      )
    ) %>%
    rename(peptide = Peptide, protein = `Protein ID`, intensity = Intensity)

mapped <- labelled %>%
  left_join(select(samples, run, heavy_light, sample_name), by = c("run", "heavy_light"))
if (anyNA(mapped$sample_name)) stop("PSM run/channel without a sample annotation.")
peptide_abundance <- mapped %>%
  mutate(sample_name = str_c(sample_name, heavy_light, sep = "_")) %>%
  group_by(nterm_modif_peptide, nterm_modif, peptide, protein, sample_name) %>%
  summarise(intensity = sum(intensity), .groups = "drop")
write_tsv(peptide_abundance, args[3])

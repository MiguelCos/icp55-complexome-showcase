# Rebuild the four native profile panels.
# Usage from the repository root: Rscript --vanilla examples/NV000/scripts/showcase.R OUTPUT_DIR
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) > 2L) stop("Supply a fresh output directory and optionally a lane-profile TSV.")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
inputs <- file.path(dirname(normalizePath(script)), "..", "data", "NV000", "showcase")
read_input <- function(name) {
  read.delim(file.path(inputs, paste0(name, ".tsv")), na.strings = "", check.names = FALSE)
}
output <- args[1]
if (dir.exists(output) || !dir.create(output, recursive = TRUE)) stop("Use a fresh output directory.")
write_result <- function(table, name) {
  write.table(table, file.path(output, paste0(name, ".tsv")), sep = "\t",
              row.names = FALSE, quote = FALSE, na = "")
}

lanes <- if (length(args) == 2L) read.delim(args[2], na.strings = "") else read_input("lane_profiles")
panels <- read_input("panels")
expected <- read_input("showcase_reference")
conditions <- c("WT", "ICP55")
forms <- c("longer", "mature", "protein")
stopifnot(!anyDuplicated(lanes[c("gene", "form", "condition", "replicate", "fraction")]))

# Smooth each lane on its own native fraction axis. Retain measured zeros and gaps.
smooth_lane <- function(intensity) {
  vapply(seq_along(intensity), function(center) {
    if (!is.finite(intensity[center])) return(NA_real_)
    nearby <- which(abs(seq_along(intensity) - center) <= 3 & is.finite(intensity))
    weights <- exp(-0.5 * (nearby - center)^2)
    weighted.mean(intensity[nearby], weights)
  }, numeric(1))
}
mean_available <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_

curves <- list()
detections <- list()
for (gene in panels$gene) {
  for (form in forms) {
    for (condition in conditions) {
      rows <- lanes[lanes$gene == gene & lanes$form == form & lanes$condition == condition, ]
      rows <- rows[order(rows$replicate, rows$fraction), ]
      stopifnot(nrow(rows) == 176L, identical(rows$fraction, rep(1:44, 4)))
      if (form != "protein") {
        detected <- unique(rows$replicate[which(rows$source_intensity > 0)])
        detections[[length(detections) + 1L]] <- data.frame(gene, form, condition, positive_lanes = length(detected))
      }
      lane_intensity <- matrix(rows$profile_intensity, nrow = 44, ncol = 4)
      lane_smoothed <- apply(lane_intensity, 2, smooth_lane)
      curves[[length(curves) + 1L]] <- data.frame(
        gene, form, condition, fraction = 1:44, mw_kda = rows$mw_kda[1:44],
        raw_mean = apply(lane_intensity, 1, mean_available),
        smoothed_mean = apply(lane_smoothed, 1, mean_available),
        n_lanes = rowSums(is.finite(lane_intensity))
      )
    }
  }
}
profile_means <- do.call(rbind, curves)
lane_detection <- do.call(rbind, detections)
compare_table <- function(result, reference, keys) {
  order_by_key <- function(x) x[do.call(order, x[keys]), names(reference), drop = FALSE]
  observed <- order_by_key(result)
  wanted <- order_by_key(reference)
  rownames(observed) <- rownames(wanted) <- NULL
  for (column in names(wanted)) {
    x <- observed[[column]]
    y <- wanted[[column]]
    ok <- if (is.numeric(y)) {
      identical(is.na(x), is.na(y)) && all(abs(x - y) <= 1e-7 + abs(y) * 1e-9, na.rm = TRUE)
    } else identical(x, y)
    if (!ok) stop("Showcase reference mismatch in ", column)
  }
}
compare_table(profile_means, expected, c("gene", "form", "condition", "fraction"))
compare_table(lane_detection, read_input("detection_reference"), c("gene", "form", "condition"))
write_result(profile_means, "profiles")
write_result(lane_detection, "lane_detection")

colors <- c(WT = "#166D74", ICP55 = "#B34C2E")
for (gene in panels$gene) {
  svg(file.path(output, paste0(gene, ".svg")), width = 8, height = 5.8)
  par(mfrow = c(2, 1), mar = c(3.6, 5.4, 2.4, 0.8), mgp = c(2.55, 0.7, 0))
  for (panel in list(c("longer", "mature"), "protein")) {
    selected <- profile_means[profile_means$gene == gene & profile_means$form %in% panel, ]
    plot(range(selected$mw_kda), c(0, max(selected$smoothed_mean, na.rm = TRUE)),
         type = "n", log = "x", xlim = rev(range(selected$mw_kda)), xlab = "Apparent mass (kDa)",
         ylab = "Mean intensity", main = if (length(panel) == 2) paste(gene, panels$site[panels$gene == gene])
                                           else "Independently quantified total protein")
    labels <- character()
    line_colors <- character()
    styles <- integer()
    for (form in panel) for (condition in conditions) {
      rows <- selected[selected$form == form & selected$condition == condition, ]
      if (!any(is.finite(rows$smoothed_mean))) next
      style <- if (form == "longer") 2L else 1L
      lines(rows$mw_kda, rows$smoothed_mean, col = colors[condition], lwd = 2, lty = style)
      condition_name <- if (condition == "ICP55") "ICP55 KO" else "WT"
      labels <- c(labels, paste(condition_name, if (form == "protein") "" else form))
      line_colors <- c(line_colors, colors[condition])
      styles <- c(styles, style)
    }
    legend("topright", labels, lty = styles, lwd = 2, col = line_colors, bty = "n", cex = 0.82)
  }
  dev.off()
}
cat(nrow(profile_means), "profile positions and", nrow(lane_detection), "detection counts match the showcase reference.\n")

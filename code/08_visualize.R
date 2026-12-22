# scripts/08_visualize.R
# Consolidated figures: cell-type x drug sensitivity heatmap + key summary plots.
# (Most per-step figures are already emitted by 02/04/05/07; this script collects the
#  headline matrix heatmap.)
# Run:  <RSCRIPT> scripts/08_visualize.R
args <- commandArgs(trailingOnly = FALSE)
m <- grep("^--file=", args)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[m[1]])))
source(file.path(script_dir, "..", "config", "config.R"))

suppressPackageStartupMessages({ library(pheatmap); library(ggplot2); library(dplyr) })

if (file.exists(F_MATRIX_CELL_DRUG)) {
  mat <- as.matrix(read.csv(F_MATRIX_CELL_DRUG, row.names = 1, check.names = FALSE))
  mat <- mat[, !apply(is.na(mat), 2, all), drop = FALSE]
  pdf(file.path(DIR_FIG, "celltype_drug_sensitivity_heatmap.pdf"), width = 9, height = 5)
  pheatmap(mat, display_numbers = TRUE, number_format = "%.2f", fontsize_number = 7,
           cluster_rows = TRUE, cluster_cols = TRUE,
           main = "Cell-type-specific drug sensitivity (PI_hat_nk, higher = more resistant)",
           color = colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(50))
  dev.off()
  cat("Saved heatmap:", file.path(DIR_FIG, "celltype_drug_sensitivity_heatmap.pdf"), "\n")
} else cat("matrix missing; run 05 first.\n")

cat("08_visualize done.\n")

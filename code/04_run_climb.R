# scripts/04_run_climb.R
# Stage 1, Step 2: CLIMB deconvolution -> cell-type proportions + high-res expression.
# Runs on (A) GDSC bladder cell lines and (B) PDO organoids.
# Outputs: F_CLIMB_GDSC, F_CLIMB_PDO (and proportions CSVs + barplots).
# Run:  <RSCRIPT> scripts/04_run_climb.R
args <- commandArgs(trailingOnly = FALSE)
m <- grep("^--file=", args)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[m[1]])))
source(file.path(script_dir, "..", "config", "config.R"))

suppressPackageStartupMessages({
  library(Biobase); library(glmnet); library(reshape2); library(ClimbTheCliff)
})
set.seed(SEED)
logf <- file.path(DIR_LOG, "04_run_climb.log"); con <- file(logf, "wt"); sink(con, split = TRUE)
cat("=== 04_run_climb start:", format(Sys.time()), "===\n")

stopifnot(file.exists(F_REF_ES))
ref <- readRDS(F_REF_ES)
cat("Reference:", nrow(ref), "genes x", ncol(ref), "cells; cellTypes:",
    paste(unique(ref$cellType), collapse = ","), "\n")

# Speed up CLIMB: glmnet fits scale with the number of reference cells
# (observations). Cap each cell type at MAX_CELLS_PER_TYPE (rare types kept
# in full) -> ~3-5x faster first/second pass and high-res expression loop,
# with negligible accuracy loss for this reference size.
MAX_CELLS_PER_TYPE <- 500
if (ncol(ref) > 4000) {
  set.seed(SEED)
  keep_cells <- unlist(lapply(levels(as.factor(ref$cellType)), function(ct) {
    ids <- colnames(ref)[ref$cellType == ct]
    if (length(ids) > MAX_CELLS_PER_TYPE) sample(ids, MAX_CELLS_PER_TYPE) else ids
  }))
  ref <- ref[, keep_cells]
  cat("Downsampled reference to", ncol(ref), "cells (cap",
      MAX_CELLS_PER_TYPE, "/ type)\n")
}

# CLIMB bug-workaround: its internal sel.genes filter drops genes with zero
# across-cell-type SD, but then indexes expression arrays by POSITION assuming
# G is unchanged -> non-conformable arrays / gene misalignment. Replicate its
# normalization once and pre-remove those genes so the filter is a no-op.
.sc_mat <- exprs(ref)
.med <- median(colSums(.sc_mat))
.sc_norm <- log(t(t(.sc_mat) / colSums(.sc_mat)) * .med + 1)
.avg <- aggregate(t(.sc_norm), list(ref$cellType), mean)
KEEP_GENES <- names(which(apply(as.matrix(.avg[, -1, drop = FALSE]), 2, sd) != 0))
cat("Genes with non-zero across-celltype SD (CLIMB-safe):", length(KEEP_GENES),
    "/", nrow(ref), "\n")
rm(.sc_mat, .med, .sc_norm, .avg)

run_climb <- function(bulk_rds, out_rds, label) {
  if (!file.exists(bulk_rds)) { cat("[skip]", label, "missing", bulk_rds, "\n"); return(NULL) }
  # idempotent: reuse a CLIMB output that is newer than both its inputs
  if (file.exists(out_rds) &&
      file.mtime(out_rds) > file.mtime(bulk_rds) &&
      file.mtime(out_rds) > file.mtime(F_REF_ES)) {
    cat("[skip]", label, "output up-to-date:", out_rds, "\n"); return(readRDS(out_rds))
  }
  bulk <- readRDS(bulk_rds)
  common <- intersect(rownames(exprs(ref)), rownames(exprs(bulk)))
  common <- intersect(common, KEEP_GENES)
  cat("\n[", label, "] common genes =", length(common), "| bulk samples =", ncol(bulk), "\n")
  if (length(common) < 1000) { warning("Few overlapping genes: ", length(common)) }
  ref_s  <- ref[common, ]
  bulk_s <- bulk[common, ]
  # put bulk on a log scale comparable to the sc reference (log-normalized)
  b <- exprs(bulk_s)
  if (max(b, na.rm = TRUE) > 50) { b <- log2(b + 1); exprs(bulk_s) <- b }
  t0 <- Sys.time()
  co <- climb(ref_s, bulk_s, mode = CLIMB_MODE,
              cancer_pattern = CLIMB_CANCER_PATTERN)
  cat("  CLIMB done in", round(difftime(Sys.time(), t0, units = "mins"), 2), "min\n")
  cat("  output names:", paste(names(co), collapse = ", "), "\n")
  saveRDS(co, out_rds)
  write.csv(as.data.frame(co$props.corrected),
            file.path(DIR_TAB, paste0("climb_props_", label, ".csv")))
  # barplot of estimated proportions
  pdf(file.path(DIR_FIG, paste0("climb_props_", label, ".pdf")), width = 8, height = 4)
  props <- as.matrix(co$props.corrected)
  if (nrow(props) > 25) props <- props[1:25, , drop = FALSE]
  barplot(t(props), legend.text = TRUE, col = rainbow(ncol(props)), las = 2,
          main = paste("CLIMB proportions:", label), ylab = "proportion")
  dev.off()
  co
}

run_climb(F_BULK_GDSC_ES,   F_CLIMB_GDSC,   "gdsc")
run_climb(F_BULK_PDO_ES,    F_CLIMB_PDO,    "pdo")
run_climb(F_BULK_DEPMAP_ES, F_CLIMB_DEPMAP, "depmap")

cat("=== 04_run_climb done:", format(Sys.time()), "===\n")
sink(); close(con)

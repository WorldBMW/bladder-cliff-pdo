# scripts/06_migrate_tcga.R
# Stage 1, Step 4: Migrate to patient bulk (TCGA-BLCA, IMvigor210).
#   - Run CLIMB to estimate cell-type proportions in patients.
#   - Predict patient-level drug sensitivity as  sum_k prop_k * sens_k(drug),
#     where sens_k is the cell-type-specific sensitivity learned in the training
#     domain (GDSC/PDO, from F_MATRIX_CELL_DRUG). Output is a HYPOTHESIS, not confirmation.
# Outputs: F_CLIMB_TCGA, F_CLIFF_TCGA (patient x drug predicted AUC), plus tables.
# Run:  <RSCRIPT> scripts/06_migrate_tcga.R
args <- commandArgs(trailingOnly = FALSE)
m <- grep("^--file=", args)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[m[1]])))
source(file.path(script_dir, "..", "config", "config.R"))

suppressPackageStartupMessages({
  library(Biobase); library(SummarizedExperiment); library(glmnet)
  library(reshape2); library(ClimbTheCliff); library(dplyr)
})
set.seed(SEED)
logf <- file.path(DIR_LOG, "06_migrate_tcga.log"); con <- file(logf, "wt"); sink(con, split = TRUE)
cat("=== 06_migrate_tcga start:", format(Sys.time()), "===\n")

stopifnot(file.exists(F_REF_ES))
ref <- readRDS(F_REF_ES)

# ---- build a patient bulk ExpressionSet from a saved RSE ----
rse_to_es <- function(rse, assay_name = "tpm_unstrand", label) {
  if (!assay_name %in% assayNames(rse)) assay_name <- assayNames(rse)[1]
  m <- assay(rse, assay_name)
  # map Ensembl rownames -> HGNC symbol
  rns <- sub("\\.[0-9]+$", "", rownames(m))
  if (any(grepl("^ENS", rns)) && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    sym <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = rns,
           column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
    keep <- !is.na(sym) & !duplicated(sym)
    m <- m[keep, ]; rownames(m) <- unname(sym[keep])
  }
  m <- log2(m + 1)
  pd <- as.data.frame(colData(rse))
  if (label == "imvigor") {
    # easierData SE: colData has tmb, FinalPhenotype (ICB response), etc.
  }
  rownames(pd) <- colnames(m)
  fdata <- data.frame(gene = rownames(m), row.names = rownames(m))
  ExpressionSet(assayData = as.matrix(m), phenoData = AnnotatedDataFrame(pd),
                featureData = AnnotatedDataFrame(fdata))
}

migrate <- function(rse_rds, out_climb, out_pred, label) {
  if (!file.exists(rse_rds)) { cat("[skip]", label, "missing", rse_rds, "\n"); return(NULL) }
  rse <- readRDS(rse_rds)
  assay_nm <- if (label == "tcga") "tpm_unstrand" else "tpm"
  bulk <- rse_to_es(rse, assay_nm, label)
  common <- intersect(rownames(exprs(ref)), rownames(exprs(bulk)))
  cat("[", label, "] patients:", ncol(bulk), "| common genes:", length(common), "\n")
  co <- climb(ref[common, ], bulk[common, ], mode = CLIMB_MODE,
              cancer_pattern = CLIMB_CANCER_PATTERN)
  saveRDS(co, out_climb)
  write.csv(as.data.frame(co$props.corrected),
            file.path(DIR_TAB, paste0("tcga_climb_props_", label, ".csv")))

  # predicted patient AUC = sum_k prop_k * sens_k(drug)
  if (file.exists(F_MATRIX_CELL_DRUG)) {
    sens <- as.matrix(read.csv(F_MATRIX_CELL_DRUG, row.names = 1, check.names = FALSE))
    props <- as.matrix(co$props.corrected)
    cts <- intersect(colnames(props), rownames(sens))
    cat("  matching celltypes:", paste(cts, collapse = ","), "\n")
    if (length(cts)) {
      pred <- props[, cts, drop = FALSE] %*% sens[cts, , drop = FALSE]
      saveRDS(pred, out_pred)
      write.csv(pred, file.path(DIR_TAB, paste0("patient_predicted_auc_", label, ".csv")))
      cat("  saved predicted AUC:", paste0("patient_predicted_auc_", label, ".csv"),
          "(", nrow(pred), "x", ncol(pred), ")\n")
    }
  } else cat("  F_MATRIX_CELL_DRUG missing; run 05 first.\n")
  co
}

# TCGA-BLCA
tcga_rse <- file.path(DIR_RAW, "tcga", "TCGA_BLCA_rse.rds")
migrate(tcga_rse, F_CLIMB_TCGA, F_CLIFF_TCGA, "tcga")

# IMvigor210 (validation cohort)
imv_rse <- file.path(DIR_RAW, "imvigor210", "IMvigor210_se.rds")
imv_climb <- file.path(DIR_PROC, "climb_imvigor_output.rds")
imv_pred  <- file.path(DIR_PROC, "imvigor_predicted_auc.rds")
migrate(imv_rse, imv_climb, imv_pred, "imvigor")

cat("=== 06_migrate_tcga done:", format(Sys.time()), "===\n")
sink(); close(con)

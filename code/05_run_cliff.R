# scripts/05_run_cliff.R
# Stage 1, Step 3: CLIFF decomposition -> cell-type-specific drug sensitivity (PI_hat_nk).
# Loops over focus drugs, selects drug-predictive genes, runs cliff(mode="overall"),
# and builds the cell-type x drug sensitivity matrix.
# Outputs: F_CLIFF_GDSC, F_CLIFF_PDO, F_MATRIX_CELL_DRUG, and per-sample PI tables.
# Run:  <RSCRIPT> scripts/05_run_cliff.R
args <- commandArgs(trailingOnly = FALSE)
m <- grep("^--file=", args)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[m[1]])))
source(file.path(script_dir, "..", "config", "config.R"))

suppressPackageStartupMessages({
  library(Biobase); library(glmnet); library(reshape2); library(ClimbTheCliff)
  library(dplyr)
})
set.seed(SEED)
logf <- file.path(DIR_LOG, "05_run_cliff.log"); con <- file(logf, "wt"); sink(con, split = TRUE)
cat("=== 05_run_cliff start:", format(Sys.time()), "===\n")

run_cliff_domain <- function(climb_rds, bulk_rds, drug_rds, out_rds, label) {
  if (!file.exists(climb_rds) || !file.exists(bulk_rds) || !file.exists(drug_rds)) {
    cat("[skip]", label, "missing inputs\n"); return(NULL)
  }
  co   <- readRDS(climb_rds)
  bulk <- readRDS(bulk_rds)
  drug_df <- readRDS(drug_rds)
  stopifnot(all(c("sample", "drug", "auc") %in% colnames(drug_df)))
  # DepMap CERES 'dependency' is centered around 0 (often negative) and is NOT
  # an AUC in (0,1). cliff() computes log((1-mean_auc)/mean_auc), which is NaN
  # when mean(auc) is <= 0 or >= 1 -> pi_hat becomes NaN -> EM breaks.
  # When auc is not strictly inside (0,1) with a mean in (0,1), map each drug to
  # (0,1) via per-drug ranks: most negative (most sensitive) -> lowest AUC, so
  # direction matches GDSC AUC (low = sensitive) and the logit stays finite.
  .m <- mean(drug_df$auc, na.rm = TRUE)
  if (any(drug_df$auc <= 0 | drug_df$auc >= 1, na.rm = TRUE) ||
      isTRUE(.m <= 0) || isTRUE(.m >= 1)) {
    cat("  [", label, "] mapping non-(0,1) sensitivity to (0,1) via per-drug ranks",
        "(DepMap CERES dependency is not an AUC)\n")
    drug_df <- drug_df %>%
      dplyr::group_by(drug) %>%
      dplyr::mutate(auc = rank(auc, ties.method = "average") / (dplyr::n() + 1)) %>%
      dplyr::ungroup()
  }
  rm(.m)
  if (any(drug_df$auc < 0 | drug_df$auc > 1, na.rm = TRUE))
    cat("  WARNING: some auc outside [0,1] for", label, "-> recentered by cliff()\n")

  drugs <- sort(unique(drug_df$drug))
  cat("[", label, "] drugs to model:", length(drugs), ":", paste(drugs, collapse = ", "), "\n")
  bulk_expr <- exprs(bulk)

  pi_list <- list()       # per-drug: PI_hat_nk (samples x celltypes)
  sens_mean <- list()     # per-drug: colMeans (celltype -> mean sensitivity)
  for (d in drugs) {
    dd <- drug_df[drug_df$drug == d & !is.na(drug_df$auc), ]
    samples <- dd$sample
    samples <- intersect(samples, colnames(bulk_expr))
    if (length(samples) < 4) { cat("  skip", d, ": only", length(samples), "samples\n"); next }
    dd <- dd[match(samples, dd$sample), ]
    bulk_mat <- t(bulk_expr[, samples, drop = FALSE])   # samples x genes
    sel <- tryCatch(cliff_gene_selection(bulk_mat, dd$auc, min.genes = CLIFF_MIN_GENES),
                    error = function(e) NULL)
    if (is.null(sel) || length(sel) < CLIFF_MIN_GENES) {
      cat("  skip", d, ": gene selection returned too few genes\n"); next
    }
    # subset CLIMB expression outputs to selected genes
    # (restrict to genes actually present in the CLIMB high-res expression dims)
    avail <- dimnames(co$expr.highres)[[2]]
    sel <- intersect(sel, avail)
    if (length(sel) < CLIFF_MIN_GENES) {
      cat("  skip", d, ": only", length(sel), "selected genes present in CLIMB output\n"); next
    }
    co2 <- co
    co2$expr.highres <- co2$expr.highres[, sel, ]
    co2$expr.overall <- co2$expr.overall[sel, ]
    cr <- tryCatch(cliff(co2, dd, mode = "overall", cancer_pattern = CLIMB_CANCER_PATTERN),
                   error = function(e) {
                     cat("  cliff() error for", d, ":", conditionMessage(e), "\n"); NULL
                   })
    if (is.null(cr)) next
    pi <- cr[[1]]   # samples x celltypes
    pi_list[[d]] <- pi
    sens_mean[[d]] <- colMeans(pi, na.rm = TRUE)
    cat("  OK", d, "| n=", nrow(pi), "| celltypes:", ncol(pi),
        "| selected genes:", length(sel), "\n")
  }
  if (!length(sens_mean)) { cat("  no drugs modeled for", label, "\n"); return(NULL) }
  # cell-type x drug matrix of mean PI_hat_nk
  cts <- sort(unique(unlist(lapply(sens_mean, names))))
  mat <- sapply(sens_mean, function(v) v[match(cts, names(v))])
  rownames(mat) <- cts
  saveRDS(list(matrix = mat, per_sample = pi_list, celltypes = cts), out_rds)
  write.csv(mat, file.path(DIR_TAB, paste0("celltype_drug_matrix_", label, ".csv")))
  cat("  saved matrix", paste0("celltype_drug_matrix_", label, ".csv"),
      "(", nrow(mat), "celltypes x", ncol(mat), "drugs)\n")
  mat
}

m_gdsc  <- run_cliff_domain(F_CLIMB_GDSC,   F_BULK_GDSC_ES,   F_BULK_GDSC_DRUG,   F_CLIFF_GDSC,   "gdsc")
m_pdo   <- run_cliff_domain(F_CLIMB_PDO,    F_BULK_PDO_ES,    F_BULK_PDO_DRUG,    F_CLIFF_PDO,    "pdo")
m_depmap <- run_cliff_domain(F_CLIMB_DEPMAP, F_BULK_DEPMAP_ES, F_BULK_DEPMAP_DRUG, F_CLIFF_DEPMAP, "depmap")

# Merge domains into one cell-type x drug matrix (prefer PDO where both have a drug)
all_mats <- Filter(Negate(is.null), list(gdsc = m_gdsc, pdo = m_pdo, depmap = m_depmap))
if (length(all_mats)) {
  cts <- sort(unique(unlist(lapply(all_mats, rownames))))
  all_drugs <- sort(unique(unlist(lapply(all_mats, colnames))))
  merged <- matrix(NA_real_, nrow = length(cts), ncol = length(all_drugs),
                   dimnames = list(cts, all_drugs))
  for (nm in names(all_mats)) {
    mm <- all_mats[[nm]]
    for (r in rownames(mm)) for (cc in colnames(mm)) {
      if (is.na(merged[r, cc]) || nm == "pdo") merged[r, cc] <- mm[r, cc]
    }
  }
  write.csv(merged, F_MATRIX_CELL_DRUG)
  cat("Saved merged cell-type x drug matrix:", F_MATRIX_CELL_DRUG, "\n")
  print(round(merged, 3))
}

cat("=== 05_run_cliff done:", format(Sys.time()), "===\n")
sink(); close(con)

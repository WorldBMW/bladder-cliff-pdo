# scripts/07_validate.R
# Stage 2 / Section 4 validation analyses:
#   V1. PDO: predicted urothelial sensitivity (PI_hat_nk) vs measured bulk AUC (expect r>0.6)
#   V2. Cisplatin: fibroblast vs urothelial sensitivity contrast (expect fibroblast more resistant)
#   V3. TCGA: basal-like vs luminal predicted cisplatin AUC (expect basal higher = more resistant)
#   V4. IMvigor210: T/NK proportion vs ICB response (expect responders higher T/NK)
# Run:  <RSCRIPT> scripts/07_validate.R
args <- commandArgs(trailingOnly = FALSE)
m <- grep("^--file=", args)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[m[1]])))
source(file.path(script_dir, "..", "config", "config.R"))

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(tidyr)
})
logf <- file.path(DIR_LOG, "07_validate.log"); con <- file(logf, "wt"); sink(con, split = TRUE)
cat("=== 07_validate start:", format(Sys.time()), "===\n")

uro_cols <- function(cts) grep("Luminal|Basal|Proliferating|Urothelial", cts, value = TRUE)
summary_row <- data.frame(check = character(0), metric = character(0), value = numeric(0),
                          note = character(0), stringsAsFactors = FALSE)
add <- function(check, metric, value, note = "")
  summary_row <<- rbind(summary_row, data.frame(check = check, metric = metric,
                        value = round(value, 4), note = note, stringsAsFactors = FALSE))

# ---------- V1. PDO predicted vs measured + significance + permutation null ----------
if (file.exists(F_CLIFF_PDO) && file.exists(F_BULK_PDO_DRUG)) {
  cp <- readRDS(F_CLIFF_PDO)
  drug_df <- readRDS(F_BULK_PDO_DRUG)
  pi_list <- cp$per_sample

  N_PERM <- 1000
  set.seed(SEED)

  sig <- data.frame(drug = character(0), n = integer(0), r_obs = numeric(0),
                    p_onesided = numeric(0), p_twosided = numeric(0),
                    r_cellnull_mean = numeric(0), r_cellnull_median = numeric(0),
                    perm_p_cell = numeric(0),
                    r_sampnull_mean = numeric(0), perm_p_samp = numeric(0),
                    stringsAsFactors = FALSE)
  cellnull_list <- list()  # NC-A: shuffled cell-type labels (specificity)
  sampnull_list <- list()  # NC-B: shuffled sample labels (non-randomness)

  pdf(file.path(DIR_FIG, "validate_pdo_pred_vs_measured.pdf"), width = 7, height = 6)
  for (d in names(pi_list)) {
    pi <- pi_list[[d]]
    uc <- intersect(uro_cols(colnames(pi)), colnames(pi))
    if (!length(uc)) next
    pred <- rowMeans(pi[, uc, drop = FALSE], na.rm = TRUE)
    dd <- drug_df[drug_df$drug == d, ]
    mm <- merge(data.frame(sample = names(pred), pred = pred),
                dd[, c("sample", "auc")], by = "sample")
    if (nrow(mm) < 4) next

    # directional hypothesis: predicted resistant PI should track higher measured AUC (r>0)
    ct1 <- tryCatch(cor.test(mm$pred, mm$auc, method = "pearson", alternative = "greater"),
                    error = function(e) NULL)
    ct2 <- tryCatch(cor.test(mm$pred, mm$auc, method = "pearson", alternative = "two.sided"),
                    error = function(e) NULL)
    r <- if (is.null(ct1)) NA_real_ else unname(ct1$estimate)
    p1 <- if (is.null(ct1)) NA_real_ else ct1$p.value   # one-sided
    p2 <- if (is.null(ct2)) NA_real_ else ct2$p.value   # two-sided

    # --- negative control: shuffle which cell-type columns are "urothelial" ---
    # Randomly pick length(uc) columns (any cell types) as a placebo urothelial
    # signal; if the observed r is far in the right tail of this null, the signal
    # is specific to the urothelial identity rather than matrix structure.
    k <- length(uc); all_cols <- colnames(pi)
    # NC-A: shuffle which cell-type columns are "urothelial" -> specificity null
    cellnull <- replicate(N_PERM, {
      sel <- sample(all_cols, k)
      p_perm <- rowMeans(pi[, sel, drop = FALSE], na.rm = TRUE)
      mm_perm <- merge(data.frame(sample = names(p_perm), pred = p_perm),
                       dd[, c("sample", "auc")], by = "sample")
      if (nrow(mm_perm) < 4) return(NA_real_)
      cor(mm_perm$pred, mm_perm$auc, method = "pearson")
    })
    cellnull <- cellnull[!is.na(cellnull)]
    cellnull_list[[d]] <- cellnull
    perm_p_cell <- (sum(cellnull >= r) + 1) / (length(cellnull) + 1)
    # NC-B: shuffle AUC across samples -> non-randomness null (centers near 0)
    sampnull <- replicate(N_PERM, cor(pred, sample(mm$auc), method = "pearson"))
    sampnull_list[[d]] <- sampnull
    perm_p_samp <- (sum(sampnull >= r) + 1) / (length(sampnull) + 1)

    sig <- rbind(sig, data.frame(drug = d, n = nrow(mm), r_obs = round(r, 4),
                  p_onesided = signif(p1, 4), p_twosided = signif(p2, 4),
                  r_cellnull_mean = round(mean(cellnull), 4),
                  r_cellnull_median = round(median(cellnull), 4),
                  perm_p_cell = signif(perm_p_cell, 4),
                  r_sampnull_mean = round(mean(sampnull), 4),
                  perm_p_samp = signif(perm_p_samp, 4),
                  stringsAsFactors = FALSE))
    add("V1_PDO_cor", d, r,
        paste0("n=", nrow(mm), " | p1s=", signif(p1, 3),
               " | perm_cell=", signif(perm_p_cell, 3),
               " | perm_samp=", signif(perm_p_samp, 3)))

    p <- ggplot(mm, aes(pred, auc)) + geom_point(size = 2) +
      geom_smooth(method = "lm", se = FALSE) +
      ggtitle(paste0(d, "  (r=", round(r, 3), ", n=", nrow(mm),
                     ", p=", signif(p1, 3), ")")) +
      xlab("Predicted urothelial sensitivity (PI_hat)") + ylab("Measured bulk AUC")
    print(p)
  }
  dev.off()

  if (nrow(sig) >= 1) {
    sig$fdr_bh_1s <- signif(p.adjust(sig$p_onesided, method = "BH"), 4)
    sig$fdr_bh_2s <- signif(p.adjust(sig$p_twosided, method = "BH"), 4)
    sig$fdr_perm_cell <- signif(p.adjust(sig$perm_p_cell, method = "BH"), 4)
    sig$fdr_perm_samp <- signif(p.adjust(sig$perm_p_samp, method = "BH"), 4)
    sig <- sig[, c("drug","n","r_obs","p_onesided","fdr_bh_1s","p_twosided","fdr_bh_2s",
                   "r_cellnull_mean","r_cellnull_median","perm_p_cell","fdr_perm_cell",
                   "r_sampnull_mean","perm_p_samp","fdr_perm_samp")]
    write.csv(sig, file.path(DIR_TAB, "v1_significance.csv"), row.names = FALSE)

    # --- aggregate direction test: binomial on sign of r across drugs ---
    n_pos <- sum(sig$r_obs > 0, na.rm = TRUE); n_tot <- nrow(sig)
    binom <- binom.test(n_pos, n_tot, p = 0.5, alternative = "greater")

    # --- figure: both null distributions for representative focus drugs ---
    rep_drugs <- intersect(c("Cisplatin","Gemcitabine","5-Fluorouracil",
                             "Vinblastine","Docetaxel","Doxorubicin"), sig$drug)
    if (length(rep_drugs)) {
      pdf(file.path(DIR_FIG, "validate_v1_permutation_null.pdf"),
          width = 11, height = 7)
      nc <- 4; nr <- ceiling(length(rep_drugs) / (nc / 2))
      par(mfrow = c(nr, nc), mar = c(4, 4, 3, 1))
      for (d in rep_drugs) {
        hist(sampnull_list[[d]], breaks = 30, col = "grey85", border = "white",
             main = paste0(d, ": sample-shuffle"),
             xlab = "Pearson r", ylab = "frequency", xlim = c(-1, 1))
        abline(v = sig$r_obs[sig$drug == d], col = "red", lwd = 2)
        legend("topleft", legend = c("null", "observed"),
               fill = c("grey85", "red"), bty = "n", cex = 0.75)
        mtext(paste0("perm_p=", signif(sig$perm_p_samp[sig$drug == d], 3)),
              side = 3, line = 0, cex = 0.7)
        hist(cellnull_list[[d]], breaks = 30, col = "grey85", border = "white",
             main = paste0(d, ": cell-label shuffle"),
             xlab = "Pearson r", ylab = "frequency", xlim = c(-0.3, 1))
        abline(v = sig$r_obs[sig$drug == d], col = "red", lwd = 2)
        legend("topleft", legend = c("null", "observed"),
               fill = c("grey85", "red"), bty = "n", cex = 0.75)
        mtext(paste0("perm_p=", signif(sig$perm_p_cell[sig$drug == d], 3),
                     " | r_obs=", round(sig$r_obs[sig$drug == d], 3)),
              side = 3, line = 0, cex = 0.7)
      }
      dev.off()
    }

    # --- figure: observed r vs both nulls across all drugs ---
    pdf(file.path(DIR_FIG, "validate_v1_observed_vs_null.pdf"), width = 7, height = 6)
    lim <- range(c(sig$r_obs, sig$r_cellnull_median, sig$r_sampnull_mean), na.rm = TRUE)
    plot(NA, xlim = lim, ylim = lim,
         xlab = "null r (permutation)", ylab = "observed urothelial r",
         main = "V1: observed r vs permutation nulls (each point = one drug)")
    points(sig$r_sampnull_mean, sig$r_obs, pch = 19, col = "tomato")
    points(sig$r_cellnull_median, sig$r_obs, pch = 17, col = "steelblue")
    abline(0, 1, lty = 2, col = "grey50")
    abline(h = 0, lty = 3, col = "grey70"); abline(v = 0, lty = 3, col = "grey70")
    legend("topleft",
           legend = c("sample-shuffle null (non-randomness)",
                      "cell-label shuffle null (specificity)", "y = x"),
           pch = c(19, 17, NA), lty = c(NA, NA, 2),
           col = c("tomato", "steelblue", "grey50"), bty = "n", cex = 0.8)
    dev.off()

    add("V1_overall", "n_drugs", n_tot, "drugs modeled")
    add("V1_overall", "n_positive_r", n_pos,
        paste0("direction correct; binomial p=", signif(binom$p.value, 4)))
    add("V1_overall", "binomial_sign_p", binom$p.value, "all drugs r>0 under H0 p=0.5")
    add("V1_overall", "mean_observed_r", mean(sig$r_obs), "")
    add("V1_overall", "mean_cellnull_r", mean(sig$r_cellnull_mean),
        "NC-A: shuffled cell-type labels (specificity)")
    add("V1_overall", "mean_sampnull_r", mean(sig$r_sampnull_mean),
        "NC-B: shuffled sample labels (non-randomness)")
    add("V1_overall", "n_fdr_1s_lt_0.05", sum(sig$fdr_bh_1s < 0.05, na.rm = TRUE), "BH-FDR one-sided")
    add("V1_overall", "n_fdr_2s_lt_0.05", sum(sig$fdr_bh_2s < 0.05, na.rm = TRUE), "BH-FDR two-sided")
    add("V1_overall", "n_perm_cell_lt_0.05", sum(sig$perm_p_cell < 0.05, na.rm = TRUE),
        "cell-label specificity (one-sided)")
    add("V1_overall", "n_perm_samp_lt_0.05", sum(sig$perm_p_samp < 0.05, na.rm = TRUE),
        "sample-label non-randomness (one-sided)")
    add("V1_overall", "n_obs_gt_cellnull", sum(sig$r_obs > sig$r_cellnull_median, na.rm = TRUE),
        "urothelial beats cell-label placebo")

    cat("V1 significance table: results/tables/v1_significance.csv\n")
    cat("  sign test:", n_pos, "/", n_tot, "positive | binomial p =",
        signif(binom$p.value, 4), "\n")
    cat("  mean obs r =", round(mean(sig$r_obs), 3),
        "| cell-null =", round(mean(sig$r_cellnull_mean), 3),
        "| samp-null =", round(mean(sig$r_sampnull_mean), 3), "\n")
    cat("  FDR1s<0.05:", sum(sig$fdr_bh_1s < 0.05, na.rm = TRUE), "/", n_tot,
        "| FDR2s<0.05:", sum(sig$fdr_bh_2s < 0.05, na.rm = TRUE), "/", n_tot, "\n")
    cat("  perm_cell<0.05:", sum(sig$perm_p_cell < 0.05, na.rm = TRUE), "/", n_tot,
        "| perm_samp<0.05:", sum(sig$perm_p_samp < 0.05, na.rm = TRUE), "/", n_tot, "\n")
  }
  cat("V1 PDO correlations:\n"); print(setNames(sig$r_obs, sig$drug))
} else cat("V1 skipped (missing PDO cliff output / drug data)\n")

# ---------- V2. fibroblast vs urothelial cisplatin ----------
if (file.exists(F_MATRIX_CELL_DRUG)) {
  mat <- as.matrix(read.csv(F_MATRIX_CELL_DRUG, row.names = 1, check.names = FALSE))
  cis <- grep("(?i)cisplatin", colnames(mat), perl = TRUE, value = TRUE)
  if (length(cis)) {
    col <- mat[, cis[1]]
    uro <- mean(col[uro_cols(names(col))], na.rm = TRUE)
    fib <- col["Fibroblast"]
    add("V2_cisplatin", "urothelial_mean_PI", uro, "higher=more resistant")
    add("V2_cisplatin", "fibroblast_PI", fib, "higher=more resistant")
    add("V2_cisplatin", "fibroblast_minus_uro", fib - uro, "positive => fibroblast more resistant")
    cat("V2 cisplatin: urothelial PI =", round(uro, 3), "| fibroblast PI =", round(fib, 3), "\n")
    # barplot across focus drugs
    fc <- intersect(colnames(mat), unique(c(grep(FOCUS_DRUG_REGEX, colnames(mat), perl = TRUE, value = TRUE), "cisplatin","gemcitabine")))
    if (length(fc)) {
      pdf(file.path(DIR_FIG, "validate_celltype_drug_contrast.pdf"), width = 8, height = 5)
      sub <- mat[unique(c(uro_cols(rownames(mat)), "Fibroblast")), fc, drop = FALSE]
      barplot(sub, beside = TRUE, col = rainbow(nrow(sub)), legend.text = rownames(sub),
              las = 2, main = "Cell-type-specific drug sensitivity (PI_hat_nk)", ylab = "mean PI (higher=more resistant)")
      dev.off()
    }
  }
} else cat("V2 skipped (missing matrix)\n")

# ---------- V3. TCGA basal vs luminal ----------
if (file.exists(F_CLIFF_TCGA) && file.exists(F_CLIMB_TCGA)) {
  pred <- readRDS(F_CLIFF_TCGA)
  co <- readRDS(F_CLIMB_TCGA)
  props <- as.data.frame(co$props.corrected)
  cis <- grep("(?i)cisplatin", colnames(pred), perl = TRUE, value = TRUE)
  if (length(cis) && all(c("Basal","Luminal") %in% colnames(props))) {
    df <- data.frame(patient = rownames(pred),
                     pred_cisplatin = pred[, cis[1]],
                     basal_prop = props$Basal, luminal_prop = props$Luminal)
    df$basal_like <- with(df, ifelse(basal_prop > luminal_prop, "Basal-like", "Luminal-like"))
    add("V3_TCGA", "basal_mean_pred_cisplatin", mean(df$pred_cisplatin[df$basal_like=="Basal-like"], na.rm = TRUE))
    add("V3_TCGA", "luminal_mean_pred_cisplatin", mean(df$pred_cisplatin[df$basal_like=="Luminal-like"], na.rm = TRUE))
    tt <- tryCatch(t.test(pred_cisplatin ~ basal_like, data = df), error = function(e) NULL)
    if (!is.null(tt)) add("V3_TCGA", "basal_vs_luminal_p", tt$p.value, "Welch t-test")
    write.csv(df, file.path(DIR_TAB, "tcga_basal_luminal_prediction.csv"), row.names = FALSE)
    pdf(file.path(DIR_FIG, "validate_tcga_basal_luminal.pdf"), width = 5, height = 5)
    print(ggplot(df, aes(basal_like, pred_cisplatin, fill = basal_like)) +
            geom_boxplot() + geom_jitter(width = 0.15, alpha = 0.5) +
            ggtitle("TCGA-BLCA predicted cisplatin AUC") + ylab("predicted AUC (higher=more resistant)"))
    dev.off()
    cat("V3 TCGA basal vs luminal cisplatin prediction done.\n")
  }
} else cat("V3 skipped (missing TCGA outputs)\n")

# ---------- V4. IMvigor210 T/NK vs ICB response ----------
imv_co <- file.path(DIR_PROC, "climb_imvigor_output.rds")
imv_rse <- file.path(DIR_RAW, "imvigor210", "IMvigor210_se.rds")
if (file.exists(imv_co) && file.exists(imv_rse)) {
  co <- readRDS(imv_co); rse <- readRDS(imv_rse)
  props <- as.data.frame(co$props.corrected)
  cd <- as.data.frame(SummarizedExperiment::colData(rse))
  if ("T_NK" %in% colnames(props)) {
    resp_col <- grep("(?i)response|phenotype|Best", colnames(cd), perl = TRUE, value = TRUE)[1]
    if (!is.na(resp_col)) {
      df <- data.frame(sample = rownames(props), T_NK = props$T_NK,
                       response = as.character(cd[rownames(props), resp_col]))
      df$responder <- grepl("(?i)CR|PR|complete|partial", df$response, perl = TRUE)
      add("V4_IMvigor", "T_NK_responder_mean", mean(df$T_NK[df$responder], na.rm = TRUE))
      add("V4_IMvigor", "T_NK_nonresponder_mean", mean(df$T_NK[!df$responder], na.rm = TRUE))
      write.csv(df, file.path(DIR_TAB, "imvigor_tnk_vs_response.csv"), row.names = FALSE)
      pdf(file.path(DIR_FIG, "validate_imvigor_tnk_response.pdf"), width = 5, height = 5)
      print(ggplot(df, aes(responder, T_NK, fill = responder)) +
              geom_boxplot() + geom_jitter(width = 0.15, alpha = 0.5) +
              ggtitle("IMvigor210: T/NK proportion vs ICB response"))
      dev.off()
      cat("V4 IMvigor210 done.\n")
    }
  }
} else cat("V4 skipped (missing IMvigor outputs)\n")

write.csv(summary_row, file.path(DIR_TAB, "validation_summary.csv"), row.names = FALSE)
cat("\n=== validation summary ===\n"); print(summary_row)
cat("=== 07_validate done:", format(Sys.time()), "===\n")
sink(); close(con)

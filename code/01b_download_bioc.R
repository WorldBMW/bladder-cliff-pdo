# scripts/01b_download_bioc.R
# Download non-GEO public datasets via R/Bioconductor packages (non-S3 hosts):
#   - TCGA-BLCA bulk RNA-seq + clinical  (TCGAbiolinks -> GDC API)
#   - GDSC bladder cell-line expression + drug response  (PharmacoGx / depmap)
#   - IMvigor210 (Mariathasan 2018) counts + ICB response  (easierData -> ExperimentHub)
# Each source is wrapped in tryCatch; failures are logged but do not abort the script.
# Run:  <RSCRIPT> scripts/01b_download_bioc.R
args <- commandArgs(trailingOnly = FALSE)
m <- grep("^--file=", args)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[m[1]])))
source(file.path(script_dir, "..", "config", "config.R"))

logf <- file.path(DIR_LOG, "01b_download_bioc.log"); con <- file(logf, "wt"); sink(con, split = TRUE)
cat("=== 01b_download_bioc start:", format(Sys.time()), "===\n")
options(timeout = 600)

results <- list()

# ---------- 1. TCGA-BLCA via TCGAbiolinks (GDC API) ----------
dir.create(file.path(DIR_RAW, "tcga"), recursive = TRUE, showWarnings = FALSE)
tcga_file <- file.path(DIR_RAW, "tcga", "TCGA_BLCA_rse.rds")
res <- tryCatch({
  suppressPackageStartupMessages(library(TCGAbiolinks))
  q <- GDCquery(project = "TCGA-BLCA",
                data.category = "Transcriptome Profiling",
                data.type = "Gene Expression Quantification",
                workflow.type = "STAR - Counts")
  cat("TCGA-BLCA samples found:", length(unique(q$results[[1]]$cases.submitter_id)), "\n")
  GDCdownload(q, directory = file.path(DIR_RAW, "tcga"), method = "api")
  rse <- GDCprepare(q, directory = file.path(DIR_RAW, "tcga"), summarizedExperiment = TRUE)
  saveRDS(rse, tcga_file)
  paste("OK saved", tcga_file, "n=", ncol(rse))
}, error = function(e) paste("FAIL:", conditionMessage(e)))
results$TCGA_BLCA <- res; cat("[TCGA_BLCA]", res, "\n")

# ---------- 2. GDSC bladder (expression + drug) via PharmacoGx ----------
dir.create(file.path(DIR_RAW, "gdsc"), recursive = TRUE, showWarnings = FALSE)
gdsc_file <- file.path(DIR_RAW, "gdsc", "GDSC_bladder.rds")
res <- tryCatch({
  suppressPackageStartupMessages(library(PharmacoGx))
  psets <- PharmacoGx::availablePSets()
  cat("Available PSets (first 10):\n"); print(head(psets[, 1:2], 10))
  # pick latest GDSC
  gdsc_name <- as.character(psets$Dataset[grepl("^GDSC", psets$Dataset)])[1]
  if (is.na(gdsc_name)) gdsc_name <- "GDSC"
  cat("Downloading PSet:", gdsc_name, "\n")
  pset <- downloadPSet(gdsc_name, saveDir = file.path(DIR_RAW, "gdsc"))
  saveRDS(pset, file.path(DIR_RAW, "gdsc", "GDSC_pset.rds"))
  # filter to bladder cancer cell lines
  ci <- cellInfo(pset)
  bladd <- ci$cellid[grepl("bladder", ci$tissue, ignore.case = TRUE)]
  cat("Bladder cell lines in GDSC:", length(bladd), "\n")
  expr_se <- summarizeMolecularProfiles(pset, cells = bladd, mDataType = "rna")
  sens <- NULL
  for (sm in c("auc_recomputed", "auc_published", "auc")) {
    sens <- tryCatch(drugSensitivitySig(pset, cells = bladd, sensitivity.measure = sm),
                     error = function(e) NULL)
    if (!is.null(sens) && length(sens) > 0) { cat("GDSC sensitivity measure:", sm, "\n"); break }
    sens <- NULL
  }
  saveRDS(list(expr = expr_se, sensitivity = sens, cellInfo = ci[ci$cellid %in% bladd, ]),
          gdsc_file)
  paste("OK bladder cell lines =", length(bladd))
}, error = function(e) paste("FAIL:", conditionMessage(e)))
results$GDSC <- res; cat("[GDSC]", res, "\n")

# ---------- 2b. DepMap/CCLE expression via depmap (fallback/extra) ----------
depmap_file <- file.path(DIR_RAW, "depmap", "depmap_bladder.rds")
res <- tryCatch({
  suppressPackageStartupMessages(library(depmap))
  meta <- depmap::depmap_metadata()
  bladd <- meta$depmap_id[grepl("bladder", meta$lineage, ignore.case = TRUE) |
                          grepl("bladder", meta$primary_disease, ignore.case = TRUE)]
  cat("Bladder DepMap IDs:", length(bladd), "\n")
  tpm <- depmap::depmap_TPM()
  tpm_bl <- tpm[tpm$depmap_id %in% bladd, ]
  dir.create(file.path(DIR_RAW, "depmap"), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(TPM = tpm_bl, metadata = meta[meta$depmap_id %in% bladd, ]), depmap_file)
  # matched drug sensitivity (PRISM repurposing AUC) -> used by 03 as training drug response
  ds <- depmap::depmap_drug_sensitivity()
  ds_bl <- ds[ds$depmap_id %in% bladd, ]
  saveRDS(ds_bl, file.path(DIR_RAW, "depmap", "depmap_drug.rds"))
  paste("OK bladder cell lines =", length(bladd), "| drug rows =", nrow(ds_bl))
}, error = function(e) paste("FAIL:", conditionMessage(e)))
results$DepMap <- res; cat("[DepMap]", res, "\n")

# ---------- 3. IMvigor210 via easierData (ExperimentHub) ----------
imv_file <- file.path(DIR_RAW, "imvigor210", "IMvigor210_se.rds")
res <- tryCatch({
  suppressPackageStartupMessages(library(easierData))
  se <- easierData::get_Mariathasan2018_PDL1_treatment()
  dir.create(file.path(DIR_RAW, "imvigor210"), recursive = TRUE, showWarnings = FALSE)
  saveRDS(se, imv_file)
  paste("OK samples =", ncol(se))
}, error = function(e) paste("FAIL:", conditionMessage(e)))
results$IMvigor210 <- res; cat("[IMvigor210]", res, "\n")

cat("\n=== SUMMARY ===\n")
for (n in names(results)) cat(sprintf("%-12s %s\n", n, results[[n]]))
cat("=== 01b done:", format(Sys.time()), "===\n")
sink(); close(con)

# scripts/03_prepare_bulk.R
# Stage 1, Step 2-3 prep: assemble bulk ExpressionSets + matched drug-response tables.
#   (A) GDSC/DepMap bladder cancer cell lines  -> F_BULK_GDSC_ES, F_BULK_GDSC_DRUG
#   (B) GSE103990 + GSE280749 PDO organoids     -> F_BULK_PDO_ES,  F_BULK_PDO_DRUG
# Run:  <RSCRIPT> scripts/03_prepare_bulk.R
args <- commandArgs(trailingOnly = FALSE)
m <- grep("^--file=", args)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[m[1]])))
source(file.path(script_dir, "..", "config", "config.R"))

suppressPackageStartupMessages({
  library(Biobase); library(SummarizedExperiment); library(SingleCellExperiment)
  library(dplyr); library(readr); library(stringr); library(matrixStats)
})
logf <- file.path(DIR_LOG, "03_prepare_bulk.log"); con <- file(logf, "wt"); sink(con, split = TRUE)
cat("=== 03_prepare_bulk start:", format(Sys.time()), "===\n")

# ---------- helpers ----------
ensembl_to_symbol <- function(ids) {
  # strip version, map Ensembl -> HGNC symbol; keep original id where unmapped
  base <- sub("\\.[0-9]+$", "", ids)
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) return(toupper(base))
  map <- tryCatch(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
           keys = base, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"),
           error = function(e) NULL)
  if (is.null(map)) return(toupper(base))
  out <- unname(map); out[is.na(out)] <- base[is.na(out)]
  out
}
to_hgnc_rows <- function(mat) {
  rns <- rownames(mat)
  if (any(grepl("^ENS", rns))) {
    cat("  mapping Ensembl -> symbol for", nrow(mat), "features\n")
    sym <- ensembl_to_symbol(rns)
    mat <- mat[!duplicated(sym) & sym != "", ]
    rownames(mat) <- sym[!duplicated(sym) & sym != ""]
  } else {
    rownames(mat) <- toupper(rownames(mat))  # harmonize case
  }
  mat
}
mat_to_es <- function(mat, pdata = NULL) {
  mat <- as.matrix(mat)
  if (is.null(pdata)) pdata <- data.frame(row.names = colnames(mat))
  pdata <- pdata[colnames(mat), , drop = FALSE]
  fdata <- data.frame(gene = rownames(mat), row.names = rownames(mat))
  ExpressionSet(assayData = mat, phenoData = AnnotatedDataFrame(pdata),
                featureData = AnnotatedDataFrame(fdata))
}

# =====================================================================
# (A) GDSC / DepMap bladder cancer cell lines
# =====================================================================
gdsc_ok <- FALSE
gdsc_rds <- file.path(DIR_RAW, "gdsc", "GDSC_bladder.rds")
if (file.exists(gdsc_rds)) {
  cat("Loading GDSC bladder from", gdsc_rds, "\n")
  G <- readRDS(gdsc_rds)
  expr_se <- G$expr
  # expression matrix: genes x cell lines
  emat <- assay(expr_se)
  emat <- to_hgnc_rows(emat)
  # drug sensitivity -> long table sample/drug/auc
  sens <- G$sensitivity
  drug_df <- NULL
  if (!is.null(sens) && length(sens) > 0) {
    if (length(dim(sens)) == 3) sens <- sens[, , 1]   # collapse measure dimension
    if (is.matrix(sens)) {
      drug_df <- reshape2::melt(sens, varnames = c("sample", "drug"), value.name = "auc")
    } else if (is.data.frame(sens)) {
      drug_df <- as.data.frame(sens) %>%
        transmute(sample = as.character(.data[[1]]),
                  drug   = as.character(.data[[2]]),
                  auc    = as.numeric(.data[[3]]))
    }
  }
  if (is.null(drug_df) || !all(c("sample","drug","auc") %in% colnames(drug_df)) || nrow(drug_df) == 0) {
    cat("GDSC: no usable AUC drug-response table -> skip GDSC domain.\n")
  } else {
    drug_df <- drug_df[!is.na(drug_df$auc), ]
    drug_df <- drug_df[grepl(FOCUS_DRUG_REGEX, drug_df$drug, perl = TRUE), ]
    common <- intersect(colnames(emat), unique(drug_df$sample))
    cat("GDSC bladder: cell lines with expr+focus-drug =", length(common),
        "| drug pairs =", sum(drug_df$sample %in% common), "\n")
    if (length(common) >= 4) {
      emat <- emat[, common, drop = FALSE]
      drug_df <- drug_df[drug_df$sample %in% common, ]
      pd <- data.frame(sample = common, row.names = common, source = "GDSC")
      saveRDS(mat_to_es(emat, pd), F_BULK_GDSC_ES)
      saveRDS(drug_df, F_BULK_GDSC_DRUG)
      write.csv(drug_df, file.path(DIR_TAB, "gdsc_bladder_drugdata.csv"), row.names = FALSE)
      gdsc_ok <- TRUE
    } else cat("GDSC: only", length(common), "matched cell lines (<4) -> skip.\n")
  }
} else {
  cat("GDSC file missing:", gdsc_rds, "-> run 01b_download_bioc.R first.\n")
}

# DepMap-only fallback expression (if GDSC PSet unavailable)
depmap_rds <- file.path(DIR_RAW, "depmap", "depmap_bladder.rds")
if (!gdsc_ok && file.exists(depmap_rds)) {
  cat("Using DepMap/CCLE TPM as bulk (no matched drug in this path).\n")
  D <- readRDS(depmap_rds)
  tpm <- D$TPM  # long tibble: gene, depmap_id, expression?
  print(head(tpm))
  # shape depends on depmap version; leave for manual inspection
}

# =====================================================================
# (B) GSE103990 + GSE280749 organoid bulk
# =====================================================================
read_gene_matrix <- function(path) {
  # read a gzipped/plain counts/fpkm table. Robust to GTF-derived tables where
  # the first columns are annotation (source, gene_id, gene_type, gene_name, ...)
  # and only the later columns are per-sample counts.
  if (!file.exists(path)) return(NULL)
  df <- data.table::fread(path, header = TRUE, sep = "\t", showProgress = FALSE,
                          data.table = FALSE)
  # pick the gene-identifier column (prefer stable ids; fall back to first col)
  gcol <- intersect(c("gene_id", "Geneid", "gene", "gene_name", "symbol",
                      "GeneSymbol", "gene_symbol", "external_gene_name"),
                    colnames(df))
  gcol <- if (length(gcol)) gcol[1] else colnames(df)[1]
  genes <- as.character(df[[gcol]])
  df[[gcol]] <- NULL
  # keep only numeric (sample) columns, drop annotation columns
  numcols <- vapply(df, is.numeric, logical(1))
  if (!any(numcols)) { warning("no numeric columns in ", path); return(NULL) }
  mat <- as.matrix(df[, numcols, drop = FALSE])
  rownames(mat) <- genes
  # collapse duplicate gene ids (e.g. duplicated symbols) by summing counts
  if (anyDuplicated(rownames(mat))) {
    mat <- rowsum(mat, group = rownames(mat), reorder = FALSE)
  }
  mat
}

eso <- list()
drug_tables <- list()

# GSE103990 (Lee et al. 2018, Cell): 11 bladder PDO lines with matched drug AUC.
# Counts columns are MS-coded; series matrix maps MS -> organoid line (SCBO-X).
# rownames are "ENSG..._SYMBOL" -> extract the symbol. Multiple organoid passages
# of the same line are averaged to one expression profile matched to the line AUC.
# Run scripts/03a_prep_gse103990.py first to generate the map + drug CSV.
g103 <- file.path(DIR_RAW, "geo", "GSE103990", "GSE103990_Normalized_counts.txt.gz")
map103 <- file.path(DIR_RAW, "geo", "GSE103990", "GSE103990_ms_to_line.csv")
if (file.exists(g103) && file.exists(map103)) {
  m1 <- read_gene_matrix(g103)
  # "ENSG00000000003_TSPAN6" -> "TSPAN6"
  rownames(m1) <- sub("^[^_]+_", "", rownames(m1))
  m1 <- m1[rownames(m1) != "", , drop = FALSE]
  if (anyDuplicated(rownames(m1))) m1 <- rowsum(m1, group = rownames(m1), reorder = FALSE)
  map_df <- readr::read_csv(map103, show_col_types = FALSE)
  ms2line <- setNames(as.character(map_df$line), as.character(map_df$ms))
  keep <- intersect(colnames(m1), names(ms2line))
  m1 <- m1[, keep, drop = FALSE]
  colnames(m1) <- ms2line[colnames(m1)]
  lines <- sort(unique(colnames(m1)))
  m1_avg <- vapply(lines, function(ln) {
    idx <- which(colnames(m1) == ln)
    if (length(idx) == 1) m1[, idx] else rowMeans(m1[, idx, drop = FALSE])
  }, numeric(nrow(m1)))
  rownames(m1_avg) <- rownames(m1)
  m1_avg <- to_hgnc_rows(m1_avg)   # non-ENS symbols -> toupper + dedupe
  cat("GSE103990:", nrow(m1_avg), "genes x", ncol(m1_avg),
      "organoid lines (averaged across passages)\n")
  pd1 <- data.frame(sample = colnames(m1_avg), row.names = colnames(m1_avg), source = "GSE103990")
  eso[["GSE103990"]] <- mat_to_es(m1_avg, pd1)
  drug_csv <- file.path(DIR_RAW, "geo", "GSE103990", "GSE103990_drug_response.csv")
  if (file.exists(drug_csv)) {
    d1 <- readr::read_csv(drug_csv, show_col_types = FALSE)
    drug_tables[["GSE103990"]] <- d1
    cat("  GSE103990 drug pairs:", nrow(d1),
        "| lines:", length(unique(d1$sample)),
        "| drugs:", length(unique(d1$drug)), "\n")
  } else {
    cat("NOTE: GSE103990 drug-response CSV not found; run 03a_prep_gse103990.py.\n")
  }
} else {
  cat("GSE103990 counts or ms_to_line map missing -> skip (run 01_download_data.py + 03a).\n")
}

# GSE280749
g280 <- file.path(DIR_RAW, "geo", "GSE280749", "GSE280749_rnaseq_deseq_global_counts_raw.tsv.gz")
if (file.exists(g280)) {
  m2 <- read_gene_matrix(g280)
  m2 <- to_hgnc_rows(m2)
  cat("GSE280749:", nrow(m2), "genes x", ncol(m2), "organoids\n")
  pd2 <- data.frame(sample = colnames(m2), row.names = colnames(m2), source = "GSE280749")
  eso[["GSE280749"]] <- mat_to_es(m2, pd2)
  drug_csv2 <- file.path(DIR_RAW, "geo", "GSE280749", "GSE280749_drug_response.csv")
  if (file.exists(drug_csv2)) {
    drug_tables[["GSE280749"]] <- readr::read_csv(drug_csv2, show_col_types = FALSE)
  } else {
    cat("NOTE: GSE280749 drug-response CSV not found at", drug_csv2, "\n")
  }
}

if (length(eso)) {
  # merge organoid ExpressionSets by common genes
  common_genes <- Reduce(intersect, lapply(eso, function(e) rownames(exprs(e))))
  cat("Common genes across PDO bulks:", length(common_genes), "\n")
  es_list <- lapply(eso, function(e) e[common_genes, ])
  # unname(): a named list would pass element names as combine() argument names,
  # leaving x/y unmatched -> "missing argument x".
  combined <- if (length(es_list) == 1) es_list[[1]] else do.call(Biobase::combine, unname(es_list))
  saveRDS(combined, F_BULK_PDO_ES)
  cat("Combined PDO bulk:", nrow(combined), "genes x", ncol(combined), "samples\n")
  if (length(drug_tables)) {
    # coerce types + drop placeholder tables (0 rows) so bind_rows() does not
    # fail on double-vs-character auc mismatches (e.g. GSE280749 header-only CSV).
    drug_tables <- lapply(drug_tables, function(d) {
      if (is.null(d) || nrow(d) == 0) return(NULL)
      d$auc <- suppressWarnings(as.numeric(d$auc))
      d$sample <- as.character(d$sample)
      d$drug <- as.character(d$drug)
      d <- d[!is.na(d$auc) & d$sample != "", c("sample", "drug", "auc")]
      if (nrow(d) == 0) NULL else d
    })
    drug_tables <- Filter(Negate(is.null), drug_tables)
    if (length(drug_tables)) {
      all_drug <- bind_rows(drug_tables)
      saveRDS(all_drug, F_BULK_PDO_DRUG)
      write.csv(all_drug, file.path(DIR_TAB, "pdo_drugdata.csv"), row.names = FALSE)
      cat("PDO drug pairs:", nrow(all_drug),
          "| lines:", length(unique(all_drug$sample)),
          "| drugs:", length(unique(all_drug$drug)), "\n")
    } else cat("No usable PDO drug pairs after type cleanup.\n")
  }
}

cat("=== 03_prepare_bulk done:", format(Sys.time()), "===\n")
sink(); close(con)

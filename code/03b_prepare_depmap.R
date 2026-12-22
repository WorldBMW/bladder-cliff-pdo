# scripts/03b_prepare_depmap.R
# Build the DepMap/CCLE bladder-cancer domain from directly-downloaded .rda
# files (metadata_22Q2, TPM_22Q2, drug_sensitivity_21Q2).
# Produces:
#   F_BULK_DEPMAP_ES   = ExpressionSet (genes x bladder cell lines), log2(TPM+1)
#   F_BULK_DEPMAP_DRUG = data.frame(sample, drug, auc) long format, focus drugs
# These feed 04 (CLIMB) and 05 (CLIFF) as a matched expression x drug domain,
# standing in for the unavailable GDSC PSet.
# Run:  <RSCRIPT> scripts/03b_prepare_depmap.R
args <- commandArgs(trailingOnly = FALSE)
m <- grep("^--file=", args)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[m[1]])))
source(file.path(script_dir, "..", "config", "config.R"))

suppressPackageStartupMessages({
  library(Biobase); library(reshape2); library(dplyr)
})
set.seed(SEED)
logf <- file.path(DIR_LOG, "03b_prepare_depmap.log"); con <- file(logf, "wt"); sink(con, split = TRUE)
cat("=== 03b_prepare_depmap start:", format(Sys.time()), "===\n")

dep_dir <- file.path(DIR_RAW, "depmap")
f_meta <- file.path(dep_dir, "metadata_22Q2.rda")
f_tpm  <- file.path(dep_dir, "TPM_22Q2.rda")
f_drug <- file.path(dep_dir, "drug_sensitivity_21Q2.rda")
for (f in c(f_meta, f_tpm, f_drug))
  if (!file.exists(f)) { cat("MISSING", f, "-> cannot build DepMap domain.\n"); sink(); close(con); quit("no", 0) }

load_obj <- function(f) {
  e <- new.env(); load(f, envir = e)
  objs <- ls(e)
  isdf <- sapply(objs, function(o) is.data.frame(get(o, e)))
  get(objs[if (any(isdf)) which(isdf)[1] else 1], e)
}

# ---------- metadata: identify bladder lines ----------
meta <- load_obj(f_meta)
cat("metadata dim:", paste(dim(meta), collapse = " x "),
    "| cols:", paste(colnames(meta), collapse = "|"), "\n")
id_col <- grep("depmap_id|^model_id$|^cell_line$", colnames(meta), value = TRUE)[1]
lineage_cols <- grep("lineage|primary_disease|^disease$|cancer_type", colnames(meta),
                     value = TRUE, ignore.case = TRUE)
cat("id_col:", id_col, "| lineage_cols:", paste(lineage_cols, collapse = ","), "\n")
text <- do.call(paste, c(meta[, lineage_cols, drop = FALSE], sep = " "))
bladd <- meta[[id_col]][grepl("bladder", text, ignore.case = TRUE)]
cat("bladder lines:", length(bladd), "\n")
stopifnot(length(bladd) > 0)

# ---------- TPM -> bulk ExpressionSet ----------
tpm <- load_obj(f_tpm)
cat("TPM dim:", paste(dim(tpm), collapse = " x "),
    "| cols:", paste(colnames(tpm), collapse = "|"), "\n")
tpm_id <- grep("^depmap_id$|^model_id$", colnames(tpm), value = TRUE)[1]
# depmap TPM has BOTH "gene" ("TSPAN6 (7105)") and "gene_name" ("TSPAN6");
# prefer the clean symbol column so it intersects with the sc reference.
gene_col <- grep("^gene_name$", colnames(tpm), value = TRUE)[1]
if (is.na(gene_col)) gene_col <- grep("gene_symbol|^symbol$|^gene$", colnames(tpm), value = TRUE)[1]
val_col  <- grep("^rna_expression$|^tpm$|^expression$|^value$", colnames(tpm),
                 value = TRUE, ignore.case = TRUE)[1]
cat("TPM id_col:", tpm_id, "| gene_col:", gene_col, "| val_col:", val_col, "\n")
tpm_bl <- tpm[tpm[[tpm_id]] %in% bladd, , drop = FALSE]
tpm_bl <- tpm_bl[!is.na(tpm_bl[[gene_col]]) & nzchar(tpm_bl[[gene_col]]), ]
cat("bladder TPM rows:", nrow(tpm_bl), "| unique genes:", length(unique(tpm_bl[[gene_col]])),
    "| cell lines:", length(unique(tpm_bl[[tpm_id]])), "\n")
mat <- acast(tpm_bl, as.formula(paste(gene_col, "~", tpm_id)),
             value.var = val_col, fun.aggregate = mean, na.rm = TRUE)
cat("bulk matrix:", nrow(mat), "genes x", ncol(mat), "cell lines | max val:",
    round(max(mat, na.rm = TRUE), 2), "\n")
# depmap rna_expression is already log2(TPM+1) (max ~20); only log-transform if
# the values look raw-scale (max > 50) to avoid double-logging.
if (max(mat, na.rm = TRUE) > 50) mat <- log2(mat + 1)
bulk_es <- ExpressionSet(assayData = mat)
pData(bulk_es)$sample <- colnames(bulk_es)
saveRDS(bulk_es, F_BULK_DEPMAP_ES)
cat("saved", F_BULK_DEPMAP_ES, "\n")

# ---------- drug sensitivity -> long sample/drug/auc ----------
ds <- load_obj(f_drug)
cat("drug dim:", paste(dim(ds), collapse = " x "),
    "| cols:", paste(colnames(ds), collapse = "|"), "\n")
ds_id  <- grep("^depmap_id$|^model_id$", colnames(ds), value = TRUE)[1]
# drug label: depmap stores the human-readable name in "name" ("cisplatin");
# "compound" is "BRD-...::dose::screen". Prefer name.
drug_col <- grep("^name$", colnames(ds), value = TRUE)[1]
if (is.na(drug_col)) drug_col <- grep("^drug$|^drug_name$|^compound$", colnames(ds), value = TRUE)[1]
# PRISM sensitivity metric: no "auc" column; the numeric response is "dependency"
# (negative = more sensitive). Store as-is; CLIFF only needs a continuous response.
auc_col  <- grep("^auc$|^area_under_curve$|^dependency$|^dependency_score$|^sensitivity$",
                 colnames(ds), value = TRUE, ignore.case = TRUE)[1]
cat("drug id_col:", ds_id, "| drug_col:", drug_col, "| auc_col:", auc_col, "\n")
stopifnot(!is.na(drug_col), !is.na(auc_col))
drug_df <- data.frame(
  sample = ds[[ds_id]],
  drug   = as.character(ds[[drug_col]]),
  auc    = as.numeric(ds[[auc_col]]),
  stringsAsFactors = FALSE
)
drug_df <- drug_df[!is.na(drug_df$auc) & drug_df$sample %in% bladd, ]
drug_df <- drug_df[grepl(FOCUS_DRUG_REGEX, drug_df$drug, perl = TRUE), ]
# collapse multiple doses/screens per (sample, drug) to a single mean response
drug_df <- drug_df %>% group_by(sample, drug) %>%
  summarise(auc = mean(auc, na.rm = TRUE), .groups = "drop")
cat("focus-drug bladder AUC rows:", nrow(drug_df),
    "| drugs:", paste(sort(unique(drug_df$drug)), collapse = ","), "\n")
# report per-drug sample counts (05 needs >= 4)
cnt <- drug_df %>% group_by(drug) %>% summarise(n = n_distinct(sample), .groups = "drop")
print(as.data.frame(cnt))
saveRDS(drug_df, F_BULK_DEPMAP_DRUG)
cat("saved", F_BULK_DEPMAP_DRUG, "\n")

cat("=== 03b_prepare_depmap done:", format(Sys.time()), "===\n")
sink(); close(con)

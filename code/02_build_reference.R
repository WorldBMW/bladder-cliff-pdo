# scripts/02_build_reference.R
# Stage 1, Step 1: Build the single-cell reference atlas from GSE192575 (human bladder cancer).
# Output: data/interim/sc_reference_es.rds  (ExpressionSet; pData$cellType, $cellType_fine)
#         data/interim/sc_reference_meta.csv
# Run:  <RSCRIPT> scripts/02_build_reference.R
args <- commandArgs(trailingOnly = FALSE)
m <- grep("^--file=", args)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[m[1]])))
source(file.path(script_dir, "..", "config", "config.R"))

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Biobase)
  library(dplyr); library(Matrix); library(ggplot2)
})
set.seed(SEED)
logf <- file.path(DIR_LOG, "02_build_reference.log"); con <- file(logf, "wt"); sink(con, split = TRUE)
cat("=== 02_build_reference start:", format(Sys.time()), "===\n")

raw_tar  <- file.path(DIR_RAW, "geo", "GSE192575", "GSE192575_RAW.tar")
extract_dir <- file.path(DIR_INTERIM, "geo_extract", "GSE192575")

stopifnot(file.exists(raw_tar))
dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)

# Helper: recursively extract nested .tar.gz/.tgz/.tar archives.
# GSE192575_RAW.tar contains per-sample GSM*.tar.gz files which themselves
# contain the 10x matrix directories, so a single untar() is not enough.
extract_nested <- function(dir, max_iter = 6) {
  pat <- "\\.(tar\\.gz|tgz|tar)$"
  for (iter in seq_len(max_iter)) {
    arcs <- list.files(dir, recursive = TRUE, full.names = TRUE,
                       pattern = pat, ignore.case = TRUE)
    pending <- arcs[!file.exists(paste0(arcs, ".done"))]
    if (length(pending) == 0) { cat("  nested extraction: nothing pending (iter", iter, ")\n"); break }
    for (a in pending) {
      outdir <- paste0(a, "_extracted")
      dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
      cat("  [iter", iter, "] extracting", basename(a), "->", basename(outdir), "\n")
      tryCatch(utils::untar(a, exdir = outdir),
               error = function(e) cat("    WARN untar failed:", conditionMessage(e), "\n"))
      file.create(paste0(a, ".done"))
    }
  }
}

# 1. Extract outer tar if not already extracted (look for any matrix file)
already <- length(list.files(extract_dir, recursive = TRUE,
              pattern = "matrix\\.mtx", full.names = TRUE)) > 0
if (!already) {
  cat("Extracting", raw_tar, "->", extract_dir, "\n")
  utils::untar(raw_tar, exdir = extract_dir)
}
# 1b. Recursively unpack any nested per-sample archives (idempotent via .done sentinel)
cat("Recursively extracting nested archives...\n")
extract_nested(extract_dir)

# 2. Discover 10x sample directories
all_files <- list.files(extract_dir, recursive = TRUE, full.names = TRUE)
mtx <- all_files[grepl("matrix\\.mtx(\\.gz)?$", all_files, ignore.case = TRUE)]
h5  <- all_files[grepl("\\.h5$", all_files, ignore.case = TRUE)]
cat("Found", length(mtx), "matrix.mtx and", length(h5), "h5 files.\n")
if (length(mtx) == 0 && length(h5) == 0) {
  cat("Listing first 40 extracted files for inspection:\n")
  print(head(all_files, 40))
  stop("No 10x matrix/h5 found in ", extract_dir,
       ". Inspect the tar contents; see logs/02_build_reference.log.")
}

# helper: detect human by uppercase marker presence in feature names
is_human_sample <- function(feat_path) {
  f <- tryCatch(data.table::fread(feat_path, header = FALSE, sep = "\t",
                 colClasses = "character", showProgress = FALSE), error = function(e) NULL)
  if (is.null(f)) return(NA)
  vals <- unique(unlist(f, use.names = FALSE))   # check all columns (ensembl + symbol)
  hu <- sum(c("MKI67","EPCAM","KRT19","CD3D","COL1A1","PECAM1") %in% vals)
  mu <- sum(c("Mki67","Epcam","Krt19","Cd3d","Col1a1","Pecam1") %in% vals)
  hu > mu  # 10x human ref: uppercase symbols; mouse ref: title-case
}

# 3. Read each human 10x sample -> Seurat object
objs <- list()
for (mp in mtx) {
  d <- dirname(mp)
  feat <- list.files(d, pattern = "features\\.tsv(\\.gz)?$|genes\\.tsv(\\.gz)?$", full.names = TRUE)[1]
  if (is.na(feat)) next
  if (!isTRUE(is_human_sample(feat))) { cat("skip (non-human or undetectable):", d, "\n"); next }
  cat("reading human 10x:", d, "\n")
  counts <- tryCatch(Seurat::Read10X(data.dir = d), error = function(e) NULL)
  if (is.null(counts)) next
  if (is.list(counts)) counts <- counts[[1]]   # multi-modal -> RNA
  sname <- basename(d)
  so <- CreateSeuratObject(counts = counts, project = sname, min.cells = 3, min.features = 200)
  so$sample <- sname
  objs[[sname]] <- so
}
# also try h5
for (h in h5) {
  cat("reading h5:", h, "\n")
  counts <- tryCatch(Seurat::Read10X_h5(h), error = function(e) NULL)
  if (is.null(counts)) next
  if (is.list(counts)) {
    gex <- counts[["Gene Expression"]]
    counts <- if (is.null(gex)) counts[[1]] else gex
  }
  sname <- sub("\\.h5$", "", basename(h))
  so <- CreateSeuratObject(counts = counts, project = sname, min.cells = 3, min.features = 200)
  so$sample <- sname
  objs[[sname]] <- so
}

if (length(objs) == 0) stop("No human 10x samples could be read.")
cat("Merging", length(objs), "samples:", paste(names(objs), collapse = ", "), "\n")
ref <- merge(objs[[1]], y = objs[-1], add.cell.ids = names(objs))
# collapse duplicate gene symbols (keep first occurrence)
ref <- ref[!duplicated(rownames(ref)), ]
cat("Raw merged:", nrow(ref), "genes x", ncol(ref), "cells\n")

# 4. QC filter
ref[["percent.mt"]] <- PercentageFeatureSet(ref, pattern = "^MT-")
ref <- subset(ref, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 20)
cat("After QC:", nrow(ref), "genes x", ncol(ref), "cells\n")
if (ncol(ref) < 50) stop("Too few cells after QC (<50). Check filtering thresholds.")

# 5. Normalize / cluster
ref <- NormalizeData(ref, verbose = FALSE)
ref <- FindVariableFeatures(ref, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
ref <- ScaleData(ref, verbose = FALSE)
ref <- RunPCA(ref, npcs = 30, verbose = FALSE)
ref <- FindNeighbors(ref, dims = 1:20, verbose = FALSE)
ref <- FindClusters(ref, resolution = 0.5, verbose = FALSE)
ref <- RunUMAP(ref, dims = 1:20, verbose = FALSE)

# 6. Annotate cell types by marker module scores per cluster
all_markers <- MARKERS
for (ct in names(all_markers)) {
  genes <- intersect(all_markers[[ct]], rownames(ref))
  if (length(genes) < 2) { ref[[paste0("score_", ct)]] <- 0; next }
  ref <- AddModuleScore(ref, features = list(genes), name = paste0("score_", ct), verbose = FALSE)
}
score_cols <- paste0("score_", names(all_markers), "1")   # AddModuleScore appends "1"
score_cols <- intersect(score_cols, colnames(ref@meta.data))
cluster_scores <- ref@meta.data %>% group_by(seurat_clusters) %>%
  summarise(across(all_of(score_cols), mean), .groups = "drop")
# map each cluster to the marker set with the highest mean score; derive the
# label directly from the (present) score column names so the index stays valid
# even if some marker sets were skipped for having too few genes.
sc_mat <- as.matrix(cluster_scores[, score_cols, drop = FALSE])
cluster_scores$cellType_fine <- sub("1$", "", sub("^score_", "", score_cols[max.col(sc_mat)]))
# map fine -> level1
fine_to_l1 <- c(Urothelial="Urothelial", Luminal="Urothelial", Basal="Urothelial",
                Proliferating="Urothelial", Fibroblast="Fibroblast", Endothelial="Endothelial",
                T_NK="T_NK", Myeloid="Myeloid", B_cell="B_cell")
cluster_scores$cellType_level1 <- fine_to_l1[cluster_scores$cellType_fine]
# deconvolution label (what CLIMB reads from $cellType): split urothelium into
# Luminal/Basal/Proliferating subsets, keep stromal/immune at level-1
cluster_scores$cellType <- ifelse(cluster_scores$cellType_level1 == "Urothelial",
                                  cluster_scores$cellType_fine,
                                  cluster_scores$cellType_level1)
meta <- ref@meta.data %>% tibble::rownames_to_column("cell_id") %>%
  left_join(cluster_scores %>% select(seurat_clusters, cellType, cellType_level1, cellType_fine),
            by = "seurat_clusters")
rownames(meta) <- meta$cell_id
ref <- AddMetaData(ref, meta[, c("cellType", "cellType_level1", "cellType_fine")])

# ClimbTheCliff's internal reformat_strings2() strips every non-alphanumeric
# char from cell-type labels (so B_cell -> Bcell, T_NK -> TNK) for the loop
# index, but keeps the ORIGINAL labels as colnames of the proportion matrix
# -> celltype_counts[, ct] subscript out of bounds. Sanitize labels to pure
# alphanumeric so the package reformat is idempotent.
sanitize_ct <- function(x) gsub("[^A-Za-z0-9]", "", as.character(x))
ref$cellType        <- factor(sanitize_ct(ref$cellType))
ref$cellType_level1 <- factor(sanitize_ct(ref$cellType_level1))
ref$cellType_fine   <- factor(sanitize_ct(ref$cellType_fine))

cat("Cell-type annotation (deconv labels):\n"); print(table(ref$cellType))
cat("Cell-type annotation (level-1):\n"); print(table(ref$cellType_level1))

# drop cell types below CLIMB's min.n.cells for stable deconvolution
keep <- names(which(table(ref$cellType) >= MIN_CELLS_PER_TYPE))
ref <- subset(ref, subset = cellType %in% keep)
cat("After dropping celltypes <", MIN_CELLS_PER_TYPE, "cells:", ncol(ref), "cells\n")
print(table(ref$cellType))

# 7. Convert to ExpressionSet (log-normalized counts, cells in columns)
# Seurat v5/v6 Assay5 keeps per-sample SPLIT layers after merge() (e.g.
# data.human_Res, data.human_Sen); GetAssayData/LayerData on "data" then fail
# or return only the first layer. Collapse layers first, then extract.
ref <- tryCatch(JoinLayers(ref, assay = "RNA"), error = function(e) ref)
expr_mat <- tryCatch(as.matrix(GetAssayData(ref, assay = "RNA", layer = "data")),
                     error = function(e) as.matrix(LayerData(ref, assay = "RNA", layer = "data")))
if (ncol(expr_mat) != ncol(ref))
  warning("extracted matrix cols (", ncol(expr_mat),
          ") != object cells (", ncol(ref), ") - check JoinLayers")
pdata <- data.frame(
  cellType      = ref$cellType,
  cellType_fine = ref$cellType_fine,
  sample        = ref$sample,
  cluster       = as.character(ref$seurat_clusters),
  row.names     = colnames(expr_mat),
  stringsAsFactors = FALSE
)
fdata <- data.frame(gene = rownames(expr_mat), row.names = rownames(expr_mat),
                    stringsAsFactors = FALSE)
es <- ExpressionSet(assayData = expr_mat,
                    phenoData = AnnotatedDataFrame(pdata),
                    featureData = AnnotatedDataFrame(fdata))
cat("Reference ExpressionSet:", nrow(es), "genes x", ncol(es), "cells\n")
saveRDS(es, F_REF_ES)
write.csv(pdata, F_REF_META, row.names = FALSE)

# UMAP colored by cellType
pdf(file.path(DIR_FIG, "reference_umap_celltype.pdf"), width = 7, height = 5)
print(DimPlot(ref, reduction = "umap", group.by = "cellType", label = TRUE) +
        ggtitle("sc reference: GSE192575 (human)"))
dev.off()
cat("Saved", F_REF_ES, "\n")
cat("=== 02_build_reference done:", format(Sys.time()), "===\n")
sink(); close(con)

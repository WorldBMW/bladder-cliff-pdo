# scripts/00_smoke_test.R
# End-to-end smoke test of ClimbTheCliff on the package's bundled in-vitro benchmark data.
# Verifies: R env, climb(mode="expression"), cliff_gene_selection, cliff().
# Run:  <RSCRIPT> scripts/00_smoke_test.R   (from project root)
args <- commandArgs(trailingOnly = FALSE)
m <- grep("^--file=", args)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[m[1]])))
source(file.path(script_dir, "..", "config", "config.R"))

suppressPackageStartupMessages({
  library(Biobase); library(glmnet); library(reshape2); library(ClimbTheCliff)
})
cat("--- Smoke test start ---\n")

data(sc.es, package = "ClimbTheCliff")
data(bulk.es, package = "ClimbTheCliff")
data(bulk_auc_data, package = "ClimbTheCliff")

cat("Reference cell types:\n"); print(table(sc.es$cellType))
cat("Bulk samples:", ncol(bulk.es), "| drugs:", length(unique(bulk_auc_data$drug)), "\n")

# --- CLIMB ---
climb_output <- climb(sc.es, bulk.es, mode = CLIMB_MODE)
cat("CLIMB names:", paste(names(climb_output), collapse = ", "), "\n")
cat("Estimated proportions (props.corrected):\n"); print(head(climb_output$props.corrected))

# --- CLIFF (one drug/timepoint) ---
drug_data <- bulk_auc_data[bulk_auc_data$drug == "Cytarabine_48h", ]
bulk_mat  <- t(exprs(bulk.es))[drug_data$sample, ]
sel.genes <- cliff_gene_selection(bulk_mat, drug_data$auc, min.genes = CLIFF_MIN_GENES)
cat("Selected genes:", length(sel.genes), "\n")
avail.genes <- dimnames(climb_output$expr.highres)[[2]]
sel.genes <- intersect(sel.genes, avail.genes)
climb_output$expr.highres <- climb_output$expr.highres[, sel.genes, ]
climb_output$expr.overall <- climb_output$expr.overall[sel.genes, ]

cliff_output <- cliff(climb_output, drug_data, mode = "overall")
cat("CLIFF output class:", class(cliff_output), "| length:", length(cliff_output), "\n")
sens <- cliff_output[[1]]
cat("Cell-type-specific sensitivity (PI_hat_nk) for Cytarabine_48h:\n"); print(head(sens))

# --- persist ---
saveRDS(climb_output, file.path(DIR_PROC, "smoke_climb_output.rds"))
saveRDS(cliff_output, file.path(DIR_PROC, "smoke_cliff_output.rds"))
write.csv(sens, file.path(DIR_TAB, "smoke_cliff_sensitivity.csv"), row.names = FALSE)
write.csv(as.data.frame(climb_output$props.corrected),
          file.path(DIR_TAB, "smoke_climb_proportions.csv"))

# --- quick plot: cell-type proportions per bulk mixture ---
pdf(file.path(DIR_FIG, "smoke_proportions.pdf"), width = 7, height = 4)
props <- as.matrix(climb_output$props.corrected)
barplot(t(props), legend.text = TRUE, col = rainbow(ncol(props)),
        main = "CLIMB cell-type proportions (smoke test)",
        ylab = "proportion", xlab = "bulk mixture", las = 2)
dev.off()
cat("Saved figure:", file.path(DIR_FIG, "smoke_proportions.pdf"), "\n")
cat("--- Smoke test PASSED ---\n")

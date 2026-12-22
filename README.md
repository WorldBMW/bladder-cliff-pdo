# CLIMB–CLIFF transferability and statistical power in bladder cancer PDOs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25525132.svg)](https://doi.org/10.5281/zenodo.25525132)

Archived release v1.0.0: https://doi.org/10.5281/zenodo.25525132

Code and derived tables for the manuscript *"Cell-type-resolved drug sensitivity inferred from bulk
transcriptomes of bladder cancer patient-derived organoids: a transferability and statistical-power
assessment"*.

The study asks whether cell-type-resolved drug sensitivity can be recovered from bulk transcriptomes
of bladder cancer patient-derived organoids (PDOs), whether the recovered signal is cell-type specific,
and how much statistical power cohorts of the current size provide.

## Data sources

All input data are public. No primary patient material was generated in this study.

| Dataset | Content | Accession |
|---|---|---|
| GSE103990 | 11 bladder cancer PDO lines, bulk RNA-seq + 50-compound dose–response (470 AUC pairs) | GEO |
| GSE280749 | 17 bladder cancer PDO lines, bulk transcriptomes only | GEO |
| GSE192575 | 10 021 cells / 21 014 genes, human bladder cancer single-cell atlas | GEO |
| DepMap 22Q2 + PRISM | 43 bladder cancer cell lines, CERES sensitivity | Broad Institute |

Download scripts are in `code/01_download_data.py` and `code/01b_download_bioc.R`; paths in those
scripts point to the original working directory and need to be adjusted to a local layout.

## Analysis outline

1. `02_build_reference.R` — quality control, clustering and annotation of the single-cell atlas into
   eight compartments (basal, urothelial, proliferating, fibroblast, endothelial, myeloid, T/NK, B).
2. `03_prepare_bulk.R`, `03a_prep_gse103990.py`, `03b_prepare_depmap.R` — assembly of the merged PDO
   matrix (28 749 genes × 39 samples), AUC table and the DepMap domain.
3. `04_run_climb.R` — CLIMB deconvolution with a down-sampled reference of 3 640 cells.
4. `05_run_cliff.R` — CLIFF expectation–maximisation decomposition into cell-type × drug sensitivity
   indices.
5. `07_validate.R` — primary validation (one-sided Pearson correlation, Benjamini–Hochberg), the two
   1 000-fold permutation controls (cell-label NC-A, sample-label NC-B), the DepMap contrast and the
   power calculations.
6. `08_visualize.R` and `make_indr_figures.py` — figures.

## Derived tables

| File | Content |
|---|---|
| `results/tables/v1_significance.csv` | Per-drug r, one-sided p, BH q and permutation p for 46 drugs |
| `results/tables/celltype_drug_matrix_pdo.csv` | Cell-type × drug sensitivity index matrix, PDO domain |
| `results/tables/celltype_drug_matrix_depmap.csv` | Cell-type × drug sensitivity index matrix, DepMap domain |
| `results/tables/climb_props_pdo.csv`, `climb_props_depmap.csv` | Deconvolved cell-type proportions |
| `results/tables/pdo_drugdata.csv` | Sample / drug / AUC input table |
| `results/tables/validation_summary.csv` | Summary statistics reported in the text |

## Key results

- 46/46 drugs show a positive correlation between predicted urothelial-lineage sensitivity index and
  measured AUC (mean r = 0.476, range 0.055–0.733; binomial p = 1.4 × 10⁻¹⁴).
- 11/46 reach uncorrected one-sided p < 0.05; no drug survives FDR correction (minimum q = 0.16).
- The cell-label null is centred on 0.40, not 0: permuting cell labels retains 84% of the observed
  correlation, and only 2/46 drugs exceed that null.
- With 9 lines the minimum detectable correlation at 80% power is r = 0.77, above the strongest
  observed value (0.733); detecting r = 0.5 would require 23 lines per drug.

## Environment

R 4.4 (Seurat, Harmony, glmnet) and Python 3.11 (NumPy, pandas, SciPy, matplotlib). Package versions
used for the reported run are listed in `code/session_info.txt` where available; the pipeline is
sensitive to Seurat and CLIMB versions, so pin them when reproducing.

## Citation

If you use this code or the derived tables, please cite the manuscript above. A DOI for this archive
is minted on Zenodo.

## License

MIT (see `LICENSE`). The public datasets remain under their original terms.

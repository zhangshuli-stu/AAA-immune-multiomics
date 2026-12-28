#!/usr/bin/env Rscript
# 22b_scRNA_feature_expr.R — per-cell log-normalised expression (log1p CP10k) of one marker per cell type, both cleaned cohorts,
# same cells as results/22_scRNA_umap_cells.csv.gz. Output: results/22b_scRNA_feature_expr.csv.gz (cell x marker, wide)
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/00_sc_loader.R")
PROC <- "__AAA_ROOT__/reanalysis_GZMK/data/processed"
RES  <- "__AAA_ROOT__/AAA_Q1_multiomics/results"
FEAT <- c("SPP1", "LYVE1", "C1QA", "IL1B", "CD14", "CD1C", "CSF3R", "CD3E", "CD8A", "GZMK", "GZMB", "TBX21", "FOXP3",
          "NKG7", "TPSAB1", "MS4A1", "MZB1", "VWF", "DCN", "MYH11")
out <- rbindlist(lapply(c("discovery", "validation"), function(co) {
  r <- load_sc(co, include_ctrl = FALSE, region_keep = c("center", "aneurysm"))
  g <- intersect(FEAT, rownames(r$lognorm)); x <- as.matrix(t(r$lognorm[g, , drop = FALSE]))
  cat(co, ncol(r$lognorm), "cells; missing markers:", setdiff(FEAT, g), "\n")
  data.table(cell = colnames(r$lognorm), cohort = co, round(x, 3))
}), fill = TRUE)
fwrite(out, file.path(RES, "22b_scRNA_feature_expr.csv.gz"))
cat("written results/22b_scRNA_feature_expr.csv.gz\n")

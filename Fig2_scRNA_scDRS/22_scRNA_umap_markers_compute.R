#!/usr/bin/env Rscript
# 22_scRNA_umap_markers_compute.R — cell-level UMAP coordinates and marker statistics for the two cleaned AAA scRNA cohorts
# (the same cells and the same 20 cell types used for scDRS in 10_scdrs_dual_cohort_15pts.R; read-only on the h5ad files).
#   discovery : discovery_annot_fine.h5ad, AAA only, QC/correction mask applied; UMAP = stored X_umap (Harmony-based, M1_01)
#   validation: validation_counts.h5ad, AAA centre/aneurysm regions; UMAP rebuilt here (log-normalise, 2,000 HVG, 30 PCs,
#               Harmony on sequencing sample, uwot UMAP)
# Output: results/22_scRNA_umap_cells.csv.gz, results/22_scRNA_marker_dot_stats.csv
suppressPackageStartupMessages({library(Seurat); library(harmony)})
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/00_sc_loader.R")
PROC <- "__AAA_ROOT__/reanalysis_GZMK/data/processed"   # where the h5ad files live
RES  <- "__AAA_ROOT__/AAA_Q1_multiomics/results"
set.seed(1)

MARKERS <- c("SPP1", "APOE", "LIPA", "C1QA", "CD163", "LYVE1", "IL1B", "CXCL8", "CD14", "FCGR3A", "CD1C", "CLEC9A",
             "CD3E", "CD4", "CD8A", "GZMK", "GZMB", "TBX21", "FOXP3", "ENTPD1", "NKG7", "KLRD1",
             "MS4A1", "MZB1", "TPSAB1", "CSF3R", "PECAM1", "VWF", "MYH11", "ACTA2", "DCN", "LUM")

dot_stats <- function(ln, obs, cohort) {
  g <- intersect(MARKERS, rownames(ln)); cts <- setdiff(sort(unique(obs$ct)), "Other")
  rbindlist(lapply(cts, function(cc) { j <- which(obs$ct == cc); x <- ln[g, j, drop = FALSE]
    data.table(cohort = cohort, ct = cc, gene = g, n_cells = length(j),
               mean_expr = Matrix::rowMeans(expm1(x)), pct = Matrix::rowMeans(x > 0) * 100) }))
}

## discovery -------------------------------------------------------------------------------------------------
d <- load_sc("discovery", include_ctrl = FALSE)
h <- H5File$new(file.path(PROC, "discovery_annot_fine.h5ad"), "r")
um <- h[["obsm"]][["X_umap"]][, ]; allc <- h[["obs"]][["_index"]][]; h$close_all()
if (nrow(um) == 2) um <- t(um)
um <- um[match(d$obs$cell, allc), ]
dc <- d$obs[, .(cell, cohort, patient, dataset, ct, fine, umap1 = um[, 1], umap2 = um[, 2])]
ds_d <- dot_stats(d$lognorm, d$obs, "discovery")
cat(sprintf("discovery: %d cells, %d patients, %d cell types\n", nrow(dc), uniqueN(dc$patient), uniqueN(dc[ct != "Other", ct])))
rm(d, h); invisible(gc())

## validation ------------------------------------------------------------------------------------------------
v <- load_sc("validation", region_keep = c("center", "aneurysm"))
ds_v <- dot_stats(v$lognorm, v$obs, "validation")
so <- CreateSeuratObject(v$counts, meta.data = data.frame(v$obs[, .(sample, patient)], row.names = v$obs$cell))
so <- NormalizeData(so, verbose = FALSE)
so <- FindVariableFeatures(so, nfeatures = 2000, verbose = FALSE)
so <- ScaleData(so, verbose = FALSE)
so <- RunPCA(so, npcs = 30, verbose = FALSE)
so <- RunHarmony(so, group.by.vars = "sample", verbose = FALSE)
so <- RunUMAP(so, reduction = "harmony", dims = 1:30, seed.use = 1, verbose = FALSE)
uv <- Embeddings(so, "umap")[v$obs$cell, ]
vc <- v$obs[, .(cell, cohort, patient, dataset, ct, fine, umap1 = uv[, 1], umap2 = uv[, 2])]
cat(sprintf("validation: %d cells, %d patients, %d samples, %d cell types\n", nrow(vc), uniqueN(vc$patient),
            uniqueN(v$obs$sample), uniqueN(vc[ct != "Other", ct])))
rm(v, so); invisible(gc())

fwrite(rbind(dc, vc), file.path(RES, "22_scRNA_umap_cells.csv.gz"))
fwrite(rbind(ds_d, ds_v), file.path(RES, "22_scRNA_marker_dot_stats.csv"))
cat("written results/22_scRNA_umap_cells.csv.gz and results/22_scRNA_marker_dot_stats.csv\n")

#!/usr/bin/env Rscript
# 05b_summarize_metab_and_gse232911.R
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/00_sc_loader.R")
suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
})

pt_ct <- fread(file.path(RES, "03_immunometabolism_patient_celltype_scores.csv"))
cor_dt <- fread(file.path(RES, "03_macrophage_metab_pheno_correlations_corrected.csv"))

mac_cts <- c("Mac SPP1+ LAM", "Mac CD163+ LYVE1+", "Mac C1Q+ other", "Mono/Mac IL1B+")
mac_sum <- pt_ct[ct %in% mac_cts, .(
  Glycol = round(median(Glycolysis), 3),
  OXPHOS = round(median(OXPHOS), 3),
  Chol   = round(median(Cholesterol_Homeostasis), 3),
  LysoLAM= round(median(Lysosomal_Lipid_LAM), 3),
  Efflux = round(median(Lipid_Efflux_PPAR), 3),
  ROS    = round(median(ROS_Antioxidant), 3),
  mTOR   = round(median(mTORC1_Signaling), 3),
  ECM    = round(median(ECM_Degrade), 3),
  Hypox  = round(median(Hypoxia), 3),
  UPR    = round(median(ER_Stress_UPR), 3)
), by = .(cohort, ct)]
cat("=== 1. Macrophage subtype median metabolic UCell scores (Discovery 7 pts & Validation 8 pts) ===\n")
print(mac_sum[order(cohort, -LysoLAM)])

# Check CD39/Purine_Adenosine_CD39 across T-cell subtypes!
t_sum <- pt_ct[ct %in% c("Treg","CD8 GZMK+","CD8 GZMB+","CD4 Th1-like","CD4 other","CD8 other","NK"), .(
  Purine_CD39 = round(median(Purine_Adenosine_CD39), 3),
  Glycol      = round(median(Glycolysis), 3),
  OXPHOS      = round(median(OXPHOS), 3),
  TNF_NFKB    = round(median(TNF_NFKB), 3),
  IL6_STAT3   = round(median(IL6_JAK_STAT3), 3),
  n_pts       = .N
), by = .(cohort, ct)]
cat("\n=== 2. T/NK subtype metabolic & signaling scores ===\n")
print(t_sum[order(cohort, -Purine_CD39)])

# Compare Unadjusted vs Depth-Adjusted Overlap-Free correlations!
cor_wide <- merge(
  cor_dt[cohort == "discovery", .(metab, pheno, n_ov = n_overlap_removed,
                                  raw_disc = round(rho_unadj, 3), adj_disc = round(rho_partial_depth, 3),
                                  fdr_disc = fdr_partial, pb_disc = round(rho_pseudobulk, 3))],
  cor_dt[cohort == "validation", .(metab, pheno,
                                   raw_val = round(rho_unadj, 3), adj_val = round(rho_partial_depth, 3),
                                   fdr_val = fdr_partial, pb_val = round(rho_pseudobulk, 3))],
  by = c("metab", "pheno")
)
cor_wide[, mean_adj := round((adj_disc + adj_val) / 2, 3)]
cor_wide[, mean_raw := round((raw_disc + raw_val) / 2, 3)]
cor_wide[, depth_inflation := round(mean_raw - mean_adj, 3)]
setorder(cor_wide, -mean_adj)
fwrite(cor_wide, file.path(RES, "03_macrophage_metab_pheno_dual_cohort_summary.csv"))

cat("\n=== 3. Top 18 Replicated Overlap-Free Depth-Adjusted Macrophage Metabolic-Phenotype Links ===\n")
print(cor_wide[1:18, .(metab, pheno, n_ov, raw_disc, adj_disc, raw_val, adj_val, pb_disc, pb_val, mean_adj)])
cat("\nMedian depth+overlap inflation across all 98 pairs (raw - adj):", round(median(cor_wide$depth_inflation, na.rm = TRUE), 3), "\n")
cat("Pairs with raw rho > 0.25 vs adj rho > 0.25 (Validation):",
    sum(cor_wide$raw_val > 0.25, na.rm = TRUE), "->", sum(cor_wide$adj_val > 0.25, na.rm = TRUE), "\n")

# === 4. Multi-region GSE232911 (246 samples: 76 AAA pts + 13 donor controls) ===
cat("\n=== 4. GSE232911 Multi-Region (Media vs Adventitia x Thrombus vs Non-Thrombus) Analysis ===\n")
bulk <- readRDS(file.path(PROC, "P3_bulk_cohorts.rds"))
expr <- bulk$GSE232911$E
meta <- copy(bulk$GSE232911$meta)

z_mod <- function(mat, genes) {
  g <- intersect(genes, rownames(mat))
  sub <- mat[g, , drop = FALSE]
  colMeans(t(scale(t(sub))), na.rm = TRUE)
}

axes <- list(
  LAM_Genetic_Axis      = c("SPP1","APOE","LIPA","LPL","PLTP","LDAH","TREM2","CD68","PLAU"),
  Myeloid_Innate_Gen    = c("IL6R","IL1RN","PLAUR","NFKB1","VCAN","CDKN1A","IL1B","S100A8","S100A9"),
  Stromal_Integrity_Gen = c("MYH11","ACTA2","CNN1","ADAMTS8","FBN1","LOXL1","LTBP4","SORT1"),
  Adaptive_GZMK_GZMA    = c("GZMK","GZMA","CCL5","CD8A","EOMES","CXCR6","CCR5"),
  IFN_CXCL9_10_STAT1    = c("CXCL9","CXCL10","CXCL11","STAT1","IRF1","GBP1","GBP5"),
  TLS_B_Axis            = c("MS4A1","CD79A","CXCL13","CCL19","LTB","MZB1","CR2"),
  ECM_Proteolysis       = c("MMP9","MMP12","CTSK","CTSS","PLAU","PLAUR","SPP1")
)
for (nm in names(axes)) meta[[nm]] <- z_mod(expr, axes[[nm]])
fwrite(meta, file.path(RES, "03_GSE232911_multi_axis_scores.csv"))

# Linear mixed models: (A) AAA vs Control per tunica; (B) Within AAA: tunica (Adventitia vs Media) + thrombus (TH vs NTH) + (1|patient)
lmm_res <- list()
for (nm in names(axes)) {
  # Disease effect (all 246 samples, controlling tunica + patient random effect)
  f_dis <- as.formula(paste(nm, "~ factor(group, levels=c('Control','AAA')) + factor(tunica) + (1|patient)"))
  m_dis <- lmer(f_dis, data = meta)
  cf_dis <- summary(m_dis)$coefficients
  b_dis <- cf_dis[2, "Estimate"]; p_dis <- cf_dis[2, "Pr(>|t|)"]

  # Within AAA: Media vs Adventitia & Thrombus-covered vs Thrombus-free
  sub_aaa <- meta[group == "AAA"]
  f_reg <- as.formula(paste(nm, "~ factor(tunica, levels=c('Media','Adventitia')) + factor(thrombus, levels=c('Thrombus-free','Thrombus-covered')) + (1|patient)"))
  m_reg <- lmer(f_reg, data = sub_aaa)
  cf_reg <- summary(m_reg)$coefficients
  b_adv <- cf_reg[2, "Estimate"]; p_adv <- cf_reg[2, "Pr(>|t|)"]
  b_th  <- cf_reg[3, "Estimate"]; p_th  <- cf_reg[3, "Pr(>|t|)"]

  lmm_res[[nm]] <- data.table(
    axis = nm,
    beta_AAA_vs_Ctrl = round(b_dis, 3), p_AAA_vs_Ctrl = p_dis,
    beta_Adv_vs_Med  = round(b_adv, 3), p_Adv_vs_Med  = p_adv,
    beta_TH_vs_NTH   = round(b_th, 3),  p_TH_vs_NTH   = p_th
  )
}
lmm_dt <- rbindlist(lmm_res)
lmm_dt[, fdr_AAA := p.adjust(p_AAA_vs_Ctrl, "BH")]
lmm_dt[, fdr_Adv := p.adjust(p_Adv_vs_Med, "BH")]
lmm_dt[, fdr_TH  := p.adjust(p_TH_vs_NTH, "BH")]
fwrite(lmm_dt, file.path(RES, "03_GSE232911_axis_LMM_results.csv"))
print(lmm_dt)

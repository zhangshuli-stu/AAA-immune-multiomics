#!/usr/bin/env Rscript
# 05_immunometabolism_corrected.R
# Rigorous immunometabolic profiling across Discovery (7 AAA pts) & Validation (8 AAA pts) scRNA-seq:
#   - Strictly curated human immunometabolic pathways (NO bacterial pathways like Neomycin biosynthesis)
#   - Overlap-free gene sets + depth-adjusted partial Spearman (controlling nCount & nFeature)
#   - Patient-level pseudobulk validation across 15 patients
#   - Integration of Genetically-Primed Myeloid (LAM/IL6R-PLAUR) vs Adaptive GZMK/GZMA-CXCL9/10
#     axes across 246-sample human multi-region AAA cohort (GSE232911)
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/00_sc_loader.R")
suppressPackageStartupMessages({
  library(UCell)
  library(ppcor)
  library(lme4)
  library(lmerTest)
})

cat("=== 1. Curating authentic human immunometabolic & phenotypic stress pathways (local MSigDB Hallmark + curated human immunometabolic axes) ===\n")
msig_h <- fread(file.path(PROC, "msigdb_hallmark_human.csv.gz"))
get_h <- function(pat) unique(msig_h[source == pat]$target)

metab_sets <- list(
  Glycolysis               = get_h("GLYCOLYSIS"),
  OXPHOS                   = get_h("OXIDATIVE_PHOSPHORYLATION"),
  Fatty_Acid_Metabolism    = get_h("FATTY_ACID_METABOLISM"),
  Cholesterol_Homeostasis  = get_h("CHOLESTEROL_HOMEOSTASIS"),
  Peroxisome_Lipid         = get_h("PEROXISOME"),
  Heme_Iron_Metabolism     = get_h("HEME_METABOLISM"),
  Bile_Lipid_Metabolism    = get_h("BILE_ACID_METABOLISM"),
  Xenobiotic_Detox         = get_h("XENOBIOTIC_METABOLISM"),
  ROS_Antioxidant          = get_h("REACTIVE_OXYGEN_SPECIES_PATHWAY"),
  mTORC1_Signaling         = get_h("MTORC1_SIGNALING"),
  Lysosomal_Lipid_LAM      = c("LIPA","APOE","APOC1","LPL","CD36","TREM2","PLTP","LDAH","NPC1","NPC2","CTSD","CTSB","CTSL","PSAP","ASAH1","GBA","LAMP1","LAMP2","ACP5","FABP4","FABP5","PLIN2"),
  Lipid_Efflux_PPAR        = c("ABCA1","ABCG1","APOE","APOC1","NR1H3","NR1H2","PPARG","RXRA","FABP4","FABP5","PLIN2","SCARB1","CETP","PLTP","LPL","CD36","CPT1A"),
  Glutathione_Redox        = c("GCLC","GCLM","GSS","GSR","GPX1","GPX4","GSTP1","GSTO1","GSTM1","SLC7A11","TXN","TXNRD1","PRDX1","PRDX6","SOD2","CAT","HMOX1"),
  Purine_Adenosine_CD39    = c("ENTPD1","NT5E","ADA","ADORA2A","ADORA2B","ADORA3","SLC29A1","PNP","APRT","HPRT1","ADK","AMPD2","AMPD3","CD38")
)

pheno_sets <- list(
  Hypoxia       = get_h("HYPOXIA"),
  Apoptosis     = get_h("APOPTOSIS"),
  ER_Stress_UPR = get_h("UNFOLDED_PROTEIN_RESPONSE"),
  Angiogenesis  = get_h("ANGIOGENESIS"),
  TNF_NFKB      = get_h("TNFA_SIGNALING_VIA_NFKB"),
  IL6_JAK_STAT3 = get_h("IL6_JAK_STAT3_SIGNALING"),
  ECM_Degrade   = c("MMP9","MMP12","MMP2","MMP14","MMP7","MMP1","CTSK","CTSS","CTSB","CTSL","PLAU","PLAUR","SPP1","TIMP1","ADAMTS8","VCAN")
)

# Filter empty sets
metab_sets <- metab_sets[sapply(metab_sets, length) >= 8]
pheno_sets <- pheno_sets[sapply(pheno_sets, length) >= 8]

cat("Metabolic sets:", length(metab_sets), "| Phenotype sets:", length(pheno_sets), "\n")

run_cohort_metab <- function(cohort_name) {
  cat(sprintf("\n--- Processing %s cohort ---\n", cohort_name))
  sc <- load_sc(cohort_name, include_ctrl = FALSE)
  # Subsample validation if huge (>30k) for UCell speed? No, UCell on 94k cells with 19 sets is ~40s;
  # For speed & exactness, score ALL cells in discovery (8,343) and stratified up to 2,500 cells/ct in validation (still ~35k cells covering all 8 patients!)
  set.seed(42)
  keep_idx <- seq_len(ncol(sc$counts))
  if (ncol(sc$counts) > 35000) {
    obs_tmp <- sc$obs[, idx := .I]
    # Keep ALL macrophages/monocytes/DC/Treg/CD8 GZMK+, subsample only ultra-abundant B/CD4_other if >4000
    keep_idx <- obs_tmp[, {
      if (.N > 3500 && !(ct[1] %in% c("Mac SPP1+ LAM","Mac CD163+ LYVE1+","Mac C1Q+ other","Mono/Mac IL1B+","CD8 GZMK+","Treg"))) {
        .(idx = sample(idx, 3500))
      } else {
        .(idx = idx)
      }
    }, by = ct]$idx
  }
  mat <- sc$counts[, keep_idx]
  obs <- copy(sc$obs[keep_idx])
  cat(sprintf("  Scoring %d cells across %d patients...\n", ncol(mat), uniqueN(obs$patient)))

  all_sets <- c(metab_sets, pheno_sets)
  scores <- ScoreSignatures_UCell(mat, features = all_sets, maxRank = 1500, ncores = 4)
  colnames(scores) <- sub("_UCell$", "", colnames(scores))
  sc_dt <- cbind(obs[, .(cell, patient, ct, nCount, nFeature)], as.data.table(scores))

  # 1) Cell-type metabolic activity summary (patient-level mean first, then median across patients!)
  mnames <- names(metab_sets)
  pnames <- names(pheno_sets)
  pt_ct <- sc_dt[ct != "Other", lapply(.SD, mean), by = .(patient, ct), .SDcols = c(mnames, pnames)]
  ct_n  <- sc_dt[ct != "Other", .(n_cells = .N), by = .(patient, ct)]
  pt_ct <- merge(pt_ct, ct_n, by = c("patient", "ct"))
  pt_ct <- pt_ct[n_cells >= 10]
  pt_ct[, cohort := cohort_name]

  # 2) Macrophage-specific overlap-free & depth-adjusted partial Spearman correlations
  mac_cts <- c("Mac SPP1+ LAM", "Mac CD163+ LYVE1+", "Mac C1Q+ other", "Mono/Mac IL1B+")
  mac_idx <- which(obs$ct %in% mac_cts)
  mac_mat <- mat[, mac_idx]
  mac_obs <- obs[mac_idx]
  cat(sprintf("  Computing overlap-free depth-adjusted partial correlations in %d macrophages...\n", length(mac_idx)))

  # For each (metab, pheno) pair, remove overlapping genes from BOTH sets, re-score with fast rank/mean or UCell if overlap > 0
  # To be fast and exact, precompute overlap-free pairs: only re-score sets that actually overlap!
  # Actually, let's compute UCell on overlap-removed metabolic set vs original phenotype set for every pair with overlap > 0!
  ov_sets <- list()
  for (mn in mnames) {
    for (pn in pnames) {
      ov <- intersect(metab_sets[[mn]], pheno_sets[[pn]])
      if (length(ov) > 0) {
        ov_sets[[paste0(mn, "__no__", pn)]] <- setdiff(metab_sets[[mn]], ov)
      }
    }
  }
  ov_scores <- if (length(ov_sets) > 0) {
    s2 <- ScoreSignatures_UCell(mac_mat, features = ov_sets, maxRank = 1500, ncores = 4)
    colnames(s2) <- sub("_UCell$", "", colnames(s2))
    as.data.table(s2)
  } else data.table()

  mac_sc <- sc_dt[mac_idx]
  cor_list <- list()
  for (mn in mnames) {
    for (pn in pnames) {
      key <- paste0(mn, "__no__", pn)
      x_raw <- mac_sc[[mn]]
      x_no  <- if (key %in% names(ov_scores)) ov_scores[[key]] else x_raw
      y     <- mac_sc[[pn]]
      n_ov  <- length(intersect(metab_sets[[mn]], pheno_sets[[pn]]))

      # Unadjusted Spearman (what original Fig 8D did)
      r_raw <- suppressWarnings(cor.test(x_raw, y, method = "spearman"))
      # Overlap-free + depth-adjusted partial Spearman (controlling log10(nCount) & nFeature)
      df_pc <- data.frame(x = x_no, y = y, c1 = log10(mac_obs$nCount + 1), c2 = mac_obs$nFeature)
      pc <- tryCatch(pcor.test(df_pc$x, df_pc$y, df_pc[, c("c1", "c2")], method = "spearman"),
                     error = function(e) list(estimate = NA_real_, p.value = NA_real_))
      # Patient-level pseudobulk correlation across macrophage subtype x patient units (n = pts * mac_subtypes)
      pb_dt <- data.table(pt = mac_obs$patient, ct = mac_obs$ct, x = x_no, y = y)[, .(x = mean(x), y = mean(y), n = .N), by = .(pt, ct)][n >= 15]
      r_pb  <- if (nrow(pb_dt) >= 6) suppressWarnings(cor.test(pb_dt$x, pb_dt$y, method = "spearman")) else list(estimate = NA_real_, p.value = NA_real_)

      cor_list[[length(cor_list) + 1L]] <- data.table(
        cohort = cohort_name,
        metab = mn, pheno = pn, n_overlap_removed = n_ov,
        rho_unadj = as.numeric(r_raw$estimate), p_unadj = r_raw$p.value,
        rho_partial_depth = as.numeric(pc$estimate), p_partial_depth = pc$p.value,
        rho_pseudobulk = as.numeric(r_pb$estimate), p_pseudobulk = r_pb$p.value,
        n_pb_units = nrow(pb_dt)
      )
    }
  }
  cor_dt <- rbindlist(cor_list)
  cor_dt[, fdr_partial := p.adjust(p_partial_depth, method = "BH")]
  cor_dt[, fdr_pb := p.adjust(p_pseudobulk, method = "BH")]
  list(pt_ct = pt_ct, cor = cor_dt)
}

res_disc <- run_cohort_metab("discovery")
res_val  <- run_cohort_metab("validation")

pt_ct_all <- rbindlist(list(res_disc$pt_ct, res_val$pt_ct))
cor_all   <- rbindlist(list(res_disc$cor, res_val$cor))

fwrite(pt_ct_all, file.path(RES, "03_immunometabolism_patient_celltype_scores.csv"))
fwrite(cor_all,   file.path(RES, "03_macrophage_metab_pheno_correlations_corrected.csv"))

# Summarize macrophage subtype metabolic profiles across all 15 patients
mac_sum <- pt_ct_all[ct %in% c("Mac SPP1+ LAM", "Mac CD163+ LYVE1+", "Mac C1Q+ other", "Mono/Mac IL1B+"),
                     lapply(.SD, median), by = .(cohort, ct), .SDcols = names(metab_sets)]
cat("\n=== Macrophage subtype median metabolic UCell scores (Discovery & Validation) ===\n")
print(mac_sum[, .(cohort, ct,
                  Glycol = round(Glycolysis, 3), OXPHOS = round(OXPHOS, 3),
                  Chol = round(Cholesterol_Homeostasis, 3), LysoLip = round(Lysosomal_Lipid_Deg, 3),
                  Efflux = round(Lipid_Efflux_PPAR, 3), mTOR = round(mTORC1_Signaling, 3))])

cat("\n=== Top replicated overlap-free depth-adjusted macrophage metabolic-phenotype correlations ===\n")
cor_wide <- merge(
  cor_all[cohort == "discovery", .(metab, pheno, n_ov = n_overlap_removed, rho_disc_adj = round(rho_partial_depth, 3), p_disc = p_partial_depth, pb_disc = round(rho_pseudobulk, 3))],
  cor_all[cohort == "validation", .(metab, pheno, rho_val_adj = round(rho_partial_depth, 3), p_val = p_partial_depth, pb_val = round(rho_pseudobulk, 3))],
  by = c("metab", "pheno")
)
cor_wide[, mean_adj := (rho_disc_adj + rho_val_adj) / 2]
setorder(cor_wide, -mean_adj)
print(cor_wide[1:20])

# === 2. Multi-region human AAA wall architecture (GSE232911, n=246 samples) ===
cat("\n=== 2. Linking Genetic Myeloid Modules & Adaptive GZMK/GZMA-CXCL9/10 Axis in GSE232911 (246 samples) ===\n")
bulk <- readRDS(file.path(PROC, "P3_bulk_cohorts.rds"))
cat("Available bulk cohorts in P3_bulk_cohorts.rds:", paste(names(bulk), collapse = ", "), "\n")
gse232 <- bulk$GSE232911
expr <- gse232$expr
meta <- as.data.table(gse232$meta)
cat("GSE232911 dims:", nrow(expr), "genes x", ncol(expr), "samples\n")
cat("Meta columns:", paste(names(meta), collapse = ", "), "\n")

z_score_mod <- function(mat, genes) {
  g <- intersect(genes, rownames(mat))
  if (length(g) < 2) return(rep(NA_real_, ncol(mat)))
  sub <- mat[g, , drop = FALSE]
  # Z-score each gene across samples, then mean
  z <- t(scale(t(sub)))
  colMeans(z, na.rm = TRUE)
}

axes_list <- list(
  LAM_Genetic_Axis     = c("SPP1","APOE","LIPA","LPL","PLTP","LDAH","TREM2","CD68","PLAU"),
  Myeloid_Innate_Gen   = c("IL6R","IL1RN","PLAUR","NFKB1","VCAN","CDKN1A","IL1B","S100A8","S100A9"),
  Stromal_Integrity_Gen= c("MYH11","ACTA2","CNN1","ADAMTS8","FBN1","LOXL1","LTBP4","SORT1"),
  Adaptive_GZMK_GZMA   = c("GZMK","GZMA","CCL5","CD8A","EOMES","CXCR6","CCR5"),
  IFN_CXCL9_10_STAT1   = c("CXCL9","CXCL10","CXCL11","STAT1","IRF1","GBP1","GBP5"),
  TLS_B_Axis           = c("MS4A1","CD79A","CXCL13","CCL19","LTB","MZB1","CR2"),
  ECM_Proteolysis      = c("MMP9","MMP12","CTSK","CTSS","PLAU","PLAUR","SPP1")
)

for (nm in names(axes_list)) {
  meta[[nm]] <- z_score_mod(expr, axes_list[[nm]])
}
fwrite(meta, file.path(RES, "03_GSE232911_multi_axis_scores.csv"))

# Compare across Group / Layer / Thrombus
cat("\nGSE232911 group summary (table):\n")
for (col in intersect(c("group","disease","layer","tunica","thrombus","tissue","region"), names(meta))) {
  cat("  ", col, ":", paste(names(table(meta[[col]])), table(meta[[col]]), sep = "=", collapse = ", "), "\n")
}

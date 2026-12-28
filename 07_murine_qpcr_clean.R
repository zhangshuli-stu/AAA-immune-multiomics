#!/usr/bin/env Rscript
# 07_murine_qpcr_clean.R
# Animal-level (n=3 mice/timepoint; averaging technical duplicate wells) re-analysis of
# primer-verified genes ONLY (excluding mismatched Aurkb/AIM1->Slc45a2 and unmeasured XIST/MTRNR2L12)
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/00_sc_loader.R")

f_ct <- file.path(PROC, "Supplementary Table 5 The CT value of quantitative real-time PCR (qRT-PCR).csv")
raw <- fread(f_ct, skip = 1)
setnames(raw, 1:2, c("sample_id", "mouse_id"))
raw <- raw[!is.na(mouse_id) & mouse_id != ""]
raw[, timepoint := fifelse(grepl("^Con", sample_id), "Control", sub("-.*$", "", sample_id))]
raw[, day := fifelse(timepoint == "Control", 0, as.numeric(sub("^D", "", timepoint)))]

# Primer-verified genes ONLY (excluding Aurkb/AIM1 which M5 proved amplifies mouse Slc45a2)
verified_genes <- c("Gzmk", "Gzma", "Ccl5", "Ccl4", "Txk", "Cemip2", "Fam46c")
for (g in c("18S", verified_genes)) raw[[g]] <- as.numeric(raw[[g]])

# Collapse technical replicates to independent animal level (n = 3 mice per timepoint, total 15 mice)
anim <- raw[, lapply(.SD, mean, na.rm = TRUE), by = .(sample_id, mouse_id, timepoint, day), .SDcols = c("18S", verified_genes)]

# Compute deltaCt and 2^(-ddCt) relative to mean Control deltaCt
long_list <- list()
stat_list <- list()
for (g in verified_genes) {
  dCt <- anim[[g]] - anim[["18S"]]
  ctrl_mean_dCt <- mean(dCt[anim$timepoint == "Control"])
  ddCt <- dCt - ctrl_mean_dCt
  fc <- 2^(-ddCt)
  dt_g <- data.table(
    gene = ifelse(g == "Fam46c", "Tent5c (Fam46c)", ifelse(g == "Cemip2", "Cemip2 (Tmem2)", g)),
    gene_raw = g,
    mouse_id = anim$mouse_id,
    timepoint = factor(anim$timepoint, levels = c("Control", "D3", "D7", "D14", "D28")),
    day = anim$day,
    dCt = dCt,
    neg_ddCt = -ddCt,
    rel_expr = fc
  )
  long_list[[g]] <- dt_g
  # Statistical tests on animal-level -ddCt (log2 scale, variance-stabilized): One-way ANOVA + Spearman trend
  aov_p <- summary(aov(neg_ddCt ~ timepoint, data = dt_g))[[1]][["Pr(>F)"]][1]
  kw_p  <- kruskal.test(neg_ddCt ~ timepoint, data = dt_g)$p.value
  sp    <- suppressWarnings(cor.test(dt_g$day, dt_g$neg_ddCt, method = "spearman"))
  # Pairwise Welch t-test vs Control (nominal p)
  p_d14 <- t.test(dt_g[timepoint == "D14"]$neg_ddCt, dt_g[timepoint == "Control"]$neg_ddCt)$p.value
  p_d28 <- t.test(dt_g[timepoint == "D28"]$neg_ddCt, dt_g[timepoint == "Control"]$neg_ddCt)$p.value
  stat_list[[g]] <- data.table(
    gene = dt_g$gene[1],
    geom_mean_D3  = round(2^mean(dt_g[timepoint == "D3"]$neg_ddCt), 2),
    geom_mean_D7  = round(2^mean(dt_g[timepoint == "D7"]$neg_ddCt), 2),
    geom_mean_D14 = round(2^mean(dt_g[timepoint == "D14"]$neg_ddCt), 2),
    geom_mean_D28 = round(2^mean(dt_g[timepoint == "D28"]$neg_ddCt), 2),
    anova_p = signif(aov_p, 3), kw_p = signif(kw_p, 3),
    trend_rho = round(as.numeric(sp$estimate), 3), trend_p = signif(sp$p.value, 3),
    p_D14_vs_Ctrl = signif(p_d14, 3), p_D28_vs_Ctrl = signif(p_d28, 3)
  )
}
qpcr_long <- rbindlist(long_list)
qpcr_stat <- rbindlist(stat_list)
qpcr_stat[, fdr_trend := signif(p.adjust(trend_p, "BH"), 3)]
fwrite(qpcr_long, file.path(RES, "05_murine_qpcr_animal_level_clean.csv"))
fwrite(qpcr_stat, file.path(RES, "05_murine_qpcr_animal_stats_clean.csv"))
cat("=== Clean Animal-Level (n=3/group) Murine Ang II AAA qPCR Summary (Primer-Verified Genes Only) ===\n")
print(qpcr_stat)

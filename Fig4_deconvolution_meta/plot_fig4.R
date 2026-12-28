#!/usr/bin/env Rscript
# plot_fig4.R — Fig. 4a–g (bulk deconvolution meta-analysis, clinical strata, fit quality, and robustness)
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_plot_theme.R")
nice <- function(x) gsub("_", " ", x)

# ============================== FIGURE 4 ======================================
meta <- rd("04_deconv_meta_analysis_AAA_vs_Ctrl.csv")
coh  <- rd("04_deconv_per_cohort_AAA_vs_Ctrl.csv")
dc   <- rd("04_bulk_deconvolution_5cohorts.csv")
cts  <- meta$celltype
n_tot <- coh[celltype == cts[1], .(a = sum(n_AAA), c = sum(n_Ctrl))]

# cell-state names as on the single-cell figures
CT4 <- c(CD8_GZMK = "CD8 GZMK+ T", Fibroblast = "Fibroblast", Mac_C1Q_Res = "Mac C1Q+ resident", B_Plasma = "B/plasma",
         Endothelial = "Endothelial", Mac_SPP1_LAM = "Mac SPP1+ LAM", Mono_Mac_IL1B = "Mono/Mac IL1B+", CD4_T_Memory = "CD4 memory T",
         Treg = "Treg", Cytotoxic_CD8_NK = "Cytotoxic CD8/NK", VSMC = "VSMC")
stopifnot(all(cts %in% names(CT4)))
mns <- function(x) gsub("-", "\u2212", x, fixed = TRUE)                                   # true minus signs
sci_md <- function(x) vapply(x, function(v) {                                              # FDR as 2.0 × 10^−7 (markdown)
  if (v >= 0.1) return(sprintf("%.2f", v)); if (v >= 1e-3) return(sprintf("%.3f", v))     # 3 decimals below 0.1, so 0.053 is not shown as 0.05
  e <- floor(log10(v)); sprintf("%.1f × 10<sup>\u2212%d</sup>", v / 10^e, -e) }, "")
# --- 4a: meta-analysis forest (no title; direction key in the empty top-left; frameless table) ---
meta <- meta[order(g_meta)][, lab := factor(CT4[celltype], levels = CT4[celltype])]
meta[, cls := factor(fifelse(fdr_meta < 0.05 & g_meta > 0, "Higher in AAA", fifelse(fdr_meta < 0.05, "Lower in AAA", "FDR ≥ 0.05")),
                     levels = c("Higher in AAA", "Lower in AAA", "FDR ≥ 0.05"))]
DIRC <- c("Higher in AAA" = COL$red, "Lower in AAA" = COL$blue, "FDR ≥ 0.05" = "#9A9A9A")
mt <- melt(meta[, .(lab, g = mns(sprintf("%+.2f (%.2f, %.2f)", g_meta, ci_lo, ci_hi)), I2 = sprintf("%.0f%%", I2),
                    FDR = fifelse(fdr_meta < 0.05, sprintf("<b>%s</b>", sci_md(fdr_meta)), sci_md(fdr_meta)))], id.vars = "lab")
cx <- c(g = 0.03, I2 = 0.70, FDR = 0.88)
mt[, x := cx[as.character(variable)]]
F4_TOP <- 11   # pt above the panels for the table header row
f4a <- ggplot(meta, aes(g_meta, lab)) +
  geom_vline(xintercept = 0, linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi, colour = cls), width = 0, linewidth = 0.45, orientation = "y") +
  geom_point(aes(colour = cls), shape = 18, size = 2.4) +
  scale_colour_manual(values = DIRC, name = NULL, drop = FALSE) +
  scale_x_continuous(labels = function(b) mns(format(b, trim = TRUE))) +
  labs(title = NULL, subtitle = NULL, x = "Pooled Hedges' g (95% CI)", y = NULL) +
  theme(legend.position = "inside", legend.position.inside = c(0.015, 0.985), legend.justification = c(0, 1),
        legend.key.size = unit(2.6, "mm"), legend.key.spacing.y = unit(0, "mm"), legend.background = element_blank(),
        plot.margin = margin(F4_TOP, 2, 3, 4))
t4a <- ggplot(mt, aes(x, lab, label = value)) +
  ggtext::geom_richtext(hjust = 0, size = pt2mm(5.6), family = FONT, colour = COL$ink, fill = NA, label.colour = NA,
                        label.padding = unit(0, "pt")) +
  ggtext::geom_richtext(data = data.frame(x = cx, y = nrow(meta) + 0.95, label = c("<b>g (95% CI)</b>", "<b>I<sup>2</sup></b>", "<b>FDR</b>")),
                        aes(x, y, label = label), inherit.aes = FALSE, hjust = 0, size = pt2mm(5.8), family = FONT,
                        fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
  scale_x_continuous(limits = c(0, 1.24), expand = c(0, 0)) + coord_cartesian(clip = "off", ylim = c(1, nrow(meta))) +
  theme_void(base_family = FONT) + theme(plot.margin = margin(F4_TOP, 2, 3, 2))
p4a <- f4a + t4a + plot_layout(widths = c(1, 0.9))

# --- 4b: per-cohort estimates (no title; squares = cohorts, diamond = pooled, explained in the legend) ---
sel <- c("CD8_GZMK", "B_Plasma", "VSMC")
cb <- coh[celltype %in% sel][, `:=`(lo = hedges_g - 1.96 * se, hi = hedges_g + 1.96 * se,
                                    lab = sprintf("%s (%d vs %d)", cohort, n_AAA, n_Ctrl), pooled = FALSE)]
pb <- meta[celltype %in% sel, .(celltype, hedges_g = g_meta, lo = ci_lo, hi = ci_hi, lab = "Pooled", pooled = TRUE)]
cb <- rbind(cb[, .(celltype, hedges_g, lo, hi, lab, pooled)], pb)
cb[, celltype := factor(CT4[celltype], levels = CT4[sel])]
cb[, lab := factor(lab, levels = rev(c(sort(unique(cb[pooled == FALSE]$lab)), "Pooled")))]
p4b <- ggplot(cb, aes(hedges_g, lab)) +
  geom_vline(xintercept = 0, linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.45, orientation = "y", colour = "grey30") +
  geom_point(aes(shape = pooled, size = pooled, fill = celltype), colour = COL$ink, stroke = 0.25) +
  facet_wrap(~ celltype, nrow = 1, scales = "free_x") +
  scale_shape_manual(values = c(`FALSE` = 22, `TRUE` = 23), guide = "none") +
  scale_size_manual(values = c(`FALSE` = 1.8, `TRUE` = 2.8), guide = "none") +
  scale_fill_manual(values = setNames(c(COL$teal, COL$purple, COL$blue), CT4[sel]), guide = "none") +
  scale_x_continuous(labels = function(b) mns(format(b, trim = TRUE))) +
  labs(title = NULL, subtitle = NULL, x = "Hedges' g (95% CI)", y = NULL)

# Recompute clinical-strata tests from per-sample fractions; BH across all deconvolved cell types
d57 <- dc[cohort == "GSE57691" & keep == TRUE]
d57[, stage := factor(sub, levels = c("control", "small AAA", "large AAA"))]
kw <- rbindlist(lapply(cts, function(ct) data.table(celltype = ct, p = kruskal.test(d57[[ct]] ~ d57$stage)$p.value)))[, q := p.adjust(p, "BH")]
d98 <- dc[cohort == "GSE98278"][, status := factor(fifelse(grepl("ruptured", sub), "rAAA", "eAAA"), levels = c("eAAA", "rAAA"))]
wx <- rbindlist(lapply(cts, function(ct) data.table(celltype = ct, p = suppressWarnings(wilcox.test(d98[[ct]] ~ d98$status)$p.value))))[, q := p.adjust(p, "BH")]
fwrite(merge(kw, wx, by = "celltype", suffixes = c("_GSE57691_KW", "_GSE98278_Wilcoxon")), file.path(OUT, "Fig4cd_recomputed_tests.csv"))

# --- 4c/4d: clinical strata (no title; cohort in the y title; P and FDR in markdown strips; points tinted like Fig. 3e) ---
strip_md <- function(ct, tt) sprintf("<b>%s</b><br>%s<br>%s", CT4[[ct]], p_md(tt[celltype == ct]$p), p_md(tt[celltype == ct]$q, "FDR"))
box_theme <- theme(strip.text = ggtext::element_markdown(size = BASE - 0.5, face = "plain", lineheight = 1.15, margin = margin(b = 2)),
                   axis.text.x = element_text(size = BASE - 0.5, lineheight = 0.95))
n57 <- d57[, .N, by = stage][order(stage)]
lv57 <- sprintf("%s\n(%d)", c("Ctrl", "Small", "Large"), n57$N)
m57 <- melt(d57[, c("stage", sel), with = FALSE], id.vars = "stage", variable.name = "celltype", value.name = "f")
m57[, panel := factor(vapply(as.character(celltype), strip_md, "", tt = kw), levels = vapply(sel, strip_md, "", tt = kw))]
m57[, stage := factor(lv57[as.integer(stage)], levels = lv57)]
STG <- setNames(c("#BDBDBD", COL$amber, COL$red), lv57)
p4c <- ggplot(m57, aes(stage, f)) +
  geom_quasirandom(aes(colour = stage), size = 1.0, width = 0.2, alpha = 0.7, stroke = 0) +
  geom_boxplot(aes(fill = stage), width = 0.6, outlier.shape = NA, linewidth = 0.3, alpha = 0.55, colour = COL$ink) +
  facet_wrap(~ panel, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = STG, guide = "none") + scale_colour_manual(values = colorspace::darken(STG, 0.25), guide = "none") +
  labs(title = NULL, subtitle = NULL, x = NULL, y = "Estimated fraction, GSE57691") + box_theme

sel98 <- c("CD8_GZMK", "Cytotoxic_CD8_NK", "Mono_Mac_IL1B")
n98 <- d98[, .N, by = status][order(status)]
lv98 <- sprintf("%s\n(%d)", c("Elective", "Ruptured"), n98$N)
m98 <- melt(d98[, c("status", sel98), with = FALSE], id.vars = "status", variable.name = "celltype", value.name = "f")
m98[, panel := factor(vapply(as.character(celltype), strip_md, "", tt = wx), levels = vapply(sel98, strip_md, "", tt = wx))]
m98[, status := factor(lv98[as.integer(status)], levels = lv98)]
RUP <- setNames(c(COL$blue, COL$red), lv98)
p4d <- ggplot(m98, aes(status, f)) +
  geom_quasirandom(aes(colour = status), size = 1.0, width = 0.2, alpha = 0.7, stroke = 0) +
  geom_boxplot(aes(fill = status), width = 0.55, outlier.shape = NA, linewidth = 0.3, alpha = 0.55, colour = COL$ink) +
  facet_wrap(~ panel, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = RUP, guide = "none") + scale_colour_manual(values = colorspace::darken(RUP, 0.25), guide = "none") +
  labs(title = NULL, subtitle = NULL, x = NULL, y = "Estimated fraction, GSE98278") + box_theme

F4A <- c(100, 66); F4B <- c(90, 62); F4C <- c(92, 64); F4D <- c(92, 64)   # panel sizes (mm)
fig4 <- ((p4a | p4b) + plot_layout(widths = c(F4A[1], F4B[1] - 24))) / (p4c | p4d) + plot_layout(heights = c(1, 0.9)) + plot_annotation(tag_levels = list(c("a", "", "b", "c", "d")))
# Fig. 4 panels are saved individually (no composite PDF written)
# save_fig(fig4, "Fig4_deconvolution_meta_clinical", 183, 135)
save_panels("Fig4", list(a = pn(p4a, F4A[1], F4A[2], nobox = 2), b = pn(p4b, F4B[1], F4B[2]), c = pn(p4c, F4C[1], F4C[2]), d = pn(p4d, F4D[1], F4D[2])))

# ======================= Fig. 4e–g: deconvolution quality and meta-analysis robustness (script 29) =======================
COH5 <- c("GSE232911", "GSE57691", "GSE47472", "GSE183464", "GSE98278")
fq <- rd("04_deconv_fit_quality_per_sample.csv")[, cohort := factor(cohort, levels = COH5)]
fq[, sig := factor(fifelse(p_perm < 0.05, "Permutation P < 0.05", "Permutation P ≥ 0.05"), levels = c("Permutation P < 0.05", "Permutation P ≥ 0.05"))]
fl <- melt(fq[, .(sample, cohort, sig, r, rmse)], id.vars = c("sample", "cohort", "sig"))
fl[, variable := factor(variable, levels = c("r", "rmse"), labels = c("Pearson r", "RMSE (z units)"))]
nul <- data.table(variable = factor("Pearson r", levels = levels(fl$variable)), y = median(fq$null_r_q95))
pct <- fq[, .(lab = sprintf("%.0f%%", 100 * mean(p_perm < 0.05)), y = 0.86), by = cohort][, variable := factor("Pearson r", levels = levels(fl$variable))]
SIG <- c("Permutation P < 0.05" = "#4A4A4A", "Permutation P ≥ 0.05" = COL$red)
# --- 4e: per-sample fit (signature-gene profile vs its reconstruction); dashed, 95th percentile of the permutation null ---
p4e <- ggplot(fl, aes(cohort, value)) +
  geom_hline(data = nul, aes(yintercept = y), linetype = "22", linewidth = 0.25, colour = "grey45") +
  geom_quasirandom(aes(colour = sig), size = 0.8, width = 0.25, alpha = 0.7, stroke = 0) +
  geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = 0.3, alpha = 0.55, fill = "grey85", colour = COL$ink) +
  geom_text(data = pct, aes(y = y, label = lab), size = pt2mm(BASE - 1), colour = COL$ink) +
  facet_wrap(~ variable, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = SIG, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1))) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top", legend.justification.top = "left",
        legend.location = "plot", legend.box.spacing = unit(1, "pt"), legend.margin = margin(0, 0, 0, 0),
        legend.key.size = unit(2.4, "mm"), plot.margin = margin(3, 4, 3, 3))

# --- 4f: simulated mixtures with known fractions (Pearson r, estimated vs true, 300 mixtures per column) ---
acc <- rd("04_deconv_simulation_accuracy.csv")
SC4 <- data.table(scenario = c("same_disc", "same_val", "cross_disc_to_val", "cross_val_to_disc", "cross_unk_disc_to_val", "cross_unk_val_to_disc"),
                  grp = rep(c("Joint\nreference", "Other-cohort\nreference", "Other-cohort ref.\n+ unmodelled cells"), each = 2),
                  col = c("J→D", "J→V", "D→V", "V→D", "D→V", "V→D"))
acc <- merge(acc, SC4, by = "scenario")
acc[, grp := factor(grp, levels = unique(SC4$grp))][, col := factor(col, levels = c("J→D", "J→V", "D→V", "V→D"))]
CT4L <- CT4[c("VSMC", "Fibroblast", "Endothelial", "Mac_C1Q_Res", "Mac_SPP1_LAM", "Mono_Mac_IL1B", "CD4_T_Memory", "CD8_GZMK", "Cytotoxic_CD8_NK", "Treg", "B_Plasma")]
acc[, ct := factor(CT4[celltype], levels = rev(CT4L))]
acc[, txt := fifelse(is.na(pearson), "n.e.", sprintf("%.2f", pearson))]
p4f <- ggplot(acc, aes(col, ct, fill = pearson)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = txt, colour = !is.na(pearson) & pearson > 0.75), size = pt2mm(BASE - 1)) +
  facet_grid(~ grp, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = COL$ink), guide = "none") +
  scale_fill_gradientn(colours = sequential_hcl(9, "Blues 3", rev = TRUE), limits = c(0, 1), breaks = c(0, 0.5, 1),
                       labels = function(b) format(b, drop0trailing = TRUE), na.value = "#E6E6E6", name = "Pearson r (estimated vs true)") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  guides(fill = guide_colourbar(direction = "horizontal", title.position = "left", title.vjust = 0.9,
                                theme = theme(legend.key.width = unit(12, "mm"), legend.key.height = unit(1.8, "mm")))) +
  labs(x = NULL, y = NULL) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), strip.text = element_text(size = BASE - 0.5, lineheight = 0.95),
        panel.spacing.x = unit(1.5, "mm"), legend.position = "bottom", legend.justification.bottom = "left", legend.location = "plot",
        legend.box.spacing = unit(2, "pt"), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(3, 4, 3, 3))

# --- 4g: meta-analysis robustness (thick, DerSimonian–Laird 95% CI; thin, Hartung–Knapp 95% CI) ---
rob <- rd("04_deconv_meta_robustness.csv")
RW <- c("all_4|all_mean" = "All four cohorts (main)", "drop_GSE232911|all_mean" = "Without GSE232911", "drop_GSE57691|all_mean" = "Without GSE57691",
        "drop_GSE47472|all_mean" = "Without GSE47472", "drop_GSE183464|all_mean" = "Without GSE183464",
        "all_4|covered_only" = "GSE232911: thrombus-covered segment", "all_4|media_only" = "GSE232911: media only",
        "all_4|adventitia_only" = "GSE232911: adventitia only", "all_4|one_sample" = "GSE232911: one sample per individual")
rob[, row := RW[paste(analysis, gse232911, sep = "|")]]
rg <- rob[celltype %in% c("CD8_GZMK", "B_Plasma", "VSMC") & !is.na(row)]
rg[, row := factor(row, levels = rev(RW))][, ct := factor(CT4[celltype], levels = CT4[c("CD8_GZMK", "B_Plasma", "VSMC")])]
rg[, hk_ex0 := factor(fifelse(lo_hk > 0 | hi_hk < 0, "HK 95% CI excludes 0", "HK 95% CI includes 0"), levels = c("HK 95% CI excludes 0", "HK 95% CI includes 0"))]
p4g <- ggplot(rg, aes(g, row)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey55") +
  geom_hline(yintercept = c(4.5, 8.5), linewidth = 0.2, linetype = "13", colour = "grey60") +
  geom_linerange(aes(xmin = lo_hk, xmax = hi_hk), linewidth = 0.3, colour = "grey45") +
  geom_linerange(aes(xmin = lo_dl, xmax = hi_dl), linewidth = 1.1, colour = COL$blue, alpha = 0.55) +
  geom_point(aes(fill = hk_ex0), shape = 21, size = 1.6, stroke = 0.35, colour = COL$ink) +
  facet_wrap(~ ct, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = c("HK 95% CI excludes 0" = COL$ink, "HK 95% CI includes 0" = "white"), name = NULL) +
  scale_x_continuous(labels = function(b) mns(format(b, trim = TRUE, drop0trailing = TRUE))) +
  labs(x = "Hedges' g (AAA vs control)", y = NULL) +
  theme(legend.position = "top", legend.justification.top = "left", legend.location = "plot", legend.box.spacing = unit(1, "pt"),
        legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(2.4, "mm"), panel.spacing.x = unit(3, "mm"), plot.margin = margin(3, 4, 3, 3))

F4E <- c(92, 60); F4F <- c(90, 66); F4G <- c(183, 58)   # panel sizes (mm)
save_panels("Fig4", list(S = pn(p4e, F4E[1], F4E[2]), S_1 = pn(p4f, F4F[1], F4F[2]), S_2 = pn(p4g, F4G[1], F4G[2])))   # deconvolution quality and robustness panels

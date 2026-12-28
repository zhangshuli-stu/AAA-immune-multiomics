#!/usr/bin/env Rscript
# 17_cns_fig3_fig4.R — CNS-style redraw of Fig. 3 (immunometabolism + wall layers) and Fig. 4 (deconvolution)
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_cns_theme.R")
nice <- function(x) gsub("_", " ", x)

# ============================== FIGURE 3 ======================================
cs  <- rd("03_macrophage_metab_pheno_dual_cohort_summary.csv")
g9  <- rd("03_GSE232911_multi_axis_scores.csv")

au <- rbind(cs[, .(Cohort = "Discovery", raw = raw_disc, adj = adj_disc)],
            cs[, .(Cohort = "Validation", raw = raw_val, adj = adj_val)])
cnt <- au[, .(raw = sum(raw > 0.25), adj = sum(adj > 0.25)), by = Cohort]
# --- 3a: raw vs depth-adjusted coupling (square; ρ = 0.25 threshold lines; cohort-coloured in-panel counts) ---
thr3 <- 0.25
ann3a <- sprintf(paste0("<b>Pairs with ρ > %.2f</b> (raw → adjusted)<br>",
                        "<span style='color:%s'>Discovery %d → %d</span><br><span style='color:%s'>Validation %d → %d</span><br>",
                        "Median change %s"),
                 thr3, COHORT[["Discovery"]], cnt[Cohort == "Discovery"]$raw, cnt[Cohort == "Discovery"]$adj,
                 COHORT[["Validation"]], cnt[Cohort == "Validation"]$raw, cnt[Cohort == "Validation"]$adj,
                 sub("-", "\u2212", sprintf("%+.2f", median(au$adj - au$raw)), fixed = TRUE))
p3a <- ggplot(au, aes(raw, adj)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey80") + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey80") +
  geom_hline(yintercept = thr3, linewidth = 0.3, linetype = "13", colour = "grey45") +
  geom_vline(xintercept = thr3, linewidth = 0.3, linetype = "13", colour = "grey45") +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.3, colour = "grey55") +
  annotate("text", x = 0.86, y = 0.80, label = "y = x", angle = 45, size = pt2mm(5.5), colour = "grey45", hjust = 1, vjust = 0) +
  geom_point(aes(fill = Cohort, shape = Cohort), size = 1.35, colour = "white", stroke = 0.2, alpha = 0.92) +
  ggtext::geom_richtext(data = data.frame(x = -Inf, y = Inf, label = ann3a), aes(x, y, label = label), inherit.aes = FALSE,
                        hjust = 0, vjust = 1, family = FONT, size = pt2mm(5.6), colour = COL$ink, lineheight = 1.1,
                        fill = NA, label.colour = NA, label.padding = unit(3, "pt")) +
  scale_fill_manual(values = COHORT, name = NULL) + scale_shape_manual(values = c(Discovery = 21, Validation = 24), name = NULL) +
  scale_x_continuous(breaks = c(-0.5, 0, 0.5)) + scale_y_continuous(breaks = c(-0.5, 0, 0.5)) +
  coord_equal(xlim = c(-0.6, 0.9), ylim = c(-0.6, 0.9), expand = FALSE) +
  labs(title = NULL, x = "Unadjusted ρ (single cells)", y = "Depth-adjusted partial ρ") +
  guides(fill = guide_legend(override.aes = list(size = 1.8))) +
  theme(legend.position = "inside", legend.position.inside = c(0.985, 0.015), legend.justification = c(1, 0),
        legend.key.size = unit(2.6, "mm"), legend.key.spacing.y = unit(0, "mm"), legend.background = element_blank())

F3B_LEG <- c(-0.3926, -0.03); F3B_TOP <- -8.3   # 3b keys (user's hand edit): colour bar lower-left (top-left anchor, panel npc); dot key on the strip row, top-left (spacing pt)
# --- 3b: depth-adjusted coupling heatmap (sentence-case labels; key in the empty lower-left corner) ---
# all 14 metabolic programmes tested (14 x 7 = 98 pairs per cohort); Hallmark sets keep their Hallmark names
top_met <- c("Glycolysis","mTORC1_Signaling","Cholesterol_Homeostasis","Lysosomal_Lipid_LAM","Lipid_Efflux_PPAR",
             "Bile_Lipid_Metabolism","Peroxisome_Lipid","Glutathione_Redox","ROS_Antioxidant","Xenobiotic_Detox",
             "Heme_Iron_Metabolism","OXPHOS","Fatty_Acid_Metabolism","Purine_Adenosine_CD39")
met_lbl <- setNames(c("Glycolysis","mTORC1 signalling","Cholesterol homeostasis","Lysosomal lipid (LAM)","Lipid efflux (PPAR)",
                      "Bile acid metabolism","Peroxisome","Glutathione redox","ROS/antioxidant","Xenobiotic metabolism",
                      "Heme metabolism","OXPHOS","Fatty acid metabolism","Purine/adenosine (CD39)"), top_met)
stopifnot(setequal(top_met, unique(cs$metab)))
phe_ord <- c("Angiogenesis","Apoptosis","ECM_Degrade","ER_Stress_UPR","Hypoxia","IL6_JAK_STAT3","TNF_NFKB")
phe_lbl <- setNames(c("Angiogenesis","Apoptosis","ECM degradation","ER stress/UPR","Hypoxia","IL6–JAK–STAT3","TNF–NF-κB"), phe_ord)
h3 <- rbind(cs[metab %in% top_met, .(metab, pheno, Cohort = "Discovery", rho = adj_disc, fdr = fdr_disc)],
            cs[metab %in% top_met, .(metab, pheno, Cohort = "Validation", rho = adj_val, fdr = fdr_val)])
h3[, metab := factor(met_lbl[metab], levels = rev(met_lbl))][, pheno := factor(phe_lbl[pheno], levels = phe_lbl)]
h3[, lab := fifelse(fdr < 0.01 & abs(rho) > 0.15, "sig", "")]
p3b <- ggplot(h3, aes(pheno, metab, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_point(data = h3[lab != ""], aes(shape = "FDR < 0.01 and |ρ| > 0.15"), size = 0.7, colour = COL$ink) +
  facet_wrap(~ Cohort, nrow = 1) +
  scale_fill_gradient2(low = DIVERGE["low"], mid = DIVERGE["mid"], high = DIVERGE["high"], midpoint = 0,
                       limits = c(-0.35, 0.35), breaks = c(-0.3, 0, 0.3), oob = squish, name = "Partial ρ") +
  scale_shape_manual(values = 16, name = NULL) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(title = NULL, x = NULL, y = NULL) +
  guides(fill = guide_colourbar(order = 1, position = "inside", direction = "horizontal", title.position = "top", title.hjust = 0,
                                theme = theme(legend.key.width = unit(13, "mm"), legend.key.height = unit(1.8, "mm"))),
         shape = guide_legend(order = 2, position = "top", override.aes = list(size = 1))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
        # colour bar in the empty lower-left corner; dot key pulled up onto the strip row at the plot's left edge
        legend.position.inside = F3B_LEG, legend.justification.inside = c(0, 1),
        legend.justification.top = "left", legend.location = "plot", legend.box.spacing = unit(F3B_TOP, "pt"), legend.margin = margin(0, 0, 0, -1.2),
        legend.key.size = unit(2.4, "mm"), legend.background = element_blank(),
        plot.margin = margin(4, 4, 4, 4))

F3C_TOP <- -16; F3C_LEGX <- 0   # 3c layer key: spacing (pt) pulling the top legend into the strip row; left inset (pt)
# --- 3c: layer-specific LMM effects (95% CI) with interaction FDR (script 25). The main-effect heatmap is FigS6d. ---
r <- rd("03_GSE232911_layer_interaction_LMM.csv")[analysis == "main" & model %in% c("M1", "M2")]
ax_lbl <- c("LAM", "ECM proteolysis", "Stromal integrity", "Myeloid innate", "GZMK/GZMA", "IFN (CXCL9/10, STAT1)", "B cell / TLS")  # = Fig. 3c
CT  <- c("AAA vs control", "Thrombus-covered vs thrombus-free")
CTL <- c("AAA vs control", "Thrombus-covered\nvs thrombus-free")
LAYER <- c(Media = "#B5534B", Adventitia = "#A8873A")                        # darker tones of the schematic's media / adventitia

eff <- r[layer != "Interaction"]
eff[, `:=`(axis_f = factor(axis_label, levels = rev(ax_lbl)), ct = factor(contrast, levels = CT, labels = CTL),
           layer = factor(layer, levels = c("Media", "Adventitia")), sig = fdr < 0.05)]
int <- r[layer == "Interaction"][, ct := factor(fifelse(contrast == "Disease x layer", CT[1], CT[2]), levels = CT, labels = CTL)]
int[, axis_f := factor(axis_label, levels = rev(ax_lbl))]
int[, lab := fifelse(fdr < 0.001, "<0.001", sprintf("%.2f", fdr))]
# x range per facet; interaction FDR column sits just right of the widest CI
rng <- eff[, .(x_lo = min(lo), x_hi = max(hi)), by = ct]
int <- merge(int, rng, by = "ct")[, x_txt := x_hi + 0.12 * (x_hi - x_lo)]
hdr <- unique(int[, .(ct, x_txt)])

p3c <- ggplot(eff, aes(beta, axis_f)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = layer), linewidth = 0.45, position = position_dodge(width = 0.6)) +
  geom_point(aes(colour = layer, fill = ifelse(sig, as.character(layer), "ns"), group = layer), shape = 21, size = 1.6,
             stroke = 0.5, position = position_dodge(width = 0.6)) +
  geom_text(data = int, aes(x_txt, axis_f, label = lab, fontface = ifelse(fdr < 0.05, "bold", "plain")), inherit.aes = FALSE,
            hjust = 0, size = pt2mm(5.8), colour = COL$ink) +
  geom_text(data = hdr, aes(x_txt, Inf, label = "FDR[int]"), parse = TRUE, inherit.aes = FALSE, hjust = 0, vjust = -0.35,
            size = pt2mm(5.8), colour = COL$ink) +
  facet_wrap(~ ct, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = LAYER, name = NULL) +
  scale_fill_manual(values = c(LAYER, ns = "white"), guide = "none") +   # filled = layer-specific FDR < 0.05
  scale_x_continuous(expand = expansion(mult = c(0.04, 0.30)),                     # no ticks under the FDR column
                     breaks = function(l) { b <- scales::breaks_pretty(4)(l); b[b <= l[2] - 0.25 * diff(l)] }) +
  coord_cartesian(clip = "off") +
  labs(x = "β (95% CI), within layer", y = NULL) +
  guides(colour = guide_legend(override.aes = list(fill = LAYER, linewidth = 0.45))) +
  # layer key in the empty top-left corner (user's mark): top legend, left-aligned on the plot, pulled down into the strip row
  theme(legend.position = "top", legend.justification.top = "left", legend.location = "plot", legend.direction = "horizontal",
        legend.key.size = unit(2.6, "mm"), legend.margin = margin(0, 0, 0, F3C_LEGX), legend.box.spacing = unit(F3C_TOP, "pt"),
        panel.spacing.x = unit(3, "mm"), plot.margin = margin(9, 4, 3, 4))

# --- 3e: axis scores by wall layer (panel d is the sampling schematic, script 24) and thrombus (n in the legend; points tinted like their box) ---
g9[, cond := factor(fifelse(group == "Control", "Control", fifelse(thrombus == "Thrombus-covered", "AAA, thrombus", "AAA, no thrombus")),
                    levels = c("Control", "AAA, no thrombus", "AAA, thrombus"))]
g9[, tunica := factor(tunica, levels = c("Media", "Adventitia"))]
gm <- melt(g9[, .(sample, cond, tunica, `LAM` = LAM_Genetic_Axis, `B cell / TLS` = TLS_B_Axis, `GZMK/GZMA` = Adaptive_GZMK_GZMA)],
           id.vars = c("sample", "cond", "tunica"), variable.name = "axis", value.name = "z")
nn <- g9[tunica == "Media", .N, by = cond][order(cond)]   # identical in both layers
COND <- c("Control" = "#BDBDBD", "AAA, no thrombus" = COL$amber, "AAA, thrombus" = COL$red)
cond_lab <- setNames(sprintf("%s (n = %d)", nn$cond, nn$N), as.character(nn$cond))
p3d <- ggplot(gm, aes(cond, z)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey85") +
  geom_quasirandom(aes(colour = cond), size = 1.3, width = 0.24, alpha = 0.7, stroke = 0) +
  geom_boxplot(aes(fill = cond), width = 0.58, outlier.shape = NA, linewidth = 0.3, alpha = 0.55, colour = COL$ink) +
  facet_grid(tunica ~ axis) +
  scale_fill_manual(values = COND, labels = cond_lab, name = NULL) +
  scale_colour_manual(values = colorspace::darken(COND, 0.25), guide = "none") +
  labs(title = NULL, subtitle = NULL, x = NULL, y = "Axis score (z)") +
  guides(fill = guide_legend(override.aes = list(alpha = 0.8))) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom",
        legend.key.size = unit(2.6, "mm"), legend.margin = margin(t = 0), legend.box.spacing = unit(1, "mm"),
        strip.text.y = element_text(angle = -90))

F3A <- c(72, 72); F3B <- c(84, 69.5); F3C <- c(112, 58); F3E <- c(92, 74)   # panel sizes (mm)

# Fig. 3 is assembled in figs.pptx (a, b, c here; d = schematic from script 24; e = p3d), so no composite is written.
save_panels("Fig3", list(a = pn(p3a, F3A[1], F3A[2]), b = pn(p3b, F3B[1], F3B[2]), c = pn(p3c, F3C[1], F3C[2]), e = pn(p3d, F3E[1], F3E[2])))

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
# --- 4a: meta-analysis forest (no title; direction key in the empty top-left; table without a frame, user's edit) ---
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
# whole-figure PDF not written: Fig. 4 is assembled from the panels (the user removed the composite)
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
save_panels("Fig4", list(S = pn(p4e, F4E[1], F4E[2]), S_1 = pn(p4f, F4F[1], F4F[2]), S_2 = pn(p4g, F4G[1], F4G[2])))   # supplementary panels, file names as chosen by the user

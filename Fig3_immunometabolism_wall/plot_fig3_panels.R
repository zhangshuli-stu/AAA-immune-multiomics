#!/usr/bin/env Rscript
# plot_fig3_panels.R — Fig. 3a–c, e (immunometabolism coupling and GSE232911 wall-layer scores)
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_plot_theme.R")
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

F3B_LEG <- c(-0.3926, -0.03); F3B_TOP <- -8.3   # 3b keys: colour bar lower-left (top-left anchor, panel npc); dot key on the strip row, top-left (spacing pt)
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
  # layer key in the empty top-left corner: top legend, left-aligned on the plot, pulled down into the strip row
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

# Fig. 3 panels are saved individually (a, b, c, e here; d from plot_fig3d_schematic.R; g, h from plot_fig3gh_layers.R).
save_panels("Fig3", list(a = pn(p3a, F3A[1], F3A[2]), b = pn(p3b, F3B[1], F3B[2]), c = pn(p3c, F3C[1], F3C[2]), e = pn(p3d, F3E[1], F3E[2])))

#!/usr/bin/env Rscript
# plot_fig2.R — Fig. 2 (dual-cohort scDRS cell-type enrichment and genetic-target expression specificity)
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_plot_theme.R")

# ============================== FIGURE 2 ======================================
sg <- rd("02_scDRS_dual_cohort_celltype_enrichment.csv")
sc <- rd("02_scDRS_dual_cohort_cell_scores.csv.gz")
sp <- rd("02_causal_genes_celltype_specificity.csv")
sg[, Cohort := fifelse(cohort == "discovery", "Discovery", "Validation")]
n_pt <- sc[, .(n = uniqueN(patient)), by = cohort]
coh_lab <- c(Discovery = sprintf("Discovery (%d patients)", n_pt[cohort == "discovery"]$n),
             Validation = sprintf("Validation (%d patients)", n_pt[cohort == "validation"]$n))

# 2a dumbbell
a <- sg[geneset == "MultiGWAS_AAAgen_L2G_Coloc"]
ord <- a[, .(m = mean(mc_z)), by = ct][order(m)]$ct
a[, ct := factor(ct, levels = ord)]
a[, sig := fifelse(mc_fdr < 0.05, "MC FDR < 0.05", "n.s.")]
a_w <- dcast(a, ct ~ Cohort, value.var = "mc_z")
a_pos <- dcast(a, ct ~ Cohort, value.var = "n_pts_pos"); a_n <- dcast(a, ct ~ Cohort, value.var = "n_pts")
# positive / contributing patients per cohort, as a small table outside the panel box (columns coloured by cohort)
a_txt <- data.table(ct = a_pos$ct, D = sprintf("%s/%s", a_pos$Discovery, a_n$Discovery), V = sprintf("%s/%s", a_pos$Validation, a_n$Validation))
a_txt[grepl("NA", D), D := "–"][grepl("NA", V), V := "–"]
x_lo <- min(a$mc_z) - 0.6; x_hi <- max(a$mc_z) + 0.6; xD <- x_hi + 0.645; xV <- x_hi + 1.89   # table columns (data units, clip off)
p2a <- ggplot(a, aes(mc_z, ct)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey55") +
  geom_segment(data = a_w, aes(x = Discovery, xend = Validation, y = ct, yend = ct), colour = "grey70", linewidth = 0.4) +
  geom_point(aes(colour = Cohort, shape = sig, size = pct_sig_cells_p05), stroke = 0.45) +
  geom_text(data = a_txt, aes(x = xD, y = ct, label = D), hjust = 0.5, size = pt2mm(5.2), colour = COHORT[["Discovery"]]) +
  geom_text(data = a_txt, aes(x = xV, y = ct, label = V), hjust = 0.5, size = pt2mm(5.2), colour = COHORT[["Validation"]]) +
  # column headers just above the panel top (fixed pt offset, so they stay put when the height changes)
  annotation_custom(grid::textGrob("Disc.", y = unit(1, "npc") + unit(0.7, "pt"), vjust = 0,
                                   gp = grid::gpar(fontsize = 5.2, fontface = "bold", col = COHORT[["Discovery"]])), xmin = xD, xmax = xD) +
  annotation_custom(grid::textGrob("Val.", y = unit(1, "npc") + unit(0.7, "pt"), vjust = 0,
                                   gp = grid::gpar(fontsize = 5.2, fontface = "bold", col = COHORT[["Validation"]])), xmin = xV, xmax = xV) +
  scale_colour_manual(values = COHORT, labels = coh_lab, name = NULL) +
  scale_shape_manual(values = c("MC FDR < 0.05" = 16, "n.s." = 1), name = NULL) +
  scale_size_continuous(range = c(0.8, 3), name = "% cells P < 0.05") +
  scale_x_continuous(breaks = c(-5, 0, 5), expand = c(0, 0)) +
  coord_cartesian(clip = "off", ylim = c(0.4, length(ord) + 0.6), xlim = c(x_lo, x_hi), expand = FALSE) +
  labs(title = NULL, x = "Monte Carlo z score", y = NULL) +   # gene set named in the legend text
  guides(colour = guide_legend(order = 1, override.aes = list(size = 1.8)),
         shape = guide_legend(order = 2, nrow = 1, override.aes = list(size = 1.8)),
         size = guide_legend(order = 3, nrow = 1, title.position = "top")) +
  # legends inside the empty lower-right part of the panel; table header needs room above the panel
  theme(legend.position = "inside", legend.position.inside = c(0.985, 0.015), legend.justification = c(1, 0),
        legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(1.2, "mm"),
        legend.key.size = unit(2.6, "mm"), legend.key.spacing.x = unit(0.6, "mm"), legend.key.spacing.y = unit(0, "mm"),
        legend.text = element_text(size = BASE - 1, margin = margin(l = 0.8, r = 1.5)),
        legend.title = element_text(size = BASE - 1, margin = margin(b = 0.5)),
        legend.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(7, 47, 3, 4))   # top margin holds the Disc./Val. header

# 2b replication scatter
b <- dcast(sg[geneset == "FinnGenR12_ACAT_Top1000"], ct ~ Cohort, value.var = "mc_z")[!is.na(Discovery) & !is.na(Validation)]
b[, lin := lineage_of(ct)]
rt <- cor.test(b$Discovery, b$Validation)
p2b <- ggplot(b, aes(Discovery, Validation)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_smooth(method = "lm", formula = y ~ x, colour = "grey30", fill = "grey88", linewidth = 0.4) +
  geom_point(aes(fill = lin), shape = 21, colour = "white", stroke = 0.3, size = 2.2) +
  # statistics: left-aligned rich text (real superscript exponent; the old "⁻" glyph is missing from Arial)
  ggtext::geom_richtext(data = data.frame(x = -Inf, y = Inf, label = sprintf("Pearson r = %.2f<br>%s; n = %d cell types",
                        rt$estimate, p_md(rt$p.value), nrow(b))), aes(x, y, label = label), inherit.aes = FALSE,
                        hjust = 0, vjust = 1, family = FONT, size = pt2mm(5.6), colour = COL$ink,
                        fill = NA, label.colour = NA, label.padding = unit(3.2, "pt")) +
  scale_fill_manual(values = LINEAGE, name = NULL) +
  labs(title = "Replication with FinnGen R12 genome-wide gene set",
       subtitle = "Top 1,000 ACAT genes; scDRS z score per cell type",
       x = "Discovery cohort z score", y = "Validation cohort z score") +
  theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0))
# uniform leader lines; avoid the statistics text (top left) and the legend (bottom right)
B_MM <- 78   # Fig2b panel size (square, mm)
p2b <- leader_labels(p2b, b[, .(x = Discovery, y = Validation, label = ct)], B_MM, B_MM, size_pt = 5.2,
                     avoid = list(c(0, 0.86, 0.48, 1), c(0.76, 0, 1, 0.2)))

# 2c violins + patient medians
keep_ct <- c("Mac SPP1+ LAM","Mac CD163+ LYVE1+","Mono/Mac IL1B+","Fibroblast","VSMC","B/Plasma","Treg","CD8 GZMK+","CD8 GZMB+")
cc <- sc[geneset == "MultiGWAS_AAAgen_L2G_Coloc" & ct %in% keep_ct]
cc[, ct := factor(ct, levels = keep_ct)][, lin := lineage_of(as.character(ct))]
cc[, Cohort := factor(coh_lab[fifelse(cohort == "discovery", "Discovery", "Validation")], levels = coh_lab)]
pm <- cc[, .(med = median(scdrs_norm), n = .N), by = .(Cohort, ct, lin, patient)][n >= 5]
p2c <- ggplot(cc, aes(ct, scdrs_norm)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey55") +
  geom_violin(aes(fill = lin), scale = "width", width = 0.85, colour = NA, alpha = 0.45, trim = TRUE) +
  geom_boxplot(width = 0.18, outlier.shape = NA, linewidth = 0.25, fill = "white", coef = 0) +
  geom_quasirandom(data = pm, aes(y = med), width = 0.18, size = 0.55, colour = COL$ink, stroke = 0) +
  facet_wrap(~ Cohort, ncol = 1) +
  scale_fill_manual(values = LINEAGE, guide = "none") +
  coord_cartesian(ylim = c(-4, 6.5)) +
  labs(title = "Cell-level scDRS scores", subtitle = "Violin, cells; black dots, patient medians (≥5 cells)",
       x = NULL, y = "Normalized scDRS score") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))

# 2d specificity heatmap
genes_d <- c("SPP1","APOE","LPL","LIPA","PLAU","IL1RN","IL6R","PLAUR","NFKB1","VCAN","CDKN1A","MMP12","PLA2G7",
             "ADAMTS8","SORT1","CELSR2","NOX4","FBN1","LOXL1","DAB2IP","LDB2","TAFA2")
cts_d <- c("Mac SPP1+ LAM","Mac CD163+ LYVE1+","Mono/Mac IL1B+","Monocyte","Fibroblast","VSMC","Endothelial","B/Plasma","Treg","CD8 GZMK+")
hd <- sp[gene_symbol %in% genes_d & ct %in% cts_d]
hd[, gene_symbol := factor(gene_symbol, levels = genes_d)][, ct := factor(ct, levels = rev(cts_d))]
hd[, Cohort := factor(fifelse(cohort == "discovery", "Discovery", "Validation"))]
# horizontal layout: genes across, cell types down, cohorts stacked
p2d <- ggplot(hd, aes(gene_symbol, ct, fill = pmin(specificity, 0.5))) +
  geom_tile(colour = "white", linewidth = 0.2) +
  facet_wrap(~ Cohort, ncol = 1, strip.position = "left") +   # cohort labels vertical, left of the cell-type labels
  scale_fill_gradientn(colours = SEQ, limits = c(0, 0.5), breaks = c(0, 0.25, 0.5), labels = c("0", "0.25", "≥0.5"), name = "Specificity") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(title = NULL, x = NULL, y = NULL) +   # title omitted
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
        axis.line = element_blank(), axis.ticks = element_blank(),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 90, margin = margin(r = 2, l = 0))) +
  # horizontal colour bar in the empty corner below the cell-type labels, left of the gene labels
  guides(fill = guide_colourbar(direction = "horizontal", title.position = "top", title.hjust = 0.5,
                                theme = theme(legend.key.width = unit(14, "mm"), legend.key.height = unit(1.8, "mm")))) +
  theme(legend.position = "inside", legend.position.inside = c(-0.055, -0.035), legend.justification = c(1, 1),
        legend.background = element_blank())

D_W <- 91.5; D_H <- 73.7   # Fig2d panel size (mm): horizontal layout, cohort labels on the left
fig2 <- (p2a | p2b) / ((p2c | p2d) + plot_layout(widths = c(0.8, 1.2))) + plot_layout(heights = c(1, 1.08)) + plot_annotation(tag_levels = "a")
save_fig(fig2, "Fig2_scDRS_dual_cohort", 183, 185)
save_panels("Fig2", list(a = pn(p2a, 92, 72), b = pn(p2b, B_MM, B_MM), c = pn(p2c, 92, 96), d = pn(p2d, D_W, D_H)))

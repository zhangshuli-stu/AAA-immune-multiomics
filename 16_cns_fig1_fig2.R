#!/usr/bin/env Rscript
# 16_cns_fig1_fig2.R — CNS-style redraw of Fig. 1 (MR + coloc) and Fig. 2 (scDRS)
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_cns_theme.R")

short_trait <- function(x) {
  x <- gsub(" Absolute Count", " (AC)", x)
  x <- gsub(" regulatory T cell", " Treg", x)
  x <- gsub("myeloid Dendritic Cell", "mDC", x)
  x <- gsub("Natural Killer T", "NKT", x)
  x <- gsub(" %CD4\\+ T cell", " (% CD4+)", x); x <- gsub(" %CD8\\+ T cell", " (% CD8+)", x)
  x
}

# ============================== FIGURE 1 ======================================
mr  <- rd("02_MR_731_immunophenotypes_FinnGenR12_AAA_rigorous.csv")
gen <- rd("02_AAA_genetic_causal_genes_summary.csv")
mr[, tier := fifelse(fdr_all < 0.05, "FDR < 0.05 (all traits)",
            fifelse(!is.na(fdr_multi) & fdr_multi < 0.10, "FDR < 0.10 (multi-SNP traits)",
            fifelse(pval < 0.05, "Nominal P < 0.05", "Not significant")))]
mr[, tier := factor(tier, levels = c("FDR < 0.05 (all traits)", "FDR < 0.10 (multi-SNP traits)", "Nominal P < 0.05", "Not significant"))]
mr[, st := short_trait(trait)]
TIER_COL <- c("FDR < 0.05 (all traits)" = COL$red, "FDR < 0.10 (multi-SNP traits)" = COL$amber,
              "Nominal P < 0.05" = "#5E5E5E", "Not significant" = COL$lightgrey)

n_fdr <- sum(mr$fdr_all < 0.05); n_nom <- sum(mr$pval < 0.05)
lab_a <- mr[fdr_all < 0.05 | study_accession == "GCST90002030", .(study_accession, st, x = log(OR), y = -log10(pval))]
# Fixed label layout (as arranged by hand on the 90 x 88 mm panel): every leader line has the same width and length.
# Offsets are in pt; converted to data units with the panel's size (231.0 x 209.7 pt) and expanded axis ranges.
xr1 <- range(log(mr$OR)); yr1 <- range(-log10(mr$pval))
ux <- diff(xr1) * 1.10 / 231.0; uy <- diff(yr1) * 1.09 / 209.7          # data units per pt
LEAD <- 7; GAP0 <- 1.8; GAP1 <- 1                                         # line length, gap at point, gap at text (pt)
lay <- data.table(
  st    = c("Naive CD4+ T cell (AC)", "FSC-A on CD4+ T cell", "SSC-A on CD4+ T cell",
            "Effector Memory CD4+ T cell %T cell", "CD39 on CD39+ activated CD4 Treg"),
  dx    = c(-sqrt(.5), 0, -1, 0, 0), dy = c(-sqrt(.5), 1, 0, -1, 1),      # leader direction (up = +)
  hj    = c(1, 1, 1, 1, 0.5), vj = c(1, 0, 0.5, 1, 0),
  shift = c(0, 1.3, 0, 1.3, 0))                                           # text x shift (pt) so it ends just past the dot
lab_a <- merge(lab_a, lay, by = "st")
lab_a[, `:=`(x0 = x + dx * GAP0 * ux, y0 = y + dy * GAP0 * uy,
             x1 = x + dx * (GAP0 + LEAD) * ux, y1 = y + dy * (GAP0 + LEAD) * uy)]
lab_a[, `:=`(tx = x1 + dx * GAP1 * ux, ty = y1 + dy * GAP1 * uy)]
lab_a[dx == 0, tx := x + shift * ux]                                      # vertical leaders: text ends just right of the dot
sub_x <- xr1[1] - 0.05 * diff(xr1) + 1.6 * ux; sub_y <- yr1[2] + 0.08 * diff(yr1) - 4.2 * uy
p1a <- ggplot(mr[order(-as.integer(tier))], aes(log(OR), -log10(pval))) +
  geom_hline(yintercept = -log10(0.05), linetype = "22", linewidth = 0.25, colour = "grey55") +
  geom_vline(xintercept = 0, linetype = "22", linewidth = 0.25, colour = "grey55") +
  geom_point(aes(colour = tier, size = pmin(nsnp, 6)), alpha = 0.9, stroke = 0) +
  geom_segment(data = lab_a, aes(x = x0, y = y0, xend = x1, yend = y1), inherit.aes = FALSE,
               linewidth = 0.2, colour = "grey40", lineend = "round") +
  geom_text(data = lab_a, aes(x = tx, y = ty, label = st, hjust = hj, vjust = vj), inherit.aes = FALSE,
            size = pt2mm(5.3), colour = COL$ink) +
  # (in-panel subtitle removed by hand on the panel)
  scale_colour_manual(values = TIER_COL, name = NULL) +
  scale_size_continuous(range = c(0.9, 2.4), breaks = c(1, 3, 6), labels = c("1", "3", "≥6"), name = "SNPs") +
  # limits fixed to the data so the label layer does not widen the axes
  scale_x_continuous(limits = xr1, oob = scales::oob_keep) +
  scale_y_continuous(limits = yr1, oob = scales::oob_keep, expand = expansion(mult = c(0.01, 0.08))) +
  # title/subtitle kept as blank lines so the panel keeps its size; the subtitle text sits inside the panel
  labs(title = " ", subtitle = " ", x = "Causal estimate, log OR per s.d.", y = NEGLOGP) + md_y +
  guides(colour = guide_legend(override.aes = list(size = 1.8), order = 1, ncol = 1),
         size = guide_legend(order = 2, ncol = 1, override.aes = list(colour = "#5E5E5E"))) +
  # legend inside the panel, in the empty lower-left corner
  theme(legend.position = "inside", legend.position.inside = c(0.01, 0.015), legend.justification = c(0, 0),
        legend.box = "horizontal", legend.box.just = "bottom", legend.spacing.x = unit(2, "mm"),
        legend.key.height = unit(2.1, "mm"), legend.key.width = unit(2.4, "mm"),
        legend.background = element_rect(fill = "white", colour = NA))

# 1b forest with a right-hand statistics table
top <- unique(rbind(mr[nsnp >= 2][order(pval)][1:12], mr[study_accession == "GCST90002030"]), by = "study_accession")
top[, lab := sprintf("%s", st)]
top[, lab := factor(lab, levels = rev(lab))]
top[, dir := fifelse(OR > 1, "Risk", "Protective")]
xr <- range(c(top$ci_lo, top$ci_hi)); xt <- xr[2] * 1.06
tab <- melt(top[, .(lab, n = as.character(nsnp),
                    `OR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", OR, ci_lo, ci_hi),
                    `P` = formatC(pval, format = "e", digits = 1),
                    `FDR` = sprintf("%.2f", fdr_multi))], id.vars = "lab")
colx <- c(n = 0, `OR (95% CI)` = 0.12, P = 0.66, FDR = 0.93)
tab[, x := colx[as.character(variable)]]
f_b <- ggplot(top, aes(OR, lab)) +
  geom_vline(xintercept = 1, linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi, colour = dir), width = 0, linewidth = 0.4, orientation = "y") +
  geom_point(aes(colour = dir), shape = 15, size = 1.4) +
  scale_colour_manual(values = c(Risk = COL$red, Protective = COL$blue), name = NULL) +
  scale_x_log10(breaks = c(0.5, 0.7, 1, 1.4, 2)) +
  labs(title = "Multi-SNP IVW estimates", x = "OR per s.d. (log scale)", y = NULL) +
  # legend at the top: in the title row, centred over the forest panel (panel size unchanged)
  theme(legend.position = "inside", legend.position.inside = c(0.5, 1), legend.justification = c(0.5, 0),
        legend.direction = "horizontal", legend.margin = margin(b = 1),
        plot.title = element_text(margin = margin(b = 2, l = 3.9)))
t_b <- ggplot(tab, aes(x, lab, label = value)) +
  geom_text(size = pt2mm(5.3), hjust = 0) +
  annotate("text", x = colx, y = nrow(top) + 0.9, label = names(colx), hjust = 0, fontface = "bold", size = pt2mm(5.5)) +
  scale_x_continuous(limits = c(0, 1.08), expand = c(0, 0)) +
  coord_cartesian(clip = "off", ylim = c(1, nrow(top))) + labs(x = NULL, y = NULL, title = " ") +
  theme_void(base_family = FONT) + theme(plot.title = element_text(size = BASE + 0.5), plot.margin = margin(4, 2, 3, 2))
p1b <- f_b + t_b + plot_layout(widths = c(1, 1.4))

# 1c L2G vs PP.H4
gp <- gen[max_l2g > 0 | max_h4 > 0]
gp[, ev := fifelse(max_h4 < 0.75, "L2G only / PP.H4 < 0.75",
           fifelse(n_pqtl > 0, "Plasma pQTL", fifelse(n_myeloid_qtl > 0, "Myeloid eQTL",
           fifelse(n_vascular_qtl > 0, "Vascular eQTL", "Other QTL"))))]
EV_COL <- c("Plasma pQTL" = COL$purple, "Myeloid eQTL" = COL$red, "Vascular eQTL" = COL$blue,
            "Other QTL" = COL$teal, "L2G only / PP.H4 < 0.75" = COL$lightgrey)
gp[, ev := factor(ev, levels = names(EV_COL))]
set.seed(4)
gp[, y := fifelse(max_h4 < 0.70, 0.655 + runif(.N, -0.012, 0.012), max_h4)]
lab_c <- gp[gene_symbol %in% c("IL6R","SPP1","LIPA","APOE","SORT1","HMGCR","MMP12","PLA2G7","PLAU","CDK6")]
n_t1 <- sum(gen$tier == "Tier1_HighConf_Causal")
p1c <- ggplot(gp[order(-as.integer(ev))], aes(max_l2g, y)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.635, ymax = 0.675, fill = "grey96") +
  geom_hline(yintercept = 0.75, linetype = "22", linewidth = 0.25, colour = "grey55") +
  geom_vline(xintercept = 0.5, linetype = "22", linewidth = 0.25, colour = "grey55") +
  geom_point(aes(colour = ev, size = n_coloc_total), alpha = 0.85, stroke = 0) +
  scale_colour_manual(values = EV_COL, name = "Strongest coloc.\n(PP.H4 ≥ 0.75)") +
  scale_size_continuous(range = c(0.5, 3), trans = "log1p", breaks = c(1, 10, 100), name = "Coloc. pairs") +
  scale_y_continuous(limits = c(0.63, 1.01), oob = scales::oob_keep, breaks = c(0.655, 0.75, 0.8, 0.9, 1), labels = c("<0.70", "0.75", "0.80", "0.90", "1.00")) +
  # no title/subtitle (removed by hand on the panel); top blank cropped
  labs(title = NULL, subtitle = NULL, x = "Maximum L2G score", y = "Maximum PP.H4") +
  guides(colour = guide_legend(override.aes = list(size = 1.8), order = 1, ncol = 1, title.position = "top"),
         size = guide_legend(order = 2, ncol = 1, title.position = "top", override.aes = list(colour = "grey35"))) +
  # square plotting area; legends stacked in one column on the right
  theme(aspect.ratio = 1, legend.position = "right", legend.box = "vertical", legend.box.just = "left",
        legend.justification = c(0, 0.5), legend.spacing.y = unit(2.5, "mm"), legend.key.spacing.y = unit(0.4, "mm"),
        legend.key.size = unit(2.4, "mm"), legend.text = element_text(size = BASE - 1, margin = margin(l = 1)),
        legend.title = element_text(size = BASE - 0.5, face = "bold", lineheight = 0.95, margin = margin(b = 1.2)),
        legend.margin = margin(l = 2, unit = "pt"))
# the top-right cluster is too dense for fixed-length leaders: ggrepel layout, leader style shared with the other panels
p1c <- p1c + geom_text_repel(data = lab_c, aes(label = gene_symbol), size = pt2mm(5.3), fontface = "italic", colour = COL$ink,
                             max.overlaps = Inf, box.padding = 0.25, point.padding = 0.1, min.segment.length = 0,
                             segment.size = LEADER$lwd, segment.colour = LEADER$col, seed = 2, ylim = c(0.71, 0.985), force = 3)

# 1d stacked bars
t20 <- gen[tier == "Tier1_HighConf_Causal"][order(-n_coloc_total)][1:20]
qm <- melt(t20[, .(gene_symbol, `Plasma pQTL` = n_pqtl, `Myeloid eQTL` = n_myeloid_qtl,
                   `Vascular eQTL` = n_vascular_qtl, `Lymphoid eQTL` = n_lymphoid_qtl,
                   `Other tissue e/sQTL` = pmax(0L, n_coloc_total - n_myeloid_qtl - n_lymphoid_qtl - n_vascular_qtl - n_pqtl))],
           id.vars = "gene_symbol", variable.name = "cls", value.name = "n")
qm[, gene_symbol := factor(gene_symbol, levels = rev(t20$gene_symbol))]
QCOL <- c("Plasma pQTL" = COL$purple, "Myeloid eQTL" = COL$red, "Vascular eQTL" = COL$blue,
          "Lymphoid eQTL" = COL$teal, "Other tissue e/sQTL" = COL$lightgrey)
p1d <- ggplot(qm, aes(n, gene_symbol, fill = cls)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = QCOL, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.04))) +
  labs(title = " ", x = "Colocalizations (PP.H4 ≥ 0.75)", y = NULL) +     # title removed by hand; blank keeps the layout
  theme(axis.text.y = element_text(face = "italic"), legend.position = c(0.98, 0.02), legend.justification = c(1, 0))

fig1 <- (p1a | p1b) / (p1c | p1d) +
  plot_layout(heights = c(1, 1)) + plot_annotation(tag_levels = list(c("a", "b", "", "c", "d")))
save_fig(fig1, "Fig1_genetics_MR_coloc", 183, 175)
save_panels("Fig1", list(a = pn(p1a, 90, 88), b = pn(p1b, 110, 88, nobox = 2), c = pn(p1c, 98.6, 69.6), d = pn(p1d, 92, 88)))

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
x_lo <- min(a$mc_z) - 0.6; x_hi <- max(a$mc_z) + 0.6; xD <- x_hi + 0.645; xV <- x_hi + 1.89   # table columns (data units, clip off; positions from the user's hand edit)
p2a <- ggplot(a, aes(mc_z, ct)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey55") +
  geom_segment(data = a_w, aes(x = Discovery, xend = Validation, y = ct, yend = ct), colour = "grey70", linewidth = 0.4) +
  geom_point(aes(colour = Cohort, shape = sig, size = pct_sig_cells_p05), stroke = 0.45) +
  geom_text(data = a_txt, aes(x = xD, y = ct, label = D), hjust = 0.5, size = pt2mm(5.2), colour = COHORT[["Discovery"]]) +
  geom_text(data = a_txt, aes(x = xV, y = ct, label = V), hjust = 0.5, size = pt2mm(5.2), colour = COHORT[["Validation"]]) +
  # column headers just above the panel top (fixed pt offset, so they stay put when the height changes); "Pos. patients" removed by the user
  annotation_custom(grid::textGrob("Disc.", y = unit(1, "npc") + unit(0.7, "pt"), vjust = 0,
                                   gp = grid::gpar(fontsize = 5.2, fontface = "bold", col = COHORT[["Discovery"]])), xmin = xD, xmax = xD) +
  annotation_custom(grid::textGrob("Val.", y = unit(1, "npc") + unit(0.7, "pt"), vjust = 0,
                                   gp = grid::gpar(fontsize = 5.2, fontface = "bold", col = COHORT[["Validation"]])), xmin = xV, xmax = xV) +
  scale_colour_manual(values = COHORT, labels = coh_lab, name = NULL) +
  scale_shape_manual(values = c("MC FDR < 0.05" = 16, "n.s." = 1), name = NULL) +
  scale_size_continuous(range = c(0.8, 3), name = "% cells P < 0.05") +
  scale_x_continuous(breaks = c(-5, 0, 5), expand = c(0, 0)) +
  coord_cartesian(clip = "off", ylim = c(0.4, length(ord) + 0.6), xlim = c(x_lo, x_hi), expand = FALSE) +
  labs(title = NULL, x = "Monte Carlo z score", y = NULL) +   # title removed at the user's request (gene set named in the legend text)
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
B_MM <- 78   # Fig2b panel size (square, mm); shrunk at the user's request, fonts unchanged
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
# horizontal layout (user request): genes across, cell types down, cohorts stacked
p2d <- ggplot(hd, aes(gene_symbol, ct, fill = pmin(specificity, 0.5))) +
  geom_tile(colour = "white", linewidth = 0.2) +
  facet_wrap(~ Cohort, ncol = 1, strip.position = "left") +   # cohort labels vertical, left of the cell-type labels (user's mark)
  scale_fill_gradientn(colours = SEQ, limits = c(0, 0.5), breaks = c(0, 0.25, 0.5), labels = c("0", "0.25", "≥0.5"), name = "Specificity") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(title = NULL, x = NULL, y = NULL) +   # title removed by the user
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
        axis.line = element_blank(), axis.ticks = element_blank(),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 90, margin = margin(r = 2, l = 0))) +
  # horizontal colour bar in the empty corner below the cell-type labels, left of the gene labels (user's mark)
  guides(fill = guide_colourbar(direction = "horizontal", title.position = "top", title.hjust = 0.5,
                                theme = theme(legend.key.width = unit(14, "mm"), legend.key.height = unit(1.8, "mm")))) +
  theme(legend.position = "inside", legend.position.inside = c(-0.055, -0.035), legend.justification = c(1, 1),
        legend.background = element_blank())

D_W <- 91.5; D_H <- 73.7   # Fig2d panel size (mm): horizontal layout, cohort labels on the left
fig2 <- (p2a | p2b) / ((p2c | p2d) + plot_layout(widths = c(0.8, 1.2))) + plot_layout(heights = c(1, 1.08)) + plot_annotation(tag_levels = "a")
save_fig(fig2, "Fig2_scDRS_dual_cohort", 183, 185)
save_panels("Fig2", list(a = pn(p2a, 92, 72), b = pn(p2b, B_MM, B_MM), c = pn(p2c, 92, 96), d = pn(p2d, D_W, D_H)))

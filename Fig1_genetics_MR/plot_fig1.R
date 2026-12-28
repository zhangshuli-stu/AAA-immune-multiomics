#!/usr/bin/env Rscript
# plot_fig1.R — Fig. 1 (Mendelian randomization and Open Targets L2G / QTL colocalization)
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_plot_theme.R")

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

#!/usr/bin/env Rscript
# 45_cns_fig5f_three_genes.R — Fig. 5f with the three qPCR genes whose human homologues are among the 101 candidate genes.
# FDR stays the BH FDR across all 7 genes measured (script 07); all 7 genes are in Supplementary Fig. S1.
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_cns_theme.R")
ql <- rd("05_murine_qpcr_animal_level_clean.csv"); qs <- rd("05_murine_qpcr_animal_stats_clean.csv"); cand <- rd("37_candidate_gene_summary.csv")$gene
G <- c("Gzma", "Gzmk", "Ccl5"); TP <- c("Control", "D3", "D7", "D14", "D28")
allg <- sub(" .*", "", qs$gene); stopifnot(nrow(qs) == 7, setequal(allg[toupper(allg) %in% cand], G), max(abs(qs$fdr_trend - p.adjust(qs$trend_p, "BH"))) < 2e-3)
ql <- ql[gene %in% G]; stopifnot(ql[, .N, by = .(gene, timepoint)][, all(N == 3)])
ql[, `:=`(gene = factor(gene, levels = G), timepoint = factor(timepoint, levels = TP))]
qm <- ql[, .(m = mean(rel_expr), se = sd(rel_expr) / sqrt(.N)), by = .(gene, timepoint)]; print(qm)
qs <- qs[match(G, gene)]
TPC <- c(Control = "grey75", D3 = "#FFC1C4", D7 = "#FF7078", D14 = "#CB1B2E", D28 = "#67000D")
# one small plot per gene, each with its own y axis (the scales differ and are stated in the legend)
one <- function(k) {
  d <- ql[gene == G[k]]; m <- qm[gene == G[k]]; top <- max(d$rel_expr, m$m + m$se)
  ggplot(m, aes(timepoint, m, fill = timepoint)) + geom_hline(yintercept = 1, linewidth = 0.25, linetype = "22", colour = "grey55") +
    geom_col(width = 0.68) + geom_errorbar(aes(ymin = m - se, ymax = m + se), width = 0.22, linewidth = 0.3, colour = COL$ink) +
    geom_point(data = d, aes(y = rel_expr), position = position_jitter(width = 0.17, height = 0, seed = 2), shape = 21, fill = "white", colour = COL$ink, size = 1.2, stroke = 0.3) +
    scale_fill_manual(values = TPC, guide = "none") + scale_y_continuous(limits = c(0, top * 1.08), expand = c(0, 0), breaks = seq(0, 60, c(3, 5, 10)[k])) +
    labs(x = NULL, y = if (k == 1) "Relative mRNA level" else NULL, title = sprintf("<i>%s</i>", G[k]), subtitle = sprintf("\u03c1 = %.2f, FDR = %.2f", qs$trend_rho[k], qs$fdr_trend[k])) +
    theme(plot.title = ggtext::element_markdown(size = 7.5, face = "bold", hjust = 0.5, margin = margin(b = 1)), plot.title.position = "panel",
          plot.subtitle = element_text(size = 6, hjust = 0.5, colour = COL$ink, margin = margin(b = 3)), plot.margin = margin(3, 5, 3, 3))
}
W <- 150; H <- 50
save_panels("Fig5", list(f_3genes = pn(one(1) + one(2) + one(3) + plot_layout(nrow = 1), W, H)))

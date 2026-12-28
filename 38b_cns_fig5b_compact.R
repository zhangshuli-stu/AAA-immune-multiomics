#!/usr/bin/env Rscript
# 38b_cns_fig5b_compact.R — Fig. 5b at 70 x 66 mm, same font and point sizes as the 90 x 84 mm version in script 38.
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_cns_theme.R")
mns <- function(x) gsub("-", "\u2212", x, fixed = TRUE); num <- function(b) mns(format(b, trim = TRUE, drop0trailing = TRUE))
w <- rd("37_candidate_gene_summary.csv"); res <- rd("37_candidate_gene_meta.csv"); per <- rd("37_candidate_gene_per_cohort.csv")
GRP <- c("Tier-1 GWAS gene", "Not GWAS-prioritized"); w[, grp := factor(fifelse(tier1, GRP[1], GRP[2]), levels = GRP)]; GC <- setNames(c(COL$blue, COL$red), GRP)
B <- c(70, 66); w[, sus := factor(fifelse(sustained, "FDR < 0.05 before and after", "Other"), levels = c("FDR < 0.05 before and after", "Other"))]
p5b <- ggplot(w[order(sustained)], aes(b_crude, b_adjusted)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey80") + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey80") +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_point(aes(fill = grp, alpha = sus, size = sus), shape = 21, colour = "white", stroke = 0.25) + scale_fill_manual(values = GC, name = NULL) + scale_alpha_manual(values = c(1, 0.35), name = NULL) + scale_size_manual(values = c(1.9, 1.4), name = NULL) +
  scale_x_continuous(labels = num, limits = c(-1.65, 1.95)) + scale_y_continuous(labels = num, limits = c(-1.1, 1.75)) + labs(x = "Unadjusted difference (s.d.)", y = "Adjusted for cell composition (s.d.)") +
  guides(fill = guide_legend(order = 1, override.aes = list(size = 1.9)), alpha = guide_legend(order = 2, override.aes = list(fill = "grey30")), size = guide_legend(order = 2)) +
  theme(legend.position = "inside", legend.position.inside = c(0.01, 0.99), legend.justification.inside = c(0, 1), legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(0, "mm"), legend.key.size = unit(2.4, "mm"), legend.margin = margin(0, 0, 0, 0), legend.background = element_blank(), legend.text = element_text(margin = margin(l = 1.5)), plot.margin = margin(3, 4, 3, 3))
# Label positions are set by hand for this panel size (tx, ty: text anchor in data units; hj: 1 = text left of the anchor)
LB <- fread(text = "gene,tx,ty,hj
CDK6,1.24,1.46,1\nENTPD1,1.57,1.36,0\nNFKB1,1.64,1.145,0\nPLAUR,0.97,1.345,0.5\nMMP12,1.15,1.225,0\nMMP9,1.37,1.03,0\nCDKN2B,1.35,0.925,0\nIL6,0.95,0.90,1
SNCA,0.70,1.24,1\nIL1RN,0.62,1.025,1\nCTSA,0.64,0.915,1\nHHIPL1,0.53,0.68,1\nPLAU,1.11,0.79,0\nCCL5,1.69,0.61,0\nPSRC1,-0.51,-0.84,0")
stopifnot(setequal(LB$gene, w[sustained == TRUE]$gene)); LB[w, on = "gene", `:=`(x = i.b_crude, y = i.b_adjusted)]
LB[, `:=`(ex = tx + (hj - 0.5) * 0.04, ey = ty - 0.055 * (hj == 0.5))]                                    # leader end, just off the text
p5b <- p5b + geom_segment(data = LB, aes(x = x, y = y, xend = ex, yend = ey), inherit.aes = FALSE, linewidth = LEADER$lwd, colour = LEADER$col) +
  geom_point(data = w[sustained == TRUE], aes(fill = grp), shape = 21, colour = "white", stroke = 0.25, size = 1.9, show.legend = FALSE) +
  geom_text(data = LB, aes(tx, ty, label = gene, hjust = hj), inherit.aes = FALSE, size = pt2mm(5.2), fontface = "italic", colour = COL$ink)
save_panels("Fig5", list(b = pn(p5b, B[1], B[2])))

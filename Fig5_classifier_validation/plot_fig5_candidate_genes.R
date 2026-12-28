#!/usr/bin/env Rscript
# plot_fig5_candidate_genes.R — Fig. 5a–c: candidate-gene differences before and after adjustment for estimated cell composition (results of script 37).
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_plot_theme.R")
mns <- function(x) gsub("-", "\u2212", x, fixed = TRUE); num <- function(b) mns(format(b, trim = TRUE, drop0trailing = TRUE))
w <- rd("37_candidate_gene_summary.csv"); res <- rd("37_candidate_gene_meta.csv"); per <- rd("37_candidate_gene_per_cohort.csv")
GRP <- c("Tier-1 GWAS gene", "Not GWAS-prioritized"); w[, grp := factor(fifelse(tier1, GRP[1], GRP[2]), levels = GRP)]; GC <- setNames(c(COL$blue, COL$red), GRP)
# a: unadjusted difference per cohort and pooled, genes with FDR < 0.05
s <- w[fdr_crude < 0.05]; ord <- s[order(-b_crude)]$gene; CO <- c("GSE232911", "GSE57691", "GSE47472", "GSE183464")
h <- rbind(per[model == "crude" & gene %in% ord, .(gene, row = cohort, b, st = p < 0.05)], s[, .(gene, row = "Pooled", b = b_crude, st = TRUE)], s[, .(gene, row = "Pooled, adjusted", b = b_adjusted, st = fdr_adjusted < 0.05)])
h[, `:=`(row = factor(row, levels = rev(c(CO, "Pooled", "Pooled, adjusted"))), g = factor(gene, levels = ord), grp = w$grp[match(gene, w$gene)])]
ng <- s[, .N, by = grp]; h[, fac := factor(sprintf("%s (%d)", grp, ng$N[match(grp, ng$grp)]), levels = sprintf("%s (%d)", GRP, ng$N[match(GRP, ng$grp)]))]
p5a <- ggplot(h, aes(g, row, fill = b)) + geom_tile(colour = "white", linewidth = 0.25) + geom_text(data = h[st == TRUE], aes(label = "*", colour = abs(b) > 1.3), size = pt2mm(6), vjust = 0.78) +
  geom_hline(yintercept = 2.5, linewidth = 0.4, colour = COL$ink) + facet_grid(~ fac, scales = "free_x", space = "free_x") + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = COL$ink), guide = "none") +
  scale_fill_gradient2(low = DIVERGE["low"], mid = DIVERGE["mid"], high = DIVERGE["high"], limits = c(-2, 2), oob = squish, breaks = c(-2, 0, 2), labels = c("\u2264 \u22122", "0", "\u2265 2"), name = "AAA \u2212 control (s.d.)") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) +
  guides(fill = guide_colourbar(direction = "horizontal", title.position = "left", title.vjust = 0.9, theme = theme(legend.key.width = unit(14, "mm"), legend.key.height = unit(1.6, "mm")))) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic", size = 5.5), axis.line = element_blank(), axis.ticks = element_blank(), panel.spacing.x = unit(2, "mm"), strip.text = element_text(size = BASE), strip.clip = "off",
        legend.position = "top", legend.justification.top = "left", legend.location = "plot", legend.box.spacing = unit(-7, "pt"), legend.title = element_text(margin = margin(r = 6)),   # colour bar at top left, level with the group titles
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(3, 4, 3, 3))
# b: unadjusted vs adjusted pooled difference (compact 70 x 66 mm panel with fixed label layout)
B <- c(70, 66); w[, sus := factor(fifelse(sustained, "FDR < 0.05 before and after", "Other"), levels = c("FDR < 0.05 before and after", "Other"))]
p5b <- ggplot(w[order(sustained)], aes(b_crude, b_adjusted)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey80") + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey80") +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_point(aes(fill = grp, alpha = sus, size = sus), shape = 21, colour = "white", stroke = 0.25) + scale_fill_manual(values = GC, name = NULL) + scale_alpha_manual(values = c(1, 0.35), name = NULL) + scale_size_manual(values = c(1.9, 1.4), name = NULL) +
  scale_x_continuous(labels = num, limits = c(-1.65, 1.95)) + scale_y_continuous(labels = num, limits = c(-1.1, 1.75)) + labs(x = "Unadjusted difference (s.d.)", y = "Adjusted for cell composition (s.d.)") +
  guides(fill = guide_legend(order = 1, override.aes = list(size = 1.9)), alpha = guide_legend(order = 2, override.aes = list(fill = "grey30")), size = guide_legend(order = 2)) +
  theme(legend.position = "inside", legend.position.inside = c(0.01, 0.99), legend.justification.inside = c(0, 1), legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(0, "mm"), legend.key.size = unit(2.4, "mm"), legend.margin = margin(0, 0, 0, 0), legend.background = element_blank(), legend.text = element_text(margin = margin(l = 1.5)), plot.margin = margin(3, 4, 3, 3))
# Fixed label positions for this panel size (tx, ty: text anchor in data units; hj: 1 = text left of the anchor)
LB <- fread(text = "gene,tx,ty,hj
CDK6,1.24,1.46,1\nENTPD1,1.57,1.36,0\nNFKB1,1.64,1.145,0\nPLAUR,0.97,1.345,0.5\nMMP12,1.15,1.225,0\nMMP9,1.37,1.03,0\nCDKN2B,1.35,0.925,0\nIL6,0.95,0.90,1
SNCA,0.70,1.24,1\nIL1RN,0.62,1.025,1\nCTSA,0.64,0.915,1\nHHIPL1,0.53,0.68,1\nPLAU,1.11,0.79,0\nCCL5,1.69,0.61,0\nPSRC1,-0.51,-0.84,0")
stopifnot(setequal(LB$gene, w[sustained == TRUE]$gene)); LB[w, on = "gene", `:=`(x = i.b_crude, y = i.b_adjusted)]
LB[, `:=`(ex = tx + (hj - 0.5) * 0.04, ey = ty - 0.055 * (hj == 0.5))]                                    # leader end, just off the text
p5b <- p5b + geom_segment(data = LB, aes(x = x, y = y, xend = ex, yend = ey), inherit.aes = FALSE, linewidth = LEADER$lwd, colour = LEADER$col) +
  geom_point(data = w[sustained == TRUE], aes(fill = grp), shape = 21, colour = "white", stroke = 0.25, size = 1.9, show.legend = FALSE) +
  geom_text(data = LB, aes(tx, ty, label = gene, hjust = hj), inherit.aes = FALSE, size = pt2mm(5.2), fontface = "italic", colour = COL$ink)
# c: genes significant before and after adjustment (left, forest plot in the colours of b; right, sensitivity analyses and drug targets as in Fig. 6a)
dr <- rd("06_OT_target_tractability.csv"); DT <- dr[is_tier1_causal == TRUE & max_stage_num >= 2]$gene_symbol; stopifnot(length(DT) == 22)
KT <- w[sustained == TRUE][order(b_adjusted)]; KT[, lab := sprintf("<span style='color:%s'><i>%s</i></span>", ifelse(tier1, COL$blue, COL$red), gene)]; NG <- nrow(KT)
KT[, y := seq_len(.N)]; ML <- c("Unadjusted", "Adjusted")
f <- res[gene %in% KT$gene & model %in% c("crude", "adjusted")][, m := factor(model, levels = c("crude", "adjusted"), labels = ML)]
f[, `:=`(y = KT$y[match(gene, KT$gene)] + fifelse(m == ML[1], 0.17, -0.17), grp = KT$grp[match(gene, KT$gene)])]
f[, col := fifelse(m == ML[2], GC[as.character(grp)], lighten(GC[as.character(grp)], 0.5))]
band <- data.table(y = seq(NG, 1, by = -2)); BAND <- "#F4F5F7"
YS <- function(lb) scale_y_continuous(breaks = KT$y, labels = lb, expand = c(0, 0)); YL <- c(0.5, NG + 0.5)
c1 <- ggplot(f) + geom_rect(data = band, aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5), fill = BAND) +
  geom_vline(xintercept = 0, linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_segment(aes(x = lo, xend = hi, y = y, yend = y, colour = col), linewidth = 0.4) +
  geom_point(aes(b, y, colour = col, shape = m), size = 1.35, fill = "white", stroke = 0.45) +
  scale_colour_identity() + scale_shape_manual(values = setNames(c(21, 16), ML), name = NULL) +
  scale_x_continuous(breaks = -1:2, labels = num, limits = c(-1.5, 2.25), expand = c(0, 0)) + YS(KT$lab) + coord_cartesian(ylim = YL) + labs(x = "AAA \u2212 control (s.d., 95% CI)", y = NULL) +
  guides(shape = guide_legend(override.aes = list(colour = "grey30", size = 1.5))) +
  theme(axis.text.y = ggtext::element_markdown(), axis.ticks.y = element_blank(), legend.position = "top", legend.key.size = unit(2.4, "mm"), legend.key.spacing.x = unit(1.5, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(3, "pt"), plot.margin = margin(3, 0, 3, 3))
SE <- c(s_VSMC = "VSMC\nonly", s_6states = "Six cell\nstates", s_no47472 = "Without\nGSE47472", s_sharedctrl = "Shared ctrls\nonce")
CX <- c(3.7, 10.2, 18.6, 28.2); DX <- 38.2; MW <- 42.4                                                  # column centres and matrix width, mm
q <- melt(KT[, c("y", names(SE)), with = FALSE], id.vars = "y")[, x := CX[match(variable, names(SE))]]
hd <- data.table(x = c(CX, DX), t = c(SE, "Phase \u2265 II\ndrug")); HY <- NG + 0.8
c2 <- ggplot(q) + geom_rect(data = band, aes(xmin = 0, xmax = MW, ymin = y - 0.5, ymax = y + 0.5), fill = BAND) +
  geom_point(data = q[value == TRUE], aes(x, y), shape = 16, size = 1.6, colour = COL$ink) + geom_point(data = q[value == FALSE], aes(x, y), shape = 21, size = 1.3, colour = "grey70", fill = "white", stroke = 0.35) +
  geom_point(data = KT[gene %in% DT], aes(DX, y), shape = 23, size = 1.6, fill = COL$amber, colour = COL$amber, stroke = 0.2) +
  geom_text(data = hd, aes(x, HY, label = t), vjust = 0, lineheight = 0.95, size = pt2mm(5)) +
  annotate("segment", x = 1, xend = 32.4, y = HY + 1.2, yend = HY + 1.2, linewidth = 0.25, colour = COL$ink) + annotate("text", x = 16.7, y = HY + 1.42, label = "Still FDR < 0.05", vjust = 0, size = pt2mm(5.5)) +
  scale_x_continuous(limits = c(0, MW), expand = c(0, 0)) + YS(NULL) + coord_cartesian(ylim = YL, clip = "off") + theme_void() + theme(plot.margin = margin(15, 3, 3, 4))
p5c <- c1 + c2 + plot_layout(widths = unit(c(1, MW), c("null", "mm")))
save_panels("Fig5", list(a = pn(p5a, 183, 46), b = pn(p5b, B[1], B[2]), c = pn(p5c, 92, 84, nobox = 2)))

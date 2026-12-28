#!/usr/bin/env Rscript
# 23_cns_scRNA_umap_markers.R — dual-cohort scRNA overview (UMAPs, per-patient composition, marker dot plot)
# Input: results/22_scRNA_umap_cells.csv.gz, results/22_scRNA_marker_dot_stats.csv (from 22_scRNA_umap_markers_compute.R)
# Output: figures_CNS/FigS9_scRNA_dual_cohort.pdf + panels/FigS9/FigS9a-f.pdf;
#         figures_CNS/FigS10_scRNA_marker_UMAP.pdf + panels/FigS10/FigS10a-b.pdf (marker feature plots; needs 22b output)
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_cns_theme.R")
suppressPackageStartupMessages({library(ggrastr); library(ggtext)})

allc  <- rd("22_scRNA_umap_cells.csv.gz")            # all cells (validation includes 129 unassigned "Other")
dots  <- rd("22_scRNA_marker_dot_stats.csv")
COH <- c(discovery = "Discovery", validation = "Validation")
allc[, Cohort := factor(COH[cohort], levels = COH)]; dots[, Cohort := factor(COH[cohort], levels = COH)]
cells <- allc[ct != "Other"]

# ---- cell-type order and palette: lineage blocks (myeloid reds/oranges, T/NK greens/teals, stromal blues) ----
CT <- c("Mac SPP1+ LAM", "Mac CD163+ LYVE1+", "Mac C1Q+ other", "Mono/Mac IL1B+", "Monocyte", "DC", "Neutrophil",
        "CD8 GZMK+", "CD8 GZMB+", "CD8 other", "CD4 Th1-like", "CD4 other", "Treg", "NK", "Other T/NK", "Mast",
        "B/Plasma", "Endothelial", "Fibroblast", "VSMC")
stopifnot(setequal(CT, unique(cells$ct)))
CT_COL <- setNames(c("#99000D", "#EF3B2C", "#FC9272", "#F16913", "#FDB863", "#E7298A", "#F4A6C8",
                     "#1B7837", "#5AAE61", "#A6DBA0", "#01665E", "#80CDC1", "#35978F", "#7FBC41", "#C7E9C0", "#8C6D31",
                     "#762A83", "#08519C", "#4292C6", "#9ECAE1"), CT)
CT_NUM <- setNames(seq_along(CT), CT)
CT_GRP <- list(Myeloid = CT[1:7], "T/NK" = CT[8:15], "Mast and B" = CT[16:17], Stromal = CT[18:20])
cells[, ct := factor(ct, levels = CT)]
# legend with bold group headers: header entries are invisible keys whose labels are bold (ggtext markdown)
hdr <- function(x) paste0("hdr_", x)
with_headers <- function(groups, labs) {
  br <- unlist(lapply(names(groups), function(g) c(if (nzchar(g)) hdr(g), groups[[g]])), use.names = FALSE)   # "" = no header
  lb <- ifelse(startsWith(br, "hdr_"), paste0("**", sub("^hdr_", "", br), "**"), labs[br])
  list(breaks = br, labels = lb, size = ifelse(startsWith(br, "hdr_"), 0, 1.5), is_hdr = startsWith(br, "hdr_"))
}

# ---- patient labels: numbered within cohort; one hue family per GEO dataset ----
pt <- unique(cells[, .(Cohort, dataset, patient)])[order(Cohort, dataset, patient)]
pt[, lab := sprintf("%s P%d", substr(Cohort, 1, 1), seq_len(.N)), by = Cohort]
cells[pt, on = .(Cohort, patient), pt_lab := i.lab]
fam <- function(n, h) sequential_hcl(n, h = h, c = c(75, 45), l = c(32, 72))
pt[, col := { ds <- unique(dataset); unlist(lapply(seq_along(ds), function(i) fam(sum(dataset == ds[i]), c(15, 235)[i]))) }, by = Cohort]
PT_COL <- setNames(pt$col, pt$lab)

umap_theme <- theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
                    panel.border = element_rect(fill = NA, colour = COL$ink, linewidth = 0.25), aspect.ratio = 1,
                    axis.title = element_text(size = BASE - 1, hjust = 0, colour = "grey35"),
                    legend.text = element_markdown(size = BASE - 1, margin = margin(l = 1)),
                    legend.key.size = unit(2.2, "mm"), legend.key.spacing.y = unit(0.1, "mm"), legend.box.spacing = unit(1.5, "mm"))
pt_size <- function(n) fifelse(n > 50000, 0.08, 0.3)

umap_ct <- function(co, legend = FALSE) {
  d <- allc[Cohort == co][sample(.N)]; d[, ct2 := fifelse(ct == "Other", "Unassigned", ct)]
  d <- d[order(ct2 != "Unassigned")]
  cen <- d[ct2 != "Unassigned", .(umap1 = median(umap1), umap2 = median(umap2)), by = ct2][, num := CT_NUM[ct2]]
  n_un <- d[ct2 == "Unassigned", .N]
  grp <- CT_GRP   # unassigned cells stay grey on the map but are not listed (removed by hand on the panel; noted in the legend text)
  L <- with_headers(grp, c(setNames(sprintf("%d %s", CT_NUM, CT), CT), Unassigned = sprintf("Unassigned (n = %d)", n_un)))
  vals <- c(CT_COL, Unassigned = "grey82", setNames(rep("white", sum(L$is_hdr)), L$breaks[L$is_hdr]))[L$breaks]   # same order as limits
  ggplot(d, aes(umap1, umap2, colour = ct2)) +
    rasterise(geom_point(size = pt_size(nrow(d)), stroke = 0, alpha = 0.85), dpi = 600) +
    geom_label_repel(data = cen, aes(label = num), size = pt2mm(5), colour = COL$ink, fill = alpha("white", 0.8),
                     label.size = 0, label.padding = unit(0.6, "pt"), label.r = unit(0.8, "pt"), fontface = "bold",
                     segment.size = LEADER$lwd, segment.colour = LEADER$col, min.segment.length = 0.3,
                     box.padding = 0.05, point.padding = 0, max.overlaps = Inf, seed = 1, force = 0.5) +
    scale_colour_manual(values = vals, limits = L$breaks, breaks = L$breaks, labels = L$labels, name = NULL, drop = FALSE) +
    guides(colour = if (legend) guide_legend(override.aes = list(size = L$size, alpha = 1), ncol = 1) else "none") +
    labs(title = sprintf("%s cohort", co),
         subtitle = sprintf("%s cells, %d patients, %d datasets", format(nrow(d), big.mark = ","), uniqueN(d$patient),
                            uniqueN(d$dataset)), x = "UMAP1", y = "UMAP2") + umap_theme
}
umap_pt <- function(co) {
  d <- cells[Cohort == co][sample(.N)]; p <- pt[Cohort == co]
  grp <- split(p$lab, factor(p$dataset, levels = unique(p$dataset)))
  L <- with_headers(grp, setNames(sub("^. ", "", p$lab), p$lab))
  vals <- c(PT_COL, setNames(rep("white", sum(L$is_hdr)), L$breaks[L$is_hdr]))[L$breaks]
  ggplot(d, aes(umap1, umap2, colour = pt_lab)) +
    rasterise(geom_point(size = pt_size(nrow(d)) * 0.7, stroke = 0, alpha = 0.7), dpi = 600) +
    scale_colour_manual(values = vals, limits = L$breaks, breaks = L$breaks, labels = L$labels, name = NULL, drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = L$size, alpha = 1), ncol = 1)) +
    labs(title = sprintf("%s: patients", co), subtitle = "Harmony-integrated; one hue per dataset",
         x = "UMAP1", y = "UMAP2") + umap_theme
}
sa <- umap_ct("Discovery"); sb <- umap_ct("Validation", legend = TRUE); sc <- umap_pt("Discovery"); sd <- umap_pt("Validation")

# FigS9a in the user's hand-edited form: title/subtitle inside the top-left corner, UMAP1/UMAP2 as an L inside the bottom-left
# corner (offsets in pt from the panel edges, measured on the user's PDF); extra headroom keeps the header off the clusters
txt_in <- function(label, x, y, hjust, vjust, size, col = COL$ink, face = "plain", rot = 0)
  annotation_custom(grid::textGrob(label, x = unit(0, "npc") + unit(x, "pt"), y = y, hjust = hjust, vjust = vjust, rot = rot,
                                   gp = grid::gpar(fontfamily = FONT, fontsize = size, col = col, fontface = face)))
umap_in <- function(p, co) {
  d <- allc[Cohort == co]
  p + labs(title = NULL, subtitle = NULL, x = NULL, y = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.16))) +
    txt_in(sprintf("%s cohort", co), 2.7, unit(1, "npc") - unit(4.4, "pt"), 0, 1, BASE + 0.5, face = "bold") +
    txt_in(sprintf("%s cells, %d patients, %d datasets", format(nrow(d), big.mark = ","), uniqueN(d$patient), uniqueN(d$dataset)),
           2.7, unit(1, "npc") - unit(12.9, "pt"), 0, 1, BASE - 0.5, col = "grey35") +
    txt_in("UMAP1", 11.2, unit(2.2, "pt"), 0, 0, BASE - 1, col = "grey35") +
    txt_in("UMAP2", 2.2, unit(8.9, "pt"), 0, 1, BASE - 1, col = "grey35", rot = 90) +
    theme(axis.title = element_blank(), plot.margin = margin(3, 3, 3, 3))
}
sa_in <- umap_in(sa, "Discovery")
# FigS9b: same form; legend rows packed tighter (text size unchanged) so the 24-row key fits the smaller panel height
sb_in <- umap_in(sb, "Validation") + theme(legend.key.size = unit(1.9, "mm"), legend.key.spacing.y = unit(0, "mm"),
                                              legend.box.spacing = unit(1, "mm"))

# ---- composition per patient (colours as in a/b) ----
comp <- cells[, .N, by = .(Cohort, pt_lab, ct)][, frac := N / sum(N), by = .(Cohort, pt_lab)]
ncell <- cells[, .N, by = .(Cohort, pt_lab)]
comp[, pt_lab := factor(sub("^. P", "", pt_lab), levels = unique(sub("^. P", "", pt$lab)))]
ncell[, pt_lab := factor(sub("^. P", "", pt_lab), levels = levels(comp$pt_lab))]
se <- ggplot(comp, aes(pt_lab, frac)) +
  geom_col(aes(fill = ct), width = 0.82, colour = "white", linewidth = 0.08) +
  geom_text(data = ncell, aes(y = 1.02, label = format(N, big.mark = ",")), size = pt2mm(BASE - 2), angle = 90,
            hjust = 0, colour = "grey30") +
  facet_grid(. ~ Cohort, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = CT_COL, guide = "none") +
  scale_y_continuous(labels = percent, breaks = seq(0, 1, 0.25), expand = c(0, 0), limits = c(0, 1.22)) +
  labs(title = "Composition per patient", subtitle = sprintf("%d AAA patients; cells on top", nrow(pt)),
       x = "Patient", y = "Share of cells") +
  theme(strip.text = element_text(face = "bold", size = BASE - 0.5), axis.text.x = element_text(size = BASE - 1.5),
        panel.spacing.x = unit(1.5, "mm"))

# ---- marker dot plot (mean expression z-scored across cell types within cohort; size = % expressing) ----
GENES <- unique(dots$gene)
# colour each marker by the lineage it marks (same colours as the cell types)
G_COL <- c(setNames(rep(CT_COL[["Mac CD163+ LYVE1+"]], 10), GENES[1:10]), CD1C = CT_COL[["DC"]], CLEC9A = CT_COL[["DC"]],
           setNames(rep(CT_COL[["CD8 GZMK+"]], 10), c("CD3E", "CD4", "CD8A", "GZMK", "GZMB", "TBX21", "FOXP3", "ENTPD1", "NKG7", "KLRD1")),
           MS4A1 = CT_COL[["B/Plasma"]], MZB1 = CT_COL[["B/Plasma"]], TPSAB1 = CT_COL[["Mast"]], CSF3R = "#D6619E",
           VWF = CT_COL[["Endothelial"]], PECAM1 = CT_COL[["Endothelial"]], MYH11 = CT_COL[["Fibroblast"]],
           ACTA2 = CT_COL[["Fibroblast"]], DCN = CT_COL[["Fibroblast"]], LUM = CT_COL[["Fibroblast"]])
stopifnot(all(GENES %in% names(G_COL)))
dots[, z := { s <- sd(log1p(mean_expr)); if (s > 0) (log1p(mean_expr) - mean(log1p(mean_expr))) / s else 0 }, by = .(Cohort, gene)]
dots[, z := pmin(pmax(z, -1.5), 2.5)]
dots[, `:=`(gx = match(gene, GENES), gy = length(CT) + 1 - CT_NUM[ct])]
key <- CJ(Cohort = factor(COH, levels = COH), ct = CT)[, gy := length(CT) + 1 - CT_NUM[ct]]
sep <- length(CT) + 0.5 - cumsum(lengths(CT_GRP))[-length(CT_GRP)]       # lines between lineage blocks
sf <- ggplot(dots, aes(gx, gy)) +
  geom_hline(yintercept = sep, colour = "grey80", linewidth = 0.2) +
  geom_tile(data = key, aes(x = -0.2, fill = ct), width = 0.7, height = 0.78) +
  geom_point(aes(size = pct, colour = z), stroke = 0) +
  facet_grid(. ~ Cohort) +
  scale_fill_manual(values = CT_COL, guide = "none") +
  scale_x_continuous(breaks = seq_along(GENES), expand = c(0, 0.6), limits = c(-0.6, length(GENES)),
                     labels = sprintf("<span style='color:%s'>*%s*</span>", G_COL[GENES], GENES)) +
  scale_y_continuous(breaks = length(CT) + 1 - seq_along(CT), labels = sprintf("%d %s", seq_along(CT), CT), expand = c(0, 0.6)) +
  scale_size_area(max_size = 2.6, breaks = c(10, 40, 80), labels = function(x) paste0(x, "%"), name = "Cells\nexpressing") +
  scale_colour_gradientn(colours = c("#F4F4F4", SEQ[3:9]), name = "Scaled mean\nexpression", breaks = c(-1, 0, 1, 2)) +
  guides(colour = guide_colourbar(order = 1, barwidth = unit(1.8, "mm"), barheight = unit(12, "mm")),
         size = guide_legend(order = 2)) +
  labs(title = "Canonical markers", x = NULL, y = NULL,
       subtitle = "Same 20 cell types in both cohorts; marker names coloured by the lineage they mark") +
  theme(axis.text.x = element_markdown(angle = 90, hjust = 1, vjust = 0.5, size = BASE - 1),
        axis.text.y = element_text(size = BASE - 1), axis.ticks = element_blank(), axis.line = element_blank(),
        panel.border = element_rect(fill = NA, colour = COL$ink, linewidth = 0.25),
        panel.grid.major = element_line(colour = "grey95", linewidth = 0.15), strip.text = element_text(face = "bold"),
        legend.title = element_text(size = BASE - 1, margin = margin(b = 1.5)), legend.text = element_text(size = BASE - 1.5),
        legend.key.size = unit(2.4, "mm"), legend.spacing.y = unit(3, "mm"))

row1 <- (sa_in | sb_in) + plot_layout(widths = c(1, 1))
row2 <- (sc | sd | wrap_elements(full = se + theme(plot.margin = margin(8, 4, 3, 9)))) + plot_layout(widths = c(1, 1, 0.95))   # e not aligned with the UMAP panels
fig <- (row1 / row2 / sf) + plot_layout(heights = c(1.3, 0.88, 1.45)) + plot_annotation(tag_levels = "a")
qpdf <- function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width, height = height,
                                                                 family = FONT, bg = "white")
ggsave(file.path(OUT, "FigS9_scRNA_dual_cohort.pdf"), fig, width = 183, height = 215, units = "mm", device = qpdf)
message("saved FigS9_scRNA_dual_cohort")
save_panels("FigS9", list(a = pn(sa_in, 50, 50), b = pn(sb_in, 75.5, 50), c = pn(sc, 62, 52), d = pn(sd, 62, 52),
                          e = pn(se, 62, 52), f = pn(sf, 183, 82)))

# FigS9f legend on its own, laid out horizontally (the user cut the legend out of FigS9f by hand): same scales as FigS9f,
# titles on one line above each key, text sizes unchanged. Output: panels/FigS9/FigS9f_legend.pdf
save_legend_h <- function(p, file, pad_pt = 3) {
  tf <- tempfile(fileext = ".pdf"); grDevices::quartz(type = "pdf", file = tf, family = FONT)   # measure with the output device
  g <- ggplotGrob(p); box <- g$grobs[[which(g$layout$name == "guide-box-bottom")]]
  w <- grid::convertWidth(sum(box$widths), "in", TRUE); h <- grid::convertHeight(sum(box$heights), "in", TRUE)
  invisible(grDevices::dev.off()); unlink(tf)
  pad <- pad_pt / 72
  grDevices::quartz(type = "pdf", file = file, width = w + 2 * pad, height = h + 2 * pad, family = FONT, bg = "white")
  grid::grid.newpage(); grid::pushViewport(grid::viewport(width = unit(w, "in"), height = unit(h, "in"))); grid::grid.draw(box)
  invisible(grDevices::dev.off())
}
sf_leg <- sf +
  guides(colour = guide_colourbar(title = "Scaled mean expression", order = 1, direction = "horizontal", title.position = "top",
                                  theme = theme(legend.key.width = unit(21, "mm"), legend.key.height = unit(1.8, "mm"))),
         size = guide_legend(title = "Cells expressing", order = 2, direction = "horizontal", title.position = "top", nrow = 1)) +
  theme(legend.position = "bottom", legend.box = "horizontal", legend.box.just = "top", legend.spacing.x = unit(4, "mm"),
        legend.key.spacing.x = unit(1, "mm"), legend.text = element_text(size = BASE - 1.5, margin = margin(l = 1, r = 1, t = 1)),
        legend.title = element_text(size = BASE - 1, margin = margin(b = 1.5)))
save_legend_h(sf_leg, file.path(OUT, "panels", "FigS9", "FigS9f_legend.pdf"))

# ================= FigS10: one canonical marker per cell type on the UMAPs (feature plots) =================
FEAT <- c(SPP1 = "Mac SPP1+ LAM", LYVE1 = "Mac LYVE1+", C1QA = "Macrophages", IL1B = "Mono/Mac IL1B+",
          CD14 = "Monocyte", CD1C = "DC", CSF3R = "Neutrophil", CD3E = "T cells", CD8A = "CD8 T cells",
          GZMK = "CD8 GZMK+", GZMB = "CD8 GZMB+ / NK", TBX21 = "CD4 Th1-like", FOXP3 = "Treg", NKG7 = "NK / cytotoxic",
          TPSAB1 = "Mast", MS4A1 = "B cells", MZB1 = "Plasma cells", VWF = "Endothelial", DCN = "Fibroblast", MYH11 = "VSMC")
fx <- rd("22b_scRNA_feature_expr.csv.gz")
stopifnot(all(names(FEAT) %in% names(fx)))
fl <- melt(fx[allc[, .(cell, cohort, Cohort, umap1, umap2)], on = .(cell, cohort), nomatch = NULL],
           id.vars = c("cell", "cohort", "Cohort", "umap1", "umap2"), measure.vars = names(FEAT), variable.name = "gene", value.name = "e")
fl[, s := { q <- quantile(e[e > 0], 0.99, names = FALSE); if (is.na(q) || q == 0) 0 * e else pmin(e / q, 1) }, by = .(Cohort, gene)]
fl[, strip := factor(sprintf("<b><i>%s</i></b><br><span style='font-size:%.1fpt;color:#595959'>%s</span>", gene, BASE - 1.5, FEAT[as.character(gene)]),
                     levels = sprintf("<b><i>%s</i></b><br><span style='font-size:%.1fpt;color:#595959'>%s</span>", names(FEAT), BASE - 1.5, FEAT))]
# Header in the user's hand-edited form: bold cohort name and grey cell count on one line; colour bar horizontal at the
# top right, level with the header and right-aligned to the grid (moved there by the user's request)
feat_plot <- function(co) {
  d <- fl[Cohort == co][order(s)]
  ggplot(d, aes(umap1, umap2, colour = s)) +
    rasterise(geom_point(size = fifelse(nrow(d) > 1e6, 0.02, 0.08), stroke = 0), dpi = 600) +
    facet_wrap(~ strip, nrow = 2) +
    scale_colour_gradientn(colours = c("grey88", SEQ[3:9]), limits = c(0, 1), breaks = c(0, 1), labels = c("0", "Max"),
                           name = "Scaled expression") +
    guides(colour = guide_colourbar(direction = "horizontal", title.position = "left",
                                    theme = theme(legend.key.width = unit(12, "mm"), legend.key.height = unit(1.8, "mm"),
                                                  legend.title = element_text(size = BASE - 1, vjust = 0.85, margin = margin(r = 3)),
                                                  legend.text = element_text(size = BASE - 1.5, margin = margin(t = 0.8))))) +
    labs(title = sprintf("%s cohort", co), subtitle = sprintf("%s cells", format(uniqueN(d$cell), big.mark = ",")),
         x = NULL, y = NULL) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(), aspect.ratio = 1,
          panel.border = element_rect(fill = NA, colour = COL$ink, linewidth = 0.25), panel.spacing = unit(1.2, "mm"),
          strip.text = element_markdown(size = BASE - 0.5, lineheight = 1.05, margin = margin(b = 1, t = 1)),
          plot.title = element_text(margin = margin(t = 9.2, b = 0)),
          # cell count on the title line, 63 pt from the left edge (as placed by hand on the panel)
          plot.subtitle = element_text(margin = margin(t = -5.8, l = 63.3, b = 5.8)),
          legend.position = "inside", legend.position.inside = c(1, 1), legend.justification = c(1, 0),
          legend.margin = margin(b = 14, r = 5))
}
fa <- feat_plot("Discovery"); fb <- feat_plot("Validation")
fig10 <- (fa / fb) + plot_annotation(tag_levels = "a")   # each panel keeps its own top-right colour bar
ggsave(file.path(OUT, "FigS10_scRNA_marker_UMAP.pdf"), fig10, width = 171.3, height = 114, units = "mm", device = qpdf)
message("saved FigS10_scRNA_marker_UMAP")
save_panels("FigS10", list(a = pn(fa, 171.3, 54.1), b = pn(fb, 171.3, 54.1)))

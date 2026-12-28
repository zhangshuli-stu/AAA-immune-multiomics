#!/usr/bin/env Rscript
# 24_cns_GSE232911_schematic.R — sampling-design schematic for GSE232911 (multi-region aortic wall bulk RNA-seq).
# Cross-sections of an AAA (intraluminal thrombus on one side) and a control aorta; sampled sites outlined in the
# Fig. 3d group colours; sample numbers are computed from results/03_GSE232911_multi_axis_scores.csv.
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_cns_theme.R")
suppressMessages(library(ggforce))

g9 <- rd("03_GSE232911_multi_axis_scores.csv")
pt_design <- g9[, .(n = .N, thr = paste(sort(unique(thrombus)), collapse = "+")), by = .(patient, group)]
n_ctrl   <- pt_design[group == "Control", .N]
n_aaa    <- pt_design[group == "AAA", .N]
n_paired <- pt_design[group == "AAA" & grepl("\\+", thr), .N]                       # both thrombus-covered and -free sites
n_s_th   <- g9[group == "AAA" & thrombus == "Thrombus-covered", .N]
n_s_nth  <- g9[group == "AAA" & thrombus == "Thrombus-free", .N]
n_s_ctrl <- g9[group == "Control", .N]
stopifnot(n_s_th + n_s_nth + n_s_ctrl == nrow(g9))

TIS  <- c(Media = "#E9B8AE", Adventitia = "#EFE2C4", ILT = "#7B3A30")              # tissue fills
SITE <- c(th = COL$red, nth = COL$amber, ctrl = "#9E9E9E")                          # = Fig. 3d group colours
ring <- function(x0, y0, r0, r, start = 0, end = 2 * pi, fill) data.frame(x0, y0, r0, r, start, end, fill)
deg  <- function(a) a * pi / 180                                                    # ggforce: 0 = 12 o'clock, clockwise
C_X <- 0;   C_Y <- -6.4                                                             # control aorta centre (below the AAA)
XLIM <- c(-6.2, 6.4); YLIM <- c(-8.5, 4.25)
SCH_W <- 59; SCH_H <- 59.5                                                          # mm; ~12.7 pt per unit, fonts as before

# geometry (arbitrary units, coord_fixed) — stacked: AAA on top, control aorta below
A <- c(0, 0);       aL <- 2.30; aM <- 2.75; aA <- 3.25                              # AAA: lumen / media / adventitia radii
C <- c(C_X, C_Y);   cL <- 1.15; cM <- 1.55; cA <- 1.95                              # control aorta
w <- 11                                                                             # half-width of a sampled wedge (deg)
tissue <- rbind(ring(A[1], A[2], aM, aA, fill = "Adventitia"), ring(A[1], A[2], aL, aM, fill = "Media"),
                ring(A[1], A[2], 1.45, aL, deg(205), deg(335), fill = "ILT"),
                ring(C[1], C[2], cM, cA, fill = "Adventitia"), ring(C[1], C[2], cL, cM, fill = "Media"))
sites <- rbind(ring(A[1], A[2], aL, aA, deg(270 - w), deg(270 + w), fill = "th"),
               ring(A[1], A[2], aL, aA, deg(90 - w), deg(90 + w), fill = "nth"),
               ring(C[1], C[2], cL, cA, deg(90 - 20), deg(90 + 20), fill = "ctrl"))
ma <- data.frame(x = c(-(aL + aM) / 2, -(aM + aA) / 2, (aL + aM) / 2, (aM + aA) / 2, C[1] + (cL + cM) / 2, C[1] + (cM + cA) / 2),
                 y = rep(c(A[2], C[2]), c(4, 2)), lab = rep(c("M", "A"), 3))
site_x <- c(A[1] - aA - 0.25, A[1] + aA + 0.25, C[1] + cA + 0.25)
site_y <- c(A[2], A[2], C[2])

p_sch <- ggplot() +
  geom_arc_bar(data = tissue, aes(x0 = x0, y0 = y0, r0 = r0, r = r, start = start, end = end, fill = fill),
               colour = NA, n = 720) +
  geom_arc_bar(data = sites, aes(x0 = x0, y0 = y0, r0 = r0, r = r, start = start, end = end, colour = fill),
               fill = NA, linewidth = 0.45, linetype = "22", n = 180) +
  geom_text(data = ma, aes(x, y, label = lab), size = pt2mm(4.8), fontface = "bold", colour = COL$ink) +
  annotate("text", x = A[1] + 0.5, y = A[2], label = "Lumen", size = pt2mm(5.5), colour = "grey55") +
  annotate("text", x = A[1] - 1.88, y = A[2] + 1.0, label = "ILT", size = pt2mm(5.5), colour = "white", fontface = "bold") +
  annotate("text", x = C[1], y = C[2], label = "Lumen", size = pt2mm(5), colour = "grey55") +
  # site labels outside the wedges
  annotate("text", x = site_x, y = site_y, hjust = c(1, 0, 0), size = pt2mm(6), fontface = "bold", lineheight = 0.9,
           label = c("Thrombus-\ncovered", "Thrombus-\nfree", "Control\nwall"), colour = c(SITE[["th"]], SITE[["nth"]], "grey40")) +
  # sample numbers on the drawing, under each site label (media + adventitia)
  annotate("text", x = site_x, y = site_y - 0.68, hjust = c(1, 0, 0), vjust = 1, lineheight = 0.9,
           label = c(sprintf("n = %d", n_s_th), sprintf("n = %d\n(%d paired)", n_s_nth, n_paired), sprintf("n = %d", n_s_ctrl)),
           size = pt2mm(6), colour = c(SITE[["th"]], SITE[["nth"]], "grey40")) +
  # headers
  annotate("text", x = A[1], y = A[2] + aA + 0.65, label = sprintf("AAA (%d patients, n = %d)", n_aaa, n_s_th + n_s_nth),
           size = pt2mm(6.5), fontface = "bold") +
  annotate("text", x = C[1], y = C[2] + cA + 0.65, label = sprintf("Control aorta (%d individuals, n = %d)", n_ctrl, n_s_ctrl),
           size = pt2mm(6.5), fontface = "bold") +
  scale_fill_manual(values = TIS, breaks = c("Media", "Adventitia", "ILT"),
                    labels = c("Media", "Adventitia", "Thrombus (ILT)"), name = NULL) +
  scale_colour_manual(values = SITE, guide = "none") +
  coord_fixed(xlim = XLIM, ylim = YLIM, expand = FALSE, clip = "off") +
  guides(fill = guide_legend(ncol = 1, override.aes = list(colour = NA))) +
  theme_void(base_family = FONT) +
  theme(legend.position = "inside", legend.position.inside = c(0.005, 0.005), legend.justification = c(0, 0),  # lower-left, beside the control
        legend.direction = "vertical", legend.text = element_text(size = 5.8, colour = COL$ink),
        legend.key.size = unit(2.3, "mm"), legend.key.spacing.y = unit(0.4, "mm"),
        plot.margin = margin(4, 4, 4, 4))

d <- file.path(OUT, "panels", "Fig3"); dir.create(d, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(d, "Fig3d.pdf"), p_sch, width = SCH_W, height = SCH_H, units = "mm",
       device = function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width,
                                                                       height = height, family = FONT, bg = "white"))
message("saved panels/Fig3/Fig3d.pdf")

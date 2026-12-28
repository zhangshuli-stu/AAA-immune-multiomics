#!/usr/bin/env Rscript
# 15_cns_theme.R — shared CNS-style theme, palette and I/O helpers for figures_CNS/
# Every number drawn on a figure is computed from results/*.csv; nothing is hard-coded.
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel); library(patchwork)
  library(scales); library(ggbeeswarm); library(colorspace)
})

PROJ <- "__AAA_ROOT__/AAA_Q1_multiomics"
RES  <- file.path(PROJ, "results")
OUT  <- file.path(PROJ, "figures_CNS")
dir.create(OUT, showWarnings = FALSE)
RES47 <- file.path(PROJ, "results_realigned47472")   # main results since 2026-12-23: GSE47472 probe rows re-aligned (scripts 34, 35)
rd <- function(f) { g <- file.path(RES47, f); fread(if (file.exists(g)) g else file.path(RES, f)) }

FONT <- "Arial"
BASE <- 6.5                     # pt; Nature/Cell body text in figures 5–7 pt
pt2mm <- function(x) x / .pt    # text size in geom_text is mm

# ---- Palette (checked with colorspace CVD simulation: min OKLab dE 8.4 deutan) ----
COL <- list(
  red = "#C0392B", blue = "#2E5A88", teal = "#2A9D8F", purple = "#8E6BB0",
  amber = "#E39B3A", grey = "#8C8C8C", lightgrey = "#D9D9D9", ink = "#222222"
)
LINEAGE <- c("Myeloid" = COL$red, "Stromal" = COL$blue, "B/plasma" = COL$purple, "T/NK/mast" = COL$teal)
COHORT  <- c("Discovery" = COL$amber, "Validation" = "#4A4A4A")
DIVERGE <- c(low = COL$blue, mid = "#F4F4F4", high = COL$red)
SEQ     <- sequential_hcl(9, "Reds 3", rev = TRUE)   # single hue, light -> dark

lineage_of <- function(ct) {
  fifelse(ct %in% c("Mac CD163+ LYVE1+","Mac SPP1+ LAM","Mac C1Q+ other","Mono/Mac IL1B+","Monocyte","DC","Neutrophil"), "Myeloid",
  fifelse(ct %in% c("Fibroblast","VSMC","Endothelial"), "Stromal",
  fifelse(ct == "B/Plasma", "B/plasma", "T/NK/mast")))
}

theme_cns <- function(base = BASE) {
  theme_classic(base_size = base, base_family = FONT) +
    theme(
      line = element_line(linewidth = 0.25, colour = COL$ink),
      axis.line = element_line(linewidth = 0.25, colour = COL$ink),
      axis.ticks = element_line(linewidth = 0.25, colour = COL$ink),
      axis.ticks.length = unit(0.8, "mm"),
      axis.text = element_text(size = base - 0.5, colour = COL$ink),
      axis.title = element_text(size = base, colour = COL$ink),
      plot.title = element_text(size = base + 0.5, face = "bold", hjust = 0, margin = margin(b = 2)),
      plot.subtitle = element_text(size = base - 0.5, colour = "grey35", hjust = 0, margin = margin(b = 2)),
      plot.title.position = "plot",
      plot.tag = element_text(size = 8, face = "bold", family = FONT),
      plot.tag.location = "margin",
      plot.tag.position = "topleft",
      legend.title = element_text(size = base - 0.5),
      legend.text = element_text(size = base - 1),
      legend.key.size = unit(2.6, "mm"),
      legend.spacing = unit(1, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.background = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = base, face = "bold", margin = margin(b = 1.5, t = 1.5)),
      panel.spacing = unit(2, "mm"),
      plot.margin = margin(4, 4, 3, 4)
    )
}
theme_set(theme_cns())
update_geom_defaults("text", list(family = FONT, size = pt2mm(BASE - 1), colour = COL$ink))
update_geom_defaults("text_repel", list(family = FONT))

# P-value text without plotmath: 3.4e-05 -> "P = 3.4 × 10⁻⁵"
sup <- c("0"="⁰","1"="¹","2"="²","3"="³","4"="⁴","5"="⁵","6"="⁶","7"="⁷","8"="⁸","9"="⁹","-"="⁻")
p_txt <- function(p, lab = "P") {
  vapply(p, function(x) {
    if (is.na(x)) return(paste(lab, "= NA"))
    if (x >= 1e-3) return(sprintf("%s = %s", lab, formatC(x, format = "fg", digits = 2)))
    e <- floor(log10(x)); m <- x / 10^e
    ex <- paste(sup[strsplit(as.character(e), "")[[1]]], collapse = "")
    sprintf("%s = %.1f × 10%s", lab, m, ex)
  }, character(1))
}
# Same, as ggtext markdown: Arial has no superscript minus (U+207B renders as a box), so use <sup> with a true minus (U+2212)
p_md <- function(p, lab = "P") {
  vapply(p, function(x) {
    if (is.na(x) || x >= 1e-3) return(p_txt(x, lab))
    e <- floor(log10(x)); m <- x / 10^e
    sprintf("%s = %.1f × 10<sup>%s</sup>", lab, m, sub("-", "\u2212", as.character(e), fixed = TRUE))
  }, character(1))
}
stars <- function(q) fifelse(q < 0.001, "***", fifelse(q < 0.01, "**", fifelse(q < 0.05, "*", "")))

# Axis titles with sub/superscript or italics: ggtext markdown in Arial (plotmath would embed the Symbol font)
md_x <- theme(axis.title.x = ggtext::element_markdown())
md_y <- theme(axis.title.y = ggtext::element_markdown())
NEGLOGP <- "−log<sub>10</sub>(*P*)"

# R 4.6.1 quartz(type = "pdf") writes raster images upside down (colour bars, ggrastr-rasterised layers, geom_raster).
# Pre-flip every raster at draw time when the active device is quartz, so it lands the right way up; other devices untouched.
# Quartz PDF also re-uses the first raster of a page for a later one of the same pixel count (seen 2026-12-23: FigS6d's
# horizontal colour bar was drawn with FigS6c's vertical bar image). Colour bars (one row or one column) are therefore
# repeated along their length-1 side by a cycling count, which gives each bar on a page its own size without changing it.
.cns_rast <- new.env(); .cns_rast$k <- 0L
registerS3method("makeContent", "rastergrob", function(x) {
  if (grepl("quartz", names(grDevices::dev.cur()))) {
    r <- as.raster(x$raster); r <- r[nrow(r):1, , drop = FALSE]
    if (min(dim(r)) == 1L) {
      .cns_rast$k <- .cns_rast$k %% 64L + 1L
      r <- if (nrow(r) == 1L) r[rep(1L, .cns_rast$k), , drop = FALSE] else r[, rep(1L, .cns_rast$k), drop = FALSE]
    }
    x$raster <- r
  }
  x
}, envir = asNamespace("grid"))

save_one <- function(p, stem, w_mm, h_mm) {
  # macOS Quartz PDF: correct Arial kerning/word spacing (cairo_pdf collapses spaces); fonts embedded as ArialMT subsets
  qpdf <- function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width, height = height,
                                                                     family = FONT, bg = "white")
  ggsave(paste0(stem, ".pdf"), p, width = w_mm, height = h_mm, units = "mm", device = qpdf)
  ggsave(paste0(stem, ".png"), p, width = w_mm, height = h_mm, units = "mm", dpi = 450, device = ragg::agg_png, bg = "white")
}
save_fig <- function(p, name, w_mm = 183, h_mm = 170) {
  save_one(p, file.path(OUT, name), w_mm, h_mm)
  message("saved ", name)
}
# Each panel as its own file: figures_CNS/panels/<fig>/<fig><letter>.pdf/.png, sized close to its footprint in the full figure
# nobox: indices of sub-plots (patchwork order: first ... last) that get no panel box, e.g. a text table
pn <- function(p, w_mm, h_mm, nobox = integer()) list(p = p, w = w_mm, h = h_mm, nobox = nobox)
save_panels <- function(fig, panels) {
  d <- file.path(OUT, "panels", fig); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  # Panels: closed box around every plotting area (replaces the open L-shaped axis lines); PDF only
  boxed <- theme(panel.border = element_rect(fill = NA, colour = COL$ink, linewidth = 0.25), axis.line = element_blank())
  qpdf <- function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width, height = height,
                                                                     family = FONT, bg = "white")
  add_box <- function(p, skip) {
    if (!inherits(p, "patchwork")) return(if (1 %in% skip) p else p + boxed)
    subs <- p$patches$plots; n <- length(subs) + 1
    for (i in seq_along(subs)) if (!(i %in% skip)) subs[[i]] <- subs[[i]] & boxed
    p$patches$plots <- subs
    if (!(n %in% skip)) p <- p + boxed                                    # '+' on a patchwork themes its last plot
    p
  }
  for (nm in names(panels)) ggsave(file.path(d, paste0(fig, nm, ".pdf")), add_box(panels[[nm]]$p, panels[[nm]]$nobox),
                                   width = panels[[nm]]$w, height = panels[[nm]]$h, units = "mm", device = qpdf)
  message("saved panels ", fig, ": ", paste(names(panels), collapse = ", "))
}

# ---- Leader-line labels: one style everywhere (same as the hand-arranged Fig. 1a) ----
# Every label gets a straight leader of the same length and width. Directions are searched (24 angles) so that labels
# stay inside the panel, never overlap each other or 'avoid' boxes, and cover as few points as possible. A longer leader
# competes on cost (each step costs about as much as covering a mid-sized dot), so it is chosen only in crowded spots;
# such labels are reported. Leaders never cross each other or other labels.
LEADER <- list(len = 7, lwd = 0.2, col = "grey40", gap_pt = 0.8, gap_txt = 1)   # pt (lwd in ggplot mm units = 0.43 pt)
leader_labels <- function(p, lab, w_mm, h_mm, size_pt = 5.3, fontface = "plain", avoid = list(), prefer = NULL,
                          len = LEADER$len) {
  # len: leader length (pt) for this panel; all leaders of a panel share it unless no position is free
  # lab: data.frame with x, y (data units) and label. avoid: list of c(x0, y0, x1, y1) boxes in panel npc.
  b  <- ggplot_build(p); pp <- b$layout$panel_params[[1]]
  xr <- pp$x.range; yr <- pp$y.range
  g  <- ggplot_gtable(b)
  tf <- tempfile(fileext = ".pdf")
  grDevices::quartz(type = "pdf", file = tf, width = w_mm / 25.4, height = h_mm / 25.4, family = FONT)
  on.exit({ grDevices::dev.off(); unlink(tf) }, add = TRUE)
  pl <- g$layout[grepl("^panel", g$layout$name), ]
  W  <- w_mm / 25.4 * 72 - sum(grid::convertWidth(g$widths[-(pl$l:pl$r)], "pt", valueOnly = TRUE))
  H  <- h_mm / 25.4 * 72 - sum(grid::convertHeight(g$heights[-(pl$t:pl$b)], "pt", valueOnly = TRUE))
  if (isTRUE(g$respect)) {                                                # fixed aspect ratio: panel is the largest fitting box
    r <- as.numeric(g$heights[pl$t]) / as.numeric(g$widths[pl$l])
    if (H / W > r) H <- W * r else W <- H / r
  }
  X  <- function(x) (x - xr[1]) / diff(xr) * W; Y <- function(y) (y - yr[1]) / diff(yr) * H
  # obstacles: every point drawn by point layers (radius from ggplot's point size)
  pts <- rbindlist(lapply(seq_along(b$data), function(i) {
    if (!inherits(p$layers[[i]]$geom, "GeomPoint")) return(NULL)
    d <- b$data[[i]]; st <- if (is.null(d$stroke)) 0.5 else d$stroke
    data.table(X = X(d$x), Y = Y(d$y), r = 0.375 * (d$size * .pt + st * .stroke / 2))
  }))
  lab <- as.data.table(lab)[, `:=`(X = X(x), Y = Y(y))]
  lab[, r := { j <- vapply(seq_len(.N), function(k) which.min((pts$X - X[k])^2 + (pts$Y - Y[k])^2), 1L); pts$r[j] }]
  lab[, tw := vapply(label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = grid::gpar(
    fontsize = size_pt, fontfamily = FONT, fontface = fontface))), "pt", valueOnly = TRUE), 1)]
  th <- size_pt * 0.8
  av <- lapply(avoid, function(a) c(a[1] * W, a[2] * H, a[3] * W, a[4] * H))
  ov <- function(a, b) a[1] < b[3] && a[3] > b[1] && a[2] < b[4] && a[4] > b[2]
  seg_hits_box <- function(x0, y0, x1, y1, bx) {               # sampled test is enough at this scale
    t <- seq(0, 1, length.out = 12); any((x0 + t * (x1 - x0)) > bx[1] & (x0 + t * (x1 - x0)) < bx[3] &
                                         (y0 + t * (y1 - y0)) > bx[2] & (y0 + t * (y1 - y0)) < bx[4])
  }
  ang <- seq(0, 345, by = 15) * pi / 180
  # most crowded labels first
  lab[, crowd := vapply(seq_len(.N), function(k) sum(sqrt((pts$X - X[k])^2 + (pts$Y - Y[k])^2) < 25), 1)]
  ord <- order(-lab$crowd); boxes <- list(); segs <- list(); out <- vector("list", nrow(lab))
  seg_x <- function(a, b) {                                   # do segments a and b (x0, y0, x1, y1) cross?
    o <- function(p, q, r) sign((q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1]))
    p1 <- a[1:2]; p2 <- a[3:4]; q1 <- b[1:2]; q2 <- b[3:4]
    o(p1, p2, q1) != o(p1, p2, q2) && o(q1, q2, p1) != o(q1, q2, p2)
  }
  for (k in ord) {
    best <- NULL
    for (L in len * c(1, 1.6, 2.3, 3, 4, 5.5, 7, 9, 11.5, 14)) {
      for (a in ang) for (hv in 1:3) {
        dx <- cos(a); dy <- sin(a); r0 <- lab$r[k] + LEADER$gap_pt
        if (hv > 1 && abs(dx) >= 0.35) next                               # left/right-aligned text only for vertical leaders
        x0 <- lab$X[k] + dx * r0; y0 <- lab$Y[k] + dy * r0
        x1 <- lab$X[k] + dx * (r0 + L); y1 <- lab$Y[k] + dy * (r0 + L)
        hj <- if (abs(dx) < 0.35) c(0.5, 1, 0)[hv] else if (dx > 0) 0 else 1
        vj <- if (abs(dy) < 0.35) 0.5 else if (dy > 0) 0 else 1
        ax <- x1 + dx * LEADER$gap_txt; ay <- y1 + dy * LEADER$gap_txt
        if (abs(dx) < 0.35 && hj != 0.5) ax <- lab$X[k] + (if (hj == 1) 1 else -1) * (lab$r[k] + 0.5)  # text ends just past the dot
        bx <- c(ax - hj * lab$tw[k], ay - vj * th, ax + (1 - hj) * lab$tw[k], ay + (1 - vj) * th)
        if (bx[1] < 1.5 || bx[2] < 1.5 || bx[3] > W - 1.5 || bx[4] > H - 1.5) next
        if (any(vapply(c(boxes, av), function(o) ov(bx, o), TRUE))) next
        if (any(vapply(boxes, function(o) seg_hits_box(x0, y0, x1, y1, o), TRUE))) next
        # never cover or run through another labelled point
        oth <- lab[-k]
        if (nrow(oth) && any(oth$X + oth$r > bx[1] & oth$X - oth$r < bx[3] & oth$Y + oth$r > bx[2] & oth$Y - oth$r < bx[4])) next
        if (nrow(oth) && any(vapply(seq(0, 1, length.out = 10), function(t)
          any((oth$X - (x0 + t * (x1 - x0)))^2 + (oth$Y - (y0 + t * (y1 - y0)))^2 < (oth$r + 0.3)^2), TRUE))) next
        # soft cost: points under the text box (own point counts heavily), points the line crosses, direction preference
        hit <- pts$X + pts$r > bx[1] & pts$X - pts$r < bx[3] & pts$Y + pts$r > bx[2] & pts$Y - pts$r < bx[4]
        own <- (lab$X[k] + lab$r[k] > bx[1] & lab$X[k] - lab$r[k] < bx[3] & lab$Y[k] + lab$r[k] > bx[2] & lab$Y[k] - lab$r[k] < bx[4])
        tt <- seq(0.15, 1, length.out = 8)
        crs <- sum(vapply(tt, function(t) any((pts$X - (x0 + t * (x1 - x0)))^2 + (pts$Y - (y0 + t * (y1 - y0)))^2 < pts$r^2), TRUE))
        cost <- sum(pts$r[hit]^2) + 1e3 * own + 3 * crs + 0.5 * (1 - abs(dx)) + 0.3 * (hv > 1) +
          if (!is.null(prefer)) 2 * (1 - cos(a - prefer)) else 0
        if (is.null(best) || cost < best$cost) best <- list(cost = cost, x0 = x0, y0 = y0, x1 = x1, y1 = y1, ax = ax, ay = ay, hj = hj, vj = vj, bx = bx, L = L)
      }
      if (!is.null(best)) break                                           # shortest feasible length wins
    }
    if (is.null(best)) stop("no free position for label ", lab$label[k])
    if (best$L > len) message("  longer leader (", best$L, " pt): ", lab$label[k])
    boxes[[length(boxes) + 1]] <- best$bx; segs[[length(segs) + 1]] <- c(best$x0, best$y0, best$x1, best$y1); out[[k]] <- best
  }
  ix <- function(v) xr[1] + v / W * diff(xr); iy <- function(v) yr[1] + v / H * diff(yr)
  sg <- data.table(label = lab$label, x0 = ix(sapply(out, `[[`, "x0")), y0 = iy(sapply(out, `[[`, "y0")),
                   x1 = ix(sapply(out, `[[`, "x1")), y1 = iy(sapply(out, `[[`, "y1")),
                   tx = ix(sapply(out, `[[`, "ax")), ty = iy(sapply(out, `[[`, "ay")),
                   hj = sapply(out, `[[`, "hj"), vj = sapply(out, `[[`, "vj"))
  p + geom_segment(data = sg, aes(x = x0, y = y0, xend = x1, yend = y1), inherit.aes = FALSE,
                   linewidth = LEADER$lwd, colour = LEADER$col, lineend = "round") +
    geom_text(data = sg, aes(x = tx, y = ty, label = label, hjust = hj, vjust = vj), inherit.aes = FALSE,
              size = pt2mm(size_pt), fontface = fontface, colour = COL$ink) +
    coord_cartesian(xlim = xr, ylim = yr, expand = FALSE)
}

#!/usr/bin/env Rscript
# 37_candidate_genes_composition_adjusted.R — Fig. 5: are AAA-control differences of the 101 candidate genes explained by estimated cell composition?
# Within each cohort: expression (SD units) ~ group [+ cell fractions]; coefficients pooled by DerSimonian-Laird random effects; BH FDR across the 101 genes.
# Main adjustment: the three cell states with the largest absolute pooled effect in Fig. 4a (VSMC, C1Q+ macrophage, CD8 GZMK+ T). GSE47472 re-aligned (script 34).
suppressPackageStartupMessages({ library(data.table); library(limma) })
P <- "__AAA_ROOT__/AAA_Q1_multiomics"; R <- file.path(P, "results_realigned47472"); RAW <- file.path(dirname(P), "reanalysis_GZMK/data/raw/bulk")
bk <- readRDS(file.path(R, "P3_bulk_cohorts_realigned47472.rds")); dc <- fread(file.path(R, "04_bulk_deconvolution_5cohorts.csv")); mt <- fread(file.path(R, "04_deconv_meta_analysis_AAA_vs_Ctrl.csv"))
gen <- fread(file.path(P, "results/02_AAA_genetic_causal_genes_summary.csv")); T1 <- gen[tier == "Tier1_HighConf_Causal"]$gene_symbol
core_immune <- c("GZMK","GZMA","CCL5","CXCL9","CXCL10","STAT1","IRF1","CD8A","CD4","ENTPD1","MS4A1","CXCL13","SPP1","APOE","LIPA","LPL","IL6R","IL1RN","PLAUR","PLAU","MMP9","MMP12","VCAN","CDKN1A","ADAMTS8","FBN1","LOXL1","LTBP4","SORT1","NOX4","MYH11")
CO <- c("GSE232911", "GSE57691", "GSE47472", "GSE183464"); G <- Reduce(intersect, lapply(CO, function(n) rownames(bk[[n]]$E))); CAND <- intersect(unique(c(T1, core_immune)), G); stopifnot(length(CAND) == 101)
ADJ <- mt[order(-abs(g_meta))]$celltype[1:3]; SIG6 <- mt[fdr_meta < 0.05]$celltype; cat("main adjustment:", ADJ, "| FDR < 0.05 states:", SIG6, "\n")
FR <- union(ADJ, SIG6)
prep <- function(E, f, g) list(E = scale(E), f = scale(f), g = g)
D <- lapply(setNames(CO, CO), function(n) {
  m <- bk[[n]]$meta[group %in% c("AAA", "Control")]; E <- t(bk[[n]]$E[G, m$sample]); f <- as.matrix(dc[cohort == n][match(m$sample, sample), ..FR]); stopifnot(!anyNA(f))
  if (n == "GSE232911") { id <- factor(m$patient); k <- as.vector(table(id)); E <- rowsum(E, id) / k; f <- rowsum(f, id) / k; g <- as.integer(m$group[match(levels(id), m$patient)] == "AAA") } else g <- as.integer(m$group == "AAA")
  prep(E, f, g) })
print(sapply(D, function(d) c(AAA = sum(d$g), Control = sum(1 - d$g))))
# GSE57691 and GSE47472 (same platform) as one cohort, the eight shared controls counted once: raw signals normalized together
r <- fread(file.path(RAW, "GSE57691/GSE57691_non-normalized_data.txt.gz")); s <- grep("^Sample [0-9]+$", names(r)); S1 <- as.matrix(r[, ..s]); rownames(S1) <- r[[1]]
S2 <- readRDS(file.path(R, "GSE47472_realigned_signal.rds"))$S; S1 <- S1[rownames(S2), ]; m1 <- bk$GSE57691$meta; stopifnot(ncol(S1) == ncol(bk$GSE57691$E), all(colnames(bk$GSE57691$E) == m1$sample))
k1 <- which(m1$group %in% c("AAA", "Control")); m2 <- bk$GSE47472$meta; k2 <- which(m2$group == "AAA")
ex <- normalizeBetweenArrays(log2(pmax(cbind(S1[, k1], S2[, k2]), 1)), method = "quantile")
x <- readLines(file.path(RAW, "gpl_cache/GPL10558.soft.gz"), warn = FALSE); i0 <- grep("table_begin", x)[1]; i1 <- grep("table_end", x)[1]; fd <- fread(text = x[(i0 + 1):(i1 - 1)], sep = "\t", quote = "", fill = TRUE)
sy <- trimws(sub(" ///.*", "", fd$Symbol))[match(rownames(ex), fd$ID)]; ok <- which(sy %in% G); ex <- ex[ok, ]; sy <- sy[ok]; o <- order(sy, -rowMeans(ex)); o <- o[!duplicated(sy[o])]; EM <- ex[o, ]; rownames(EM) <- sy[o]
fM <- rbind(as.matrix(dc[cohort == "GSE57691"][match(m1$sample[k1], sample), ..FR]), as.matrix(dc[cohort == "GSE47472"][match(m2$sample[k2], sample), ..FR]))
D$GPL10558_merged <- prep(t(EM[G, ]), fM, c(as.integer(m1$group[k1] == "AAA"), rep(1L, length(k2)))); cat("merged GPL10558: AAA", sum(D$GPL10558_merged$g), "control", sum(1 - D$GPL10558_merged$g), "\n")

fit <- function(d, adj) { X <- cbind(1, d$g, if (length(adj)) d$f[, adj, drop = FALSE]); X <- X[, colSums(!is.finite(X)) == 0, drop = FALSE]; q <- solve(crossprod(X)); B <- q %*% crossprod(X, d$E); s2 <- colSums((d$E - X %*% B)^2) / (nrow(X) - ncol(X)); list(b = B[2, ], se = sqrt(s2 * q[2, 2])) }
pool <- function(cs, adj, genes = NULL) { L <- lapply(cs, function(n) fit(D[[n]], adj)); b <- sapply(L, `[[`, "b"); s <- sapply(L, `[[`, "se"); k <- length(cs)
  w <- 1 / s^2; m <- rowSums(w * b) / rowSums(w); Q <- rowSums(w * (b - m)^2); t2 <- pmax(0, (Q - (k - 1)) / (rowSums(w) - rowSums(w^2) / rowSums(w))); w <- 1 / (s^2 + t2); m <- rowSums(w * b) / rowSums(w); se <- 1 / sqrt(rowSums(w))
  hk <- sqrt(rowSums(w * (b - m)^2) / (k - 1) / rowSums(w)); o <- data.table(gene = G, b = m, se = se, lo = m - 1.96 * se, hi = m + 1.96 * se, p = 2 * pnorm(-abs(m / se)), p_hk = 2 * pt(-abs(m / hk), k - 1), I2 = ifelse(Q > 0, pmax(0, (Q - k + 1) / Q * 100), 0), n_same = rowSums(sign(b) == sign(m)), k = k)
  if (is.null(genes)) o else o[match(genes, gene)] }
A3 <- c("GSE232911", "GPL10558_merged", "GSE183464"); N3 <- setdiff(CO, "GSE47472")
M <- list(crude = list(CO, NULL), adjusted = list(CO, ADJ), adj_VSMC = list(CO, "VSMC"), adj_6states = list(CO, SIG6), no47472_crude = list(N3, NULL), no47472_adjusted = list(N3, ADJ), sharedctrl_crude = list(A3, NULL), sharedctrl_adjusted = list(A3, ADJ))
res <- rbindlist(lapply(names(M), function(n) pool(M[[n]][[1]], M[[n]][[2]], CAND)[, `:=`(model = n, fdr = p.adjust(p, "BH"), fdr_hk = p.adjust(p_hk, "BH"))]))
sigg <- readLines(file.path(R, "04_signature_genes_470.txt")); res[, `:=`(tier1 = gene %in% T1, in_signature = gene %in% sigg)]
w <- dcast(res, gene + tier1 + in_signature ~ model, value.var = c("b", "fdr"))
both <- function(c, a) w[[paste0("fdr_", c)]] < .05 & w[[paste0("fdr_", a)]] < .05 & sign(w[[paste0("b_", c)]]) == sign(w[[paste0("b_", a)]])
w[, `:=`(sustained = both("crude", "adjusted"), s_VSMC = both("crude", "adj_VSMC"), s_6states = both("crude", "adj_6states"), s_no47472 = both("no47472_crude", "no47472_adjusted"), s_sharedctrl = both("sharedctrl_crude", "sharedctrl_adjusted"))]
w[, `:=`(n_same_adj = res[model == "adjusted"][match(w$gene, gene)]$n_same, p_hk_adj = res[model == "adjusted"][match(w$gene, gene)]$p_hk, I2_adj = res[model == "adjusted"][match(w$gene, gene)]$I2)]
per <- rbindlist(lapply(CO, function(n) rbindlist(lapply(c("crude", "adjusted"), function(a) { f <- fit(D[[n]], if (a == "adjusted") ADJ); data.table(gene = CAND, cohort = n, model = a, b = f$b[CAND], se = f$se[CAND], p = 2 * pt(-abs(f$b[CAND] / f$se[CAND]), length(D[[n]]$g) - 2 - (a == "adjusted") * 3)) }))))
fwrite(res, file.path(R, "37_candidate_gene_meta.csv")); fwrite(w, file.path(R, "37_candidate_gene_summary.csv")); fwrite(per, file.path(R, "37_candidate_gene_per_cohort.csv"))
print(res[, .(sig = sum(fdr < .05), tier1 = sum(fdr < .05 & tier1), immune = sum(fdr < .05 & !tier1), up = sum(fdr < .05 & b > 0), hk = sum(fdr_hk < .05)), by = model])
c0 <- w[fdr_crude < .05]; cat("crude-significant:", nrow(c0), "; median |adj|/|crude|:", round(median(abs(c0$b_adjusted / c0$b_crude)), 2), "; sustained:", sum(w$sustained), " VSMC", sum(w$s_VSMC), " 6 states", sum(w$s_6states), " no47472", sum(w$s_no47472), " shared ctrl once", sum(w$s_sharedctrl), "\n")
print(w[sustained == TRUE][order(-abs(b_adjusted)), .(gene, tier1, sig470 = in_signature, crude = round(b_crude, 2), adj = round(b_adjusted, 2), fdr = signif(fdr_adjusted, 2), n_same_adj, I2 = round(I2_adj), p_hk = signif(p_hk_adj, 2), s_VSMC, s_6states, s_no47472, s_sharedctrl)])
cat("only after adjustment:", w[fdr_adjusted < .05 & !sustained]$gene, "\n")
# genome-wide background: same definition, nominal P (independent of the number of genes tested)
g0 <- pool(CO, NULL); g1 <- pool(CO, ADJ); h <- function(i) mean(g0$p[i] < .01 & g1$p[i] < .01 & sign(g0$b[i]) == sign(g1$b[i])); is <- g0$gene %in% CAND; h0 <- function(i) mean(g0$p[i] < .01)
set.seed(1); mu <- rowMeans(sapply(CO[1], function(n) rowMeans(bk[[n]]$E[G, ]))); dec <- cut(rank(mu), 10, labels = FALSE); need <- table(factor(dec[is], 1:10)); rn <- t(replicate(2000, { i <- unlist(lapply(1:10, function(d) sample(which(dec == d & !is), need[[d]]))); c(h0(i), h(i)) }))
bg <- data.table(measure = c("P<0.01 unadjusted", "P<0.01 unadjusted and adjusted, same direction"), candidate = c(h0(is), h(is)), background_median = apply(rn, 2, median), q05 = apply(rn, 2, quantile, .05), q95 = apply(rn, 2, quantile, .95), p_enrich = c((1 + sum(rn[, 1] >= h0(is))) / 2001, (1 + sum(rn[, 2] >= h(is))) / 2001)); fwrite(bg, file.path(R, "37_background_comparison.csv")); print(bg)
cat("median |adj/crude| genome-wide among crude P<0.01:", round(median(abs(g1$b / g0$b)[g0$p < .01]), 2), "\n")

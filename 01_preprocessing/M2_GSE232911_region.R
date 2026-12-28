# M2: GSE232911 tunica (media/adventitia) x thrombus (covered/free) analysis.
# Unit: patient (random intercept), 76 AAA + 13 donor controls. Expression: SST-RMA (author-processed, log2).
suppressPackageStartupMessages({library(data.table); library(lme4); library(lmerTest); library(limma); library(ggplot2)})
ROOT <- "__AAA_ROOT__/reanalysis_GZMK"; RAW <- file.path(ROOT, "data/raw/GSE232911")
OUT <- file.path(ROOT, "results/M2"); dir.create(OUT, showWarnings = FALSE)
# ---------- load ----------
f <- file.path(RAW, "GSE232911_series_matrix.txt.gz")
hdr <- readLines(gzfile(f))
getf <- function(key) { l <- hdr[grepl(paste0("^", key), hdr)]; lapply(l, function(x) gsub('"', "", strsplit(x, "\t")[[1]][-1])) }
title <- getf("!Sample_title")[[1]]; gsm <- getf("!Sample_geo_accession")[[1]]
ch <- getf("!Sample_characteristics_ch1")
meta <- data.table(gsm = gsm, title = title)
for (x in ch) { k <- sub(":.*", "", x[1]); meta[[make.names(k)]] <- sub("^[^:]*: ", "", x) }
meta[, patient := sapply(strsplit(title, "_"), `[`, 2)]
meta[, group := ifelse(grepl("Donor", disease.state), "Control", "AAA")]
setnames(meta, c("tunica", "thrombus"), c("tunica", "thrombus"))
print(meta[, .N, by = .(group, tunica, thrombus)]); print(meta[, uniqueN(patient), by = group])
fwrite(meta, file.path(OUT, "M2_sample_metadata.csv"))
start <- grep("series_matrix_table_begin", hdr); end <- grep("series_matrix_table_end", hdr)
ex <- fread(text = hdr[(start + 1):(end - 1)]); ids <- ex$ID_REF; ex <- as.matrix(ex[, -1]); rownames(ex) <- ids
stopifnot(all(colnames(ex) == meta$gsm))
map <- fread(file.path(RAW, "GPL17586_id2symbol.tsv"), header = FALSE, col.names = c("id", "sym", "cat", "chr"))
map <- map[cat == "main" & sym != "---" & id %in% rownames(ex)]
ex <- ex[map$id, ]; rownames(ex) <- map$id
# one probe per gene: highest mean
mm <- rowMeans(ex); o <- order(map$sym, -mm); keep <- o[!duplicated(map$sym[o])]
E <- ex[keep, ]; rownames(E) <- map$sym[keep]
cat("genes:", nrow(E), "\n"); rm(hdr)
saveRDS(list(E = E, meta = meta), file.path(ROOT, "data/processed/GSE232911_gene_matrix.rds"))
# ---------- scores (mean of per-gene z-scores across all samples) ----------
SETS <- list(
  GZMK = "GZMK", CD8_GZMK_sig = c("GZMK", "CD8A"), T_cells = c("CD3D", "CD3E", "CD2"), CD8 = c("CD8A", "CD8B"),
  NK_TEMRA = c("GNLY", "FGFBP2", "KLRD1"), Treg = c("FOXP3", "IL2RA", "CTLA4", "IKZF2"),
  Macrophage = c("CD68", "CD163", "CD14", "MS4A6A", "C1QA"), Mac_SPP1_LAM = c("SPP1", "TREM2", "GPNMB", "APOC1", "CD9"),
  Mac_inflammatory = c("IL1B", "CXCL8", "PTGS2", "EREG", "NLRP3", "OSM"),
  Complement_C1q = c("C1QA", "C1QB", "C1QC"), Complement_classical_stromal = c("C1R", "C1S", "C2", "C4A", "C4B", "C3"),
  Complement_receptors = c("C3AR1", "C5AR1", "C5AR2"), Complement_terminal = c("C5", "C6", "C7", "C8A", "C9"),
  ECM_degradation = c("MMP9", "MMP12", "MMP14", "MMP1", "MMP3", "CTSK", "CTSS", "PLAU", "ADAMTS4"),
  MMP9_12 = c("MMP9", "MMP12"), SMC_contractile = c("MYH11", "CNN1", "ACTA2", "SMTN", "LMOD1"),
  Elastin_collagen = c("ELN", "COL1A1", "COL3A1", "FBN1"), Fibroblast = c("PI16", "CXCL14", "APOD", "FBLN1", "MFAP5"),
  B_cells = c("MS4A1", "CD79A", "BANK1"), Plasma = c("MZB1", "JCHAIN", "IGHG1"), IFNG_response = c("CXCL9", "CXCL10", "STAT1", "IDO1", "GBP1"),
  Candidates8 = c("GZMK", "GZMA", "CCL5", "CCL4", "TENT5C", "CRYBG1", "TXK", "CEMIP2"))
SETS <- lapply(SETS, function(g) intersect(g, rownames(E)))
print(sapply(SETS, length))
Z <- t(scale(t(E)))
S <- sapply(SETS, function(g) colMeans(Z[g, , drop = FALSE]))
G8 <- c("GZMK", "GZMA", "CCL5", "CCL4", "TENT5C", "CRYBG1", "TXK", "CEMIP2", "C1QA", "C3", "C2", "C4A", "C5AR1", "C3AR1", "MMP9", "MMP12", "IL1B", "CD68")
D <- cbind(meta, S, t(E[intersect(G8, rownames(E)), ]))
setnames(D, make.names(names(D)))
fwrite(D, file.path(OUT, "M2_sample_scores.csv"))
D[, tunica := factor(tunica, levels = c("Media", "Adventitia"))]
D[, thrombus := factor(thrombus, levels = c("Thrombus-free", "Thrombus-covered"))]
vars <- c(names(SETS), intersect(make.names(G8), names(D)))
vars <- unique(vars)

# ---------- Q6a: AAA vs control, per tunica (AAA: thrombus-covered, 1 sample/patient) ----------
r1 <- rbindlist(lapply(c("Media", "Adventitia"), function(tu) rbindlist(lapply(vars, function(v) {
  d <- D[tunica == tu & (group == "Control" | thrombus == "Thrombus-covered")]
  d <- d[!duplicated(patient)]
  fit <- lm(as.formula(paste(v, "~ group")), d); s <- summary(fit)$coef
  w <- wilcox.test(d[[v]][d$group == "AAA"], d[[v]][d$group == "Control"])$p.value
  data.table(tunica = tu, var = v, n_AAA = sum(d$group == "AAA"), n_ctrl = sum(d$group == "Control"),
             diff_AAA_minus_ctrl = -s["groupControl", 1], p_lm = s["groupControl", 4], p_wilcox = w)
}))))
r1[, fdr_wilcox := p.adjust(p_wilcox, "BH"), by = tunica]
fwrite(r1, file.path(OUT, "M2_Q6a_AAA_vs_control_by_tunica.csv"))
cat("\n=== Q6a AAA (thrombus-covered) vs donor control\n"); print(r1[var %in% c("GZMK", "CD8_GZMK_sig", "T_cells", "Macrophage", "Complement_C1q", "Complement_classical_stromal", "Complement_receptors", "ECM_degradation", "MMP9_12", "SMC_contractile", "Candidates8", "GZMA", "CCL5", "CCL4", "TENT5C", "CRYBG1", "TXK", "CEMIP2")], digits = 3)

# ---------- Q6b: within AAA, tunica x thrombus (mixed model, patient random intercept) ----------
A <- D[group == "AAA"]
r2 <- rbindlist(lapply(vars, function(v) {
  fit <- lmer(as.formula(paste(v, "~ tunica * thrombus + (1|patient)")), A, REML = TRUE)
  co <- summary(fit)$coef
  # simple effects of thrombus within each tunica via releveling
  A2 <- copy(A); A2[, tunica := relevel(tunica, "Adventitia")]
  co2 <- summary(lmer(as.formula(paste(v, "~ tunica * thrombus + (1|patient)")), A2))$coef
  data.table(var = v, adv_vs_media_in_TF = co["tunicaAdventitia", 1], p_tunica = co["tunicaAdventitia", 5],
             TC_vs_TF_in_media = co["thrombusThrombus-covered", 1], p_TC_media = co["thrombusThrombus-covered", 5],
             TC_vs_TF_in_adventitia = co2["thrombusThrombus-covered", 1], p_TC_adventitia = co2["thrombusThrombus-covered", 5],
             interaction = co["tunicaAdventitia:thrombusThrombus-covered", 1], p_interaction = co["tunicaAdventitia:thrombusThrombus-covered", 5])
}))
for (p in grep("^p_", names(r2), value = TRUE)) r2[[sub("^p_", "fdr_", p)]] <- p.adjust(r2[[p]], "BH")
fwrite(r2, file.path(OUT, "M2_Q6b_tunica_thrombus_mixed.csv"))
cat("\n=== Q6b within AAA: tunica x thrombus (n patients =", uniqueN(A$patient), ")\n")
print(r2[var %in% c("GZMK", "CD8_GZMK_sig", "T_cells", "Macrophage", "Mac_inflammatory", "Complement_C1q", "Complement_classical_stromal", "Complement_receptors", "ECM_degradation", "MMP9_12", "SMC_contractile", "B_cells", "Candidates8")],
      digits = 2)

# ---------- Q5: GZMK association with complement / macrophage / ECM, beyond overall infiltration ----------
outs <- c("Complement_C1q", "Complement_classical_stromal", "Complement_receptors", "Complement_terminal", "Mac_inflammatory",
          "Mac_SPP1_LAM", "ECM_degradation", "MMP9_12", "SMC_contractile", "Elastin_collagen", "IFNG_response", "C3", "C2", "C4A", "C5AR1", "MMP9", "MMP12", "IL1B")
outs <- intersect(outs, names(D))
sc_ <- function(x) as.numeric(scale(x))
r3 <- rbindlist(lapply(outs, function(y) {
  B <- copy(A); for (v in c(y, "GZMK", "T_cells", "Macrophage", "B_cells")) B[[v]] <- sc_(B[[v]])
  m0 <- lmer(as.formula(paste(y, "~ GZMK + tunica*thrombus + (1|patient)")), B)
  m1 <- lmer(as.formula(paste(y, "~ GZMK + T_cells + Macrophage + B_cells + tunica*thrombus + (1|patient)")), B)
  c0 <- summary(m0)$coef["GZMK", ]; c1 <- summary(m1)$coef["GZMK", ]
  # per-compartment spearman (one sample per patient)
  sp <- sapply(c("Media", "Adventitia"), function(tu) { d <- A[tunica == tu & thrombus == "Thrombus-covered"]; cor(d$GZMK, d[[y]], method = "spearman") })
  data.table(outcome = y, beta_GZMK_unadj = c0[1], p_unadj = c0[5], beta_GZMK_adj_T_Mac_B = c1[1], p_adj = c1[5],
             rho_media_TC = sp[1], rho_adventitia_TC = sp[2])
}))
r3[, fdr_unadj := p.adjust(p_unadj, "BH")][, fdr_adj := p.adjust(p_adj, "BH")]
fwrite(r3, file.path(OUT, "M2_Q5_GZMK_associations_mixed.csv"))
cat("\n=== Q5 GZMK (standardized) association, AAA samples, mixed model; adj = + T cells + macrophage + B cell scores\n"); print(r3, digits = 2)
# same for comparison exposure: T_cells and macrophage as exposures (is GZMK special?)
r4 <- rbindlist(lapply(c("GZMK", "CD8", "NK_TEMRA", "Treg", "T_cells", "B_cells", "Plasma", "Macrophage"), function(x) rbindlist(lapply(c("Complement_classical_stromal", "Complement_C1q", "ECM_degradation", "MMP9_12", "Mac_inflammatory"), function(y) {
  B <- copy(A); B[[x]] <- sc_(B[[x]]); B[[y]] <- sc_(B[[y]])
  co <- summary(lmer(as.formula(paste(y, "~", x, "+ tunica*thrombus + (1|patient)")), B))$coef[x, ]
  data.table(exposure = x, outcome = y, beta = co[1], p = co[5])
}))))
fwrite(r4, file.path(OUT, "M2_Q5_exposure_comparison.csv"))
cat("\n=== exposure comparison (standardized beta)\n"); print(dcast(r4, exposure ~ outcome, value.var = "beta"), digits = 2)

# ---------- figure ----------
pl <- melt(D, id.vars = c("patient", "group", "tunica", "thrombus"), measure.vars = c("GZMK", "T_cells", "Macrophage", "Complement_classical_stromal", "ECM_degradation", "SMC_contractile"))
pl[, region := ifelse(group == "Control", "Donor", ifelse(thrombus == "Thrombus-covered", "AAA ILT-covered", "AAA ILT-free"))]
pl[, region := factor(region, levels = c("Donor", "AAA ILT-free", "AAA ILT-covered"))]
g <- ggplot(pl, aes(region, value, fill = region)) + geom_boxplot(outlier.size = .4) + facet_grid(variable ~ tunica, scales = "free_y") +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none") + labs(x = NULL, y = "score (z) / log2 expr")
ggsave(file.path(OUT, "M2_region_boxplots.pdf"), g, width = 5.5, height = 10)

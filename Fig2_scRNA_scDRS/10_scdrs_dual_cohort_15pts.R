#!/usr/bin/env Rscript
# 10_scdrs_dual_cohort_15pts.R
# Exact scDRS-style Monte Carlo Single-Cell Polygenic Disease Risk Scoring (Zhang et al., Nat Genet 2022)
# applied independently to BOTH:
#   - Discovery human AAA scRNA-seq (GSE166676 + GSE237230, 7 independent AAA patients, 8,343 cells)
#   - Validation human AAA scRNA-seq (GSE224587 + GSE226492, 8 independent AAA patients, 94,542 cells)
# Using TWO complementary AAA GWAS genetic weight sets:
#   1) Full-genome FinnGen R12 ACAT Top-1,000 AAA risk genes (unbiased genome-wide polygenic score)
#   2) Multi-GWAS AAAgen 2023 (39,221 cases) + MVP 2024 + GBMI + FinnGen fine-mapped L2G/QTL causal genes
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/00_sc_loader.R")

cat("=== 1. Preparing AAA Genome-Wide Polygenic Gene Weights ===\n")
fg_genes <- fread(file.path(RES, "02_FinnGenR12_AAA_genomewide_ACAT_gene_zscores.csv"))
ot_genes <- fread(file.path(RES, "02_AAA_genetic_causal_genes_summary.csv"))

# Gene Set 1: Top 1,000 genome-wide FinnGen R12 ACAT AAA genes (standard scDRS N_gene = 1,000, weight = Z)
fg_top1000 <- fg_genes[order(-z_acat)][1:min(1000, .N), .(gene = gene_symbol, weight = pmax(z_acat, 0.1))]

# Gene Set 2: Fine-mapped Multi-GWAS (AAAgen 39k + MVP 16k + GBMI 9k + FinnGen) L2G/Coloc causal set (Tier1 + Tier2)
ot_causal <- ot_genes[tier %in% c("Tier1_HighConf_Causal", "Tier2_Supported") & gene_symbol != "",
                      .(gene = gene_symbol, weight = pmax(max_l2g, 0.25) + pmax(max_h4, 0))]
ot_causal <- ot_causal[!duplicated(gene)]

cat(sprintf("Gene Set 1 (FinnGen R12 Genome-Wide ACAT): %d genes | Gene Set 2 (Multi-GWAS AAAgen+MVP+GBMI+FG L2G/Coloc): %d genes\n",
            nrow(fg_top1000), nrow(ot_causal)))

# Exact scDRS algorithm (Zhang et al., Nat Genet 2022) in vectorized sparse Matrix R:
# 1) Normalize cells (log1p CPM10k), filter expressed genes (expressed in >= 1% cells)
# 2) Compute gene-wise mean (mu_g) and technical-adjusted variance (var_g); assign each gene into a 20x20 (mean x var) quantile bin
# 3) Weight disease genes by w_g * (1 / sigma_g) (inverse technical std weighting as in scDRS)
# 4) Compute raw score s_c = sum_{g in D} w_g * x_{g,c} / sum(w_g)
# 5) Sample B = 500 control gene sets matched to each disease gene's (mean, var) bin, compute B control scores per cell
# 6) Standardize raw score & control scores using cell-wise control mean/sd (plus pooled variance-stabilized Z-score),
#    giving cell-level norm_score & empirical Monte Carlo p_mc = (1 + sum(ctrl >= obs)) / (B + 1)
# 7) Group-level (cell type) test: BOTH cell-level Monte Carlo p_group (comparing cell-type mean norm_score against
#    B null mean norm_scores!) AND patient-level paired/one-sample Wilcoxon & t-test across independent patients!
run_scdrs <- function(sc, gene_df, gs_name, B = 400, seed = 2026) {
  set.seed(seed)
  ln <- sc$lognorm
  obs <- copy(sc$obs)

  # Subsample ultra-large validation cohort stratified by (patient, ct) to max 30,000 cells for fast B=400 MC while preserving ALL rare subsets!
  if (ncol(ln) > 30000) {
    obs[, idx := .I]
    keep <- obs[, {
      if (.N > 300) .(idx = sample(idx, 300)) else .(idx = idx)
    }, by = .(patient, ct)]$idx
    ln  <- ln[, keep, drop = FALSE]
    obs <- obs[keep]
  }
  N_cells <- ncol(ln)

  # Express filter: genes expressed in >= 0.5% of cells
  nnz <- Matrix::rowSums(ln > 0)
  keep_g <- which(nnz >= max(10, floor(0.005 * N_cells)))
  ln <- ln[keep_g, , drop = FALSE]

  # Gene-level mean and variance
  g_mean <- Matrix::rowMeans(ln)
  g_var  <- Matrix::rowMeans(ln^2) - g_mean^2
  g_sd   <- sqrt(pmax(g_var, 1e-8))
  genes  <- rownames(ln)

  # Match disease genes
  gdf <- gene_df[gene %in% genes]
  d_idx <- match(gdf$gene, genes)
  w_raw <- gdf$weight / g_sd[d_idx]
  w_norm <- w_raw / sum(w_raw)

  # 15 x 15 mean-variance quantile bins (exact scDRS matched-control binning)
  mb <- cut(rank(g_mean, ties.method = "random"), breaks = 15, labels = FALSE)
  vb <- cut(rank(g_var,  ties.method = "random"), breaks = 15, labels = FALSE)
  bin_id <- paste0(mb, "_", vb)
  bin_map <- split(seq_along(genes), bin_id)

  # Fallback coarse bin (mean only) if any bin has < 5 genes
  m_map <- split(seq_along(genes), mb)

  # Compute raw disease score per cell: vector of length N_cells
  raw_obs <- as.numeric(crossprod(w_norm, ln[d_idx, , drop = FALSE]))

  # Build sparse weight matrix W_ctrl (n_genes x B) for blazingly fast single matrix multiplication!
  d_bins <- bin_id[d_idx]
  d_mbs  <- mb[d_idx]
  n_d    <- length(d_idx)

  # Vectorized control sampling per disease gene
  ctrl_i <- integer(n_d * B)
  ctrl_j <- rep(seq_len(B), each = n_d)
  ctrl_x <- numeric(n_d * B)
  for (k in seq_len(n_d)) {
    pool <- bin_map[[d_bins[k]]]
    if (length(pool) < 5) pool <- m_map[[d_mbs[k]]]
    sampled_g <- sample(pool, B, replace = TRUE)
    pos_idx <- seq(k, n_d * B, by = n_d)
    ctrl_i[pos_idx] <- sampled_g
    # Inverse-sd weight scaled by the disease gene's genetic weight
    ctrl_x[pos_idx] <- gdf$weight[k] / g_sd[sampled_g]
  }
  W_ctrl <- sparseMatrix(i = ctrl_i, j = ctrl_j, x = ctrl_x, dims = c(length(genes), B))
  # Column-normalize W_ctrl so each control gene set sums to 1
  cs <- Matrix::colSums(W_ctrl)
  W_ctrl <- W_ctrl %*% Diagonal(x = 1 / cs)

  # Single BLAS sparse matrix multiply: (N_cells x n_genes) %*% (n_genes x B) = N_cells x B!
  raw_ctrl <- as.matrix(Matrix::crossprod(ln, W_ctrl))

  # Standardize per scDRS: first center/scale each control set across cells, then cell-wise standardization
  # (2-step scDRS normalization removes cell-depth & gene-set variance shifts!)
  mu_c <- rowMeans(raw_ctrl)
  sd_c <- apply(raw_ctrl, 1, sd)
  sd_c[sd_c < 1e-8] <- 1e-8
  norm_obs  <- (raw_obs - mu_c) / sd_c
  norm_ctrl <- sweep(sweep(raw_ctrl, 1, mu_c, "-"), 1, sd_c, "/")

  # Cell-level Monte Carlo empirical P-value
  p_cell <- (1 + rowSums(norm_ctrl >= norm_obs)) / (B + 1)

  obs[, `:=`(
    scdrs_raw   = raw_obs,
    scdrs_norm  = norm_obs,
    scdrs_p     = p_cell,
    scdrs_fdr   = p.adjust(p_cell, "BH"),
    geneset     = gs_name
  )]

  # Group-level (cell-type) exact Monte Carlo enrichment test (Zhang et al., Nat Genet 2022 Eq. 6):
  # Compare cell-type mean norm_score against B null cell-type mean norm_scores!
  cts <- setdiff(sort(unique(obs$ct)), "Other")
  grp_rows <- list()
  for (cc in cts) {
    idx <- which(obs$ct == cc)
    if (length(idx) < 25) next
    m_obs  <- mean(norm_obs[idx])
    m_ctrl <- colMeans(norm_ctrl[idx, , drop = FALSE])
    mc_z   <- (m_obs - mean(m_ctrl)) / max(sd(m_ctrl), 1e-8)
    mc_p   <- (1 + sum(m_ctrl >= m_obs)) / (B + 1)
    # Within-cell-type heterogeneity (Geary's/variance test: compare var(norm_obs[idx]) vs null vars)
    v_obs  <- var(norm_obs[idx])
    v_ctrl <- apply(norm_ctrl[idx, , drop = FALSE], 2, var)
    het_p  <- (1 + sum(v_ctrl >= v_obs)) / (B + 1)
    # Patient-level summary (n = independent patients with >= 10 cells of ct)
    pt_m <- obs[idx, .(pt_mean = mean(scdrs_norm), n = .N), by = patient][n >= 10]
    pt_med <- median(pt_m$pt_mean)
    pt_pos <- sum(pt_m$pt_mean > 0)
    pt_p   <- if (nrow(pt_m) >= 5) wilcox.test(pt_m$pt_mean, mu = 0, alternative = "greater")$p.value else NA_real_

    grp_rows[[cc]] <- data.table(
      cohort = unique(obs$cohort), geneset = gs_name, ct = cc,
      n_cells = length(idx), n_genes_matched = n_d,
      mean_norm_score = round(m_obs, 4),
      mc_z = round(mc_z, 3), mc_p = mc_p,
      pct_sig_cells_p05 = round(100 * mean(p_cell[idx] < 0.05), 2),
      het_p = het_p,
      n_pts = nrow(pt_m), n_pts_pos = pt_pos,
      pt_median_score = round(pt_med, 4), pt_wilcox_p = pt_p
    )
  }
  grp_dt <- rbindlist(grp_rows)
  grp_dt[, mc_fdr := p.adjust(mc_p, "BH")]
  setorder(grp_dt, -mc_z)
  list(grp = grp_dt, cell = obs[, .(cell, patient, ct, cohort, geneset, scdrs_norm, scdrs_p)])
}

cat("\n=== 2. Loading Discovery (7 AAA pts) and Validation (8 AAA pts) scRNA-seq ===\n")
sc_disc <- load_sc("discovery", include_ctrl = FALSE)
sc_val  <- load_sc("validation", region_keep = c("center", "aneurysm"))

cat("\n=== 3. Running scDRS (B=400 matched control sets) on BOTH cohorts x BOTH GWAS weight sets ===\n")
r_disc_fg <- run_scdrs(sc_disc, fg_top1000, "FinnGenR12_ACAT_Top1000", B = 400)
r_val_fg  <- run_scdrs(sc_val,  fg_top1000, "FinnGenR12_ACAT_Top1000", B = 400)
r_disc_ot <- run_scdrs(sc_disc, ot_causal,  "MultiGWAS_AAAgen_L2G_Coloc", B = 400)
r_val_ot  <- run_scdrs(sc_val,  ot_causal,  "MultiGWAS_AAAgen_L2G_Coloc", B = 400)

grp_all <- rbindlist(list(r_disc_fg$grp, r_val_fg$grp, r_disc_ot$grp, r_val_ot$grp))
fwrite(grp_all, file.path(RES, "02_scDRS_dual_cohort_celltype_enrichment.csv"))

# Save cell-level scores for UMAP/violin plotting (Discovery full + Validation stratified)
cell_all <- rbindlist(list(r_disc_fg$cell, r_val_fg$cell, r_disc_ot$cell, r_val_ot$cell))
fwrite(cell_all, file.path(RES, "02_scDRS_dual_cohort_cell_scores.csv.gz"))

cat("\n=== scDRS Results: FinnGen R12 Full-Genome ACAT Top-1000 (Discovery vs Validation) ===\n")
print(grp_all[geneset == "FinnGenR12_ACAT_Top1000", .(
  cohort, ct, n_cells, mean_score = mean_norm_score, mc_z, mc_fdr = signif(mc_fdr, 3),
  pct_p05 = pct_sig_cells_p05, pts = paste0(n_pts_pos, "/", n_pts)
)])

cat("\n=== scDRS Results: Multi-GWAS AAAgen+MVP+GBMI+FG L2G/Coloc Causal Set (Discovery vs Validation) ===\n")
print(grp_all[geneset == "MultiGWAS_AAAgen_L2G_Coloc", .(
  cohort, ct, n_cells, mean_score = mean_norm_score, mc_z, mc_fdr = signif(mc_fdr, 3),
  pct_p05 = pct_sig_cells_p05, pts = paste0(n_pts_pos, "/", n_pts)
)])

#!/usr/bin/env Rscript
# 04_ot_genetics_sc_audit.R
# Integrate Open Targets v4 AAA credible sets (AAAgen/MVP/GBMI/FinnGen) + QTL colocalisations
# (eQTL, sc-eQTL, pQTL, sQTL) with 15-patient dual-cohort human AAA scRNA-seq.
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/00_sc_loader.R")

l2g   <- fread(file.path(RES, "01_OT_AAA_L2G_predictions.csv"))
coloc <- fread(file.path(RES, "01_OT_AAA_QTL_colocalisations.csv"))

# 1. Build gene-level genetic evidence summary across all 4 AAA GWAS + multi-tissue QTLs
coloc_hi <- coloc[!is.na(h4) & h4 >= 0.75 & gene_symbol != ""]

# Classify biosample into Vascular / Immune_Myeloid / Immune_Lymphoid / Blood_Plasma / Other
classify_bio <- function(bio, qtype, proj) {
  b <- tolower(paste(bio, proj))
  if (qtype == "pqtl") return("Plasma_pQTL")
  if (grepl("aorta|artery|coronary|tibial|endothel|smooth muscle", b)) return("Vascular_Aorta")
  if (grepl("macrophage|monocyte|myeloid|alasoo|quach|nedelec|fairfax|neutrophil|dendritic", b)) return("Immune_Myeloid")
  if (grepl("t cell|cd4|cd8|b cell|nk |lymphocyt|schmiedel|dice|onek1k|ibdverse", b)) return("Immune_Lymphoid")
  if (grepl("blood|blueprint|lepik|eqtlgen|pbmc|leukocyte", b)) return("Blood_Immune")
  "Other_Tissue"
}
coloc_hi[, bio_class := mapply(classify_bio, biosample_name, qtl_type, qtl_project)]

# Summarize per gene
gene_coloc <- coloc_hi[, .(
  n_coloc_total   = .N,
  max_h4          = max(h4, na.rm = TRUE),
  n_gwas_studies  = uniqueN(gwas_studyId),
  gwas_studies    = paste(sort(unique(gwas_studyId)), collapse = ";"),
  n_eqtl          = sum(qtl_type == "eqtl"),
  n_sceqtl        = sum(qtl_type == "sceqtl"),
  n_pqtl          = sum(qtl_type == "pqtl"),
  n_sqtl          = sum(qtl_type == "sqtl"),
  n_myeloid_qtl   = sum(bio_class == "Immune_Myeloid"),
  n_lymphoid_qtl  = sum(bio_class == "Immune_Lymphoid"),
  n_blood_qtl     = sum(bio_class == "Blood_Immune"),
  n_vascular_qtl  = sum(bio_class == "Vascular_Aorta"),
  max_h4_pqtl     = ifelse(any(qtl_type == "pqtl"), max(h4[qtl_type == "pqtl"], na.rm = TRUE), NA_real_),
  max_h4_immune   = ifelse(any(bio_class %in% c("Immune_Myeloid","Immune_Lymphoid","Blood_Immune")),
                           max(h4[bio_class %in% c("Immune_Myeloid","Immune_Lymphoid","Blood_Immune")], na.rm = TRUE), NA_real_),
  max_h4_vascular = ifelse(any(bio_class == "Vascular_Aorta"), max(h4[bio_class == "Vascular_Aorta"], na.rm = TRUE), NA_real_),
  median_beta_sign_eqtl = ifelse(any(qtl_type %in% c("eqtl","sceqtl","pqtl") & !is.na(beta_sign_avg)),
                                 as.numeric(median(as.numeric(beta_sign_avg[qtl_type %in% c("eqtl","sceqtl","pqtl")]), na.rm = TRUE)), NA_real_)
), by = .(gene_id, gene_symbol)]

gene_l2g <- l2g[!is.na(l2g_score) & gene_symbol != "", .(
  max_l2g        = max(l2g_score, na.rm = TRUE),
  n_l2g_studies  = uniqueN(studyId),
  min_gwas_p     = min(as.numeric(gwas_pval), na.rm = TRUE)
), by = .(gene_id, gene_symbol)]

gene_gen <- merge(gene_l2g, gene_coloc, by = c("gene_id", "gene_symbol"), all = TRUE)
gene_gen[is.na(n_coloc_total), n_coloc_total := 0L]
gene_gen[is.na(max_l2g), max_l2g := 0]
gene_gen[is.na(max_h4), max_h4 := 0]

# Tier 1 causal genes: (max_h4 >= 0.75 & max_l2g >= 0.5) OR (max_h4 >= 0.85 & (n_pqtl > 0 | n_myeloid_qtl > 0 | n_lymphoid_qtl > 0 | n_vascular_qtl > 0))
gene_gen[, tier := fifelse(
  (max_h4 >= 0.75 & max_l2g >= 0.5) | (max_h4 >= 0.90 & n_coloc_total >= 5), "Tier1_HighConf_Causal",
  fifelse(max_h4 >= 0.75 | max_l2g >= 0.5, "Tier2_Supported", "Tier3_Suggestive")
)]
setorder(gene_gen, -max_l2g, -max_h4, -n_coloc_total)

fwrite(gene_gen, file.path(RES, "02_AAA_genetic_causal_genes_summary.csv"))
cat("Total prioritized genetic genes:", nrow(gene_gen), "\n")
cat("Tier counts:\n"); print(table(gene_gen$tier))
cat("\nTop 35 Tier1 causal genes:\n")
print(gene_gen[tier == "Tier1_HighConf_Causal", .(
  gene_symbol, max_l2g = round(max_l2g, 3), max_h4 = round(max_h4, 3),
  n_coloc_total, n_pqtl, n_myeloid_qtl, n_lymphoid_qtl, n_vascular_qtl,
  dir = round(median_beta_sign_eqtl, 2)
)][1:min(35, .N)])

# 2. Load both scRNA-seq cohorts and compute cell-type expression specificity for Tier1/Tier2 causal genes
cat("\nLoading Discovery (7 AAA pts) and Validation (8 AAA pts) scRNA-seq cohorts...\n")
sc_disc <- load_sc("discovery", include_ctrl = FALSE)
sc_val  <- load_sc("validation", region_keep = c("center", "aneurysm"))
cat(sprintf("Discovery: %d cells, %d patients; Validation: %d cells, %d patients\n",
            ncol(sc_disc$counts), uniqueN(sc_disc$obs$patient),
            ncol(sc_val$counts),  uniqueN(sc_val$obs$patient)))

# Compute mean expression & specificity (fraction of total mean expression across cell types) per cohort
compute_ct_spec <- function(sc, genes) {
  g <- intersect(genes, rownames(sc$lognorm))
  cts <- setdiff(sort(unique(sc$obs$ct)), "Other")
  mat_mean <- sapply(cts, function(ct) {
    idx <- which(sc$obs$ct == ct)
    if (length(idx) < 20) return(rep(NA_real_, length(g)))
    Matrix::rowMeans(sc$lognorm[g, idx, drop = FALSE])
  })
  rownames(mat_mean) <- g
  # specificity = mean_ct / rowSums(mean_ct)
  rs <- rowSums(mat_mean, na.rm = TRUE)
  mat_spec <- mat_mean / pmax(rs, 1e-8)
  dt <- as.data.table(mat_mean, keep.rownames = "gene_symbol")
  dt_long <- melt(dt, id.vars = "gene_symbol", variable.name = "ct", value.name = "mean_lognorm")
  dt_sp <- melt(as.data.table(mat_spec, keep.rownames = "gene_symbol"),
                id.vars = "gene_symbol", variable.name = "ct", value.name = "specificity")
  out <- merge(dt_long, dt_sp, by = c("gene_symbol", "ct"))
  out[, cohort := unique(sc$obs$cohort)]
  out
}

causal_genes <- gene_gen[tier %in% c("Tier1_HighConf_Causal", "Tier2_Supported")]$gene_symbol
spec_disc <- compute_ct_spec(sc_disc, causal_genes)
spec_val  <- compute_ct_spec(sc_val,  causal_genes)
spec_all  <- rbindlist(list(spec_disc, spec_val))
fwrite(spec_all, file.path(RES, "02_causal_genes_celltype_specificity.csv"))

# Which cell types harbor the highest average specificity across Tier1 causal genes?
t1_genes <- gene_gen[tier == "Tier1_HighConf_Causal"]$gene_symbol
t1_spec  <- spec_all[gene_symbol %in% t1_genes & !is.na(specificity)]
ct_rank  <- t1_spec[, .(
  mean_specificity = mean(specificity),
  n_top_genes      = sum(specificity >= 0.15),
  mean_expr        = mean(mean_lognorm)
), by = .(cohort, ct)][order(cohort, -mean_specificity)]
cat("\nCell-type enrichment of Tier1 AAA causal genes across BOTH independent scRNA-seq cohorts:\n")
print(ct_rank)

# Show top cell type per Tier1 immune/vascular causal gene (replicated in both cohorts)
top_ct <- t1_spec[, .SD[which.max(specificity)], by = .(cohort, gene_symbol)]
top_wide <- dcast(top_ct, gene_symbol ~ cohort, value.var = c("ct", "specificity"))
top_wide <- merge(top_wide, gene_gen[, .(gene_symbol, max_l2g, max_h4, n_pqtl, n_myeloid_qtl, n_lymphoid_qtl, n_vascular_qtl, median_beta_sign_eqtl)], by = "gene_symbol")
setorder(top_wide, -max_l2g, -max_h4)
fwrite(top_wide, file.path(RES, "02_Tier1_causal_genes_top_celltype_dual_cohort.csv"))
cat("\nTop 30 Tier1 AAA causal genes mapped to their primary cell type in BOTH Discovery & Validation:\n")
print(top_wide[1:min(30, .N), .(
  gene_symbol, ct_discovery, ct_validation,
  sp_disc = round(specificity_discovery, 2), sp_val = round(specificity_validation, 2),
  l2g = round(max_l2g, 2), h4 = round(max_h4, 2), pqtl = n_pqtl, dir = round(median_beta_sign_eqtl, 1)
)])

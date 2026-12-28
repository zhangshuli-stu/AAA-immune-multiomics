"""M6-02: annotate validation scRNA (major types from marker scores of leiden res 1.0; then T/NK and myeloid sub-clustering
with the same recluster() settings as discovery M1_02). Prints sub-cluster markers for fine labelling (M6_03)."""
import numpy as np, pandas as pd, scanpy as sc, harmonypy
ROOT = "__AAA_ROOT__/reanalysis_GZMK"
a = sc.read_h5ad(f"{ROOT}/data/processed/validation_sc_integrated.h5ad")
major = {**{c: "B cell" for c in ["0", "1", "2", "3", "9"]}, **{c: "T cell" for c in ["4", "5", "6", "7", "8", "10", "11", "23"]},
         **{c: "NK/cytotoxic" for c in ["12", "16"]}, "13": "Plasma cell", "22": "pDC", "14": "Mast cell",
         "15": "Fibroblast/SMC", "25": "Fibroblast/SMC", "21": "Endothelial", "17": "Myeloid", "18": "Myeloid", "19": "Myeloid",
         "24": "Neutrophil", "20": "Doublet (B/T)"}
a.obs["major"] = a.obs.leiden.map(major).astype(str)
assert not a.obs.major.eq("nan").any()

def recluster(s, res):
    s = s.copy(); s.X = s.layers["counts"].copy()
    sc.pp.normalize_total(s, target_sum=1e4); sc.pp.log1p(s)
    sc.pp.highly_variable_genes(s, n_top_genes=2000, batch_key="sample")
    bad = s.var_names.str.match(r"^(MT-|RP[SL]|HB[AB]|TR[ABGD]V|IG[HKL]V)")
    s.var.loc[bad, "highly_variable"] = False
    sc.pp.pca(s, n_comps=30, mask_var="highly_variable")
    ho = harmonypy.run_harmony(s.obsm["X_pca"], s.obs, "sample", max_iter_harmony=20)
    Z = np.asarray(ho.Z_corr); s.obsm["X_harmony"] = Z.T if Z.shape[0] != s.n_obs else Z
    sc.pp.neighbors(s, n_neighbors=15, use_rep="X_harmony", transformer="sklearn")
    sc.tl.umap(s); sc.tl.leiden(s, resolution=res, flavor="igraph", n_iterations=2, directed=False, key_added="sub")
    return s

pd.set_option("display.width", 300); pd.set_option("display.max_columns", 40)
for name, types, res, mk in [
    ("TNK", ["T cell", "NK/cytotoxic"], 0.8,
     ["CD4", "CD8A", "CD8B", "FOXP3", "IL2RA", "ENTPD1", "CTLA4", "TOX", "CXCL13", "PDCD1", "SELL", "CCR7", "TCF7", "IL7R", "GZMK", "GZMA", "CCL5",
      "GZMB", "PRF1", "GNLY", "FCGR3A", "KLRD1", "NCAM1", "CX3CR1", "KLRB1", "ZBTB16", "TRDC", "CD69", "FOS", "MKI67", "HSPA1A", "MT2A", "XCL1", "KIT"]),
    ("myeloid", ["Myeloid"], 0.6,
     ["CD14", "FCN1", "S100A8", "VCAN", "FCGR3A", "CD68", "C1QA", "C1QC", "APOE", "SPP1", "TREM2", "CD9", "GPNMB", "LYVE1", "CD163", "MRC1", "FOLR2",
      "IL1B", "CXCL8", "TNF", "CCL3", "ISG15", "IFIT3", "CXCL10", "CD1C", "CLEC10A", "CLEC9A", "LAMP3", "MKI67", "HSPA1A", "HLA-DRA"])]:
    s = recluster(a[a.obs.major.isin(types)], res)
    df = sc.get.obs_df(s, keys=[g for g in mk if g in s.var_names] + ["sub"])
    m = df.groupby("sub", observed=True).mean().round(1)
    m["n"] = s.obs.groupby("sub", observed=True).size(); m["npat"] = s.obs.groupby("sub", observed=True).patient.nunique()
    m["genes"] = s.obs.groupby("sub", observed=True).n_genes_by_counts.median()
    print(f"==== {name}"); print(m.to_string())
    sc.tl.rank_genes_groups(s, "sub", method="t-test")
    r = pd.DataFrame(s.uns["rank_genes_groups"]["names"]).head(10)
    for c in r.columns: print(c, " ".join(r[c]))
    s.write_h5ad(f"{ROOT}/data/processed/validation_{name}.h5ad", compression="gzip")
a.obs[["sample", "patient", "region", "dataset", "major"]].to_csv(f"{ROOT}/data/processed/validation_major.csv")

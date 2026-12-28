"""M1-01: build the discovery scRNA object (GSE166676 + GSE237230) with patient-level de-duplication.
- Libraries that are re-sequencing of the same 10x library (shared barcodes) are merged per patient:
  counts of identical barcodes are summed, union of barcodes kept.
- QC as in manuscript (>=200 genes, <20% mito) + upper bound on genes (6000) and UMI.
- Harmony on patient, Leiden clustering. Output: data/processed/discovery_raw_qc.h5ad
"""
import os, glob, gzip, sys
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
import scanpy as sc, anndata as ad

ROOT = "__AAA_ROOT__/reanalysis_GZMK"
RAW = f"{ROOT}/data/raw"
OUT = f"{ROOT}/data/processed"; os.makedirs(OUT, exist_ok=True)
sc.settings.n_jobs = 6

def read10x(prefix, genes_file):
    m = scipy.io.mmread(prefix + "matrix.mtx.gz").tocsr().T.tocsr()  # cells x genes
    bc = pd.read_csv(prefix + "barcodes.tsv.gz", header=None, sep="\t")[0].values
    g = pd.read_csv(genes_file, header=None, sep="\t")
    ens = g[0].str.replace(r"\.\d+$", "", regex=True).values   # merge on Ensembl ID (annotation versions differ)
    a = ad.AnnData(m.astype(np.float32), obs=pd.DataFrame(index=bc), var=pd.DataFrame({"symbol": g[1].values}, index=ens))
    if "features" in genes_file:
        NEWSYM.update(dict(zip(ens, g[1].values)))
    return a

NEWSYM = {}  # Ensembl -> current GENCODE symbol (from GSE237230 features)

def to_symbols(a):
    """Ensembl -> new symbol if known in newer annotation, else original symbol; sum duplicated symbols"""
    sym = pd.Index([NEWSYM.get(e, s) for e, s in zip(a.var_names, a.var["symbol"])])
    codes, uniq = pd.factorize(sym)
    agg = sp.csr_matrix((np.ones(len(codes), dtype=np.float32), (np.arange(len(codes)), codes)), shape=(len(codes), len(uniq)))
    return ad.AnnData(sp.csr_matrix(a.X @ agg), obs=a.obs, var=pd.DataFrame(index=uniq))

def merge_same_library(libs):
    """sum counts of identical barcodes across re-sequenced libraries; union of barcodes"""
    genes = libs[0].var_names
    for l in libs[1:]:
        assert (l.var_names == genes).all()
    allbc = pd.Index(sorted(set().union(*[set(l.obs_names) for l in libs])))
    X = None
    for l in libs:
        idx = allbc.get_indexer(l.obs_names)
        P = sp.csr_matrix((np.ones(len(idx)), (idx, np.arange(len(idx)))), shape=(len(allbc), l.n_obs))
        Y = P @ l.X
        X = Y if X is None else X + Y
    return ad.AnnData(sp.csr_matrix(X), obs=pd.DataFrame(index=allbc), var=libs[0].var.copy())

samples = []
# ---- GSE166676 (Davis et al., JEM 2021) ----
d = f"{RAW}/GSE166676"
meta166 = {
    "AAA20190226Tissue": ("P166_AAA_1", "AAA"),
    "AAA20190524Tissue": ("P166_AAA_2", "AAA"),
    "AAA20190524TissueNina": ("P166_AAA_2", "AAA"),   # same library (2304/2332 shared barcodes)
    "AAA20190617Tissue": ("P166_AAA_3", "AAA"),
    "AAA20190703Tissue": ("P166_CTRL_1", "Control"),
    "AAA20191127": ("P166_CTRL_2", "Control"),
}
bypat = {}
for f in sorted(glob.glob(f"{d}/GSM*_*.barcodes.tsv.gz")):
    pre = f.replace("barcodes.tsv.gz", "")
    name = os.path.basename(pre).split("_", 1)[1].rstrip(".")
    pat, grp = meta166[name]
    a = read10x(pre, pre + "genes.tsv.gz")
    bypat.setdefault(pat, []).append((name, a))
for pat, L in bypat.items():
    a = merge_same_library([x[1] for x in L])
    a.obs["patient"] = pat; a.obs["group"] = "AAA" if "AAA" in pat else "Control"
    a.obs["dataset"] = "GSE166676"; a.obs["libraries"] = "+".join(x[0] for x in L)
    samples.append(a)

# ---- GSE237230 (Fasolo et al., MTNA 2023) ----
d = f"{RAW}/GSE237230"
meta237 = {"22L002257": "P237_AAA_4", "22L002258": "P237_AAA_4", "MUC14320": "P237_AAA_1", "MUC14322": "P237_AAA_1",
           "MUC22896": "P237_AAA_2", "MUC22897": "P237_AAA_2", "MUC22898": "P237_AAA_3", "MUC22899": "P237_AAA_3"}
bypat = {}
for f in sorted(glob.glob(f"{d}/GSM*_barcodes.tsv.gz")):
    pre = f.replace("barcodes.tsv.gz", "")
    name = os.path.basename(pre).split("_")[1]
    a = read10x(pre, pre + "features.tsv.gz")
    bypat.setdefault(meta237[name], []).append((name, a))
for pat, L in bypat.items():
    a = merge_same_library([x[1] for x in L])
    a.obs["patient"] = pat; a.obs["group"] = "AAA"; a.obs["dataset"] = "GSE237230"
    a.obs["libraries"] = "+".join(x[0] for x in L)
    samples.append(a)

for a in samples:
    a.obs_names = a.obs["patient"].iloc[0] + "_" + a.obs_names
samples = [to_symbols(a) for a in samples]
common = sorted(set.intersection(*[set(a.var_names) for a in samples]))
adata = ad.concat([a[:, common] for a in samples], join="inner")
print("common genes:", adata.n_vars, [g for g in ["GZMK","GZMA","CCL5","CCL4","TENT5C","CRYBG1","TXK","CEMIP2"] if g in adata.var_names])
adata.X = sp.csr_matrix(adata.X)
adata.var["mt"] = adata.var_names.str.startswith("MT-")
adata.var["ribo"] = adata.var_names.str.match(r"^RP[SL]\d")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo"], inplace=True, percent_top=None, log1p=False)
print(adata.obs.groupby("patient", observed=True).agg(n=("n_genes_by_counts", "size"), med_genes=("n_genes_by_counts", "median"),
      med_mt=("pct_counts_mt", "median")))
pre = adata.obs.groupby("patient", observed=True).size().rename("cells_before_qc")
keep = (adata.obs.n_genes_by_counts >= 200) & (adata.obs.pct_counts_mt < 20) & (adata.obs.n_genes_by_counts <= 6000)
adata = adata[keep].copy()
sc.pp.filter_genes(adata, min_cells=3)
post = adata.obs.groupby("patient", observed=True).size().rename("cells_after_qc")
qc = pd.concat([pre, post], axis=1); qc.to_csv(f"{ROOT}/results/M1/M1_qc_cells_per_patient.csv")
print(qc, "\ntotal", adata.n_obs)

adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="patient", flavor="seurat")
ad_hvg = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(ad_hvg, max_value=10)
sc.tl.pca(ad_hvg, n_comps=40)
adata.obsm["X_pca"] = ad_hvg.obsm["X_pca"]; del ad_hvg
import harmonypy
ho = harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs, ["patient"], max_iter_harmony=20, random_state=0)
Z = np.asarray(ho.Z_corr); Z = Z if Z.shape[0] == adata.n_obs else Z.T
adata.obsm["X_pca_harmony"] = Z
sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=20, transformer="sklearn")
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=1.0, key_added="leiden", flavor="igraph", n_iterations=2)
adata.write_h5ad(f"{OUT}/discovery_qc_integrated.h5ad", compression="gzip")
print("saved", adata.shape)

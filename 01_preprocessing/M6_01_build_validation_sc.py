"""M6-01: Independent human AAA scRNA validation set.
GSE224587 (5 AAA patients; aneurysm centre for all, proximal non-dilated neck for pts 1-3; 10x, cellranger 6.1.2)
GSE226492 (3 AAA patients; 10x).  Controls of GSE226492 are ascending aorta -> not used (tissue mismatch).
Unit of analysis: patient (GSE224587 centre vs proximal = paired within patient).
Same QC / integration choices as the discovery cohort (M1_01) - fixed a priori, not tuned."""
import glob, os, re, numpy as np, pandas as pd, scanpy as sc, scipy.io, scipy.sparse as sp, harmonypy, anndata as ad
ROOT = "__AAA_ROOT__/reanalysis_GZMK"
RAW = f"{ROOT}/data/raw"

def read10x(prefix):
    m = scipy.io.mmread(prefix + "matrix.mtx.gz").T.tocsr().astype(np.float32)
    f = pd.read_csv(prefix + "features.tsv.gz", sep="\t", header=None)
    b = pd.read_csv(prefix + "barcodes.tsv.gz", sep="\t", header=None)[0].values
    a = ad.AnnData(m, obs=pd.DataFrame(index=b), var=pd.DataFrame({"symbol": f[1].values}, index=f[0].values))
    return a[:, ~a.var_names.duplicated()].copy()

adatas = []
for pre in sorted(glob.glob(f"{RAW}/GSE224587/*_matrix.mtx.gz")) + sorted(glob.glob(f"{RAW}/GSE226492/*_matrix.mtx.gz")):
    pre = pre.replace("matrix.mtx.gz", "")
    name = os.path.basename(pre).rstrip("_")
    a = read10x(pre)
    if "GSE224587" in pre:
        mm = re.search(r"scAAA(\d)_(center|prox)", name); pid, region = f"P224_AAA_{mm.group(1)}", mm.group(2)
    else:
        pid, region = "P226_AAA_" + re.search(r"AA(\d)", name).group(1), "aneurysm"
    a.obs_names = [f"{name}_{x}" for x in a.obs_names]
    a.obs["sample"], a.obs["patient"], a.obs["region"] = name, pid, region
    a.obs["dataset"] = "GSE224587" if "GSE224587" in pre else "GSE226492"
    adatas.append(a)

# genes: hybrid mapping as in M1_01 (GSE226492 uses an older reference: CCL5/CCL4 IDs differ)
# Ensembl ID -> GRCh38-2020 symbol (GSE224587); IDs absent there keep their own symbol; duplicates summed
NEWSYM = dict(zip(adatas[0].var_names, adatas[0].var["symbol"]))
def to_symbols(a):
    s = pd.Series([NEWSYM.get(e, o) for e, o in zip(a.var_names, a.var["symbol"])])
    codes, uniq = pd.factorize(s)
    M = sp.csr_matrix((np.ones(len(codes), np.float32), (np.arange(len(codes)), codes)), shape=(len(codes), len(uniq)))
    return ad.AnnData((a.X @ M).tocsr(), obs=a.obs, var=pd.DataFrame(index=uniq.astype(str)))
adatas = [to_symbols(a) for a in adatas]
X = ad.concat(adatas, join="inner")
for g in ["GZMK", "GZMA", "CCL5", "CCL4", "TENT5C", "CRYBG1", "TXK", "CEMIP2"]:
    assert g in X.var_names, g
X.layers["counts"] = X.X.copy()
X.var["mt"] = X.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(X, qc_vars=["mt"], inplace=True, percent_top=None)
n0 = X.n_obs
X = X[(X.obs.n_genes_by_counts >= 200) & (X.obs.n_genes_by_counts <= 6000) & (X.obs.pct_counts_mt < 20)].copy()
print("cells", n0, "->", X.n_obs); print(X.obs.groupby("sample").size())
sc.pp.normalize_total(X, target_sum=1e4); sc.pp.log1p(X)
sc.pp.highly_variable_genes(X, n_top_genes=2000, batch_key="sample")
sc.pp.pca(X, n_comps=40, mask_var="highly_variable")
ho = harmonypy.run_harmony(X.obsm["X_pca"], X.obs, "sample", max_iter_harmony=20)
Z = np.asarray(ho.Z_corr); X.obsm["X_harmony"] = Z.T if Z.shape[0] != X.n_obs else Z
sc.pp.neighbors(X, n_neighbors=20, use_rep="X_harmony", transformer="sklearn")
sc.tl.umap(X); sc.tl.leiden(X, resolution=1.0, flavor="igraph", n_iterations=2, directed=False)
X.write_h5ad(f"{ROOT}/data/processed/validation_sc_integrated.h5ad", compression="gzip")
print(X)

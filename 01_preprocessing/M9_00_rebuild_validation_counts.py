"""M9-00: rebuild a lightweight validation count object (no re-clustering).
Reads the GEO 10x matrices exactly as M6_01 (same hybrid Ensembl->symbol mapping), keeps only the cells annotated in
results/M6/M6_validation_cell_annotation.csv (QC + doublet removal already applied there) and attaches those labels.
Output: data/processed/validation_counts.h5ad  (X = raw counts, CSR float32)."""
import glob, os, re, numpy as np, pandas as pd, scipy.io, scipy.sparse as sp, anndata as ad
ROOT = "__AAA_ROOT__/reanalysis_GZMK"; RAW = f"{ROOT}/data/raw"
ann = pd.read_csv(f"{ROOT}/results/M6/M6_validation_cell_annotation.csv", index_col=0)

def read10x(prefix):
    m = scipy.io.mmread(prefix + "matrix.mtx.gz").T.tocsr().astype(np.float32)
    f = pd.read_csv(prefix + "features.tsv.gz", sep="\t", header=None)
    b = pd.read_csv(prefix + "barcodes.tsv.gz", sep="\t", header=None)[0].values
    a = ad.AnnData(m, obs=pd.DataFrame(index=b), var=pd.DataFrame({"symbol": f[1].values}, index=f[0].values))
    return a[:, ~a.var_names.duplicated()].copy()

adatas = []
for pre in sorted(glob.glob(f"{RAW}/GSE224587/*_matrix.mtx.gz")) + sorted(glob.glob(f"{RAW}/GSE226492/*_matrix.mtx.gz")):
    pre = pre.replace("matrix.mtx.gz", ""); name = os.path.basename(pre).rstrip("_")
    a = read10x(pre); a.obs_names = [f"{name}_{x}" for x in a.obs_names]
    adatas.append(a)
NEWSYM = dict(zip(adatas[0].var_names, adatas[0].var["symbol"]))
def to_symbols(a):
    s = pd.Series([NEWSYM.get(e, o) for e, o in zip(a.var_names, a.var["symbol"])])
    codes, uniq = pd.factorize(s)
    M = sp.csr_matrix((np.ones(len(codes), np.float32), (np.arange(len(codes)), codes)), shape=(len(codes), len(uniq)))
    return ad.AnnData((a.X @ M).tocsr(), obs=a.obs, var=pd.DataFrame(index=uniq.astype(str)))
adatas = [to_symbols(a) for a in adatas]
X = ad.concat(adatas, join="inner")
X = X[X.obs_names.isin(ann.index)].copy()
assert X.n_obs == len(ann), (X.n_obs, len(ann))
X = X[ann.index].copy()
for c in ["sample", "patient", "region", "dataset", "major", "fine"]:
    X.obs[c] = ann[c].values
X.obs["cohort"] = "validation"
X.X = X.X.tocsr()
X.write_h5ad(f"{ROOT}/data/processed/validation_counts.h5ad", compression="gzip")
print(X)

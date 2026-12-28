"""M9-07: are shared barcodes the same physical cell? For each library pair with >=20 shared barcodes:
 (a) Spearman correlation of log total UMI across shared barcodes (resequenced same cell => strongly positive),
 (b) concordance of coarse cell identity (argmax of marker panels T/B/Myeloid/Stromal/Endo/Plasma) for the same barcode vs random pairing.
Run: ~/miniforge3/envs/aaa_sc/bin/python -I -W ignore scripts/M9_07_same_cell_test.py"""
import glob, itertools, numpy as np, pandas as pd, scipy.io, scipy.stats as ss
ROOT = "__AAA_ROOT__/reanalysis_GZMK"; RAW = f"{ROOT}/data/raw"; OUT = f"{ROOT}/results/M9"
rng = np.random.default_rng(0)
PAN = {"T": ["CD3D", "CD3E", "TRAC", "IL7R"], "B": ["MS4A1", "CD79A", "BANK1"], "Plasma": ["MZB1", "JCHAIN", "IGKC"], "Myeloid": ["LYZ", "CD68", "C1QA", "CD14"],
       "Stromal": ["DCN", "LUM", "COL1A2", "ACTA2", "MYH11"], "Endo": ["PECAM1", "VWF", "CLDN5"], "NK": ["NKG7", "GNLY"]}
L = {}
for pre in sorted(glob.glob(f"{RAW}/GSE166676/*matrix.mtx.gz") + glob.glob(f"{RAW}/GSE237230/*matrix.mtx.gz")):
    p = pre.replace("matrix.mtx.gz", ""); name = p.split("/")[-1].rstrip("._")
    m = scipy.io.mmread(pre).T.tocsr()
    g = pd.read_csv(glob.glob(p + "genes.tsv.gz")[0] if glob.glob(p + "genes.tsv.gz") else p + "features.tsv.gz", sep="\t", header=None)[1].values
    b = pd.read_csv(p + "barcodes.tsv.gz", header=None)[0].str.split("-").str[0].values
    tot = np.asarray(m.sum(1)).ravel()
    sc = np.column_stack([np.asarray(m[:, np.isin(g, v)].sum(1)).ravel() / tot * 1e4 for v in PAN.values()])
    L[name] = (b, tot, np.array(list(PAN))[sc.argmax(1)])
rows = []
for a, c in itertools.combinations(L, 2):
    ba, ta, ia = L[a]; bc, tc, ic = L[c]; sh = np.intersect1d(ba, bc)
    if len(sh) < 20: continue
    pa = pd.Index(ba).get_indexer(sh); pc = pd.Index(bc).get_indexer(sh)
    perm = rng.permutation(len(sh))
    rows.append(dict(lib1=a.split("_", 1)[1], lib2=c.split("_", 1)[1], shared=len(sh), rho_logUMI_same=ss.spearmanr(ta[pa], tc[pc]).statistic,
                     identity_concordance_same=np.mean(ia[pa] == ic[pc]), identity_concordance_random=np.mean(ia[pa] == ic[pc][perm])))
R = pd.DataFrame(rows); R.round(3).to_csv(f"{OUT}/M9_1_same_cell_test.csv", index=False); print(R.round(3).to_string(index=False))

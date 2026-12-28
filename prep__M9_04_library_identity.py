"""M9-04: library identity forensics for the discovery cohort (GSE166676 + GSE237230).
For every library pair: shared barcodes; for shared barcodes, per-barcode Spearman correlation of gene counts between the two
libraries (same physical cell => high), compared with random barcode pairs (null). Per-cell sex genes (XIST vs chrY) to detect
multi-donor libraries. Output tables feed the M9 independence audit.
Run: ~/miniforge3/envs/aaa_sc/bin/python -I -W ignore scripts/M9_04_library_identity.py"""
import glob, itertools, numpy as np, pandas as pd, scipy.io, scipy.stats as ss
ROOT = "__AAA_ROOT__/reanalysis_GZMK"; RAW = f"{ROOT}/data/raw"; OUT = f"{ROOT}/results/M9"
rng = np.random.default_rng(0)
L = {}
for pre in sorted(glob.glob(f"{RAW}/GSE166676/*matrix.mtx.gz") + glob.glob(f"{RAW}/GSE237230/*matrix.mtx.gz")):
    p = pre.replace("matrix.mtx.gz", ""); name = p.split("/")[-1].rstrip("._")
    m = scipy.io.mmread(pre).T.tocsr()
    g = pd.read_csv(glob.glob(p + "genes.tsv.gz")[0] if glob.glob(p + "genes.tsv.gz") else p + "features.tsv.gz", sep="\t", header=None)
    b = pd.read_csv(p + "barcodes.tsv.gz", header=None)[0].str.split("-").str[0].values
    L[name] = (m, g[1].values, b, g[0].str.split(".").str[0].values)
print({k: v[0].shape for k, v in L.items()})
SEXX = ["XIST"]; SEXY = ["RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY"]
sexrows = []
for k, (m, g, b, _) in L.items():
    xi = np.isin(g, SEXX); yi = np.isin(g, SEXY)
    x = np.asarray(m[:, xi].sum(1)).ravel(); y = np.asarray(m[:, yi].sum(1)).ravel()
    sexrows.append(dict(library=k, n_cells=m.shape[0], frac_XIST_only=np.mean((x > 0) & (y == 0)), frac_Y_only=np.mean((y > 0) & (x == 0)),
                        frac_both=np.mean((x > 0) & (y > 0)), frac_neither=np.mean((x == 0) & (y == 0))))
SX = pd.DataFrame(sexrows); SX.round(3).to_csv(f"{OUT}/M9_1_per_cell_sex_by_library.csv", index=False); print(SX.round(3).to_string(index=False))

rows = []
for a, c in itertools.combinations(L, 2):
    ma, gsa, ba, ga = L[a]; mc, gsc, bc, gc = L[c]
    sh = np.intersect1d(ba, bc)
    if len(sh) < 20: continue
    common, ia, ic = np.intersect1d(ga, gc, return_indices=True)  # first occurrence of duplicated IDs
    pa = pd.Index(ba).get_indexer(sh); pc = pd.Index(bc).get_indexer(sh)
    sel = rng.choice(len(sh), min(150, len(sh)), replace=False)
    def rho(i, j): x = ma[i][:, ia].toarray().ravel(); y = mc[j][:, ic].toarray().ravel(); k = (x > 0) | (y > 0); return ss.spearmanr(x[k], y[k]).statistic
    same = [rho(pa[s], pc[s]) for s in sel]
    rnd = [rho(pa[s], pc[rng.integers(len(sh))]) for s in sel]
    # sex of shared vs non-shared cells in library a
    xa = np.asarray(ma[:, np.isin(gsa, SEXX)].sum(1)).ravel(); ya = np.asarray(ma[:, np.isin(gsa, SEXY)].sum(1)).ravel()
    inS = np.isin(ba, sh)
    rows.append(dict(lib1=a, lib2=c, n1=len(ba), n2=len(bc), shared=len(sh), rho_same_barcode_median=np.median(same), rho_random_pair_median=np.median(rnd),
                     lib1_sharedcells_XISTpos=np.mean(xa[inS] > 0), lib1_sharedcells_Ypos=np.mean(ya[inS] > 0),
                     lib1_unshared_XISTpos=np.mean(xa[~inS] > 0) if (~inS).any() else np.nan, lib1_unshared_Ypos=np.mean(ya[~inS] > 0) if (~inS).any() else np.nan))
R = pd.DataFrame(rows); R.round(3).to_csv(f"{OUT}/M9_1_library_pairs_forensics.csv", index=False); print(R.round(3).to_string(index=False))

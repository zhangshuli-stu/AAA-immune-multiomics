#!/usr/bin/env python3
"""
Step 2e: Single-pass streaming over FinnGen R12 I9_ABAORTANEUR.gz (4,439 AAA cases, 463,106 controls):
  1) Harmonize all Orru 2020 (731 immunophenotypes) genome-wide IVs against FinnGen R12
     (rsID + GRCh38 chr:pos matching, allele flipping, palindromic intermediate-AF filtering).
  2) Compute LD-robust genome-wide gene-level AAA GWAS Z-scores using the Cauchy Combination Test
     (ACAT; Liu & Xie 2020 JASA) on all common variants (MAF >= 1%) per gene, powering full-genome scDRS.
"""
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path

BASE = Path("__AAA_ROOT__/AAA_Q1_multiomics")
GEN  = BASE / "data/genetics"
RES  = BASE / "results"

# 1. Load Orru 2020 clean IVs
ivs = []
rsid_targets = set()
pos_targets  = set()
with open(GEN / "orru2020_gwas_catalog_ivs_clean.csv") as f:
    for r in csv.DictReader(f):
        ivs.append(r)
        if r["rsid"].startswith("rs"):
            rsid_targets.add(r["rsid"])
        if r["chr"] and r["pos"]:
            pos_targets.add((r["chr"].replace("chr",""), r["pos"]))

print(f"Loaded {len(ivs)} Orru 2020 IVs ({len(rsid_targets)} unique rsIDs, {len(pos_targets)} chr:pos).")

# Streaming pass over FinnGen R12
fg_by_rsid = {}
fg_by_pos  = {}
# For ACAT gene-level Z-scores: accumulate tan((0.5 - p)*pi) and count n_snps + min_p + max_abs_z per gene
gene_acat_sum = defaultdict(float)
gene_n_snps   = defaultdict(int)
gene_min_p    = {}
gene_top_snp  = {}

fg_path = GEN / "finngen_R12_I9_ABAORTANEUR.gz"
n_lines = 0
n_common = 0
with gzip.open(fg_path, "rt") as f:
    header = f.readline().strip().split("\t")
    # #chrom pos ref alt rsids nearest_genes pval mlogp beta sebeta af_alt af_alt_cases af_alt_controls
    for line in f:
        n_lines += 1
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 11:
            continue
        ch, pos, ref, alt, rsids, ngenes, p_s, mlogp_s, b_s, se_s, af_s = parts[:11]

        # Match MR targets
        hit_pos = (ch, pos) in pos_targets
        hit_rs  = False
        rs_list = rsids.split(",") if rsids and rsids != "NA" else []
        for rs in rs_list:
            if rs in rsid_targets:
                hit_rs = True
                fg_by_rsid[rs] = (ch, pos, ref, alt, p_s, b_s, se_s, af_s)
        if hit_pos:
            fg_by_pos[(ch, pos)] = (ch, pos, ref, alt, rsids, p_s, b_s, se_s, af_s)

        # Genome-wide ACAT for common variants (MAF >= 0.01) with valid pval & nearest_genes
        if ngenes and ngenes != "NA":
            try:
                af = float(af_s)
                if af < 0.01 or af > 0.99:
                    continue
                p = float(p_s)
                if not (0.0 < p <= 1.0):
                    continue
                n_common += 1
                # Cauchy transform: for tiny p (<1e-15), tan((0.5-p)*pi) ~ 1/(pi*p)
                t_val = 1.0 / (math.pi * p) if p < 1e-15 else math.tan((0.5 - p) * math.pi)
                for g in ngenes.split(","):
                    g = g.strip()
                    if not g:
                        continue
                    gene_acat_sum[g] += t_val
                    gene_n_snps[g]   += 1
                    if g not in gene_min_p or p < gene_min_p[g]:
                        gene_min_p[g] = p
                        gene_top_snp[g] = rs_list[0] if rs_list else f"{ch}:{pos}"
            except ValueError:
                continue

        if n_lines % 5_000_000 == 0:
            print(f"  Streamed {n_lines/1e6:.1f}M variants ({n_common/1e6:.1f}M common, {len(fg_by_rsid)} rsID hits)...")

print(f"Done streaming {n_lines:,} variants ({n_common:,} common). Matched {len(fg_by_rsid)} rsIDs, {len(fg_by_pos)} chr:pos.")

# 2. Harmonize Orru 2020 IVs with FinnGen R12
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
def is_palindromic(a1, a2):
    return len(a1) == 1 and len(a2) == 1 and COMP.get(a1) == a2

harm_rows = []
for r in ivs:
    if r["beta"] == "" or r["beta"] is None:
        continue
    fg = fg_by_rsid.get(r["rsid"])
    if fg is None:
        fg_p = fg_by_pos.get((r["chr"].replace("chr",""), r["pos"]))
        if fg_p is not None:
            ch, pos, ref, alt, _, p_s, b_s, se_s, af_s = fg_p
        else:
            continue
    else:
        ch, pos, ref, alt, p_s, b_s, se_s, af_s = fg

    ea = r["effect_allele"].upper()
    ref_u, alt_u = ref.upper(), alt.upper()
    if not ea or not ref_u or not alt_u:
        continue
    # Skip ambiguous palindromic SNPs with intermediate AF (0.42-0.58)
    try:
        af_out = float(af_s)
    except ValueError:
        af_out = 0.5
    if is_palindromic(ref_u, alt_u) and 0.42 <= af_out <= 0.58:
        continue

    try:
        b_out = float(b_s)
        se_out = float(se_s)
        p_out = float(p_s)
    except ValueError:
        continue

    # Align outcome beta (defined for ALT allele in FinnGen) to exposure effect_allele (ea)
    if ea == alt_u:
        b_out_aligned = b_out
        oa_exp = ref_u
    elif ea == ref_u:
        b_out_aligned = -b_out
        oa_exp = alt_u
    elif len(ea) == 1 and COMP.get(ea) == alt_u and not is_palindromic(ref_u, alt_u):
        b_out_aligned = b_out
        oa_exp = COMP.get(ref_u, ref_u)
    elif len(ea) == 1 and COMP.get(ea) == ref_u and not is_palindromic(ref_u, alt_u):
        b_out_aligned = -b_out
        oa_exp = COMP.get(alt_u, alt_u)
    else:
        continue

    harm_rows.append({
        "study_accession": r["study_accession"],
        "trait": r["trait"],
        "rsid": r["rsid"],
        "chr": ch,
        "pos": pos,
        "effect_allele": ea,
        "other_allele": oa_exp,
        "beta_exp": float(r["beta"]),
        "se_exp": r["se"],
        "pval_exp": r["pval"],
        "eaf_exp": r["eaf"],
        "beta_out": b_out_aligned,
        "se_out": se_out,
        "pval_out": p_out,
        "eaf_out": af_out if ea == alt_u else (1.0 - af_out),
    })

harm_path = GEN / "harmonized_orru2020_finngenR12_mr.csv"
with open(harm_path, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(harm_rows[0].keys()))
    w.writeheader()
    w.writerows(harm_rows)
print(f"Saved {len(harm_rows)} harmonized Orru2020-FinnGenR12 IV rows to {harm_path}")

# 3. Compute ACAT gene-level P-values and Z-scores across all genes
# Using Python math (no scipy needed): ACAT p = 0.5 - atan(T/n)/pi (or 1/(pi*(T/n)) for large T/n)
# Convert p -> one-sided/two-sided Z via Acklam's rational approximation of inverse normal CDF
def norm_isf(p):
    # Exact inverse survival function for p in (0, 0.5]; returns Z >= 0
    if p >= 0.5:
        return 0.0
    if p < 1e-300:
        return 37.0
    if p < 1e-16:
        # Asymptotic expansion for extreme tails: Z = sqrt(-2*ln(p) - ln(-2*pi*ln(p)))
        t = -2.0 * math.log(p)
        return math.sqrt(t - math.log(math.pi * t))
    # Peter John Acklam's algorithm (precision < 1.15e-9)
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
          1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
          6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00]
    p_low = 0.02425
    if p < p_low:
        q = math.sqrt(-2.0 * math.log(p))
        return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0)
    else:
        q = p - 0.5
        r = q * q
        return -(((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1.0)

gene_rows = []
for g, n in gene_n_snps.items():
    if n < 3:
        continue
    T = gene_acat_sum[g] / n
    p_acat = 1.0 / (math.pi * T) if T > 1e10 else (0.5 - math.atan(T) / math.pi)
    p_acat = max(min(p_acat, 1.0), 1e-300)
    z_acat = norm_isf(p_acat / 2.0) if p_acat < 1.0 else 0.0
    gene_rows.append({
        "gene_symbol": g,
        "n_common_snps": n,
        "min_snp_p": gene_min_p[g],
        "top_snp": gene_top_snp[g],
        "p_acat": p_acat,
        "z_acat": round(z_acat, 4),
    })

gene_rows.sort(key=lambda x: -x["z_acat"])
gene_path = RES / "02_FinnGenR12_AAA_genomewide_ACAT_gene_zscores.csv"
with open(gene_path, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(gene_rows[0].keys()))
    w.writeheader()
    w.writerows(gene_rows)

print(f"Saved genome-wide ACAT gene Z-scores for {len(gene_rows):,} human genes to {gene_path}")
print("Top 25 AAA GWAS genes in FinnGen R12 (ACAT):")
for r in gene_rows[:25]:
    print(f"  {r['gene_symbol']:14s} | n_snps={r['n_common_snps']:5d} | Z={r['z_acat']:6.2f} | p_acat={r['p_acat']:.2e} | top={r['top_snp']}")

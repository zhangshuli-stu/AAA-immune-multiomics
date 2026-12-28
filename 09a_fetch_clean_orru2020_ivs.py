#!/usr/bin/env python3
"""
Fetch all 1,446 genome-wide significant associations for Orru et al. 2020 (PMID 32929287,
731 immunophenotypes) from GWAS Catalog V2 with properly parsed signed beta, SE, EAF,
GRCh38 chr:pos, rsID, and effect allele.
"""
import json, csv, re, math, urllib.request
from pathlib import Path

GEN_DIR = Path("__AAA_ROOT__/AAA_Q1_multiomics/data/genetics")
study_map = json.loads((GEN_DIR / "orru2020_study_map.json").read_text())

def fetch_json(url):
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "AAA-Q1/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode("utf-8"))

def parse_beta(beta_str):
    if not beta_str:
        return None
    m = re.search(r"([0-9]*\.?[0-9]+)", str(beta_str))
    if not m:
        return None
    val = float(m.group(1))
    if "decrease" in str(beta_str).lower():
        return -val
    return val

rows_out = []
for page in range(10):
    d = fetch_json(f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?pubmed_id=32929287&size=200&page={page}")
    items = d.get("_embedded", {}).get("associations", [])
    if not items:
        break
    for a in items:
        acc = a.get("accession_id", "")
        beta = parse_beta(a.get("beta"))
        ci_lo = a.get("ci_lower")
        ci_hi = a.get("ci_upper")
        pval = a.get("p_value")
        se = None
        if ci_lo is not None and ci_hi is not None and float(ci_hi) > float(ci_lo):
            se = (float(ci_hi) - float(ci_lo)) / (2.0 * 1.959964)
        # Fallback SE from beta and Z if CI missing
        if (se is None or se <= 0) and beta is not None and pval is not None and 0 < float(pval) < 1:
            # approximate inverse normal via scipy-free bisection not needed; store pval so R computes exact qnorm
            se = None
        sa = (a.get("snp_allele") or [{}])[0]
        rsid = sa.get("rs_id", "")
        ea   = sa.get("effect_allele", "")
        loc  = (a.get("locations") or [""])[0]
        ch, pos = ("", "")
        if ":" in loc:
            ch, pos = loc.split(":", 1)
        rows_out.append({
            "study_accession": acc,
            "trait": study_map.get(acc, (a.get("reported_trait") or [""])[0]),
            "rsid": rsid,
            "chr": ch,
            "pos": pos,
            "effect_allele": ea,
            "beta": beta,
            "se": round(se, 6) if se else "",
            "ci_lower": ci_lo if ci_lo is not None else "",
            "ci_upper": ci_hi if ci_hi is not None else "",
            "pval": pval,
            "eaf": a.get("risk_frequency", ""),
        })
    if len(items) < 200:
        break

out_path = GEN_DIR / "orru2020_gwas_catalog_ivs_clean.csv"
with open(out_path, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()))
    w.writeheader()
    w.writerows(rows_out)

valid_b = sum(1 for r in rows_out if r["beta"] is not None and r["se"] != "")
print(f"Saved {len(rows_out)} Orru 2020 associations ({valid_b} with signed beta & SE) to {out_path}")
print("Sample rows:", rows_out[:3])

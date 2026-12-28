#!/usr/bin/env python3
"""
Step 2d:
1) Fetch all 731 Orru 2020 immunophenotype study names & 1,446 genome-wide significant associations from GWAS Catalog V2.
2) Download full genome-wide AAA GWAS summary statistics:
   - FinnGen R12 I9_ABAORTANEUR (4,439 cases / 463,106 controls) via Google Cloud public storage
   - MVP 2024 GCST90475994 (16,289 cases / 427,111 controls) OR GBMI 2022 GCST90399673 (9,453 cases / 1,446,422 controls)
3) Fetch Open Targets v4 drug & tractability metadata for prioritized AAA causal genes (H4 >= 0.75 or L2G >= 0.5).
"""
import json
import csv
import subprocess
import urllib.request
from pathlib import Path

BASE = Path("__AAA_ROOT__/AAA_Q1_multiomics")
GEN_DIR = BASE / "data/genetics"
DRUG_DIR = BASE / "data/drug"
RES_DIR = BASE / "results"
GEN_DIR.mkdir(parents=True, exist_ok=True)
DRUG_DIR.mkdir(parents=True, exist_ok=True)

def fetch_json(url, data=None, headers=None, timeout=60):
    hdrs = {"User-Agent": "AAA-Q1-MultiOmics/1.0", "Accept": "application/json"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, data=data, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))

# 1. Fetch all 731 Orru 2020 studies (accession -> trait name)
print("=== 1. Fetching 731 Orru 2020 study metadata ===")
study_map = {}
for page in range(4):
    d = fetch_json(f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies?pubmed_id=32929287&size=200&page={page}")
    for s in d.get("_embedded", {}).get("studies", []):
        study_map[s["accession_id"]] = s.get("disease_trait", "")
print(f"Mapped {len(study_map)} Orru 2020 immunophenotype studies.")
(GEN_DIR / "orru2020_study_map.json").write_text(json.dumps(study_map, indent=2))

# Fetch all 1,446 genome-wide associations for PMID 32929287
print("=== 2. Fetching Orru 2020 genome-wide associations (GWAS Catalog V2) ===")
assocs = []
for page in range(10):
    d = fetch_json(f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?pubmed_id=32929287&size=200&page={page}")
    rows = d.get("_embedded", {}).get("associations", [])
    if not rows:
        break
    for a in rows:
        # extract SNP, effect allele, beta, se, pval, study accession
        acc = a.get("accession_id", "")
        beta_num = a.get("beta_num")
        beta_dir = a.get("beta_direction", "")
        se = a.get("standard_error")
        pval = a.get("p_value")
        snp_alleles = a.get("snp_effect_allele") or []
        rsid, ea = "", ""
        if snp_alleles:
            parts = snp_alleles[0].split("-")
            rsid = parts[0]
            ea = parts[1] if len(parts) > 1 else ""
        # signed beta
        signed_beta = None
        if beta_num is not None:
            signed_beta = -abs(float(beta_num)) if str(beta_dir).lower() == "decrease" else abs(float(beta_num))
        assocs.append({
            "study_accession": acc,
            "trait": study_map.get(acc, ""),
            "rsid": rsid,
            "effect_allele": ea,
            "beta": signed_beta,
            "beta_direction": beta_dir,
            "se": se,
            "pval": pval,
            "eaf": a.get("risk_frequency"),
        })
    if len(rows) < 200:
        break

print(f"Retrieved {len(assocs)} Orru 2020 associations.")
with open(GEN_DIR / "orru2020_gwas_catalog_ivs.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(assocs[0].keys()))
    w.writeheader()
    w.writerows(assocs)

# 3. Download FinnGen R12 AAA full sumstats (fast Google Cloud storage)
print("\n=== 3. Downloading FinnGen R12 I9_ABAORTANEUR full summary statistics ===")
fg_url = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_I9_ABAORTANEUR.gz"
fg_out = GEN_DIR / "finngen_R12_I9_ABAORTANEUR.gz"
if not fg_out.exists() or fg_out.stat().st_size < 10_000_000:
    res = subprocess.run(["curl", "-fSL", "--retry", "3", "-o", str(fg_out), fg_url], capture_output=True, text=True)
    if res.returncode == 0:
        print(f"Downloaded FinnGen R12: {fg_out.stat().st_size / 1e6:.1f} MB")
    else:
        print("FinnGen R12 download error:", res.stderr[-400:])
else:
    print(f"FinnGen R12 already exists: {fg_out.stat().st_size / 1e6:.1f} MB")

# 4. Download MVP 2024 (GCST90475994, 16,289 cases) or GBMI 2022 (GCST90399673, 9,453 cases)
print("\n=== 4. Downloading MVP 2024 GCST90475994 (16,289 cases) full summary statistics ===")
mvp_url = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90475001-GCST90476000/GCST90475994/GCST90475994.tsv.gz"
mvp_out = GEN_DIR / "GCST90475994.tsv.gz"
if not mvp_out.exists() or mvp_out.stat().st_size < 10_000_000:
    res = subprocess.run(["curl", "-fSL", "--retry", "3", "--connect-timeout", "30", "-o", str(mvp_out), mvp_url], capture_output=True, text=True)
    if res.returncode == 0:
        print(f"Downloaded MVP 2024 GCST90475994: {mvp_out.stat().st_size / 1e6:.1f} MB")
    else:
        print("MVP 2024 download failed, trying GBMI GCST90399673:", res.stderr[-300:])
        gbmi_url = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90399001-GCST90400000/GCST90399673/GCST90399673.tsv.gz"
        gbmi_out = GEN_DIR / "GCST90399673.tsv.gz"
        res2 = subprocess.run(["curl", "-fSL", "--retry", "3", "--connect-timeout", "30", "-o", str(gbmi_out), gbmi_url], capture_output=True, text=True)
        if res2.returncode == 0:
            print(f"Downloaded GBMI 2022 GCST90399673: {gbmi_out.stat().st_size / 1e6:.1f} MB")
        else:
            print("GBMI download error:", res2.stderr[-300:])
else:
    print(f"MVP 2024 already exists: {mvp_out.stat().st_size / 1e6:.1f} MB")


#!/usr/bin/env python3
"""
Step 2b: Pull complete AAA (MONDO_0005350) genetics from Open Targets Platform v4:
  - Credible sets & L2G predictions across AAAgen (GCST90432152), MVP (GCST90475994),
    GBMI (GCST90399673), FinnGen R12 (FINNGEN_R12_I9_ABAORTANEUR)
  - All QTL colocalisations (eQTL, sc-eQTL e.g. OneK1K/DICE, pQTL e.g. UKB-PPP/deCODE, sQTL)
  - Known drugs & Open Targets disease-target associations for AAA
  - Verify downloadable full summary statistics URLs on GWAS Catalog FTP
"""
import json
import csv
import urllib.request
from pathlib import Path

OUT_DIR = Path("__AAA_ROOT__/AAA_Q1_multiomics/data/genetics")
RES_DIR = Path("__AAA_ROOT__/AAA_Q1_multiomics/results")
OUT_DIR.mkdir(parents=True, exist_ok=True)
RES_DIR.mkdir(parents=True, exist_ok=True)

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

def ot_query(query, variables=None):
    payload = json.dumps({"query": query, "variables": variables or {}}).encode("utf-8")
    req = urllib.request.Request(
        OT_URL, data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "AAA-Q1-MultiOmics/1.0"}
    )
    with urllib.request.urlopen(req, timeout=90) as resp:
        res = json.loads(resp.read().decode("utf-8"))
        if "errors" in res:
            print("GraphQL warnings/errors:", res["errors"][:2])
        return res

# 1. Fetch credible sets for major AAA studies
MAJOR_STUDIES = [
    "GCST90432152",               # Roychowdhury 2023 AAAgen (39,221 cases)
    "GCST90475994",               # Verma 2024 MVP (16,289 cases)
    "GCST90399673",               # Zhou 2022 GBMI (9,453 cases)
    "FINNGEN_R12_I9_ABAORTANEUR", # FinnGen R12 (4,439 cases)
]

CS_QUERY = """
query StudyCredibleSets($studyIds: [String!], $index: Int!, $size: Int!) {
  credibleSets(studyIds: $studyIds, page: {index: $index, size: $size}) {
    count
    rows {
      studyLocusId
      studyId
      chromosome
      position
      pValueMantissa
      pValueExponent
      beta
      standardError
      finemappingMethod
      variant {
        id
        rsIds
        chromosome
        position
        referenceAllele
        alternateAllele
      }
      l2GPredictions(page: {index: 0, size: 5}) {
        rows {
          score
          target { id approvedSymbol approvedName }
        }
      }
      colocalisation(studyTypes: [eqtl, pqtl, sqtl, sceqtl], page: {index: 0, size: 50}) {
        count
        rows {
          h3
          h4
          clpp
          numberColocalisingVariants
          betaRatioSignAverage
          otherStudyLocus {
            studyId
            study {
              studyType
              projectId
              biosample { biosampleId biosampleName }
              target { id approvedSymbol }
              condition
            }
            pValueMantissa
            pValueExponent
            beta
            standardError
            variant { id rsIds }
          }
        }
      }
    }
  }
}
"""

all_cs = []
l2g_rows = []
coloc_rows = []

for sid in MAJOR_STUDIES:
    print(f"Fetching credible sets for {sid}...")
    idx = 0
    while True:
        res = ot_query(CS_QUERY, {"studyIds": [sid], "index": idx, "size": 50})
        cs_data = res.get("data", {}).get("credibleSets", {})
        rows = cs_data.get("rows", [])
        total = cs_data.get("count", 0)
        if idx == 0:
            print(f"  {sid}: total credible sets = {total}")
        if not rows:
            break
        all_cs.extend(rows)
        for r in rows:
            var = r.get("variant") or {}
            rsid = (var.get("rsIds") or [""])[0]
            pval_str = f"{r.get('pValueMantissa')}e{r.get('pValueExponent')}" if r.get("pValueMantissa") is not None else ""
            # L2G
            for l2g in (r.get("l2GPredictions") or {}).get("rows", []):
                t = l2g.get("target") or {}
                l2g_rows.append({
                    "studyId": sid,
                    "studyLocusId": r["studyLocusId"],
                    "variantId": var.get("id", ""),
                    "rsId": rsid,
                    "chr": r.get("chromosome", ""),
                    "pos": r.get("position", ""),
                    "gwas_beta": r.get("beta"),
                    "gwas_se": r.get("standardError"),
                    "gwas_pval": pval_str,
                    "gene_id": t.get("id", ""),
                    "gene_symbol": t.get("approvedSymbol", ""),
                    "l2g_score": l2g.get("score"),
                })
            # Colocalisation
            for col in (r.get("colocalisation") or {}).get("rows", []):
                osl = col.get("otherStudyLocus") or {}
                ost = osl.get("study") or {}
                bio = ost.get("biosample") or {}
                tgt = ost.get("target") or {}
                qvar = osl.get("variant") or {}
                coloc_rows.append({
                    "gwas_studyId": sid,
                    "gwas_studyLocusId": r["studyLocusId"],
                    "gwas_variantId": var.get("id", ""),
                    "gwas_rsId": rsid,
                    "gwas_beta": r.get("beta"),
                    "gwas_se": r.get("standardError"),
                    "gwas_pval": pval_str,
                    "qtl_studyId": osl.get("studyId", ""),
                    "qtl_type": ost.get("studyType", ""),
                    "qtl_project": ost.get("projectId", ""),
                    "biosample_id": bio.get("biosampleId", ""),
                    "biosample_name": bio.get("biosampleName", ""),
                    "condition": ost.get("condition", ""),
                    "gene_id": tgt.get("id", ""),
                    "gene_symbol": tgt.get("approvedSymbol", ""),
                    "qtl_beta": osl.get("beta"),
                    "qtl_se": osl.get("standardError"),
                    "h3": col.get("h3"),
                    "h4": col.get("h4"),
                    "clpp": col.get("clpp"),
                    "n_coloc_vars": col.get("numberColocalisingVariants"),
                    "beta_sign_avg": col.get("betaRatioSignAverage"),
                })
        idx += 1
        if len(rows) < 50 or idx * 50 >= total:
            break

(OUT_DIR / "ot_aaa_credible_sets.json").write_text(json.dumps(all_cs, indent=2))
print(f"\nSaved {len(all_cs)} credible sets, {len(l2g_rows)} L2G rows, {len(coloc_rows)} QTL coloc rows.")

def write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

write_csv(RES_DIR / "01_OT_AAA_L2G_predictions.csv", l2g_rows)
write_csv(RES_DIR / "01_OT_AAA_QTL_colocalisations.csv", coloc_rows)

# Summary of high-confidence colocalisations (H4 >= 0.75)
hi_coloc = [c for c in coloc_rows if c["h4"] is not None and float(c["h4"]) >= 0.75]
print(f"High-confidence QTL colocalisations (PP.H4 >= 0.75): {len(hi_coloc)}")
from collections import Counter
print("By QTL type:", Counter(c["qtl_type"] for c in hi_coloc))
print("By QTL project (top 15):", Counter(c["qtl_project"] for c in hi_coloc).most_common(15))
print("Top unique genes with H4 >= 0.75:", Counter(c["gene_symbol"] for c in hi_coloc).most_common(25))

# 2. Check EBI GWAS Catalog FTP URLs for AAA full summary stats
print("\n=== Checking EBI GWAS Catalog FTP for full summary statistics ===")
for acc in ["GCST90432152", "GCST90475994", "GCST90399673", "GCST90399672"]:
    # compute FTP bucket
    num = int(acc.replace("GCST", ""))
    lo = ((num - 1) // 1000) * 1000 + 1
    hi = lo + 999
    bucket = f"GCST{lo:08d}-GCST{hi:08d}"
    url = f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{bucket}/{acc}/"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "AAA-Q1-MultiOmics/1.0"})
        with urllib.request.urlopen(req, timeout=20) as resp:
            html = resp.read().decode("utf-8", errors="ignore")
            import re
            files = re.findall(r'href="([^"]+\.(?:tsv\.gz|h\.tsv\.gz|txt\.gz))"', html)
            print(f"  {acc} ({url}): {files[:6]}")
    except Exception as e:
        print(f"  {acc}: FTP check -> {e}")

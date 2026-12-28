#!/usr/bin/env python3
"""
Step 6a: Fetch Open Targets Platform v4 (2026 schema) tractability & clinical drugs
for all 131 Tier-1 AAA Causal Genes + Core Immune Axis Targets.
"""
import json
import csv
import urllib.request
import urllib.error
from pathlib import Path

BASE = Path("__AAA_ROOT__/AAA_Q1_multiomics")
DRUG_DIR = BASE / "data/drug"
RES_DIR = BASE / "results"
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

def ot_query(query, variables=None):
    payload = json.dumps({"query": query, "variables": variables or {}}).encode("utf-8")
    req = urllib.request.Request(
        OT_URL, data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "AAA-Q1-MultiOmics/1.0"}
    )
    try:
        with urllib.request.urlopen(req, timeout=60) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        raise RuntimeError(f"HTTP {e.code}: {e.read().decode('utf-8', errors='ignore')[:500]}")

gene_ids = set()
tier_map = {}
with open(RES_DIR / "02_AAA_genetic_causal_genes_summary.csv") as f:
    for r in csv.DictReader(f):
        if r["tier"] == "Tier1_HighConf_Causal" and r["gene_id"]:
            gene_ids.add(r["gene_id"])
            tier_map[r["gene_symbol"]] = r["tier"]

CORE_IMMUNE = [
    "GZMK","GZMA","CCL5","CCR5","CCR1","CXCL9","CXCL10","CXCR3","STAT1","IRF1","JAK1","JAK2",
    "TNF","ENTPD1","MMP9","MMP12","IL6R","IL1RN","SPP1","LIPA","APOE","LPL","PLAUR","PLAU",
    "NFKB1","VCAN","CDKN1A","HMGCR","PCSK9","CETP","PLA2G7","ADAM10","CTSA","SORT1","NOX4",
    "SMAD3","CDK6","PRKD2","CAMK2G","MS4A1"
]
map_res = ot_query("""
query MapGenes($terms: [String!]!) {
  mapIds(queryTerms: $terms, entityNames: ["target"]) {
    mappings { term hits { id name } }
  }
}
""", {"terms": CORE_IMMUNE})
for m in map_res["data"]["mapIds"]["mappings"]:
    if m["hits"]:
        gene_ids.add(m["hits"][0]["id"])

ids_sorted = sorted(gene_ids)
print(f"Fetching Open Targets v4 drugAndClinicalCandidates for {len(ids_sorted)} targets...")

QUERY = """
query TargetDrugs($ids: [String!]!) {
  targets(ensemblIds: $ids) {
    id
    approvedSymbol
    approvedName
    tractability { label modality value }
    drugAndClinicalCandidates {
      count
      rows {
        id
        maxClinicalStage
        drug {
          id
          name
          drugType
          maximumClinicalStage
          mechanismsOfAction {
            rows {
              mechanismOfAction
              actionType
            }
          }
        }
        diseases {
          disease { id name }
        }
      }
    }
  }
}
"""

all_targets = []
for i in range(0, len(ids_sorted), 25):
    res = ot_query(QUERY, {"ids": ids_sorted[i:i+25]})
    all_targets.extend(res["data"]["targets"])

(DRUG_DIR / "ot_aaa_targets_drugs_full.json").write_text(json.dumps(all_targets, indent=2))

STAGE_RANK = {
    "APPROVAL": 4, "PHASE_4": 4, "PHASE_3": 3, "PHASE_2_3": 2.5, "PHASE_2": 2,
    "PHASE_1_2": 1.5, "PHASE_1": 1, "EARLY_PHASE_1": 0.5, "PRECLINICAL": 0.2, "UNKNOWN": 0
}

tract_rows = []
drug_rows = []
for t in all_targets:
    tr_list = t.get("tractability") or []
    sm_app  = any(x["modality"]=="SM" and x["label"]=="Approved Drug" and x["value"] for x in tr_list)
    sm_clin = any(x["modality"]=="SM" and x["label"]=="Clinical Precedence" and x["value"] for x in tr_list)
    sm_pock = any(x["modality"]=="SM" and x["label"] in ("Structure with Ligand","High-Quality Ligand","High-Quality Pocket") and x["value"] for x in tr_list)
    ab_app  = any(x["modality"]=="AB" and x["label"]=="Approved Drug" and x["value"] for x in tr_list)
    ab_clin = any(x["modality"]=="AB" and x["label"]=="Clinical Precedence" and x["value"] for x in tr_list)
    dc = t.get("drugAndClinicalCandidates") or {}
    rows = dc.get("rows") or []
    max_num = max([STAGE_RANK.get(r.get("maxClinicalStage",""), 0) for r in rows], default=0)
    tract_rows.append({
        "gene_id": t["id"],
        "gene_symbol": t["approvedSymbol"],
        "approved_name": t["approvedName"],
        "is_tier1_causal": t["approvedSymbol"] in tier_map,
        "sm_approved": sm_app,
        "sm_clinical": sm_clin,
        "sm_druggable_pocket": sm_pock,
        "ab_approved": ab_app,
        "ab_clinical": ab_clin,
        "max_stage_num": max_num,
        "n_clinical_candidates": dc.get("count", 0),
    })
    for r in rows:
        d = r.get("drug") or {}
        if not d:
            continue
        moa_rows = (d.get("mechanismsOfAction") or {}).get("rows") or []
        moa_str = "; ".join(sorted(set(m.get("mechanismOfAction","") for m in moa_rows if m.get("mechanismOfAction"))))
        act_str = "; ".join(sorted(set(m.get("actionType","") for m in moa_rows if m.get("actionType"))))
        dis_list = [x["disease"]["name"] for x in (r.get("diseases") or []) if x.get("disease") and x["disease"].get("name")]
        drug_rows.append({
            "gene_symbol": t["approvedSymbol"],
            "is_tier1_causal": t["approvedSymbol"] in tier_map,
            "drug_id": d.get("id",""),
            "drug_name": d.get("name",""),
            "drug_type": d.get("drugType",""),
            "stage": r.get("maxClinicalStage",""),
            "stage_num": STAGE_RANK.get(r.get("maxClinicalStage",""), 0),
            "action_type": act_str,
            "mechanism": moa_str,
            "indications_top3": " | ".join(dis_list[:3]),
        })

with open(RES_DIR / "06_OT_target_tractability.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(tract_rows[0].keys()))
    w.writeheader()
    w.writerows(tract_rows)
with open(RES_DIR / "06_OT_target_known_drugs_dedup.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(drug_rows[0].keys()))
    w.writeheader()
    w.writerows(drug_rows)

t1_app = [r for r in tract_rows if r["is_tier1_causal"] and r["max_stage_num"] >= 2]
print(f"\nTotal targets queried: {len(tract_rows)} | Total unique target-drug clinical candidates: {len(drug_rows)}")
print(f"Tier-1 AAA Causal Targets with Phase >= 2 / Approved Drugs ({len(t1_app)}):")
for r in sorted(t1_app, key=lambda x: (-x["max_stage_num"], -x["n_clinical_candidates"])):
    print(f"  {r['gene_symbol']:10s} | Stage={r['max_stage_num']} | SM_app={str(r['sm_approved']):5s} AB_app={str(r['ab_approved']):5s} | n={r['n_clinical_candidates']:3d} | {r['approved_name']}")

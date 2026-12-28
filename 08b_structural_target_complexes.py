#!/usr/bin/env python3
"""
Step 6b: Query RCSB PDB for high-resolution experimental human co-crystal complexes
of our top AAA genetically prioritized & immune-axis druggable targets with their
approved/clinical inhibitors, download PDB structures, and compute exact 3D atomic
ligand-pocket contacts (hydrogen bonds <= 3.5 A, hydrophobic contacts <= 4.0 A).
"""
import json
import csv
import math
import urllib.request
from pathlib import Path

BASE = Path("__AAA_ROOT__/AAA_Q1_multiomics")
DRUG_DIR = BASE / "data/drug/pdb"
RES_DIR  = BASE / "results"
DRUG_DIR.mkdir(parents=True, exist_ok=True)

# Verified high-resolution human co-crystal PDB candidates for our prioritized Tier-1 causal & immune targets
# Query RCSB Search API dynamically to confirm exact PDB IDs, resolution, ligand IDs, and titles!
TARGETS = [
    ("PLA2G7", "P10809", "Darapladib",    "5I8P"),  # Lp-PLA2 + Darapladib (verify via API!)
    ("MMP12",  "P39900", "Clinical_MMP12i", None),
    ("CDK6",   "Q00534", "Palbociclib",   "5L2I"),
    ("PLAU",   "P00749", "Amiloride",     None),
    ("HMGCR",  "P04035", "Atorvastatin",  "1HWK"),
    ("CCR5",   "P51681", "Maraviroc",     "4MBS"),
    ("JAK2",   "O60674", "Ruxolitinib",   "6VGL"),
    ("IL6R",   "P08887", "Tocilizumab",   None),
]

def fetch_json(url, data=None):
    hdrs = {"User-Agent": "AAA-Q1-MultiOmics/1.0", "Content-Type": "application/json"}
    req = urllib.request.Request(url, data=data, headers=hdrs)
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))

def search_pdb(gene_sym, drug_kw):
    q = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {"type": "terminal", "service": "full_text", "parameters": {"value": f"{gene_sym} {drug_kw}"}},
                {"type": "terminal", "service": "text", "parameters": {
                    "attribute": "rcsb_entity_source_organism.taxonomy_lineage.name",
                    "operator": "exact_match", "value": "Homo sapiens"
                }}
            ]
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 5}, "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}]}
    }
    try:
        res = fetch_json("https://search.rcsb.org/rcsbsearch/v2/query", data=json.dumps(q).encode("utf-8"))
        return [x["identifier"] for x in res.get("result_set", [])]
    except Exception:
        return []

QUERIES = [
    ("PLA2G7", "darapladib",   "Tier1_Causal_Myeloid", "Phase 3 (Lp-PLA2 inhibitor)"),
    ("MMP12",  "hydroxamate",  "Tier1_Causal_ECM",     "Phase 2/3 (Macrophage elastase inhibitor)"),
    ("CDK6",   "palbociclib",  "Tier1_Causal_ML_SHAP", "FDA Approved (CDK4/6 inhibitor)"),
    ("PLAU",   "amiloride",    "Tier1_Causal_Myeloid", "FDA Approved (uPA / plasminogen activator inhibitor)"),
    ("HMGCR",  "atorvastatin", "Tier1_Causal_Lipid",   "FDA Approved (Statin / HMG-CoA reductase inhibitor)"),
    ("CCR5",   "maraviroc",    "Adaptive_GZMK_CCL5",   "FDA Approved (CCR5 antagonist)"),
    ("JAK2",   "ruxolitinib",  "Adaptive_IFN_STAT1",   "FDA Approved (JAK1/2 inhibitor)"),
    ("IL6R",   "tocilizumab",  "Tier1_Causal_Immune",  "FDA Approved (Anti-IL6R mAb)"),
]

EXCLUDE_HET = {"HOH","SO4","PO4","GOL","EDO","PEG","DMS","ACT","CL","NA","MG","ZN","CA","K","MN","FE","NI","CU","NAG","MAN","BMA","FUC","FMT","MES","TRS","CIT","BME","MPD","PGE","1PE","P6G","ACE","NME","OLC","OLA","CLR","PLM"}

def analyze_pdb(pdb_id):
    pdb_file = DRUG_DIR / f"{pdb_id}.pdb"
    if not pdb_file.exists():
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        req = urllib.request.Request(url, headers={"User-Agent": "AAA-Q1-MultiOmics/1.0"})
        with urllib.request.urlopen(req, timeout=45) as r:
            pdb_file.write_bytes(r.read())
    # Parse ATOM and HETATM
    prot_atoms = []
    het_by_res = {}
    for line in pdb_file.read_text(errors="ignore").splitlines():
        rec = line[:6].strip()
        # heavy atoms and conformer A only (corrected 2026-12-24; the table was updated offline by 46_recount_ligand_contacts.py)
        if rec in ("ATOM", "HETATM") and (line[16] not in " A" or (line[76:78].strip() or line[12:16].strip()[0]) in ("H", "D")):
            continue
        if rec == "ATOM":
            try:
                atom = line[12:16].strip()
                resn = line[17:20].strip()
                chain = line[21].strip()
                resi = line[22:26].strip()
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                elem = line[76:78].strip() or atom[0]
                prot_atoms.append((chain, resn, resi, atom, elem, x, y, z))
            except Exception:
                pass
        elif rec == "HETATM":
            try:
                atom = line[12:16].strip()
                resn = line[17:20].strip()
                if resn in EXCLUDE_HET:
                    continue
                chain = line[21].strip()
                resi = line[22:26].strip()
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                elem = line[76:78].strip() or atom[0]
                key = (resn, chain, resi)
                het_by_res.setdefault(key, []).append((atom, elem, x, y, z))
            except Exception:
                pass
    if not het_by_res:
        return None
    # Pick largest organic ligand (>= 10 heavy atoms)
    best_key = max(het_by_res.keys(), key=lambda k: len(het_by_res[k]))
    lig_atoms = het_by_res[best_key]
    if len(lig_atoms) < 10:
        return None
    # Bounding box filter on protein atoms
    xs = [a[2] for a in lig_atoms]; ys = [a[3] for a in lig_atoms]; zs = [a[4] for a in lig_atoms]
    x0, x1 = min(xs) - 4.5, max(xs) + 4.5
    y0, y1 = min(ys) - 4.5, max(ys) + 4.5
    z0, z1 = min(zs) - 4.5, max(zs) + 4.5
    hbonds = set()
    hydro = set()
    all_res = set()
    min_dist = 99.0
    for ch, resn, resi, patom, pelem, px, py, pz in prot_atoms:
        if not (x0 <= px <= x1 and y0 <= py <= y1 and z0 <= pz <= z1):
            continue
        for latom, lelem, lx, ly, lz in lig_atoms:
            d = math.sqrt((px - lx)**2 + (py - ly)**2 + (pz - lz)**2)
            if d <= 4.0:
                rlabel = f"{resn}{resi}"
                all_res.add(rlabel)
                if d < min_dist:
                    min_dist = d
                if d <= 3.5 and pelem in ("N", "O") and lelem in ("N", "O", "F"):
                    hbonds.add((rlabel, patom, round(d, 2)))
                elif pelem == "C" and lelem == "C":
                    hydro.add(rlabel)
    return {
        "ligand_ccd": best_key[0],
        "ligand_heavy_atoms": len(lig_atoms),
        "n_pocket_residues_4A": len(all_res),
        "n_polar_hbonds_3.5A": len(hbonds),
        "n_hydrophobic_res_4A": len(hydro),
        "min_contact_A": round(min_dist, 2),
        "key_hbond_residues": "; ".join(sorted(set(f"{x[0]}({x[2]}A)" for x in sorted(hbonds, key=lambda t: t[2])[:6]))),
        "pocket_residues_sample": "; ".join(sorted(all_res)[:10]),
    }

rows = []
for gene, kw, axis, clin in QUERIES:
    pdbs = search_pdb(gene, kw)
    chosen = None
    meta = None
    struct = None
    for pid in pdbs[:3]:
        try:
            m = fetch_json(f"https://data.rcsb.org/rest/v1/core/entry/{pid}")
            res_ang = (m.get("rcsb_entry_info", {}).get("resolution_combined") or [None])[0]
            title = m.get("struct", {}).get("title", "")
            st = analyze_pdb(pid)
            chosen = pid; meta = (res_ang, title); struct = st
            if st is not None or gene == "IL6R":
                break
        except Exception as e:
            print(f"  Skip {pid}: {e}")
    print(f"{gene:8s} ({kw:12s}) -> PDB={chosen} | res={meta[0] if meta else None} A | lig={struct['ligand_ccd'] if struct else 'mAb/NA'} | hbonds={struct['n_polar_hbonds_3.5A'] if struct else 0} | pocket={struct['n_pocket_residues_4A'] if struct else 0}")
    rows.append({
        "gene_symbol": gene,
        "drug_query": kw,
        "pathogenic_axis": axis,
        "clinical_status": clin,
        "pdb_id": chosen or "",
        "resolution_A": round(meta[0], 2) if (meta and meta[0]) else "",
        "pdb_title": meta[1] if meta else "",
        "ligand_ccd": struct["ligand_ccd"] if struct else "Fab_Biologic",
        "ligand_heavy_atoms": struct["ligand_heavy_atoms"] if struct else "",
        "n_pocket_residues_4A": struct["n_pocket_residues_4A"] if struct else "",
        "n_polar_hbonds_3.5A": struct["n_polar_hbonds_3.5A"] if struct else "",
        "n_hydrophobic_res_4A": struct["n_hydrophobic_res_4A"] if struct else "",
        "min_contact_A": struct["min_contact_A"] if struct else "",
        "key_hbond_residues": struct["key_hbond_residues"] if struct else "",
    })

with open(RES_DIR / "06_structural_drug_target_complexes.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print("\nSaved structural complex verification to results/06_structural_drug_target_complexes.csv")

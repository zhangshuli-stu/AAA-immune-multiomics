#!/usr/bin/env python3
"""Recount ligand-protein contacts for Fig. 6c from the local files in pdb/ (offline) and update
results/06_structural_drug_target_complexes.csv in place.
Same definitions as 08b, with two corrections (2026-12-24): hydrogen atoms are skipped (only some of the deposited
structures contain them) and, where alternative conformations are modelled, only conformer A is used.
  pocket residues  residues with any heavy atom within 4.0 A of the ligand
  polar contacts   protein N/O to ligand N/O/F atom pairs within 3.5 A
  hydrophobic      residues with a carbon-carbon contact within 4.0 A (any residue type)"""
import csv, math
from pathlib import Path

PROJ = Path("__AAA_ROOT__/AAA_Q1_multiomics")
CSV = PROJ / "results/06_structural_drug_target_complexes.csv"


def count(pdb_id, ccd):
    prot, lig = [], {}
    for l in (PROJ / "pdb" / f"{pdb_id}.pdb").read_text(errors="ignore").splitlines():
        rec = l[:6].strip()
        if rec not in ("ATOM", "HETATM") or l[16] not in " A":
            continue
        name, resn, chain, resi = l[12:16].strip(), l[17:20].strip(), l[21].strip(), l[22:26].strip()
        elem = l[76:78].strip() or name[0]
        if elem in ("H", "D"):
            continue
        a = (resn + resi, name, elem, (float(l[30:38]), float(l[38:46]), float(l[46:54])))
        if rec == "ATOM":
            prot.append(a)
        elif resn == ccd:
            lig.setdefault((chain, resi), []).append(a)
    L = lig[max(lig, key=lambda k: len(lig[k]))]                     # first copy with the most atoms, as in 08b
    pocket, polar, hydro, dmin = set(), set(), set(), 99.0
    for res, name, elem, x in prot:
        for _, _, le, lx in L:
            d = math.dist(x, lx)
            if d > 4.0:
                continue
            pocket.add(res); dmin = min(dmin, d)
            if d <= 3.5 and elem in ("N", "O") and le in ("N", "O", "F"):
                polar.add((res, name, round(d, 2)))
            elif elem == "C" and le == "C":
                hydro.add(res)
    top = sorted(polar, key=lambda t: t[2])[:6]
    return {"ligand_heavy_atoms": len(L), "n_pocket_residues_4A": len(pocket), "n_polar_hbonds_3.5A": len(polar),
            "n_hydrophobic_res_4A": len(hydro), "min_contact_A": round(dmin, 2),
            "key_hbond_residues": "; ".join(sorted({f"{r}({d}A)" for r, _, d in top}))}


with open(CSV, newline="") as f:
    rd = csv.DictReader(f); cols = rd.fieldnames; rows = list(rd)
for r in rows:
    if not r["n_pocket_residues_4A"]:                                # 8J6F: antibody Fab, not counted
        continue
    new = {k: str(v) for k, v in count(r["pdb_id"], r["ligand_ccd"]).items()}
    diff = {k: (r[k], v) for k, v in new.items() if r[k] != v}
    print(r["gene_symbol"], r["pdb_id"], diff or "unchanged")
    r.update(new)
with open(CSV, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)

"""Assemble the study tree and run selected stages. No data are downloaded on setup."""
from pathlib import Path
import sys, argparse, shutil, subprocess, csv

HERE = Path(__file__).resolve().parent

MODULE_DIRS = (
    "00_common",
    "01_preprocessing",
    "Fig1_genetics_MR",
    "Fig2_scRNA_scDRS",
    "Fig3_immunometabolism_wall",
    "Fig4_deconvolution_meta",
    "Fig5_classifier_validation",
    "Fig6_druggability_structure",
    "Supplementary",
)

STAGES = {
    "prepare-discovery": "M1_01 M1_02 M1_03 M9_08",
    "prepare-validation": "M6_01 M6_02 M6_03 M9_00",
    "prepare-bulk": "M2_GSE232911 M3_bulk P3_00",
    "fetch-genetics": "02 03 09a",
    "harmonize": "09b",
    "mr": "09c",
    "genetics": "04 10",
    "metabolism": "05 05b 25 27",
    "realign": "34 35 37",
    "wall": "wall_01 wall_02 wall_03 wall_06 wall_14 wall_15",
    "external": "wall_21 wall_22 wall_26 wall_23a wall_23",
    "qpcr": "07",
    "drug-records": "08 08b",
    "contacts": "46",
    "markers": "22 22b",
}


def setup(root):
    if any(c in str(root) for c in "\"'$\n\\'" + chr(96)):
        raise ValueError("Use a simple run directory name.")
    if root == HERE or HERE in root.parents:
        raise ValueError("Keep data outside the code checkout.")
    q = root / "AAA_Q1_multiomics"
    p = q / "P0_261226"
    prep = root / "reanalysis_GZMK"
    for b, dirs in [
        (q, "scripts data/genetics data/drug data/processed results results_realigned47472 figures pdb"),
        (p, "scripts data/external results/external figures logs"),
        (prep, "scripts data/processed data/raw results/M1 results/M2 results/M3 results/M6 results/M9"),
    ]:
        for z in dirs.split():
            (b / z).mkdir(parents=True, exist_ok=True)
    paths = {}
    for d in MODULE_DIRS:
        mod_dir = HERE / d
        if not mod_dir.is_dir():
            continue
        for src in sorted(mod_dir.iterdir()):
            if not src.is_file() or src.suffix not in {".R", ".py", ".sh"}:
                continue
            if d == "01_preprocessing" or src.name == "p2_common.py":
                folder, name = prep, src.name
            elif src.name.startswith("wall_"):
                folder, name = p, src.name[5:]
            else:
                folder, name = q, src.name
            dest = folder / "scripts" / name
            s = src.read_text(encoding="utf-8").replace("__AAA_ROOT__", str(root))
            if dest.exists() and dest.read_text(encoding="utf-8") != s:
                raise FileExistsError(f"{dest} differs. Use a fresh run directory.")
            if not dest.exists():
                dest.write_text(s, encoding="utf-8")
            if src.name in paths:
                raise ValueError(f"Duplicate script name across modules: {src.name}")
            paths[src.name] = dest
    # Sync the inputs required by the original single-cell and bulk loaders.
    for name in (
        "discovery_annot_fine.h5ad",
        "validation_counts.h5ad",
        "M9_discovery_correction_mask.csv.gz",
        "P3_bulk_cohorts.rds",
        "GSE232911_gene_matrix.rds",
        "msigdb_hallmark_human.csv.gz",
    ):
        source = prep / "data/processed" / name
        dest = q / "data/processed" / name
        if source.is_file() and not dest.exists():
            shutil.copyfile(source, dest)
    return paths


def run(root, paths, stage):
    q = root / "AAA_Q1_multiomics"
    for prefix in STAGES[stage].split():
        (f,) = [v for k, v in paths.items() if k.startswith(prefix + "_")]
        command = {".R": "Rscript", ".py": sys.executable, ".sh": "bash"}[f.suffix]
        print("Running", f.name, flush=True)
        subprocess.run([command, str(f)], cwd=f.parent.parent, check=True)
        if prefix == "08b":
            for file in (q / "data/drug/pdb").glob("*.pdb"):
                if not (q / "pdb" / file.name).exists():
                    shutil.copyfile(file, q / "pdb" / file.name)


def check(root, stage):
    q = root / "AAA_Q1_multiomics"

    def rows(p):
        with (q / p).open(newline="", encoding="utf-8-sig") as f:
            return list(csv.DictReader(f))

    if stage == "mr":
        r = rows("results/02_MR_731_immunophenotypes_FinnGenR12_AAA_rigorous.csv")
        assert len(r) == 561 and sum(int(x["nsnp"]) for x in r) == 1174
        assert sum(float(x["fdr_all"]) < 0.05 for x in r) == 4
        assert all(int(x["nsnp"]) == 1 for x in r if float(x["fdr_all"]) < 0.05)
    if stage == "genetics":
        r = rows("results/02_AAA_genetic_causal_genes_summary.csv")
        assert len(r) == 585 and sum(x["tier"].startswith("Tier1") for x in r) == 131
        assert sum(int(x["n_coloc_total"]) for x in r) == 2876
    if stage == "qpcr":
        assert len(rows("results/05_murine_qpcr_animal_stats_clean.csv")) == 7
    if stage == "wall":
        r = rows("P0_261226/results/Fig3_leave_one_gene_out.csv")
        assert sum(x["layer"] == "Interaction" for x in r) == 22
        vals = {
            x["axis"]: float(x["beta"])
            for x in rows("P0_261226/results/Fig3_score_composition.csv")
            if x["model"] == "flexible" and x["layer"] == "Interaction"
        }
        assert round(vals["LAM_Genetic_Axis"], 2) == -1.02 and round(vals["ECM_Proteolysis"], 2) == -0.69
    if stage == "contacts":
        r = [x for x in rows("results/06_structural_drug_target_complexes.csv") if x["n_pocket_residues_4A"]]
        assert len(r) == 7 and min(int(x["n_pocket_residues_4A"]) for x in r) == 14 and max(int(x["n_pocket_residues_4A"]) for x in r) == 22


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    ap.add_argument("stages", nargs="*", help=", ".join(STAGES))
    ap.add_argument("--check-only", action="store_true", help="Check already calculated outputs without fitting models.")
    args = ap.parse_args()
    root = args.directory.resolve()
    if not all(stage in STAGES for stage in args.stages):
        ap.error("Unknown stage. See --help.")
    paths = setup(root)
    print(f"{len(paths)} source files staged under {root}")
    for stage in args.stages:
        if not args.check_only:
            run(root, paths, stage)
        if stage.startswith("prepare-"):
            setup(root)
        check(root, stage)
        print(stage, "complete")

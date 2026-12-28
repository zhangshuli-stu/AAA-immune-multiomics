"""Assemble the study tree and run selected stages. No data are downloaded on setup."""
from pathlib import Path
import sys, argparse, re, shutil, subprocess, os, csv, math
HERE=Path(__file__).resolve().parent
STAGES={
 'prepare-discovery': 'prep__M1_01 prep__M1_02 prep__M1_03 prep__M9_08',
 'prepare-validation': 'prep__M6_01 prep__M6_02 prep__M6_03 prep__M9_00',
 'prepare-bulk': 'prep__M2_GSE232911 prep__M3_bulk prep__P3_00',
 'fetch-genetics': '02 03 09a',
 'harmonize': '09b',
 'mr': '09c',
 'genetics': '04 10',
 'metabolism': '05 05b 25 27',
 'realign': '34 35 37',
 'wall': 'wall__01 wall__02 wall__03 wall__06 wall__14 wall__15',
 'external': 'wall__21 wall__22 wall__26 wall__23a wall__23',
 'qpcr': '07',
 'drug-records': '08 08b',
 'contacts': '46',
 'markers': '22 22b',
}
def setup(root):
 if any(c in str(root) for c in "\"'$\n\\'"+chr(96)): raise ValueError("Use a simple run directory name.")
 if root==HERE or HERE in root.parents:raise ValueError('Keep data outside the code checkout.')
 q=root/'AAA_Q1_multiomics'; p=q/'P0_261226'; prep=root/'reanalysis_GZMK'
 for b,dirs in [(q,'scripts data/genetics data/drug data/processed results results_realigned47472 figures figures_CNS pdb'),(p,'scripts data/external results/external figures logs'),(prep,'scripts data/processed data/raw results/M1 results/M2 results/M3 results/M6 results/M9')]:
  for z in dirs.split():(b/z).mkdir(parents=True,exist_ok=True)
 paths={}
 for src in sorted(HERE.iterdir()):
  if src.suffix not in {'.R','.py','.sh'} or src.name=='workflow.py':continue
  folder,name=(prep,src.name[6:]) if src.name.startswith('prep__') else ((p,src.name[6:]) if src.name.startswith('wall__') else (q,src.name))
  dest=folder/'scripts'/name
  s=src.read_text().replace('__AAA_ROOT__',str(root))
  if dest.exists() and dest.read_text()!=s: raise FileExistsError(f'{dest} differs. Use a fresh run directory.')
  if not dest.exists():dest.write_text(s)
  paths[src.name]=dest
 # Sync the inputs required by the original single-cell and bulk loaders.
 for name in ("discovery_annot_fine.h5ad","validation_counts.h5ad","M9_discovery_correction_mask.csv.gz","P3_bulk_cohorts.rds","GSE232911_gene_matrix.rds","msigdb_hallmark_human.csv.gz"):
  source=prep/'data/processed'/name;dest=q/'data/processed'/name
  if source.is_file() and not dest.exists():shutil.copyfile(source,dest)
 return paths
def run(root,paths,stage):
 q=root/'AAA_Q1_multiomics'
 for prefix in STAGES[stage].split():
  f,=[v for k,v in paths.items() if k.startswith(prefix+'_')]
  command={'.R':'Rscript','.py':sys.executable,'.sh':'bash'}[f.suffix]
  print('Running',f.name,flush=True)
  subprocess.run([command,str(f)],cwd=f.parent.parent,check=True)
  if prefix=='08b':
   for file in (q/'data/drug/pdb').glob('*.pdb'):
    if not (q/'pdb'/file.name).exists():shutil.copyfile(file,q/'pdb'/file.name)
def check(root,stage):
 q=root/'AAA_Q1_multiomics'
 def rows(p):
  with (q/p).open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
 if stage=='mr':
  r=rows('results/02_MR_731_immunophenotypes_FinnGenR12_AAA_rigorous.csv')
  assert len(r)==561 and sum(int(x['nsnp']) for x in r)==1174
  assert sum(float(x['fdr_all'])<.05 for x in r)==4
  assert all(int(x['nsnp'])==1 for x in r if float(x['fdr_all'])<.05)
 if stage=='genetics':
  r=rows('results/02_AAA_genetic_causal_genes_summary.csv')
  assert len(r)==585 and sum(x['tier'].startswith('Tier1') for x in r)==131
  assert sum(int(x['n_coloc_total']) for x in r)==2876
 if stage=='qpcr':
  assert len(rows('results/05_murine_qpcr_animal_stats_clean.csv'))==7
 if stage=='wall':
  r=rows('P0_261226/results/Fig3_leave_one_gene_out.csv')
  assert sum(x['layer']=='Interaction' for x in r)==22
  vals={x['axis']:float(x['beta']) for x in rows('P0_261226/results/Fig3_score_composition.csv') if x['model']=='flexible' and x['layer']=='Interaction'}
  assert round(vals['LAM_Genetic_Axis'],2)==-1.02 and round(vals['ECM_Proteolysis'],2)==-.69
 if stage=='contacts':
  r=[x for x in rows('results/06_structural_drug_target_complexes.csv') if x['n_pocket_residues_4A']]
  assert len(r)==7 and min(int(x['n_pocket_residues_4A']) for x in r)==14 and max(int(x['n_pocket_residues_4A']) for x in r)==22
if __name__=='__main__':
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('directory',type=Path);ap.add_argument('stages',nargs='*',help=', '.join(STAGES))
 ap.add_argument('--check-only',action='store_true',help='Check already calculated outputs without fitting models.')
 args=ap.parse_args();root=args.directory.resolve()
 if not all(stage in STAGES for stage in args.stages):ap.error('Unknown stage. See --help.')
 paths=setup(root)
 print(f'{len(paths)} source files staged under {root}')
 for stage in args.stages:
  if not args.check_only:run(root,paths,stage)
  if stage.startswith('prepare-'):setup(root)
  check(root,stage)
  print(stage,'complete')


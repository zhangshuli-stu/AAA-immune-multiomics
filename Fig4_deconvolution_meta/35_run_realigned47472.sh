#!/bin/bash
# 35_run_realigned47472.sh — re-runs the bulk analyses (scripts 06, 06b, 06c, 29, 31) on the re-aligned GSE47472 matrix (script 34).
# The original scripts are read, only their input matrix and output folder are replaced; results/ is not touched.
set -e
P="__AAA_ROOT__/AAA_Q1_multiomics"; R="$P/results_realigned47472"; T="$R/_scripts"; mkdir -p "$T"; cd "$P"
cp results/02_AAA_genetic_causal_genes_summary.csv "$R/"
export R T
python3 - <<'PY'
import os,re
R,T=os.environ['R'],os.environ['T']; S='scripts/'
rd=lambda f:open(S+f,encoding='utf-8').read()
BULK='file.path(PROC, "P3_bulk_cohorts.rds")'; NEW='"%s/P3_bulk_cohorts_realigned47472.rds"'%R
ld=re.compile(r'(source\("[^"]*00_sc_loader\.R"\))')
def loader(s):
    s,n=ld.subn(lambda m:m.group(1)+'; RES <- "%s"'%R,s); assert n==1; assert s.count(BULK)>=1; return s.replace(BULK,NEW)
s=loader(rd('06_deconvolution_meta_and_ml_shap.R')); open(T+'/06_full.R','w').write(s)
k='fwrite(deconv_all, file.path(RES, "04_bulk_deconvolution_5cohorts.csv"))'; open(T+'/06_deconv.R','w').write(s[:s.index(k)+len(k)]+'\n')
for f in ('06b_meta_and_ml_shap.R','06c_elasticnet_shap_and_roc_data.R'): open(T+'/'+f,'w').write(loader(rd(f)))
s=rd('29_deconv_quality_meta_robustness.R'); a='"__AAA_ROOT__/AAA_Q1_multiomics/scripts/06_deconvolution_meta_and_ml_shap.R"'; b='RES2 <- "__AAA_ROOT__/AAA_Q1_multiomics/results"'
assert s.count(a)==1 and s.count(b)==1; open(T+'/29.R','w').write(s.replace(a,'"%s/06_full.R"'%T).replace(b,'RES2 <- "%s"'%R))
s=rd('31_ml_robustness.R'); a='file.path(PROJ, "AAA_Q1_multiomics/results")'; b='file.path(PROJ, "reanalysis_GZMK/data/processed/P3_bulk_cohorts.rds")'
assert s.count(a)==1 and s.count(b)==1; open(T+'/31.R','w').write(s.replace(a,'"%s"'%R).replace(b,NEW))
PY
Rscript "$T/06_deconv.R" > "$R/log_06.txt" 2>&1
( Rscript "$T/29.R" > "$R/log_29.txt" 2>&1 ) & p1=$!
Rscript "$T/06b_meta_and_ml_shap.R" > "$R/log_06b.txt" 2>&1; Rscript "$T/06c_elasticnet_shap_and_roc_data.R" > "$R/log_06c.txt" 2>&1; Rscript "$T/31.R" > "$R/log_31.txt" 2>&1
wait $p1; echo ALLDONE

# Genetic susceptibility and immune remodeling in abdominal aortic aneurysm

Analysis and plotting code for *The Cellular Architecture of Genetic Susceptibility and Immune Remodeling in Abdominal Aortic Aneurysm*. This repository contains analysis scripts, figure scripts, workflow instructions, and an input inventory. Participant-level matrices, unpublished animal measurements, and manuscript files are excluded.

## Repository structure

Scripts are organized by shared utilities, cohort preprocessing, and manuscript figure modules:

```text
.
├── workflow.py                      # Staging and stage-wise workflow runner
├── INPUTS.tsv                       # Public dataset and local input inventory
├── requirements.txt                 # Python package dependencies
├── R-packages.txt                   # R package dependencies
├── 00_common/                       # Shared single-cell/bulk loader, Python helpers, and plotting theme
├── 01_preprocessing/                # Discovery/validation scRNA-seq and bulk cohort preparation
├── Fig1_genetics_MR/                # Open Targets/GWAS genetics, two-sample MR, and Fig. 1 plots
├── Fig2_scRNA_scDRS/                # Dual-cohort scDRS enrichment, markers, and Fig. 2 plots
├── Fig3_immunometabolism_wall/      # Immunometabolism, GSE232911 wall-layer models, and Fig. 3 plots
├── Fig4_deconvolution_meta/         # GSE47472 realignment, nu-SVR deconvolution, meta-analysis, and Fig. 4 plots
├── Fig5_classifier_validation/      # ML classifiers/SHAP, composition-adjusted genes, external cohorts, murine qPCR, and Fig. 5 plots
├── Fig6_druggability_structure/     # Drug-target prioritization, PDB contact recount, and Fig. 6 plots
└── Supplementary/                   # Supplementary Figs. S1–S7 and S9–S10 plotting scripts
```

## Reconstruct the analysis tree

Use a new working directory outside this checkout. The launcher installs all source files into their runtime directories and expands the path token (`__AAA_ROOT__`) in each script. Do not execute the unexpanded templates directly.

```bash
python3 workflow.py ../aaa-run
python3 workflow.py --help
```

The first command creates directories and stages the scripts without downloading data. Place the required inputs listed in `INPUTS.tsv` inside that tree. A stage can be run independently once its upstream inputs are present. Analyses write outputs in the run directory; use a fresh run directory when changing inputs or code.

## Inputs and dependencies

- Python 3 with the packages in `requirements.txt`, R with the packages in `R-packages.txt`, Bash, `curl`, and `gzip`. The package lists describe dependencies rather than a frozen computing environment. Some single-cell workflows are memory intensive. For live database downloads, verify that upstream schemas and study releases have not changed.
- `INPUTS.tsv` lists required public files and local input conventions relative to the run directory. Use NCBI GEO series and sample records to retrieve the named matrices and preserve the original compressed filenames. Do not combine donors across cohorts by summing study sample sizes.
- The genetic resources are Open Targets, GWAS Catalog, and FinnGen R12 (`I9_ABAORTANEUR`). Immune traits span `GCST90001391` through `GCST90002121`. The AAA studies are `GCST90432152`, `GCST90475994`, `GCST90399673`, and FinnGen R12. Each release is analyzed separately.
- Supply the Hallmark gene sets according to the applicable MSigDB distribution terms. The mouse qPCR stage requires a separate institutional data file and can be skipped for human analyses. Its input has one metadata row followed by a header, two ID columns, `18S`, and the seven measured genes `Gzmk`, `Gzma`, `Ccl5`, `Ccl4`, `Txk`, `Cemip2`, and `Fam46c`.
- `GSE205071` is an ancillary input for the legacy bulk-cache builder and does not enter the four-cohort case–control meta-analysis. The ascending aortic controls of `GSE202267` are analyzed separately. Wall-level comparisons use dissection data from `GSE232911` and do not constitute spatial validation.

## Execution order

```bash
python3 workflow.py ../aaa-run prepare-discovery prepare-validation prepare-bulk
python3 workflow.py ../aaa-run fetch-genetics harmonize mr
python3 workflow.py ../aaa-run genetics metabolism
python3 workflow.py ../aaa-run realign wall external
python3 workflow.py ../aaa-run qpcr
python3 workflow.py ../aaa-run drug-records contacts
python3 workflow.py ../aaa-run markers
```

The preparation steps can be bypassed by placing the processed H5AD files, donor correction mask, bulk matrices, and Hallmark file in `reanalysis_GZMK/data/processed`; setup copies missing inputs into `AAA_Q1_multiomics/data/processed`. Raw bulk probe files and `GPL10558` are still needed for `GSE47472` realignment, and raw single-cell counts are required to recover `MMP12`. Clinical data and historical GWAS snapshots are not distributed here.

## Manuscript figure-to-code map

| Manuscript | Module directory | Analysis & plotting scripts |
| --- | --- | --- |
| Shared utilities & preprocessing | `00_common/`, `01_preprocessing/` | `00_sc_loader.R`, `15_plot_theme.R`, `p2_common.py`; `M1_*`, `M6_*`, `M9_*`, `M2_*`, `M3_*`, `P3_00_*` |
| Fig. 1, Fig. S1–S2, Tables S1–S2 | `Fig1_genetics_MR/` | Analysis: `02`, `03`, `04`, `09a–09c`. Plotting: `plot_fig1.R` |
| Fig. 2, Fig. S4, S9–S10 | `Fig2_scRNA_scDRS/` | Analysis: `10`, `22`, `22b`. Plotting: `plot_fig2.R` (and `Supplementary/plot_figS9_S10_scRNA.R`) |
| Fig. 3, Fig. S5–S6, Table S3 | `Fig3_immunometabolism_wall/` | Analysis: `05`, `05b`, `25`, `27`, `wall_01`, `wall_02`, `wall_14`, `wall_15`. Plotting: `plot_fig3_panels.R`, `plot_fig3d_schematic.R`, `plot_fig3gh_layers.R` |
| Fig. 4, Fig. S7, Table S4 | `Fig4_deconvolution_meta/` | Analysis: `34`, `35` (invoking `06`, `06b`, `06c`, `29`, `31` on realigned `GSE47472`; 8 controls overlap `GSE57691`). Plotting: `plot_fig4.R` |
| Fig. 5, Fig. S8, Tables S5–S6 | `Fig5_classifier_validation/` | Analysis: `37`, `07`, `wall_03`, `wall_06`, `wall_21–26`. Plotting: `plot_fig5_candidate_genes.R`, `plot_fig5_ml_and_figS8.R`, `plot_fig5f_murine_qpcr.R` |
| Fig. 6, Table S7 | `Fig6_druggability_structure/` | Analysis: `08`, `08b`, `46` (final heavy-atom contact counts; `5D2B`/`5ZA9` contain research analogs; `8J6F` antibody complex excluded from distance counts). Plotting: `plot_fig6.R`, `plot_fig6e_binding_modes.py` |
| Supplementary Figs. S1–S10 | `Supplementary/` | `plot_figS1_to_S7.R`, `plot_figS9_S10_scRNA.R` (Fig. S8 is generated by `Fig5_classifier_validation/plot_fig5_ml_and_figS8.R`) |

The principal output folders under the run directory are `AAA_Q1_multiomics/results`, `AAA_Q1_multiomics/results_realigned47472`, `AAA_Q1_multiomics/P0_261226/results`, and `AAA_Q1_multiomics/figures`. The shared theme helper (`15_plot_theme.R`) automatically prioritizes `results_realigned47472` over `results` whenever realigned outputs exist.

## Verification scope

```bash
python3 workflow.py ../aaa-run mr genetics wall contacts qpcr --check-only
```

These checks validate the analysis snapshot, including 561 immune phenotypes, 1,174 instrument–phenotype pairs, 131 Tier-1 genes, and 2,876 high-posterior colocalizations. A newer upstream data release may produce different counts. The full live-download and raw-data workflow has not been re-run end to end; MR, animal-level qPCR, structure recount, wall analyses, and external tissue checks were tested using archived upstream data. No experimental data are included in this repository.

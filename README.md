# Genetic susceptibility and immune remodeling in abdominal aortic aneurysm

Analysis code for *The Cellular Architecture of Genetic Susceptibility and Immune Remodeling in Abdominal Aortic Aneurysm*. This repository contains code, workflow instructions and an input inventory. Participant-level matrices, unpublished animal measurements and manuscript files are excluded.

## Reconstruct the analysis tree

Use a new working directory outside this checkout. The launcher installs the source files into their original relative directories, expanding the path token in each script. This preserves scripts that read portions of other scripts. Do not execute the unexpanded templates directly.

```bash
python3 workflow.py ../aaa-run
python3 workflow.py --help
```

The first command creates directories only and stages the code. Place the listed inputs in that tree. The prefixes `prep__` and `wall__` identify preparation and wall-layer modules. A stage can be run on its own when its upstream inputs are already present. Analyses write outputs in the run directory. Use a fresh run directory to change inputs or code. The scripts can reuse existing caches.

## Inputs and dependencies

- Python 3 with the packages in `requirements.txt`, R with the packages in `R-packages.txt`, Bash, curl and gzip. The package lists describe dependencies, not a frozen computing environment. Some single-cell workflows are memory intensive. For current database downloads check that the upstream schema and study release have not changed.
- `INPUTS.tsv` lists required public files and local input conventions relative to the run directory. Use NCBI GEO series and sample records to retrieve the named matrices. Keep the original compressed filenames. Do not combine donors across cohorts by summing study sample sizes.
- The genetic resources are Open Targets, GWAS Catalog and FinnGen R12 (I9_ABAORTANEUR). Immune traits span GCST90001391 through GCST90002121. The AAA studies are GCST90432152, GCST90475994, GCST90399673 and FinnGen R12. The analysis uses evidence from each release separately.
- Supply the Hallmark gene sets according to the applicable MSigDB distribution terms. The mouse qPCR stage needs a separate institutional data file and can be skipped for the human analyses. Its input has one metadata row followed by a header, two ID columns, 18S and the seven measured genes Gzmk, Gzma, Ccl5, Ccl4, Txk, Cemip2 and Fam46c.
- GSE205071 is an ancillary input for the legacy bulk-cache builder. It does not enter the four-cohort case–control meta-analysis. The ascending aortic controls of GSE202267 are analyzed separately. The wall-level comparisons use dissection data from GSE232911. They do not constitute spatial validation.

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

The preparation steps can be bypassed by providing the processed H5AD files, donor correction mask, bulk matrices and Hallmark file listed in the loader. Keep these in `reanalysis_GZMK/data/processed`. Setup copies missing inputs into `AAA_Q1_multiomics/data/processed`. Raw bulk probe files and GPL10558 are still needed for realignment. Raw single-cell counts are needed to recover MMP12. The clinical data and historical GWAS files are not distributed here. Public downloads can differ from the analysis snapshot.

| Manuscript | Scripts and outputs |
| --- | --- |
| Fig. 1, Fig. S1, Tables S1-S2 | 02–04 and 09a–09c. Gene classification, harmonized instrument estimates, MR and FinnGen gene scores. |
| Fig. 2 and Fig. S2 | Preparation modules, 00, 04, 10, 22 and 22b. Donor-aware annotation, disease relevance and expression specificity. |
| Fig. 3, Fig. S3 and Table S3 | 05, 05b, 25, 27 and wall modules 01, 02, 14 and 15. Shared-gene exclusions, within-donor analyses, composition adjustment and gene omissions. |
| Fig. 4, Fig. S4 and Table S4 | 34–36, with 35 invoking 06, 06b, 06c, 29 and 31. Use the realigned GSE47472 results. Eight controls overlap GSE57691. |
| Fig. 5, Fig. S5, Tables S5-S6 | 37, wall modules 03, 06 and 21–26, 07 and the classifier scripts above. Separate human external and murine analyses. |
| Fig. 6 and Table S7 | 08, 08b and 46. Use 46 for the final heavy-atom contact counts. 5D2B and 5ZA9 contain research analogs. The 8J6F antibody complex is excluded from distance counts. |

The principal result folders are `AAA_Q1_multiomics/results`, `AAA_Q1_multiomics/results_realigned47472` and `AAA_Q1_multiomics/P0_261226/results`. The additional plotting scripts retain historical panel names. Some early plots represent intermediate versions. The final figure layouts were assembled separately in PowerPoint. Use 36 with arguments 4, 7 or 5 for the corresponding realigned panels, 38/38b and 45 for the final candidate and mouse panels, 49 for the layer interactions and 47 for the ligand panels. Figure composition and Word/Excel formatting are separate from the statistical analyses.

## Verification scope

```bash
python3 workflow.py ../aaa-run mr genetics wall contacts qpcr --check-only
```

These checks test the analysis snapshot, including 561 immune phenotypes, 1,174 instrument–phenotype pairs, 131 Tier-1 genes and 2,876 high-posterior colocalizations. A new data release may produce different counts. The full live-download and raw-data workflow has not been re-run end to end. The MR, animal-level qPCR, structure recount, wall analyses and external tissue checks were tested using archived upstream data. No experimental data are included in the repository.

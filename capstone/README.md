# Capstone: the Part I colon-cancer signature measures tissue composition

BIOT 6900 capstone, Option 1 (Precision Medicine Biomarker Discovery Pipeline).
Drashti Bharat Bhanushali. Disease: colon adenocarcinoma (TCGA-COAD).

## The question

My Part I signature is 15 genes that are lower in tumour than in normal colon. In Module 12 it did not predict survival in 455 TCGA-COAD patients (log-rank p = 0.1024, risk groups out of order). I asked what it measures instead, and whether a gene set derived directly from survival does any better.

All inputs are real patient or reference data. Nothing here is synthetic.

## What I found

1. The signature tracks stromal content: Spearman rho = -0.76 with the ESTIMATE stromal score. COLEC12 (0.86) and MRGPRF (0.82) drive it. CA2 does not (0.09).
2. Diagnostic and prognostic genes do not overlap. The 12 testable genes have a median Cox rank of 9,315 of 18,601, against 9,301 expected by chance.
3. Stromal content does not explain the survival result either. It is not prognostic here (HR 1.07, p = 0.51), and adding it barely moves the signature.
4. Adjusted for age and stage, the signature, stromal score and immune score are all non-prognostic. Stage (HR 2.05 per level, p = 1.2e-9) and age (HR 1.47 per 10 years, p = 2.7e-5) carry the prognostic information.
5. Against 1,000 random 15-gene sets, my signature sits at the 9.6th percentile. About one random set in ten does as well.
6. A 50-gene risk score built in half the cohort does not validate in the other half: c-index 0.78 falls to 0.55.
7. Marker scoring assigns 9 of the 15 genes to a cell type: five to smooth muscle, one to B cells, one to macrophages and two to epithelium. None of the 20 top prognostic genes resolves to a single cell type.

## Running it

```bash
python3.11 -m venv .venv && source .venv/bin/activate
pip install -r capstone/requirements.txt
cd capstone/scripts
python 01_build_matrix.py    # then 02 through 12 in order
```

The twelve steps run in a little over two minutes on a laptop. Seed 42 throughout. Each script writes a log to `results/` with every number it prints.

| Step | Script | Produces |
|---|---|---|
| 01 | `01_build_matrix.py` | the tumour-only expression matrix, 455 patients by 18,601 genes |
| 02 | `02_cox_univariate.py` | Cox regression per gene, FDR corrected, and the top-100 prognostic set |
| 03 | `03_p1_formal.py` | the rank and Mann-Whitney test of the 15 genes |
| 04 | `04_estimate.py` | ESTIMATE stromal and immune scores, checked against MD Anderson |
| 05 | `05_signature_purity.py` | the signature score and its correlation with composition |
| 06 | `06_cox_purity.py` | four Cox models: stromal, immune, signature, signature plus stromal |
| 07 | `07_tractability.py` | tractability priors for both gene sets |
| 08 | `08_knowledge_graph.py` | the extended knowledge graph and compartment assignment |
| 09 | `09_risk_score.py` | the split-half risk score and its calibration |
| 10 | `10_stage_adjusted.py` | models adjusted for age and stage |
| 11 | `11_random_signature_null.py` | 1,000 random signatures as a null distribution |
| 12 | `12_celltype_markers.py` | marker-based cell-type scoring |

Two helpers are not numbered. `estimate_ssgsea.py` is my Python port of the ESTIMATE scoring function. `calibration.py` holds the calibration function from my Module 6 CRC notebook, with a Kaplan-Meier adaptation for censored data.

## Checking my own numbers

I wrote `audit/independent_checks.py` after finishing the analysis, because most of my conclusions rest on a handful of numbers and I wanted them confirmed by code that shares nothing with the scripts that produced them. It imports nothing from `scripts/`. It has its own implementation of the ESTIMATE scoring, the log-rank test and Harrell's c-index, and it recomputes three values:

- Spearman of the signature with the stromal score: -0.759
- three-group log-rank p: 0.1024
- half-B c-index: 0.552

Run it from the repository root with `python capstone/audit/independent_checks.py .`. It needs `analysis_matrix.parquet` from step 1.

Writing it caught one thing. My half-B c-index depends on how tied survival times with a censored patient are counted: lifelines includes those pairs and gives 0.552, excluding them gives 0.553. The script reports both. A separate trace of every number in the report caught the other, which is that c-index direction needs stating, so the README and the report distinguish the pre-specified 0.487 from lifelines' model concordance of 0.513.

I also validated my ESTIMATE port against the R package's own example data. The maximum difference is 8.6e-12, recorded in `results/estimate_ssgsea_validation.log`.

## Folders

- `scripts/` the twelve steps plus the two helpers
- `data/` the ESTIMATE gene sets, the MD Anderson scores and the PanglaoDB marker lists, each with its source in the file header
- `results/` every CSV and log the scripts write
- `figures/` eight figures at 300 dpi
- `audit/` the independent check script
- `MODULE_INVENTORY.md` my survey of modules 1 to 12
- `Capstone_Report.pdf` the written report

## What a fresh clone cannot run

Three steps run from a clean clone: 03, 06 and 10, which read committed results.

Step 01 needs the raw TCGA matrix and the probemap. They are 135 MB and over GitHub's file size limit, so they are gitignored. `modules/module2/prepare_coad_data.py` downloads them. Steps 02, 04, 05, 08, 09, 11 and 12 all read what step 01 builds, so they fail without it.

Step 07 needs the ESM C protein embeddings. They came in the Module 3 Canvas data pack and are course material, so I have not put them in a public repository. Unzip `modules/module3/BIOT6900_Module3_DataPack.zip` into `shared/module3_pack/` to restore them.

I tested this by hand on 2026-12-16 with a fresh clone and a new environment, before step 12 existed, so the test covered steps 01 to 11. With both missing inputs restored, all eleven ran and the outputs were identical apart from runtime lines. Step 12 reads the same parquet as the others, so it would fail from a clean clone for the same reason. I have not tested that.

## Limitations

- One cohort, TCGA-COAD, with no external validation.
- 102 events in 455 patients. Only 5 genes pass FDR 0.05 in the whole transcriptome.
- The cohort file has no sex column, so the adjusted models use age and stage only.
- 45 of the 61 Module 7 knowledge graph edges were entered by hand rather than queried. The figure caption says so.
- Compartment labels come from ESTIMATE correlations, which cannot produce a neural label, so that compartment is empty.
- The cell-type marker lists are pan-tissue from PanglaoDB, not colon-specific. The CellMarker 2.0 download returned an error page.
- DES, HSPB6, CR2 and ENO3 are themselves in the marker lists they score against, so those correlations are partly circular.
- The epithelium marker score correlates 0.40 with the immune score, so it is not a clean epithelial readout, and the CA2 and B3GALT5 calls rest on it.
- My ESTIMATE port agrees with the R package to 8.6e-12 on its example data. That data is not in the repository.
- I infer that Module 12 averaged duplicate aliquots, because my averaged values match its cohort file to 4.44e-16. I did not confirm it from its code.
- I compiled `MODULE_INVENTORY.md` by reading the module files and spot-checked it rather than verifying every line.

# Capstone: tumour biology or tissue composition in the Part I colon-cancer signature

BIOT 6900 capstone, Option 1 (Precision Medicine Biomarker Discovery Pipeline). Drashti Bharat Bhanushali.
Disease: colon adenocarcinoma (TCGA-COAD).

## Question

The Part I signature is 15 genes that are lower in tumour than in normal colon. In Module 12 it did not predict survival in 455 TCGA-COAD tumours: log-rank p = 0.1024, with the risk groups out of order. I asked whether it mostly measures how much normal stroma, smooth muscle and immune tissue each sample contains, rather than tumour biology. I also asked whether a prognostic gene set derived directly from survival does any better.

## Data

Every input is real patient or reference data. I used no synthetic or simulated data anywhere in `capstone/`.

| Input | Source | In the repository? |
|---|---|---|
| TCGA-COAD STAR expression, log2(TPM+1), 60,660 genes × 514 samples (`shared/module2_omics/raw/TCGA-COAD.star_tpm.tsv.gz`, 135 MB) | UCSC Xena GDC hub, downloaded in Module 2 | No. Gitignored because it is too large for GitHub. `modules/module2/prepare_coad_data.py` rebuilds it. |
| Ensembl→symbol map (`shared/module2_omics/raw/gencode.v36.probemap`) | UCSC Xena GDC hub | No. Gitignored, same folder. |
| Survival cohort, 455 patients, 102 deaths (`modules/module12/data/cohort.csv`) | GDC API, built in Module 12 | Yes |
| ESTIMATE stromal/immune gene sets, 141 + 141 genes (`capstone/data/estimate_signatures/`) | ESTIMATE R package v1.0.13, R-Forge (Yoshihara et al., *Nat Commun* 2013) | Yes |
| Precomputed TCGA colorectal ESTIMATE scores (`capstone/data/estimate_mdanderson/`) | MD Anderson ESTIMATE site | Yes |
| ESM C 300M protein embeddings (`shared/module3_pack/*_emb_*.npy`) | Module 3 Canvas data pack, precomputed by the course (ESM C, not ESM-2) | No. Gitignored. Restore them by unzipping `modules/module3/BIOT6900_Module3_DataPack.zip` (also gitignored) into `shared/module3_pack/`. |
| Module 3 panel/proteome tables (`shared/module3_pack/panel.tsv`, `proteome.tsv`, `manifest.json`) | Same data pack | Yes |
| Module 7 knowledge graph (`modules/module 7/nodes.csv`, `edges.csv`) | Module 7. Most edges were entered by hand: see `results/kg_provenance.md` | Yes |

`capstone/data/analysis_matrix.parquet` (82 MB) is gitignored. `01_build_matrix.py` rebuilds it from the raw TCGA matrix in about 5 seconds.

## Running the scripts

```bash
conda create -n capstone python=3.11 && conda activate capstone   # or python3.11 -m venv
pip install -r capstone/requirements.txt
cd capstone/scripts
python 01_build_matrix.py      # then 02, 03 ... 12 in order
```

Run the scripts from `capstone/scripts/` in this order. I timed them on an 8-core laptop.

| Step | Script | Time | Produces |
|---|---|---|---|
| 1 | `01_build_matrix.py` | 5 s | `data/analysis_matrix.parquet` (455 tumours × 18,601 genes + time, event); `results/01_build_matrix.log` |
| 2 | `02_cox_univariate.py` | 50 s | `results/cox_univariate.csv` (univariate Cox for every gene, BH FDR); `results/prognostic_set.txt` (top 100) |
| 3 | `03_p1_formal.py` | 1 s | P1 test: rank and Mann-Whitney of the 15 genes in the Cox ranking |
| 4 | `04_estimate.py` | 3 s | `results/estimate_scores.csv` (stromal, immune, ESTIMATE per patient); check against MD Anderson |
| 5 | `05_signature_purity.py` | 2 s | `results/signature_scores.csv`, `results/p2b_per_gene.csv`; `figures/signature_vs_{stromal,immune}.png` |
| 6 | `06_cox_purity.py` | 1 s | `results/cox_purity_models.csv` (P3: four Cox models) |
| 7 | `07_tractability.py` | 2 s | `results/tractability_scores.csv`; `figures/tractability_p_sm.png` |
| 8 | `08_knowledge_graph.py` | 2 s | `results/kg_extended_{nodes,edges}.csv`; `figures/knowledge_graph_compartments.png` |
| 9 | `09_risk_score.py` | 45 s | `results/risk_score_{genes,halfB}.csv`; `figures/riskscore_{km,calibration}_halfB.png` |
| 10 | `10_stage_adjusted.py` | 2 s | `results/stage_adjusted_models.csv` |
| 11 | `11_random_signature_null.py` | 8 s | `results/random_signature_null.csv`; `figures/random_signature_null_logrank.png` |
| 12 | `12_celltype_markers.py` | 10 s | `results/celltype_scores.csv`, `results/celltype_gene_correlations.csv`; `figures/celltype_marker_heatmap.png` |

Every script writes a matching `results/NN_*.log` with all the numbers it prints. All random steps use seed 42. Reruns give the same numbers and CSVs. Only the runtime lines in the 02, 09 and 11 logs change between runs, for example "18601 fits in 51 s".

I checked my ESTIMATE port against the R package's example data. Run on that data, `scripts/estimate_ssgsea.py` writes `results/estimate_ssgsea_validation.log`. The maximum difference from the R package's own output is 8.6e-12. The example data is not in the repository. It is in `inst/extdata` of the R-Forge tarball `estimate_1.0.13.tar.gz`, and the script takes that path as its argument.

## Files

| File | What it does |
|---|---|
| `README.md` | This file |
| `requirements.txt` | Pinned packages imported by the scripts |
| `MODULE_INVENTORY.md` | Read-only survey of modules 1–12: files, outputs, reusable assets, contradictions |
| `scripts/01_build_matrix.py` | Maps Ensembl IDs to symbols and keeps primary tumours. Matches the cohort by 12-character barcode and averages duplicate aliquots. Filters to genes with TPM > 1 in ≥ 25% of tumours. The averaged values match Module 12's `cohort.csv` to 4.44e-16, so I infer that Module 12 averaged too. I did not confirm this from its code. |
| `scripts/02_cox_univariate.py` | Univariate Cox per gene (z-scored), BH FDR, top-100 prognostic set, overlap with the 15 |
| `scripts/03_p1_formal.py` | Median Cox rank and Mann-Whitney of the 15 genes; detection rates of the 3 filtered genes |
| `scripts/estimate_ssgsea.py` | Line-by-line Python port of ESTIMATE's `estimateScore()`. Run directly with the R package's `inst/extdata` path, it checks itself against the package's example output and writes `results/estimate_ssgsea_validation.log`. |
| `scripts/04_estimate.py` | ESTIMATE stromal/immune scores on the tumour matrix; Spearman against MD Anderson's precomputed scores |
| `scripts/05_signature_purity.py` | Rebuilds the Module 12 score from `cohort.csv` and stops if the tertiles don't match. Correlates the score with ESTIMATE. Finds per-gene and sub-score drivers. |
| `scripts/06_cox_purity.py` | Cox: stromal, immune, signature, signature + stromal |
| `scripts/07_tractability.py` | Module 3 tractability prior on ESM C embeddings, after first reproducing Module 3's AUROC 0.751; diagnostic vs prognostic genes |
| `scripts/08_knowledge_graph.py` | Rebuilds the Module 7 graph in NetworkX (checks 54/61, KRAS 0.0377). Counts data-backed edges from the `edges.csv` source labels (16 of 61). Adds the gene sets and data-derived compartment edges. Runs PageRank and prints tied nodes as one group: 10 genes tie at 0.0106 for ranks 5–14. Finds communities. |
| `scripts/calibration.py` | `calibration_points()` copied verbatim from Module 6, plus a Kaplan-Meier adaptation for censored survival |
| `scripts/09_risk_score.py` | Split-sample top-50 Cox risk score built in half A, tested in half B, with 36-month calibration |
| `scripts/10_stage_adjusted.py` | Stage- and age-adjusted Cox models (complete cases) |
| `scripts/11_random_signature_null.py` | 1,000 random 15-gene signatures scored by the Module 12 rule: null distribution of log-rank p and c-index |
| `scripts/12_celltype_markers.py` | Marker-based cell-type scoring, not deconvolution: no reference signature matrix is fitted. Scores each tumour for seven cell types with the ESTIMATE ssGSEA port. Stops unless fibroblast and smooth-muscle scores rise with stromal score, and T-cell and B-cell scores with immune score. Correlates the 15 diagnostic and top-20 prognostic genes with each score and compares the result with the section 7 compartments, which it does not change. |
| `data/estimate_signatures/{stromal,immune}_signature.txt` | ESTIMATE gene sets with source header |
| `data/estimate_mdanderson/colorectal_adenocarcinoma_RNAseqV2.txt` | MD Anderson precomputed ESTIMATE scores, with source header |
| `data/celltype_markers/*.txt` | Seven PanglaoDB human marker lists (fibroblasts, smooth muscle, endothelium, macrophages, T cells, B cells, epithelium), with source header |
| `data/analysis_matrix.parquet` | Generated by step 1; gitignored |
| `results/*.log` | Full printed output of each script |
| `results/estimate_ssgsea_validation.log` | ESTIMATE port vs the R package's example output (max difference 8.6e-12) |
| `audit/independent_checks.py` | Standalone re-computation of three headline numbers (see "Independent checks" below) |
| `results/cox_univariate.csv` | Every gene: coef, HR, 95% CI, p, FDR, rank |
| `results/prognostic_set.txt` | Top 100 genes by Cox p |
| `results/estimate_scores.csv` | Stromal, immune and ESTIMATE score per patient |
| `results/signature_scores.csv` | Per patient: time, event, signature, sub-scores, prognostic mean z, ESTIMATE scores |
| `results/p2b_per_gene.csv` | Spearman of each of the 15 genes with stromal score |
| `results/cox_purity_models.csv` | The four P3 Cox models |
| `results/tractability_scores.csv` | p_sm and p_ab for the 15 and the mapped prognostic genes |
| `results/kg_provenance.md` | Where each Module 7 edge type came from (MIXED, mostly illustrative) |
| `results/kg_extended_{nodes,edges}.csv` | Extended knowledge graph |
| `results/risk_score_genes.csv` | The 50 half-A genes with coefficients and A-half standardisation |
| `results/risk_score_halfB.csv` | Half-B patients: risk score, tertile, predicted 36-month risk, reference scores |
| `results/stage_adjusted_models.csv` | The five adjusted models |
| `results/random_signature_null.csv` | 1,000 random sets: genes, log-rank p, c-index |
| `results/celltype_scores.csv` | Seven cell-type marker scores per patient |
| `results/celltype_gene_correlations.csv` | Each of the 35 genes against each cell-type score: Spearman rho and p, strongest association, call, section 7 compartment, agreement |
| `figures/*.png` | Eight 300 dpi figures listed in the run table |

## Results

1. The signature tracks stromal content. Its Spearman ρ with ESTIMATE stromal score is −0.76 (p = 1.5e-86, n = 455). With immune score it is −0.55. The strongest drivers are COLEC12 (ρ 0.86) and MRGPRF (0.82). CA2 is not a driver (0.09).
2. Diagnostic and prognostic genes do not overlap. 0 of 15 are in the top-100 prognostic set. The 12 testable genes have a median Cox rank of 9,315 of 18,601 (chance 9,301; Mann-Whitney p = 0.86). Only 5 genes pass FDR < 0.05.
3. Stromal content does not explain the survival result.
   - Stromal score is not prognostic: HR 1.07, p = 0.51.
   - Adding it leaves the signature coefficient almost unchanged (+2.1%).
   - Adjusted for age and stage (n = 442, 96 events), the signature has HR 0.95 (p = 0.57). Stromal score has HR 1.02 (p = 0.87).
   - Stage is strongly prognostic: HR 2.05 per stage, p = 1.2e-9.
4. The Module 12 result is no better than chance. I scored 1,000 random 15-gene signatures. Against them, the signature's log-rank p = 0.1024 sits at the 9.6th percentile. Only 4.4% of random sets reach p < 0.05.
   - Its c-index is 0.487 in the pre-specified direction, where a higher score means higher risk. That is the 32.7th percentile of the null.
   - lifelines' model concordance reports 0.513 for the same score (`06_cox_purity.log`). That value is the complement, 1 − 0.487, because the fitted HR is below 1.
   - Every c-index I report for pre-specified performance uses the pre-specified direction.
5. A top-50 Cox risk score built in half A does not validate in half B. In half B it has HR 1.13 per SD (p = 0.38) and c-index 0.55. In its training half the c-index is 0.78. It is miscalibrated at 36 months: predicted risk runs from 7% to 50% across tertiles, against a flat 23% to 26% observed.
6. Tractability does not separate the sets. The 15 and the 59 protein-coding prognostic genes do not differ in small-molecule tractability (Mann-Whitney p = 0.30). 41 of the top-100 prognostic genes are non-coding.

## Limitations

- Two inputs are not in the repository: the raw TCGA-COAD matrix plus probemap (step 1) and the ESM C embeddings (step 7). They are gitignored because of size: 135 MB for the matrix and 41 MB for the two embedding files step 7 reads. A fresh clone cannot run steps 1 or 7 without restoring them. The clean-clone test below lists exactly what fails.
- Module 3's data-pack zip is also gitignored, so the embeddings come only from the Canvas download.
- 15 of 141 stromal and 6 of 141 immune ESTIMATE symbols are not in the matrix. `results/04_estimate.log` lists them. The same log shows that none of the 15 diagnostic genes is in either ESTIMATE list.
- The MD Anderson check covers 190 of 455 patients. Its table uses the older RNA-Seq V2 data.
- The cohort file has no sex variable, so the adjusted models use age and stage only.
- 45 of the Module 7 graph's 61 edges were typed in by hand, not queried from Reactome, ChEMBL or HPO. The figure caption says so. Compartment labels are data-derived from ESTIMATE correlations. Those scores cannot give a "neural" label, so I left that compartment empty.
- All analyses use TCGA-COAD tumours. I had no external validation cohort.
- The cell-type marker lists are pan-tissue, not colon-specific. They come from PanglaoDB (Franzen et al., *Database* 2019) because the CellMarker 2.0 download failed: it returned an error page instead of the table.
- DES, HSPB6, CR2 and ENO3 appear in the marker lists they are scored against. DES and HSPB6 are in the smooth-muscle list, CR2 is in the B-cell list and ENO3 is in the fibroblast list. Their correlation with that score is partly circular.

## Clean-clone test (one-off manual check, 2026-12-16)

I ran this test by hand once. No script in the repository reproduces it. I made a fresh `git clone -b capstone` from GitHub (commit 6b27993) and a new Python 3.11.16 venv. I installed only `pip install -r capstone/requirements.txt`, and the install succeeded at the pinned versions. I then ran each script in order:

| Step | Result | Cause |
|---|---|---|
| 01_build_matrix | fails | `shared/module2_omics/raw/TCGA-COAD.star_tpm.tsv.gz` is not in the repository (gitignored, 135 MB) |
| 02_cox_univariate | fails | needs `analysis_matrix.parquet` from step 1 |
| 03_p1_formal | runs | reads committed `results/cox_univariate.csv` and `cohort.csv`; output identical |
| 04_estimate | fails | needs `analysis_matrix.parquet` |
| 05_signature_purity | fails | needs `analysis_matrix.parquet` |
| 06_cox_purity | runs | reads committed `results/signature_scores.csv`; output identical |
| 07_tractability | fails | `shared/module3_pack/panel_emb_main.npy` (ESM C embeddings) not in the repository (gitignored; Module 3 data pack) |
| 08_knowledge_graph | fails | needs `analysis_matrix.parquet` |
| 09_risk_score | fails | needs `analysis_matrix.parquet` |
| 10_stage_adjusted | runs | output identical to the printed precision; the CSV differs only in the 16th significant digit (pip vs conda numpy builds) |
| 11_random_signature_null | fails | needs `analysis_matrix.parquet` |

3 of 11 steps (03, 06, 10) run from a clean clone. Each of the other 8 needs an input that is not in the repository:
- Raw TCGA-COAD matrix plus `gencode.v36.probemap`: step 01 needs them to build `analysis_matrix.parquet`. Steps 02, 04, 05, 08, 09 and 11 read that parquet, so they fail too. That makes 7 steps.
- ESM C embeddings: step 07 needs them (1 step).

In my original working copy, I restored those two inputs to the paths above. All 11 steps then ran in about 2 minutes. The outputs were byte-identical apart from the runtime lines. That was also a one-off manual check, dated 2026-12-16.

## Independent checks

`audit/independent_checks.py` recomputes three headline numbers. It imports nothing from `scripts/`. It has its own code for ESTIMATE, the log-rank test and Harrell's c. Run it from the repository root with `python capstone/audit/independent_checks.py .` (it needs `analysis_matrix.parquet` from step 1). Expected results:
- Spearman of the signature with stromal score: −0.759
- three-group log-rank p: 0.1024
- half-B c-index: 0.552

## One-off manual checks (2026-12-16)

I checked these by hand on 2026-12-16. No committed script reproduces them, and they are recorded here, not in a log:
- The largest tracked file in the repository is 16 MB. A scan found no credentials.
- After the `modules/module 12 ` → `modules/module12` rename, steps 01 and 02 reproduced `results/cox_univariate.csv` byte-identical (git diff).
- All 7 figures are saved at 300 dpi.
- The `n_pairs` column of `modules/module2/targets_coad.csv` gives CR2 24, TSPAN7 27, GREM2 31 and B3GALT5 53. The column counts protein pairs per gene. The cohort maximum is the "96 pairs" quoted in Module 3 (see `MODULE_INVENTORY.md`, contradiction 2).
- I compiled `MODULE_INVENTORY.md` from reading the module files. I spot-checked it but did not verify it line by line.

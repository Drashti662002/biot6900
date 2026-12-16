# Capstone: Is the Part I colon-cancer signature measuring tumour biology or tissue composition?

BIOT 6900 capstone, Option 1 (Precision Medicine Biomarker Discovery Pipeline). Drashti Bharat Bhanushali.
Disease: colon adenocarcinoma (TCGA-COAD).

## The question

In Module 12, the Part I 15-gene signature (genes lower in tumour than normal colon) did not predict survival in 455 TCGA-COAD tumours: log-rank p = 0.1024, with the risk groups out of order. This capstone asks whether that signature mostly measures how much normal stroma, smooth muscle and immune tissue is in each sample rather than tumour biology. It also asks whether a prognostic gene set derived directly from survival does any better.

## Data: all real, nothing synthetic

Every input is real patient or reference data. No synthetic or simulated data is used anywhere in `capstone/`.

| Input | Source | In the repository? |
|---|---|---|
| TCGA-COAD STAR expression, log2(TPM+1), 60,660 genes × 514 samples (`shared/module2_omics/raw/TCGA-COAD.star_tpm.tsv.gz`, 135 MB) | UCSC Xena GDC hub, downloaded in Module 2 | **No** (gitignored: too large for GitHub). Rebuilt by `modules/module2/prepare_coad_data.py`. |
| Ensembl→symbol map (`shared/module2_omics/raw/gencode.v36.probemap`) | UCSC Xena GDC hub | **No** (gitignored, same folder) |
| Survival cohort, 455 patients, 102 deaths (`modules/module12/data/cohort.csv`) | GDC API, built in Module 12 | Yes |
| ESTIMATE stromal/immune gene sets, 141 + 141 genes (`capstone/data/estimate_signatures/`) | ESTIMATE R package v1.0.13, R-Forge (Yoshihara et al., *Nat Commun* 2013) | Yes |
| Precomputed TCGA colorectal ESTIMATE scores (`capstone/data/estimate_mdanderson/`) | MD Anderson ESTIMATE site | Yes |
| ESM C 300M protein embeddings (`shared/module3_pack/*_emb_*.npy`) | Module 3 Canvas data pack (precomputed by the course; ESM C, not ESM-2) | **No** (gitignored). Restore by unzipping `modules/module3/BIOT6900_Module3_DataPack.zip` (also gitignored) into `shared/module3_pack/`. |
| Module 3 panel/proteome tables (`shared/module3_pack/panel.tsv`, `proteome.tsv`, `manifest.json`) | Same data pack | Yes |
| Module 7 knowledge graph (`modules/module 7/nodes.csv`, `edges.csv`) | Module 7. Provenance: mostly hand-entered, see `results/kg_provenance.md` | Yes |

`capstone/data/analysis_matrix.parquet` (82 MB) is **gitignored**. `01_build_matrix.py` rebuilds it in about 5 seconds from the raw TCGA matrix.

## How to run

```bash
conda create -n capstone python=3.11 && conda activate capstone   # or python3.11 -m venv
pip install -r capstone/requirements.txt
cd capstone/scripts
python 01_build_matrix.py      # then 02, 03 ... 11 in order
```

Run the scripts from `capstone/scripts/` in this order. Times are from an 8-core laptop.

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

Every script writes a matching `results/NN_*.log` with all printed numbers. All random steps use seed 42. Reruns give identical results.

## Files

| File | What it does |
|---|---|
| `README.md` | This file |
| `requirements.txt` | Pinned packages imported by the scripts |
| `MODULE_INVENTORY.md` | Read-only survey of modules 1–12: files, outputs, reusable assets, contradictions |
| `scripts/01_build_matrix.py` | Maps Ensembl IDs to symbols; keeps primary tumours; matches the cohort by 12-character barcode (duplicate aliquots averaged, as Module 12 did); filters to genes with TPM > 1 in ≥ 25% of tumours |
| `scripts/02_cox_univariate.py` | Univariate Cox per gene (z-scored), BH FDR, top-100 prognostic set, overlap with the 15 |
| `scripts/03_p1_formal.py` | Median Cox rank and Mann-Whitney of the 15 genes; detection rates of the 3 filtered genes |
| `scripts/estimate_ssgsea.py` | Line-by-line Python port of ESTIMATE's `estimateScore()`; run directly, it checks itself against the R package's example output |
| `scripts/04_estimate.py` | ESTIMATE stromal/immune scores on the tumour matrix; Spearman against MD Anderson's precomputed scores |
| `scripts/05_signature_purity.py` | Rebuilds the Module 12 score from `cohort.csv` (stops if the tertiles don't match), correlates it with ESTIMATE, per-gene and sub-score drivers |
| `scripts/06_cox_purity.py` | Cox: stromal, immune, signature, signature + stromal |
| `scripts/07_tractability.py` | Module 3 tractability prior on ESM C embeddings (reproduces Module 3's AUROC 0.751 first); diagnostic vs prognostic genes |
| `scripts/08_knowledge_graph.py` | Rebuilds the Module 7 graph in NetworkX (checks 54/61, KRAS 0.0377), adds the gene sets and data-derived compartment edges, PageRank, communities |
| `scripts/calibration.py` | `calibration_points()` copied verbatim from Module 6, plus a Kaplan-Meier adaptation for censored survival |
| `scripts/09_risk_score.py` | Split-sample top-50 Cox risk score built in half A, tested in half B, with 36-month calibration |
| `scripts/10_stage_adjusted.py` | Stage- and age-adjusted Cox models (complete cases) |
| `scripts/11_random_signature_null.py` | 1,000 random 15-gene signatures scored by the Module 12 rule: null distribution of log-rank p and c-index |
| `data/estimate_signatures/{stromal,immune}_signature.txt` | ESTIMATE gene sets with source header |
| `data/estimate_mdanderson/colorectal_adenocarcinoma_RNAseqV2.txt` | MD Anderson precomputed ESTIMATE scores, with source header |
| `data/analysis_matrix.parquet` | Generated by step 1; gitignored |
| `results/*.log` | Full printed output of each script |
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
| `figures/*.png` | Seven 300 dpi figures listed in the run table |

## Results summary

1. **The signature tracks stromal content.** Spearman ρ = −0.76 with ESTIMATE stromal score (p = 1.5e-86, n = 455) and −0.55 with immune score. The strongest drivers are COLEC12 (ρ 0.86) and MRGPRF (0.82); CA2 is not a driver (0.09).
2. **Diagnostic and prognostic genes do not overlap.** 0 of 15 are in the top-100 prognostic set. The 12 testable genes have a median Cox rank of 9,315 of 18,601 (chance 9,301; Mann-Whitney p = 0.86). Only 5 genes pass FDR < 0.05.
3. **Stromal content does not explain the survival result.**
   - Stromal score is not prognostic: HR 1.07, p = 0.51.
   - Adding it leaves the signature coefficient almost unchanged (+2.1%).
   - Adjusted for age and stage (n = 442, 96 events), the signature has HR 0.95 (p = 0.57) and stromal HR 1.02 (p = 0.87). Stage itself is strongly prognostic: HR 2.05 per stage, p = 1.2e-9.
4. **The Module 12 result is no better than chance.** Against 1,000 random 15-gene signatures, its log-rank p = 0.1024 sits at the 9.6th percentile. Only 4.4% of random sets reach p < 0.05.
5. **A top-50 Cox risk score built in half A does not validate in half B.** HR 1.13 per SD (p = 0.38), c-index 0.55 (0.78 in its training half). It is miscalibrated at 36 months: predicted 7%–50% across tertiles against a flat 23%–26% observed.
6. **Tractability does not separate the sets.** The 15 and the 59 protein-coding prognostic genes do not differ in small-molecule tractability (Mann-Whitney p = 0.30). 41 of the top-100 prognostic genes are non-coding.

## What did not run, and limits on reproduction

- **Two inputs are not in the repository.** These are the raw TCGA-COAD matrix plus probemap (step 1) and the ESM C embeddings (step 7). They are gitignored because of size (135 MB matrix; 41 MB for the two embedding files step 7 reads), so a fresh clone cannot run steps 1 or 7 without restoring them. The clean-clone test below lists exactly what fails.
- **Module 3's data-pack zip is gitignored**, so the embeddings come only from the Canvas download.
- **The MD Anderson check covers 190 of 455 patients.** Its table uses the older RNA-Seq V2 data.
- **No sex variable.** The cohort file has none, so the adjusted models use age and stage only.
- **Most knowledge-graph edges are hand-entered.** 45 of the Module 7 graph's 61 edges were typed in by hand, not queried from Reactome, ChEMBL or HPO, and the figure caption says so. Compartment labels are data-derived from ESTIMATE correlations. "Neural" cannot be derived from those scores and is left empty.
- **One cohort only.** All analyses use TCGA-COAD tumours; there is no external validation cohort.

## Clean-clone test (2026-12-16)

The test used a fresh `git clone -b capstone` from GitHub (commit 6b27993) and a new Python 3.11.16 venv with only `pip install -r capstone/requirements.txt`. The install succeeded at the pinned versions. Each script was then run in order:

| Step | Result | Cause |
|---|---|---|
| 01_build_matrix | **fails** | `shared/module2_omics/raw/TCGA-COAD.star_tpm.tsv.gz` is not in the repository (gitignored, 135 MB) |
| 02_cox_univariate | **fails** | needs `analysis_matrix.parquet` from step 1 |
| 03_p1_formal | runs | reads committed `results/cox_univariate.csv` and `cohort.csv`; output identical |
| 04_estimate | **fails** | needs `analysis_matrix.parquet` |
| 05_signature_purity | **fails** | needs `analysis_matrix.parquet` |
| 06_cox_purity | runs | reads committed `results/signature_scores.csv`; output identical |
| 07_tractability | **fails** | `shared/module3_pack/panel_emb_main.npy` (ESM C embeddings) not in the repository (gitignored; Module 3 data pack) |
| 08_knowledge_graph | **fails** | needs `analysis_matrix.parquet` |
| 09_risk_score | **fails** | needs `analysis_matrix.parquet` |
| 10_stage_adjusted | runs | output identical to the printed precision; the CSV differs only in the 16th significant digit (pip vs conda numpy builds) |
| 11_random_signature_null | **fails** | needs `analysis_matrix.parquet` |

**Summary:** 3 of 11 steps run from a clean clone. All 8 failures come from two inputs that are not in the repository:
- the raw TCGA-COAD expression matrix plus `gencode.v36.probemap`, which step 1 needs and every step that reads `analysis_matrix.parquet` then depends on;
- the ESM C embeddings, needed by step 7.

With those two restored to the paths above, all 11 steps run in about 2 minutes. That was checked in the original working copy, with byte-identical results.

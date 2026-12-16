# Module inventory, BIOT 6900 modules 1–12

Read-only survey, 2026-12-16. Sources: saved notebook outputs, READMEs, reports, CSVs, git status. Numbers are as printed unless marked INFERRED. "WT" = working tree; "HEAD" = last commit. Paths relative to repo root.

## Module 1 — Environment setup
- **Path:** `modules/module1/`. **Files:** `module1_setup.ipynb`; empty `data/`.
- **Did:** Checked conda env and package versions; one test call each to PubMed, UniProt, RCSB PDB, GWAS Catalog.
- **Tools:** Biopython (Entrez), requests, pandas, numpy.
- **Incomplete:** Part D not run ("not completed as instructed"); cell 26 "IOPub data rate exceeded"; checklist unticked.

## Module 2 — Multi-omics target identification (COAD Part I start)
- **Path:** `modules/module2/`; `data` → `shared/module2_omics/` (`PROVENANCE.md`, `coad_{transcriptomics,proteomics,genomics}.tsv`, `raw/` gitignored incl. `TCGA-COAD.star_tpm.tsv.gz` 135 MB).
- **Files:** `BIOT6900_Module2_Starter.ipynb`, `..._Part2_LoadRealCPTAC.ipynb`, `prepare_coad_data.py`, `targets_coad.csv` (4,851 × 26), `Module2_Part3_Report.md`. No figures.
- **Did:** Built three COAD gene-level layers (TCGA RNA tumour vs normal, Mann-Whitney; CPTAC paired protein, Wilcoxon; length-corrected mutation binomial). Inner-joined and ranked by equal-weight rank-percentile of |RNA lfc|, |protein lfc|, mutation −log10p.
- **Outputs:** layers 17,611 / 6,709 / 14,706 genes; join 4,851; concordant 3,395 (70.0%); both-significant 3,115, 78.7% concordant. Top 15 = CA2, DES, PTN, HSPB6, BCHE, CFL2, GREM2, PRPH, TSPAN7, B3GALT5, CR2, COLEC12, MRGPRF, CP, GNAO1 (all down in tumour on both layers). KRAS rank 821, SOX9 40, TP53 1392. Protein lfc vs CPTAC published r = 1.0000 (6,420 genes).
- **Tools:** pandas, numpy, scipy.stats.
- **Incomplete:** APC, BRAF, MYC, MLH1 and others lost in the 3-way join; no figures.

## Module 3 — Target triage with protein language models
- **Path:** `modules/module3/`; `data` → `shared/module3_pack/`.
- **Files:** `BIOT6900_Module3_Assignment.ipynb`, `..._Part1_ToyModel.ipynb`, `..._Part2_RealData.ipynb` + `_2` (identical outputs), `targets_coad_w3.csv` (15 rows), `Module3_Assignment_Report.md`, `BIOT6900_Module3_DataPack.zip` (64 MB, gitignored).
- **Did:** Mapped the 15 genes onto precomputed ESM C 300M embeddings; logistic-regression small-molecule/antibody priors trained on Open Targets clinical precedence (CA2 held out). Re-ranked by 0.6 × Module 2 percentile + 0.4 × best-prior percentile.
- **Outputs:** prior AUROC random split 0.833, family split 0.751 (chance AP 0.333). New order: CA2, BCHE, CFL2, TSPAN7, PTN, DES, HSPB6, CR2, … GNAO1. CA2 p_sm 0.770; CR2 p_ab 0.663.
- **Tools:** sklearn (LogisticRegression, GroupKFold), numpy, pandas, matplotlib. No torch/esm.
- **Incomplete:** toy and Part 2 "Your answers" cells empty; no druggability threshold set.

## Module 4 — Structure-based druggability
- **Path:** `modules/module4/`; `structures` → `shared/module4_structures/` (gitignored).
- **Files:** `BIOT6900_Module4_Assignment.ipynb`, `..._Demo_DrugPocket.ipynb`, `..._Part1_ToyModel.ipynb`, `..._Part2_RealData_1.ipynb`, `structure_assessment_coad.csv` (CA2, CR2), `Module4_Assignment_Report.md/.pdf`, `README.md`, `demo_pymol.pml`, `demo_chimerax.cxc`, `drug_pocket_views.html`.
- **Did:** AlphaFold models and PAE for CA2 and CR2; superposed on 3HS4 and 1LY2; fpocket with pLDDT ≥ 70 and PAE ≤ 10 Å filters; druggability call per target.
- **Outputs:** CA2 mean pLDDT 97.4, 1 domain, RMSD 0.37 Å, pocket 2 (score 0.298) covers 85% of the acetazolamide site → small-molecule pocket. CR2 mean pLDDT 74.9, 8 domains, inter-domain PAE 26.3 Å, top pocket 50 (0.898) rejected (pLDDT 65.2) → other modality.
- **Tools:** fpocket CLI, numpy, pandas, matplotlib, py3Dmol/3Dmol.js, custom Kabsch and Needleman-Wunsch.
- **Incomplete:** CR2 whole-chain RMSD 38.45 Å is an alignment artefact (README); fpocket volumes vary between runs.

## Module 5 — Variant interpretation (pharmacogenes)
- **Path:** `modules/module5/`.
- **Files:** `BIOT6900_Module5_Part1_Toy.ipynb`, `..._Part2_RealData (1).ipynb` (executed; two other copies unexecuted), `..._Part3_Assignment.ipynb`, `data/{pgx_variants,CYP2C19,CYP2C9,VKORC1,DPYD,TPMT}.tsv`, `pgx_classified_CYP2C19.csv` (33 VUS), `Module5_Assignment_Report.md`.
- **Did:** Pulled ClinVar variants for 5 pharmacogenes (MyVariant.info) and audited predictor coverage. Calibrated CADD into ACMG likelihood ratios and reclassified the CYP2C19 VUS.
- **Outputs:** 635 variants; CADD AUC 0.950 (n = 174), REVEL 0.885 (n = 41). Pooled CADD LR+ (20,25] 2.14, (25,30] 4.82. CYP2C19 33 VUS → 8 toward pathogenic, 16 toward benign, 9 unchanged.
- **Tools:** requests, pandas, numpy, sklearn `roc_auc_score`, matplotlib.
- **Incomplete:** AlphaGenome not installed (skipped); CYP2C19 has 0 P/LP, so pooled calibration.

## Module 6 — Polygenic risk scores (CRC)
- **Path:** `modules/module 6/`.
- **Files:** `BIOT6900_Module6_Toy_PRS.ipynb`, `..._Part2_RealPRS.ipynb` (outputs only in HEAD), `..._Part3_Graded_Starter.ipynb` (WT has TODO errors), `part3_crc/BIOT6900_Module6_Part3_Graded_CRC.ipynb`, `part3_crc/prepare_crc_data.py`, `part3_crc/data/` (1000 Genomes genotypes, 62-SNP score, `meta.csv`), `part3_crc/figures/{prs_by_ancestry,calibration_by_ancestry}.png`, `Untitled-1.ipynb` (empty).
- **Did:** Rebuilt inputs from PGS000148 (CRC, 63 SNPs) and 1000 Genomes (2,336 people), with a phenotype simulated by the course recipe. PRS distribution, AUC and EUR-fitted calibration by ancestry; age vs age + PRS.
- **Outputs:** 61 SNPs used (28 flipped, 1 dropped). AUC overall 0.647; EUR 0.685, AFR 0.567, EAS 0.689, SAS 0.606, AMR 0.670. O/E EUR 1.00, SAS 1.20. Age-only 0.579 → age + PRS 0.666.
- **Tools:** sklearn (LogisticRegression, roc_auc_score, roc_curve), scipy, bcftools (script), numpy, pandas.
- **Incomplete:** phenotype is simulated, not observed; graded notebook markdown still describes Alzheimer's.

## Module 7 — Knowledge graph (COAD)
- **Path:** `modules/module 7/`.
- **Files:** `BIOT6900_Module7_Starter.ipynb` (graded; full outputs only in HEAD), `BIOT6900_Module7_RealModel_Neo4j.ipynb` (course example, unexecuted), `prepare_kg_data.py`, `nodes.csv`, `edges.csv`, `data/{targets_coad,gwas_lookup}.csv`, `my_knowledge_graph.png`, `Module7_report.pdf`, `.env` (gitignored).
- **Did:** Built a 54-node / 61-edge COAD graph and loaded it into Neo4j AuraDB. Ran 2-hop and 5-hop Cypher repurposing queries, NetworkX PageRank and communities.
- **Outputs (HEAD):** 11 drug→gene hits; ulcerative colitis repurposing paths Tofacitinib→JAK2, Ustekinumab→IL12B. PageRank top KRAS 0.0377. 10 communities, one = {CR2, DES, MYH11, smooth muscle, COAD, …}.
- **Tools:** neo4j driver 6.4.1, networkx 3.6.1, pandas, matplotlib, sklearn (script).
- **Incomplete:** WT notebook shows DNS/ServiceUnavailable errors and cells 10–18 unrun; README claims full outputs (true only in HEAD).

## Module 8 — Single-cell and spatial (breast cancer)
- **Path:** `modules/module 8/`.
- **Files:** `BIOT6900_Module8_Assignment_Starter.ipynb`, `..._SingleCell_Toy_pbmc3k.ipynb`, `..._Spatial_Toy_Visium.ipynb`, `..._SingleCell_RealData_COVID_PBMC.ipynb` (setup only). Data (untracked): `data/pbmc3k_raw.h5ad`, `data/anndata/visium_hne_adata.h5ad` (329 MB), `data/V1_Breast_Cancer_Block_A_Section_1/`. Reports: `Module8_ERBB2.pdf`, `Module8_report.docx`.
- **Did:** Pulled 20,000 breast-cancer cells (10 donors) from CELLxGENE Census; QC, scVI vs Harmony, ERBB2 by cell type. Clustered a 10x Visium breast section and mapped ERBB2 by spatial domain.
- **Outputs:** 18,388 cells after QC; 8,526 malignant cells relabelled from T. ERBB2 Epithelial/Tumor mean 0.633 (36.4% expressing), others ≤ 0.258. Visium 3,798 spots, 9 domains.
- **Tools:** scanpy, squidpy, anndata, cellxgene_census, scvi-tools, harmonypy, torch.
- **Incomplete:** COVID notebook not run; Harmony did not converge; several report claims (per-donor ERBB2) have no saved output.

## Module 9 — Clinical NLP (pneumonia, synthetic)
- **Path:** `modules/module 9/`.
- **Files:** `BIOT6900_Module9_Notebook3_Graded.ipynb` (executed), `..._Notebook2_RealWorkflow.ipynb` and `..._Toy_ClinicalNLP (1).ipynb` (unexecuted), `README.md`.
- **Did:** Synthetic cohort of 400 CAP inpatients; ConText-style assertion extraction; logistic-regression mortality model with permutation importance to expose leakage.
- **Outputs:** CV AUROC 0.891 all features → 0.720 with all leakage removed.
- **Tools:** re, sklearn, pandas, matplotlib.
- **Incomplete:** two notebooks unexecuted; ±0.060 SD and "46%/13%" claims not printed by any cell.

## Module 10 — Imaging trust audit (colorectal histology)
- **Path:** `modules/module 10/`.
- **Files:** `BIOT6900_Module10_Confounder_Experiment.ipynb` (graded), `..._Real_Pathology_executed.ipynb` + ` (1)` copy, `..._Toy_MedNIST.ipynb` + unexecuted ` (1)`, `data/pathmnist_tumour_vs_normal_subset.npz`, `data/MedNIST.tar.gz`, `results_table.csv`, `writeup.md/.pdf`, `figures/` (8 PNGs).
- **Did:** Fine-tuned DenseNet121 on PathMNIST normal colon mucosa vs colorectal adenocarcinoma epithelium; planted a corner marker on tumour tiles. Compared clean and confounded models with Grad-CAM, occlusion, reliance and flip tests.
- **Outputs:** clean test accuracy 0.950. Attempt 1 marker not learned (flip 1.0%). Attempt 2: flip 19.7% vs 1.0%, recall gap +0.083; automatic label "NOT SEPARATED" (threshold 20%), prose "partial".
- **Tools:** MONAI 1.6.1, torch, medmnist, scipy, sklearn, matplotlib.
- **Incomplete:** one seed, 3 epochs; occlusion saturated.

## Module 11 — Multimodal fusion (synthetic BRCA)
- **Path:** `modules/module 11/`.
- **Files:** `module11_assignment.ipynb` (graded), `BIOT6900_Module11_Notebook1_Toy.ipynb`, `..._Notebook2_RealModel.ipynb`, `module11_scoreboard.png`, `Assignment11_Report.pdf` (final), `Module11_Report.md` (stale draft).
- **Did:** Single-modality, late, early and joint fusion for 5-year death. Real data file absent, so ran on a synthetic stand-in with a planted cross-modal interaction.
- **Outputs:** test AUC genomics 0.667, imaging 0.599, clinical 0.559, late 0.700, early 0.843, joint 0.847 (n = 185). Imputing missing imaging: early 0.843 → 0.753, 42/185 calls flipped.
- **Tools:** sklearn (MLPClassifier, PCA), NumPy joint network, matplotlib.
- **Incomplete:** `data/brca_multimodal.npz` missing; all results synthetic.

## Module 12 — Clinical trial analysis (COAD)
- **Path:** `modules/module12/` (renamed from `modules/module 12 ` in Phase 4).
- **Files:** `BIOT6900_Module12_Graded_ClinicalTrials.ipynb` (executed), Toy and Real notebooks (unexecuted), `data/cohort.csv` (455 × 20), `ctgov_cache.csv` (600 trials), `module12_km.png`, `module12_accrual.png`, `README.md`, `Module12 report.pdf`.
- **Did:** Scored 455 TCGA-COAD tumours with the 15-gene signature (minus mean z), with OS from the GDC API. Tested tertiles by log-rank; sized a stratified phase III trial; pulled the ClinicalTrials.gov landscape; simulated accrual.
- **Outputs:** 102 events, median follow-up 26.0 months. Log-rank p = 0.1024; tertile n/deaths 152/40, 151/26, 152/36. HR 0.75 → 380 events, 1,802 patients, 57 sites (95th-percentile accrual 35.5 months).
- **Tools:** lifelines, scipy, requests, pandas, matplotlib.
- **Incomplete:** Xena 403 (fell back to GDC); no treatment column, so interaction model and PH check not run; 3 patients dropped for missing OS. `data/`, `ctgov_cache.csv` and the PNGs are untracked, so the committed notebook cannot be re-run from the repo.

---

## A. Reusable assets for the capstone

**1. Knowledge graph (Module 7).**
- **Files:** `modules/module 7/nodes.csv` (54 rows: name, kind, ensembl, gwas_p, rna_lfc, prot_lfc, druggability, status) and `edges.csv` (61 rows: src, rel, dst, confidence, pvalue, source).
- **Construction code:** Starter cell 5 (`NODES`, `EDGES`); `prepare_kg_data.py`.
- **Not present:** Neo4j dump, graphml, pickle. The live graph was in remote AuraDB (credentials in gitignored `.env`).
- **Node types:** gene 18, drug 13, pathway 9, variant 7, phenotype 5, disease 2.
- **Edge types:** ASSOCIATED_WITH 18, PARTICIPATES_IN 15, TARGETS 13, HAS_PHENOTYPE 8, OCCURS_IN 7.
- **Server-free rebuild:** yes. PageRank, communities and the plot already use a NetworkX `DiGraph`, and it can be built from the CSVs. Only the load and Cypher queries need Neo4j.
- **Gene set:** CA2, DES, CR2, MYH11, KRAS, BRAF, EGFR, VEGFA, TYMS, TOP1, PTGS2, MYC, SMAD7, BMP4, TCF7L2, IL23R, JAK2, IL12B. Only 3 of the Part I 15.
- **Verdict:** NEEDS REBUILD (CSVs reusable via NetworkX; 12 of the 15 Part I genes and any prognostic genes absent).

**2. ESM embeddings (Module 3).**
- **Files:** per-protein embeddings saved, float16 `.npy`, gitignored, in `shared/module3_pack/`:
  - `proteome_emb_main.npy` (20,190 × 960, ESM C 300M)
  - `proteome_emb_baseline.npy` (20,190 × 480, ESM-2 `esm2_t12_35M_UR50D`)
  - `panel_emb_main.npy` / `panel_emb_baseline.npy` (1,201 rows)
- **Row order:** `proteome.tsv` / `panel.tsv`. Labels: Open Targets clinical precedence (`panel.tsv`).
- **Coverage:** whole reviewed proteome (UniProt 2026_03); all 15 genes map. CR2 is truncated for ESM-2 (1,033 > 1,022 aa).
- **Variant scores:** `variant_scores_{TP53,APOE,TREM2}.tsv` (ESM-2 650M).
- **Timing:** none recorded. Embeddings came precomputed in the Canvas data pack; no generation code in the repo. Restore: unzip `modules/module3/BIOT6900_Module3_DataPack.zip`.
- **Verdict:** REUSABLE AS IS (main model is ESM C, not ESM-2; ESM-2 35M baseline available).

**3. AlphaFold / structure (Module 4).**
- **pLDDT:** B-factor column of `shared/module4_structures/AF-{P00918 CA2, P20023 CR2, P04637 TP53, P02649 APOE, Q9NZC2 TREM2}.pdb`.
- **PAE:** `AF-<acc>-pae.json` for the same five.
- **fpocket:** `AF-<acc>_out/*_info.txt` for CA2, CR2, TP53 only.
- **Tabulated:** `modules/module4/structure_assessment_coad.csv` (CA2, CR2: mean_pLDDT, n_domains, inter_domain_PAE, rmsd_confident, best_pocket_score, druggability_call). `deliverable_1/evidence_table.csv` has 15 rows, but structure fields are filled for CA2 and CR2 only.
- **Scope:** Part I list, 2 of 15 genes; TP53/APOE/TREM2 are course anchors. Folder is gitignored.
- **Verdict:** NEEDS REBUILD (2 of 15; no prognostic genes).

**4. PRS / risk modelling (Modules 5–6).**
- **Calibration curve:** `calibration_points(y, p, bins=5)`, in `modules/module 6/part3_crc/BIOT6900_Module6_Part3_Graded_CRC.ipynb` cell 18, also Part 2 cell 14 and Starter cell 17. Quantile bins → mean predicted vs observed, bins with more than 5 people. Applied with an EUR-fitted `LogisticRegression` (cell 19); figure `calibration_by_ancestry.png`.
- **Discrimination:** `roc_auc_score` and `roc_curve` inline; `prs_auc(betas)` (Toy cell 18).
- **Data loading:** `load_data(path)`, `_make_demo_cohort(seed)`.
- **Module 5 likelihood ratios (not probability calibration):** `calibrate(df, score_col, bands)`, `strength_for(lr)`, `auc_for(df, col, note)`.
- **Not present:** Brier score, decile tables, `sklearn.calibration_curve`, odds-ratio function, survival-model calibration.
- **Verdict:** REUSABLE AS IS for binary calibration and AUC (needs adapting for survival outcomes).

**5. Single-cell (Module 8).**
- **Datasets:** CELLxGENE Census breast cancer (20,000 sampled → 18,388 cells, 10 donors); pbmc3k toy; mouse-brain Visium toy; 10x Visium breast section.
- **Cell types annotated (breast):** Epithelial/Tumor, T, Endothelial, Macrophage, Fibroblast, B, Monocyte, NK, DC, Other. pbmc3k: CD4 T, NK, B, CD14+ Mono, Dendritic, Megakaryocyte.
- **Not saved:** processed h5ad or per-cell-type expression table (no `write_h5ad`/`to_csv`). Only raw `pbmc3k_raw.h5ad`, downloaded Visium files, and printed ERBB2-by-type text.
- **Colon data:** none.
- **Verdict:** NOT PRESENT (no colon data and no saved processed object).

## B. The COAD thread

- **Part I (Modules 2–4):** produced the 15-gene list. Selected by tumour-vs-normal RNA and protein change plus mutation rank; all 15 are lower in tumour. Module 3 re-ranked by tractability; Module 4 assessed CA2 and CR2 structurally. Summarised in `deliverable_1/` (`evidence_table.csv`, `deliverable1.pdf`).
- **Part II (Modules 5–8):** Module 6 used a CRC germline PRS; Module 7 built a COAD graph with 3 of the 15. Modules 5 and 8 are not COAD (CYP2C19; breast ERBB2). Summarised in `deliverable_2/`.
- **Part III (Modules 9–12):** Module 10 used colorectal histology (no genes); Module 12 tested the full 15-gene signature for survival.

| Module | Contribution to the COAD target project |
|---|---|
| 2 | 15-gene list from 4,851 integrated genes (`targets_coad.csv`) |
| 3 | Tractability re-rank of the 15 (`targets_coad_w3.csv`); CA2 top, BCHE 2nd |
| 4 | CA2 small-molecule pocket; CR2 no confident pocket |
| 5 | None (CYP2C19; DPYD data present but not linked to CRC) |
| 6 | CRC PRS portability across ancestries (PGS000148; simulated phenotype) |
| 7 | KG with CA2, DES, CR2; UC repurposing paths; DES/MYH11/CR2 tissue-composition community |
| 8 | None (breast) |
| 9 | None (pneumonia) |
| 10 | Shortcut audit on colorectal tumour-vs-normal histology |
| 11 | None (synthetic BRCA) |
| 12 | 15-gene signature not prognostic (log-rank p = 0.1024); trial judged infeasible |

**Modules using the 15-gene list:** 2 (produced), 3 (all 15), 4 (CA2, CR2), 7 (CA2, DES, CR2), 12 (all 15).

## C. Contradictions

1. **CR2 protein log2FC.**
   - `targets_coad.csv` −1.4149; Module 3 and 4 reports "−1.42"; `deliverable1.md` "−1.41".
   - `deliverable_1/provenance.md` gives `prot_lfc` −1.4095 and `rna_lfc` −1.9706 vs CSV −1.9677. Both wrong at the 4th decimal.
2. **"96 protein pairs"** (`deliverable1.md`, Module 3 report) is the cohort maximum. CSV `n_pairs`: CR2 24, TSPAN7 27, GREM2 31, B3GALT5 53.
3. **Genomic FDR count:** Module 2 report "69 genes" (14,706 tested) vs `deliverable_1` "26" (4,851 joined). Different denominators.
4. **Module 3 hold-out:** report says "all 22 scored genes held out"; cell 20 prints "3 scored genes held out". CA2 prior 0.770 (CSV) vs 0.788 (refit, used in report).
5. **Module 7 "15 COAD genes"** share only CA2, DES and CR2 with the Part I 15. Report Table 2 omits JAK2, IL12B, IL23R from PageRank tiers; the report lists fewer drugs than the 11 returned.
6. **CR2 rank:** `deliverable_2/inventory.md` "D1 rank 2" vs `evidence_table.csv` lab2_rank 11 (DES is rank 2).
7. **Module 6 `build.log`** ("drop 0", "61 of 63", cases EUR 0.280) vs data README / `meta.csv` / notebook ("drop 1", "62 of 63", cases 0.300). Log is stale.
8. **Executed-state claims:** Module 6 README says Part 2 "executed" and Module 7 README says "Restart & Run All with outputs". In both cases the WT copies are stripped or failed; outputs exist only in HEAD.
9. **Module 10 Real_Pathology copies** disagree: clean flip 15.7% vs 8.0%; confounded recall without ink 0.050 vs 0.190; tile size 64 vs 128 px.
10. **Module 11:** `Module11_Report.md` example patient TCGA-A8-0695 vs notebook and final PDF TCGA-A3-0009.
11. **Module 8:** per-donor ERBB2 percentages, "29% of T cells", "seven of ten donors" have no saved output (`deliverable_2/provenance.md` marks them UNVERIFIED).

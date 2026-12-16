# BIOT 6900 – Module 12 graded notebook

- **Student:** Drashti Bharat Bhanushali
- **Disease:** colon adenocarcinoma (TCGA-COAD)
- **Notebook:** `BIOT6900_Module12_Graded_ClinicalTrials.ipynb` (ran clean top to bottom, outputs saved)

## Data (all real; nothing synthetic)
- `data/cohort.csv`: 455 TCGA-COAD primary-tumour patients. Overall survival (months) comes from the GDC API (`api.gdc.cancer.gov`, project TCGA-COAD, pulled 2026-12-10): time is days to death if dead, otherwise the latest days to last follow-up. Age, AJCC stage and log2(TPM+1) for the 15 Part I genes come from the Module 2 TCGA-COAD STAR matrix, matched by patient barcode.
- The signature is the Part I 15-gene score, computed in Part A.
- `ctgov_cache.csv`: ClinicalTrials.gov API v2 pull for "colon adenocarcinoma" (600-study cap).

## What did not run as planned
- The UCSC Xena GDC-hub survival file could not be downloaded (S3 returned 403 for every file, including the Module 2 expression file). Survival was taken from the GDC API instead, which is the source Xena mirrors.
- 3 patients (TCGA-AA-3521, TCGA-5M-AAT5, TCGA-5M-AATA) were dropped when building the cohort because their OS time or vital status was missing.
- The cohort has no randomised treatment column, so the Part C interaction model and its proportional-hazards check did not run.

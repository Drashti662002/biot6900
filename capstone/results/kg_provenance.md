# Module 7 knowledge graph: edge provenance (Phase 4, section 2a)

Sources read:
- `modules/module 7/prepare_kg_data.py`, which builds `data/targets_coad.csv` and `data/gwas_lookup.csv`.
- The Starter notebook's NODES/EDGES cell, cell 5 of the committed version (`git show HEAD:"modules/module 7/BIOT6900_Module7_Starter.ipynb"`).
- `modules/module 7/edges.csv`, the 61 edges written by that cell.

**Classification: MIXED, mostly ILLUSTRATIVE.**
- **Data-backed (16 of 61 edges):** these come from a queried database or from Module 2 outputs.
- **Hand-entered (45 of 61):** typed in by hand in the notebook. They are labelled with database names (HPO, Reactome, ChEMBL), but no query to those databases exists in the code.

## What the three columns contain

- **`source`:** a text label chosen by hand. For ASSOCIATED_WITH it is the evidence category assigned to each gene in `prepare_kg_data.py` `GENES` (e.g. "multi-omics (TCGA/CPTAC)", "pharmacology"). For all other edge types it is a fixed string set in the notebook ("HPO", "Reactome", "ChEMBL", "GWAS Catalog (Module 6 PRS)", "CPTAC somatic (Module 2)").
- **`confidence`:** not measured. It is looked up from `source` in the notebook's hand-written `CONFIDENCE` dictionary (e.g. "Reactome": "low" with the comment "my own simplified pathway groupings"; "ChEMBL": "high").
- **`pvalue`:** filled for 7 of 61 edges, the 7 GWAS ASSOCIATED_WITH edges. The value is the best GWAS Catalog p for that SNP and trait (`gwas_best()`, REST API v2, cached in `data/gwas_lookup.csv`). It is blank for every other edge.

## By edge type

| Edge type | n | Where the edges come from | Classification |
|---|---|---|---|
| ASSOCIATED_WITH | 18 | Gene membership is hand-picked (`GENES` dict, plus 3 UC genes in `RELATED`). Evidence behind each edge: 4 "multi-omics" (CA2, DES, CR2, MYH11; Module 2 TCGA/CPTAC tables); 2 "somatic mutation" (KRAS, BRAF; CPTAC recurrence, Module 2); 4 CRC + 3 UC "GWAS" (p from the GWAS Catalog API); 5 "pharmacology" (EGFR, VEGFA, TYMS, TOP1, PTGS2, included because a CRC drug exists; no data test) | MIXED: 13 data-backed, 5 hand-entered |
| PARTICIPATES_IN | 15 | Hand-typed `GENE_IN_PATHWAY` dict, labelled "Reactome" but described in the code as "Reactome-style groupings". No Reactome query | ILLUSTRATIVE |
| TARGETS | 13 | Hand-typed `DRUGS` list and `RELATED["drugs"]`, labelled "ChEMBL mechanism". No ChEMBL query. The drug–target pairs are standard pharmacology, but the code did not derive them from a database | ILLUSTRATIVE (hand-curated) |
| HAS_PHENOTYPE | 8 | Hand-typed `PHENOTYPES` list (HPO IDs appear only in comments) plus the 3 shared UC phenotypes. No HPO query | ILLUSTRATIVE |
| OCCURS_IN | 7 | 3 somatic hotspots (KRAS G12D, KRAS G12C, BRAF V600E): `prepare_kg_data.py` counts them from the CPTAC site file. 4 germline SNP→gene edges: SNPs chosen by hand, and each SNP is assigned to the literature candidate gene, not the GWAS Catalog mapped gene (rs6983267→MYC where the catalog maps CASC8/CCAT2/PCAT1/POU5F1B; rs4444235→BMP4 where it maps DDHD1-DT/MIR5580) | MIXED: 3 data-backed, 4 hand-assigned |

**Total:** 13 + 3 = 16 data-backed edges; 5 + 15 + 13 + 8 + 4 = 45 hand-entered.

## Example rows (from `edges.csv`)

| src | rel | dst | confidence | pvalue | source |
|---|---|---|---|---|---|
| CA2 | ASSOCIATED_WITH | Colon adenocarcinoma | medium | (blank) | multi-omics (TCGA/CPTAC) |
| MYC | ASSOCIATED_WITH | Colon adenocarcinoma | high | 2e-122 | GWAS |
| EGFR | ASSOCIATED_WITH | Colon adenocarcinoma | low | (blank) | pharmacology |
| TCF7L2 | PARTICIPATES_IN | WNT/beta-catenin signaling | low | (blank) | Reactome |
| Cetuximab | TARGETS | EGFR | high | (blank) | ChEMBL |
| Colon adenocarcinoma | HAS_PHENOTYPE | Hematochezia | low | (blank) | HPO |
| rs6983267 | OCCURS_IN | MYC | low | (blank) | GWAS Catalog (Module 6 PRS) |
| KRAS G12D | OCCURS_IN | KRAS | high | (blank) | CPTAC somatic (Module 2) |

## Not determinable from the code

- **Which "ChEMBL" or "Reactome" records the student consulted**, if any, when typing the lists. The code holds only the typed results.
- **The GWAS p-values** were fetched at build time and cached. I did not re-query the API.

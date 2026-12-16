"""Capstone Phase 1, steps 2-3: inventory and the tumour-only analysis matrix.

Reads (unchanged):
  shared/module2_omics/raw/TCGA-COAD.star_tpm.tsv.gz   log2(TPM+1), Ensembl rows, aliquot-barcode columns
  shared/module2_omics/raw/gencode.v36.probemap         Ensembl -> symbol
  modules/module12/data/cohort.csv                    455 patients, OS in months
Writes:
  capstone/data/analysis_matrix.parquet                 rows = patients, cols = time, event, genes
  capstone/results/01_build_matrix.log
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "shared/module2_omics/raw"
COHORT = ROOT / "modules/module12/data/cohort.csv"
OUT_DATA = ROOT / "capstone/data"
OUT_RES = ROOT / "capstone/results"
OUT_DATA.mkdir(parents=True, exist_ok=True)
OUT_RES.mkdir(parents=True, exist_ok=True)

SIG15 = ["CA2", "DES", "PTN", "HSPB6", "BCHE", "CFL2", "GREM2", "PRPH",
         "TSPAN7", "B3GALT5", "CR2", "COLEC12", "MRGPRF", "CP", "GNAO1"]
DETECT = 1.0      # log2(TPM+1) > 1, i.e. TPM > 1
MIN_FRAC = 0.25   # in at least 25% of tumour samples

lines = []
def log(*a):
    s = " ".join(str(x) for x in a)
    print(s); lines.append(s)

# ---- expression matrix --------------------------------------------------
expr = pd.read_csv(RAW / "TCGA-COAD.star_tpm.tsv.gz", sep="\t", index_col=0)
log(f"[matrix] {RAW / 'TCGA-COAD.star_tpm.tsv.gz'}")
log(f"[matrix] raw shape: {expr.shape[0]} Ensembl IDs x {expr.shape[1]} aliquots")
log(f"[matrix] value range {expr.values.min():.3f} .. {expr.values.max():.3f} "
    f"(max ~ log2 of 1e6 TPM = 19.9 -> already log2(TPM+1); NOT re-logged)")

stype = pd.Series(expr.columns.str[13:15], index=expr.columns)
log("[matrix] sample-type code (barcode chars 14-15) counts:",
    stype.value_counts().to_dict(), "(01 = primary tumour, 11 = solid tissue normal)")

pm = pd.read_csv(RAW / "gencode.v36.probemap", sep="\t", usecols=["id", "gene"]).dropna()
expr = expr.loc[expr.index.intersection(pm["id"])]
sym = pm.set_index("id")["gene"].reindex(expr.index)
# same rule as Module 2: where a symbol has several Ensembl IDs keep the highest-mean one
order = expr.mean(axis=1).sort_values(ascending=False).index
expr = expr.loc[order]; sym = sym.loc[order]
keep = ~sym.duplicated(keep="first")
expr = expr.loc[keep]; expr.index = sym[keep].values
log(f"[matrix] after Ensembl->symbol (highest-mean ID kept per symbol): {expr.shape[0]} symbols")

# ---- tumour only ----------------------------------------------------------
n_normal = int((stype == "11").sum()); n_other = int((~stype.isin(["01", "11"])).sum())
tum = expr.loc[:, stype == "01"]
log(f"[tumour] dropped {n_normal} normal (-11) and {n_other} other (-02/-06) aliquots; "
    f"{tum.shape[1]} primary-tumour aliquots remain")

# ---- cohort ---------------------------------------------------------------
coh = pd.read_csv(COHORT)
log(f"[cohort] {COHORT}: {len(coh)} rows, columns = {list(coh.columns)}")
log(f"[cohort] ID column 'patient' (12-char participant barcode); events = {int(coh['event'].sum())}; "
    f"duplicated patients = {int(coh['patient'].duplicated().sum())}; "
    f"time<=0 = {int((coh['time'] <= 0).sum())}")

# ---- match by 12-character participant ID --------------------------------
pid = pd.Series(tum.columns.str[:12], index=tum.columns)
dups = pid[pid.duplicated(keep=False)]
log(f"[match] rule: aliquot barcode truncated to 12 chars (e.g. TCGA-AA-3521-01A -> TCGA-AA-3521)")
log(f"[match] participants with >1 primary-tumour aliquot: {dups.nunique()} "
    f"({len(dups)} aliquots): {sorted(dups.index)}")

# Resolve duplicates by averaging log2(TPM+1) across the participant's primary-tumour aliquots.
# That Module 12 did the same is an inference, not read from its code: the result matches
# cohort.csv to 4.44e-16 (checked below).
for p_, grp in dups.groupby(dups):
    log(f"[match]   {p_}: {sorted(grp.index)} -> mean of log2(TPM+1) across aliquots")
tum = tum.T.groupby(pid.values).mean().T

both = sorted(set(tum.columns) & set(coh["patient"]))
log(f"[match] tumour participants in matrix: {tum.shape[1]}; cohort patients: {len(coh)}; in both: {len(both)}")
log(f"[match] cohort patients with no tumour expression: {sorted(set(coh['patient']) - set(tum.columns))}")
log(f"[match] tumour participants not in cohort: {len(set(tum.columns) - set(coh['patient']))}")

c15 = coh.set_index("patient")[SIG15]
# sanity check: matched expression should reproduce cohort.csv 15-gene columns
d = np.abs(tum.loc[SIG15, both].T.values - c15.loc[both].values).max()
log(f"[match] check vs cohort.csv 15-gene columns: max abs diff = {d:.2e}")

# ---- expression filter -----------------------------------------------------
X = tum[both]
frac = (X > DETECT).mean(axis=1)
X = X.loc[frac >= MIN_FRAC]
log(f"[filter] keep genes with log2(TPM+1) > {DETECT} (TPM > 1) in >= {MIN_FRAC:.0%} of the "
    f"{len(both)} matched tumours: {X.shape[0]} genes remain")
missing15 = [g for g in SIG15 if g not in X.index]
log(f"[filter] Part I 15 genes removed by the filter: {missing15 or 'none'}")

# ---- assemble --------------------------------------------------------------
surv = coh.set_index("patient").loc[both, ["time", "event"]]
am = pd.concat([surv, X.T], axis=1)
am.index.name = "patient"
am.to_parquet(OUT_DATA / "analysis_matrix.parquet")
log(f"[final] analysis_matrix.parquet: {am.shape[0]} patients x {X.shape[0]} genes "
    f"(+ time, event); events = {int(am['event'].sum())}")

(OUT_RES / "01_build_matrix.log").write_text("\n".join(lines) + "\n")

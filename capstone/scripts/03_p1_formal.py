"""Capstone Phase 2, section 5b: formal P1 test (diagnostic genes vs the Cox p-value distribution).

Reads  capstone/results/cox_univariate.csv, modules/module 12 /data/cohort.csv
Writes capstone/results/03_p1_formal.log
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "capstone/results"
SIG15 = ["CA2", "DES", "PTN", "HSPB6", "BCHE", "CFL2", "GREM2", "PRPH",
         "TSPAN7", "B3GALT5", "CR2", "COLEC12", "MRGPRF", "CP", "GNAO1"]
FILTERED = ["BCHE", "PRPH", "GNAO1"]

lines = []
def log(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)

cox = pd.read_csv(RES / "cox_univariate.csv")
n = len(cox)
t12 = cox[cox["gene"].isin(SIG15)]
log(f"[5b] genes in Cox scan: {n}; diagnostic genes tested: {len(t12)}")
log(f"[5b] median Cox rank of the {len(t12)} tested genes: {t12['rank'].median():.1f} "
    f"(null expectation (n+1)/2 = {(n + 1) / 2:.0f})")

u = mannwhitneyu(t12["p"], cox["p"], alternative="two-sided")
log(f"[5b] Mann-Whitney U, two-sided, Cox p of the {len(t12)} vs all {n} genes: "
    f"U = {u.statistic:.1f}, p = {u.pvalue:.4g}")
log(f"[5b] median Cox p: diagnostic {len(t12)} = {t12['p'].median():.4f}; all {n} = {cox['p'].median():.4f}")
log("[5b] note: the comparison set (all genes) contains the 12, as specified")

coh = pd.read_csv(ROOT / "modules/module 12 /data/cohort.csv")
log(f"[5b] {len(FILTERED)} of 15 not testable (expression filter log2(TPM+1) > 1 in >= 25% of tumours):")
for g in FILTERED:
    x = coh[g]
    log(f"[5b]   {g}: detected (log2(TPM+1) > 1, TPM > 1) in {(x > 1).mean():.1%} of {len(x)} tumours; "
        f"any expression (> 0) in {(x > 0).mean():.1%}; median log2(TPM+1) = {x.median():.3f}")

(RES / "03_p1_formal.log").write_text("\n".join(lines) + "\n")

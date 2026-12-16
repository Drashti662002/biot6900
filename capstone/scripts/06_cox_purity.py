"""Capstone Phase 2, section 7 (P3): does stromal content explain the survival result?

Exactly four Cox models on the 455 patients (no stage/age adjustment):
  1 stromal   2 immune   3 signature   4 signature + stromal
All predictors z-scored (ddof=0) so HRs are per 1 SD; the signature is the Module 12 score.
Reads  capstone/results/signature_scores.csv
Writes capstone/results/cox_purity_models.csv, capstone/results/06_cox_purity.log
"""
from pathlib import Path
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "capstone/results"
np.random.seed(42)   # nothing here is random; set for the project rule

lines = []
def log(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)

d = pd.read_csv(RES / "signature_scores.csv", index_col="patient")
for c in ["signature", "stromal", "immune"]:
    d[c + "_z"] = (d[c] - d[c].mean()) / d[c].std(ddof=0)
log(f"[7] n = {len(d)}, events = {int(d['event'].sum())}; predictors z-scored, HR per 1 SD")

models = {"1 stromal": ["stromal_z"], "2 immune": ["immune_z"], "3 signature": ["signature_z"],
          "4 signature + stromal": ["signature_z", "stromal_z"]}
rows, fits = [], {}
for name, cov in models.items():
    cph = CoxPHFitter().fit(d[["time", "event"] + cov], "time", "event")
    fits[name] = cph
    for v in cov:
        s = cph.summary.loc[v]
        rows.append({"model": name, "term": v, "coef": s["coef"], "HR": s["exp(coef)"],
                     "HR_lower95": s["exp(coef) lower 95%"], "HR_upper95": s["exp(coef) upper 95%"],
                     "p": s["p"], "c_index": cph.concordance_index_})
out = pd.DataFrame(rows)
out.to_csv(RES / "cox_purity_models.csv", index=False)
log("[7] models (c_index = lifelines model concordance, which follows the fitted HR direction):\n"
    + out.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
c_pre = concordance_index(d["time"], -d["signature_z"], d["event"])
log(f"[7] signature c-index, pre-specified direction (higher score = higher risk): {c_pre:.3f}. "
    f"The model 3 c_index above ({fits['3 signature'].concordance_index_:.3f}) is its complement, because the fitted "
    f"HR is below 1. Use {c_pre:.3f} for pre-specified performance.")

b3 = fits["3 signature"].params_["signature_z"]; b4 = fits["4 signature + stromal"].params_["signature_z"]
log(f"[7] signature coefficient: model 3 = {b3:.4f}, model 4 = {b4:.4f}; "
    f"change = {b4 - b3:+.4f} ({100 * (b4 - b3) / abs(b3):+.1f}% of |model 3 coef|)")
log(f"[7] signature-stromal Pearson r of z-scores = {np.corrcoef(d['signature_z'], d['stromal_z'])[0, 1]:.3f} "
    f"(collinearity context for model 4)")

(RES / "06_cox_purity.log").write_text("\n".join(lines) + "\n")

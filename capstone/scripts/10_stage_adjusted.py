"""Capstone Phase 5, section 1: stage-adjusted survival models.

Motivation: a published stromal and neural score reaches HR 1.46 (p = 0.038) in 620 pooled TCGA-COAD and
READ patients, but falls to HR 1.23 (p = 0.357) once age, sex and stage are added. This cohort is 455 COAD
patients with 102 events, so both adjusted and unadjusted models are reported rather than claiming a null
from the unadjusted model alone.

Coding (fixed before running): AJCC stage ordinal I=1 .. IV=4, substages collapsed (IIA/IIB/IIC -> II,
etc.), per 1-stage increase. Age per 10 years. Scores (signature, stromal, immune) z-scored on the
complete-case set, so HR is per 1 SD. Sex: not in cohort.csv, so omitted (no extra data fetched).
Exactly five Cox models, all on the same complete-case set.
Writes capstone/results/stage_adjusted_models.csv, capstone/results/10_stage_adjusted.log
"""
from pathlib import Path
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "capstone/results"
np.random.seed(42)

lines = []
def log(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)

coh = pd.read_csv(ROOT / "modules/module12/data/cohort.csv").set_index("patient")
sc = pd.read_csv(RES / "signature_scores.csv", index_col="patient")[["signature", "stromal", "immune"]]
d = coh[["time", "event", "age", "stage"]].join(sc)
log(f"[1] cohort: {len(d)} patients, {int(d['event'].sum())} events; sex column present: {'sex' in coh.columns} "
    f"-> sex omitted")
roman = {"I": 1, "II": 2, "III": 3, "IV": 4}
d["stage_ord"] = d["stage"].str.replace("Stage ", "", regex=False).str.rstrip("ABC").map(roman)
log(f"[1] stage raw values: {coh['stage'].value_counts(dropna=False).to_dict()}")
log(f"[1] stage coded ordinal I-IV (substages collapsed), ALL 455 patients (includes the 2 staged patients "
    f"missing age; not the complete-case counts): {d['stage_ord'].value_counts(dropna=False).sort_index().to_dict()}")
log(f"[1] staged patients missing age: {d.loc[d['age'].isna() & d['stage_ord'].notna(), 'stage'].to_dict()}")
log(f"[1] missing: stage {int(d['stage_ord'].isna().sum())}, age {int(d['age'].isna().sum())}, "
    f"either {int((d['stage_ord'].isna() | d['age'].isna()).sum())}")
cc = d.dropna(subset=["stage_ord", "age"]).copy()
log(f"[1] complete-case set: n = {len(cc)}, events = {int(cc['event'].sum())} "
    f"(full cohort 455 / 102; dropped {455 - len(cc)} patients, {102 - int(cc['event'].sum())} events)")
ccn = cc["stage_ord"].value_counts().sort_index()
log(f"[1] stage counts, COMPLETE CASES (used in every model): "
    + " / ".join(str(int(ccn[k])) for k in [1, 2, 3, 4]) + f" = {int(ccn.sum())}")
log(f"[1] age range, complete cases: {cc['age'].min():.4f} to {cc['age'].max():.4f} years")
cc["age_per10y"] = cc["age"] / 10
for c in ["signature", "stromal", "immune"]:
    cc[c + "_z"] = (cc[c] - cc[c].mean()) / cc[c].std(ddof=0)

models = {"1 stage alone": ["stage_ord"],
          "2 age alone": ["age_per10y"],
          "3 stromal + age + stage": ["stromal_z", "age_per10y", "stage_ord"],
          "4 signature + age + stage": ["signature_z", "age_per10y", "stage_ord"],
          "5 immune + age + stage": ["immune_z", "age_per10y", "stage_ord"]}
rows = []
for name, cov in models.items():
    cph = CoxPHFitter().fit(cc[["time", "event"] + cov], "time", "event")
    for v in cov:
        s = cph.summary.loc[v]
        rows.append(dict(model=name, term=v, HR=s["exp(coef)"], HR_lower95=s["exp(coef) lower 95%"],
                         HR_upper95=s["exp(coef) upper 95%"], p=s["p"], c_index=cph.concordance_index_))
out = pd.DataFrame(rows)
out.to_csv(RES / "stage_adjusted_models.csv", index=False)
log("[1] models (stage per 1 level, age per 10 y, scores per 1 SD; c_index = lifelines model concordance of the "
    "whole model, which follows the fitted HR direction):\n"
    + out.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
st = out[(out["model"] == "1 stage alone")].iloc[0]
log(f"[1] stage check: HR {st['HR']:.2f} per stage, p = {st['p']:.3g} -> "
    f"{'strongly prognostic, as expected' if st['p'] < 1e-3 and st['HR'] > 1 else 'RED FLAG: stage not strongly prognostic'}")
log("[1] n and deaths by stage (complete cases): " + ", ".join(
    f"{k}: n={int((cc['stage_ord'] == k).sum())}, deaths={int(cc.loc[cc['stage_ord'] == k, 'event'].sum())}"
    for k in [1, 2, 3, 4]))
(RES / "10_stage_adjusted.log").write_text("\n".join(lines) + "\n")

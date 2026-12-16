"""Capstone Phase 4, section 3: split-sample expression risk score with 36-month calibration.

Protocol (fixed before running; one run, no alternative splits, gene counts or seeds):
  - 455 patients split into halves A / B, stratified on event, seed 42.
  - Half A only: univariate Cox per gene (18,601 filtered genes), expression z-scored with A's mean and SD;
    top 50 by p; risk score = sum(coef_g * z_g).
  - Half B: the same score with A's coefficients AND A's per-gene mean/SD. Nothing is refitted in B.
  - Reported in B: Cox HR per 1 SD of the score (scaled by the score's SD in B; a pure rescaling), 95% CI, p,
    Harrell's c-index.
  - Calibration at 36 months: predicted event probability from a Cox model of the score fitted in A
    (coefficient + Breslow baseline from A), applied to B; B split into score tertiles; observed =
    Kaplan-Meier 1 - S(36). See calibration.py for how calibration_points was adapted.
  - References under the same protocol in B: 15-gene diagnostic signature (minus mean z, z from A's
    mean/SD) and ESTIMATE stromal score (no parameters).
Writes capstone/results/risk_score_{genes,halfB}.csv, capstone/results/09_risk_score.log,
       capstone/figures/riskscore_km_halfB.png, capstone/figures/riskscore_calibration_halfB.png
"""
from pathlib import Path
import time as _time, warnings
from multiprocessing import Pool
import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.utils import concordance_index
from lifelines.statistics import multivariate_logrank_test
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from calibration import calibration_points, calibration_points_km

ROOT = Path(__file__).resolve().parents[2]
RES, FIG = ROOT / "capstone/results", ROOT / "capstone/figures"
SEED, TOP_N, HORIZON = 42, 50, 36.0
np.random.seed(SEED)
SIG15 = ["CA2", "DES", "PTN", "HSPB6", "BCHE", "CFL2", "GREM2", "PRPH",
         "TSPAN7", "B3GALT5", "CR2", "COLEC12", "MRGPRF", "CP", "GNAO1"]

am = pd.read_parquet(ROOT / "capstone/data/analysis_matrix.parquet")
coh = pd.read_csv(ROOT / "modules/module12/data/cohort.csv").set_index("patient").loc[am.index]
est = pd.read_csv(RES / "estimate_scores.csv", index_col="patient").loc[am.index]
ia, ib = train_test_split(am.index.to_numpy(), test_size=0.5, stratify=am["event"], random_state=SEED)
A, B = am.loc[ia], am.loc[ib]
GA = A.drop(columns=["time", "event"])


def fit_one(gene):                     # same per-gene fit and failure rules as 02_cox_univariate.py
    x = GA[gene].to_numpy(dtype=float); sd = x.std(ddof=0)
    if not np.isfinite(sd) or sd == 0:
        return {"gene": gene, "error": "zero variance"}
    d = pd.DataFrame({"time": A["time"].to_numpy(), "event": A["event"].to_numpy(), "z": (x - x.mean()) / sd})
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            s = CoxPHFitter().fit(d, "time", "event").summary.loc["z"]
        return {"gene": gene, "coef": s["coef"], "p": s["p"], "mean_A": x.mean(), "sd_A": sd, "error": None}
    except Exception as ex:            # noqa: BLE001
        return {"gene": gene, "error": f"{type(ex).__name__}"}


def cox1(t, e, x):
    d = pd.DataFrame({"time": t, "event": e, "x": (x - x.mean()) / x.std(ddof=0)})
    s = CoxPHFitter().fit(d, "time", "event").summary.loc["x"]
    return s["exp(coef)"], s["exp(coef) lower 95%"], s["exp(coef) upper 95%"], s["p"]


if __name__ == "__main__":
    lines = []
    def log(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); lines.append(s)

    log(f"[3] split (stratified on event, seed {SEED}): A n={len(A)}, events={int(A['event'].sum())}; "
        f"B n={len(B)}, events={int(B['event'].sum())}")
    t0 = _time.time()
    with Pool(8) as pool:
        res = pd.DataFrame(pool.map(fit_one, list(GA.columns), chunksize=200))
    fails = res[res["error"].notna()]
    log(f"[3] half-A Cox scan: {len(res)} genes in {_time.time() - t0:.0f} s; failures {len(fails)}"
        + (f" {fails['error'].value_counts().to_dict()}" if len(fails) else ""))
    ok = res[res["error"].isna()].sort_values("p").reset_index(drop=True)
    top = ok.head(TOP_N).copy()
    top.drop(columns="error").to_csv(RES / "risk_score_genes.csv", index=False)
    log(f"[3] top {TOP_N} in A: p {top['p'].min():.3g} .. {top['p'].max():.3g}; HR>1 for "
        f"{int((top['coef'] > 0).sum())}; overlap with Phase 1 full-cohort top 100: "
        f"{len(set(top['gene']) & set((RES / 'prognostic_set.txt').read_text().split()))}")

    def risk(df):
        Z = (df[top["gene"]] - top.set_index("gene")["mean_A"]) / top.set_index("gene")["sd_A"]
        return Z.values @ top["coef"].values

    rA, rB = risk(A), risk(B)
    m15, s15 = coh.loc[ia, SIG15].mean(), coh.loc[ia, SIG15].std(ddof=0)
    sig = lambda idx: -((coh.loc[idx, SIG15] - m15) / s15).mean(axis=1).to_numpy()
    scores_B = {"risk score (top 50, half-A coefficients)": rB,
                "15-gene diagnostic signature": sig(ib),
                "ESTIMATE stromal score": est.loc[ib, "stromal"].to_numpy()}
    tB, eB = B["time"].to_numpy(), B["event"].to_numpy()
    log("[3] half B, no refitting (HR per 1 SD of each score in B):")
    for name, x in scores_B.items():
        hr, lo, hi, p = cox1(tB, eB, x)
        c = concordance_index(tB, -x, eB)
        log(f"[3]   {name}: HR {hr:.3f} (95% CI {lo:.3f}-{hi:.3f}), p = {p:.3g}, Harrell c = {c:.3f} (pre-specified direction: higher score = higher risk)")
    log(f"[3]   for reference, risk score in A (training half, optimistic): Harrell c = "
        f"{concordance_index(A['time'], -rA, A['event']):.3f}")

    # ---- calibration: Cox on the score in A -> predicted 36-month event probability in B -----
    cphA = CoxPHFitter().fit(pd.DataFrame({"time": A["time"].values, "event": A["event"].values, "r": rA}),
                             "time", "event")
    pB = 1 - cphA.predict_survival_function(pd.DataFrame({"r": rB}), times=[HORIZON]).iloc[0].to_numpy()
    log(f"[3] calibration model (fitted in A only): coef on score = {cphA.params_['r']:.3f}; "
        f"predicted 36-month event probability in B: median {np.median(pB):.3f}, range {pB.min():.3f}-{pB.max():.3f}")
    cal = calibration_points_km(tB, eB, pB, HORIZON, bins=3)
    log("[3] calibration at 36 months, half-B score tertiles (calibration_points binning, KM observed):")
    for r_, lab in zip(cal, ["low", "intermediate", "high"]):
        log(f"[3]   {lab}: n={r_['n']}, events={r_['events']}, predicted {r_['pred']:.3f}, "
            f"KM observed {r_['obs']:.3f} (95% CI {r_['obs_lo']:.3f}-{r_['obs_hi']:.3f})")
    y36 = ((tB <= HORIZON) & (eB == 1)).astype(float)
    _, naive = calibration_points(y36, pB, bins=3)
    log(f"[3] NOT USED, shown to explain the adaptation: verbatim calibration_points with y = death by 36 mo "
        f"(censored treated as alive) gives observed {np.round(naive, 3).tolist()}, biased low by censoring "
        f"({int(((tB < HORIZON) & (eB == 0)).sum())} of {len(tB)} B patients censored before 36 months)")

    terc = pd.qcut(rB, 3, labels=["low", "intermediate", "high"])
    lr = multivariate_logrank_test(tB, terc, eB)
    log(f"[3] log-rank across half-B risk tertiles: p = {lr.p_value:.3g}")
    pd.DataFrame({"patient": ib, "time": tB, "event": eB, "risk_score": rB, "tertile": terc, "pred_36mo_event": pB,
                  "signature15": scores_B["15-gene diagnostic signature"],
                  "stromal": scores_B["ESTIMATE stromal score"]}).to_csv(RES / "risk_score_halfB.csv", index=False)

    # ---- figures --------------------------------------------------------------------------------
    INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
    TC = {"low": "#257de0", "intermediate": "#8c8c8c", "high": "#eb6d1e"}
    plt.rcParams.update({"font.size": 14, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2})
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    for g in ["low", "intermediate", "high"]:
        m = np.asarray(terc == g)
        KaplanMeierFitter().fit(tB[m], eB[m], label=f"{g} (n={m.sum()}, {int(eB[m].sum())} deaths)") \
            .plot_survival_function(ax=ax, ci_show=False, color=TC[g], linewidth=2)
    ax.axvline(HORIZON, color=INK2, ls=":", lw=1)
    ax.set_xlabel("Months"); ax.set_ylabel("Overall survival")
    ax.set_title("Half B: survival by risk-score tertile", loc="left", fontsize=15, color=INK)
    ax.text(0.02, 0.04, f"Score built in half A only; log-rank p = {lr.p_value:.2f}", transform=ax.transAxes,
            fontsize=11, color=INK)
    ax.grid(color=GRID, lw=0.8); ax.set_axisbelow(True); ax.set_ylim(0, 1.02)
    for s in ["top", "right"]: ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=11, loc="upper right")
    fig.tight_layout(); fig.savefig(FIG / "riskscore_km_halfB.png", dpi=300); plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.8, 5.4))
    lim = max(0.6, max(r_["obs_hi"] for r_ in cal) + 0.05)
    ax.plot([0, lim], [0, lim], color=INK2, ls="--", lw=1)
    for r_, lab in zip(cal, ["low", "intermediate", "high"]):
        ax.errorbar(r_["pred"], r_["obs"], yerr=[[r_["obs"] - r_["obs_lo"]], [r_["obs_hi"] - r_["obs"]]],
                    fmt="o", ms=9, color=TC[lab], capsize=4, lw=1.5, label=f"{lab} tertile (n={r_['n']})")
    ax.set_xlim(0, lim); ax.set_ylim(0, lim)
    ax.set_xlabel("Predicted 36-month death probability"); ax.set_ylabel("Observed (Kaplan-Meier)")
    ax.set_title("Half B: 36-month calibration", loc="left", fontsize=15, color=INK)
    ax.grid(color=GRID, lw=0.8); ax.set_axisbelow(True)
    for s in ["top", "right"]: ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=11, loc="upper left")
    fig.text(0.01, 0.01, "Bars: KM 95% CI. Prediction from a Cox model fitted in half A.", fontsize=9, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(FIG / "riskscore_calibration_halfB.png", dpi=300); plt.close(fig)
    log(f"[3] figures: {FIG / 'riskscore_km_halfB.png'}, {FIG / 'riskscore_calibration_halfB.png'}")
    (RES / "09_risk_score.log").write_text("\n".join(lines) + "\n")

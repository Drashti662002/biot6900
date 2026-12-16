"""Capstone Phase 5, section 2: random 15-gene signature null for the Module 12 log-rank (Venet et al. 2011).

1,000 random 15-gene sets drawn without replacement from the 18,601 filtered genes (seed 42). Each set is
scored by the Module 12 rule (minus the mean of 15 z-scored log2(TPM+1) values, z with ddof=0), split into
tertiles with pd.qcut, and tested with the three-group log-rank. The c-index of the continuous score is
computed as concordance_index(time, -score, event), i.e. in the pre-specified direction (higher score =
higher risk). Because a random set's direction is arbitrary, a direction-free version, max(c, 1 - c), is
also reported (variant 2, labelled).
Note: the real signature's 15 genes include 3 (BCHE, PRPH, GNAO1) that are not in the filtered pool; its
score is computed from cohort.csv exactly as in Module 12.
Writes capstone/results/random_signature_null.csv, capstone/results/11_random_signature_null.log,
       capstone/figures/random_signature_null_logrank.png
"""
from pathlib import Path
import time as _time
import numpy as np
import pandas as pd
from lifelines.statistics import multivariate_logrank_test
from lifelines.utils import concordance_index
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
RES, FIG = ROOT / "capstone/results", ROOT / "capstone/figures"
SEED, N_SETS, K = 42, 1000, 15
SIG15 = ["CA2", "DES", "PTN", "HSPB6", "BCHE", "CFL2", "GREM2", "PRPH",
         "TSPAN7", "B3GALT5", "CR2", "COLEC12", "MRGPRF", "CP", "GNAO1"]
rng = np.random.default_rng(SEED)

lines = []
def log(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)

am = pd.read_parquet(ROOT / "capstone/data/analysis_matrix.parquet")
coh = pd.read_csv(ROOT / "modules/module12/data/cohort.csv").set_index("patient").loc[am.index]
T, E = am["time"].to_numpy(), am["event"].to_numpy()
X = am.drop(columns=["time", "event"])
Z = ((X - X.mean()) / X.std(ddof=0)).to_numpy()
genes = X.columns.to_numpy()


def evaluate(score):
    terc = pd.qcut(score, 3, labels=["low", "intermediate", "high"], duplicates="drop")
    p = multivariate_logrank_test(T, terc, E).p_value
    return p, concordance_index(T, -score, E)


mine = -((coh[SIG15] - coh[SIG15].mean()) / coh[SIG15].std(ddof=0)).mean(axis=1).to_numpy()
p_mine, c_mine = evaluate(mine)
log(f"[2] my signature (Module 12 rule, 455 patients): log-rank p = {p_mine:.4f} (Module 12: 0.1024), "
    f"c-index = {c_mine:.4f} (pre-specified direction, higher score = higher risk; lifelines' model "
    f"concordance reports the complement, {1 - c_mine:.4f})")

t0 = _time.time(); rows = []
for i in range(N_SETS):
    idx = rng.choice(len(genes), K, replace=False)
    p, c = evaluate(-Z[:, idx].mean(axis=1))
    rows.append(dict(set=i, p=p, c=c, genes=";".join(genes[idx])))
null = pd.DataFrame(rows)
null.to_csv(RES / "random_signature_null.csv", index=False)
log(f"[2] {N_SETS} random {K}-gene sets from {len(genes)} filtered genes, seed {SEED}: {_time.time() - t0:.0f} s")

q = null["p"].quantile([0.05, 0.25, 0.5, 0.75, 0.95]).round(4).to_dict()
log(f"[2] null log-rank p: quantiles {q}; mean {null['p'].mean():.4f}")
log(f"[2] fraction p < 0.05: {(null['p'] < 0.05).mean():.3f} ({int((null['p'] < 0.05).sum())}/{N_SETS}); "
    f"fraction p < {p_mine:.4f} (mine): {(null['p'] < p_mine).mean():.3f} ({int((null['p'] < p_mine).sum())}/{N_SETS})")
log(f"[2] my signature's log-rank p sits at the {100 * (null['p'] <= p_mine).mean():.1f}th percentile of the null "
    f"(share of random sets with p <= mine)")
log(f"[2] variant 1, pre-specified direction: null c-index quantiles "
    f"{null['c'].quantile([0.05, 0.5, 0.95]).round(4).to_dict()}; my c = {c_mine:.4f} at the "
    f"{100 * (null['c'] <= c_mine).mean():.1f}th percentile")
cd, cdm = np.maximum(null["c"], 1 - null["c"]), max(c_mine, 1 - c_mine)
log(f"[2] variant 2, direction-free max(c, 1-c): null quantiles {cd.quantile([0.05, 0.5, 0.95]).round(4).to_dict()}; "
    f"mine = {cdm:.4f} at the {100 * (cd <= cdm).mean():.1f}th percentile")

INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
plt.rcParams.update({"font.size": 14, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2})
fig, ax = plt.subplots(figsize=(7.2, 4.8))
ax.hist(null["p"], bins=np.linspace(0, 1, 41), color="#257de0", alpha=0.85, edgecolor="white", linewidth=0.8)
ax.axvline(p_mine, color="#eb6d1e", lw=2.5)
ax.axvline(0.05, color=INK2, lw=1, ls=":")
ax.text(p_mine + 0.015, ax.get_ylim()[1] * 0.92, f"15-gene signature\np = {p_mine:.3f}\n"
        f"({100 * (null['p'] <= p_mine).mean():.0f}th percentile)", color=INK, fontsize=11, va="top",
        bbox=dict(facecolor="white", edgecolor="#e7e7e7", boxstyle="round,pad=0.3"))
ax.set_xlabel("Three-group log-rank p (tertiles)"); ax.set_ylabel("Random 15-gene sets")
ax.set_title(f"Log-rank p for {N_SETS} random 15-gene signatures, TCGA-COAD", loc="left", fontsize=14, color=INK)
ax.grid(color=GRID, lw=0.8); ax.set_axisbelow(True)
for s in ["top", "right"]: ax.spines[s].set_visible(False)
fig.text(0.01, 0.01, f"Dotted line: p = 0.05 ({100 * (null['p'] < 0.05).mean():.1f}% of random sets below). "
         f"Score rule identical to Module 12. Seed {SEED}.", fontsize=9, color=INK2)
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(FIG / "random_signature_null_logrank.png", dpi=300); plt.close(fig)
log(f"[2] figure: {FIG / 'random_signature_null_logrank.png'}")
(RES / "11_random_signature_null.log").write_text("\n".join(lines) + "\n")

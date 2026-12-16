"""Capstone Phase 2, sections 6b-6d: reproduce the Module 12 score, correlate with ESTIMATE (P2),
and per-gene / sub-score drivers (P2b).

Reads  modules/module 12 /data/cohort.csv, capstone/results/estimate_scores.csv,
       capstone/data/analysis_matrix.parquet, capstone/results/prognostic_set.txt
Writes capstone/results/signature_scores.csv, capstone/results/p2b_per_gene.csv,
       capstone/results/05_signature_purity.log,
       capstone/figures/signature_vs_stromal.png, capstone/figures/signature_vs_immune.png
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from lifelines import CoxPHFitter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "capstone/results"; FIG = ROOT / "capstone/figures"
FIG.mkdir(parents=True, exist_ok=True)
np.random.seed(42)   # nothing here is random; set for the project rule

SIG15 = ["CA2", "DES", "PTN", "HSPB6", "BCHE", "CFL2", "GREM2", "PRPH",
         "TSPAN7", "B3GALT5", "CR2", "COLEC12", "MRGPRF", "CP", "GNAO1"]
# Prior annotation supplied by the investigator (NOT data-derived)
GROUP_STROMAL = ["DES", "HSPB6", "MRGPRF", "COLEC12", "CR2", "PTN", "GREM2", "TSPAN7", "CFL2"]
GROUP_EPITH = ["CA2", "B3GALT5", "CP"]

lines = []
def log(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)

z = lambda d: (d - d.mean()) / d.std(ddof=0)

# ---- 6b: reproduce Module 12 score from cohort.csv's 15 columns --------------
coh = pd.read_csv(ROOT / "modules/module 12 /data/cohort.csv").dropna(subset=["time", "event"])
coh = coh.set_index("patient")
coh["signature"] = -z(coh[SIG15]).mean(axis=1)
tert = pd.qcut(coh["signature"], 3, labels=["low", "intermediate", "high"])
tab = coh.groupby(tert, observed=True)["event"].agg(n="size", deaths="sum").astype(int)
log("[6b] signature = -mean of 15 z-scored log2(TPM+1) columns from cohort.csv (z with ddof=0, as Module 12)")
log("[6b] tertiles:\n" + tab.to_string())
ok = tab["n"].tolist() == [152, 151, 152] and tab["deaths"].tolist() == [40, 26, 36]
log(f"[6b] reproduces Module 12 (n 152/151/152, deaths 40/26/36): {'YES' if ok else 'NO'}")
if not ok:
    (RES / "05_signature_purity.log").write_text("\n".join(lines) + "\n")
    sys.exit("6b failed: score does not reproduce Module 12. Stopping.")

# ---- assemble per-patient table ------------------------------------------------
est = pd.read_csv(RES / "estimate_scores.csv", index_col="patient")
am = pd.read_parquet(ROOT / "capstone/data/analysis_matrix.parquet")
prog = (RES / "prognostic_set.txt").read_text().split()
coh["prognostic_mean_z"] = z(am[prog]).mean(axis=1).reindex(coh.index)
coh["sub_stromal_group"] = -z(coh[GROUP_STROMAL]).mean(axis=1)
coh["sub_epithelial_group"] = -z(coh[GROUP_EPITH]).mean(axis=1)
d = coh.join(est, how="inner")
log(f"[join] patients with signature and ESTIMATE scores: {len(d)}")
d[["time", "event", "signature", "prognostic_mean_z", "sub_stromal_group", "sub_epithelial_group",
   "stromal", "immune", "estimate"]].to_csv(RES / "signature_scores.csv")


def sp(a, b):
    r = spearmanr(d[a], d[b]); return r.statistic, r.pvalue, len(d)


# ---- 6c: P2 correlations ---------------------------------------------------------
log("[6c] Spearman, two-sided")
for a, b in [("signature", "stromal"), ("signature", "immune"), ("signature", "estimate"),
             ("prognostic_mean_z", "stromal"), ("prognostic_mean_z", "immune")]:
    rho, p, n = sp(a, b)
    log(f"[6c]   {a} vs {b}: rho = {rho:.3f}, p = {p:.3g}, n = {n}")

# figures
INK, INK2, GRID, BLUE = "#191919", "#666666", "#e7e7e7", "#257de0"
plt.rcParams.update({"font.size": 14, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2})
for col, label in [("stromal", "ESTIMATE stromal score"), ("immune", "ESTIMATE immune score")]:
    rho, p, n = sp("signature", col)
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    ax.scatter(d[col], d["signature"], s=36, color=BLUE, alpha=0.75, edgecolor="white", linewidth=0.8)
    ax.grid(color=GRID, linewidth=0.8); ax.set_axisbelow(True)
    for s in ["top", "right"]: ax.spines[s].set_visible(False)
    ax.set_xlabel(label)
    ax.set_ylabel("15-gene signature score")
    ax.set_title(f"Signature vs {col} score, TCGA-COAD", fontsize=15, color=INK, loc="left")
    ptxt = f"{p:.1e}" if p < 1e-3 else f"{p:.3f}"
    ax.text(0.03, 0.04, f"Spearman ρ = {rho:.2f}\np = {ptxt}\nn = {n}", transform=ax.transAxes,
            ha="left", va="bottom", color=INK, fontsize=13,
            bbox=dict(facecolor="white", edgecolor=GRID, boxstyle="round,pad=0.4"))
    fig.tight_layout(); fig.savefig(FIG / f"signature_vs_{col}.png", dpi=300); plt.close(fig)
log(f"[6c] figures: {FIG / 'signature_vs_stromal.png'}, {FIG / 'signature_vs_immune.png'}")

# ---- 6d: P2b per-gene and sub-scores ---------------------------------------------
rows = []
for g in SIG15:
    r = spearmanr(d[g], d["stromal"])
    grp = ("stromal/muscle/neuronal" if g in GROUP_STROMAL else "epithelial" if g in GROUP_EPITH
           else "not testable (filtered from Cox scan; in cohort.csv)")
    rows.append({"gene": g, "prior_group": grp, "rho_vs_stromal": r.statistic, "p": r.pvalue, "n": len(d)})
pg = pd.DataFrame(rows).sort_values("rho_vs_stromal", ascending=False)
pg.to_csv(RES / "p2b_per_gene.csv", index=False)
log("[6d] per-gene Spearman vs ESTIMATE stromal (gene expression, log2(TPM+1); groups are the investigator's "
    "PRIOR annotation, not data-derived):\n" + pg.to_string(index=False, float_format=lambda v: f"{v:.3g}"))

log("[6d] sub-scores (-mean z of group genes, same sign convention as the signature); grouping is a PRIOR "
    "annotation, not data-derived; Cox HR per 1 SD of the sub-score")
for col, genes in [("sub_stromal_group", GROUP_STROMAL), ("sub_epithelial_group", GROUP_EPITH)]:
    rho, p, n = sp(col, "stromal")
    cd = pd.DataFrame({"time": d["time"], "event": d["event"], "x": z(d[col])})
    s = CoxPHFitter().fit(cd, "time", "event").summary.loc["x"]
    log(f"[6d]   {col} ({len(genes)} genes: {', '.join(genes)}): vs stromal rho = {rho:.3f}, p = {p:.3g}, n = {n}; "
        f"Cox HR = {s['exp(coef)']:.3f} (95% CI {s['exp(coef) lower 95%']:.3f}-{s['exp(coef) upper 95%']:.3f}), "
        f"p = {s['p']:.3g}")

(RES / "05_signature_purity.log").write_text("\n".join(lines) + "\n")

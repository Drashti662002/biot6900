"""Capstone Phase 4, section 1: tractability priors for the diagnostic 15 vs the prognostic top 100.

Embeddings: ESM C 300M (esmc_300m, 960-d), NOT ESM-2. They came PRECOMPUTED in the Module 3 Canvas
data pack (shared/module3_pack/, manifest.json); no embedding was generated here.
Model: the Module 3 prior exactly as built in modules/module3/BIOT6900_Module3_Assignment.ipynb (cells 2-10):
StandardScaler + LogisticRegression(C=0.05, max_iter=5000); evaluation = out-of-fold AUROC with
GroupKFold(5) on family_group for any_clinical; priors = sm_clinical and ab_clinical fitted on the
training panel with every scored gene removed.

Writes capstone/results/tractability_scores.csv, capstone/results/07_tractability.log,
       capstone/figures/tractability_p_sm.png
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.metrics import roc_auc_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
PACK = ROOT / "shared/module3_pack"
RES, FIG = ROOT / "capstone/results", ROOT / "capstone/figures"
np.random.seed(42)   # project rule; the Module 3 pipeline itself is deterministic (GroupKFold, lbfgs)
SIG15 = ["CA2", "DES", "PTN", "HSPB6", "BCHE", "CFL2", "GREM2", "PRPH",
         "TSPAN7", "B3GALT5", "CR2", "COLEC12", "MRGPRF", "CP", "GNAO1"]
PROG = (RES / "prognostic_set.txt").read_text().split()

lines = []
def log(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)


def make_model():                     # Module 3 cell 2, verbatim
    return make_pipeline(StandardScaler(), LogisticRegression(C=0.05, max_iter=5000))


def family_auroc(X, y, groups):       # Module 3 evaluate(), family-split half
    p = cross_val_predict(make_model(), X, np.asarray(y).astype(int), cv=GroupKFold(5), groups=groups,
                          method="predict_proba")[:, 1]
    return roc_auc_score(np.asarray(y).astype(int), p)


panel = pd.read_csv(PACK / "panel.tsv", sep="\t")
X_panel = np.load(PACK / "panel_emb_main.npy").astype("float32")
prot = pd.read_csv(PACK / "proteome.tsv", sep="\t", usecols=["gene", "accession"])
X_prot = np.load(PACK / "proteome_emb_main.npy").astype("float32")
assert len(panel) == len(X_panel) and len(prot) == len(X_prot)
log(f"[1] embeddings: ESM C 300M (esmc_300m), provided precomputed in the Module 3 data pack; "
    f"panel {X_panel.shape}, proteome {X_prot.shape}")

# ---- gate: reproduce Module 3 (only the 15 held out) -----------------------------
keep15 = ~panel["gene"].isin(SIG15).to_numpy()
auc15 = family_auroc(X_panel[keep15], panel.loc[keep15, "any_clinical"], panel.loc[keep15, "family_group"])
log(f"[1] GATE Module 3 reproduction: training panel {keep15.sum()} (15 held out), family-split AUROC "
    f"(any_clinical) = {auc15:.3f}; Module 3 printed 0.751 -> {'MATCH' if round(auc15, 3) == 0.751 else 'DIFFERS'}")
if round(auc15, 3) != 0.751:
    (RES / "07_tractability.log").write_text("\n".join(lines) + "\n")
    raise SystemExit("AUROC does not reproduce Module 3; stopping.")

# ---- scoring model: every scored gene held out (Module 3's leakage rule) ---------
scored = set(SIG15) | set(PROG)
keep = ~panel["gene"].isin(scored).to_numpy()
held = sorted(set(panel["gene"]) & scored)
auc_all = family_auroc(X_panel[keep], panel.loc[keep, "any_clinical"], panel.loc[keep, "family_group"])
log(f"[1] scoring model: held out every scored gene present in the panel ({len(held)}: {', '.join(held)}); "
    f"training panel {keep.sum()}; family-split AUROC (any_clinical) = {auc_all:.3f} (same settings)")
m_sm = make_model().fit(X_panel[keep], panel.loc[keep, "sm_clinical"].astype(int))
m_ab = make_model().fit(X_panel[keep], panel.loc[keep, "ab_clinical"].astype(int))
prot["p_sm"] = m_sm.predict_proba(X_prot)[:, 1]
prot["p_ab"] = m_ab.predict_proba(X_prot)[:, 1]
prot["in_training_panel"] = prot["gene"].isin(panel.loc[keep, "gene"])

row = prot.set_index("gene")
out = []
for name, genes in [("diagnostic15", SIG15), ("prognostic100", PROG)]:
    mapped = [g for g in genes if g in row.index]
    unm = [g for g in genes if g not in row.index]
    log(f"[1] {name}: {len(mapped)} of {len(genes)} map to a proteome row; unmapped ({len(unm)}): {', '.join(unm) or 'none'}")
    for g in mapped:
        out.append({"set": name, "gene": g, "accession": row.loc[g, "accession"],
                    "p_sm": row.loc[g, "p_sm"], "p_ab": row.loc[g, "p_ab"]})
sc = pd.DataFrame(out)
sc.to_csv(RES / "tractability_scores.csv", index=False)

d15 = sc[sc["set"] == "diagnostic15"]; dpr = sc[sc["set"] == "prognostic100"]
for col in ["p_sm", "p_ab"]:
    u = mannwhitneyu(d15[col], dpr[col], alternative="two-sided")
    log(f"[1] {col}: diagnostic mean {d15[col].mean():.3f} median {d15[col].median():.3f} (n={len(d15)}); "
        f"prognostic mean {dpr[col].mean():.3f} median {dpr[col].median():.3f} (n={len(dpr)}); "
        f"proteome median {prot[col].median():.3f} (n={len(prot)}); Mann-Whitney U = {u.statistic:.1f}, p = {u.pvalue:.3g}")
m3 = {"CA2": .770, "DES": .001, "PTN": .042, "HSPB6": .062, "BCHE": .736, "CFL2": .525, "GREM2": .021, "PRPH": .001,
      "TSPAN7": .754, "B3GALT5": .040, "CR2": .142, "COLEC12": .010, "MRGPRF": .010, "CP": .402, "GNAO1": .103}
diff = max(abs(d15.set_index("gene").loc[g, "p_sm"] - v) for g, v in m3.items())
log(f"[1] check: diagnostic p_sm vs Module 3 cell 10 (model trained with only the 15 held out): max |diff| = {diff:.3f}")
log("[1] top prognostic genes by p_sm:\n" + dpr.nlargest(8, "p_sm")[["gene", "p_sm", "p_ab"]]
    .to_string(index=False, float_format=lambda v: f"{v:.3f}"))
log("[1] note: proteome background includes the training-panel proteins, scored in-sample")

# ---- figure ----------------------------------------------------------------------
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
C_BG, C_D, C_P = "#b0b0b0", "#257de0", "#eb6d1e"
plt.rcParams.update({"font.size": 14, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2})
fig, ax = plt.subplots(figsize=(7.2, 4.8))
bins = np.linspace(0, 1, 26)
ax.hist(prot["p_sm"], bins=bins, density=True, color=C_BG, alpha=0.55, label=f"Proteome (n={len(prot):,})")
ax.hist(dpr["p_sm"], bins=bins, density=True, histtype="step", linewidth=2.2, color=C_P,
        label=f"Prognostic top 100, mapped (n={len(dpr)})")
ax.hist(d15["p_sm"], bins=bins, density=True, histtype="step", linewidth=2.2, color=C_D,
        label=f"Diagnostic 15 (n={len(d15)})")
u = mannwhitneyu(d15["p_sm"], dpr["p_sm"], alternative="two-sided")
ax.set_xlabel("Predicted small-molecule tractability (p_sm)"); ax.set_ylabel("Density")
ax.set_title("Small-molecule tractability prior by gene set", loc="left", fontsize=15, color=INK)
ax.grid(color=GRID, linewidth=0.8); ax.set_axisbelow(True)
for s in ["top", "right"]: ax.spines[s].set_visible(False)
ax.legend(frameon=False, fontsize=11, loc="upper right")
ax.text(0.98, 0.55, f"Diagnostic vs prognostic\nMann-Whitney p = {u.pvalue:.2f}", transform=ax.transAxes,
        ha="right", va="top", fontsize=11, color=INK)
fig.text(0.01, 0.01, "ESM C 300M embeddings (precomputed, Module 3 data pack); Module 3 logistic prior",
         fontsize=9, color=INK2)
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(FIG / "tractability_p_sm.png", dpi=300); plt.close(fig)
log(f"[1] figure: {FIG / 'tractability_p_sm.png'}")

(RES / "07_tractability.log").write_text("\n".join(lines) + "\n")

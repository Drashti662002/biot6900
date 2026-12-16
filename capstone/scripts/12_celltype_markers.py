"""Capstone Phase 9: marker-based cell-type scoring (not deconvolution: no reference signature matrix is fitted).

Tests the section 7 compartment assignment (08_knowledge_graph.py: Spearman rho with ESTIMATE stromal and
immune scores, threshold 0.40) against per-cell-type marker scores. It is an extension. It does not change
the section 7 assignment, which is read from results/kg_extended_nodes.csv as committed.

Marker lists: capstone/data/celltype_markers/*.txt, PanglaoDB (Franzen et al., Database 2019), human
entries, not colon-specific. Scoring: the ESTIMATE single-sample enrichment port (estimate_ssgsea.estimate_es)
run once per list on the 455 x 18,601 log2(TPM+1) matrix.

Rules fixed before running:
  - Sanity gate (run first): fibroblast and smooth-muscle scores must correlate positively with ESTIMATE
    stromal score, and T-cell and B-cell scores with ESTIMATE immune score (Spearman rho > 0 and p < 0.05).
    If any fails, the script stops before producing any other result.
  - A gene's strongest association is its highest (signed) Spearman rho across the seven scores.
  - Unassigned if that top rho <= 0.20, or if the top two rhos are within 0.05 of each other.
  - Cell type -> section 7 compartment: fibroblasts, smooth muscle, endothelium -> stroma/muscle;
    macrophages, T cells, B cells -> immune; epithelium -> epithelium.
Writes capstone/results/12_celltype_markers.log, results/celltype_scores.csv,
       results/celltype_gene_correlations.csv, figures/celltype_marker_heatmap.png
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from estimate_ssgsea import estimate_es

ROOT = Path(__file__).resolve().parents[2]
RES, FIG = ROOT / "capstone/results", ROOT / "capstone/figures"
MK = ROOT / "capstone/data/celltype_markers"
np.random.seed(42)
SIG15 = ["CA2", "DES", "PTN", "HSPB6", "BCHE", "CFL2", "GREM2", "PRPH",
         "TSPAN7", "B3GALT5", "CR2", "COLEC12", "MRGPRF", "CP", "GNAO1"]
TYPES = {"fibroblasts": "Fibroblasts", "smooth_muscle": "Smooth muscle", "endothelium": "Endothelium",
         "macrophages": "Macrophages", "t_cells": "T cells", "b_cells": "B cells", "epithelium": "Epithelium"}
TO_COMP = {"fibroblasts": "stroma/muscle", "smooth_muscle": "stroma/muscle", "endothelium": "stroma/muscle",
           "macrophages": "immune", "t_cells": "immune", "b_cells": "immune", "epithelium": "epithelium"}
WEAK, GAP = 0.20, 0.05

lines = []
def log(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)
def save_log():
    (RES / "12_celltype_markers.log").write_text("\n".join(lines) + "\n")

# ---- 1. marker lists -----------------------------------------------------------------------
am = pd.read_parquet(ROOT / "capstone/data/analysis_matrix.parquet")
X = am.drop(columns=["time", "event"]).T            # genes x patients
markers = {}
for t in TYPES:
    g = [l.strip() for l in (MK / f"{t}.txt").read_text().splitlines() if l.strip() and not l.startswith("#")]
    found = [x for x in g if x in X.index]
    markers[t] = found
    log(f"[1] {TYPES[t]}: {len(g)} markers, {len(found)} found in the {X.shape[0]}-gene matrix "
        f"({100 * len(found) / len(g):.0f}%){'  <- FEWER THAN HALF FOUND' if len(found) < len(g) / 2 else ''}")
log("[1] source: PanglaoDB (Franzen et al., Database 2019), human entries; not colon-specific. "
    "No cell type was dropped: PanglaoDB has a list for all seven.")
allm = pd.Series([g for t in TYPES for g in markers[t]])
log(f"[1] genes in more than one list: {int(allm.duplicated(keep=False).groupby(allm).any().sum())}")

cox = pd.read_csv(RES / "cox_univariate.csv").set_index("gene")
prog20 = cox.sort_values("rank").head(20).index.tolist()
for name, gs in [("diagnostic 15", SIG15), ("top-20 prognostic", prog20)]:
    hits = {g: [TYPES[t] for t in TYPES if g in markers[t]] for g in gs}
    hits = {g: v for g, v in hits.items() if v}
    log(f"[1] {name} genes that are themselves markers in a list (their rho with that score is partly circular): "
        f"{hits or 'none'}")

# ---- 2. scoring ----------------------------------------------------------------------------
log("[2] method: ESTIMATE single-sample enrichment (estimate_ssgsea.estimate_es, rank-normalised, weight^0.25, "
    "summed running difference), one score per found-marker list per tumour, on the 18,601-gene matrix")
S = pd.DataFrame({t: estimate_es(X, markers[t]) for t in TYPES})
S.index.name = "patient"
log(f"[2] scored {len(S)} tumours x {S.shape[1]} cell types")

# ---- 3. sanity gate ------------------------------------------------------------------------
est = pd.read_csv(RES / "estimate_scores.csv", index_col="patient").loc[S.index]
ok = True
for t, ref in [("fibroblasts", "stromal"), ("smooth_muscle", "stromal"), ("t_cells", "immune"), ("b_cells", "immune")]:
    r = spearmanr(S[t], est[ref])
    passed = r.statistic > 0 and r.pvalue < 0.05
    ok &= passed
    log(f"[3] sanity: {TYPES[t]} vs ESTIMATE {ref}: rho = {r.statistic:.3f}, p = {r.pvalue:.3g} -> "
        f"{'PASS' if passed else 'FAIL'}")
if not ok:
    log("[3] SANITY CHECK FAILED: stopping before any other result.")
    save_log(); sys.exit("sanity check failed")
log("[3] sanity check passed")
log("[3] for context, every cell-type score vs ESTIMATE stromal / immune (Spearman rho): " + "; ".join(
    f"{TYPES[t]} {spearmanr(S[t], est['stromal']).statistic:.2f} / {spearmanr(S[t], est['immune']).statistic:.2f}"
    for t in TYPES))
S.to_csv(RES / "celltype_scores.csv")

# ---- 4. gene x cell-type correlations ------------------------------------------------------
coh = pd.read_csv(ROOT / "modules/module12/data/cohort.csv").set_index("patient")
nodes = pd.read_csv(RES / "kg_extended_nodes.csv").set_index("name")


def expr(g):
    if g in SIG15:          # all 15 from cohort.csv, as in 08 (3 are absent from the filtered matrix)
        return coh.loc[S.index, g]
    return am.loc[S.index, g]


rows = []
for gset, gs in [("diagnostic", SIG15), ("prognostic", prog20)]:
    for g in gs:
        x = expr(g)
        rec = {"gene": g, "set": gset, "section7_compartment": nodes.loc[g, "compartment"]}
        for t in TYPES:
            r = spearmanr(x, S[t])
            rec[f"rho_{t}"], rec[f"p_{t}"] = r.statistic, r.pvalue
        rhos = sorted(((rec[f"rho_{t}"], t) for t in TYPES), reverse=True)
        (r1, t1), (r2, t2) = rhos[0], rhos[1]
        rec.update(top_celltype=TYPES[t1], top_rho=r1, second_celltype=TYPES[t2], second_rho=r2)
        if r1 <= WEAK:
            rec["call"], rec["reason"] = "unassigned", f"top rho {r1:.2f} <= {WEAK}"
        elif r1 - r2 < GAP:
            rec["call"], rec["reason"] = "unassigned", f"top two within {GAP} ({TYPES[t1]} {r1:.2f}, {TYPES[t2]} {r2:.2f})"
        else:
            rec["call"], rec["reason"] = TYPES[t1], ""
        rec["call_compartment"] = TO_COMP[t1] if rec["call"] != "unassigned" else ""
        rec["agreement"] = ("unassigned" if rec["call"] == "unassigned"
                            else "agree" if rec["call_compartment"] == rec["section7_compartment"] else "disagree")
        rows.append(rec)
C = pd.DataFrame(rows)
C.to_csv(RES / "celltype_gene_correlations.csv", index=False)

fmt = lambda v: f"{v:.3g}"
d = C[C["set"] == "diagnostic"]
tab = d[["gene"] + [c for t in TYPES for c in (f"rho_{t}", f"p_{t}")]].copy()
tab.columns = ["gene"] + [f"{TYPES[t]} {k}" for t in TYPES for k in ("rho", "p")]
log("[4.1] diagnostic 15 x cell-type scores, Spearman rho and p (n = 455):\n" + tab.to_string(index=False, float_format=fmt))
cols = ["gene", "section7_compartment", "top_celltype", "top_rho", "second_celltype", "second_rho", "call",
        "call_compartment", "agreement", "reason"]
log("[4.2] diagnostic 15, strongest association and call:\n" + d[cols].to_string(index=False, float_format=fmt))
a = d["agreement"].value_counts()
log(f"[4.3] diagnostic 15 vs section 7: agree {a.get('agree', 0)}, disagree {a.get('disagree', 0)}, "
    f"unassigned {a.get('unassigned', 0)}")
log(f"[4.3] disagree: {d.loc[d['agreement'] == 'disagree', ['gene', 'section7_compartment', 'call']].values.tolist()}")
log(f"[4.3] unassigned: {d.loc[d['agreement'] == 'unassigned', ['gene', 'section7_compartment', 'reason']].values.tolist()}")
for g in ["CP", "TSPAN7", "PRPH", "GNAO1"]:
    r = d.set_index("gene").loc[g]
    log(f"[4.3] {g}: section 7 {r['section7_compartment']}; top {r['top_celltype']} {r['top_rho']:.3f}, "
        f"second {r['second_celltype']} {r['second_rho']:.3f}; call {r['call']} ({r['agreement']})")
log("[4.3] PRPH and GNAO1: there is no neuronal marker list here, so a neuronal identity cannot be tested.")

p = C[C["set"] == "prognostic"]
log("[4.4] top-20 prognostic, strongest association and call:\n" + p[cols].to_string(index=False, float_format=fmt))
a = p["agreement"].value_counts()
log(f"[4.4] top-20 prognostic vs section 7 (all 20 were 'epithelium', i.e. correlates with neither): "
    f"agree {a.get('agree', 0)}, disagree {a.get('disagree', 0)}, unassigned {a.get('unassigned', 0)}")
log(f"[4.4] top-20 calls: {p['call'].value_counts().to_dict()}; top cell type regardless of call: "
    f"{p['top_celltype'].value_counts().to_dict()}")
log(f"[4.4] top-20 top rho: median {p['top_rho'].median():.3f}, range {p['top_rho'].min():.3f} to {p['top_rho'].max():.3f}")
log(f"[4.5] unassigned genes (rule: top rho <= {WEAK}, or top two within {GAP}): {C.loc[C['call'] == 'unassigned', 'gene'].size} "
    f"of {len(C)}")

# ---- 5. figure -----------------------------------------------------------------------------
M = C.set_index("gene")[[f"rho_{t}" for t in TYPES]]
M.columns = list(TYPES.values())
fig, ax = plt.subplots(figsize=(8.5, 13))
v = np.nanmax(np.abs(M.to_numpy()))
im = ax.imshow(M.to_numpy(), cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto")
ax.set_xticks(range(M.shape[1]), M.columns, rotation=35, ha="right", fontsize=12)
labels = [f"{g}  ({C.set_index('gene').loc[g, 'call'] if C.set_index('gene').loc[g, 'call'] != 'unassigned' else 'unassigned'})"
          for g in M.index]
ax.set_yticks(range(M.shape[0]), labels, fontsize=10.5)
nd = len(SIG15)
ax.axhline(nd - 0.5, color="black", lw=2)
ax.text(M.shape[1] - 0.45, (nd - 1) / 2, "Diagnostic 15", rotation=270, va="center", ha="left", fontsize=13, fontweight="bold")
ax.text(M.shape[1] - 0.45, nd + (len(prog20) - 1) / 2, "Top-20 prognostic", rotation=270, va="center", ha="left",
        fontsize=13, fontweight="bold")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        ax.text(j, i, f"{M.iat[i, j]:.2f}", ha="center", va="center", fontsize=8.5,
                color="white" if abs(M.iat[i, j]) > 0.6 * v else "black")
cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.09)
cb.set_label("Spearman rho, gene expression vs cell-type marker score", fontsize=11)
ax.set_title("Marker-based cell-type scoring (PanglaoDB markers, ssGSEA), n = 455 tumours\n"
             "Row label = call; unassigned if top rho <= 0.20 or top two within 0.05", fontsize=12)
fig.tight_layout()
fig.savefig(FIG / "celltype_marker_heatmap.png", dpi=300)
log(f"[5] figure: {FIG / 'celltype_marker_heatmap.png'}")
save_log()

"""Capstone Phase 4, section 2: Module 7 knowledge graph rebuilt in NetworkX (no Neo4j) and extended.

PROVENANCE (section 2a, capstone/results/kg_provenance.md): the Module 7 graph is MIXED, mostly
ILLUSTRATIVE. Only 16 of its 61 edges are data-backed; 45 were hand-entered, including every
"Reactome", "ChEMBL" and "HPO" edge. None of those three databases was queried. Hand-curated edges are
not database evidence.

Extension: gene nodes for the 15 diagnostic genes and the top 20 prognostic genes (Phase 1 Cox), with
attributes set / cox_hr / cox_fdr / rho_stromal, plus a DATA-DERIVED COMPARTMENT edge per gene. The
compartment comes from Spearman rho of the gene's expression with ESTIMATE stromal and immune scores
(Phase 2). It is not curated truth.
Writes capstone/results/kg_extended_{nodes,edges}.csv, capstone/results/08_knowledge_graph.log,
       capstone/figures/knowledge_graph_compartments.png
"""
from pathlib import Path
import numpy as np
import pandas as pd
import networkx as nx
from networkx.algorithms.community import greedy_modularity_communities
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[2]
M7 = ROOT / "modules/module 7"
RES, FIG = ROOT / "capstone/results", ROOT / "capstone/figures"
np.random.seed(42)
SIG15 = ["CA2", "DES", "PTN", "HSPB6", "BCHE", "CFL2", "GREM2", "PRPH",
         "TSPAN7", "B3GALT5", "CR2", "COLEC12", "MRGPRF", "CP", "GNAO1"]
RHO_T = 0.40          # compartment threshold on Spearman rho (stated, fixed before running)
# Edge `source` labels that kg_provenance.md (section 2a) classifies as data-backed: a queried database or a
# Module 2 output. Every other label (pharmacology, HPO, Reactome, ChEMBL, and the hand-assigned
# SNP->gene edges labelled "GWAS Catalog (Module 6 PRS)") is hand-entered.
DATA_BACKED_SOURCES = {"multi-omics (TCGA/CPTAC)", "somatic mutation (CPTAC)", "GWAS", "GWAS Catalog",
                       "CPTAC somatic (Module 2)"}

lines = []
def log(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)

# ---- rebuild Module 7 exactly (Starter cell 14 / 16 logic, from the exported CSVs) ----------
nodes = pd.read_csv(M7 / "nodes.csv"); edges = pd.read_csv(M7 / "edges.csv")
n_data = int(edges["source"].isin(DATA_BACKED_SOURCES).sum())
log("[2] provenance from edges.csv source labels: " + "; ".join(
    f"{k} {v} ({'data-backed' if k in DATA_BACKED_SOURCES else 'hand-entered'})"
    for k, v in edges["source"].value_counts().items()))
PROVENANCE = (f"Module 7 graph provenance: MIXED, mostly ILLUSTRATIVE ({n_data}/{len(edges)} edges data-backed; "
              "Reactome/ChEMBL/HPO edges hand-entered, not queried)")
log(f"[2] data-backed edges: {n_data} of {len(edges)}; hand-entered: {len(edges) - n_data}")
log("[2] " + PROVENANCE)
G = nx.DiGraph()
for r in nodes.to_dict("records"):
    G.add_node(r.pop("name"), **r)
for r in edges.to_dict("records"):
    G.add_edge(r.pop("src"), r.pop("dst"), **r)
pr = nx.pagerank(G)
top_all = max(pr, key=pr.get)
top = max((n for n in G if G.nodes[n]["kind"] == "gene"), key=pr.get)   # Module 7 cell 14 tabulated gene nodes only
log(f"[2] rebuild: PageRank top node overall = {top_all} {pr[top_all]:.4f}; Module 7 printed gene nodes only")
log(f"[2] rebuild: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges (Module 7: 54 / 61); "
    f"PageRank top gene {top} {pr[top]:.4f} (Module 7: KRAS 0.0377) -> "
    f"{'REPRODUCED' if (G.number_of_nodes(), G.number_of_edges(), top, round(pr[top], 4)) == (54, 61, 'KRAS', 0.0377) else 'DIFFERS'}")
comms0 = greedy_modularity_communities(G.to_undirected())
target = {"CR2", "DES", "MYH11", "Smooth muscle contraction", "Colon adenocarcinoma"}
hit0 = [sorted(c) for c in comms0 if target <= set(c)]
log(f"[2] rebuild communities: {len(comms0)} (Module 7: 10); community with {{CR2, DES, MYH11, Smooth muscle "
    f"contraction, Colon adenocarcinoma}}: {'REPRODUCED ' + str(hit0[0]) if hit0 else 'NOT FOUND'}")

# ---- gene attributes -----------------------------------------------------------------------
cox = pd.read_csv(RES / "cox_univariate.csv").set_index("gene")
prog20 = cox.sort_values("rank").head(20).index.tolist()
est = pd.read_csv(RES / "estimate_scores.csv", index_col="patient")
am = pd.read_parquet(ROOT / "capstone/data/analysis_matrix.parquet")
coh = pd.read_csv(ROOT / "modules/module12/data/cohort.csv").set_index("patient")
m7_genes = nodes.loc[nodes["kind"] == "gene", "name"].tolist()


def expr(g):
    if g in SIG15:            # all 15 from cohort.csv (3 are absent from the filtered matrix)
        return coh.loc[est.index, g]
    if g in am.columns:
        return am.loc[est.index, g]
    return None


def compartment(rs, ri):
    if rs >= RHO_T and rs >= ri: return "stroma/muscle"
    if ri >= RHO_T: return "immune"
    return "epithelium"       # tracks neither stromal nor immune content (tumour-cell/epithelial or unassigned)


attrs = {}
for g in dict.fromkeys(SIG15 + prog20 + m7_genes):
    s = ("diagnostic" if g in SIG15 else "prognostic" if g in prog20 else "module7")
    if g in SIG15 and g in prog20: s = "both"
    x = expr(g)
    rs = spearmanr(x, est["stromal"]).statistic if x is not None else np.nan
    ri = spearmanr(x, est["immune"]).statistic if x is not None else np.nan
    attrs[g] = dict(set=s, in_module7=g in m7_genes,
                    cox_hr=cox["HR"].get(g, np.nan), cox_fdr=cox["fdr_bh"].get(g, np.nan),
                    rho_stromal=rs, rho_immune=ri,
                    compartment=compartment(rs, ri) if np.isfinite(rs) else None)

# ---- extend --------------------------------------------------------------------------------
H = G.copy()
COMPS = ["epithelium", "stroma/muscle", "immune", "neural"]
for c in COMPS:
    H.add_node(c, kind="compartment")
n_new = 0
for g, a in attrs.items():
    if g not in H: n_new += 1; H.add_node(g, kind="gene")
    H.nodes[g].update(a)
    if a["compartment"]:
        H.add_edge(g, a["compartment"], rel="COMPARTMENT", confidence="data-derived", pvalue=None,
                   source=f"Spearman rho vs ESTIMATE stromal/immune, threshold {RHO_T}")
no_expr = [g for g, a in attrs.items() if a["compartment"] is None]
log(f"[2] extension: +{n_new} gene nodes (15 diagnostic, 3 already in Module 7: CA2, DES, CR2; 20 prognostic), "
    f"+4 compartment nodes; COMPARTMENT edges {sum(1 for *_, d in H.edges(data=True) if d.get('rel') == 'COMPARTMENT')}; "
    f"genes without expression in the tumour matrix (no compartment): {no_expr or 'none'}")
log(f"[2] extended graph: {H.number_of_nodes()} nodes, {H.number_of_edges()} edges")
log(f"[2] compartment rule (data-derived, not curated): stroma/muscle if rho_stromal >= {RHO_T} and >= rho_immune; "
    f"immune if rho_immune >= {RHO_T}; otherwise epithelium. 'neural' cannot be derived from ESTIMATE scores "
    f"and is left empty.")
ct = pd.DataFrame([dict(gene=g, **a) for g, a in attrs.items()])
log("[2] compartments by set:\n" + pd.crosstab(ct["set"], ct["compartment"].fillna("none")).to_string())
log("[2] diagnostic 15:\n" + ct[ct["set"] == "diagnostic"][["gene", "rho_stromal", "rho_immune", "compartment",
    "cox_hr", "cox_fdr"]].to_string(index=False, float_format=lambda v: f"{v:.3g}"))

pr2 = nx.pagerank(H)


def tie_groups(items):
    """Group (node, PageRank) pairs, highest first, into sets equal to 10 decimal places."""
    groups = []
    for n, v in sorted(items, key=lambda t: (-t[1], t[0])):
        if groups and round(groups[-1][0], 10) == round(v, 10):
            groups[-1][1].append(n)
        else:
            groups.append((v, [n]))
    return groups


def log_ranks(title, items, label, max_nodes=10):
    """Print ranks from 1 until rank max_nodes is covered, printing any tied group whole.
    No order is invented inside a tie: tied nodes are listed alphabetically."""
    out, rank = [], 1
    for v, ns in tie_groups(items):
        if len(ns) == 1:
            out.append(f"  rank {rank}: {ns[0]:28s} {v:.4f}  ({label(ns[0])})")
        else:
            out.append(f"  ranks {rank}-{rank + len(ns) - 1}: {len(ns)} nodes tie at {v:.4f} (listed "
                       f"alphabetically, order within the tie is arbitrary): "
                       + ", ".join(f"{n} ({label(n)})" for n in ns))
        rank += len(ns)
        if rank > max_nodes:
            break
    log(title + "\n" + "\n".join(out))


pr2 = nx.pagerank(H)
log_ranks("[2] PageRank, gene nodes (extended graph): ranks 1-4, then the whole group that holds rank 5",
          [(n, v) for n, v in pr2.items() if H.nodes[n].get("kind") == "gene"],
          lambda n: H.nodes[n].get("set"), max_nodes=5)
log_ranks("[2] PageRank, all node kinds (extended graph): ranks 1 onward until at least 10 nodes, ties kept whole",
          pr2.items(), lambda n: H.nodes[n].get("kind"))
comms = greedy_modularity_communities(H.to_undirected())
log(f"[2] extended communities: {len(comms)}")
for i, c in enumerate(comms):
    gs = {k: sorted(g for g in c if attrs.get(g, {}).get("set") == k) for k in ["diagnostic", "prognostic", "module7"]}
    log(f"  {i}: n={len(c)}; diagnostic {gs['diagnostic']}; prognostic {gs['prognostic']}; module7 {gs['module7']}; "
        f"other {sorted(n for n in c if n not in attrs)}")
hit = [c for c in comms if target <= set(c)]
log(f"[2] Module 7 smooth-muscle community in the extended graph: "
    f"{'present, with diagnostic genes ' + str(sorted(set(hit[0]) & set(SIG15))) if hit else 'NOT intact'}")
for g in sorted(target):
    ci = next(i for i, c in enumerate(comms) if g in c)
    log(f"  {g} -> community {ci}")

pd.DataFrame([dict(name=n, **d) for n, d in H.nodes(data=True)]).to_csv(RES / "kg_extended_nodes.csv", index=False)
pd.DataFrame([dict(src=u, dst=v, **d) for u, v, d in H.edges(data=True)]).to_csv(RES / "kg_extended_edges.csv", index=False)

# ---- figure: genes only, grouped by compartment, coloured by set ----------------------------
SETC = {"diagnostic": "#257de0", "prognostic": "#eb6d1e", "module7": "#8c8c8c"}
INK, INK2 = "#191919", "#666666"
show = [g for g in attrs if attrs[g]["compartment"]]
fig, ax = plt.subplots(figsize=(13, 6.6))
HEAD = {"epithelium": "epithelium\n(neither stromal nor immune)"}
xs = {"epithelium": 0, "stroma/muscle": 1, "immune": 2, "neural": 3}
for c, x in xs.items():
    members = sorted([g for g in show if attrs[g]["compartment"] == c],
                     key=lambda g: (["diagnostic", "module7", "prognostic"].index(attrs[g]["set"]), g))
    ax.add_patch(plt.Rectangle((x - 0.46, 3.4), 0.92, 19.2, facecolor="#f4f4f4", edgecolor="none", zorder=0))
    ax.text(x, 22.9, f"{HEAD.get(c, c)}\n(n={len(members)})", ha="center", va="bottom", fontsize=13, color=INK)
    ncol = 2 if len(members) > 22 else 1
    for i, g in enumerate(members):
        cx = x + (0 if ncol == 1 else (-0.22 if i % 2 == 0 else 0.22)); cy = 22 - (i // ncol if ncol > 1 else i) * (22 / max(len(members) / ncol, 22))
        ax.scatter(cx - 0.17 if ncol == 1 else cx - 0.17, cy, s=110, color=SETC[attrs[g]["set"]], edgecolor="white",
                   linewidth=1, zorder=3)
        ax.text((cx - 0.17) + 0.04, cy, g, va="center", fontsize=9.5, color=INK, zorder=4,
                fontweight="bold" if attrs[g]["in_module7"] and attrs[g]["set"] == "diagnostic" else "normal")
    if not members:
        ax.text(x, 13, "not derivable from\nESTIMATE scores", ha="center", va="center", fontsize=11, color=INK2)
ax.set_xlim(-0.55, 3.55); ax.set_ylim(0.5, 26.5); ax.axis("off")
fig.suptitle("Knowledge-graph genes grouped by data-derived compartment", x=0.02, ha="left", fontsize=16, color=INK)
ax.legend(handles=[Line2D([], [], marker="o", ls="", markersize=10, color=v, label=k) for k, v in
                   [("diagnostic 15", SETC["diagnostic"]), ("prognostic top 20", SETC["prognostic"]),
                    ("Module 7 genes", SETC["module7"])]],
          loc="lower left", bbox_to_anchor=(0.0, 0.02), ncol=3, frameon=False, fontsize=11)
fig.text(0.01, 0.012, f"Compartment: Spearman rho with ESTIMATE stromal/immune score, threshold {RHO_T} (data-derived, "
         f"not curated). Edges and non-gene nodes omitted for clarity. Bold = also in Module 7. {PROVENANCE}.",
         fontsize=8.5, color=INK2, wrap=True)
fig.savefig(FIG / "knowledge_graph_compartments.png", dpi=300, bbox_inches="tight"); plt.close(fig)
log(f"[2] figure: {FIG / 'knowledge_graph_compartments.png'} (dropped: all edges, all non-gene nodes; "
    f"{len(no_expr)} genes without expression)")

(RES / "08_knowledge_graph.log").write_text("\n".join(lines) + "\n")

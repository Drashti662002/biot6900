"""Capstone audit (Phase 6): independent re-computation of three headline numbers.

It imports nothing from capstone/scripts. ESTIMATE, the three-group log-rank test and Harrell's c are
written out here from their definitions, not called from lifelines. Inputs: cohort.csv, analysis_matrix.parquet
(built by scripts/01_build_matrix.py), the ESTIMATE stromal gene list, and, for check 3 only, the committed
half-A coefficients in results/risk_score_genes.csv.

What it verifies, and the expected values:
  1. Spearman rho of the Module 12 signature with an independently coded ESTIMATE stromal score: -0.759
  2. three-group log-rank p across Module 12 signature tertiles (152/151/152, deaths 40/26/36): 0.1024
  3. half-B Harrell's c of the top-50 risk score: 0.552
     scripts/09_risk_score.py uses lifelines' pair definition. That definition also counts a pair whose times
     are tied when the second patient is censored, and it gives 0.552. Excluding those pairs (strictly later
     time only) gives 0.553. Both are printed.
     Check 3 reuses the committed half-A coefficients. It re-derives the split, standardisation and
     concordance, but not the top-50 gene selection.

Run from the repository root:  python capstone/audit/independent_checks.py .
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from sklearn.model_selection import train_test_split

R = Path(sys.argv[1])
S = ["CA2","DES","PTN","HSPB6","BCHE","CFL2","GREM2","PRPH","TSPAN7","B3GALT5","CR2","COLEC12","MRGPRF","CP","GNAO1"]
coh = pd.read_csv(R / "modules/module12/data/cohort.csv").set_index("patient")
am = pd.read_parquet(R / "capstone/data/analysis_matrix.parquet")

# ---------- check 1: Spearman(signature, stromal) with an independent vectorised ESTIMATE ----------
def sig_score(df):
    v = df[S].to_numpy(float); return -((v - v.mean(0)) / v.std(0)).mean(1)
gs = [l.strip() for l in open(R / "capstone/data/estimate_signatures/stromal_signature.txt") if l.strip() and not l.startswith("#")]
X = am.drop(columns=["time", "event"])
genes = X.columns.to_numpy(); M = X.to_numpy(float)                # patients x genes
n = M.shape[1]; hit = np.isin(genes, gs); nh = hit.sum()
ranks = np.apply_along_axis(stats.rankdata, 1, M) * 10000 / n
stromal = np.empty(len(M))
for i in range(len(M)):
    o = np.argsort(-ranks[i], kind="stable"); h = hit[o]; w = ranks[i][o] ** 0.25
    stromal[i] = np.sum(np.cumsum(h * w) / w[h].sum() - np.cumsum(~h) / (n - nh))
sig = sig_score(coh.loc[am.index])
rho = np.corrcoef(stats.rankdata(sig), stats.rankdata(stromal))[0, 1]
print(f"check 1: Spearman(signature, independent stromal) = {rho:.6f}  (expected -0.759)")

# ---------- check 2: hand-coded three-group log-rank on Module 12 tertiles ----------
c = coh.dropna(subset=["time", "event"]); s = sig_score(c)
q1, q2 = np.quantile(s, [1/3, 2/3]); grp = np.where(s <= q1, 0, np.where(s <= q2, 1, 2))   # pd.qcut is right-closed
t, e = c["time"].to_numpy(), c["event"].to_numpy().astype(int)
O = np.zeros(3); Ex = np.zeros(3); V = np.zeros((3, 3))
for tt in np.unique(t[e == 1]):
    at = t >= tt; nj = np.array([(at & (grp == g)).sum() for g in range(3)]); N = nj.sum()
    dj = np.array([((t == tt) & (e == 1) & (grp == g)).sum() for g in range(3)]); D = dj.sum()
    O += dj; Ex += D * nj / N
    if N > 1:
        V += D * (N - D) / (N - 1) * (np.diag(nj / N) - np.outer(nj, nj) / N**2)
u = (O - Ex)[:2]; chi = u @ np.linalg.solve(V[:2, :2], u)
print(f"check 2: tertile n {np.bincount(grp).tolist()}, deaths {[int(e[grp == g].sum()) for g in range(3)]}, "
      f"log-rank chi2 = {chi:.4f}, p = {stats.chi2.sf(chi, 2):.4f}  (expected 0.1024)")

# ---------- check 3: half-B Harrell's c, hand-coded ----------
ia, ib = train_test_split(am.index.to_numpy(), test_size=0.5, stratify=am["event"], random_state=42)
g50 = pd.read_csv(R / "capstone/results/risk_score_genes.csv")
B = am.loc[ib]; zB = (B[g50["gene"]].to_numpy() - g50["mean_A"].to_numpy()) / g50["sd_A"].to_numpy()
r = zB @ g50["coef"].to_numpy(); tb, eb = B["time"].to_numpy(), B["event"].to_numpy().astype(int)
def harrell(tied_censored):
    conc = ties = perm = 0
    for i in range(len(tb)):
        if not eb[i]: continue
        for j in range(len(tb)):
            # comparable pair: i died before j's time; optionally also j censored at i's death time
            if tb[j] > tb[i] or (tied_censored and j != i and tb[j] == tb[i] and not eb[j]):
                perm += 1
                if r[i] > r[j]: conc += 1
                elif r[i] == r[j]: ties += 1
    return (conc + 0.5 * ties) / perm, perm
c_ll, n_ll = harrell(True); c_st, n_st = harrell(False)
print(f"check 3: half-B n={len(ib)} events={eb.sum()}, Harrell c = {c_ll:.6f} with lifelines' pair definition "
      f"({n_ll} pairs; expected 0.552); {c_st:.6f} counting strictly later times only ({n_st} pairs)")

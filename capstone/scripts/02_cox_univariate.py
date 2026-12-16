"""Capstone Phase 1, step 4: univariate Cox per gene, BH FDR, PROGNOSTIC_SET (top 100 by p).

Reads  capstone/data/analysis_matrix.parquet
Writes capstone/results/cox_univariate.csv     every gene tested, ranked by p
       capstone/results/prognostic_set.txt     top 100 genes by p
       capstone/results/02_cox_univariate.log
"""
from pathlib import Path
import time, warnings
from multiprocessing import Pool
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "capstone/results"
SIG15 = ["CA2", "DES", "PTN", "HSPB6", "BCHE", "CFL2", "GREM2", "PRPH",
         "TSPAN7", "B3GALT5", "CR2", "COLEC12", "MRGPRF", "CP", "GNAO1"]
TOP_N = 100

am = pd.read_parquet(ROOT / "capstone/data/analysis_matrix.parquet")
T = am["time"].to_numpy(); E = am["event"].to_numpy()
G = am.drop(columns=["time", "event"])


def fit_one(gene):
    x = G[gene].to_numpy(dtype=float)
    sd = x.std(ddof=0)
    if not np.isfinite(sd) or sd == 0:
        return {"gene": gene, "error": "zero variance"}
    d = pd.DataFrame({"time": T, "event": E, "z": (x - x.mean()) / sd})
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error")          # convergence / separation warnings count as failures
            s = CoxPHFitter().fit(d, "time", "event").summary.loc["z"]
        return {"gene": gene, "coef": s["coef"], "HR": s["exp(coef)"],
                "HR_lower95": s["exp(coef) lower 95%"], "HR_upper95": s["exp(coef) upper 95%"],
                "p": s["p"], "error": None}
    except Exception as ex:                         # noqa: BLE001
        return {"gene": gene, "error": f"{type(ex).__name__}: {str(ex)[:120]}"}


def bh(p):
    p = np.asarray(p); n = len(p); o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1); return out


if __name__ == "__main__":
    lines = []
    def log(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); lines.append(s)

    log(f"[input] {am.shape[0]} patients, {G.shape[1]} genes, {int(E.sum())} events; "
        f"time unit = months; {int((T <= 0).sum())} patients with time = 0 kept (as in Module 12)")
    t0 = time.time()
    with Pool(8) as pool:
        res = pool.map(fit_one, list(G.columns), chunksize=200)
    log(f"[run] {len(res)} fits in {time.time() - t0:.0f} s (8 processes)")

    df = pd.DataFrame(res)
    fail = df[df["error"].notna()]
    log(f"[run] failures: {len(fail)}")
    if len(fail):
        log("[run] failure reasons:", fail["error"].str.split(":").str[0].value_counts().to_dict())
        log("[run] failed genes:", ", ".join(fail["gene"].head(50)) + (" ..." if len(fail) > 50 else ""))

    ok = df[df["error"].isna()].drop(columns="error").copy()
    ok["fdr_bh"] = bh(ok["p"])
    ok = ok.sort_values("p").reset_index(drop=True)
    ok.insert(0, "rank", np.arange(1, len(ok) + 1))
    ok["in_prognostic_set"] = ok["rank"] <= TOP_N
    ok["in_diagnostic15"] = ok["gene"].isin(SIG15)
    ok.to_csv(RES / "cox_univariate.csv", index=False)

    n05 = int((ok["fdr_bh"] < 0.05).sum()); n10 = int((ok["fdr_bh"] < 0.10).sum())
    log(f"[fdr] BH over {len(ok)} genes tested: FDR < 0.05: {n05}; FDR < 0.10: {n10}")
    log(f"[fdr] smallest raw p = {ok['p'].min():.3g}; smallest FDR = {ok['fdr_bh'].min():.3g}")

    top = ok.head(TOP_N)
    (RES / "prognostic_set.txt").write_text("\n".join(top["gene"]) + "\n")
    log(f"[set] PROGNOSTIC_SET = top {TOP_N} by p: raw p {top['p'].min():.3g} .. {top['p'].max():.3g}; "
        f"FDR {top['fdr_bh'].min():.3g} .. {top['fdr_bh'].max():.3g}")
    log(f"[set] of the top {TOP_N}: {int((top['fdr_bh'] < 0.05).sum())} pass FDR 0.05, "
        f"{int((top['fdr_bh'] < 0.10).sum())} pass FDR 0.10")
    log(f"[set] direction in top {TOP_N}: HR>1 (higher expression = worse) {int((top['HR'] > 1).sum())}, "
        f"HR<1 {int((top['HR'] < 1).sum())}")
    log("[set] top 20:\n" + top.head(20)[["rank", "gene", "HR", "HR_lower95", "HR_upper95", "p", "fdr_bh"]]
        .to_string(index=False, float_format=lambda v: f"{v:.3g}"))

    # P1: overlap between the diagnostic 15 and PROGNOSTIC_SET
    tested15 = [g for g in SIG15 if g in set(ok["gene"])]
    overlap = sorted(set(SIG15) & set(top["gene"]))
    log(f"[P1] diagnostic 15 genes tested in the Cox scan: {len(tested15)} "
        f"(not tested, removed by expression filter: {sorted(set(SIG15) - set(tested15))})")
    log(f"[P1] overlap diagnostic 15 vs PROGNOSTIC_SET (top {TOP_N}): {len(overlap)} {overlap}")
    log("[P1] the 15 in the Cox ranking:\n" + ok[ok["in_diagnostic15"]][["rank", "gene", "HR", "p", "fdr_bh"]]
        .to_string(index=False, float_format=lambda v: f"{v:.3g}"))

    (RES / "02_cox_univariate.log").write_text("\n".join(lines) + "\n")

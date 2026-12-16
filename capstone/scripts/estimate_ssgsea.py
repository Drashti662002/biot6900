"""ESTIMATE single-sample enrichment, ported line for line from estimateScore() in the
ESTIMATE R package v1.0.13 (R/estimateScore.R; Yoshihara et al., Nat Commun 2013;4:2612).

Per sample:
  1. rank-normalise expression across genes: rank(x, ties = average) * 10000 / n_genes
  2. order genes by that value, descending (stable, as R's order())
  3. weight = value ** 0.25 for genes in the set; hits step up by weight / sum(weight),
     misses step down by 1 / n_misses
  4. ES = sum over the running difference (Fn - F0)   (ESTIMATE sums it, not max deviation)
ESTIMATE score = stromal ES + immune ES.
Run as a script, it checks the port against the package's own example output.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata

SIG_DIR = Path(__file__).resolve().parents[1] / "data/estimate_signatures"


def read_signature(name):
    lines = (SIG_DIR / f"{name}_signature.txt").read_text().splitlines()
    return [g.strip() for g in lines if g.strip() and not g.startswith("#")]


def estimate_es(expr: pd.DataFrame, gene_set) -> pd.Series:
    """expr: genes x samples. Returns one enrichment score per sample."""
    genes = expr.index.to_numpy()
    in_set = np.isin(genes, list(gene_set))
    n = len(genes); nh = int(in_set.sum()); nm = n - nh
    out = {}
    for s in expr.columns:
        r = rankdata(expr[s].to_numpy(), method="average") * 10000 / n
        o = np.argsort(-r, kind="stable")
        tag = in_set[o]
        w = np.abs(r[o]) ** 0.25
        fn = np.cumsum(np.where(tag, w, 0.0)) / w[tag].sum()
        f0 = np.cumsum(~tag) / nm
        out[s] = float(np.sum(fn - f0))
    return pd.Series(out)


def estimate_scores(expr: pd.DataFrame) -> pd.DataFrame:
    st = estimate_es(expr, read_signature("stromal"))
    im = estimate_es(expr, read_signature("immune"))
    return pd.DataFrame({"stromal": st, "immune": im, "estimate": st + im})


if __name__ == "__main__":
    # validation against the R package's bundled example (ovarian, Affymetrix)
    import sys
    ext = Path(sys.argv[1])        # .../estimate/inst/extdata
    x = pd.read_csv(ext / "sample_input.txt", sep="\t", index_col=0)
    common = pd.read_csv(ext / "common_genes.txt", sep="\t")["GeneSymbol"]
    x = x.loc[x.index.intersection(common)]            # filterCommonGenes()
    mine = estimate_scores(x)
    ref = pd.read_csv(ext / "sample_estimate.gct", sep="\t", skiprows=2, index_col=0).drop(columns="Description").T
    ref.columns = ["stromal", "immune", "estimate", "purity"][: ref.shape[1]]
    out = [f"[6] ESTIMATE port vs the R package's own example output (estimate 1.0.13, R-Forge tarball "
           f"estimate_1.0.13.tar.gz, inst/extdata: sample_input.txt -> filterCommonGenes -> sample_estimate.gct)"]
    diffs = {}
    for c in ["stromal", "immune", "estimate"]:
        diffs[c] = np.abs(mine[c] - ref[c].astype(float)).max()
        out.append(f"{c}: max |mine - R package| = {diffs[c]:.2e} over {len(ref)} samples ({x.shape[0]} genes)")
    out.append(f"overall max |difference| = {max(diffs.values()):.2e}")
    print("\n".join(out))
    (Path(__file__).resolve().parents[1] / "results/estimate_ssgsea_validation.log").write_text("\n".join(out) + "\n")

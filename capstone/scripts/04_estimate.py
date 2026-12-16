"""Capstone Phase 2, section 6: ESTIMATE stromal / immune scores.

Primary (b): ssGSEA port of the ESTIMATE R package (estimate_ssgsea.py), run on the
             filtered 18,601-gene tumour matrix (log2(TPM+1)).
Secondary (a): precomputed TCGA colorectal RNA-Seq V2 scores from the MD Anderson
             ESTIMATE site, compared by Spearman.
Writes capstone/results/estimate_scores.csv, capstone/results/04_estimate.log
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from estimate_ssgsea import estimate_scores, read_signature

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "capstone/results"
np.random.seed(42)   # nothing here is random; set for the project rule

lines = []
def log(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)

am = pd.read_parquet(ROOT / "capstone/data/analysis_matrix.parquet")
X = am.drop(columns=["time", "event"]).T          # genes x patients
for name in ["stromal", "immune"]:
    gs = read_signature(name)
    found = [g for g in gs if g in X.index]
    log(f"[6] {name} signature: {len(gs)} genes, {len(found)} found in the {X.shape[0]}-gene matrix; "
        f"missing: {sorted(set(gs) - set(found))}")
    sig15 = ["CA2", "DES", "PTN", "HSPB6", "BCHE", "CFL2", "GREM2", "PRPH",
             "TSPAN7", "B3GALT5", "CR2", "COLEC12", "MRGPRF", "CP", "GNAO1"]
    log(f"[6] diagnostic 15 genes in the {name} signature: {sorted(set(sig15) & set(gs)) or 'none'}")

sc = estimate_scores(X)
sc.index.name = "patient"
sc.to_csv(RES / "estimate_scores.csv")
log(f"[6] scored {len(sc)} patients on {X.shape[0]} genes")
log("[6] summary:\n" + sc.describe().round(1).to_string())

# ---- (a) MD Anderson precomputed scores --------------------------------
mda = pd.read_csv(ROOT / "capstone/data/estimate_mdanderson/colorectal_adenocarcinoma_RNAseqV2.txt",
                  sep="\t", comment="#")
log(f"[6a] MD Anderson table: {len(mda)} rows, sample types {mda['ID'].str[13:15].value_counts().to_dict()}")
mda = mda[mda["ID"].str[13:15] == "01"].copy()
mda["patient"] = mda["ID"].str[:12]
log(f"[6a] duplicated participants among -01 rows: {int(mda['patient'].duplicated().sum())}")
mda = mda.drop_duplicates("patient").set_index("patient")
m = sc.join(mda[["Stromal_score", "Immune_score", "ESTIMATE_score"]], how="inner")
log(f"[6a] matched by 12-char barcode: {len(m)} of {len(sc)} patients")
for mine, theirs in [("stromal", "Stromal_score"), ("immune", "Immune_score"), ("estimate", "ESTIMATE_score")]:
    r = spearmanr(m[mine], m[theirs])
    log(f"[6a] Spearman recomputed {mine} vs MD Anderson {theirs}: rho = {r.statistic:.3f}, "
        f"p = {r.pvalue:.3g}, n = {len(m)}")
log("[6a] note: MD Anderson scores come from TCGA RNA-Seq V2 (RSEM, the legacy pipeline) after ESTIMATE's "
    "10,412 common-gene filter; ours come from GDC STAR TPM on 18,601 genes, so absolute values are not comparable")

(RES / "04_estimate.log").write_text("\n".join(lines) + "\n")

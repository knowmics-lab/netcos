#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Known-answer test of the per-instance RGES: our K-S statistic and RGES on Bin
Chen 2017's own inputs, against his per-instance scores.

Design
------
`connectivity_score.bin_chen_connectivity` is called once per LINCS signature
on exactly the two inputs `RGES_computation_cmpd_all.R` builds, so the gene
space, the disease signature and the drug ranking are his and only the K-S and
RGES arithmetic is ours:

  drug signature    the 978 x 66 511 landmark z-score matrix
                    `lincs_signatures_cmpd_landmark.RData`, one column per
                    signature. His `rank(-1 * z, ties.method="random")` puts
                    the largest z at position 1; `rank_genes` sorts descending
                    and does the same, except for ties (see below).
  disease signature `<disease>_sig.csv` restricted to its `landmark` column,
                    split into up and down by the sign of log2FoldChange.
                    That file is already filtered to padj < 1e-3 and
                    |log2FoldChange| > 1.5, and the 150-gene cap of his script
                    never binds on the landmark subset (73 / 83 / 65 genes).
  reference         the `cmap_score` column of `all_lincs_score.csv`.

The denominator of the K-S statistic is the whole drug signature, 978 genes on
both sides, not the disease/drug intersection.

Ties
----
Every column of the z-score matrix carries tied values (the scores are rounded
to four decimals and clipped at +-10), on average about 15 of 978. His script
breaks them with `ties.method="random"` and sets no seed, so his per-instance
scores are not reproducible run to run, by his code or by any other. A single
tie swapped across a disease gene moves the score by exactly 1/978. This script
therefore reports, besides the agreement, how many signatures have a disease
gene inside a tie group, and whether every disagreement is a multiple of 1/978
confined to those signatures.

Inputs
------
conf.LINCS_BC_DATA/lincs_signatures_cmpd_landmark.RData
conf.BC_DISEASE_DATA/<disease>/<disease>_sig.csv
conf.BC_DISEASE_DATA/<disease>/all_lincs_score.csv
DISEASES and EXACT_TOLERANCE below.

Outputs
-------
conf.BINCHEN_VALIDATION_OUT_DIR:
    rges_binchen_inputs_summary.tsv     one row per disease
    rges_binchen_inputs_<disease>.tsv   one row per signature, both scores
conf.IMG_DIR/binchen2017_validation:
    rges_binchen_inputs_<disease>_scatter.png

Usage
-----
    cd src && PYTHONPATH=. python validations/binchen2017/compare_rges_binchen_inputs.py

Conventions
-----------
RGES keeps the Chen sign convention: most negative = strongest reversal.
Positions are 1-based and V is sorted before a and b are taken.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

THIS_DIR = Path(__file__).resolve().parent
SRC_DIR = THIS_DIR.parent.parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import conf  # noqa: E402
from connectivity_score import bin_chen_connectivity  # noqa: E402

DISEASES = ["LIHC", "BRCA", "COAD"]
# Largest |difference| counted as an exact match. Both sides are sums of a few
# hundred double-precision terms, so exact agreement means round-off.
EXACT_TOLERANCE = 1e-12
LANDMARK_RDATA = conf.LINCS_BC_DATA / "lincs_signatures_cmpd_landmark.RData"

OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR
IMG_DIR = conf.IMG_DIR / "binchen2017_validation"


def load_landmark_matrix():
    """Load Chen's landmark z-score matrix: genes x signatures."""
    import pyreadr

    res = pyreadr.read_r(str(LANDMARK_RDATA))
    mat = res["lincs_signatures"]
    mat.index = mat.index.astype(str)
    mat.columns = mat.columns.astype(str)
    return mat


def load_disease_landmark_signature(disease):
    """Chen's disease signature restricted to the landmark genes."""
    path = conf.BC_DISEASE_DATA / disease / f"{disease}_sig.csv"
    sig = pd.read_csv(path)
    sig = sig[sig["landmark"].notna()]
    out = sig[["GeneID", "log2FoldChange"]].copy()
    out.columns = ["gene_id", "value"]
    out["gene_id"] = out["gene_id"].astype(str)
    return out.reset_index(drop=True)


def tie_exposure(mat, sig_ids, disease_genes):
    """Per signature, whether a disease gene shares its z-score with any other
    gene. Those are the signatures whose score depends on how ties are broken.
    """
    gene_pos = {g: i for i, g in enumerate(mat.index)}
    rows = np.array([gene_pos[g] for g in disease_genes])
    exposed = np.zeros(len(sig_ids), dtype=bool)
    block = 2000
    for start in range(0, len(sig_ids), block):
        chunk = mat[sig_ids[start:start + block]].to_numpy()
        for k in range(chunk.shape[1]):
            col = chunk[:, k]
            vals, counts = np.unique(col, return_counts=True)
            tied = set(vals[counts > 1].tolist())
            exposed[start + k] = any(col[r] in tied for r in rows)
    return exposed


def run_disease(disease, mat):
    dz = load_disease_landmark_signature(disease)
    ref = pd.read_csv(conf.BC_DISEASE_DATA / disease / "all_lincs_score.csv",
                      usecols=["id", "cmap_score"], dtype={"id": str})
    missing = sorted(set(ref["id"]) - set(mat.columns))
    if missing:
        raise ValueError(
            f"{disease}: {len(missing)} signature ids of all_lincs_score.csv "
            f"are absent from the landmark matrix, e.g. {missing[:5]}"
        )
    absent = sorted(set(dz["gene_id"]) - set(mat.index))
    if absent:
        raise ValueError(
            f"{disease}: {len(absent)} landmark disease genes are absent from "
            f"the drug matrix, e.g. {absent[:5]}"
        )

    genes = mat.index.to_numpy()
    n_genes = len(genes)
    sig_ids = ref["id"].tolist()
    values = mat[sig_ids].to_numpy()          # genes x signatures

    mine = np.empty(len(sig_ids))
    for k in range(len(sig_ids)):
        drug = pd.DataFrame({"gene_id": genes, "value": values[:, k]})
        mine[k], _ = bin_chen_connectivity(dz, drug, id_col="gene_id",
                                           n_iterations=0)

    out = ref.assign(RGES_ours=mine).rename(columns={"cmap_score": "RGES_binchen"})
    out["difference"] = out["RGES_ours"] - out["RGES_binchen"]
    out["tie_exposed"] = tie_exposure(mat, sig_ids, dz["gene_id"].tolist())

    d = out["difference"].abs()
    exact = d <= EXACT_TOLERANCE
    # One swapped tie across a disease gene moves a or b by exactly 1/n_genes.
    quantum = 1.0 / n_genes
    near_multiple = (np.abs(d[~exact] / quantum
                            - np.round(d[~exact] / quantum)) < 1e-6)

    summary = {
        "disease": disease,
        "n_signatures": len(out),
        "n_genes_drug_signature": n_genes,
        "n_disease_genes": len(dz),
        "n_disease_up": int((dz["value"] > 0).sum()),
        "n_disease_down": int((dz["value"] < 0).sum()),
        "pearson_r": float(stats.pearsonr(out["RGES_ours"], out["RGES_binchen"])[0]),
        "spearman_rho": float(stats.spearmanr(out["RGES_ours"], out["RGES_binchen"])[0]),
        "max_abs_diff": float(d.max()),
        "mean_abs_diff": float(d.mean()),
        "n_exact": int(exact.sum()),
        "frac_exact": float(exact.mean()),
        "n_tie_exposed": int(out["tie_exposed"].sum()),
        "n_differing": int((~exact).sum()),
        "n_differing_and_tie_exposed": int((~exact & out["tie_exposed"]).sum()),
        "n_differing_not_tie_exposed": int((~exact & ~out["tie_exposed"]).sum()),
        "tie_quantum_1_over_n_genes": quantum,
        "n_differing_multiple_of_quantum": int(near_multiple.sum()),
    }
    return out, summary


def plot(out, disease):
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    ax.scatter(out["RGES_binchen"], out["RGES_ours"], s=4, alpha=0.3,
               edgecolors="none")
    lo = float(min(out["RGES_binchen"].min(), out["RGES_ours"].min()))
    hi = float(max(out["RGES_binchen"].max(), out["RGES_ours"].max()))
    ax.plot([lo, hi], [lo, hi], "k--", linewidth=1, alpha=0.7, label="y = x")
    ax.set_xlabel("BinChen per-instance RGES (all_lincs_score.csv)")
    ax.set_ylabel("NetCoS RGES on the same inputs")
    ax.set_title(f"{disease}: per-instance RGES, n = {len(out)}")
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(IMG_DIR / f"rges_binchen_inputs_{disease}_scatter.png", dpi=120)
    plt.close(fig)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"[load] {LANDMARK_RDATA}")
    mat = load_landmark_matrix()
    print(f"       {mat.shape[0]} genes x {mat.shape[1]} signatures")

    summaries = []
    for disease in DISEASES:
        out, summary = run_disease(disease, mat)
        out.to_csv(OUT_DIR / f"rges_binchen_inputs_{disease}.tsv",
                   sep="\t", index=False)
        plot(out, disease)
        summaries.append(summary)
        print(f"\n=== {disease} ===")
        for k, v in summary.items():
            print(f"  {k:35s} {v}")

    table = pd.DataFrame(summaries)
    table.to_csv(OUT_DIR / "rges_binchen_inputs_summary.tsv",
                 sep="\t", index=False)
    print(f"\nwritten: {OUT_DIR / 'rges_binchen_inputs_summary.tsv'}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Attributes the disagreement between our sRGES aggregation and Bin Chen 2017's
per-drug sRGES to the individual settings of their driver, establishes that
the dose/time offset mapping reproducing their values is unique, and measures
the same quantities against the per-drug table published as Supplementary
Data 6.

Design
------
Per-instance RGES is read from Bin Chen's own all_lincs_score.csv, so the
per-signature scoring is identical on both sides and only the aggregation can
differ. Two targets are used:

    bundle_csv  data/BinChen2017/data/data/<disease>/lincs_cancer_sRGES.csv,
                the per-drug file of the authors' data bundle, which their own
                sRGES_all_cmpds.R regenerates from all_lincs_score.csv
    SD6         data/BinChen2017/SD6.xlsx, the per-drug table published with
                the paper, for LIHC only. It is a different run: it differs
                from the bundle file for every drug and in instance count for
                40 of them, so it is reported but not reproduced.

Four configurations switch one setting of sRGES_all_cmpds.R at a time, holding
the offset mapping at `binchen_r`:

    no_cor_restricted   no cell-line cor weighting, per-drug mean taken over
                        the dose>0 / time in {6,24} window only
    cor_restricted      cor weighting on, same window
    no_cor_full         no cor weighting, per-drug mean over every instance
    cor_full            cor weighting on, per-drug mean over every instance
                        (the configuration of sRGES_all_cmpds.R)

Two more hold the driver at `cor_full` and change only the offset mapping, to
the semantically corrected bin assignment and to no offset at all.

The offset mapping is then identified exhaustively: holding the driver at
`cor_full`, each of the four (dose_bin, time_bin) cells is assigned,
independently, one of the four bucket means or no offset, and all 5**4 = 625
assignments are scored against the target. This is a stronger statement than
comparing three named mappings, which only fails to exclude the third.

A further table walks a chosen single-instance drug through the arithmetic, so
the difference between the configurations can be checked by hand.

Inputs
------
conf.BC_DISEASE_DATA/<disease>/all_lincs_score.csv      per-instance RGES
conf.BC_DISEASE_DATA/<disease>/lincs_cancer_sRGES.csv   bundle per-drug sRGES
conf.BC_DISEASE_DATA/<disease>/cell_line_<disease>_tacle.csv  per-cell-line cor
conf.BC_DISEASE_DATA/raw/cell_line_lincs_ccle.csv       CCLE -> LINCS cell ids
conf.DATA_DIR/BinChen2017/SD6.xlsx                      published per-drug table
DISEASES, WALK_DRUG, WALK_DISEASE, UNIQUENESS_TOLERANCE below.

Outputs
-------
conf.BINCHEN_VALIDATION_OUT_DIR:
    srges_replication_attribution.tsv   one row per (target, disease, configuration)
    srges_offset_uniqueness.tsv         one row per reproducing assignment, per disease
    srges_replication_handwalk.tsv      one row per step of the hand walk

Usage
-----
    cd src && PYTHONPATH=. python validations/binchen2017/srges_replication_attribution.py

Conventions
-----------
sRGES keeps the RGES sign convention: most negative = strongest reversal.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

THIS_DIR = Path(__file__).resolve().parent
SRC_DIR = THIS_DIR.parent.parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import conf  # noqa: E402
from sRGES import build_reference_diff, compute_sRGES  # noqa: E402
from loader import (  # noqa: E402
    load_binchen_all_lincs_score,
    load_reference_full_sRGES,
    cor_weights_for_disease,
)

DISEASES = ["LIHC", "BRCA", "COAD"]
WALK_DISEASE = "LIHC"
WALK_DRUG = "BRD-K91617567"   # a single-instance drug: the walk is one row

# (configuration name, cor weighting, restrict aggregation set, offset mapping)
CONFIGS = [
    ("no_cor_restricted", False, True, "binchen_r"),
    ("cor_restricted", True, True, "binchen_r"),
    ("no_cor_full", False, False, "binchen_r"),
    ("cor_full", True, False, "binchen_r"),
    ("cor_full__corrected_offsets", True, False, "corrected"),
    ("cor_full__no_offsets", True, False, "none"),
]

# The four (dose_bin, time_bin) cells of getsRGES, and the five values each
# can be given: the four bucket means of the correction model, or nothing.
OFFSET_CELLS = [("low", "short"), ("low", "long"),
                ("high", "short"), ("high", "long")]
OFFSET_BUCKETS = ["high 24", "high 6", "low 24", "low 6", "no offset"]
# Largest per-drug |difference| at which an assignment counts as reproducing.
UNIQUENESS_TOLERANCE = 1e-12

OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR

SD6_PATH = conf.DATA_DIR / "BinChen2017" / "SD6.xlsx"
SD6_DISEASE = "LIHC"          # SD6 carries the LIHC predictions only
SD6_SHEET = "lincs_cancer_sRGES.csv"
SD6_HEADER_ROW = 2            # rows 0-1 are the supplement's title and a blank


def load_sd6():
    """Load the per-drug sRGES table published as Supplementary Data 6."""
    sd6 = pd.read_excel(SD6_PATH, sheet_name=SD6_SHEET, header=SD6_HEADER_ROW)
    return sd6.rename(columns={sd6.columns[0]: "row_index"})


def attribution_rows(disease, ref, target_name):
    inp = load_binchen_all_lincs_score(disease)
    weights = cor_weights_for_disease(disease)
    rows = []
    for name, use_cor, restrict, mode in CONFIGS:
        my = compute_sRGES(
            inp, score_col="RGES",
            cell_lines=None,
            cell_line_weights=(weights if use_cor else None),
            apply_cor_weight=use_cor,
            filter_is_gold=False,
            srges_diff_mode=mode,
            restrict_to_valid_dose_time=restrict,
        )
        m = my.merge(ref, on="pert_iname", suffixes=("_mine", "_ref"))
        d = (m["sRGES_mine"] - m["sRGES_ref"]).abs()
        rows.append({
            "target": target_name,
            "disease": disease,
            "configuration": name,
            "cor_weighting": use_cor,
            "aggregation_set": "dose>0 & time in {6,24}" if restrict else "all instances",
            "offset_mapping": mode,
            "n_drugs_joined": len(m),
            "n_instances_aggregated": int(my["n"].sum()),
            "n_instances_reference": int(ref["n"].sum()),
            "n_drugs_instance_count_differs": int((m["n_mine"] != m["n_ref"]).sum()),
            "pearson_r": float(stats.pearsonr(m["sRGES_mine"], m["sRGES_ref"])[0]),
            "spearman_rho": float(stats.spearmanr(m["sRGES_mine"], m["sRGES_ref"])[0]),
            "max_abs_diff": float(d.max()),
            "mean_abs_diff": float(d.mean()),
            "top10_overlap": len(set(m.nsmallest(10, "sRGES_mine").index)
                                 & set(m.nsmallest(10, "sRGES_ref").index)) / 10,
            "top100_overlap": len(set(m.nsmallest(100, "sRGES_mine").index)
                                  & set(m.nsmallest(100, "sRGES_ref").index)) / 100,
        })
    return rows


def offset_uniqueness_rows(disease):
    """Score all 5**4 assignments of offsets to dose/time cells.

    The driver is held at `cor_full`; only the mapping from the four
    (dose_bin, time_bin) cells to the bucket means varies. Returns one row per
    assignment that reproduces the target, plus the count examined.
    """
    import itertools

    inp = load_binchen_all_lincs_score(disease)
    ref = load_reference_full_sRGES(disease)
    weights = cor_weights_for_disease(disease)
    diff = build_reference_diff(inp, score_col="RGES").to_dict()

    pred = inp[inp["cell_id"].isin(weights)]
    cor = pred["cell_id"].map(weights).to_numpy()
    max_cor = cor.max()
    rges = pred["RGES"].to_numpy()
    bin_dose = np.where(pred["pert_dose"].to_numpy() < 10, "low", "high")
    bin_time = np.where(pred["pert_time"].to_numpy() < 24, "short", "long")
    masks = {c: (bin_dose == c[0]) & (bin_time == c[1]) for c in OFFSET_CELLS}
    names = pd.Index(pred["pert_iname"].to_numpy())
    target = ref.set_index("pert_iname")["sRGES"]

    hits, n_examined = [], 0
    for combo in itertools.product(OFFSET_BUCKETS, repeat=len(OFFSET_CELLS)):
        n_examined += 1
        adjusted = rges.copy()
        for cell, bucket in zip(OFFSET_CELLS, combo):
            if bucket != "no offset":
                adjusted[masks[cell]] += diff[bucket]
        per_drug = pd.Series(adjusted * (cor / max_cor),
                             index=names).groupby(level=0).mean()
        worst = (per_drug - target.reindex(per_drug.index)).abs().max()
        if worst <= UNIQUENESS_TOLERANCE:
            hits.append({
                "disease": disease,
                "n_assignments_examined": n_examined,
                "max_abs_diff": float(worst),
                **{f"{d}_{t}": b for (d, t), b in zip(OFFSET_CELLS, combo)},
            })
    for h in hits:
        h["n_assignments_examined"] = n_examined
        h["n_assignments_reproducing"] = len(hits)
    return hits, n_examined


def hand_walk(disease, drug):
    """Reproduce one drug's bundle sRGES one arithmetic step at a time."""
    inp = load_binchen_all_lincs_score(disease)
    ref = load_reference_full_sRGES(disease)
    weights = cor_weights_for_disease(disease)
    diff = build_reference_diff(inp, score_col="RGES").to_dict()

    kept = inp[inp["cell_id"].isin(weights)]
    max_cor = kept["cell_id"].map(weights).max()

    inst = inp[inp["pert_iname"] == drug]
    if len(inst) != 1:
        raise ValueError(
            f"{drug}: the hand walk expects a single instance, found {len(inst)}"
        )
    r = inst.iloc[0]
    bin_time = "short" if r["pert_time"] < 24 else "long"
    bin_dose = "low" if r["pert_dose"] < 10 else "high"
    bucket = {("short", "low"): "low 6", ("long", "low"): "high 6",
              ("short", "high"): "high 24", ("long", "high"): None}[(bin_time, bin_dose)]
    offset = diff[bucket] if bucket is not None else 0.0
    cor = weights[r["cell_id"]]
    bundle_value = float(ref.loc[ref["pert_iname"] == drug, "sRGES"].iloc[0])

    steps = [
        ("per-instance RGES from all_lincs_score.csv", float(r["RGES"]), ""),
        (f"dose {r['pert_dose']} uM -> {bin_dose}; "
         f"time {r['pert_time']} h -> {bin_time}; "
         f"binchen_r offset = diff['{bucket}']", offset, "offset added"),
        ("RGES + offset", float(r["RGES"]) + offset, ""),
        (f"cor({r['cell_id']}) / max_cor = {cor:.12f} / {max_cor:.12f}",
         cor / max_cor, "factor applied"),
        ("(RGES + offset) * cor / max_cor",
         (float(r["RGES"]) + offset) * cor / max_cor, "our sRGES"),
        ("bundle sRGES (lincs_cancer_sRGES.csv)", bundle_value, "target"),
        ("difference",
         (float(r["RGES"]) + offset) * cor / max_cor - bundle_value, ""),
    ]
    return pd.DataFrame(
        [{"disease": disease, "pert_iname": drug, "step": i + 1,
          "quantity": q, "value": v, "role": role}
         for i, (q, v, role) in enumerate(steps)]
    )


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    rows = []
    for disease in DISEASES:
        rows.extend(attribution_rows(
            disease, load_reference_full_sRGES(disease), "bundle_csv"))
    rows.extend(attribution_rows(SD6_DISEASE, load_sd6(), "SD6"))
    table = pd.DataFrame(rows)
    out = OUT_DIR / "srges_replication_attribution.tsv"
    table.to_csv(out, sep="\t", index=False)
    print(table.to_string(index=False))
    print(f"\nwritten: {out}")

    uniq = []
    for disease in DISEASES:
        hits, n_examined = offset_uniqueness_rows(disease)
        print(f"\n[{disease}] {len(hits)} of {n_examined} offset assignments "
              f"reproduce lincs_cancer_sRGES.csv "
              f"(tolerance {UNIQUENESS_TOLERANCE:.0e})")
        uniq.extend(hits)
    uniq = pd.DataFrame(uniq)
    out = OUT_DIR / "srges_offset_uniqueness.tsv"
    uniq.to_csv(out, sep="\t", index=False)
    print(uniq.to_string(index=False))
    print(f"\nwritten: {out}")

    walk = hand_walk(WALK_DISEASE, WALK_DRUG)
    out = OUT_DIR / "srges_replication_handwalk.tsv"
    walk.to_csv(out, sep="\t", index=False)
    print()
    print(walk.to_string(index=False))
    print(f"\nwritten: {out}")


if __name__ == "__main__":
    main()

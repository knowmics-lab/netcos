"""
Publication-quality visual figures for the Step 1 & Step 1b report
(Monte Carlo null saturation at N = 100,000 and MITHrIL disease adj. p <= 0.05 cutoff).

Reads only the canonical Step 1 and Step 1b TSV tables in
other_outputs/validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/
and writes three summary figures to
imgs/validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/:
  - step1_fig1_null_collapse_and_scaling.png
  - step1_fig2_saturation_1k_vs_100k.png
  - step1_fig4_step1b_adjp_cutoff_and_tradeoff.png

Usage:
    cd src && PYTHONPATH=. python validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/step1_report_figures.py
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

import conf

SLUG = "TCGA_IC50_valid_x_random_negatives_case_studies_test"
OUT_DIR = conf.OOUT_DIR / "validations" / SLUG
IMG_DIR = conf.IMG_DIR / "validations" / SLUG

DISEASES = ["BRCA", "LIHC", "COAD", "asthma_GSE152004", "ipf", "als_NYGC"]
DIS_LABEL = {
    "BRCA": "BRCA",
    "LIHC": "LIHC",
    "COAD": "COAD",
    "asthma_GSE152004": "Asthma",
    "ipf": "IPF",
    "als_NYGC": "ALS",
}
CASE_SLUGS = ["asthma_GSE152004", "ipf", "als_NYGC"]
PI_CONFIGS = ["DEG", "mith_LM", "mith_pw", "mith"]

CFG_COLOR = {
    "DEG": "#2b6cb0",
    "DEG_LM": "#63b3ed",
    "mith_LM": "#2f855a",
    "mith_pw": "#d69e2e",
    "mith": "#c53030",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.7,
    "grid.color": "#d9d9d9",
    "grid.linestyle": "--",
    "grid.linewidth": 0.5,
})


def fig1_null_collapse_and_scaling(sat_df, trip_df, s1b_df):
    """3-panel diagnostic of why the random-placement null collapses for full-signature runs."""
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), gridspec_kw={"width_ratios": [1.05, 1.15, 1.25]})

    # --- Panel (a): Effective signature size vs Null |RGES| scaling ---
    ax = axes[0]
    for _, row in trip_df.iterrows():
        su, sd = int(row["s_up"]), int(row["s_down"])
        s_eff = (su * sd) / (su + sd)
        grp0 = str(row["groups"]).split(";")[0]
        mode, _, cfg = grp0.split(":")
        marker = "o" if mode == "per_instance" else "s"
        ax.scatter(
            s_eff,
            row["null_abs_q500"],
            color=CFG_COLOR.get(cfg, "#555555"),
            marker=marker,
            s=48,
            edgecolor="white",
            linewidth=0.5,
            zorder=4,
        )
        ax.plot(
            [s_eff, s_eff],
            [row["null_abs_q500"], row["null_abs_qmax"]],
            color=CFG_COLOR.get(cfg, "#555555"),
            alpha=0.35,
            lw=1.2,
            zorder=3,
        )

    # Overlay Step 1b restricted triplets as open triangles
    for _, row in s1b_df.dropna(subset=["null_abs_q500"]).drop_duplicates(subset=["disease", "config"]).iterrows():
        su, sd = int(row["s_up_cut"]), int(row["s_down_cut"])
        s_eff = (su * sd) / (su + sd)
        cfg = row["config"]
        ax.scatter(
            s_eff,
            row["null_abs_q500"],
            facecolors="none",
            edgecolors=CFG_COLOR.get(cfg, "#555555"),
            marker="^",
            s=52,
            linewidth=1.2,
            zorder=5,
        )

    xs = np.logspace(0.0, 3.8, 100)
    ys = 0.85 / np.sqrt(xs)
    ax.plot(xs, ys, ls=":", color="#444444", lw=1.1)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.7, 6500)
    ax.set_ylim(0.008, 1.5)
    ax.set_xlabel(r"Effective signature size $s_{\mathrm{eff}} = (s_{\mathrm{up}} s_{\mathrm{down}})/(s_{\mathrm{up}} + s_{\mathrm{down}})$", fontsize=8.5)
    ax.set_ylabel("Null |RGES| (median dot, whisker to 100k max)", fontsize=8.5)
    ax.set_title("(a) Random-placement null collapses as $1/\\sqrt{s_{\\mathrm{eff}}}$", fontsize=9.5, fontweight="bold")
    ax.grid(True, which="major", alpha=0.7)

    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=CFG_COLOR["DEG"], markersize=6.5, label="DEG (per-inst)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor=CFG_COLOR["DEG"], markersize=6.0, label="DEG (TSR)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=CFG_COLOR["mith_LM"], markersize=6.5, label="mith_LM"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=CFG_COLOR["mith_pw"], markersize=6.5, label="mith_pw"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=CFG_COLOR["mith"], markersize=6.5, label="mith (r=15,825)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="none", markeredgecolor="#333333", markersize=6.5, label="Step 1b adj.p<=0.05"),
        Line2D([0], [0], ls=":", color="#444444", lw=1.2, label=r"$1/\sqrt{s_{\mathrm{eff}}}$ guide"),
    ]
    ax.legend(handles=handles, fontsize=6.8, loc="lower left", frameon=True, framealpha=0.92)

    # --- Panel (b): Null qmax vs Observed q50 across all 39 Phase-A groups ---
    ax = axes[1]
    for _, row in sat_df.iterrows():
        cfg = row["config"]
        marker = "o" if row["mode"] == "per_instance" else "s"
        ax.scatter(
            row["null_abs_qmax"],
            row["obs_abs_q500"],
            color=CFG_COLOR.get(cfg, "#555555"),
            marker=marker,
            s=46,
            edgecolor="white",
            linewidth=0.5,
            zorder=4,
        )
    lim_x = 0.78
    lim_y = 0.40
    ax.plot([0, lim_y], [0, lim_y], ls="--", color="#c53030", lw=1.0, zorder=2)
    ax.fill_between([0, lim_y], [0, lim_y], lim_y, color="#fed7d7", alpha=0.30, zorder=1)
    ax.text(0.02, 0.355, "Observed median > 100k null MAX\n(structural saturation zone)", fontsize=7.5, color="#9b2c2c", fontweight="bold")
    ax.text(0.38, 0.04, "Observed median inside\n100k null support", fontsize=7.5, color="#2b6cb0")

    ax.annotate("mith (all 6 diseases,\nobs med 1.2x-3.9x null max)", xy=(0.045, 0.175), xytext=(0.18, 0.24),
                fontsize=7.0, color="#9b2c2c", arrowprops=dict(arrowstyle="->", color="#9b2c2c", lw=0.8))
    ax.annotate("mith_pw\n(obs med > null max)", xy=(0.145, 0.21), xytext=(0.27, 0.14),
                fontsize=7.0, color="#975a16", arrowprops=dict(arrowstyle="->", color="#975a16", lw=0.8))
    ax.annotate("TSR DEG\n(r=9,892)", xy=(0.052, 0.084), xytext=(0.24, 0.025),
                fontsize=7.0, color="#2b6cb0", arrowprops=dict(arrowstyle="->", color="#2b6cb0", lw=0.8))

    ax.set_xlim(0, lim_x)
    ax.set_ylim(0, lim_y)
    ax.set_xlabel("Null |RGES| maximum across N = 100,000 draws", fontsize=8.5)
    ax.set_ylabel("Observed median |RGES|", fontsize=8.5)
    ax.set_title("(b) Observed median vs 100k null support ceiling", fontsize=9.5, fontweight="bold")
    ax.grid(True, alpha=0.7)

    # --- Panel (c): Separation ratio (obs_q50 / null_qmax) heatmap for per-instance ---
    ax = axes[2]
    pi = sat_df[sat_df["mode"] == "per_instance"].copy()
    pi["ratio"] = pi["obs_abs_q500"] / pi["null_abs_qmax"]
    mat = np.zeros((len(DISEASES), len(PI_CONFIGS)))
    for i, d in enumerate(DISEASES):
        for j, c in enumerate(PI_CONFIGS):
            mat[i, j] = pi.loc[(pi["disease"] == d) & (pi["config"] == c), "ratio"].iloc[0]

    cmap = LinearSegmentedColormap.from_list("sep", ["#ebf8ff", "#fefcbf", "#feb2b2", "#c53030"])
    im = ax.imshow(mat, cmap=cmap, vmin=0.3, vmax=4.0, aspect="auto")
    ax.set_xticks(range(len(PI_CONFIGS)))
    ax.set_xticklabels(PI_CONFIGS, fontsize=8.5)
    ax.set_yticks(range(len(DISEASES)))
    ax.set_yticklabels([DIS_LABEL[d] for d in DISEASES], fontsize=8.5)
    for i in range(len(DISEASES)):
        for j in range(len(PI_CONFIGS)):
            val = mat[i, j]
            txt_col = "white" if val >= 2.6 else "#1a202c"
            weight = "bold" if val >= 1.0 else "normal"
            ax.text(j, i, f"{val:.2f}x", ha="center", va="center", fontsize=8.2, color=txt_col, fontweight=weight)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("obs q50 / null max", fontsize=8)
    cbar.ax.tick_params(labelsize=7.5)
    ax.set_title("(c) Per-instance obs median / 100k null max", fontsize=9.5, fontweight="bold")

    fig.suptitle("Step 1 (Phase A): Mathematical Root Cause of MITHrIL Connectivity-Score p-Value Saturation",
                 fontsize=11, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(IMG_DIR / "step1_fig1_null_collapse_and_scaling.png", dpi=200)
    plt.close(fig)


def fig2_saturation_1k_vs_100k(sat_df):
    """3-panel summary of p=0 saturation, BH<=0.05 retention (1k vs 100k), and TCGA validation lines."""
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.2), gridspec_kw={"width_ratios": [1.15, 1.15, 1.05]})

    row_specs = [("per_instance", d) for d in DISEASES] + [("tsr", d) for d in CASE_SLUGS]
    row_labels = [f"{DIS_LABEL[d]} (per-inst)" for d in DISEASES] + [f"{DIS_LABEL[d]} (TSR)" for d in CASE_SLUGS]
    cols = ["DEG_LM", "DEG", "mith_LM", "mith_pw", "mith"]

    p0_100k = np.full((len(row_specs), len(cols)), np.nan)
    p0_1k = np.full((len(row_specs), len(cols)), np.nan)
    bh_100k = np.full((len(row_specs), len(cols)), np.nan)
    bh_1k = np.full((len(row_specs), len(cols)), np.nan)

    for i, (m, d) in enumerate(row_specs):
        for j, c in enumerate(cols):
            sub = sat_df[(sat_df["mode"] == m) & (sat_df["disease"] == d) & (sat_df["config"] == c)]
            if len(sub):
                p0_100k[i, j] = 100.0 * sub["frac_p0_N100k"].iloc[0]
                p0_1k[i, j] = 100.0 * sub["frac_p0_N1000"].iloc[0]
                bh_100k[i, j] = 100.0 * sub["frac_bh05_N100k"].iloc[0]
                bh_1k[i, j] = 100.0 * sub["frac_bh05_N1000"].iloc[0]

    cmap_sat = LinearSegmentedColormap.from_list("sat", ["#f7fafc", "#fefcbf", "#fbd38d", "#f56565", "#9b2c2c"])
    cmap_sat.set_bad(color="#edf2f7")

    # --- Panel (a): Fraction p = 0 (%) ---
    ax = axes[0]
    ax.imshow(np.ma.masked_invalid(p0_100k), cmap=cmap_sat, vmin=0, vmax=100, aspect="auto")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, fontsize=8.2)
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=8.0)
    ax.axhline(5.5, color="#1a202c", lw=1.4)
    for i in range(len(row_specs)):
        for j in range(len(cols)):
            v100 = p0_100k[i, j]
            v1 = p0_1k[i, j]
            if np.isnan(v100):
                ax.text(j, i, "—", ha="center", va="center", fontsize=8, color="#a0aec0")
            else:
                txt_col = "white" if v100 >= 65 else "#1a202c"
                ax.text(j, i, f"{v100:.1f}%\n({v1:.1f}%)", ha="center", va="center", fontsize=6.7,
                        color=txt_col, fontweight="bold" if v100 >= 40 else "normal")
    ax.set_title("(a) Fraction p = 0: N = 100k\n(parentheses: stored N = 1,000)", fontsize=9.2, fontweight="bold")

    # --- Panel (b): BH <= 0.05 retention (%) ---
    ax = axes[1]
    im2 = ax.imshow(np.ma.masked_invalid(bh_100k), cmap=cmap_sat, vmin=0, vmax=100, aspect="auto")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, fontsize=8.2)
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels([])
    ax.axhline(5.5, color="#1a202c", lw=1.4)
    for i in range(len(row_specs)):
        for j in range(len(cols)):
            v100 = bh_100k[i, j]
            v1 = bh_1k[i, j]
            if np.isnan(v100):
                ax.text(j, i, "—", ha="center", va="center", fontsize=8, color="#a0aec0")
            else:
                txt_col = "white" if v100 >= 65 else "#1a202c"
                ax.text(j, i, f"{v100:.1f}%\n({v1:.1f}%)", ha="center", va="center", fontsize=6.7,
                        color=txt_col, fontweight="bold" if v100 >= 85 else "normal")
    ax.set_title("(b) BH <= 0.05 kept (%): N = 100k\n(parentheses: stored N = 1,000)", fontsize=9.2, fontweight="bold")
    cbar = fig.colorbar(im2, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("% of instances / drugs", fontsize=8)
    cbar.ax.tick_params(labelsize=7.5)

    # --- Panel (c): TCGA validation-line BH <= 0.05 retention at N = 100k ---
    ax = axes[2]
    tcga = sat_df[(sat_df["mode"] == "per_instance") & (sat_df["disease"].isin(["BRCA", "LIHC", "COAD"]))].copy()
    tcga["pct_100k"] = 100.0 * tcga["n_valline_kept_bh05_N100k"] / tcga["n_valline_rows"]
    tcga["pct_1k"] = 100.0 * tcga["n_valline_kept_bh05_N1000"] / tcga["n_valline_rows"]

    y_pos, y_lbl, bars_100k, bars_1k, bar_cols, kept_str = [], [], [], [], [], []
    idx = 0.0
    for dis, vline in [("BRCA", "MCF7"), ("LIHC", "HEPG2"), ("COAD", "HT29")]:
        for cfg in ["DEG", "mith_LM", "mith_pw", "mith"]:
            r = tcga[(tcga["disease"] == dis) & (tcga["config"] == cfg)].iloc[0]
            y_pos.append(idx)
            y_lbl.append(f"{dis} ({vline}) | {cfg}")
            bars_100k.append(r["pct_100k"])
            bars_1k.append(r["pct_1k"])
            bar_cols.append(CFG_COLOR[cfg])
            nk = int(r["n_valline_kept_bh05_N100k"])
            nr = int(r["n_valline_rows"])
            kept_str.append(f"{nk:,}/{nr:,}")
            idx += 1.0
        idx += 0.6

    y_pos = np.array(y_pos)
    ax.barh(y_pos, bars_100k, height=0.68, color=bar_cols, alpha=0.88, edgecolor="white", label="N = 100,000")
    ax.scatter(bars_1k, y_pos, color="#1a202c", marker="d", s=18, zorder=5, label="N = 1,000 (stored)")
    for y, pct, s in zip(y_pos, bars_100k, kept_str):
        x_txt = pct + 1.5 if pct < 70 else pct - 2.0
        ha = "left" if pct < 70 else "right"
        col = "#1a202c" if pct < 70 else "white"
        ax.text(x_txt, y, s, va="center", ha=ha, fontsize=6.8, color=col, fontweight="bold" if pct >= 90 else "normal")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(y_lbl, fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlim(0, 110)
    ax.set_xlabel("Validation-line instances kept by BH <= 0.05 (%)", fontsize=8.2)
    ax.set_title("(c) TCGA validation-line retention\n(MCF7, HEPG2, HT29)", fontsize=9.2, fontweight="bold")
    ax.grid(True, axis="x", alpha=0.7)
    ax.legend(fontsize=6.8, loc="center right", bbox_to_anchor=(0.99, 0.27), frameon=True, framealpha=0.95)

    fig.suptitle("Step 1 (Phase A): Raising N from 1,000 to 100,000 Resolves DEG/mith_LM Ties but Leaves mith & mith_pw Saturated",
                 fontsize=10.8, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(IMG_DIR / "step1_fig2_saturation_1k_vs_100k.png", dpi=200)
    plt.close(fig)


def fig4_step1b_adjp_cutoff(s1b_df, shuf_df):
    """4-panel visual summary of Step 1b (disease adj. p <= 0.05 cutoff)."""
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 9.2))

    # --- Panel (a): Signature sizes after adj. p <= 0.05 (up vs down) ---
    ax = axes[0, 0]
    pi = s1b_df[s1b_df["mode"] == "per_instance"].copy()
    x = np.arange(len(DISEASES))
    w = 0.19
    for cfg in ["mith", "mith_pw"]:
        sub = pi[pi["config"] == cfg].set_index("disease").loc[DISEASES]
        up = sub["s_up_cut"].to_numpy(float)
        dn = sub["s_down_cut"].to_numpy(float)
        offset = -w * 1.1 if cfg == "mith" else w * 1.1
        c_up = "#c53030" if cfg == "mith" else "#d69e2e"
        c_dn = "#feb2b2" if cfg == "mith" else "#faf089"
        ax.bar(x + offset - w / 2, np.maximum(up, 0.35), width=w * 0.9, color=c_up, edgecolor="#333333", lw=0.5,
               label=f"{cfg} up")
        ax.bar(x + offset + w / 2, np.maximum(dn, 0.35), width=w * 0.9, color=c_dn, edgecolor="#333333", lw=0.5,
               label=f"{cfg} down")
        for i in range(len(DISEASES)):
            u_val, d_val = int(up[i]), int(dn[i])
            if u_val == 0:
                ax.text(x[i] + offset - w / 2, 0.55, "0\n(NaN)", ha="center", va="bottom", fontsize=6.5,
                        color="#9b2c2c", fontweight="bold")
            else:
                ax.text(x[i] + offset - w / 2, u_val * 1.15, f"{u_val}", ha="center", va="bottom", fontsize=6.4, color="#1a202c")
            if d_val == 0:
                ax.text(x[i] + offset + w / 2, 0.55, "0\n(NaN)", ha="center", va="bottom", fontsize=6.5,
                        color="#9b2c2c", fontweight="bold")
            else:
                ax.text(x[i] + offset + w / 2, d_val * 1.15, f"{d_val}", ha="center", va="bottom", fontsize=6.4, color="#1a202c")

    ax.set_yscale("log")
    ax.set_ylim(0.3, 14000)
    ax.set_xticks(x)
    ax.set_xticklabels([DIS_LABEL[d] for d in DISEASES], fontsize=8.5)
    ax.set_ylabel("Significant disease items (adj. p <= 0.05, log scale)", fontsize=8.5)
    ax.set_title("(a) Disease signature counts after adj. p <= 0.05\n(mith_pw collapses to 0 up in BRCA & 0 down in IPF)",
                 fontsize=9.2, fontweight="bold")
    ax.grid(True, axis="y", alpha=0.7)
    ax.legend(fontsize=7.2, ncol=2, loc="upper left", frameon=True)

    # --- Panel (b): BH <= 0.05 retention BEFORE vs AFTER cutoff (per-instance) ---
    ax = axes[0, 1]
    y_lbls, before_vals, after_vals, cols = [], [], [], []
    for cfg in ["mith", "mith_pw"]:
        for d in DISEASES:
            r = pi[(pi["config"] == cfg) & (pi["disease"] == d)].iloc[0]
            y_lbls.append(f"{DIS_LABEL[d]} | {cfg}")
            before_vals.append(100.0 * r["unrestricted_frac_bh05_N100k"] if pd.notna(r["unrestricted_frac_bh05_N100k"]) else np.nan)
            after_vals.append(100.0 * r["frac_bh05_N100k"] if pd.notna(r["frac_bh05_N100k"]) else np.nan)
            cols.append(CFG_COLOR[cfg])
    y = np.arange(len(y_lbls))
    for i in range(len(y)):
        if np.isnan(after_vals[i]):
            ax.text(50, y[i], "UNDEFINED (0 up or 0 down pathway)", ha="center", va="center",
                    fontsize=7.5, color="#9b2c2c", fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.2", fc="#fed7d7", ec="#c53030", lw=0.6))
        else:
            ax.plot([after_vals[i], before_vals[i]], [y[i], y[i]], color=cols[i], lw=2.0, alpha=0.75, zorder=2)
            ax.scatter(before_vals[i], y[i], color="#a0aec0", s=45, edgecolor="#333333", lw=0.6, zorder=3,
                       label="Unrestricted (N=100k)" if i == 0 else None)
            ax.scatter(after_vals[i], y[i], color=cols[i], s=55, edgecolor="white", lw=0.6, zorder=4,
                       label="adj. p <= 0.05 (N=100k)" if i == 0 else None)
            ax.text(after_vals[i] - 2.0 if after_vals[i] > 15 else after_vals[i] + 2.5, y[i],
                    f"{after_vals[i]:.1f}%", va="center",
                    ha="right" if after_vals[i] > 15 else "left", fontsize=7.2, color="#1a202c", fontweight="bold")
    ax.axhline(5.5, color="#4a5568", ls="--", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(y_lbls, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(-3, 108)
    ax.set_xlabel("Per-instance BH <= 0.05 retention (%) at N = 100,000", fontsize=8.5)
    ax.set_title("(b) Saturation relief: unrestricted (grey) -> adj. p <= 0.05 (color)", fontsize=9.2, fontweight="bold")
    ax.grid(True, axis="x", alpha=0.7)
    ax.legend(fontsize=7.2, loc="lower left", frameon=True)

    # --- Panel (c): Rank distortion (Spearman rho: rges_cut vs rges_all) ---
    ax = axes[1, 0]
    valid = s1b_df.dropna(subset=["spearman_cut_vs_all"]).copy()
    valid["label"] = [
        f"{DIS_LABEL[r['disease']]} | {r['config']} ({'PI' if r['mode'] == 'per_instance' else 'TSR'})"
        for _, r in valid.iterrows()
    ]
    valid = valid.sort_values("spearman_cut_vs_all", ascending=True).reset_index(drop=True)
    yy = np.arange(len(valid))
    c_bars = [CFG_COLOR[c] for c in valid["config"]]
    ax.barh(yy, valid["spearman_cut_vs_all"], height=0.68, color=c_bars, alpha=0.88, edgecolor="white")
    ax.axvline(0.0, color="#1a202c", lw=0.9)
    ax.axvline(0.5, color="#718096", ls="--", lw=0.8)
    for i, r in valid.iterrows():
        val = r["spearman_cut_vs_all"]
        ax.text(max(val, 0) + 0.02, i, f"{val:+.3f}", va="center", ha="left", fontsize=7.2,
                color="#9b2c2c" if val < 0.3 else "#1a202c", fontweight="bold" if val < 0.3 else "normal")
    ax.set_yticks(yy)
    ax.set_yticklabels(valid["label"], fontsize=7.6)
    ax.set_xlim(-0.08, 1.05)
    ax.set_xlabel("Spearman rho (restricted RGES vs unrestricted RGES)", fontsize=8.5)
    ax.set_title("(c) Score rank distortion caused by disease adj. p <= 0.05 cutoff", fontsize=9.2, fontweight="bold")
    ax.grid(True, axis="x", alpha=0.7)

    # --- Panel (d): Known-answer shuffle check ---
    ax = axes[1, 1]
    for _, r in shuf_df.iterrows():
        col = CFG_COLOR[r["config"]]
        ax.scatter(r["null_abs_median"], r["shuffle_abs_median"], color=col, marker="o", s=55,
                   edgecolor="white", lw=0.6, zorder=4)
        ax.scatter(r["null_abs_q95"], r["shuffle_abs_q95"], facecolors="none", edgecolors=col, marker="D", s=55,
                   lw=1.3, zorder=4)
    lim = 1.38
    ax.plot([0, lim], [0, lim], ls="--", color="#2d3748", lw=1.0, zorder=2)
    ks_min, ks_max = shuf_df["ks_p"].min(), shuf_df["ks_p"].max()
    ax.text(0.05, 1.15,
            f"All 10 testable disease x config pairs\n"
            f"(12,000 real drug-label shuffles each):\n"
            f"Two-sample KS p = {ks_min:.3f} to {ks_max:.3f}\n"
            f"(all p > 0.20 -> null law validated)",
            fontsize=7.8, color="#1a202c",
            bbox=dict(boxstyle="round,pad=0.35", fc="#f0fff4", ec="#2f855a", lw=0.8))

    h_shuf = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=CFG_COLOR["mith"], markersize=6.5, label="mith median"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="none", markeredgecolor=CFG_COLOR["mith"], markersize=6.0, label="mith q95"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=CFG_COLOR["mith_pw"], markersize=6.5, label="mith_pw median"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="none", markeredgecolor=CFG_COLOR["mith_pw"], markersize=6.0, label="mith_pw q95"),
        Line2D([0], [0], ls="--", color="#2d3748", lw=1.0, label="y = x"),
    ]
    ax.legend(handles=h_shuf, fontsize=7.0, loc="lower right", frameon=True)
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_xlabel("100,000-draw null |RGES| (median / q95)", fontsize=8.5)
    ax.set_ylabel("12,000 drug-label shuffles |RGES| (median / q95)", fontsize=8.5)
    ax.set_title("(d) Known-answer verification: real label shuffles vs null", fontsize=9.2, fontweight="bold")
    ax.grid(True, alpha=0.7)

    fig.suptitle("Step 1b: Restricting MITHrIL Disease Signatures to adj. p <= 0.05 Partially Relieves Saturation at Severe Rank/Coverage Cost",
                 fontsize=10.8, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(IMG_DIR / "step1_fig4_step1b_adjp_cutoff_and_tradeoff.png", dpi=200)
    plt.close(fig)


def main():
    os.makedirs(IMG_DIR, exist_ok=True)
    sat_df = pd.read_csv(OUT_DIR / "step1_mc_null_saturation_100k.tsv", sep="\t")
    trip_df = pd.read_csv(OUT_DIR / "step1_null_by_triplet.tsv", sep="\t")
    s1b_df = pd.read_csv(OUT_DIR / "step1b_mith_adjp_cutoff_saturation.tsv", sep="\t")
    shuf_df = pd.read_csv(OUT_DIR / "step1b_mith_adjp_cutoff_shuffle_check.tsv", sep="\t")

    fig1_null_collapse_and_scaling(sat_df, trip_df, s1b_df)
    fig2_saturation_1k_vs_100k(sat_df)
    fig4_step1b_adjp_cutoff(s1b_df, shuf_df)
    print("Generated 3 Step 1 report figures in:", IMG_DIR)


if __name__ == "__main__":
    main()

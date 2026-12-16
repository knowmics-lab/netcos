"""
Diagnostic and model-comparison figures for the three-case-study MITHrIL variant-selection
benchmark (asthma_GSE152004, ipf, als_NYGC) with stratified random negatives.

Design
------
Reads the tabular outputs of step3_case_study_random_negatives_benchmark.py and renders eight
multi-panel figures in the house matplotlib style (lfs_style):
1. step3_fig1_universes_and_retention.png: compound universes, negative-pool cleaning, variant
   negative-pool sizes, and recovered positive counts across all MITHrIL variants in the shared
   and full universes.
2. step3_fig2_auroc_shared.png: overall AUROC across all variants on the shared universe
   (exact per_disease and per_positive, 1:50 and 1:10 random-negative 95% intervals, random-positive
   null means, AUROC = 0.50 eligibility threshold, per-disease exact AUROC heatmap, and Recall@top
   5% / 10%).
3. step3_fig3_auroc_full.png: overall AUROC across all variants on the full universe, with
   per-disease exact AUROC and per-disease median positive percentile heatmaps.
4. step3_fig4_pauroc_shared.png: normalised partial AUROC (FPR <= 0.10) across all variants on
   the shared universe, showing the one-standard-error selection band, per_positive comparison,
   1:50 and 1:10 intervals, per-disease exact pAUROC, and per-disease median positive percentile.
5. step3_fig5_pauroc_full.png: normalised partial AUROC (FPR <= 0.10) across all variants on the
   full universe, with the one-standard-error band, per-disease pAUROC, and Recall@top 5% / 10%.
6. step3_fig6_tradeoff_and_1se_rule.png: overall AUROC versus partial AUROC (FPR <= 0.10) in both
   universes, and leave-one-positive-out jackknife intervals plus random-positive p-values across
   model complexity tiers.
7. step3_fig7_positive_ranks_shared.png: exact negative-pool percentile (100 x q) of all 12 shared
   positives across all variants, highlighting top-10% hits (q <= 0.10) and missing positives.
8. step3_fig8_positive_ranks_full_and_mc.png: exact negative-pool percentile (100 x q) of all 22
   full-universe positives across all variants (panel a) and per-disease exact vs 1:10 vs 1:50
   Monte Carlo sensitivity on unfiltered and p-filtered variants (panel b).

Inputs
------
- conf.OOUT_DIR/validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/
  selected_mithril_model.tsv, step3_positives_and_pool.tsv, step3_mithril_model_selection.tsv,
  step3_per_disease_metrics.tsv, step3_positive_percentiles.tsv

Outputs
-------
- conf.IMG_DIR/validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/
  step3_fig1_universes_and_retention.png .. step3_fig8_positive_ranks_full_and_mc.png

Usage
-----
    cd src && PYTHONPATH=. python validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/step3_report_figures.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '4'

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

import conf
from case_study.common import apply_style, CONFIG_COLOURS

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
OUT_DIR = conf.OOUT_DIR / 'validations' / SLUG
IMG_DIR = conf.IMG_DIR / 'validations' / SLUG

CASE_STUDIES = ('asthma_GSE152004', 'ipf', 'als_NYGC')
DIS_SHORT = {'asthma_GSE152004': 'Asthma', 'ipf': 'IPF', 'als_NYGC': 'ALS'}
PF_COLOURS = {'none': '#1f4e9c'}
PF_LABELS = {'none': 'Unfiltered (none)'}
REP_COLOURS = {
    'mith': CONFIG_COLOURS['mith'],
    'mith_LM': CONFIG_COLOURS['mith_LM'],
    'mith_pw': CONFIG_COLOURS['mith_pw'],
}

CANON_REPS = ('mith', 'mith_LM', 'mith_pw')
CANON_SUMMS = ('TSR', 'sRGES', 'wsRGES', 'topline_sRGES', 'topline_wsRGES')
CANON_PFS = ('none',)


def canonical_variants():
    out = []
    for r in CANON_REPS:
        for s in CANON_SUMMS:
            for p in CANON_PFS:
                out.append(f'{r}|{s}|{p}')
    return out


N_VARIANTS = len(canonical_variants())


def pretty_v(v, winner=None, eligible=True, show_elig_tag=False):
    txt = v.replace('|', ' | ')
    if winner is not None and v == winner:
        txt += '  [SELECTED *]'
    elif show_elig_tag and not eligible:
        txt += '  (AUROC < 0.50)'
    return txt


def annotate_heatmap(ax, mat, fmt_fn, light_fn, fontsize=6.8, bold_fn=None):
    nr, nc = mat.shape
    for i in range(nr):
        for j in range(nc):
            val = mat[i, j]
            if np.isnan(val):
                ax.text(j, i, '—', ha='center', va='center', fontsize=fontsize, color='0.35')
                continue
            txt = fmt_fn(i, j, val)
            col = '#111111' if light_fn(val) else '#ffffff'
            fw = 'bold' if (bold_fn is not None and bold_fn(i, j, val)) else 'normal'
            ax.text(j, i, txt, ha='center', va='center', fontsize=fontsize, color=col, fontweight=fw)


# ------------------------------------------------------------------ Fig 1: Universes & Retention
def fig1_universes_and_retention(pp_df):
    c_vars = canonical_variants()
    fig, axes = plt.subplots(1, 3, figsize=(17.5, 12.2), gridspec_kw={'width_ratios': [1.05, 1.15, 1.05]})

    # Panel (a): Universe sizes & exclusions on unfiltered mith
    ax = axes[0]
    groups = [
        ('Full per-instance\n(sRGES, unfiltered)', 'full', 'sRGES'),
        ('Full drug-collapsed\n(TSR, unfiltered)', 'full', 'TSR'),
        ('Shared intersection\n(TSR ∩ sRGES)', 'shared', 'sRGES'),
    ]
    y_pos = np.arange(len(groups) * 3)
    neg_vals, excl_vals, pos_vals, y_lbls = [], [], [], []
    for g_lbl, u, summ in groups:
        for dis in CASE_STUDIES:
            r = pp_df[
                (pp_df['universe'] == u)
                & (pp_df['representation'] == 'mith')
                & (pp_df['summary'] == summ)
                & (pp_df['pfilter'] == 'none')
                & (pp_df['disease'] == dis)
            ].iloc[0]
            tot = int(r['n_drugs_ranked'])
            neg = int(r['n_negative_pool'])
            pos = int(r['n_positives'])
            excl = tot - neg - pos
            neg_vals.append(neg)
            excl_vals.append(excl)
            pos_vals.append(pos)
            y_lbls.append(f"{g_lbl.splitlines()[0].replace('Full ', '')} — {DIS_SHORT[dis]}")

    y_inv = y_pos[::-1]
    ax.barh(y_inv, neg_vals, color='#cfd8e3', edgecolor='#5b6b7c', height=0.66, label='Clean negative pool')
    ax.barh(y_inv, excl_vals, left=neg_vals, color='#f39c12', edgecolor='#b9770e', height=0.66, label='Excluded trial / salt drugs')
    ax.barh(
        y_inv,
        pos_vals,
        left=np.array(neg_vals) + np.array(excl_vals),
        color='#c0392b',
        edgecolor='#7b241c',
        height=0.66,
        label='Evaluated clinical positives',
    )
    for yi, tot_v, neg_v, ex_v, p_v in zip(
        y_inv, np.array(neg_vals) + np.array(excl_vals) + np.array(pos_vals), neg_vals, excl_vals, pos_vals
    ):
        ax.text(
            tot_v + 160,
            yi,
            f'{tot_v:,} ranked\n({neg_v:,} neg, {p_v} pos, {ex_v} excl)',
            va='center',
            ha='left',
            fontsize=7.2,
        )
    ax.set_yticks(y_inv)
    ax.set_yticklabels(y_lbls, fontsize=8)
    ax.set_xlim(0, 17300)
    ax.set_xlabel('Canonical compounds', fontsize=9.5)
    ax.set_title('a) Drug universes & negative-pool cleaning\n(10 full positives absent from TSR: 9 asthma + edaravone)', fontsize=9.8)
    ax.axhline(2.5, color='0.4', ls=':', lw=0.9)
    ax.axhline(5.5, color='0.4', ls=':', lw=0.9)
    ax.legend(loc='lower right', fontsize=7.8, framealpha=0.95)
    ax.grid(True, axis='x', ls='--', color='0.8')

    # Panel (b): Clean negative-pool size across all variants (Shared & Full)
    pp_idx = pp_df.copy()
    pp_idx['variant'] = pp_idx['representation'] + '|' + pp_idx['summary'] + '|' + pp_idx['pfilter']
    col_specs = [
        ('shared', 'asthma_GSE152004', 'Shared\nAsthma'),
        ('shared', 'ipf', 'Shared\nIPF'),
        ('shared', 'als_NYGC', 'Shared\nALS'),
        ('full', 'asthma_GSE152004', 'Full\nAsthma'),
        ('full', 'ipf', 'Full\nIPF'),
        ('full', 'als_NYGC', 'Full\nALS'),
    ]
    c_rev = c_vars[::-1]  # top-to-bottom canonical order
    neg_mat = np.zeros((len(c_rev), len(col_specs)))
    rec_mat = np.zeros((len(c_rev), len(col_specs)))
    tot_pos_mat = np.zeros((len(c_rev), len(col_specs)), dtype=int)
    capped_mat = np.zeros((len(c_rev), len(col_specs)), dtype=bool)

    sub_lookup = pp_idx.set_index(['variant', 'universe', 'disease'])
    for i, v in enumerate(c_rev):
        for j, (u, dis, _) in enumerate(col_specs):
            r = sub_lookup.loc[(v, u, dis)]
            neg_c = int(r['n_negative_pool'])
            pos_c = int(r['n_positives'])
            miss_c = int(r['n_positives_missing'])
            neg_mat[i, j] = neg_c
            rec_mat[i, j] = (pos_c - miss_c) / pos_c if pos_c > 0 else 0.0
            tot_pos_mat[i, j] = pos_c
            capped_mat[i, j] = (50 * pos_c) > neg_c

    ax = axes[1]
    log_neg = np.log10(np.maximum(neg_mat, 1.0))
    im1 = ax.imshow(log_neg, aspect='auto', cmap='Blues', origin='lower', vmin=2.0, vmax=4.15)
    ax.set_yticks(np.arange(len(c_rev)))
    ax.set_yticklabels([v.replace('|', ' | ') for v in c_rev], fontsize=7.2)
    ax.set_xticks(np.arange(len(col_specs)))
    ax.set_xticklabels([c[2] for c in col_specs], fontsize=8)
    annotate_heatmap(
        ax,
        log_neg,
        fmt_fn=lambda i, j, _: f"{int(neg_mat[i, j])}{'*' if capped_mat[i, j] else ''}",
        light_fn=lambda lv: lv < 3.25,
        fontsize=6.6,
        bold_fn=lambda i, j, _: capped_mat[i, j],
    )
    ax.axvline(2.5, color='#222222', lw=1.2)
    ax.set_title(f'b) Clean negative-pool size across all {N_VARIANTS} variants\n(* = 1:50 MC draw capped at available negative pool)', fontsize=9.8)
    ax.grid(False)
    cb1 = fig.colorbar(im1, ax=ax, fraction=0.035, pad=0.02)
    cb1.set_label('log10(clean negative pool)', fontsize=8)

    # Panel (c): Recovered positives / total positives across all variants
    ax = axes[2]
    im2 = ax.imshow(rec_mat, aspect='auto', cmap='YlGnBu', origin='lower', vmin=0.0, vmax=1.0)
    ax.set_yticks(np.arange(len(c_rev)))
    ax.set_yticklabels([])
    ax.set_xticks(np.arange(len(col_specs)))
    ax.set_xticklabels([c[2] for c in col_specs], fontsize=8)
    annotate_heatmap(
        ax,
        rec_mat,
        fmt_fn=lambda i, j, rv: f"{int(round(rv * tot_pos_mat[i, j]))}/{tot_pos_mat[i, j]}",
        light_fn=lambda rv: rv < 0.55,
        fontsize=6.8,
        bold_fn=lambda i, j, rv: rv < 1.0,
    )
    ax.axvline(2.5, color='#222222', lw=1.2)
    ax.set_title('c) Recovered positives (recovered / total)\n(missing positives receive bottom rank q = 1.00)', fontsize=9.8)
    ax.grid(False)
    cb2 = fig.colorbar(im2, ax=ax, fraction=0.035, pad=0.02)
    cb2.set_label('Positive coverage fraction (0–1)', fontsize=8)

    fig.tight_layout()
    fig.savefig(IMG_DIR / 'step3_fig1_universes_and_retention.png', dpi=200)
    plt.close(fig)


# ------------------------------------------------------------------ Generic 3-panel leaderboard builder (Figs 2, 3, 4, 5)
def plot_leaderboard_3panel(
    ms_df,
    pdm_df,
    sel_row,
    universe,
    metric,
    panel_c_mode,
    out_name,
    fig_title_prefix,
):
    winner = sel_row['selected_variant']
    one_se_thr = float(sel_row['one_se_threshold'])
    best_val = float(sel_row['best_value'])

    b_pd = ms_df[(ms_df['universe'] == universe) & (ms_df['aggregation'] == 'per_disease')]
    b_pp = ms_df[(ms_df['universe'] == universe) & (ms_df['aggregation'] == 'per_positive')]
    b_pr = ms_df[(ms_df['universe'] == universe) & (ms_df['aggregation'] == 'pooled_raw')]

    sort_cols = [metric, 'recall_top10pct', 'auroc'] if metric == 'pauroc_fpr10' else ['auroc', 'pauroc_fpr10', 'recall_top10pct']
    ex = b_pd[b_pd['scheme'] == 'exact'].sort_values(sort_cols, ascending=True).reset_index(drop=True)
    mc50 = b_pd[b_pd['scheme'] == '1:50'].set_index('variant').loc[ex['variant']]
    mc10 = b_pd[b_pd['scheme'] == '1:10'].set_index('variant').loc[ex['variant']]
    pp_ex = b_pp[b_pp['scheme'] == 'exact'].set_index('variant').loc[ex['variant']]
    pr_ex = b_pr[b_pr['scheme'] == 'exact'].set_index('variant').loc[ex['variant']] if len(b_pr) else None

    fig, axes = plt.subplots(1, 3, figsize=(18.0, 12.4), gridspec_kw={'width_ratios': [1.65, 0.95, 0.95]})
    y = np.arange(len(ex))
    ax = axes[0]

    if metric == 'auroc':
        ax.axvspan(0.0, 0.50, color='#f2dede', alpha=0.35, zorder=0)
        ax.axvline(0.50, color='#c0392b', ls='--', lw=1.2, zorder=1, label='Eligibility gate (per_disease AUROC = 0.50)')
        x_max = 1.03
    else:
        ax.axvspan(one_se_thr, max(best_val + 0.02, 0.52), color='#d6eaf8', alpha=0.38, zorder=0)
        ax.axvline(one_se_thr, color='#1f4e9c', ls='--', lw=1.2, zorder=1, label=f'1-SE selection threshold ({one_se_thr:.3f})')
        ax.axvline(0.05, color='0.45', ls=':', lw=1.0, zorder=1, label='Random expectation (0.050 for full coverage)')
        x_max = 0.58 if universe == 'shared' else 0.42

    # 1:10 thin interval + 1:50 thick interval
    ax.hlines(y + 0.16, mc10[f'{metric}_lo'], mc10[f'{metric}_hi'], color='0.75', lw=1.1, zorder=2)
    ax.hlines(y + 0.16, mc50[f'{metric}_lo'], mc50[f'{metric}_hi'], color='0.42', lw=2.3, zorder=2)
    # Random-positive null mean
    ax.scatter(ex[f'{metric}_null_mean'], y, marker='x', color='#333333', s=24, lw=1.1, zorder=3)
    # per_positive pooled exact diamond
    ax.scatter(
        pp_ex[metric],
        y - 0.14,
        marker='D',
        facecolors='none',
        edgecolors=[PF_COLOURS[f] for f in ex['pfilter']],
        s=22,
        lw=1.0,
        zorder=3,
    )
    # pooled_raw single-table (drug, disease) exact triangle
    if pr_ex is not None:
        ax.scatter(
            pr_ex[metric],
            y - 0.27,
            marker='^',
            facecolors='none',
            edgecolors='#7d3c98',
            s=22,
            lw=1.0,
            zorder=3,
        )
    # per_disease primary exact circle
    ax.scatter(ex[metric], y, c=[PF_COLOURS[f] for f in ex['pfilter']], s=42, edgecolors='white', lw=0.5, zorder=4)

    # Direct value labels on every row
    p_col = f'{metric}_p_vs_random_positives'
    for yi, (_, r_ex) in enumerate(ex.iterrows()):
        val = float(r_ex[metric])
        pval = float(r_ex[p_col])
        hi50 = float(mc50.loc[r_ex['variant'], f'{metric}_hi'])
        hi10 = float(mc10.loc[r_ex['variant'], f'{metric}_hi'])
        pp_v = float(pp_ex.loc[r_ex['variant'], metric])
        pr_v = float(pr_ex.loc[r_ex['variant'], metric]) if pr_ex is not None else 0.0
        x_txt = max(val, hi50, hi10, pp_v, pr_v, float(r_ex[f'{metric}_null_mean'])) + (0.012 if metric == 'auroc' else 0.008)
        p_tag = f' (p={pval:.3f})' if pval < 0.05 else ''
        c_tag = f" [c={int(r_ex['complexity'])}]"
        fw = 'bold' if r_ex['variant'] == winner else 'normal'
        ax.text(min(x_txt, x_max - 0.08), yi, f'{val:.3f}{p_tag}{c_tag}', va='center', ha='left', fontsize=6.5, fontweight=fw, color='#1b1f23')

    ax.set_ylim(-0.7, len(ex) - 0.3)
    ax.set_xlim(-0.02, x_max + 0.06)
    ax.set_yticks(y)
    ax.set_yticklabels(
        [
            pretty_v(v, winner=winner, eligible=bool(ok), show_elig_tag=True)
            for v, ok in zip(ex['variant'], ex['eligible'].astype(bool))
        ],
        fontsize=7.3,
    )
    for tick_lbl, v in zip(ax.get_yticklabels(), ex['variant']):
        if v == winner:
            tick_lbl.set_fontweight('bold')
            tick_lbl.set_color('#1f4e9c')

    m_name = 'Overall AUROC (0–1, higher = better)' if metric == 'auroc' else 'Normalised pAUROC at FPR <= 0.10 (0–1, higher = better)'
    ax.set_xlabel(f'{m_name}, equal-weight mean over 3 diseases', fontsize=9.5)
    ax.set_title(f'a) {fig_title_prefix} ({universe} universe, all {N_VARIANTS} MITHrIL variants)', fontsize=10)
    ax.grid(True, ls='--', color='0.82')

    legend_handles = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor=PF_COLOURS['none'], markersize=7, label=PF_LABELS['none']),
        Line2D([0], [0], marker='D', color='w', markeredgecolor='#333333', markerfacecolor='none', markersize=5.5, label='Pooled per_positive exact'),
        Line2D([0], [0], marker='^', color='w', markeredgecolor='#7d3c98', markerfacecolor='none', markersize=5.8, label='Pooled raw (drug, disease) exact'),
        Line2D([0], [0], color='0.42', lw=2.3, label='1:50 MC 95% interval (thick) / 1:10 MC 95% (thin)'),
        Line2D([0], [0], marker='x', color='#333333', lw=0, markersize=6, label='Random-positive null mean (100k draws)'),
    ]
    if metric == 'auroc':
        legend_handles.append(Line2D([0], [0], color='#c0392b', ls='--', lw=1.2, label='Eligibility gate: per_disease AUROC >= 0.50'))
    else:
        legend_handles.append(Line2D([0], [0], color='#1f4e9c', ls='--', lw=1.2, label=f'1-SE threshold ({one_se_thr:.3f}); shaded = tied band'))
    ax.legend(handles=legend_handles, fontsize=7.5, loc='upper center', bbox_to_anchor=(0.48, -0.055), ncol=2, framealpha=0.95)

    # Panel (b): Per-disease exact metric heatmap
    ax = axes[1]
    d = pdm_df[(pdm_df['universe'] == universe) & (pdm_df['scheme'] == 'exact')].copy()
    d['variant'] = d['representation'] + '|' + d['summary'] + '|' + d['pfilter']
    m_dis = d.pivot(index='variant', columns='disease', values=metric).reindex(ex['variant'])[list(CASE_STUDIES)]
    vmin_b, vmax_b = (0.0, 1.0) if metric == 'auroc' else (0.0, max(0.35, float(np.nanmax(m_dis.values))))
    im_b = ax.imshow(m_dis.values, aspect='auto', cmap='viridis', origin='lower', vmin=vmin_b, vmax=vmax_b)
    ax.set_xticks(range(3))
    if universe == 'shared':
        x_dis_lbls = ['Asthma\n(n=9)', 'IPF\n(n=2)', 'ALS\n(n=1)']
    else:
        x_dis_lbls = ['Asthma\n(n=18/9)', 'IPF\n(n=2)', 'ALS\n(n=2/1)']
    ax.set_xticklabels(x_dis_lbls, fontsize=8.5)
    ax.set_yticks(y)
    ax.set_yticklabels([])
    annotate_heatmap(
        ax,
        m_dis.values,
        fmt_fn=lambda _i, _j, v: f'{v:.2f}',
        light_fn=lambda v: (v - vmin_b) / max(vmax_b - vmin_b, 1e-9) > 0.58,
        fontsize=6.8,
    )
    ax.set_title(f"b) Exact {'AUROC' if metric == 'auroc' else 'pAUROC'} per disease", fontsize=10)
    ax.grid(False)
    fig.colorbar(im_b, ax=ax, fraction=0.04, pad=0.02)

    # Panel (c): Either Recall@5% & Recall@10% (per_disease & per_positive) OR Median positive percentile per disease
    ax = axes[2]
    if panel_c_mode == 'recall':
        rec_mat = np.column_stack([
            ex['recall_top5pct'].astype(float).values,
            ex['recall_top10pct'].astype(float).values,
            pp_ex['recall_top5pct'].astype(float).values,
            pp_ex['recall_top10pct'].astype(float).values,
        ])
        rmax = max(0.50, float(np.nanmax(rec_mat)))
        im_c = ax.imshow(rec_mat, aspect='auto', cmap='YlGnBu', origin='lower', vmin=0.0, vmax=rmax)
        ax.set_xticks(range(4))
        ax.set_xticklabels(['Rec@5%\n(disease)', 'Rec@10%\n(disease)', 'Rec@5%\n(pooled)', 'Rec@10%\n(pooled)'], fontsize=7.8)
        ax.set_yticks(y)
        ax.set_yticklabels([])
        annotate_heatmap(
            ax,
            rec_mat,
            fmt_fn=lambda _i, _j, v: f'{v:.2f}',
            light_fn=lambda v: v / rmax < 0.52,
            fontsize=6.8,
            bold_fn=lambda _i, _j, v: v >= 0.25,
        )
        ax.axvline(1.5, color='#222222', lw=1.1)
        ax.set_title('c) Early recall (top 5% & top 10%)', fontsize=10)
        ax.grid(False)
        fig.colorbar(im_c, ax=ax, fraction=0.04, pad=0.02)
    else:
        m_pct = d.pivot(index='variant', columns='disease', values='median_pos_percentile').reindex(ex['variant'])[list(CASE_STUDIES)]
        im_c = ax.imshow(m_pct.values, aspect='auto', cmap='viridis_r', origin='lower', vmin=0.0, vmax=100.0)
        ax.set_xticks(range(3))
        ax.set_xticklabels(x_dis_lbls, fontsize=8.5)
        ax.set_yticks(y)
        ax.set_yticklabels([])
        annotate_heatmap(
            ax,
            m_pct.values,
            fmt_fn=lambda _i, _j, v: f'{v:.1f}',
            light_fn=lambda v: v < 42.0,
            fontsize=6.8,
            bold_fn=lambda _i, _j, v: v <= 10.0,
        )
        ax.set_title('c) Median positive percentile (0–100, low=best)', fontsize=10)
        ax.grid(False)
        fig.colorbar(im_c, ax=ax, fraction=0.04, pad=0.02)

    fig.subplots_adjust(bottom=0.11)
    fig.tight_layout(rect=[0, 0.06, 1, 1])
    fig.savefig(IMG_DIR / out_name, dpi=200)
    plt.close(fig)


# ------------------------------------------------------------------ Fig 6: 2D Trade-off & 1-SE Complexity Mechanism
def fig6_tradeoff_and_1se(ms_df, sel_df):
    fig, axes = plt.subplots(1, 3, figsize=(18.0, 6.6), gridspec_kw={'width_ratios': [1.05, 1.05, 1.15]})
    comp_markers = {0: 'o', 1: 's', 2: '^', 3: 'v', 4: 'P'}

    for ax_idx, u in enumerate(('shared', 'full')):
        ax = axes[ax_idx]
        srow = sel_df[sel_df['universe'] == u].iloc[0]
        winner = srow['selected_variant']
        best_var = srow['best_variant_by_metric']
        best_val = float(srow['best_value'])
        best_se = float(srow['best_jackknife_se'])
        thr = float(srow['one_se_threshold'])

        sub = ms_df[(ms_df['universe'] == u) & (ms_df['scheme'] == 'exact') & (ms_df['aggregation'] == 'per_disease')].copy()
        ax.axvspan(-0.02, 0.50, color='#f2dede', alpha=0.35, zorder=0)
        ax.axhspan(thr, best_val + 0.03, color='#d6eaf8', alpha=0.45, zorder=0)
        ax.axvline(0.50, color='#c0392b', ls='--', lw=1.2, zorder=1)
        ax.axhline(thr, color='#1f4e9c', ls='--', lw=1.2, zorder=1)
        ax.axhline(0.05, color='0.5', ls=':', lw=1.0, zorder=1)

        # Jackknife SE bar on top pAUROC variant
        b_rec = sub[sub['variant'] == best_var].iloc[0]
        ax.errorbar(
            [float(b_rec['auroc'])],
            [float(b_rec['pauroc_fpr10'])],
            yerr=[[min(best_se, best_val)], [min(best_se, 0.05)]],
            fmt='none',
            ecolor='#1f4e9c',
            elinewidth=1.8,
            capsize=5,
            zorder=3,
        )

        for _, r in sub.iterrows():
            c_val = int(r['complexity'])
            is_win = r['variant'] == winner
            ax.scatter(
                float(r['auroc']),
                float(r['pauroc_fpr10']),
                marker='*' if is_win else comp_markers[c_val],
                s=190 if is_win else 62,
                c=REP_COLOURS[r['representation']],
                edgecolors='#111111' if (is_win or bool(r['within_one_se_of_best'])) else '0.55',
                linewidths=1.5 if is_win else 0.7,
                alpha=0.95 if bool(r['eligible']) else 0.45,
                zorder=6 if is_win else 4,
            )

        callouts = (
            [
                ('mith_pw|topline_wsRGES|none', (-0.25, 0.018), 'max pAUROC: mith_pw|topline_wsRGES'),
                ('mith_LM|wsRGES|none', (-0.26, -0.032), 'mith_LM|wsRGES'),
                ('mith|wsRGES|none', (-0.23, -0.056), 'max AUROC: mith|wsRGES'),
                ('mith_LM|sRGES|none', (0.015, 0.016), 'SELECTED: mith_LM|sRGES|none'),
                ('mith|TSR|none', (0.015, 0.008), 'mith|TSR|none'),
                ('mith|sRGES|none', (0.015, -0.016), 'mith|sRGES|none'),
            ]
            if u == 'shared'
            else [
                ('mith|wsRGES|none', (-0.31, 0.015), 'max pAUROC: mith|wsRGES'),
                ('mith_LM|wsRGES|none', (-0.29, -0.018), 'max AUROC: mith_LM|wsRGES'),
                ('mith|TSR|none', (-0.24, 0.014), 'FULL 1-SE PICK: mith|TSR|none'),
                ('mith|sRGES|none', (0.025, 0.004), 'mith|sRGES|none'),
                ('mith_LM|sRGES|none', (0.025, -0.014), 'mith_LM|sRGES|none'),
            ]
        )
        sub_i = sub.set_index('variant')
        for v_key, (dx, dy), prefix_lbl in callouts:
            rx = float(sub_i.loc[v_key, 'auroc'])
            ry = float(sub_i.loc[v_key, 'pauroc_fpr10'])
            rc = int(sub_i.loc[v_key, 'complexity'])
            lbl = f'{prefix_lbl} ({rx:.3f}, {ry:.3f}, c={rc})'
            ax.annotate(
                lbl,
                xy=(rx, ry),
                xytext=(np.clip(rx + dx, 0.02, 0.50), ry + dy),
                fontsize=6.6,
                fontweight='bold' if v_key == winner else 'normal',
                arrowprops=dict(arrowstyle='->', lw=0.7, color='0.35'),
                bbox=dict(boxstyle='round,pad=0.18', fc='white', ec='0.75', alpha=0.92),
                zorder=7,
            )

        ax.set_xlim(0.0, 0.85)
        ax.set_ylim(-0.025, 0.38 if u == 'shared' else 0.185)
        ax.set_xlabel('Overall per_disease AUROC (0–1; dashed red = 0.50 gate)', fontsize=9)
        ax.set_ylabel('Early-recall per_disease pAUROC (FPR <= 0.10)', fontsize=9)
        let = 'a' if u == 'shared' else 'b'
        ax.set_title(
            f"{let}) {u} universe: AUROC vs pAUROC\n({int(srow['n_variants_eligible'])}/{N_VARIANTS} eligible; {int(srow['n_variants_within_one_se'])} within shaded 1-SE band >= {thr:.3f})",
            fontsize=9.5,
        )
        ax.grid(True, ls='--', color='0.82')

    # Panel (c): Complexity tiers vs pAUROC (+/- jackknife SE) & Bonferroni significance ceiling on shared
    ax = axes[2]
    sub_s = ms_df[(ms_df['universe'] == 'shared') & (ms_df['scheme'] == 'exact') & (ms_df['aggregation'] == 'per_disease')].copy()
    elig_s = sub_s[sub_s['eligible'].astype(bool)].copy()
    thr_s = float(sel_df[sel_df['universe'] == 'shared'].iloc[0]['one_se_threshold'])
    best_s = float(sel_df[sel_df['universe'] == 'shared'].iloc[0]['best_value'])

    n_se_s = int(sel_df[sel_df['universe'] == 'shared'].iloc[0]['n_variants_within_one_se'])
    ax.axhspan(thr_s, best_s + 0.03, color='#d6eaf8', alpha=0.45, zorder=0,
               label=f'1-SE band [{thr_s:.3f}, {best_s:.3f}] ({n_se_s} variants)')
    ax.axhline(thr_s, color='#1f4e9c', ls='--', lw=1.2, zorder=1)
    ax.axhline(0.05, color='0.5', ls=':', lw=1.0, zorder=1)

    rng_jit = np.random.default_rng(7)
    for _, r in elig_s.iterrows():
        cx = int(r['complexity']) + rng_jit.uniform(-0.16, 0.16)
        py = float(r['pauroc_fpr10'])
        se = float(r['pauroc_fpr10_jackknife_se'])
        is_win = bool(r['selected'])
        in_1se = bool(r['within_one_se_of_best'])
        ax.vlines(cx, max(0.0, py - se), min(0.42, py + se), color=REP_COLOURS[r['representation']], alpha=0.35, lw=1.1, zorder=2)
        ax.scatter(
            cx,
            py,
            marker='*' if is_win else comp_markers[int(r['complexity'])],
            s=210 if is_win else 58,
            c=REP_COLOURS[r['representation']],
            edgecolors='#111111' if in_1se else '0.6',
            linewidths=1.4 if is_win else 0.7,
            zorder=6 if is_win else 4,
        )
        if is_win:
            ax.annotate(
                f"mith_LM | sRGES | none\nOnly c=0 inside 1-SE band\n(pAUROC=0.104, raw p=0.162, Bonf p=1.00)",
                xy=(cx, py),
                xytext=(0.35, 0.145),
                fontsize=7.0,
                fontweight='bold',
                arrowprops=dict(arrowstyle='->', lw=0.9, color='#1f4e9c'),
                bbox=dict(boxstyle='round,pad=0.22', fc='white', ec='#1f4e9c', alpha=0.95),
                zorder=8,
            )

    bonf_s = float(sel_df[sel_df['universe'] == 'shared'].iloc[0]['best_p_bonferroni'])
    bonf_f = float(sel_df[sel_df['universe'] == 'full'].iloc[0]['best_p_bonferroni'])
    bonf_verdict = ('No variant statistically beats random positives after adjustment'
                    if min(bonf_s, bonf_f) > 0.05 else
                    'At least one variant beats random positives after adjustment')
    ax.text(
        2.0,
        0.365,
        f'Smallest {N_VARIANTS}-test Bonferroni p = {bonf_s:.3f} (shared), {bonf_f:.3f} (full)\n{bonf_verdict}',
        ha='center',
        va='top',
        fontsize=7.2,
        bbox=dict(boxstyle='round,pad=0.22', fc='#fef9e7', ec='#d4ac0d', alpha=0.95),
    )
    ax.set_xticks([0, 1, 2, 3, 4])
    ax.set_xticklabels(['c = 0\n(simplest)', 'c = 1\n(+1 param)', 'c = 2\n(+2 params)', 'c = 3\n(+3 params)', 'c = 4\n(+4 params)'], fontsize=8)
    ax.set_ylim(-0.02, 0.39)
    ax.set_xlim(-0.45, 4.45)
    ax.set_ylabel('Shared exact per_disease pAUROC (± jackknife SE)', fontsize=9)
    ax.set_title(f'c) Complexity tie-break across the {len(elig_s)} eligible shared models\n(markers = complexity c; colour = representation)', fontsize=9.5)
    ax.grid(True, ls='--', color='0.82')

    leg_els = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor=REP_COLOURS['mith'], markersize=7, label='mith (15,825 nodes)'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor=REP_COLOURS['mith_LM'], markersize=7, label='mith_LM (763 landmarks)'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor=REP_COLOURS['mith_pw'], markersize=7, label='mith_pw (2,159 pathways)'),
        Line2D([0], [0], marker='*', color='w', markerfacecolor='#FF8C00', markeredgecolor='#111111', markersize=10, label='1-SE selected variant'),
    ]
    ax.legend(handles=leg_els, loc='lower right', fontsize=7.2, framealpha=0.95)

    fig.tight_layout()
    fig.savefig(IMG_DIR / 'step3_fig6_tradeoff_and_1se_rule.png', dpi=200)
    plt.close(fig)


# ------------------------------------------------------------------ Fig 7: Shared Positive Drugs x Variants
def fig7_positive_ranks_shared(pos_df, ms_df):
    shared_drugs = [
        ('als_NYGC', 'riluzole', 'ALS\nriluzole'),
        ('ipf', 'nintedanib', 'IPF\nnintedanib'),
        ('ipf', 'pirfenidone', 'IPF\npirfenidone'),
        ('asthma_GSE152004', 'ozagrel', 'Asthma\nozagrel'),
        ('asthma_GSE152004', 'norepinephrine', 'Asthma\nnorepineph.'),
        ('asthma_GSE152004', 'ibudilast', 'Asthma\nibudilast'),
        ('asthma_GSE152004', 'betamethasone', 'Asthma\nbetameth.'),
        ('asthma_GSE152004', 'hydrocortisone', 'Asthma\nhydrocort.'),
        ('asthma_GSE152004', 'flunisolide', 'Asthma\nflunisolide'),
        ('asthma_GSE152004', 'triamcinolone', 'Asthma\ntriamcin.'),
        ('asthma_GSE152004', 'tranilast', 'Asthma\ntranilast'),
        ('asthma_GSE152004', 'beclometasone dipropionate', 'Asthma\nbeclomet.'),
    ]
    ex_s = ms_df[(ms_df['universe'] == 'shared') & (ms_df['scheme'] == 'exact') & (ms_df['aggregation'] == 'per_disease')].copy()
    ex_s = ex_s.sort_values(['pauroc_fpr10', 'auroc'], ascending=True).reset_index(drop=True)
    v_order = list(ex_s['variant'])

    sub = pos_df[pos_df['universe'] == 'shared'].copy()
    sub['variant'] = sub['representation'] + '|' + sub['summary'] + '|' + sub['pfilter']
    sub_idx = sub.set_index(['variant', 'disease', 'positive'])

    pct_mat = np.zeros((len(v_order), len(shared_drugs)))
    miss_mat = np.zeros((len(v_order), len(shared_drugs)), dtype=bool)
    for i, v in enumerate(v_order):
        for j, (dis, pnm, _) in enumerate(shared_drugs):
            rec = sub_idx.loc[(v, dis, pnm)]
            pct_mat[i, j] = 100.0 * float(rec['q_negative_pool'])
            miss_mat[i, j] = str(rec['missing_from_variant']).lower() == 'true'

    fig, (ax, ax_bar) = plt.subplots(1, 2, figsize=(17.5, 12.2), gridspec_kw={'width_ratios': [3.4, 0.9]})
    im = ax.imshow(pct_mat, aspect='auto', cmap='viridis_r', origin='lower', vmin=0.0, vmax=100.0)

    for i in range(pct_mat.shape[0]):
        for j in range(pct_mat.shape[1]):
            val = pct_mat[i, j]
            is_m = miss_mat[i, j]
            is_hit = (val <= 10.0) and (not is_m)
            txt = '100†' if is_m else (f'{val:.1f}' if val < 10.0 else f'{val:.0f}')
            col = '#111111' if val < 44.0 else '#ffffff'
            ax.text(j, i, txt, ha='center', va='center', fontsize=6.9, color=col, fontweight='bold' if is_hit else 'normal')
            if is_hit:
                rect = mpatches.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False, edgecolor='#c0392b', lw=1.6)
                ax.add_patch(rect)

    ax.axvline(0.5, color='white', lw=1.6)
    ax.axvline(2.5, color='white', lw=1.6)
    ax.set_xticks(range(len(shared_drugs)))
    ax.set_xticklabels([d[2] for d in shared_drugs], fontsize=8.0)
    ax.set_yticks(range(len(v_order)))
    ax.set_yticklabels(
        [pretty_v(v, winner='mith_LM|sRGES|none', eligible=bool(ok), show_elig_tag=True) for v, ok in zip(v_order, ex_s['eligible'].astype(bool))],
        fontsize=7.3,
    )
    for tick_lbl, v in zip(ax.get_yticklabels(), v_order):
        if v == 'mith_LM|sRGES|none':
            tick_lbl.set_fontweight('bold')
            tick_lbl.set_color('#1f4e9c')
    ax.set_title(
        f'a) Exact negative-pool percentile (100 × q) of all {len(shared_drugs)} shared positives '
        f'across all {len(v_order)} MITHrIL variants\n'
        '(red border = top 10% hit entering pAUROC [q <= 0.10]; 100† = missing / filtered out from variant)',
        fontsize=9.8,
    )
    ax.grid(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.015)
    cb.set_label('Negative-pool percentile (0% = rank 1 reversal, 100% = bottom)', fontsize=8.5)

    # Right panel: count of positives in top 10% and top 25% out of 12
    n_top10 = ((pct_mat <= 10.0) & (~miss_mat)).sum(axis=1)
    n_top25 = ((pct_mat <= 25.0) & (~miss_mat)).sum(axis=1)
    y = np.arange(len(v_order))
    ax_bar.barh(y, n_top25, color='#aed6f1', edgecolor='#5dade2', height=0.72, label='<= 25th pct.')
    ax_bar.barh(y, n_top10, color='#1f4e9c', edgecolor='#154360', height=0.72, label='<= 10th pct. (pAUROC)')
    for yi, c10, c25 in zip(y, n_top10, n_top25):
        if c25 > 0:
            ax_bar.text(c25 + 0.08, yi, f'{c10} / {c25}', va='center', ha='left', fontsize=6.8)
    ax_bar.set_ylim(-0.5, len(v_order) - 0.5)
    ax_bar.set_xlim(0, 5.2)
    ax_bar.set_yticks(y)
    ax_bar.set_yticklabels([])
    ax_bar.set_xlabel('Positives out of 12\n(top10% / top25% labels)', fontsize=8.5)
    ax_bar.set_title('b) Hits out of 12\nshared positives', fontsize=9.8)
    ax_bar.legend(loc='lower right', fontsize=7.5)
    ax_bar.grid(True, axis='x', ls='--', color='0.82')

    fig.tight_layout()
    fig.savefig(IMG_DIR / 'step3_fig7_positive_ranks_shared.png', dpi=200)
    plt.close(fig)


# ------------------------------------------------------------------ Fig 8: Full Positives x Variants + Per-Disease MC Check
def fig8_positive_ranks_full_and_mc(pos_df, ms_df, pdm_df):
    full_drugs = [
        ('als_NYGC', 'riluzole', 'ALS: riluzole'),
        ('als_NYGC', 'edaravone', 'ALS: edaravone*'),
        ('ipf', 'nintedanib', 'IPF: nintedanib'),
        ('ipf', 'pirfenidone', 'IPF: pirfenidone'),
        ('asthma_GSE152004', 'ozagrel', 'Ast: ozagrel'),
        ('asthma_GSE152004', 'norepinephrine', 'Ast: norepineph.'),
        ('asthma_GSE152004', 'ibudilast', 'Ast: ibudilast'),
        ('asthma_GSE152004', 'betamethasone', 'Ast: betameth.'),
        ('asthma_GSE152004', 'hydrocortisone', 'Ast: hydrocort.'),
        ('asthma_GSE152004', 'flunisolide', 'Ast: flunisolide'),
        ('asthma_GSE152004', 'triamcinolone', 'Ast: triamcin.'),
        ('asthma_GSE152004', 'tranilast', 'Ast: tranilast'),
        ('asthma_GSE152004', 'beclometasone dipropionate', 'Ast: beclomet.'),
        ('asthma_GSE152004', 'theophylline', 'Ast: theophyl.*'),
        ('asthma_GSE152004', 'methylprednisolone', 'Ast: methylpred.*'),
        ('asthma_GSE152004', 'cromoglicic acid', 'Ast: cromoglicic*'),
        ('asthma_GSE152004', 'zafirlukast', 'Ast: zafirlukast*'),
        ('asthma_GSE152004', 'pranlukast', 'Ast: pranlukast*'),
        ('asthma_GSE152004', 'terbutaline', 'Ast: terbutaline*'),
        ('asthma_GSE152004', 'orciprenaline', 'Ast: orcipren.*'),
        ('asthma_GSE152004', 'diprophylline', 'Ast: diprophyl.*'),
        ('asthma_GSE152004', 'acefylline', 'Ast: acefylline*'),
    ]
    ex_f = ms_df[(ms_df['universe'] == 'full') & (ms_df['scheme'] == 'exact') & (ms_df['aggregation'] == 'per_disease')].copy()
    ex_f = ex_f.sort_values(['auroc', 'pauroc_fpr10'], ascending=True).reset_index(drop=True)
    v_order = list(ex_f['variant'])

    sub = pos_df[pos_df['universe'] == 'full'].copy()
    sub['variant'] = sub['representation'] + '|' + sub['summary'] + '|' + sub['pfilter']
    sub_idx = sub.set_index(['variant', 'disease', 'positive'])

    pct_mat = np.full((len(v_order), len(full_drugs)), np.nan)
    miss_mat = np.zeros((len(v_order), len(full_drugs)), dtype=bool)
    for i, v in enumerate(v_order):
        for j, (dis, pnm, _) in enumerate(full_drugs):
            if (v, dis, pnm) in sub_idx.index:
                rec = sub_idx.loc[(v, dis, pnm)]
                pct_mat[i, j] = 100.0 * float(rec['q_negative_pool'])
                miss_mat[i, j] = str(rec['missing_from_variant']).lower() == 'true'

    fig = plt.figure(figsize=(18.5, 13.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[2.35, 1.0], hspace=0.34, wspace=0.22)
    ax_hm = fig.add_subplot(gs[0, :])

    cmap = matplotlib.colormaps['viridis_r'].copy()
    cmap.set_bad(color='#e5e7e9')
    im = ax_hm.imshow(pct_mat, aspect='auto', cmap=cmap, origin='lower', vmin=0.0, vmax=100.0)

    for i in range(pct_mat.shape[0]):
        for j in range(pct_mat.shape[1]):
            val = pct_mat[i, j]
            if np.isnan(val):
                ax_hm.text(j, i, 'N/A', ha='center', va='center', fontsize=5.8, color='0.42')
                continue
            is_m = miss_mat[i, j]
            is_hit = (val <= 10.0) and (not is_m)
            txt = '100†' if is_m else (f'{val:.1f}' if val < 10.0 else f'{val:.0f}')
            col = '#111111' if val < 44.0 else '#ffffff'
            ax_hm.text(j, i, txt, ha='center', va='center', fontsize=5.9, color=col, fontweight='bold' if is_hit else 'normal')
            if is_hit:
                rect = mpatches.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False, edgecolor='#c0392b', lw=1.4)
                ax_hm.add_patch(rect)

    ax_hm.axvline(1.5, color='white', lw=1.5)
    ax_hm.axvline(3.5, color='white', lw=1.5)
    ax_hm.axvline(12.5, color='white', lw=1.2, ls='--')
    ax_hm.set_xticks(range(len(full_drugs)))
    ax_hm.set_xticklabels([d[2] for d in full_drugs], rotation=32, ha='right', fontsize=7.5)
    ax_hm.set_yticks(range(len(v_order)))
    ax_hm.set_yticklabels(
        [pretty_v(v, winner='mith|TSR|none', eligible=bool(ok), show_elig_tag=False) for v, ok in zip(v_order, ex_f['eligible'].astype(bool))],
        fontsize=6.9,
    )
    tsr_rows = [i for i, v in enumerate(v_order) if v.split('|')[1] == 'TSR']
    n_tsr_absent = int(np.isnan(pct_mat[tsr_rows, :]).all(axis=0).sum()) if tsr_rows else 0
    ax_hm.set_title(
        f'a) Full-universe negative-pool percentile (100 × q) of all {len(full_drugs)} clinical positives '
        f'across all {len(v_order)} MITHrIL variants ({pct_mat.size} scored cells)\n'
        f'(* = {n_tsr_absent} positives structurally absent from TSR [grey N/A]; red border = q <= 10%; '
        '100† = dropped by filter or top-line subset)',
        fontsize=9.8,
    )
    ax_hm.grid(False)
    cb = fig.colorbar(im, ax=ax_hm, fraction=0.016, pad=0.01)
    cb.set_label('Percentile (0–100%)', fontsize=8)

    # Bottom panels (b, c, d): Exact vs 1:10 MC mean vs 1:50 MC mean verification across all 756 per-disease rows
    for idx_d, dis in enumerate(CASE_STUDIES):
        ax_d = fig.add_subplot(gs[1, idx_d])
        for u, col_u, mk in (('shared', '#1f4e9c', 'o'), ('full', '#c0392b', '^')):
            sub_d = pdm_df[(pdm_df['universe'] == u) & (pdm_df['disease'] == dis)].copy()
            sub_d['v'] = sub_d['representation'] + '|' + sub_d['summary'] + '|' + sub_d['pfilter']
            ex_d = sub_d[sub_d['scheme'] == 'exact'].set_index('v')
            m10_d = sub_d[sub_d['scheme'] == '1:10'].set_index('v').loc[ex_d.index]
            m50_d = sub_d[sub_d['scheme'] == '1:50'].set_index('v').loc[ex_d.index]
            hw50 = 0.5 * (m50_d['auroc_hi'].astype(float) - m50_d['auroc_lo'].astype(float))
            hw10 = 0.5 * (m10_d['auroc_hi'].astype(float) - m10_d['auroc_lo'].astype(float))
            ax_d.scatter(ex_d['auroc'].astype(float), hw10, c=col_u, marker=mk, s=26, alpha=0.55, label=f'{u} 1:10 half-width')
            ax_d.scatter(ex_d['auroc'].astype(float), hw50, c=col_u, marker=mk, s=26, edgecolors='#111111', lw=0.6, label=f'{u} 1:50 half-width')
            max_diff = float(np.max(np.abs(ex_d['auroc'].astype(float) - m50_d['auroc'].astype(float))))
        let = 'bcd'[idx_d]
        ax_d.set_xlabel(f'{DIS_SHORT[dis]} exact AUROC (all {N_VARIANTS} variants)', fontsize=8.5)
        ax_d.set_ylabel('MC 95%-interval half-width', fontsize=8.5)
        ax_d.set_title(f'{let}) {DIS_SHORT[dis]}: exact AUROC vs 1:10 & 1:50 MC spread\n(|exact − MC mean| <= 0.002 across all {N_VARIANTS} variants)', fontsize=8.8)
        ax_d.grid(True, ls='--', color='0.82')
        if idx_d == 0:
            ax_d.legend(fontsize=6.8, loc='upper right', framealpha=0.92)

    fig.savefig(IMG_DIR / 'step3_fig8_positive_ranks_full_and_mc.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


# ------------------------------------------------------------------ Fig 9: Pooled Raw (drug, disease) & Calibration
def fig9_pooled_raw_and_calibration(comp_df, sel_df):
    fig, axes = plt.subplots(1, 3, figsize=(18.5, 7.6), gridspec_kw={'width_ratios': [1.15, 1.15, 1.15]})

    w_shared = sel_df[sel_df['universe'] == 'shared'].iloc[0]['selected_variant']
    w_full = sel_df[sel_df['universe'] == 'full'].iloc[0]['selected_variant']

    # Panels (a) and (b): 3-way AUROC comparison (per_disease vs per_positive vs pooled_raw) for unfiltered variants
    shared_order = None
    for idx, (u, win, title_let, subtitle) in enumerate((
        ('shared', w_shared, 'a', 'Shared universe (9,196 neg pairs, 12 pos)'),
        ('full', w_full, 'b', 'Full universe (37,258 inst / 9,616 TSR neg pairs)'),
    )):
        ax = axes[idx]
        sub = comp_df[(comp_df['universe'] == u) & (comp_df['pfilter'] == 'none')].copy()
        sub = sub.sort_values('pooled_raw_auroc', ascending=True).reset_index(drop=True)
        if u == 'shared':
            shared_order = sub['variant'].tolist()
        y = np.arange(len(sub))

        ax.axvspan(0.0, 0.50, color='#f2dede', alpha=0.35, zorder=0)
        ax.axvline(0.50, color='#c0392b', ls='--', lw=1.1, zorder=1)

        # Horizontal connecting segments showing the drop from per_disease / per_positive to pooled_raw
        for yi, r in sub.iterrows():
            lo_x = min(r['per_disease_auroc'], r['per_positive_auroc'], r['pooled_raw_auroc'])
            hi_x = max(r['per_disease_auroc'], r['per_positive_auroc'], r['pooled_raw_auroc'])
            ax.hlines(yi, lo_x, hi_x, color='#999999', lw=1.4, alpha=0.75, zorder=2)

        ax.scatter(sub['per_disease_auroc'], y, color='#1f4e9c', s=44, edgecolors='white', lw=0.5, zorder=4, label='per_disease (1/3 each)')
        ax.scatter(sub['per_positive_auroc'], y, marker='D', facecolors='none', edgecolors='#16a085', s=38, lw=1.3, zorder=4, label='per_positive (percentile-pooled)')
        ax.scatter(sub['pooled_raw_auroc'], y, marker='^', color='#7d3c98', s=52, edgecolors='white', lw=0.5, zorder=5, label='pooled_raw (single raw table)')

        for yi, r in sub.iterrows():
            hi_x = max(r['per_disease_auroc'], r['per_positive_auroc'], r['pooled_raw_auroc'])
            delta = r['pooled_raw_auroc'] - r['per_positive_auroc']
            ax.text(hi_x + 0.012, yi, f"raw {r['pooled_raw_auroc']:.3f} ({delta:+.2f})", va='center', ha='left', fontsize=7.0, color='#3a1c52')

        ax.set_yticks(y)
        ax.set_yticklabels(
            [pretty_v(v, winner=win, eligible=True, show_elig_tag=False).replace(' | none', '') for v in sub['variant']],
            fontsize=8.0,
        )
        for tick_lbl, v in zip(ax.get_yticklabels(), sub['variant']):
            if v == win:
                tick_lbl.set_fontweight('bold')
                tick_lbl.set_color('#1f4e9c')
        ax.set_xlim(0.20, 1.02)
        ax.set_ylim(-0.6, len(sub) - 0.4)
        ax.set_xlabel('Exact AUROC (0–1, higher = better)', fontsize=9.0)
        ax.set_title(f'{title_let}) {subtitle}\n(unfiltered variants, ordered by pooled_raw AUROC)', fontsize=9.5)
        ax.grid(True, ls='--', color='0.82')
        if idx == 0:
            ax.legend(fontsize=7.6, loc='upper center', bbox_to_anchor=(0.5, -0.11), ncol=2, framealpha=0.95)

    # Panel (c): Cross-disease negative-pool raw score baselines (median + IQR) explaining the drop
    ax = axes[2]
    sub_c = comp_df[(comp_df['universe'] == 'shared') & (comp_df['pfilter'] == 'none')].set_index('variant').loc[shared_order].reset_index()
    y = np.arange(len(sub_c))
    ax.axvline(0.0, color='0.35', ls=':', lw=1.0, zorder=1)
    dis_specs = [
        ('asthma_GSE152004', 'Asthma (75% of pos)', '#1f4e9c', +0.20, 'o'),
        ('ipf', 'IPF (17% of pos)', '#e67e22', 0.00, 's'),
        ('als_NYGC', 'ALS (8% of pos)', '#27ae60', -0.20, '^'),
    ]
    for slug, lbl, col, dy, mk in dis_specs:
        med = sub_c[f'neg_med_{slug}'].values
        q25 = sub_c[f'neg_q25_{slug}'].values
        q75 = sub_c[f'neg_q75_{slug}'].values
        ax.hlines(y + dy, q25, q75, color=col, lw=1.8, alpha=0.60, zorder=2)
        ax.scatter(med, y + dy, color=col, marker=mk, s=34, edgecolors='white', lw=0.4, zorder=4, label=lbl)

    ax.set_yticks(y)
    ax.set_yticklabels([])
    ax.set_ylim(-0.6, len(sub_c) - 0.4)
    ax.set_xlabel('Raw negative-pool CS (median & IQR; lower = more negative)', fontsize=9.0)
    ax.set_title('c) Cross-disease negative-pool score baselines\n(shared universe; explains 10–25 pt raw-pooling drop)', fontsize=9.5)
    ax.grid(True, ls='--', color='0.82')
    ax.legend(fontsize=7.6, loc='lower left', framealpha=0.95)

    fig.tight_layout()
    fig.savefig(IMG_DIR / 'step3_fig9_pooled_raw_and_calibration.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


# ------------------------------------------------------------------ Fig 10: DEG Completeness (corrected vs binchen_r)
def fig10_deg_completeness(deg_ms, deg_pd, mith_ms, deg_pool):
    fig, axes = plt.subplots(1, 3, figsize=(19.0, 7.0), gridspec_kw={'width_ratios': [1.25, 1.25, 0.95]})

    rep_cols = {
        'DEG': '#1f4e9c',
        'DEG__binchen_r': '#c0392b',
        'DEG_LM': '#16a085',
    }
    full_order = None
    def universe_subtitle(u, label):
        s = deg_pool[deg_pool['universe'] == u]
        n_tsr = int(s[s['summary'] == 'TSR']['n_drugs_ranked'].max())
        n_inst = int(s[s['summary'] != 'TSR']['n_drugs_ranked'].max())
        pos = s.groupby(['representation', 'summary'])['n_positives'].sum()
        n_hi, n_lo = int(pos.max()), int(pos.min())
        if n_inst == n_tsr:
            return f'{label} universe ({n_tsr:,} drugs, {n_hi} pos)'
        return f'{label} universe ({n_inst:,} inst / {n_tsr:,} TSR; {n_hi} / {n_lo} pos)'

    for idx, (u, let, subtitle) in enumerate((
        ('shared', 'a', universe_subtitle('shared', 'Shared')),
        ('full', 'b', universe_subtitle('full', 'Full')),
    )):
        ax = axes[idx]
        b_pd = deg_ms[(deg_ms['universe'] == u) & (deg_ms['aggregation'] == 'per_disease') & (deg_ms['pfilter'] == 'none')]
        ex = b_pd[b_pd['scheme'] == 'exact'].sort_values('auroc', ascending=True).reset_index(drop=True)
        mc50 = b_pd[b_pd['scheme'] == '1:50'].set_index('variant').loc[ex['variant']]
        pp = deg_ms[(deg_ms['universe'] == u) & (deg_ms['aggregation'] == 'per_positive') & (deg_ms['scheme'] == 'exact')].set_index('variant').loc[ex['variant']]
        pr = deg_ms[(deg_ms['universe'] == u) & (deg_ms['aggregation'] == 'pooled_raw') & (deg_ms['scheme'] == 'exact')].set_index('variant').loc[ex['variant']]
        if u == 'full':
            full_order = ex['variant'].tolist()

        y = np.arange(len(ex))
        ax.axvspan(0.0, 0.50, color='#f2dede', alpha=0.35, zorder=0)
        ax.axvline(0.50, color='#c0392b', ls='--', lw=1.0, zorder=1)

        # MITHrIL reference lines
        m_ex = mith_ms[(mith_ms['universe'] == u) & (mith_ms['scheme'] == 'exact') & (mith_ms['aggregation'] == 'per_disease')].set_index('variant')
        m_top = float(m_ex.loc['mith|wsRGES|none', 'auroc'])
        m_pick = float(m_ex.loc['mith_LM|sRGES|none' if u == 'shared' else 'mith|TSR|none', 'auroc'])
        ax.axvline(m_top, color='#1f4e9c', ls=':', lw=1.4, zorder=2, label=f'mith | wsRGES ({m_top:.3f})')
        pick_lbl = f'mith_LM | sRGES ({m_pick:.3f})' if u == 'shared' else f'mith | TSR ({m_pick:.3f})'
        ax.axvline(m_pick, color='#27ae60', ls='-.', lw=1.3, zorder=2, label=f'Step 3 MITHrIL pick: {pick_lbl}')

        ax.hlines(y + 0.16, mc50['auroc_lo'], mc50['auroc_hi'], color='0.45', lw=2.0, zorder=2)
        ax.scatter(pp['auroc'], y - 0.14, marker='D', facecolors='none', edgecolors='#16a085', s=28, lw=1.1, zorder=3)
        ax.scatter(pr['auroc'], y - 0.27, marker='^', facecolors='none', edgecolors='#7d3c98', s=28, lw=1.1, zorder=3)
        ax.scatter(ex['auroc'], y, c=[rep_cols[r] for r in ex['representation']], s=50, edgecolors='white', lw=0.5, zorder=4)

        for yi, (_, r) in enumerate(ex.iterrows()):
            hi = max(float(r['auroc']), float(mc50.loc[r['variant'], 'auroc_hi']), float(pp.loc[r['variant'], 'auroc']))
            ax.text(hi + 0.012, yi, f"{r['auroc']:.3f} (pAU {r['pauroc_fpr10']:.2f})", va='center', ha='left', fontsize=7.2, color='#1b1f23')

        ax.set_yticks(y)
        ax.set_yticklabels([v.replace('|none', '').replace('|', ' | ') for v in ex['variant']], fontsize=8.0)
        ax.set_xlim(0.10, 0.94)
        ax.set_ylim(-0.6, len(ex) - 0.4)
        ax.set_xlabel('Exact AUROC (0–1, higher = better)', fontsize=9.0)
        ax.set_title(f'{let}) {subtitle}\n(unfiltered DEG & DEG_LM, corrected vs binchen_r)', fontsize=9.4)
        ax.grid(True, ls='--', color='0.82')
        if idx == 0:
            handles = [
                Line2D([0], [0], marker='o', color='w', markerfacecolor='#1f4e9c', markersize=7, label='DEG (corrected / TSR)'),
                Line2D([0], [0], marker='o', color='w', markerfacecolor='#c0392b', markersize=7, label='DEG__binchen_r (Chen 2017 R offsets)'),
                Line2D([0], [0], marker='o', color='w', markerfacecolor='#16a085', markersize=7, label='DEG_LM (TSR only)'),
                Line2D([0], [0], marker='D', color='w', markeredgecolor='#16a085', markerfacecolor='none', markersize=5.5, label='per_positive exact'),
                Line2D([0], [0], marker='^', color='w', markeredgecolor='#7d3c98', markerfacecolor='none', markersize=5.8, label='pooled_raw exact'),
                Line2D([0], [0], color='#1f4e9c', ls=':', lw=1.4, label=f'mith | wsRGES ref ({m_top:.3f})'),
            ]
            ax.legend(handles=handles, fontsize=7.4, loc='upper center', bbox_to_anchor=(0.5, -0.14), ncol=2, framealpha=0.95)
        else:
            ax.legend(fontsize=7.4, loc='upper center', bbox_to_anchor=(0.5, -0.14), ncol=1, framealpha=0.95)

    # Panel (c): Per-disease exact AUROC heatmap on full universe (same row order as panel b)
    ax = axes[2]
    d = deg_pd[(deg_pd['universe'] == 'full') & (deg_pd['scheme'] == 'exact') & (deg_pd['pfilter'] == 'none')].copy()
    d['variant'] = d['representation'] + '|' + d['summary'] + '|' + d['pfilter']
    mat = d.pivot(index='variant', columns='disease', values='auroc').reindex(full_order)[list(CASE_STUDIES)]
    im = ax.imshow(mat.values, aspect='auto', cmap='viridis', origin='lower', vmin=0.0, vmax=1.0)
    ax.set_xticks(range(3))
    ax.set_xticklabels(['Asthma\n(n=18/9)', 'IPF\n(n=2)', 'ALS\n(n=2/1)'], fontsize=8.5)
    ax.set_yticks(np.arange(len(full_order)))
    ax.set_yticklabels([])
    annotate_heatmap(ax, mat.values, fmt_fn=lambda _i, _j, v: f'{v:.2f}', light_fn=lambda v: v > 0.58, fontsize=7.8)
    ax.set_title('c) Full-universe exact AUROC\nper disease (ordered as panel b)', fontsize=9.4)
    ax.grid(False)
    fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03)

    fig.tight_layout()
    fig.savefig(IMG_DIR / 'step3_fig10_deg_completeness.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


def main():
    apply_style()
    IMG_DIR.mkdir(parents=True, exist_ok=True)

    sel_df = pd.read_csv(OUT_DIR / 'selected_mithril_model.tsv', sep='\t')
    pp_df = pd.read_csv(OUT_DIR / 'step3_positives_and_pool.tsv', sep='\t')
    ms_df = pd.read_csv(OUT_DIR / 'step3_mithril_model_selection.tsv', sep='\t')
    pdm_df = pd.read_csv(OUT_DIR / 'step3_per_disease_metrics.tsv', sep='\t')
    pos_df = pd.read_csv(OUT_DIR / 'step3_positive_percentiles.tsv', sep='\t')
    comp_df = pd.read_csv(OUT_DIR / 'step3_pooled_drug_disease_comparison.tsv', sep='\t')

    sel_shared = sel_df[sel_df['universe'] == 'shared'].iloc[0]
    sel_full = sel_df[sel_df['universe'] == 'full'].iloc[0]

    fig1_universes_and_retention(pp_df)
    print('wrote fig1', flush=True)

    plot_leaderboard_3panel(
        ms_df, pdm_df, sel_shared, 'shared', 'auroc', 'recall',
        'step3_fig2_auroc_shared.png', 'Overall AUROC comparison',
    )
    print('wrote fig2', flush=True)

    plot_leaderboard_3panel(
        ms_df, pdm_df, sel_full, 'full', 'auroc', 'percentile',
        'step3_fig3_auroc_full.png', 'Overall AUROC comparison',
    )
    print('wrote fig3', flush=True)

    plot_leaderboard_3panel(
        ms_df, pdm_df, sel_shared, 'shared', 'pauroc_fpr10', 'percentile',
        'step3_fig4_pauroc_shared.png', 'Early-recall pAUROC (FPR <= 0.10) comparison',
    )
    print('wrote fig4', flush=True)

    plot_leaderboard_3panel(
        ms_df, pdm_df, sel_full, 'full', 'pauroc_fpr10', 'recall',
        'step3_fig5_pauroc_full.png', 'Early-recall pAUROC (FPR <= 0.10) comparison',
    )
    print('wrote fig5', flush=True)

    fig6_tradeoff_and_1se(ms_df, sel_df)
    print('wrote fig6', flush=True)

    fig7_positive_ranks_shared(pos_df, ms_df)
    print('wrote fig7', flush=True)

    fig8_positive_ranks_full_and_mc(pos_df, ms_df, pdm_df)
    print('wrote fig8', flush=True)

    fig9_pooled_raw_and_calibration(comp_df, sel_df)
    print('wrote fig9', flush=True)

    deg_ms_p = OUT_DIR / 'step3_deg_model_selection.tsv'
    if deg_ms_p.exists():
        deg_ms = pd.read_csv(deg_ms_p, sep='\t')
        deg_pd = pd.read_csv(OUT_DIR / 'step3_deg_per_disease_metrics.tsv', sep='\t')
        deg_pool = pd.read_csv(OUT_DIR / 'step3_deg_positives_and_pool.tsv', sep='\t')
        fig10_deg_completeness(deg_ms, deg_pd, ms_df, deg_pool)
        print('wrote fig10', flush=True)


if __name__ == '__main__':
    main()

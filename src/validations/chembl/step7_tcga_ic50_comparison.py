"""
Spearman correlation of every per-drug score of the TCGA cancers (BRCA, BRCA Luminal A, LIHC, COAD)
with drug IC50 on a matched cancer cell line, with paired-bootstrap confidence intervals and the
differences against two reference scores.

Design
------
- Scores: every representation (DEG, DEG_LM, mith, mith_LM, mith_pw, mith_pw_filt, mith_sig) x per-drug collapse
  (wsRGES, sRGES_all, topline_wsRGES, topline_sRGES, srges, srges_71off, best, best_all, wsRGES_chen2017w, TSR when a
  drug-wise CS run exists) of `tcga_wsRGES_per_drug_corrected.tsv` / `brca_lumA_wsRGES_per_drug_corrected.tsv`;
  the published Chen 2017 sRGES (`lincs_cancer_sRGES.csv`, column `sRGES`, BRCA file for both BRCA panels);
  the 58-line `binchen_r` DEG scores (`*_per_drug_DEG__binchen_r.tsv`: wsRGES, srges, srges_71off, sRGES_all,
  wsRGES_chen2017w, topline_wsRGES, topline_sRGES).
- IC50: SD8.xlsx rows with standard_type IC50 on the line (median per pert_iname, nM), or the per-compound
  medians of `LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv` (SD8 and ChEMBL 37, HUH7 / HEPG2).
- Panels (cancer signature -> validation line, IC50 source); role 'primary' = the validation line of
  each cancer (BRCA_LumA -> MCF7 SD8, LIHC -> HUH7 ChEMBL 37, COAD -> HT29 SD8), 'secondary' = the others.
  On HUH7 panels the validation-line collapses (srges, srges_71off, best; computed on HEPG2) are not evaluated.
- Statistic: Spearman rho(score, IC50) on the drugs with both values; positive rho = more negative score
  with lower IC50. Two-sided p from scipy. 95% CI = 2.5/97.5 percentiles of B paired bootstrap resamples of
  the drugs (fixed seed). delta_vs_binchen = rho(model) - rho(Chen 2017 published) on the drugs shared by
  the model, the published score and the IC50; delta_vs_deg = rho(model) - rho(DEG | wsRGES) on the
  drugs shared with DEG | wsRGES; delta_vs_deg_same = rho(model) - rho(DEG | same collapse) on the drugs
  shared with the DEG score of the same collapse (representation compared at fixed collapse); each with
  its paired-bootstrap 95% CI and the bootstrap fraction <= 0.
- Step-3 selections flagged: `mith_LM | sRGES_all` (shared universe) and `mith | TSR` (full universe);
  `mith | wsRGES` flagged as the highest-AUROC variant of the case-study benchmark.
- Rows with n < 3 drugs carry NaN statistics.

Inputs (conf.BINCHEN_VALIDATION_OUT_DIR unless stated)
-------------------------------------------------------
tcga_wsRGES_per_drug_corrected.tsv, brca_lumA_wsRGES_per_drug_corrected.tsv,
tcga_wsRGES_per_drug_DEG__binchen_r.tsv, brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv,
LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv; conf.ic50_file (SD8.xlsx); conf.BC_DISEASE_DATA/<cancer>/lincs_cancer_sRGES.csv.

Outputs
-------
- conf.BINCHEN_VALIDATION_OUT_DIR/step7_tcga_ic50_all_models.tsv (one row per panel x model)
- conf.BINCHEN_VALIDATION_OUT_DIR/step7_tsr_agreement.tsv (agreement of each TSR score with the per-instance
  collapses of the same representation: Spearman rho between the two scores over all drugs with both
  ('scope' = all_drugs) and over the IC50 compounds of each panel that have both, with the rho of each score
  with IC50 on those same compounds)
- conf.BINCHEN_VALIDATION_OUT_DIR/step7_tsr_sign.tsv (sign structure of the TSR scores: per cancer and
  configuration ('scope' = all_drugs) the fraction of drugs with |score| < NEAR_ZERO and with score > 0; per
  panel ('scope' = ic50_compounds) the number of compounds with negative / positive score, their median
  IC50 (nM), the Spearman rho with IC50 of the sign alone and of the score within each sign group)
- conf.IMG_DIR/validations/chembl/step7_fig1_ic50_leaderboard_all_models.png (rho and 95% CI per panel)
- conf.IMG_DIR/validations/chembl/step7_fig2_delta_vs_binchen.png (rho and delta_vs_binchen matrices)
- conf.IMG_DIR/validations/chembl/step7_fig3_scatter_key_models.png (score vs log10 IC50)
- conf.IMG_DIR/validations/chembl/step7_fig4_preselected_comparisons.png (delta rho with 95% CI of the
  step-3 selections, DEG | wsRGES and DEG | TSR on the primary panels)

Usage
-----
    cd src && PYTHONPATH=. python validations/chembl/step7_tcga_ic50_comparison.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '4'

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

import conf
from case_study.common import apply_style
from loader import load_IC50
from validations.chembl.wsRGES_IC50_correlations import DRUG

OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR
IMG_DIR = conf.IMG_DIR / 'validations' / 'chembl'

N_BOOT = 2000
SEED = 7
MIN_N = 3
FIG_MIN_N = 10

REPS_ORDER = ['DEG', 'DEG_LM', 'mith', 'mith_LM', 'mith_pw', 'mith_pw_filt', 'mith_sig']
ALL_COLLAPSES = ['wsRGES', 'sRGES_all', 'topline_wsRGES', 'topline_sRGES', 'sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL', 'best_all',
                 'wsRGES_chen2017w', 'TSR']
PICK_SHARED = ('mith_LM', 'sRGES_all')
PICK_FULL = ('mith', 'TSR')
TOP_AUROC = ('mith', 'wsRGES')
DEG_REF = ('DEG', 'wsRGES')

PANELS = [  # id, cancer, line, IC50 source, role, label
    ('BRCA_LumA__MCF7__SD8', 'BRCA_LumA', 'MCF7', 'SD8', 'primary', 'BRCA_LumA → MCF7 (SD8)'),
    ('LIHC__HUH7__ChEMBL37', 'LIHC', 'HUH7', 'ChEMBL37', 'primary', 'LIHC → HUH7 (ChEMBL 37)'),
    ('COAD__HT29__SD8', 'COAD', 'HT29', 'SD8', 'primary', 'COAD → HT29 (SD8)'),
    ('BRCA__MCF7__SD8', 'BRCA', 'MCF7', 'SD8', 'secondary', 'BRCA bulk → MCF7 (SD8)'),
    ('LIHC__HUH7__SD8', 'LIHC', 'HUH7', 'SD8', 'secondary', 'LIHC → HUH7 (SD8)'),
    ('LIHC__HEPG2__SD8', 'LIHC', 'HEPG2', 'SD8', 'secondary', 'LIHC → HEPG2 (SD8)'),
    ('LIHC__HEPG2__ChEMBL37', 'LIHC', 'HEPG2', 'ChEMBL37', 'secondary', 'LIHC → HEPG2 (ChEMBL 37)'),
]
PANEL_LABEL = {p[0]: p[5] for p in PANELS}
PRIMARY = [p[0] for p in PANELS if p[4] == 'primary']

REP_COLORS = {
    'BinChen2017_published': '#c0392b',
    'DEG__binchen_r': '#922b21',
    'DEG': '#34495e',
    'DEG_LM': '#5d6d7e',
    'mith': '#1f4e9c',
    'mith_LM': '#2e86c1',
    'mith_pw': '#27ae60',
    'mith_pw_filt': '#8e44ad',
    'mith_sig': '#d35400',
}


# ---------------------------------------------------------------- inputs

def load_binchen_published(cancer_sd8):
    df = pd.read_csv(conf.BC_DISEASE_DATA / cancer_sd8 / 'lincs_cancer_sRGES.csv')[[DRUG, 'sRGES']].copy()
    df[DRUG] = df[DRUG].astype(str)
    df['score'] = pd.to_numeric(df['sRGES'], errors='coerce')
    assert not df[DRUG].duplicated().any()
    return df.dropna(subset=['score']).set_index(DRUG)['score']


def load_sd8_ic50(cancer_sd8, cell_line):
    raw, _ = load_IC50(conf.ic50_file, cancer_sd8, cell_line=cell_line, IC50_ONLY=True, IC_50_binchen_SD5=True)
    assert (raw['standard_units'] == 'nM').all()
    df = raw[[DRUG, 'standard_value']].copy()
    df[DRUG] = df[DRUG].astype(str)
    df['ic50'] = pd.to_numeric(df['standard_value'], errors='coerce')
    return df.dropna(subset=['ic50']).groupby(DRUG)['ic50'].median()


def load_coverage_ic50(cov_df, col_name):
    sub = cov_df[[DRUG, col_name]].dropna().copy()
    sub[DRUG] = sub[DRUG].astype(str)
    sub['ic50'] = pd.to_numeric(sub[col_name], errors='coerce')
    return sub.dropna(subset=['ic50']).groupby(DRUG)['ic50'].median()


def series(df, cfg, coll):
    s = df[(df['config'] == cfg) & (df['collapse'] == coll)][[DRUG, 'score']].dropna()
    assert not s[DRUG].duplicated().any(), (cfg, coll)
    return s.set_index(DRUG)['score']


# ---------------------------------------------------------------- statistics

def _rho_rows(a, b):
    """Row-wise Spearman rho of two (B, n) arrays."""
    ra = rankdata(a, axis=1)
    rb = rankdata(b, axis=1)
    ra -= ra.mean(axis=1, keepdims=True)
    rb -= rb.mean(axis=1, keepdims=True)
    den = np.sqrt((ra ** 2).sum(axis=1) * (rb ** 2).sum(axis=1))
    with np.errstate(invalid='ignore', divide='ignore'):
        return (ra * rb).sum(axis=1) / den


def boot_idx(n):
    """Bootstrap resamples of n drugs; the same seed for every comparison of the same size."""
    return np.random.default_rng([SEED, n]).integers(0, n, size=(N_BOOT, n))


def rho_ci(s, y):
    i = s.index.intersection(y.index).sort_values()
    n = len(i)
    if n < MIN_N:
        return n, np.nan, np.nan, np.nan, np.nan
    a, b = s[i].values, y[i].values
    r, p = spearmanr(a, b)
    k = boot_idx(n)
    bs = _rho_rows(a[k], b[k])
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return n, float(r), float(p), float(lo), float(hi)


def delta_ci(s, ref, y):
    """rho(s) - rho(ref) on shared drugs, paired bootstrap 95% CI and fraction of resamples <= 0."""
    i = s.index.intersection(ref.index).intersection(y.index).sort_values()
    n = len(i)
    if n < MIN_N:
        return n, np.nan, np.nan, np.nan, np.nan, np.nan
    a, c, b = s[i].values, ref[i].values, y[i].values
    r_ref = float(spearmanr(c, b).statistic)
    d = float(spearmanr(a, b).statistic) - r_ref
    k = boot_idx(n)
    ds = _rho_rows(a[k], b[k]) - _rho_rows(c[k], b[k])
    lo, hi = np.nanpercentile(ds, [2.5, 97.5])
    return n, r_ref, d, float(lo), float(hi), float(np.nanmean(ds <= 0))


def eval_row(base, s, y, bc, deg, deg_same=None):
    n, r, p, lo, hi = rho_ci(s, y)
    nb, rbc, dbc, dbc_lo, dbc_hi, fbc = delta_ci(s, bc, y)
    nd, rdeg, dd, dd_lo, dd_hi, fd = delta_ci(s, deg, y) if deg is not None else (0,) + (np.nan,) * 5
    ns, rds, ds, ds_lo, ds_hi, fs = delta_ci(s, deg_same, y) if deg_same is not None else (0,) + (np.nan,) * 5
    return {**base, 'n_drugs': n, 'spearman_r': r, 'spearman_pval': p, 'r_ci_lo': lo, 'r_ci_hi': hi,
            'n_shared_binchen': nb, 'binchen_r_on_shared': rbc, 'delta_r_vs_binchen': dbc,
            'delta_binchen_ci_lo': dbc_lo, 'delta_binchen_ci_hi': dbc_hi, 'delta_binchen_frac_le0': fbc,
            'n_shared_deg': nd, 'deg_r_on_shared': rdeg, 'delta_r_vs_deg_wsRGES': dd,
            'delta_deg_ci_lo': dd_lo, 'delta_deg_ci_hi': dd_hi, 'delta_deg_frac_le0': fd,
            'n_shared_deg_same': ns, 'deg_same_r_on_shared': rds, 'delta_r_vs_deg_same_collapse': ds,
            'delta_deg_same_ci_lo': ds_lo, 'delta_deg_same_ci_hi': ds_hi, 'delta_deg_same_frac_le0': fs}


def eval_panel(panel, ic50, scores_df, bc, bcr_df):
    pid, cancer, line, src, role, _ = panel
    meta = {'panel': pid, 'cancer': cancer, 'cell_line': line, 'ic50_source': src, 'panel_role': role}
    deg = series(scores_df, *DEG_REF)
    rows = []

    def flags(cfg, coll):
        return {'is_step3_pick_shared': (cfg, coll) == PICK_SHARED, 'is_step3_pick_full': (cfg, coll) == PICK_FULL,
                'is_step3_top_auroc': (cfg, coll) == TOP_AUROC}

    rows.append(eval_row({**meta, 'config': 'BinChen2017_published', 'collapse': 'sRGES_published',
                          'model': 'BinChen2017_published | sRGES', **flags(None, None)}, bc, ic50, bc, deg))

    bcr_colls = (
        ('wsRGES', 'sRGES_all', 'wsRGES_chen2017w', 'topline_wsRGES', 'topline_sRGES')
        if line == 'HUH7'
        else ('wsRGES', 'sRGES_MBL', 'sRGES_MBL_71off', 'sRGES_all', 'wsRGES_chen2017w', 'topline_wsRGES', 'topline_sRGES')
    )
    for coll in bcr_colls:
        s = series(bcr_df, 'DEG', coll) if 'config' in bcr_df else None
        if s is None or len(s) == 0:
            continue
        rows.append(eval_row({**meta, 'config': 'DEG__binchen_r', 'collapse': coll, 'model': f'DEG__binchen_r | {coll}',
                              **flags(None, None)}, s, ic50, bc, deg))

    colls = [c for c in ALL_COLLAPSES if not (line == 'HUH7' and c in ('sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL'))]
    for cfg in REPS_ORDER:
        for coll in colls:
            s = series(scores_df, cfg, coll)
            if len(s) == 0:
                continue
            deg_same = series(scores_df, 'DEG', coll)
            rows.append(eval_row({**meta, 'config': cfg, 'collapse': coll, 'model': f'{cfg} | {coll}',
                                  **flags(cfg, coll)}, s, ic50, bc, deg, deg_same if len(deg_same) else None))
    return rows


# ---------------------------------------------------------------- figures

def tag(r):
    if r['is_step3_pick_shared']:
        return ' [step-3 pick, shared]'
    if r['is_step3_pick_full']:
        return ' [step-3 pick, full]'
    if r['is_step3_top_auroc']:
        return ' [step-3 top AUROC]'
    if r['config'] == 'BinChen2017_published':
        return ' [published]'
    return ''


def plot_fig1_leaderboard(res):
    keep = {'wsRGES', 'sRGES_all', 'topline_wsRGES', 'topline_sRGES', 'sRGES_MBL', 'sRGES_MBL_71off', 'TSR', 'sRGES_published'}
    fig, axes = plt.subplots(2, 4, figsize=(27.0, 18.5))
    axes = axes.ravel()
    for ax, (pid, *_rest) in zip(axes, PANELS):
        sub = res[(res['panel'] == pid) & res['collapse'].isin(keep) & (res['n_drugs'] >= FIG_MIN_N)
                  & (res['config'] != 'DEG__binchen_r')].sort_values('spearman_r').reset_index(drop=True)
        bc_r = float(sub.loc[sub['config'] == 'BinChen2017_published', 'spearman_r'].iloc[0])
        y = np.arange(len(sub))
        ax.axvline(0.0, color='0.35', lw=0.8, zorder=1)
        ax.axvline(bc_r, color=REP_COLORS['BinChen2017_published'], ls='--', lw=1.3, zorder=2)
        ax.barh(y, sub['spearman_r'], color=[REP_COLORS.get(c, '#555555') for c in sub['config']],
                height=0.68, alpha=0.85, zorder=3)
        ax.errorbar(sub['spearman_r'], y, xerr=[sub['spearman_r'] - sub['r_ci_lo'], sub['r_ci_hi'] - sub['spearman_r']],
                    fmt='none', ecolor='0.15', elinewidth=0.8, capsize=1.8, zorder=4)
        ax.set_yticks(y)
        ax.set_yticklabels([('Chen 2017 published | sRGES' if r['config'] == 'BinChen2017_published' else r['model']) + tag(r)
                            for _, r in sub.iterrows()], fontsize=7.3)
        for tl, (_, r) in zip(ax.get_yticklabels(), sub.iterrows()):
            if tag(r):
                tl.set_fontweight('bold')
                tl.set_color(REP_COLORS['BinChen2017_published'] if r['config'] == 'BinChen2017_published' else '#1f4e9c')
        for yi, (_, r) in enumerate(sub.iterrows()):
            x = max(r['r_ci_hi'], 0) + 0.015 if r['spearman_r'] >= 0 else min(r['r_ci_lo'], 0) - 0.015
            ax.text(x, yi, f"{r['spearman_r']:.2f} (n={int(r['n_drugs'])})", va='center',
                    ha='left' if r['spearman_r'] >= 0 else 'right', fontsize=6.4)
        ax.set_xlim(-1.55, 1.25)
        ax.set_xlabel('Spearman ρ (score, IC50) with 95% bootstrap CI', fontsize=8.5)
        role = res.loc[res['panel'] == pid, 'panel_role'].iloc[0]
        ax.set_title(f'{PANEL_LABEL[pid]} — {role}', fontsize=10.0, fontweight='bold')
        ax.grid(True, axis='x', ls='--', color='0.82')
    axes[-1].axis('off')
    handles = [Line2D([0], [0], color=REP_COLORS[k], lw=6, label=l) for k, l in [
        ('BinChen2017_published', 'Chen 2017 published sRGES'), ('DEG', 'DEG'), ('DEG_LM', 'DEG_LM'),
        ('mith', 'mith'), ('mith_LM', 'mith_LM'), ('mith_pw', 'mith_pw'), ('mith_pw_filt', 'mith_pw_filt'),
        ('mith_sig', 'mith_sig')]]
    handles.append(Line2D([0], [0], color=REP_COLORS['BinChen2017_published'], ls='--', lw=1.4,
                          label='ρ of the Chen 2017 published sRGES'))
    axes[-1].legend(handles=handles, loc='center', fontsize=10, frameon=False)
    fig.suptitle('Spearman ρ between per-drug score and IC50 (n ≥ 10 drugs; positive = more negative score, lower IC50)',
                 fontsize=12.5, fontweight='bold')
    fig.tight_layout(rect=[0, 0, 1, 0.975])
    fig.savefig(IMG_DIR / 'step7_fig1_ic50_leaderboard_all_models.png', dpi=200)
    plt.close(fig)


def plot_fig2_matrix(res):
    fig2_colls = ['wsRGES', 'sRGES_all', 'topline_wsRGES', 'topline_sRGES', 'sRGES_MBL', 'sRGES_MBL_71off', 'TSR']
    row_specs = [('BinChen2017_published', 'sRGES_published')] + [
        (cfg, coll) for cfg in REPS_ORDER for coll in fig2_colls]
    rows = [rc for rc in row_specs if len(res[(res['config'] == rc[0]) & (res['collapse'] == rc[1]) & (res['n_drugs'] >= FIG_MIN_N)])]
    pids = [p[0] for p in PANELS]
    shape = (len(rows), len(pids))
    mat_r, mat_d, sig_r, sig_d = np.full(shape, np.nan), np.full(shape, np.nan), np.zeros(shape, bool), np.zeros(shape, bool)
    for i, (cfg, coll) in enumerate(rows):
        for j, pid in enumerate(pids):
            h = res[(res['panel'] == pid) & (res['config'] == cfg) & (res['collapse'] == coll) & (res['n_drugs'] >= FIG_MIN_N)]
            if len(h):
                h = h.iloc[0]
                mat_r[i, j], mat_d[i, j] = h['spearman_r'], h['delta_r_vs_binchen']
                sig_r[i, j] = h['r_ci_lo'] > 0 or h['r_ci_hi'] < 0
                sig_d[i, j] = cfg != 'BinChen2017_published' and (h['delta_binchen_ci_lo'] > 0 or h['delta_binchen_ci_hi'] < 0)
    labels = []
    for cfg, coll in rows:
        r = {'config': cfg, 'is_step3_pick_shared': (cfg, coll) == PICK_SHARED,
             'is_step3_pick_full': (cfg, coll) == PICK_FULL, 'is_step3_top_auroc': (cfg, coll) == TOP_AUROC}
        labels.append(('Chen 2017 published | sRGES' if cfg == 'BinChen2017_published' else f'{cfg} | {coll}') + tag(r))
    fig, axes = plt.subplots(1, 2, figsize=(18.0, 14.0), sharey=True)
    for ax, mat, sig, cmap, title in (
        (axes[0], mat_r, sig_r, 'RdBu_r', 'a) Spearman ρ (score, IC50); † = 95% CI excludes 0'),
        (axes[1], mat_d, sig_d, 'BrBG', 'b) Δρ = ρ(model) − ρ(Chen 2017 published), shared drugs; † = 95% CI excludes 0'),
    ):
        im = ax.imshow(mat, aspect='auto', cmap=cmap, vmin=-1.0, vmax=1.0)
        ax.set_xticks(range(len(pids)))
        ax.set_xticklabels([PANEL_LABEL[p].replace(' → ', '\n').replace(' (', '\n(') for p in pids], fontsize=8.0)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels(labels, fontsize=8.0)
        for i in range(shape[0]):
            for j in range(shape[1]):
                v = mat[i, j]
                txt = '—' if not np.isfinite(v) else (f'{v:+.2f}' if ax is axes[1] else f'{v:.2f}') + ('†' if sig[i, j] else '')
                ax.text(j, i, txt, ha='center', va='center', fontsize=7.2,
                        color='white' if np.isfinite(v) and abs(v) > 0.55 else '#111111')
        ax.set_title(title, fontsize=9.5, fontweight='bold')
        ax.grid(False)
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    fig.suptitle(f'Spearman ρ and Δρ vs the Chen 2017 published sRGES, every representation × {len(fig2_colls)} collapses (n ≥ 10 drugs)',
                 fontsize=11.5, fontweight='bold')
    fig.tight_layout(rect=[0, 0, 1, 0.975])
    fig.savefig(IMG_DIR / 'step7_fig2_delta_vs_binchen.png', dpi=200)
    plt.close(fig)


def plot_fig3_scatters(panel_data):
    show = ['BRCA_LumA__MCF7__SD8', 'LIHC__HUH7__ChEMBL37', 'COAD__HT29__SD8', 'LIHC__HEPG2__SD8']
    models = [('BinChen2017_published', 'sRGES_published', 'Chen 2017\npublished sRGES'),
              ('DEG', 'wsRGES', 'DEG | wsRGES'),
              ('DEG', 'TSR', 'DEG | TSR'),
              ('mith_LM', 'sRGES_all', 'mith_LM | sRGES_all\n[step-3 pick, shared]'),
              ('mith', 'TSR', 'mith | TSR\n[step-3 pick, full]'),
              ('mith', 'wsRGES', 'mith | wsRGES\n[step-3 top AUROC]')]
    fig, axes = plt.subplots(len(show), len(models), figsize=(21.0, 13.5))
    for i, pid in enumerate(show):
        ic50, scores_df, bc = panel_data[pid]
        for j, (cfg, coll, title) in enumerate(models):
            ax = axes[i, j]
            s = bc if cfg == 'BinChen2017_published' else series(scores_df, cfg, coll)
            k = s.index.intersection(ic50.index)
            x, yv = s[k].values, ic50[k].values
            ax.scatter(x, np.log10(np.maximum(yv, 1e-6)), s=22, alpha=0.72, color=REP_COLORS.get(cfg, '#333333'),
                       edgecolors='white', lw=0.3)
            if len(k) >= MIN_N:
                r, p = spearmanr(x, yv)
                ax.set_title(f'ρ = {r:.3f}, p = {p:.2g}, n = {len(k)}', fontsize=7.6, loc='left')
            if i == 0:
                ax.annotate(title, xy=(0.5, 1.22), xycoords='axes fraction', ha='center', va='bottom',
                            fontsize=9.2, fontweight='bold')
            if j == 0:
                ax.set_ylabel(f'{PANEL_LABEL[pid]}\nlog10(IC50 / nM)', fontsize=8.5, fontweight='bold')
            if i == len(show) - 1:
                ax.set_xlabel('per-drug score (CS units)', fontsize=8.2)
            ax.grid(True, ls='--', color='0.86')
    fig.suptitle('Per-drug score vs log10(IC50): the Chen 2017 published sRGES and the scores fixed before the comparison',
                 fontsize=12.0, fontweight='bold')
    fig.tight_layout(rect=[0, 0, 1, 0.955])
    fig.savefig(IMG_DIR / 'step7_fig3_scatter_key_models.png', dpi=200)
    plt.close(fig)


def plot_fig4_preselected(res):
    """Δρ with 95% CI for the scores fixed before step 7, on the primary panels."""
    items = []
    for pid in PRIMARY:
        p = res[res['panel'] == pid]
        def get(cfg, coll):
            h = p[(p['config'] == cfg) & (p['collapse'] == coll)]
            return h.iloc[0] if len(h) else None
        for (cfg, coll), lab in [(PICK_SHARED, 'mith_LM | sRGES_all (pick, shared)'), (PICK_FULL, 'mith | TSR (pick, full)'),
                                 (TOP_AUROC, 'mith | wsRGES (top AUROC)'), (DEG_REF, 'DEG | wsRGES'),
                                 (('DEG', 'TSR'), 'DEG | TSR')]:
            h = get(cfg, coll)
            refs = [('vs Chen 2017 published', 'delta_r_vs_binchen', 'delta_binchen_ci_lo', 'delta_binchen_ci_hi', 'n_shared_binchen')]
            if cfg != 'DEG':
                refs.append(('vs DEG | wsRGES', 'delta_r_vs_deg_wsRGES', 'delta_deg_ci_lo', 'delta_deg_ci_hi', 'n_shared_deg'))
            if (cfg, coll) == PICK_FULL:
                refs.append(('vs DEG | TSR', 'delta_r_vs_deg_same_collapse', 'delta_deg_same_ci_lo', 'delta_deg_same_ci_hi',
                             'n_shared_deg_same'))
            for refname, dc, lc, hc, nc in refs:
                if h is None:
                    items.append((pid, lab, refname, np.nan, np.nan, np.nan, 0))
                else:
                    items.append((pid, lab, refname, h[dc], h[lc], h[hc], h[nc]))
    df = pd.DataFrame(items, columns=['panel', 'model', 'reference', 'd', 'lo', 'hi', 'n'])
    fig, axes = plt.subplots(1, len(PRIMARY), figsize=(19.0, 8.0), sharey=True)
    ylabels = [f'{m}  {r}' for m, r in df.loc[df['panel'] == PRIMARY[0], ['model', 'reference']].itertuples(index=False)]
    for ax, pid in zip(axes, PRIMARY):
        d = df[df['panel'] == pid].reset_index(drop=True)
        y = np.arange(len(d))[::-1]
        for yi, r in zip(y, d.itertuples()):
            col = '#c0392b' if 'Chen' in r.reference else ('#7d3c98' if 'TSR' in r.reference else '#1f4e9c')
            if np.isfinite(r.d):
                ax.errorbar(r.d, yi, xerr=[[r.d - r.lo], [r.hi - r.d]], fmt='o', color=col, capsize=3, ms=5)
                ax.text(0.98, yi, f'{r.d:+.3f} [{r.lo:+.2f}, {r.hi:+.2f}] n={int(r.n)}', transform=ax.get_yaxis_transform(),
                        ha='right', va='center', fontsize=7.2)
            else:
                ax.text(0.0, yi, 'not available (no drug-wise CS run)', ha='center', va='center', fontsize=7.2, color='0.4')
        ax.axvline(0, color='0.3', lw=0.9)
        ax.set_xlim(-1.05, 1.45)
        ax.set_yticks(y)
        ax.set_yticklabels(ylabels, fontsize=8.2)
        ax.set_title(PANEL_LABEL[pid], fontsize=10, fontweight='bold')
        ax.set_xlabel('Δρ (95% paired-bootstrap CI)', fontsize=8.5)
        ax.grid(True, axis='x', ls='--', color='0.85')
    fig.suptitle('Scores fixed before the IC50 comparison: Δρ vs Chen 2017 published (red), vs DEG | wsRGES (blue), vs DEG | TSR (purple); primary panels',
                 fontsize=11.0, fontweight='bold')
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(IMG_DIR / 'step7_fig4_preselected_comparisons.png', dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------- TSR agreement

AGREE_COLLAPSES = ['sRGES_all', 'wsRGES', 'best_all']
NEAR_ZERO = 0.05


def tsr_agreement(panel_data):
    rows = []
    done = set()
    for pid, (ic50, sc, _bc) in panel_data.items():
        cancer = pid.split('__')[0]
        for cfg in sorted(sc.loc[sc['collapse'] == 'TSR', 'config'].unique()):
            tsr = series(sc, cfg, 'TSR')
            for coll in AGREE_COLLAPSES:
                other = series(sc, cfg, coll)
                both = tsr.index.intersection(other.index)
                if len(both) < MIN_N:
                    continue
                if (cancer, cfg, coll) not in done:
                    done.add((cancer, cfg, coll))
                    rows.append({'scope': 'all_drugs', 'cancer': cancer, 'panel': '', 'config': cfg, 'collapse': coll,
                                 'n': len(both), 'rho_tsr_vs_collapse': float(spearmanr(tsr[both], other[both]).statistic),
                                 'rho_ic50_tsr': np.nan, 'rho_ic50_collapse': np.nan})
                k = both.intersection(ic50.index)
                if len(k) < MIN_N:
                    continue
                rows.append({'scope': 'ic50_compounds', 'cancer': cancer, 'panel': pid, 'config': cfg, 'collapse': coll,
                             'n': len(k), 'rho_tsr_vs_collapse': float(spearmanr(tsr[k], other[k]).statistic),
                             'rho_ic50_tsr': float(spearmanr(tsr[k], ic50[k]).statistic),
                             'rho_ic50_collapse': float(spearmanr(other[k], ic50[k]).statistic)})
    return pd.DataFrame(rows)


def _rho(a, b):
    return float(spearmanr(a, b).statistic) if len(a) >= MIN_N else np.nan


def tsr_sign(panel_data):
    rows, done = [], set()
    for pid, (ic50, sc, _bc) in panel_data.items():
        cancer = pid.split('__')[0]
        for cfg in sorted(sc.loc[sc['collapse'] == 'TSR', 'config'].unique()):
            s = series(sc, cfg, 'TSR')
            if (cancer, cfg) not in done:
                done.add((cancer, cfg))
                rows.append({'scope': 'all_drugs', 'cancer': cancer, 'panel': '', 'config': cfg, 'n': len(s),
                             'frac_abs_lt_near_zero': float((s.abs() < NEAR_ZERO).mean()),
                             'frac_positive': float((s > 0).mean())})
            k = s.index.intersection(ic50.index)
            x, y = s[k], ic50[k]
            neg, pos = x[x < 0].index, x[x > 0].index
            rows.append({'scope': 'ic50_compounds', 'cancer': cancer, 'panel': pid, 'config': cfg, 'n': len(k),
                         'frac_abs_lt_near_zero': float((x.abs() < NEAR_ZERO).mean()),
                         'frac_positive': float((x > 0).mean()),
                         'n_negative': len(neg), 'n_positive': len(pos),
                         'median_ic50_nM_negative': float(y[neg].median()) if len(neg) else np.nan,
                         'median_ic50_nM_positive': float(y[pos].median()) if len(pos) else np.nan,
                         'rho_ic50_score': _rho(x, y), 'rho_ic50_sign': _rho(np.sign(x), y),
                         'rho_ic50_within_negative': _rho(x[neg], y[neg]),
                         'rho_ic50_within_positive': _rho(x[pos], y[pos])})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- main

def main():
    apply_style()
    IMG_DIR.mkdir(parents=True, exist_ok=True)

    tcga = pd.read_csv(OUT_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', sep='\t')
    luma = pd.read_csv(OUT_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', sep='\t')
    bcr_tcga = pd.read_csv(OUT_DIR / 'tcga_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')
    bcr_luma = pd.read_csv(OUT_DIR / 'brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')
    for d in (bcr_tcga, bcr_luma):
        if 'config' not in d:
            d['config'] = 'DEG'
    cov = pd.read_csv(OUT_DIR / 'LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv', sep='\t')
    bc = {c: load_binchen_published(c) for c in ('BRCA', 'LIHC', 'COAD')}

    ic50 = {
        'BRCA_LumA__MCF7__SD8': load_sd8_ic50('BRCA', 'MCF7'),
        'BRCA__MCF7__SD8': load_sd8_ic50('BRCA', 'MCF7'),
        'COAD__HT29__SD8': load_sd8_ic50('COAD', 'HT29'),
        'LIHC__HUH7__SD8': load_coverage_ic50(cov, 'sd8_huh7_ic50_median_nM'),
        'LIHC__HUH7__ChEMBL37': load_coverage_ic50(cov, 'chembl_huh7_ic50_median_nM'),
        'LIHC__HEPG2__SD8': load_coverage_ic50(cov, 'sd8_hepg2_ic50_median_nM'),
        'LIHC__HEPG2__ChEMBL37': load_coverage_ic50(cov, 'chembl_hepg2_ic50_median_nM'),
    }

    rows, panel_data = [], {}
    for panel in PANELS:
        pid, cancer = panel[0], panel[1]
        if cancer == 'BRCA_LumA':
            sc, bcr, ref = luma[luma['cancer'] == 'BRCA_LumA'], bcr_luma, bc['BRCA']
        else:
            sc, bcr, ref = tcga[tcga['cancer'] == cancer], bcr_tcga[bcr_tcga['cancer'] == cancer], bc[cancer]
        rows.extend(eval_panel(panel, ic50[pid], sc, ref, bcr))
        panel_data[pid] = (ic50[pid], sc, ref)
        missing = [c for c in ALL_COLLAPSES if not len(sc[sc['collapse'] == c])]
        if missing:
            print(f'{pid}: collapses absent from the per-drug table: {missing}', flush=True)

    res = pd.DataFrame(rows)
    out = OUT_DIR / 'step7_tcga_ic50_all_models.tsv'
    res.to_csv(out, sep='\t', index=False, float_format='%.6g')
    print(f'Wrote {out} ({len(res)} rows)', flush=True)

    cols = ['model', 'n_drugs', 'spearman_r', 'r_ci_lo', 'r_ci_hi', 'delta_r_vs_binchen', 'delta_binchen_ci_lo',
            'delta_binchen_ci_hi', 'delta_r_vs_deg_wsRGES', 'delta_deg_ci_lo', 'delta_deg_ci_hi']
    for pid in res['panel'].unique():
        print(f'\n=== {pid}')
        sel = res[(res['panel'] == pid) & (res['is_step3_pick_shared'] | res['is_step3_pick_full'] |
                  res['is_step3_top_auroc'] | (res['model'].isin(['DEG | wsRGES', 'BinChen2017_published | sRGES'])))]
        print(sel[cols].round(3).to_string(index=False))

    agree = tsr_agreement(panel_data)
    agree.to_csv(OUT_DIR / 'step7_tsr_agreement.tsv', sep='\t', index=False, float_format='%.6g')
    print(f'Wrote step7_tsr_agreement.tsv ({len(agree)} rows)', flush=True)
    sign = tsr_sign(panel_data)
    sign.to_csv(OUT_DIR / 'step7_tsr_sign.tsv', sep='\t', index=False, float_format='%.6g')
    print(f'Wrote step7_tsr_sign.tsv ({len(sign)} rows)', flush=True)

    plot_fig1_leaderboard(res)
    plot_fig2_matrix(res)
    plot_fig3_scatters(panel_data)
    plot_fig4_preselected(res)
    print('Wrote figures 1-4', flush=True)


if __name__ == '__main__':
    main()

"""
Step #7 of the TCGA IC50 validation plan:
Held-out TCGA ChEMBL IC50 correlation comparison across ALL unfiltered models
(DEG, mith, mith_LM, mith_pw, mith_pw_filt x wsRGES, sRGES_all, topline_wsRGES,
topline_sRGES, srges, best, best_all, wsRGES_chen2017w, TSR) against Bin Chen
2017's published sRGES (lincs_cancer_sRGES.csv, never recomputed) and the
untouched 58-line DEG__binchen_r reproduction.

Validation panels
-----------------
- BRCA_LumA -> MCF7 (SD8.xlsx, Recipe A; primary breast panel)
- BRCA (bulk) -> MCF7 (SD8.xlsx, Recipe A; subtype comparison)
- LIHC -> HUH7 (new primary liver line: both SD8.xlsx and ChEMBL 37 from Step 6)
- LIHC -> HEPG2 (old Bin Chen liver line: both SD8.xlsx and ChEMBL 37 from Step 6)
- COAD -> HT29 (SD8.xlsx, Recipe A)

Statistics: Spearman rho, two-sided p-value, exact n, and exact point difference
delta_rho vs Bin Chen 2017 published sRGES on shared drugs.

Outputs
-------
- other_outputs/binchen2017_validation/step7_tcga_ic50_all_models.tsv
- imgs/validations/chembl/step7_fig1_ic50_leaderboard_all_models.png
- imgs/validations/chembl/step7_fig2_delta_vs_binchen.png
- imgs/validations/chembl/step7_fig3_scatter_key_models.png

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
from scipy.stats import spearmanr

import conf
from case_study.common import apply_style
from validations.chembl.final_step_correlations_IC50_CS import load_IC50
from validations.chembl.wsRGES_IC50_correlations import DRUG

OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR
IMG_DIR = conf.IMG_DIR / 'validations' / 'chembl'

REPS_ORDER = ['DEG', 'mith', 'mith_LM', 'mith_pw', 'mith_pw_filt']
CORE_COLLAPSES = ['wsRGES', 'sRGES_all', 'topline_wsRGES', 'topline_sRGES', 'srges', 'TSR']
ALL_COLLAPSES = ['wsRGES', 'sRGES_all', 'topline_wsRGES', 'topline_sRGES', 'srges', 'best', 'best_all', 'wsRGES_chen2017w', 'TSR']

REP_COLORS = {
    'BinChen2017_published': '#c0392b',
    'DEG__binchen_r': '#922b21',
    'DEG': '#34495e',
    'mith': '#1f4e9c',
    'mith_LM': '#2e86c1',
    'mith_pw': '#27ae60',
    'mith_pw_filt': '#8e44ad',
}


def load_binchen_published(cancer_sd8):
    df = pd.read_csv(conf.BC_DISEASE_DATA / cancer_sd8 / 'lincs_cancer_sRGES.csv')[[DRUG, 'sRGES']].copy()
    df[DRUG] = df[DRUG].astype(str)
    df['score'] = pd.to_numeric(df['sRGES'], errors='coerce')
    return df.dropna(subset=['score']).groupby(DRUG, as_index=False)['score'].mean()


def load_sd8_ic50_matched(cancer_sd8, cell_line):
    raw, _ = load_IC50(conf.ic50_file, cancer_sd8, cell_line=cell_line, IC50_ONLY=True, IC_50_binchen_SD5=True)
    df = raw[[DRUG, 'standard_value']].copy()
    df[DRUG] = df[DRUG].astype(str)
    df['ic50'] = pd.to_numeric(df['standard_value'], errors='coerce')
    return df.dropna(subset=['ic50']).groupby(DRUG, as_index=False)['ic50'].median()


def load_lihc_step6_ic50(cov_df, col_name):
    sub = cov_df[[DRUG, col_name]].dropna().copy()
    sub[DRUG] = sub[DRUG].astype(str)
    sub['ic50'] = pd.to_numeric(sub[col_name], errors='coerce')
    return sub.dropna(subset=['ic50']).groupby(DRUG, as_index=False)['ic50'].median()


def eval_panel(panel_id, cancer, cell_line, ic50_source, ic50_df, scores_df, binchen_df, binchen_r_df):
    rows = []
    # 1) Bin Chen 2017 published sRGES (never recomputed)
    m_bc = binchen_df.merge(ic50_df, on=DRUG)
    rho_bc, p_bc = spearmanr(m_bc['score'], m_bc['ic50'])
    rows.append({
        'panel': panel_id, 'cancer': cancer, 'cell_line': cell_line, 'ic50_source': ic50_source,
        'config': 'BinChen2017_published', 'collapse': 'sRGES_published',
        'model': 'BinChen2017_published | sRGES',
        'n_drugs': int(len(m_bc)), 'spearman_r': float(rho_bc), 'spearman_pval': float(p_bc),
        'n_shared_binchen': int(len(m_bc)), 'binchen_r_on_shared': float(rho_bc),
        'delta_r_vs_binchen': 0.0, 'is_step3_pick': False, 'is_step3_top_auroc': False,
    })

    # 2) Untouched 58-line DEG__binchen_r reproduction (wsRGES; srges only when matched line == validation line)
    if binchen_r_df is not None and len(binchen_r_df):
        bcr_colls = ('wsRGES',) if cell_line == 'HUH7' else ('wsRGES', 'srges')
        for coll in bcr_colls:
            sub = binchen_r_df[binchen_r_df['collapse'] == coll][[DRUG, 'score']].dropna()
            if len(sub) == 0:
                continue
            m = sub.merge(ic50_df, on=DRUG)
            if len(m) < 3:
                continue
            rho, p = spearmanr(m['score'], m['ic50'])
            ms = m.merge(binchen_df.rename(columns={'score': 'bc_score'}), on=DRUG)
            if len(ms) >= 3:
                r_m_sh = float(spearmanr(ms['score'], ms['ic50']).statistic)
                r_bc_sh = float(spearmanr(ms['bc_score'], ms['ic50']).statistic)
                d_bc = r_m_sh - r_bc_sh
            else:
                r_bc_sh, d_bc = np.nan, np.nan
            rows.append({
                'panel': panel_id, 'cancer': cancer, 'cell_line': cell_line, 'ic50_source': ic50_source,
                'config': 'DEG__binchen_r', 'collapse': coll,
                'model': f'DEG__binchen_r | {coll}',
                'n_drugs': int(len(m)), 'spearman_r': float(rho), 'spearman_pval': float(p),
                'n_shared_binchen': int(len(ms)), 'binchen_r_on_shared': r_bc_sh,
                'delta_r_vs_binchen': d_bc, 'is_step3_pick': False, 'is_step3_top_auroc': False,
            })

    # 3) All corrected models (all representations x all collapses)
    # Note: In tcga_wsRGES_per_drug_corrected.tsv, `srges` and `best` for LIHC are computed on HEPG2
    # (HUH7 itself has only 129 LINCS drugs -> n=1 SD8 / n=4 ChEMBL37 per Step 6), so exclude
    # HEPG2-only `srges`/`best` from the HUH7 panels.
    colls_for_panel = [c for c in ALL_COLLAPSES if not (cell_line == 'HUH7' and c in ('srges', 'best'))]
    for cfg in REPS_ORDER:
        sub_c = scores_df[scores_df['config'] == cfg]
        for coll in colls_for_panel:
            sub = sub_c[sub_c['collapse'] == coll][[DRUG, 'score']].dropna()
            if len(sub) == 0:
                continue
            m = sub.merge(ic50_df, on=DRUG)
            n = int(len(m))
            if n < 3:
                rho, p = np.nan, np.nan
            else:
                rho, p = spearmanr(m['score'], m['ic50'])
                rho, p = float(rho), float(p)
            ms = m.merge(binchen_df.rename(columns={'score': 'bc_score'}), on=DRUG)
            if len(ms) >= 3:
                r_m_sh = float(spearmanr(ms['score'], ms['ic50']).statistic)
                r_bc_sh = float(spearmanr(ms['bc_score'], ms['ic50']).statistic)
                d_bc = r_m_sh - r_bc_sh
            else:
                r_bc_sh, d_bc = np.nan, np.nan
            rows.append({
                'panel': panel_id, 'cancer': cancer, 'cell_line': cell_line, 'ic50_source': ic50_source,
                'config': cfg, 'collapse': coll,
                'model': f'{cfg} | {coll}',
                'n_drugs': n, 'spearman_r': rho, 'spearman_pval': p,
                'n_shared_binchen': int(len(ms)), 'binchen_r_on_shared': r_bc_sh,
                'delta_r_vs_binchen': d_bc,
                'is_step3_pick': (cfg == 'mith_LM' and coll == 'sRGES_all'),
                'is_step3_top_auroc': (cfg == 'mith' and coll == 'wsRGES'),
            })
    return rows


def plot_fig1_leaderboard(res_df):
    panels = [
        ('BRCA_LumA__MCF7__SD8', 'a) BRCA_LumA → MCF7 (SD8)'),
        ('BRCA__MCF7__SD8', 'b) BRCA bulk → MCF7 (SD8)'),
        ('LIHC__HUH7__ChEMBL37', 'c) LIHC → HUH7 (ChEMBL 37)'),
        ('LIHC__HUH7__SD8', 'd) LIHC → HUH7 (SD8)'),
        ('LIHC__HEPG2__SD8', 'e) LIHC → HEPG2 (SD8)'),
        ('COAD__HT29__SD8', 'f) COAD → HT29 (SD8)'),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(20.0, 14.5))
    axes = axes.ravel()

    keep_coll = {'wsRGES', 'sRGES_all', 'topline_wsRGES', 'topline_sRGES', 'srges', 'TSR', 'sRGES_published'}
    for ax, (pid, title) in zip(axes, panels):
        sub = res_df[(res_df['panel'] == pid) & (res_df['collapse'].isin(keep_coll)) & (res_df['n_drugs'] >= 10)].copy()
        bc_row = sub[sub['config'] == 'BinChen2017_published'].iloc[0]
        bc_r = float(bc_row['spearman_r'])
        # Exclude DEG__binchen_r from main bars to keep plot crisp (shown in table & Fig 2)
        sub = sub[sub['config'] != 'DEG__binchen_r'].sort_values('spearman_r', ascending=True).reset_index(drop=True)
        y = np.arange(len(sub))
        colors = [REP_COLORS.get(c, '#555555') for c in sub['config']]

        ax.axvline(0.0, color='0.35', ls='-', lw=0.8, zorder=1)
        ax.axvline(bc_r, color='#c0392b', ls='--', lw=1.3, zorder=2, label=f'Bin Chen 2017 published ({bc_r:.3f})')
        ax.barh(y, sub['spearman_r'], color=colors, height=0.68, alpha=0.88, zorder=3)

        lbls = []
        for _, r in sub.iterrows():
            tag = ''
            if r['is_step3_pick']:
                tag = ' [STEP3 PICK]'
            elif r['is_step3_top_auroc']:
                tag = ' [STEP3 TOP AU]'
            elif r['config'] == 'BinChen2017_published':
                tag = ' [REF]'
            lbls.append(f"{r['model']}{tag}")
        ax.set_yticks(y)
        ax.set_yticklabels(lbls, fontsize=7.5)
        for tl, (_, r) in zip(ax.get_yticklabels(), sub.iterrows()):
            if r['is_step3_pick'] or r['is_step3_top_auroc']:
                tl.set_fontweight('bold')
                tl.set_color('#1f4e9c')
            elif r['config'] == 'BinChen2017_published':
                tl.set_fontweight('bold')
                tl.set_color('#c0392b')

        for yi, (_, r) in enumerate(sub.iterrows()):
            val = float(r['spearman_r'])
            p = float(r['spearman_pval'])
            sig = '**' if p < 0.01 else ('*' if p < 0.05 else '')
            ha = 'left' if val >= 0 else 'right'
            dx = 0.012 if val >= 0 else -0.012
            ax.text(val + dx, yi, f"{val:.3f}{sig} (n={int(r['n_drugs'])})", va='center', ha=ha, fontsize=6.7, color='#1b1f23')

        ax.set_xlim(-0.78, 0.90)
        ax.set_xlabel('Spearman ρ (higher = more negative CS predicts lower IC50)', fontsize=8.5)
        ax.set_title(title, fontsize=10.0, fontweight='bold')
        ax.grid(True, axis='x', ls='--', color='0.82')

    handles = [
        Line2D([0], [0], color=REP_COLORS['BinChen2017_published'], lw=6, label='Bin Chen 2017 published (SD5)'),
        Line2D([0], [0], color=REP_COLORS['DEG'], lw=6, label='DEG (64-line corrected / TSR)'),
        Line2D([0], [0], color=REP_COLORS['mith'], lw=6, label='mith (all MITHrIL nodes)'),
        Line2D([0], [0], color=REP_COLORS['mith_LM'], lw=6, label='mith_LM (landmark nodes)'),
        Line2D([0], [0], color=REP_COLORS['mith_pw'], lw=6, label='mith_pw (all pathways)'),
        Line2D([0], [0], color=REP_COLORS['mith_pw_filt'], lw=6, label='mith_pw_filt (Step 4 filtered pathways)'),
        Line2D([0], [0], color='#c0392b', ls='--', lw=1.4, label='Bin Chen 2017 published ρ reference (* p<0.05, ** p<0.01)'),
    ]
    fig.legend(handles=handles, loc='lower center', ncol=4, fontsize=8.5, framealpha=0.95, bbox_to_anchor=(0.5, 0.005))
    fig.suptitle('Step 7 — Held-Out TCGA ChEMBL IC50 Spearman Correlations Across All Unfiltered Models', fontsize=12.5, fontweight='bold', y=0.992)
    fig.tight_layout(rect=[0, 0.045, 1, 0.975])
    fig.savefig(IMG_DIR / 'step7_fig1_ic50_leaderboard_all_models.png', dpi=200)
    plt.close(fig)


def plot_fig2_matrix(res_df):
    panels = [
        ('BRCA_LumA__MCF7__SD8', 'BRCA_LumA\nMCF7 (SD8)'),
        ('BRCA__MCF7__SD8', 'BRCA bulk\nMCF7 (SD8)'),
        ('LIHC__HUH7__ChEMBL37', 'LIHC\nHUH7 (Ch37)'),
        ('LIHC__HUH7__SD8', 'LIHC\nHUH7 (SD8)'),
        ('LIHC__HEPG2__SD8', 'LIHC\nHEPG2 (SD8)'),
        ('LIHC__HEPG2__ChEMBL37', 'LIHC\nHEPG2 (Ch37)'),
        ('COAD__HT29__SD8', 'COAD\nHT29 (SD8)'),
    ]
    row_specs = [('BinChen2017_published', 'sRGES_published')] + [
        (cfg, coll) for cfg in REPS_ORDER for coll in ['wsRGES', 'sRGES_all', 'topline_wsRGES', 'topline_sRGES', 'srges', 'TSR']
    ]
    # Keep only rows that exist in at least one panel with n >= 10
    valid_rows = []
    for cfg, coll in row_specs:
        sub = res_df[(res_df['config'] == cfg) & (res_df['collapse'] == coll) & (res_df['n_drugs'] >= 10)]
        if len(sub):
            valid_rows.append((cfg, coll))

    mat_r = np.full((len(valid_rows), len(panels)), np.nan)
    mat_d = np.full((len(valid_rows), len(panels)), np.nan)
    mat_p = np.full((len(valid_rows), len(panels)), np.nan)
    for i, (cfg, coll) in enumerate(valid_rows):
        for j, (pid, _) in enumerate(panels):
            hit = res_df[(res_df['panel'] == pid) & (res_df['config'] == cfg) & (res_df['collapse'] == coll) & (res_df['n_drugs'] >= 10)]
            if len(hit):
                mat_r[i, j] = float(hit.iloc[0]['spearman_r'])
                mat_d[i, j] = float(hit.iloc[0]['delta_r_vs_binchen'])
                mat_p[i, j] = float(hit.iloc[0]['spearman_pval'])

    fig, axes = plt.subplots(1, 2, figsize=(16.5, 11.5), sharey=True)
    y_lbls = []
    for cfg, coll in valid_rows:
        if cfg == 'BinChen2017_published':
            y_lbls.append('BinChen2017 published | sRGES [REF]')
        elif cfg == 'mith_LM' and coll == 'sRGES_all':
            y_lbls.append('mith_LM | sRGES_all [STEP3 PICK]')
        elif cfg == 'mith' and coll == 'wsRGES':
            y_lbls.append('mith | wsRGES [STEP3 TOP AU]')
        else:
            y_lbls.append(f'{cfg} | {coll}')

    for ax, mat, cmap, vmin, vmax, title, is_delta in (
        (axes[0], mat_r, 'RdBu_r', -0.5, 0.7, 'a) Spearman ρ vs IC50 (* p<0.05, ** p<0.01)', False),
        (axes[1], mat_d, 'BrBG', -0.45, 0.45, 'b) Δρ = ρ(model) − ρ(Bin Chen 2017 published) on shared drugs', True),
    ):
        im = ax.imshow(mat, aspect='auto', cmap=cmap, vmin=vmin, vmax=vmax)
        ax.set_xticks(range(len(panels)))
        ax.set_xticklabels([p[1] for p in panels], fontsize=8.5)
        ax.set_yticks(range(len(valid_rows)))
        if not is_delta:
            ax.set_yticklabels(y_lbls, fontsize=8.2)
            for tl, (cfg, coll) in zip(ax.get_yticklabels(), valid_rows):
                if cfg == 'BinChen2017_published':
                    tl.set_fontweight('bold')
                    tl.set_color('#c0392b')
                elif (cfg == 'mith_LM' and coll == 'sRGES_all') or (cfg == 'mith' and coll == 'wsRGES'):
                    tl.set_fontweight('bold')
                    tl.set_color('#1f4e9c')
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                v = mat[i, j]
                if np.isfinite(v):
                    if not is_delta:
                        p = mat_p[i, j]
                        sig = '**' if p < 0.01 else ('*' if p < 0.05 else '')
                        txt = f'{v:.2f}{sig}'
                        dark_bg = abs(v - 0.1) > 0.35
                    else:
                        txt = f'{v:+.2f}'
                        dark_bg = abs(v) > 0.28
                    ax.text(j, i, txt, ha='center', va='center', fontsize=7.3, color='white' if dark_bg else '#111111')
                else:
                    ax.text(j, i, '—', ha='center', va='center', fontsize=7.3, color='0.55')
        ax.set_title(title, fontsize=10.0, fontweight='bold')
        ax.grid(False)
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)

    fig.suptitle('Step 7 — Complete Representation × Summary IC50 Matrix (Absolute ρ and Δρ vs Bin Chen 2017 Published)', fontsize=11.5, fontweight='bold', y=0.992)
    fig.tight_layout(rect=[0, 0, 1, 0.975])
    fig.savefig(IMG_DIR / 'step7_fig2_delta_vs_binchen.png', dpi=200)
    plt.close(fig)


def plot_fig3_scatters(panel_data):
    panels_show = [
        ('BRCA_LumA__MCF7__SD8', 'BRCA_LumA → MCF7 (SD8)'),
        ('LIHC__HUH7__ChEMBL37', 'LIHC → HUH7 (ChEMBL 37)'),
        ('LIHC__HEPG2__SD8', 'LIHC → HEPG2 (SD8)'),
        ('COAD__HT29__SD8', 'COAD → HT29 (SD8)'),
    ]
    models_show = [
        ('BinChen2017_published', 'sRGES_published', 'Bin Chen 2017\npublished sRGES'),
        ('DEG', 'wsRGES', 'DEG | wsRGES\n(64-line corrected)'),
        ('mith_LM', 'sRGES_all', 'mith_LM | sRGES_all\n[Step 3 1-SE pick]'),
        ('mith', 'wsRGES', 'mith | wsRGES\n[Step 3 top AUROC]'),
        ('mith_pw_filt', 'wsRGES', 'mith_pw_filt | wsRGES\n[Step 4 filtered pw]'),
    ]
    fig, axes = plt.subplots(len(panels_show), len(models_show), figsize=(18.0, 13.5))
    for i, (pid, p_title) in enumerate(panels_show):
        ic50_df, scores_df, binchen_df = panel_data[pid]
        for j, (cfg, coll, m_title) in enumerate(models_show):
            ax = axes[i, j]
            if cfg == 'BinChen2017_published':
                sc = binchen_df
            else:
                sc = scores_df[(scores_df['config'] == cfg) & (scores_df['collapse'] == coll)][[DRUG, 'score']].dropna()
            m = sc.merge(ic50_df, on=DRUG)
            x = m['score'].values
            y = np.log10(np.maximum(m['ic50'].values, 1e-6))
            rho, p = spearmanr(x, m['ic50'].values) if len(m) >= 3 else (np.nan, np.nan)
            col = REP_COLORS.get(cfg, '#333333')
            ax.scatter(x, y, s=22, alpha=0.72, color=col, edgecolors='white', lw=0.3)
            if len(m) >= 3:
                coef = np.polyfit(x, y, 1)
                xs = np.linspace(np.min(x), np.max(x), 50)
                ax.plot(xs, np.polyval(coef, xs), color='#222222', lw=1.1, ls='--')
            ax.text(
                0.04, 0.94, f'ρ = {rho:.3f}\np = {p:.2g}\nn = {len(m)}',
                transform=ax.transAxes, va='top', ha='left', fontsize=7.8,
                bbox=dict(boxstyle='round,pad=0.25', facecolor='white', alpha=0.85, edgecolor='0.8'),
            )
            if i == 0:
                ax.set_title(m_title, fontsize=9.2, fontweight='bold')
            if j == 0:
                ax.set_ylabel(f'{p_title}\nlog10(IC50 nM)', fontsize=8.5, fontweight='bold')
            if i == len(panels_show) - 1:
                ax.set_xlabel('Connectivity / sRGES score', fontsize=8.2)
            ax.grid(True, ls='--', color='0.86')

    fig.suptitle('Step 7 — Score vs log10(IC50) Scatter Panels Across Key Models and Primary Validation Lines', fontsize=12.0, fontweight='bold', y=0.992)
    fig.tight_layout(rect=[0, 0, 1, 0.975])
    fig.savefig(IMG_DIR / 'step7_fig3_scatter_key_models.png', dpi=200)
    plt.close(fig)


def main():
    apply_style()
    IMG_DIR.mkdir(parents=True, exist_ok=True)

    tcga_df = pd.read_csv(OUT_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', sep='\t')
    luma_df = pd.read_csv(OUT_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', sep='\t')
    bc_r_tcga = pd.read_csv(OUT_DIR / 'tcga_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')
    bc_r_luma = pd.read_csv(OUT_DIR / 'brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')
    lihc_cov = pd.read_csv(OUT_DIR / 'LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv', sep='\t')

    binchen_pub = {c: load_binchen_published(c) for c in ('BRCA', 'LIHC', 'COAD')}

    panels_cfg = [
        ('BRCA_LumA__MCF7__SD8', 'BRCA_LumA', 'MCF7', 'SD8', load_sd8_ic50_matched('BRCA', 'MCF7'),
         luma_df[luma_df['cancer'] == 'BRCA_LumA'], binchen_pub['BRCA'], bc_r_luma),
        ('BRCA__MCF7__SD8', 'BRCA', 'MCF7', 'SD8', load_sd8_ic50_matched('BRCA', 'MCF7'),
         tcga_df[tcga_df['cancer'] == 'BRCA'], binchen_pub['BRCA'], bc_r_tcga[bc_r_tcga['cancer'] == 'BRCA']),
        ('LIHC__HUH7__SD8', 'LIHC', 'HUH7', 'SD8', load_lihc_step6_ic50(lihc_cov, 'sd8_huh7_ic50_median_nM'),
         tcga_df[tcga_df['cancer'] == 'LIHC'], binchen_pub['LIHC'], bc_r_tcga[bc_r_tcga['cancer'] == 'LIHC']),
        ('LIHC__HUH7__ChEMBL37', 'LIHC', 'HUH7', 'ChEMBL37', load_lihc_step6_ic50(lihc_cov, 'chembl_huh7_ic50_median_nM'),
         tcga_df[tcga_df['cancer'] == 'LIHC'], binchen_pub['LIHC'], bc_r_tcga[bc_r_tcga['cancer'] == 'LIHC']),
        ('LIHC__HEPG2__SD8', 'LIHC', 'HEPG2', 'SD8', load_lihc_step6_ic50(lihc_cov, 'sd8_hepg2_ic50_median_nM'),
         tcga_df[tcga_df['cancer'] == 'LIHC'], binchen_pub['LIHC'], bc_r_tcga[bc_r_tcga['cancer'] == 'LIHC']),
        ('LIHC__HEPG2__ChEMBL37', 'LIHC', 'HEPG2', 'ChEMBL37', load_lihc_step6_ic50(lihc_cov, 'chembl_hepg2_ic50_median_nM'),
         tcga_df[tcga_df['cancer'] == 'LIHC'], binchen_pub['LIHC'], bc_r_tcga[bc_r_tcga['cancer'] == 'LIHC']),
        ('COAD__HT29__SD8', 'COAD', 'HT29', 'SD8', load_sd8_ic50_matched('COAD', 'HT29'),
         tcga_df[tcga_df['cancer'] == 'COAD'], binchen_pub['COAD'], bc_r_tcga[bc_r_tcga['cancer'] == 'COAD']),
    ]

    all_rows = []
    panel_data = {}
    for pid, cancer, cell_line, src, ic50_df, sc_df, bc_df, bc_r_df in panels_cfg:
        all_rows.extend(eval_panel(pid, cancer, cell_line, src, ic50_df, sc_df, bc_df, bc_r_df))
        panel_data[pid] = (ic50_df, sc_df, bc_df)

    res_df = pd.DataFrame(all_rows)
    out_tsv = OUT_DIR / 'step7_tcga_ic50_all_models.tsv'
    res_df.to_csv(out_tsv, sep='\t', index=False, float_format='%.6g')
    print(f'Wrote {out_tsv} ({len(res_df)} rows)', flush=True)

    for pid, _, _, _, _, _, _, _ in panels_cfg:
        print(f'\n=== TOP 8 MODELS: {pid} (n >= 10) ===')
        sub = res_df[(res_df['panel'] == pid) & (res_df['n_drugs'] >= 10)].sort_values('spearman_r', ascending=False)
        print(sub[['model', 'n_drugs', 'spearman_r', 'spearman_pval', 'delta_r_vs_binchen']].head(8).to_string(index=False))

    plot_fig1_leaderboard(res_df)
    print('Wrote step7_fig1_ic50_leaderboard_all_models.png', flush=True)
    plot_fig2_matrix(res_df)
    print('Wrote step7_fig2_delta_vs_binchen.png', flush=True)
    plot_fig3_scatters(panel_data)
    print('Wrote step7_fig3_scatter_key_models.png', flush=True)


if __name__ == '__main__':
    main()

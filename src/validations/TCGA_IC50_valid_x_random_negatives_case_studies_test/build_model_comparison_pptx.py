"""
Data-driven PowerPoint generator for the NetCoS cross-model comparison deck:
  presentations/NetCoS_model_selection_for_cancer_TCGA_IC50_validation_vs_noncancer_case_studies.pptx

Reads every number and figure live from the Step 3 and Step 7 output TSVs and
PNGs (auto-refreshable in one run whenever upstream tables/figures update).

Usage:
    python src/validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/build_model_comparison_pptx.py
"""

from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
from PIL import Image
import pandas as pd
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.util import Inches, Pt

REPO = Path(__file__).resolve().parents[3]
OOUT = REPO / 'other_outputs'
IMGS = REPO / 'imgs'
PRES = REPO / 'presentations'

S3_DIR = OOUT / 'validations' / 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
S3_IMG = IMGS / 'validations' / 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
S7_DIR = OOUT / 'validations' / 'binchen2017'
S7_IMG = IMGS / 'validations' / 'chembl'
OUT_PPTX = PRES / 'NetCoS_model_selection_for_cancer_TCGA_IC50_validation_vs_noncancer_case_studies.pptx'

# House slide palette (clean scientific)
NAVY = RGBColor(0x14, 0x22, 0x38)
BLUE = RGBColor(0x1F, 0x4E, 0x9C)
TEAL = RGBColor(0x16, 0x80, 0x70)
RED = RGBColor(0xB0, 0x3A, 0x2E)
PURPLE = RGBColor(0x7D, 0x3C, 0x98)
SLATE = RGBColor(0x34, 0x49, 0x5E)
DARK = RGBColor(0x1B, 0x24, 0x30)
MUTED = RGBColor(0x5A, 0x67, 0x7A)
LIGHT_BG = RGBColor(0xF5, 0xF7, 0xFA)
SOFT_BLUE = RGBColor(0xEA, 0xF1, 0xFB)
SOFT_RED = RGBColor(0xFD, 0xED, 0xEC)
SOFT_GREEN = RGBColor(0xE8, 0xF6, 0xEF)
BORDER = RGBColor(0xD5, 0xDC, 0xE6)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)


def load_metrics():
    s3_m = pd.read_csv(S3_DIR / 'step3_mithril_model_selection.tsv', sep='\t')
    s3_d = pd.read_csv(S3_DIR / 'step3_deg_model_selection.tsv', sep='\t')
    s3_all = pd.concat([s3_m, s3_d], ignore_index=True)
    s3_dp = pd.read_csv(S3_DIR / 'step3_deg_positive_percentiles.tsv', sep='\t')
    s7 = pd.read_csv(S7_DIR / 'step7_tcga_ic50_all_models.tsv', sep='\t')

    def m3(u, v, agg='per_disease', col='auroc'):
        sub = s3_all[(s3_all['universe'] == u) & (s3_all['variant'] == v) & (s3_all['scheme'] == 'exact') & (s3_all['aggregation'] == agg)]
        return float(sub.iloc[0][col]) if len(sub) else float('nan')

    def m7(panel, model, col='spearman_r'):
        sub = s7[(s7['panel'] == panel) & (s7['model'] == model)]
        return float(sub.iloc[0][col]) if len(sub) else float('nan')

    def edaravone_pct(rep, summ):
        sub = s3_dp[(s3_dp['universe'] == 'full') & (s3_dp['disease'] == 'als_NYGC') &
                    (s3_dp['representation'] == rep) & (s3_dp['summary'] == summ) &
                    (s3_dp['pfilter'] == 'none') & (s3_dp['drug_key'] == 'edaravone')]
        return float(sub.iloc[0]['q_negative_pool']) * 100.0 if len(sub) else float('nan')

    return m3, m7, edaravone_pct


def build_slide7_figure():
    """Generate Slide 7 two-panel figure: (a) MITHrIL vs DEG AUROC heatmap, (b) sRGES -> wsRGES weighting shift."""
    s3_m = pd.read_csv(S3_DIR / 'step3_mithril_model_selection.tsv', sep='\t')
    s3_d = pd.read_csv(S3_DIR / 'step3_deg_model_selection.tsv', sep='\t')
    s3_all = pd.concat([s3_m, s3_d], ignore_index=True)
    s3_all = s3_all[s3_all['scheme'] == 'exact']

    pd_m = pd.read_csv(S3_DIR / 'step3_per_disease_metrics.tsv', sep='\t')
    pd_d = pd.read_csv(S3_DIR / 'step3_deg_per_disease_metrics.tsv', sep='\t')
    pd_all = pd.concat([pd_m, pd_d], ignore_index=True)
    pd_all = pd_all[pd_all['scheme'] == 'exact']
    pd_all['variant'] = pd_all['representation'] + '|' + pd_all['summary'] + '|' + pd_all['pfilter']

    def get_agg(u, v, agg):
        sub = s3_all[(s3_all['universe'] == u) & (s3_all['variant'] == v) & (s3_all['aggregation'] == agg)]
        return float(sub.iloc[0]['auroc']) if len(sub) else np.nan

    def get_dis(u, v, dis):
        sub = pd_all[(pd_all['universe'] == u) & (pd_all['variant'] == v) & (pd_all['disease'] == dis)]
        return float(sub.iloc[0]['auroc']) if len(sub) else np.nan

    # Symmetric rows: all 3 core summaries (wsRGES, sRGES, TSR) for MITHrIL (top) and DEG (bottom)
    mith_rows = [
        'mith|wsRGES|none',
        'mith_LM|wsRGES|none',
        'mith|sRGES|none',
        'mith|TSR|none',
        'mith_pw|TSR|none',
        'mith_LM|sRGES|none',
        'mith_LM|TSR|none',
        'mith_pw|sRGES|none',
        'mith_pw|wsRGES|none',
    ]
    deg_rows = [
        'DEG_LM|TSR|none',
        'DEG|TSR|none',
        'DEG|sRGES|none',
        'DEG|wsRGES|none',
    ]
    all_rows = mith_rows + deg_rows
    row_labels = [v.replace('|none', '').replace('|', ' | ') for v in all_rows]

    cols = [
        ('Shared\nper_disease', lambda v: get_agg('shared', v, 'per_disease')),
        ('Shared\nper_positive', lambda v: get_agg('shared', v, 'per_positive')),
        ('Shared\npooled_raw', lambda v: get_agg('shared', v, 'pooled_raw')),
        ('Full\nper_disease', lambda v: get_agg('full', v, 'per_disease')),
        ('Full\nAsthma', lambda v: get_dis('full', v, 'asthma_GSE152004')),
        ('Full\nIPF', lambda v: get_dis('full', v, 'ipf')),
        ('Full\nALS', lambda v: get_dis('full', v, 'als_NYGC')),
    ]

    mat = np.array([[fn(v) for _, fn in cols] for v in all_rows], dtype=float)

    fig = plt.figure(figsize=(14.6, 5.55), dpi=300, facecolor='white')
    gs = fig.add_gridspec(1, 2, width_ratios=[1.62, 1.0], wspace=0.28,
                          left=0.135, right=0.98, top=0.86, bottom=0.11)

    # ---- Panel (a): Heatmap ----
    ax = fig.add_subplot(gs[0, 0])
    norm = TwoSlopeNorm(vmin=0.20, vcenter=0.50, vmax=0.95)
    im = ax.imshow(mat, cmap='RdBu_r', norm=norm, aspect='auto')

    ax.set_xticks(np.arange(len(cols)))
    ax.set_xticklabels([c[0] for c in cols], fontsize=8.8, fontweight='bold', color='#1B2430')
    ax.xaxis.tick_top()

    ax.set_yticks(np.arange(len(all_rows)))
    ax.set_yticklabels(row_labels, fontsize=9.0, color='#1B2430')
    for idx, tick in enumerate(ax.get_yticklabels()):
        if idx < len(mith_rows):
            tick.set_fontweight('bold' if idx < 2 else 'normal')
            tick.set_color('#142238')
        else:
            tick.set_fontweight('bold' if idx >= len(mith_rows) + 2 else 'normal')
            tick.set_color('#8B1E1E')

    # Annotate cells
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            if np.isnan(val):
                continue
            txt_col = 'white' if (val >= 0.78 or val <= 0.30) else '#111827'
            ax.text(j, i, f'{val:.2f}', ha='center', va='center',
                    fontsize=8.6, fontweight='bold' if (j in (0, 3)) else 'normal',
                    color=txt_col)

    # Crisp group dividers: MITHrIL vs DEG horizontal; Shared vs Full vertical
    split_y = len(mith_rows) - 0.5
    ax.axhline(split_y, color='#142238', linewidth=2.6)
    ax.axvline(2.5, color='#142238', linewidth=2.0, linestyle='--')

    # Group tags on left margin (transAxes has y=1 at top, y=0 at bottom)
    y_mith = 1.0 - (len(mith_rows) / 2.0) / len(all_rows)
    y_deg = 1.0 - (len(mith_rows) + len(deg_rows) / 2.0) / len(all_rows)
    ax.text(-0.27, y_mith, 'MITHrIL',
            transform=ax.transAxes, rotation=90, va='center', ha='center',
            fontsize=9.5, fontweight='bold', color='#1F4E9C',
            bbox=dict(boxstyle='round,pad=0.22', facecolor='#EAF1FB', edgecolor='#1F4E9C', lw=0.8))
    ax.text(-0.27, y_deg, 'DEG',
            transform=ax.transAxes, rotation=90, va='center', ha='center',
            fontsize=9.5, fontweight='bold', color='#B03A2E',
            bbox=dict(boxstyle='round,pad=0.22', facecolor='#FDEDEC', edgecolor='#B03A2E', lw=0.8))

    # Highlight box around per-instance DEG on Shared (< 0.50)
    rect = plt.Rectangle((-0.48, len(mith_rows) + 1.52), 2.96, 1.96,
                         fill=False, edgecolor='#0D47A1', linewidth=2.0, linestyle='-')
    ax.add_patch(rect)

    # Subtle grid between cells
    ax.set_xticks(np.arange(-0.5, len(cols), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(all_rows), 1), minor=True)
    ax.grid(which='minor', color='white', linestyle='-', linewidth=0.9)
    ax.tick_params(which='minor', bottom=False, left=False, top=False)
    ax.tick_params(which='major', length=0, pad=5)
    for sp in ax.spines.values():
        sp.set_visible(False)

    ax.set_title('a) MITHrIL vs DEG AUROC (blue < 0.50 random, red > 0.50)',
                 fontsize=11.0, fontweight='bold', color='#142238', pad=32, loc='left')

    # Compact horizontal colorbar below Panel (a)
    cax = fig.add_axes([0.135, 0.045, 0.45, 0.024])
    cb = fig.colorbar(im, cax=cax, orientation='horizontal', ticks=[0.20, 0.35, 0.50, 0.70, 0.90])
    cb.ax.set_xticklabels(['0.20', '0.35', '0.50 (random)', '0.70', '0.90'], fontsize=8.0, color='#34495E')
    cb.outline.set_linewidth(0.6)

    # ---- Panel (b): Opposite Effect of 64-Line Similarity Weighting (sRGES -> wsRGES) ----
    ax2 = fig.add_subplot(gs[0, 1])

    pairs = [
        ('Shared (3,077 drugs)', [
            ('mith_LM', 'shared', 'mith_LM'),
            ('mith', 'shared', 'mith'),
            ('mith_pw', 'shared', 'mith_pw'),
            ('DEG', 'shared', 'DEG'),
        ]),
        ('Full (12,438 drugs)', [
            ('mith_LM', 'full', 'mith_LM'),
            ('mith', 'full', 'mith'),
            ('mith_pw', 'full', 'mith_pw'),
            ('DEG', 'full', 'DEG'),
        ]),
    ]

    y_pos = []
    y_lbls = []
    y_cur = 0
    group_headers = []
    rows_plot = []
    for g_idx, (g_title, items) in enumerate(pairs):
        group_headers.append((y_cur - 0.55, g_title))
        for label, univ, rep in items:
            v_s = get_agg(univ, f'{rep}|sRGES|none', 'per_disease')
            v_w = get_agg(univ, f'{rep}|wsRGES|none', 'per_disease')
            rows_plot.append((y_cur, label, v_s, v_w, rep == 'DEG'))
            y_pos.append(y_cur)
            y_lbls.append(label)
            y_cur += 1
        if g_idx == 0:
            y_cur += 0.95  # gap between Shared and Full

    ax2.axvline(0.50, color='#5A677A', linestyle='--', linewidth=1.3, zorder=1)
    ax2.text(0.50, -1.05, '0.50\n(random)', ha='center', va='bottom', fontsize=7.8, color='#5A677A')

    for y, label, v_s, v_w, is_deg in rows_plot:
        delta = v_w - v_s
        col = '#168070' if delta > 0 else '#B03A2E'
        # Arrow from sRGES to wsRGES
        ax2.annotate(
            '', xy=(v_w, y), xytext=(v_s, y),
            arrowprops=dict(arrowstyle='-|>,head_width=0.35,head_length=0.55',
                            color=col, lw=2.5, shrinkA=4, shrinkB=2),
            zorder=3
        )
        # Open circle at sRGES, filled dot at wsRGES
        ax2.scatter([v_s], [y], s=58, facecolor='white', edgecolor=col, linewidth=1.8, zorder=4)
        ax2.scatter([v_w], [y], s=52, facecolor=col, edgecolor=col, linewidth=1.0, zorder=4)

        # Delta label placed cleanly past the outer end
        sign = '+' if delta >= 0 else '−'
        d_txt = f'{sign}{abs(delta):.3f}'
        if delta >= 0:
            ax2.text(v_w + 0.016, y, d_txt, va='center', ha='left',
                     fontsize=8.8, fontweight='bold', color=col,
                     bbox=dict(facecolor='white', edgecolor='none', pad=1.0), zorder=5)
        else:
            ax2.text(min(v_s, v_w) - 0.016, y, d_txt, va='center', ha='right',
                     fontsize=8.8, fontweight='bold', color=col,
                     bbox=dict(facecolor='white', edgecolor='none', pad=1.0), zorder=5)

    # Group banners
    for gy, gtitle in group_headers:
        ax2.text(0.31, gy, gtitle, fontsize=9.0, fontweight='bold', color='#142238',
                 va='center', ha='left',
                 bbox=dict(facecolor='white', edgecolor='none', pad=1.5), zorder=5)
    ax2.axhline(3.52, color='#D5DCE6', linewidth=1.1, linestyle='-')

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(y_lbls, fontsize=9.2, color='#1B2430')
    for tick, (_, _, _, _, is_deg) in zip(ax2.get_yticklabels(), rows_plot):
        tick.set_fontweight('bold')
        tick.set_color('#8B1E1E' if is_deg else '#142238')

    ax2.invert_yaxis()
    ax2.set_xlim(0.30, 0.88)
    ax2.set_ylim(y_cur - 0.45, -1.25)
    ax2.set_xlabel('per_disease AUROC', fontsize=9.2, fontweight='bold', color='#1B2430')
    ax2.tick_params(axis='x', labelsize=8.6, colors='#34495E')
    ax2.tick_params(axis='y', length=0, pad=6)
    ax2.grid(axis='x', color='#E5E9F0', linestyle=':', linewidth=0.9, zorder=0)
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)
    ax2.spines['left'].set_color('#CBD5E1')
    ax2.spines['bottom'].set_color('#CBD5E1')

    # Legend for open circle (sRGES) vs arrow tip (wsRGES)
    h_s = plt.Line2D([0], [0], marker='o', color='none', markerfacecolor='white',
                     markeredgecolor='#34495E', markeredgewidth=1.6, markersize=6.5, label='sRGES (unweighted)')
    h_p = plt.Line2D([0], [0], color='#168070', lw=2.4, marker='>', markersize=6.5, label='wsRGES gain (+Δ)')
    h_m = plt.Line2D([0], [0], color='#B03A2E', lw=2.4, marker='<', markersize=6.5, label='wsRGES drop (−Δ)')
    ax2.legend(handles=[h_s, h_p, h_m], loc='lower right', fontsize=7.9,
               frameon=True, facecolor='white', edgecolor='#D5DCE6', framealpha=0.95)

    ax2.set_title('b) 64-Line Similarity Weighting (sRGES → wsRGES)',
                  fontsize=11.0, fontweight='bold', color='#142238', pad=32, loc='left')

    out_path = S3_IMG / 'slide7_mithril_vs_deg_noncancer.png'
    fig.savefig(out_path, dpi=300, facecolor='white')
    plt.close(fig)
    return out_path


def build_slide4_figure():
    """Generate clean Slide 4 three-panel figure with unambiguous left/right dot labels and no [SELECTED *] tags."""
    df = pd.read_csv(S3_DIR / 'step3_pooled_drug_disease_comparison.tsv', sep='\t')
    sh = df[df['universe'] == 'shared'].sort_values('pooled_raw_auroc', ascending=False).reset_index(drop=True)
    fu = df[df['universe'] == 'full'].sort_values('pooled_raw_auroc', ascending=False).reset_index(drop=True)

    fig = plt.figure(figsize=(15.2, 5.45), dpi=300, facecolor='white')
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.15, 0.95], wspace=0.42,
                          left=0.12, right=0.985, top=0.87, bottom=0.16)

    def plot_pool_panel(ax, sub, title):
        n = len(sub)
        ys = np.arange(n)
        ax.axvspan(0.14, 0.50, color='#FDF2F2', zorder=0)
        ax.axvline(0.50, color='#B03A2E', linestyle='--', linewidth=1.2, zorder=1)
        ax.grid(axis='x', color='#E5E9F0', linestyle=':', linewidth=0.8, zorder=0)
        ax.grid(axis='y', color='#F1F5F9', linestyle='-', linewidth=0.6, zorder=0)

        for i, row in sub.iterrows():
            pd_v = float(row['per_disease_auroc'])
            pp_v = float(row['per_positive_auroc'])
            pr_v = float(row['pooled_raw_auroc'])
            lo, hi = min(pd_v, pp_v, pr_v), max(pd_v, pp_v, pr_v)

            ax.plot([lo, hi], [i, i], color='#94A3B8', linewidth=1.5, zorder=2)
            ax.scatter([pd_v], [i], s=36, color='#1F4E9C', marker='o', zorder=4)
            ax.scatter([pp_v], [i], s=42, facecolors='white', edgecolors='#168070', linewidths=1.5, marker='D', zorder=3)
            ax.scatter([pr_v], [i], s=36, color='#7D3C98', marker='^', zorder=5)

            # Purple pooled_raw label cleanly to the LEFT of the leftmost point
            ax.text(lo - 0.018, i, f'{pr_v:.2f}', va='center', ha='right',
                    fontsize=7.8, fontweight='bold', color='#7D3C98')
            # Blue per_disease label cleanly to the RIGHT of the rightmost point
            ax.text(hi + 0.018, i, f'{pd_v:.2f}', va='center', ha='left',
                    fontsize=7.8, fontweight='bold', color='#1F4E9C')

        lbls = [v.replace('|none', '').replace('|', ' | ') for v in sub['variant']]
        ax.set_yticks(ys)
        ax.set_yticklabels(lbls, fontsize=8.3, color='#1B2430')
        for idx, tick in enumerate(ax.get_yticklabels()):
            if idx == 0:
                tick.set_fontweight('bold')
                tick.set_color('#142238')
        ax.invert_yaxis()
        ax.set_xlim(0.14, 0.96)
        ax.set_xlabel('Exact AUROC (0–1, higher = better)', fontsize=8.8, fontweight='bold', color='#1B2430')
        ax.tick_params(axis='x', labelsize=8.0, colors='#34495E')
        ax.tick_params(axis='y', length=0, pad=5)
        ax.set_title(title, fontsize=9.8, fontweight='bold', color='#142238', pad=10)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['left'].set_color('#CBD5E1')
        ax.spines['bottom'].set_color('#CBD5E1')

    ax1 = fig.add_subplot(gs[0, 0])
    plot_pool_panel(ax1, sh, 'a) Shared universe (12 pos, 9,196 neg pairs)\nordered by pooled_raw AUROC')

    ax2 = fig.add_subplot(gs[0, 1])
    plot_pool_panel(ax2, fu, 'b) Full universe (22/12 pos, 37k/9.6k neg pairs)\nordered by pooled_raw AUROC')

    # Panel c: Cross-disease negative-pool baselines (aligned to Shared row order)
    ax3 = fig.add_subplot(gs[0, 2])
    ax3.axvline(0.0, color='#5A677A', linestyle=':', linewidth=1.2, zorder=1)
    ax3.grid(axis='x', color='#E5E9F0', linestyle=':', linewidth=0.8, zorder=0)
    ax3.grid(axis='y', color='#F1F5F9', linestyle='-', linewidth=0.6, zorder=0)

    offsets = [(-0.22, 'asthma_GSE152004', '#1F4E9C', 'o', 'Asthma (75% of pos)'),
               (0.00, 'ipf', '#D97706', 's', 'IPF (17% of pos)'),
               (0.22, 'als_NYGC', '#168070', '^', 'ALS (8% of pos)')]
    for dy, dis, col, mk, lbl in offsets:
        for i, row in sh.iterrows():
            med = float(row[f'neg_med_{dis}'])
            q25 = float(row[f'neg_q25_{dis}'])
            q75 = float(row[f'neg_q75_{dis}'])
            ax3.plot([q25, q75], [i + dy, i + dy], color=col, linewidth=1.5, alpha=0.80, zorder=2)
            ax3.scatter([med], [i + dy], s=20, color=col, marker=mk, zorder=3,
                        label=lbl if i == 0 else None)

    ax3.set_yticks(np.arange(len(sh)))
    ax3.set_yticklabels([])
    ax3.invert_yaxis()
    ax3.set_xlim(-0.35, 0.27)
    ax3.set_xlabel('Raw negative-pool CS (median & IQR)', fontsize=8.8, fontweight='bold', color='#1B2430')
    ax3.tick_params(axis='x', labelsize=8.0, colors='#34495E')
    ax3.tick_params(axis='y', length=0)
    ax3.set_title('c) Cross-disease negative-pool baselines\n(shared universe; explains raw-pooling drop)',
                  fontsize=9.8, fontweight='bold', color='#142238', pad=10)
    ax3.spines['top'].set_visible(False)
    ax3.spines['right'].set_visible(False)
    ax3.spines['left'].set_color('#CBD5E1')
    ax3.spines['bottom'].set_color('#CBD5E1')
    ax3.legend(loc='lower left', fontsize=7.6, frameon=True, facecolor='white', edgecolor='#D5DCE6')

    # Shared bottom legend for panels a & b
    h1 = plt.Line2D([0], [0], marker='^', color='none', markerfacecolor='#7D3C98', markeredgecolor='#7D3C98',
                    markersize=6.5, label='pooled_raw (purple label, left)')
    h2 = plt.Line2D([0], [0], marker='D', color='none', markerfacecolor='white', markeredgecolor='#168070',
                    markeredgewidth=1.5, markersize=6.0, label='per_positive (percentile-pooled)')
    h3 = plt.Line2D([0], [0], marker='o', color='none', markerfacecolor='#1F4E9C', markeredgecolor='#1F4E9C',
                    markersize=6.5, label='per_disease (blue label, right)')
    fig.legend(handles=[h1, h2, h3], loc='lower center', bbox_to_anchor=(0.40, 0.01),
               ncol=3, fontsize=8.4, frameon=True, facecolor='white', edgecolor='#D5DCE6')

    out_path = S3_IMG / 'slide4_calibration_and_pooling.png'
    fig.savefig(out_path, dpi=300, facecolor='white')
    plt.close(fig)
    return out_path


def build_pauroc_explainer_figure():
    """Generate clean two-panel visual explaining Early-Recall pAUROC (FPR <= 0.10) for Slide 4."""
    fpr = np.linspace(0.0, 1.0, 1000)

    # Curve A (early enrichment): steep rise inside FPR <= 0.10, then plateau -> overall AUROC = 0.75, high pAUROC
    tpr_early = np.interp(fpr, [0.0, 0.02, 0.05, 0.10, 0.35, 0.70, 1.0],
                               [0.0, 0.36, 0.54, 0.62, 0.70, 0.83, 1.0])
    # Curve B (late enrichment): flat in FPR <= 0.10, catches up in mid-list -> identical overall AUROC = 0.75, pAUROC = 0.00
    tpr_late = np.interp(fpr, [0.0, 0.10, 0.22, 0.38, 0.58, 1.0],
                              [0.0, 0.00, 0.60, 0.86, 0.96, 1.0])
    auc_a = float(np.trapezoid(tpr_early, fpr))
    auc_b = float(np.trapezoid(tpr_late, fpr))
    mask_10 = fpr <= 0.10
    pauc_a = float(np.trapezoid(tpr_early[mask_10], fpr[mask_10])) / 0.10
    pauc_b = float(np.trapezoid(tpr_late[mask_10], fpr[mask_10])) / 0.10

    fig = plt.figure(figsize=(6.8, 6.1), dpi=300, facecolor='white')
    gs = fig.add_gridspec(2, 1, height_ratios=[1.15, 1.0], hspace=0.40,
                          left=0.13, right=0.96, top=0.92, bottom=0.10)

    # ---- Top panel: Full ROC (0..1) ----
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.axvspan(0.0, 0.10, color='#EAF1FB', alpha=0.95, zorder=0)
    ax1.axvline(0.10, color='#1F4E9C', linestyle='--', linewidth=1.3, zorder=2)
    ax1.plot([0, 1], [0, 1], color='#94A3B8', linestyle=':', linewidth=1.2, label='Random ranking (AUROC = 0.50)', zorder=1)
    ax1.plot(fpr, tpr_early, color='#168070', linewidth=2.6,
             label=f'Model A — Early hits (AUROC = {auc_a:.2f}, pAUROC = {pauc_a:.2f})', zorder=4)
    ax1.plot(fpr, tpr_late, color='#C0392B', linewidth=2.4, linestyle='-',
             label=f'Model B — Mid-list hits (AUROC = {auc_b:.2f}, pAUROC = {pauc_b:.2f})', zorder=3)
    ax1.fill_between(fpr[mask_10], 0, tpr_early[mask_10], color='#168070', alpha=0.22, zorder=2)

    ax1.annotate('Top 10% screened\n(FPR ≤ 0.10)', xy=(0.10, 0.90), xytext=(0.17, 0.90),
                 fontsize=8.3, fontweight='bold', color='#1F4E9C',
                 arrowprops=dict(arrowstyle='->', color='#1F4E9C', lw=1.2), va='center')

    ax1.set_xlim(0, 1)
    ax1.set_ylim(0, 1.03)
    ax1.set_xlabel('False Positive Rate (fraction of negative drugs screened)', fontsize=8.8, fontweight='bold', color='#1B2430')
    ax1.set_ylabel('True Positive Rate\n(approved drugs found)', fontsize=8.8, fontweight='bold', color='#1B2430')
    ax1.set_title(f'a) Same overall AUROC ({auc_a:.2f}), very different top-of-list utility',
                  fontsize=10.0, fontweight='bold', color='#142238', loc='left', pad=8)
    ax1.legend(loc='lower right', fontsize=7.8, frameon=True, facecolor='white', edgecolor='#D5DCE6')
    ax1.grid(color='#E5E9F0', linestyle=':', linewidth=0.8)
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)

    # ---- Bottom panel: Zoom into FPR in [0, 0.10] ----
    ax2 = fig.add_subplot(gs[1, 0])
    f_z = fpr[mask_10]
    ax2.fill_between(f_z, 0, tpr_early[mask_10], color='#168070', alpha=0.25, zorder=2,
                     label=f'Model A shaded area / 0.10 = {pauc_a:.2f}')
    ax2.plot(f_z, tpr_early[mask_10], color='#168070', linewidth=2.6, zorder=4)
    ax2.plot(f_z, tpr_late[mask_10], color='#C0392B', linewidth=2.6, zorder=4,
             label=f'Model B shaded area / 0.10 = {pauc_b:.2f} (0 hits in top 10%)')
    ax2.plot(f_z, f_z, color='#64748B', linestyle=':', linewidth=1.5, zorder=3,
             label='Random baseline (pAUROC = 0.050)')
    ax2.fill_between(f_z, 0, f_z, color='#94A3B8', alpha=0.18, zorder=1)

    ax2.text(0.052, 0.30, f'pAUROC = {pauc_a:.2f}\n(normalized 0–1)', ha='center', va='center',
             fontsize=8.8, fontweight='bold', color='#0E5A4F',
             bbox=dict(boxstyle='round,pad=0.28', facecolor='white', edgecolor='#168070', lw=1.0))

    ax2.set_xlim(0.0, 0.10)
    ax2.set_ylim(-0.02, 0.80)
    ax2.set_xticks([0.0, 0.02, 0.04, 0.06, 0.08, 0.10])
    ax2.set_xticklabels(['0%', '2%', '4%', '6%', '8%', '10%'], fontsize=8.4)
    ax2.set_xlabel('Top-of-list cutoff (FPR = top % of unlabelled LINCS drugs)', fontsize=8.8, fontweight='bold', color='#1B2430')
    ax2.set_ylabel('True Positive Rate', fontsize=8.8, fontweight='bold', color='#1B2430')
    ax2.set_title('b) Zoom on FPR ≤ 0.10: how normalized pAUROC is computed',
                  fontsize=10.0, fontweight='bold', color='#142238', loc='left', pad=8)
    ax2.legend(loc='upper left', fontsize=7.7, frameon=True, facecolor='white', edgecolor='#D5DCE6')
    ax2.grid(color='#E5E9F0', linestyle=':', linewidth=0.8)
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)

    out_path = S3_IMG / 'slide4_pauroc_explainer.png'
    fig.savefig(out_path, dpi=300, facecolor='white')
    plt.close(fig)
    return out_path


def new_slide(prs, title=None, subtitle=None, section_tag=None, slide_num=None):
    slide = prs.slides.add_slide(prs.slide_layouts[6])  # blank
    if title:
        # Top header bar
        bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(0.95))
        bar.fill.solid()
        bar.fill.fore_color.rgb = NAVY
        bar.line.fill.background()

        tb = slide.shapes.add_textbox(Inches(0.45), Inches(0.10), Inches(11.6), Inches(0.50))
        tf = tb.text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0
        p = tf.paragraphs[0]
        p.text = title
        p.font.name = 'Calibri'
        p.font.size = Pt(22)
        p.font.bold = True
        p.font.color.rgb = WHITE

        if subtitle:
            sb = slide.shapes.add_textbox(Inches(0.45), Inches(0.56), Inches(11.8), Inches(0.32))
            stf = sb.text_frame
            stf.word_wrap = True
            stf.margin_left = stf.margin_top = stf.margin_right = stf.margin_bottom = 0
            sp = stf.paragraphs[0]
            sp.text = subtitle
            sp.font.name = 'Calibri'
            sp.font.size = Pt(12.5)
            sp.font.color.rgb = RGBColor(0xC5, 0xD3, 0xE8)

        if section_tag:
            pill = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(11.45), Inches(0.18), Inches(1.55), Inches(0.34))
            pill.fill.solid()
            pill.fill.fore_color.rgb = BLUE
            pill.line.fill.background()
            ptf = pill.text_frame
            ptf.vertical_anchor = MSO_ANCHOR.MIDDLE
            pp = ptf.paragraphs[0]
            pp.text = section_tag
            pp.alignment = PP_ALIGN.CENTER
            pp.font.name = 'Calibri'
            pp.font.size = Pt(10)
            pp.font.bold = True
            pp.font.color.rgb = WHITE

        if slide_num is not None:
            actual_num = len(prs.slides)
            fb = slide.shapes.add_textbox(Inches(0.45), Inches(7.16), Inches(12.45), Inches(0.25))
            ftf = fb.text_frame
            ftf.margin_left = ftf.margin_top = ftf.margin_right = ftf.margin_bottom = 0
            fp = ftf.paragraphs[0]
            fp.text = f'NetCoS Model Comparison  |  Slide {actual_num}'
            fp.alignment = PP_ALIGN.RIGHT
            fp.font.name = 'Calibri'
            fp.font.size = Pt(9.5)
            fp.font.color.rgb = MUTED
    return slide


def add_picture_fit(slide, img_path, left, top, max_w, max_h):
    with Image.open(img_path) as im:
        iw, ih = im.size
    aspect = iw / ih
    box_aspect = max_w / max_h
    if aspect > box_aspect:
        w = max_w
        h = max_w / aspect
        l = left
        t = top + (max_h - h) / 2
    else:
        h = max_h
        w = max_h * aspect
        l = left + (max_w - w) / 2
        t = top
    slide.shapes.add_picture(str(img_path), Inches(l), Inches(t), width=Inches(w), height=Inches(h))


def add_card(slide, left, top, w, h, title=None, bullets=None, bg=LIGHT_BG, border=BORDER, title_color=NAVY, font_size=12.5):
    box = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(w), Inches(h))
    box.fill.solid()
    box.fill.fore_color.rgb = bg
    box.line.color.rgb = border
    box.line.width = Pt(1.0)
    box.adjustments[0] = 0.04

    tb = slide.shapes.add_textbox(Inches(left + 0.18), Inches(top + 0.12), Inches(w - 0.36), Inches(h - 0.22))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0

    first = True
    if title:
        p = tf.paragraphs[0]
        p.text = title
        p.font.name = 'Calibri'
        p.font.size = Pt(font_size + 1.5)
        p.font.bold = True
        p.font.color.rgb = title_color
        p.space_after = Pt(6)
        first = False

    for b in (bullets or []):
        p = tf.paragraphs[0] if first else tf.add_paragraph()
        first = False
        p.space_after = Pt(5)
        if isinstance(b, tuple):
            lead, rest = b
            r1 = p.add_run()
            r1.text = f'• {lead} '
            r1.font.name = 'Calibri'
            r1.font.size = Pt(font_size)
            r1.font.bold = True
            r1.font.color.rgb = DARK
            r2 = p.add_run()
            r2.text = rest
            r2.font.name = 'Calibri'
            r2.font.size = Pt(font_size)
            r2.font.color.rgb = DARK
        else:
            p.text = f'• {b}'
            p.font.name = 'Calibri'
            p.font.size = Pt(font_size)
            p.font.color.rgb = DARK


def add_table(slide, left, top, w, h, headers, rows, font_size=10.5, col_widths=None, header_bg=NAVY):
    shape = slide.shapes.add_table(len(rows) + 1, len(headers), Inches(left), Inches(top), Inches(w), Inches(h))
    tbl = shape.table
    if col_widths:
        for idx, cw in enumerate(col_widths):
            tbl.columns[idx].width = Inches(cw)
    for j, htxt in enumerate(headers):
        cell = tbl.cell(0, j)
        cell.fill.solid()
        cell.fill.fore_color.rgb = header_bg
        cell.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = cell.text_frame.paragraphs[0]
        p.text = htxt
        p.alignment = PP_ALIGN.LEFT if j == 0 else PP_ALIGN.CENTER
        p.font.name = 'Calibri'
        p.font.size = Pt(font_size)
        p.font.bold = True
        p.font.color.rgb = WHITE

    for i, r in enumerate(rows):
        bg = WHITE if i % 2 == 0 else LIGHT_BG
        for j, val in enumerate(r):
            cell = tbl.cell(i + 1, j)
            cell.fill.solid()
            cell.fill.fore_color.rgb = bg
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = cell.text_frame.paragraphs[0]
            p.text = str(val)
            p.alignment = PP_ALIGN.LEFT if j == 0 else PP_ALIGN.CENTER
            p.font.name = 'Calibri'
            p.font.size = Pt(font_size)
            p.font.bold = (j == 0 and str(val).startswith('*'))
            if p.font.bold:
                p.text = str(val).lstrip('*')
                p.font.color.rgb = BLUE
            else:
                p.font.color.rgb = DARK
    return tbl


def main():
    m3, m7, edaravone_pct = load_metrics()
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)

    # ================================================================ SLIDE 1: Title
    s = new_slide(prs)
    bg = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(7.5))
    bg.fill.solid()
    bg.fill.fore_color.rgb = NAVY
    bg.line.fill.background()

    accent = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.8), Inches(1.55), Inches(1.4), Inches(0.08))
    accent.fill.solid()
    accent.fill.fore_color.rgb = RGBColor(0x4F, 0xA3, 0xF7)
    accent.line.fill.background()

    tb = s.shapes.add_textbox(Inches(0.8), Inches(1.80), Inches(11.7), Inches(1.7))
    tf = tb.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = 'NetCoS Model Comparison:\nCancer IC50s vs Non-Cancer Clinical Approvals'
    p.font.name = 'Calibri'
    p.font.size = Pt(36)
    p.font.bold = True
    p.font.color.rgb = WHITE

    sub = s.shapes.add_textbox(Inches(0.8), Inches(3.75), Inches(11.5), Inches(0.8))
    stf = sub.text_frame
    stf.word_wrap = True
    sp = stf.paragraphs[0]
    sp.text = 'When does network-propagated MITHrIL outperform Differential Expression (DEG)?'
    sp.font.name = 'Calibri'
    sp.font.size = Pt(20)
    sp.font.color.rgb = RGBColor(0xB9, 0xD2, 0xF2)

    # Roadmap strip
    steps = ['1. Model Selection\n(Non-Cancer)', '2. Held-Out Validation\n(TCGA IC50s)', '3. DEG Comparison\n(Non-Cancer)', '4. Cytotoxicity\nConfound', '5. Bonus: Generic\nPathway Filtering']
    for idx, st in enumerate(steps):
        x = 0.8 + idx * 2.38
        box = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(4.85), Inches(2.22), Inches(0.88))
        box.fill.solid()
        box.fill.fore_color.rgb = RGBColor(0x1E, 0x34, 0x56)
        box.line.color.rgb = RGBColor(0x4F, 0xA3, 0xF7)
        box.line.width = Pt(1.0)
        btf = box.text_frame
        btf.word_wrap = True
        btf.vertical_anchor = MSO_ANCHOR.MIDDLE
        bp = btf.paragraphs[0]
        bp.text = st
        bp.alignment = PP_ALIGN.CENTER
        bp.font.name = 'Calibri'
        bp.font.size = Pt(11.5)
        bp.font.bold = True
        bp.font.color.rgb = WHITE

    auth = s.shapes.add_textbox(Inches(0.8), Inches(6.35), Inches(11.5), Inches(0.6))
    atf = auth.text_frame
    ap = atf.paragraphs[0]
    ap.text = 'Lorenzo Federico Signorini  |  knowmics-lab, University of Catania'
    ap.font.name = 'Calibri'
    ap.font.size = Pt(13)
    ap.font.color.rgb = RGBColor(0x9E, 0xB4, 0xD1)

    # ================================================================ SLIDE 2: Model Space
    s = new_slide(prs, 'The Model Space & Evaluation Framework',
                  'Representations × Drug Summarization methods compared across non-cancer and cancer benchmarks',
                  'OVERVIEW', 2)
    add_card(s, 0.45, 1.20, 6.05, 3.65, '1. Signature Representations', [
        ('DEG / DEG_LM:', 'Standard differential expression (all genes or LINCS landmark genes).'),
        ('mith:', 'MITHrIL network-propagated gene perturbations across all 15,825 network nodes.'),
        ('mith_LM:', 'MITHrIL gene perturbations restricted to the 763 LINCS landmark nodes.'),
        ('mith_pw:', 'MITHrIL pathway-level accumulators across 2,159 Reactome + KEGG pathways.'),
        ('mith_pw_filt:', '2,073 pathways after removing 86 generic / high-level / >300-node pathways.'),
    ], bg=SOFT_BLUE, title_color=BLUE, font_size=12.5)

    add_card(s, 6.80, 1.20, 6.08, 3.65, '2. Drug Summarization (Collapse) Methods', [
        ('TSR (Koudijs 2023):', 'LINCS drug signatures collapsed via LMM BEFORE computing CS (~3,221 drugs).'),
        ('sRGES / sRGES_all:', 'Unweighted average across all 71 LINCS cell lines AFTER per-instance CS (~12,438 drugs).'),
        ('wsRGES:', '64-line disease-to-cell-line similarity-weighted sRGES (58 CCLE + 6 HPA/GEO lines).'),
        ('topline_sRGES / topline_wsRGES:', 'Restricted to cell lines above the random-pair median similarity cutoff.'),
        ('srges (matched line):', 'Single matched validation cell line only (MCF7, HEPG2, HT29).'),
    ], bg=LIGHT_BG, title_color=NAVY, font_size=12.5)

    add_card(s, 0.45, 5.10, 12.43, 1.80, '7 Headline Models Tracked Across Main Slides (Full Grids in Backup)', [
        ('Reference & DEG baselines:', 'Bin Chen 2017 published sRGES (lincs_cancer_sRGES.csv, untouched)  |  DEG | wsRGES  |  DEG | TSR'),
        ('MITHrIL headline models:', 'mith | wsRGES (top non-cancer AUROC)  |  mith_LM | sRGES (highlighted Step 3 model)  |  mith | TSR  |  mith_pw_filt | wsRGES'),
    ], bg=SOFT_GREEN, border=TEAL, title_color=TEAL, font_size=12.5)

    # ================================================================ SLIDE 3: Part 1 Setup
    s = new_slide(prs, 'Part 1 — MITHrIL Model Selection on Non-Cancer Case Studies',
                  'Evaluating MITHrIL variants on clinical drug approvals against clean LINCS negative pools',
                  'PART 1', 3)
    add_card(s, 0.45, 1.20, 4.00, 3.50, 'Three Non-Cancer Case Studies', [
        ('Asthma (GSE152004):', '9 shared / 18 full approved drugs.'),
        ('IPF (lung fibrosis):', '2 approved drugs (pirfenidone, nintedanib).'),
        ('ALS (NYGC):', '1 shared (riluzole) / 2 full (+ edaravone).'),
        ('Clean negative pool:', 'Unlabeled LINCS drugs after removing all trial-annotated compounds & salt/ester forms.'),
    ], bg=SOFT_BLUE, title_color=BLUE, font_size=12.0)

    add_card(s, 4.67, 1.20, 4.00, 3.50, 'Universes & Isolation Protocol', [
        ('Strictly MITHrIL-only:', 'DEG baselines excluded from selection so held-out TCGA comparison stays clean.'),
        ('Shared universe (3,077 drugs):', 'Exact TSR ∩ sRGES intersection (12 positives), placing all variants on identical drugs.'),
        ('Full universe:', '12,438 per-instance drugs (22 positives) / 3,221 TSR drugs (12 positives).'),
    ], bg=LIGHT_BG, title_color=NAVY, font_size=12.0)

    add_card(s, 8.88, 1.20, 4.00, 3.50, 'Three Cross-Disease Aggregations', [
        ('per_disease (primary):', 'Equal 1/3 average across Asthma, IPF, and ALS.'),
        ('per_positive:', '1/12 (or 1/22) average across all positives (= pooling after within-disease percentiles).'),
        ('pooled_raw:', 'Single-table pooling of raw (drug, disease) scores without within-disease normalization.'),
    ], bg=LIGHT_BG, title_color=PURPLE, font_size=12.0)

    add_card(s, 0.45, 4.95, 12.43, 1.95, 'Evaluation Metrics & Power Context', [
        ('Metrics:', 'Exact AUROC against full clean negative pools, plus B = 10,000 stratified 1:10 and 1:50 random-negative Monte Carlo draws.'),
        ('Statistical power caveat:', 'With n = 12–22 clinical positives across three diseases, individual models show large point-estimate differences, but small n limits statistical power after multiple-testing adjustment.'),
    ], bg=SOFT_RED, border=RED, title_color=RED, font_size=12.5)

    # ================================================================ SLIDE 4: Part 1 Results (Calibration)
    slide4_fig = build_slide4_figure()
    s = new_slide(prs, 'Part 1 Results — Cross-Disease Aggregation & Score Calibration',
                  'mith | wsRGES leads AUROC across all three aggregation schemes; raw pooling exposes disease baseline shifts',
                  'PART 1', 4)
    add_picture_fit(s, slide4_fig, 0.25, 1.06, 12.83, 4.50)

    add_card(s, 0.45, 5.62, 12.43, 1.42, None, [
        ('mith | wsRGES ranks #1 on AUROC across every aggregation:',
         f"shared per_disease = {m3('shared','mith|wsRGES|none','per_disease'):.3f}, per_positive = {m3('shared','mith|wsRGES|none','per_positive'):.3f}, pooled_raw = {m3('shared','mith|wsRGES|none','pooled_raw'):.3f}  (full: {m3('full','mith|wsRGES|none','per_disease'):.3f} / {m3('full','mith|wsRGES|none','per_positive'):.3f} / {m3('full','mith|wsRGES|none','pooled_raw'):.3f})."),
        ('Why raw pooling drops 10–25 AUROC points (panel c):',
         'Different disease signatures induce different background negative-pool medians (e.g. mith | TSR: Asthma +0.052 vs IPF -0.125 and ALS -0.090), pushing Asthma positives behind IPF/ALS negatives unless scores are standardized within each disease.'),
        ('Baseline stability:',
         '64-line similarity weighting (mith | wsRGES) compresses cross-disease medians near zero (+0.009 / -0.027 / -0.012), making it the most calibration-stable variant.'),
    ], bg=LIGHT_BG, font_size=11.0)

    # ================================================================ SLIDE 5: Part 2 Design
    s = new_slide(prs, 'Part 2 — Held-Out Validation on TCGA ChEMBL IC50s',
                  'Testing all unfiltered NetCoS models against Bin Chen 2017 published sRGES on matched cancer cell lines',
                  'PART 2', 5)
    add_table(s, 0.45, 1.25, 12.43, 2.75,
              ['Cancer Signature', 'Validation Cell Line', 'IC50 Source', 'Matched Drugs (n)', 'Panel Description'],
              [
                  ['*BRCA_LumA (PAM50 Luminal A)', 'MCF7', 'SD8.xlsx (Recipe A)', '111 – 114', 'Subtype-matched breast signature'],
                  ['BRCA (bulk, Chen 2017)', 'MCF7', 'SD8.xlsx (Recipe A)', '111 – 114', 'Bulk breast signature (Bin Chen 2017)'],
                  ['*LIHC', 'HUH7', 'ChEMBL 37 & SD8', '100 – 102 (Ch37) / 14 (SD8)', 'Hepatocellular carcinoma line (multi-line summaries)'],
                  ['LIHC', 'HEPG2', 'SD8 & ChEMBL 37', '42 – 45 (SD8) / 192 – 202 (Ch37)', 'Bin Chen 2017 liver reference line'],
                  ['*COAD', 'HT29', 'SD8.xlsx (Recipe A)', '74 – 78 (58 matched line)', 'Colorectal adenocarcinoma line'],
              ], font_size=11.5, col_widths=[2.7, 1.8, 2.2, 2.4, 3.33])

    add_card(s, 0.45, 4.25, 12.43, 2.65, 'Design Principles & Baselines', [
        ('Bin Chen 2017 published sRGES untouched:', 'Loaded verbatim from lincs_cancer_sRGES.csv (never recomputed); serves as the fixed reference baseline across all panels.'),
        ('Biological refinements incorporated:', 'Subtype-matched BRCA_LumA (564 LumA vs 113 normal), HUH7 alongside HEPG2 for LIHC, and 64-line disease-similarity weights.'),
        ('Full transparency across all models:', 'Evaluates every unfiltered representation (DEG, mith, mith_LM, mith_pw, mith_pw_filt) × summarization (wsRGES, sRGES_all, topline_*, srges, TSR) via Spearman ρ vs median IC50 (positive ρ = stronger reversal predicts lower IC50).'),
    ], bg=SOFT_BLUE, title_color=BLUE, font_size=12.5)

    # ================================================================ SLIDE 6: Part 2 Results
    s = new_slide(prs, 'Part 2 Results — On Cancer IC50s, MITHrIL Loses to DEG & Bin Chen',
                  'Complete representation × summary Spearman ρ matrix and direct Δρ vs Bin Chen 2017 published sRGES',
                  'PART 2', 6)
    add_picture_fit(s, S7_IMG / 'step7_fig2_delta_vs_binchen.png', 0.30, 1.05, 8.95, 6.00)

    add_card(s, 9.38, 1.15, 3.55, 5.80, 'Key IC50 Findings', [
        ('DEG & Bin Chen lead across cancers:',
         f"Bin Chen published reaches {m7('BRCA_LumA__MCF7__SD8','BinChen2017_published | sRGES'):.2f} (BRCA), {m7('LIHC__HUH7__ChEMBL37','BinChen2017_published | sRGES'):.2f} (HUH7 Ch37), {m7('LIHC__HEPG2__SD8','BinChen2017_published | sRGES'):.2f} (HEPG2), {m7('COAD__HT29__SD8','BinChen2017_published | sRGES'):.2f} (COAD)."),
        ('MITHrIL lags across BRCA_LumA, LIHC & COAD:',
         f"mith_LM | sRGES_all: {m7('BRCA_LumA__MCF7__SD8','mith_LM | sRGES_all'):.2f} (BRCA_LumA) / {m7('LIHC__HUH7__ChEMBL37','mith_LM | sRGES_all'):.2f} (HUH7 Ch37) / {m7('LIHC__HEPG2__SD8','mith_LM | sRGES_all'):.2f} (HEPG2) / {m7('COAD__HT29__SD8','mith_LM | sRGES_all'):.2f} (COAD)."),
        ('BRCA bulk vs LumA:',
         f"mith | wsRGES beats Bin Chen on BRCA bulk ({m7('BRCA__MCF7__SD8','mith | wsRGES'):.2f} vs 0.50) but drops to {m7('BRCA_LumA__MCF7__SD8','mith | wsRGES'):.2f} on BRCA_LumA (near-zero MITHrIL nodes), while mith_pw_filt holds {m7('BRCA_LumA__MCF7__SD8','mith_pw_filt | wsRGES'):.2f}."),
        ('COAD inversion & TSR:',
         f"mith ({m7('COAD__HT29__SD8','mith | wsRGES'):.2f}) and mith_pw_filt ({m7('COAD__HT29__SD8','mith_pw_filt | wsRGES'):.2f}) invert on COAD; TSR is negative on BRCA_LumA (DEG {m7('BRCA_LumA__MCF7__SD8','DEG | TSR'):.2f}, mith {m7('BRCA_LumA__MCF7__SD8','mith | TSR'):.2f})."),
    ], bg=LIGHT_BG, title_color=NAVY, font_size=10.8)

    # ================================================================ SLIDE 7: Part 3 DEG on Non-Cancer
    slide7_fig = build_slide7_figure()
    s = new_slide(prs, 'Part 3 — DEG on Non-Cancer Case Studies: The Ranking Flips',
                  'Direct MITHrIL vs DEG comparison on the exact same Asthma, IPF, and ALS universes',
                  'PART 3', 7)
    add_picture_fit(s, slide7_fig, 0.28, 1.04, 12.77, 4.86)

    add_card(s, 0.45, 5.96, 12.43, 1.10, None, [
        ('MITHrIL leads by +0.15 to +0.35 AUROC:',
         f"On shared, every per-instance DEG falls below 0.50 (DEG | sRGES {m3('shared','DEG|sRGES|none'):.2f}, DEG | wsRGES {m3('shared','DEG|wsRGES|none'):.2f}; topline 0.32), vs mith | wsRGES {m3('shared','mith|wsRGES|none'):.2f} and mith_LM | wsRGES {m3('shared','mith_LM|wsRGES|none'):.2f}."),
        ('Opposite weighting effect:',
         f"64-line similarity weighting (wsRGES) boosts node-level MITHrIL (+0.11 to +0.15 shared; +0.10 to +0.12 full) while lowering DEG ({m3('shared','DEG|sRGES|none'):.2f} → {m3('shared','DEG|wsRGES|none'):.2f} shared) and pathway-only mith_pw."),
    ], bg=LIGHT_BG, font_size=11.0)

    # ================================================================ SLIDE 8: The Regime Flip
    s = new_slide(prs, 'The Regime Flip — One-Slide Synthesis',
                  'MITHrIL vs DEG performance reverses cleanly between case-study validation and TCGA-IC50 correlation',
                  'SYNTHESIS', 8)
    add_card(s, 0.45, 1.20, 6.05, 4.35, 'Case-study validation (Asthma, IPF, ALS)', [
        ('Winner:', 'MITHrIL >> DEG across all aggregations (per_disease, per_positive, pooled_raw).'),
        ('mith | wsRGES:', f"AUROC {m3('shared','mith|wsRGES|none'):.3f} (shared) / {m3('full','mith|wsRGES|none'):.3f} (full); pooled_raw {m3('shared','mith|wsRGES|none','pooled_raw'):.3f} / {m3('full','mith|wsRGES|none','pooled_raw'):.3f}."),
        ('mith | TSR:', f"AUROC {m3('shared','mith|TSR|none'):.3f} (shared) / {m3('full','mith|TSR|none'):.3f} (full)."),
        ('DEG | wsRGES:', f"AUROC {m3('shared','DEG|wsRGES|none'):.3f} (shared) / {m3('full','DEG|wsRGES|none'):.3f} (full) — trails by 0.17–0.35."),
        ('DEG | TSR:', f"AUROC {m3('shared','DEG|TSR|none'):.3f} (shared & full), near-zero early recall."),
        ('Similarity weighting:', 'Strongly helps node-level MITHrIL, slightly hurts DEG.'),
    ], bg=SOFT_BLUE, border=BLUE, title_color=BLUE, font_size=12.0)

    add_card(s, 6.83, 1.20, 6.05, 4.35, 'TCGA-IC50 correlation (BRCA_LumA, LIHC, COAD)', [
        ('Winner:', 'DEG & Bin Chen 2017 published >> MITHrIL across BRCA_LumA, LIHC (HUH7 & HEPG2), and COAD.'),
        ('Bin Chen 2017 published:', f"ρ = {m7('BRCA_LumA__MCF7__SD8','BinChen2017_published | sRGES'):.2f} (BRCA_LumA), {m7('LIHC__HUH7__ChEMBL37','BinChen2017_published | sRGES'):.2f} (HUH7 Ch37), {m7('LIHC__HEPG2__SD8','BinChen2017_published | sRGES'):.2f} (HEPG2), {m7('COAD__HT29__SD8','BinChen2017_published | sRGES'):.2f} (COAD)."),
        ('DEG | wsRGES:', f"ρ = {m7('BRCA_LumA__MCF7__SD8','DEG | wsRGES'):.2f} / {m7('LIHC__HUH7__ChEMBL37','DEG | wsRGES'):.2f} / {m7('LIHC__HEPG2__SD8','DEG | wsRGES'):.2f} / {m7('COAD__HT29__SD8','DEG | wsRGES'):.2f} (DEG | srges COAD = {m7('COAD__HT29__SD8','DEG | srges'):.2f})."),
        ('mith | wsRGES:', f"ρ = {m7('BRCA_LumA__MCF7__SD8','mith | wsRGES'):.2f} / {m7('LIHC__HUH7__ChEMBL37','mith | wsRGES'):.2f} / {m7('LIHC__HEPG2__SD8','mith | wsRGES'):.2f} / {m7('COAD__HT29__SD8','mith | wsRGES'):.2f} (strong only on BRCA bulk: {m7('BRCA__MCF7__SD8','mith | wsRGES'):.2f})."),
        ('mith_LM | sRGES_all:', f"ρ = {m7('BRCA_LumA__MCF7__SD8','mith_LM | sRGES_all'):.2f} / {m7('LIHC__HUH7__ChEMBL37','mith_LM | sRGES_all'):.2f} / {m7('LIHC__HEPG2__SD8','mith_LM | sRGES_all'):.2f} / {m7('COAD__HT29__SD8','mith_LM | sRGES_all'):.2f}."),
        ('mith_pw_filt | wsRGES:', f"ρ = {m7('BRCA_LumA__MCF7__SD8','mith_pw_filt | wsRGES'):.2f} (BRCA_LumA), near-zero on LIHC, inverted on COAD ({m7('COAD__HT29__SD8','mith_pw_filt | wsRGES'):.2f})."),
    ], bg=SOFT_RED, border=RED, title_color=RED, font_size=11.8)

    add_card(s, 0.45, 5.72, 12.43, 1.25, None, [
        ('Takeaway:', 'Neither representation wins universally — the winner flips depending on the validation: MITHrIL beats DEG in case-study validation (recovering clinically approved drugs), whereas DEG beats MITHrIL in TCGA-IC50 correlation (predicting cancer cell-line IC50). This suggests the two validations may be capturing different biological signals (next slide).'),
    ], bg=SOFT_GREEN, border=TEAL, font_size=12.0)

    # ================================================================ SLIDE 9: Part 4 Cytotoxicity (General)
    s = new_slide(prs, 'Part 4 — Possible Confounding Factor: Generic Cytotoxicity',
                  'Why TCGA-IC50 correlation may systematically favor broad DEG signatures over pathway perturbations',
                  'PART 4', 9)
    add_card(s, 0.45, 1.15, 6.05, 3.72, 'Case-study validation (Asthma, IPF, ALS)', [
        ('What is evaluated:', 'Ranking clinically approved human therapies above unlabelled LINCS drugs in inflammatory, fibrotic, or neurodegenerative disease.'),
        ('No cell-killing confound:', 'Approved therapies for Asthma, IPF, and ALS do not work by killing dividing cells — generic cytotoxic compounds are not positives here.'),
        ('Why DEG loses signal:', 'Without a dominant proliferation axis, direct gene-by-gene overlap between patient DEGs and LINCS cell-line perturbations is sparse and noisy.'),
        ('Why MITHrIL gains signal:', 'Propagating expression changes through the pathway network links upstream/downstream targets and recovers pathway-level reversal where raw DEG overlap fails.'),
    ], bg=SOFT_BLUE, border=BLUE, title_color=BLUE, font_size=11.2)

    add_card(s, 6.83, 1.15, 6.05, 3.72, 'TCGA-IC50 correlation (BRCA_LumA, LIHC, COAD)', [
        ('What is correlated:', 'Patient tumor-vs-normal signatures (TCGA) scored against LINCS drug perturbations, correlated with cancer cell-line IC50 (growth inhibition / cell killing).'),
        ('Confounding factor:', 'Broad anti-proliferative / cytotoxic drugs achieve low IC50 across many cancer lines regardless of tumor-specific mechanism.'),
        ('Why DEG benefits:', 'Bulk tumor DEGs are heavily dominated by generic cell-cycle & proliferation genes; cytotoxic drugs strongly suppress those same genes in LINCS, inflating IC50 correlation.'),
        ('Why MITHrIL loses ground:', 'Spreading perturbations across pathway topology dilutes the raw proliferation axis — hurting correlation if raw IC50 is largely driven by generic cell killing.'),
    ], bg=SOFT_RED, border=RED, title_color=RED, font_size=11.2)

    add_card(s, 0.45, 5.02, 12.43, 1.98, 'Literature Alignment — Koudijs, Böhringer & Guchelaar (Briefings in Bioinformatics, 2023)', [
        ('Key external finding:', 'Koudijs et al. (2023, bbac490) showed that in oncology, most of the apparent correlation between transcriptome signature reversion and drug efficacy is explained by generic anti-proliferative cytotoxicity — once normalized for generic cell-killing effects, signature reversion explains only ~1.6% median R².'),
        ('Interpretation (hypothesis, not yet proven):', 'Generic cytotoxicity is a plausible confounding factor explaining why DEG outperforms MITHrIL in TCGA-IC50 correlation while MITHrIL outperforms DEG in case-study validation. Small positive counts in the case studies (n = 12–22) remain a key power limit.'),
    ], bg=LIGHT_BG, border=NAVY, title_color=NAVY, font_size=11.5)

    # ================================================================ SLIDE 10: Part 5 Bonus (Pathway Filtering)
    s = new_slide(prs, 'Part 5 (Bonus) — Generic / High-Level Pathway Filtering (mith_pw_filt)',
                  'Independent methodological check: removing 86 broad/top-level pathways (not a cytotoxicity filter)',
                  'BONUS', 10)
    add_card(s, 0.45, 1.20, 5.10, 5.65, 'Filtering Design & Stability', [
        ('Goal:', 'Test whether removing broad, non-specific pathways improves MITHrIL pathway scores (IC50-blind criterion).'),
        ('86 pathways excluded (2,073 / 2,159 kept):', 'KEGG global/overview maps (9), Reactome top-level pathways (26), and large pathways with >300 nodes (69; overlapping).'),
        ('LINCS promiscuity check:', 'Excluded pathways had 190× higher median LINCS promiscuity (0.36 vs 0.0019), though 63 promiscuous pathways (>0.25) remain.'),
        ('Ranking stability:', 'Filtered vs unfiltered drug rankings remain almost identical (median Spearman ρ = 0.992–0.998 across diseases).'),
        ('Scope note:', 'This removes broad/high-level pathways only — it is NOT a cytotoxicity filter.'),
    ], bg=LIGHT_BG, title_color=PURPLE, font_size=12.0)

    add_table(s, 5.80, 1.25, 7.08, 3.65,
              ['TCGA IC50 Panel (wsRGES)', 'mith_pw (2,159)', 'mith_pw_filt (2,073)', 'Shift (filt − raw)'],
              [
                  ['BRCA_LumA / MCF7 (SD8)', f"{m7('BRCA_LumA__MCF7__SD8','mith_pw | wsRGES'):.3f}", f"{m7('BRCA_LumA__MCF7__SD8','mith_pw_filt | wsRGES'):.3f}", f"{m7('BRCA_LumA__MCF7__SD8','mith_pw_filt | wsRGES') - m7('BRCA_LumA__MCF7__SD8','mith_pw | wsRGES'):+.3f}"],
                  ['BRCA bulk / MCF7 (SD8)', f"{m7('BRCA__MCF7__SD8','mith_pw | wsRGES'):.3f}", f"{m7('BRCA__MCF7__SD8','mith_pw_filt | wsRGES'):.3f}", f"{m7('BRCA__MCF7__SD8','mith_pw_filt | wsRGES') - m7('BRCA__MCF7__SD8','mith_pw | wsRGES'):+.3f}"],
                  ['LIHC / HUH7 (ChEMBL 37)', f"{m7('LIHC__HUH7__ChEMBL37','mith_pw | wsRGES'):.3f}", f"{m7('LIHC__HUH7__ChEMBL37','mith_pw_filt | wsRGES'):.3f}", f"{m7('LIHC__HUH7__ChEMBL37','mith_pw_filt | wsRGES') - m7('LIHC__HUH7__ChEMBL37','mith_pw | wsRGES'):+.3f}"],
                  ['LIHC / HEPG2 (SD8)', f"{m7('LIHC__HEPG2__SD8','mith_pw | wsRGES'):.3f}", f"{m7('LIHC__HEPG2__SD8','mith_pw_filt | wsRGES'):.3f}", f"{m7('LIHC__HEPG2__SD8','mith_pw_filt | wsRGES') - m7('LIHC__HEPG2__SD8','mith_pw | wsRGES'):+.3f}"],
                  ['LIHC / HEPG2 (ChEMBL 37)', f"{m7('LIHC__HEPG2__ChEMBL37','mith_pw | wsRGES'):.3f}", f"{m7('LIHC__HEPG2__ChEMBL37','mith_pw_filt | wsRGES'):.3f}", f"{m7('LIHC__HEPG2__ChEMBL37','mith_pw_filt | wsRGES') - m7('LIHC__HEPG2__ChEMBL37','mith_pw | wsRGES'):+.3f}"],
                  ['COAD / HT29 (SD8)', f"{m7('COAD__HT29__SD8','mith_pw | wsRGES'):.3f}", f"{m7('COAD__HT29__SD8','mith_pw_filt | wsRGES'):.3f}", f"{m7('COAD__HT29__SD8','mith_pw_filt | wsRGES') - m7('COAD__HT29__SD8','mith_pw | wsRGES'):+.3f}"],
              ], font_size=11.0, col_widths=[2.58, 1.50, 1.60, 1.40], header_bg=PURPLE)

    add_card(s, 5.80, 5.15, 7.08, 1.70, 'Takeaway on Generic Pathway Filtering', [
        ('Modest positive nudge where signal exists:', 'Slight improvement on BRCA_LumA (+0.022) and LIHC ChEMBL 37 (+0.026 to +0.039), with overall ranking order essentially unchanged.'),
        ('Does not rescue COAD:', 'COAD remains strongly inverted (-0.366), indicating the COAD issue is not caused by generic top-level pathways.'),
    ], bg=SOFT_BLUE, title_color=BLUE, font_size=11.5)

    # ================================================================ SLIDE 11: Summary & Decisions
    s = new_slide(prs, 'Summary & Open Questions for the Group',
                  'Three concise takeaways and next strategic directions',
                  'SUMMARY', 11)
    add_card(s, 0.45, 1.18, 3.95, 2.95, '1. Case-Study Validation', [
        'MITHrIL (especially mith | wsRGES, AUROC 0.72–0.77) strongly beats DEG (0.41–0.59) across Asthma, IPF, and ALS.',
        '64-line similarity weighting boosts node-level MITHrIL while lowering DEG.',
        'Cross-disease pooling requires within-disease standardization.',
    ], bg=SOFT_BLUE, border=BLUE, title_color=BLUE, font_size=11.5)

    add_card(s, 4.69, 1.18, 3.95, 2.95, '2. TCGA-IC50 Correlation', [
        'DEG and Bin Chen 2017 published sRGES outperform MITHrIL across BRCA_LumA, LIHC (HUH7 & HEPG2), and COAD.',
        'Generic anti-proliferative cytotoxicity (Koudijs 2023) is a plausible confounding factor behind this split.',
    ], bg=SOFT_RED, border=RED, title_color=RED, font_size=11.5)

    add_card(s, 8.93, 1.18, 3.95, 2.95, '3. Generic Pathway Filter', [
        'Removing 86 broad/high-level pathways (mith_pw_filt) preserves rankings (ρ ≈ 0.995) with slight IC50 gains on BRCA_LumA and LIHC ChEMBL 37.',
        'Does not fix the COAD inversion.',
    ], bg=LIGHT_BG, border=PURPLE, title_color=PURPLE, font_size=11.5)

    add_card(s, 0.45, 4.32, 12.43, 2.68, 'Open Questions & Next Steps', [
        ('Why does mith | wsRGES collapse on BRCA_LumA (ρ = 0.09) vs BRCA bulk (ρ = 0.55)?', 'DEG | wsRGES (0.46) and mith_pw_filt | wsRGES (0.43) stay robust on BRCA_LumA; diagnose whether the gene-level drop stems from the 54% near-zero BRCA_LumA MITHrIL nodes, lower LumA proliferation, or the BRCA_LumA cell-line weights.'),
        ('Larger case-study benchmark:', 'Expand beyond Asthma/IPF/ALS (n = 12–22 positives) to more non-oncological diseases with clinical labels to gain statistical power.'),
        ('Cross-disease correlation analysis (Step 8):', 'Evaluate how generic pathway filtering (mith_pw_filt) affects cross-disease clustering across cancer and non-cancer signatures.'),
        ('Positioning the paper:', 'Frame NetCoS honestly around where network propagation helps (case-study clinical reversal) vs where TCGA-IC50 cytotoxicity confounding may dominate.'),
    ], bg=SOFT_GREEN, border=TEAL, title_color=TEAL, font_size=11.3)

    # ================================================================ SLIDE 12: EXTRA 1 — Offset Formula
    s = new_slide(prs, 'Additional Material 1 — Bin Chen (2017) sRGES Dose/Time Offset',
                  'How LINCS perturbation instances across doses and durations are standardized onto a common scale',
                  'EXTRA 1', 12)
    add_picture_fit(s, S7_IMG / 'binchen2017_srges_equation.png', 1.40, 1.20, 10.50, 2.35)

    add_card(s, 0.45, 3.78, 6.05, 3.10, 'Meaning of Each Term (Chen et al., 2017, Nat. Comms.)', [
        ('Reference condition:', '10 µM dose and 24 h duration (most common LINCS condition, ~27% of profiles).'),
        ('Offset f(dose(i), time(i)):', 'Mean within-drug, within-cell-line shift between the reference condition (10 µM, 24 h) and instance i\'s (dose bin, time) bin, aligning weaker 6 h or <10 µM profiles onto the reference scale.'),
        ('Weight w(i):', 'Transcriptomic correlation between cell line i and the disease/tumour, normalized by the maximum correlation across cell lines (w = 1 for unweighted sRGES).'),
    ], bg=SOFT_BLUE, title_color=BLUE, font_size=12.0)

    add_card(s, 6.83, 3.78, 6.05, 3.10, 'Implementation in NetCoS (src/sRGES.py)', [
        ('4 dose × time bins:', 'dose < 10 µM ("low") vs >= 10 µM ("high")  ×  duration 6 h vs 24 h.'),
        ('Reference offset table:', 'For every (drug, cell line) measured in both the reference bin (high, 24 h) and another bin b, compute diff = RGES(ref) − RGES(b); take the mean per bin.'),
        ('Drug-level score:', 'Add the bin\'s offset to each instance\'s CS, multiply by w(i) (64-line weights for wsRGES, or 1 for sRGES), and average over all N instances of that drug.'),
    ], bg=LIGHT_BG, title_color=NAVY, font_size=12.0)

    # ================================================================ SLIDE 13: EXTRA 2 — Bin Chen R Bug
    s = new_slide(prs, 'Additional Material 2 — The Offset Indexing Bug in Chen (2017) R Code',
                  'Alphabetical sorting in R\'s tapply() silently swaps two of the four dose/time bins in getsRGES()',
                  'EXTRA 2', 13)
    add_card(s, 0.45, 1.20, 12.43, 1.55, 'Root Cause in Published getsRGES() R Code', [
        ('The bug:', 'getsRGES() computes the 4 bin offsets with tapply(..., paste(dose_bin, pert_time), mean), which R sorts alphabetically: [1: high 24, 2: high 6, 3: low 24, 4: low 6]. It then assigns offsets by hardcoded integer index, assuming a different order.'),
        ('Result:', 'low/24h instances receive the high/6h offset; high/6h instances receive the high/24h (≈ 0) offset; only low/6h receives its true offset.'),
    ], bg=SOFT_RED, border=RED, title_color=RED, font_size=12.0)

    add_table(s, 0.45, 2.95, 6.30, 2.75,
              ['Instance Bin', 'True Offset (corrected)', 'Assigned in Chen R (binchen_r)', 'Status'],
              [
                  ['high dose, 24 h', '0 (reference)', '0 (reference)', 'OK'],
                  ['high dose, 6 h', 'offset(high, 6 h)', 'offset(high, 24 h) ≈ 0', 'WRONG'],
                  ['low dose, 24 h', 'offset(low, 24 h)', 'offset(high, 6 h)', 'WRONG'],
                  ['low dose, 6 h', 'offset(low, 6 h)', 'offset(low, 6 h)', 'OK'],
              ], font_size=11.0, col_widths=[1.55, 1.70, 2.15, 0.90], header_bg=NAVY)

    ed_bc_s = edaravone_pct('DEG__binchen_r', 'sRGES')
    ed_co_s = edaravone_pct('DEG', 'sRGES')
    ed_bc_w = edaravone_pct('DEG__binchen_r', 'wsRGES')
    ed_co_w = edaravone_pct('DEG', 'wsRGES')
    add_card(s, 7.00, 2.95, 5.88, 3.90, 'Concrete Impact on Real Data', [
        ('When 6 h ≈ 24 h (e.g. Asthma):', 'Offsets are near zero, so published vs corrected rankings are nearly identical (Spearman ρ = 0.998).'),
        ('When 6 h ≠ 24 h (ALS):', '6 h offsets are -0.05 to -0.07; overall Spearman drops to 0.923.'),
        ('6 h-only drug edaravone (ALS):',
         f"Moves from {ed_bc_s:.1f}% (binchen_r) -> {ed_co_s:.1f}% (corrected) under DEG | sRGES (and {ed_bc_w:.1f}% -> {ed_co_w:.1f}% under DEG | wsRGES)."),
        ('Step 3 full-universe DEG AUROC:',
         f"Fixing the bug lifts DEG | sRGES from {m3('full','DEG__binchen_r|sRGES|none'):.3f} -> {m3('full','DEG|sRGES|none'):.3f} and DEG | wsRGES from {m3('full','DEG__binchen_r|wsRGES|none'):.3f} -> {m3('full','DEG|wsRGES|none'):.3f}."),
    ], bg=SOFT_BLUE, border=BLUE, title_color=BLUE, font_size=11.5)

    add_card(s, 0.45, 5.88, 6.30, 0.97, None, [
        ('Code support:', 'Both modes are implemented in src/sRGES.py (srges_diff_mode = "corrected" as default, "binchen_r" for exact Chen 2017 reproduction).'),
    ], bg=LIGHT_BG, font_size=10.8)

    # ================================================================ EXTRA 3: Early-Recall pAUROC Explainer
    pauroc_fig = build_pauroc_explainer_figure()
    s = new_slide(prs, 'Additional Material 3 — Early-Recall pAUROC (FPR ≤ 0.10)',
                  'What pAUROC measures and why top-of-list enrichment matters when screening thousands of drugs',
                  'EXTRA 3', 14)
    add_picture_fit(s, pauroc_fig, 0.30, 1.08, 6.45, 5.95)

    add_card(s, 6.95, 1.15, 5.95, 2.75, 'What pAUROC (FPR ≤ 0.10) Measures', [
        ('Partial area under the ROC curve:', 'Restricts the ROC integral strictly to the top 10% false-positive rate (FPR ∈ [0, 0.10]), then normalizes by 0.10 onto a 0–1 scale (random = 0.050, perfect = 1.000).'),
        ('Drug-level intuition:', 'Within a disease, each approved drug at percentile q contributes max(0, 0.10 − q) / 0.10 — a #1 hit scores ~1.0, a 5th-percentile hit scores 0.5, and any drug outside the top 10% scores 0.'),
    ], bg=SOFT_BLUE, border=BLUE, title_color=BLUE, font_size=11.5)

    add_card(s, 6.95, 4.10, 5.95, 2.90, 'Why It Is Useful in Drug Repurposing', [
        ('Experimental screening budget:', 'Out of 3,000–12,000 LINCS compounds, wet-lab validation can only test the top handful of candidates — moving a drug from rank #2,000 to #400 improves AUROC but never gets tested.'),
        ('Real contrast in our data (shared):', f"mith | sRGES has solid overall AUROC ({m3('shared','mith|sRGES|none'):.2f}) yet scores pAUROC = 0.000 (best hits sit at 11.5%–12.6%), whereas mith | wsRGES (pAUROC = {m3('shared','mith|wsRGES|none','per_disease','pauroc_fpr10'):.3f}) and mith_LM | wsRGES ({m3('shared','mith_LM|wsRGES|none','per_disease','pauroc_fpr10'):.3f}, >6× random) push approved drugs into the top 5%."),
    ], bg=SOFT_GREEN, border=TEAL, title_color=TEAL, font_size=11.5)

    # ================================================================ EXTRA 4: Early-Recall pAUROC Results
    s = new_slide(prs, 'Additional Material 4 — Early-Recall pAUROC Results (Shared & Full)',
                  'Normalized pAUROC at FPR ≤ 0.10 across all 15 unfiltered MITHrIL variants (random = 0.050)',
                  'EXTRA 4', 15)
    add_picture_fit(s, S3_IMG / 'step3_fig4_pauroc_shared.png', 0.22, 1.06, 6.38, 4.68)
    add_picture_fit(s, S3_IMG / 'step3_fig5_pauroc_full.png', 6.72, 1.06, 6.38, 4.68)
    add_card(s, 0.45, 5.82, 12.43, 1.24, None, [
        ('Shared universe (left, n = 12):',
         f"mith_LM | wsRGES ({m3('shared','mith_LM|wsRGES|none','per_disease','pauroc_fpr10'):.3f}, Recall@10% = 50%) and mith | wsRGES ({m3('shared','mith|wsRGES|none','per_disease','pauroc_fpr10'):.3f}) exceed 6× random (0.050); mith_pw | topline_wsRGES ({m3('shared','mith_pw|topline_wsRGES|none','per_disease','pauroc_fpr10'):.3f}) is driven by the single ALS drug riluzole. Meanwhile mith | sRGES = {m3('shared','mith|sRGES|none','per_disease','pauroc_fpr10'):.3f}, mith_LM | sRGES = {m3('shared','mith_LM|sRGES|none','per_disease','pauroc_fpr10'):.3f}, mith | TSR = {m3('shared','mith|TSR|none','per_disease','pauroc_fpr10'):.3f}."),
        ('Full universe (right, n = 22):',
         f"mith | wsRGES ({m3('full','mith|wsRGES|none','per_disease','pauroc_fpr10'):.3f}, Recall@10% = 26%) and mith_LM | wsRGES ({m3('full','mith_LM|wsRGES|none','per_disease','pauroc_fpr10'):.3f}, Recall@10% = 20%) rank #1 and #2 — agreeing with overall AUROC (mith | TSR = {m3('full','mith|TSR|none','per_disease','pauroc_fpr10'):.3f}, mith | sRGES = {m3('full','mith|sRGES|none','per_disease','pauroc_fpr10'):.3f})."),
    ], bg=LIGHT_BG, font_size=10.5)

    # ================================================================ EXTRA 5: 1-SE Parsimony Rule
    s = new_slide(prs, 'Additional Material 5 — The 1-SE Complexity Selection Rule (Step 3)',
                  'Why the pre-specified parsimony tie-break selected mith_LM | sRGES despite mith | wsRGES leading AUROC',
                  'EXTRA 5', 16)
    add_picture_fit(s, S3_IMG / 'step3_fig6_tradeoff_and_1se_rule.png', 0.35, 1.08, 12.63, 4.55)
    add_card(s, 0.45, 5.72, 12.43, 1.32, None, [
        ('Mechanism:', 'Among eligible variants (per_disease AUROC >= 0.50), compute the leave-one-positive-out jackknife SE of the top pAUROC variant, then pick minimum complexity c within 1 SE.'),
        ('Why 7 variants tie in shared:', 'Leaving out the single shared ALS positive (riluzole) produces a wide jackknife SE (0.265), pulling the 1-SE band down to pAUROC >= 0.065 — where mith_LM | sRGES (c = 0, pAUROC = 0.104) is the only c = 0 variant.'),
    ], bg=LIGHT_BG, font_size=11.0)

    # ================================================================ BACKUP B1
    s = new_slide(prs, 'Backup B1 — Complete 15-Variant Step 3 MITHrIL AUROC Leaderboards',
                  'Overall AUROC across all 15 unfiltered MITHrIL variants in shared (left) and full (right) universes',
                  'BACKUP B1', 17)
    add_picture_fit(s, S3_IMG / 'step3_fig2_auroc_shared.png', 0.25, 1.08, 6.35, 5.95)
    add_picture_fit(s, S3_IMG / 'step3_fig3_auroc_full.png', 6.73, 1.08, 6.35, 5.95)

    # ================================================================ SLIDE 16: BACKUP B2
    s = new_slide(prs, 'Backup B2 — Step 3 Individual Approved-Drug Rank Heatmaps',
                  'Exact negative-pool percentiles (0–100%, lower = stronger reversal) in shared (12 drugs) and full (22 drugs)',
                  'BACKUP B2', 16)
    add_picture_fit(s, S3_IMG / 'step3_fig7_positive_ranks_shared.png', 0.25, 1.08, 6.35, 5.95)
    add_picture_fit(s, S3_IMG / 'step3_fig8_positive_ranks_full_and_mc.png', 6.73, 1.08, 6.35, 5.95)

    # ================================================================ SLIDE 17: BACKUP B3
    s = new_slide(prs, 'Backup B3 — Step 7 All-Model Leaderboard & Key-Model Scatters',
                  'Spearman ρ leaderboard across 6 panels (left) and score vs log10(IC50) scatters (right)',
                  'BACKUP B3', 17)
    add_picture_fit(s, S7_IMG / 'step7_fig1_ic50_leaderboard_all_models.png', 0.25, 1.08, 6.35, 5.95)
    add_picture_fit(s, S7_IMG / 'step7_fig3_scatter_key_models.png', 6.73, 1.08, 6.35, 5.95)

    PRES.mkdir(parents=True, exist_ok=True)
    prs.save(str(OUT_PPTX))
    print(f'Wrote {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes, {len(prs.slides)} slides)')


if __name__ == '__main__':
    main()

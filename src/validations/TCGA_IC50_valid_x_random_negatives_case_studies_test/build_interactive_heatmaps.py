"""
Build a single self-contained interactive HTML heatmap explorer for:
  - Step 7: Held-out TCGA ChEMBL IC50 Spearman rho and direct delta-rho vs Bin Chen 2017
  - Step 3: MITHrIL (42 variants) + DEG (28 variants) AUROC, pAUROC, and positive-drug
            negative-pool percentiles across both shared and full universes.

Click any column header to sort best-on-top (toggles direction on repeat click).
Zero external dependencies; double-click the output HTML to open in any browser.

Usage:
    python src/validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/build_interactive_heatmaps.py
"""

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
OOUT = REPO_ROOT / 'other_outputs'
LOGS_DIR = REPO_ROOT / 'logs'
S7_DIR = OOUT / 'validations' / 'binchen2017'
S3_DIR = OOUT / 'validations' / 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
OUT_HTML = OOUT / 'TCGA_IC50_valid_x_random_negatives_case_studies_test' / 'interactive_heatmaps_step3_and_step7.html'


def clean(v):
    if v is None:
        return None
    if isinstance(v, (float, np.floating)):
        if math.isnan(v) or math.isinf(v):
            return None
        return round(float(v), 6)
    if isinstance(v, (int, np.integer)):
        return int(v)
    return v


def build_step7_data():
    df = pd.read_csv(S7_DIR / 'step7_tcga_ic50_all_models.tsv', sep='\t')
    panels = [
        ('BRCA_LumA__MCF7__SD8', 'BRCA_LumA / MCF7 (SD8)'),
        ('BRCA__MCF7__SD8', 'BRCA bulk / MCF7 (SD8)'),
        ('LIHC__HUH7__ChEMBL37', 'LIHC / HUH7 (Ch37)'),
        ('LIHC__HUH7__SD8', 'LIHC / HUH7 (SD8)'),
        ('LIHC__HEPG2__SD8', 'LIHC / HEPG2 (SD8)'),
        ('LIHC__HEPG2__ChEMBL37', 'LIHC / HEPG2 (Ch37)'),
        ('COAD__HT29__SD8', 'COAD / HT29 (SD8)'),
    ]
    reps_order = ['BinChen2017_published', 'DEG__binchen_r', 'DEG', 'mith', 'mith_LM', 'mith_pw', 'mith_pw_filt']
    coll_order = ['sRGES_published', 'wsRGES', 'sRGES_all', 'topline_wsRGES', 'topline_sRGES', 'srges', 'TSR', 'best', 'best_all', 'wsRGES_chen2017w']
    core_colls = {'sRGES_published', 'wsRGES', 'sRGES_all', 'topline_wsRGES', 'topline_sRGES', 'srges', 'TSR'}

    # Bin Chen published reference per panel
    bc_ref = {}
    for pid, _ in panels:
        hit = df[(df['panel'] == pid) & (df['config'] == 'BinChen2017_published')]
        if len(hit):
            bc_ref[pid] = (clean(hit.iloc[0]['spearman_r']), clean(hit.iloc[0]['spearman_pval']), clean(hit.iloc[0]['n_drugs']))

    rows = []
    seen = set()
    for cfg in reps_order:
        for coll in coll_order:
            sub = df[(df['config'] == cfg) & (df['collapse'] == coll) & (df['n_drugs'] >= 10)]
            if sub.empty:
                continue
            key = (cfg, coll)
            if key in seen:
                continue
            seen.add(key)
            tag = ''
            if cfg == 'BinChen2017_published':
                label = 'BinChen2017 published | sRGES'
                tag = 'REF'
            elif cfg == 'mith_LM' and coll == 'sRGES_all':
                label = 'mith_LM | sRGES_all'
                tag = 'STEP3 PICK'
            elif cfg == 'mith' and coll == 'wsRGES':
                label = 'mith | wsRGES'
                tag = 'STEP3 TOP AU'
            else:
                label = f'{cfg} | {coll}'
            family = 'REF' if cfg == 'BinChen2017_published' else ('DEG' if cfg.startswith('DEG') else 'MITHrIL')
            cells = {}
            for pid, _ in panels:
                hit = sub[sub['panel'] == pid]
                if len(hit):
                    r_val = clean(hit.iloc[0]['spearman_r'])
                    p_val = clean(hit.iloc[0]['spearman_pval'])
                    n_val = clean(hit.iloc[0]['n_drugs'])
                    ref_r, ref_p, ref_n = bc_ref.get(pid, (None, None, None))
                    d_val = None if (r_val is None or ref_r is None) else round(r_val - ref_r, 6)
                    cells[pid] = {'r': r_val, 'p': p_val, 'n': n_val, 'd': d_val, 'ref_r': ref_r, 'ref_n': ref_n}
                else:
                    cells[pid] = None
            rows.append({
                'label': label, 'config': cfg, 'collapse': coll, 'family': family,
                'tag': tag, 'is_core': coll in core_colls and cfg != 'DEG__binchen_r',
                'is_ref': cfg == 'BinChen2017_published', 'cells': cells,
            })
    return {'panels': [{'id': p[0], 'label': p[1]} for p in panels], 'rows': rows}


def build_step3_summary_data():
    m_ms = pd.read_csv(S3_DIR / 'step3_mithril_model_selection.tsv', sep='\t')
    d_ms = pd.read_csv(S3_DIR / 'step3_deg_model_selection.tsv', sep='\t')
    ms = pd.concat([m_ms, d_ms], ignore_index=True)

    m_pd = pd.read_csv(S3_DIR / 'step3_per_disease_metrics.tsv', sep='\t')
    d_pd = pd.read_csv(S3_DIR / 'step3_deg_per_disease_metrics.tsv', sep='\t')
    pdm = pd.concat([m_pd, d_pd], ignore_index=True)
    pdm['variant'] = pdm['representation'] + '|' + pdm['summary'] + '|' + pdm['pfilter']

    out = {}
    for u in ('shared', 'full'):
        ex_pd = ms[(ms['universe'] == u) & (ms['scheme'] == 'exact') & (ms['aggregation'] == 'per_disease')].set_index('variant')
        ex_pp = ms[(ms['universe'] == u) & (ms['scheme'] == 'exact') & (ms['aggregation'] == 'per_positive')].set_index('variant')
        ex_pr = ms[(ms['universe'] == u) & (ms['scheme'] == 'exact') & (ms['aggregation'] == 'pooled_raw')].set_index('variant')
        dis_u = pdm[(pdm['universe'] == u) & (pdm['scheme'] == 'exact')]

        rows = []
        for v, r_pd in ex_pd.iterrows():
            rep, summ, pf = r_pd['representation'], r_pd['summary'], r_pd['pfilter']
            family = 'DEG' if rep.startswith('DEG') else 'MITHrIL'
            tag = ''
            if u == 'shared' and v == 'mith_LM|sRGES|none':
                tag = 'SELECTED'
            elif u == 'full' and v == 'mith|TSR|none':
                tag = 'SELECTED'
            elif v == 'mith|wsRGES|none':
                tag = 'TOP AU'
            r_pp = ex_pp.loc[v]
            r_pr = ex_pr.loc[v] if v in ex_pr.index else None
            dv = dis_u[dis_u['variant'] == v].set_index('disease')

            def dget(dis, col):
                return clean(dv.loc[dis, col]) if dis in dv.index else None

            rows.append({
                'variant': v,
                'label': f'{rep} | {summ} | {pf}',
                'rep': rep, 'summ': summ, 'pfilter': pf, 'family': family, 'tag': tag,
                'au_pd': clean(r_pd['auroc']),
                'au_pd_p': clean(r_pd['auroc_p_vs_random_positives']),
                'au_pp': clean(r_pp['auroc']),
                'au_pr': clean(r_pr['auroc']) if r_pr is not None else None,
                'au_asthma': dget('asthma_GSE152004', 'auroc'),
                'au_ipf': dget('ipf', 'auroc'),
                'au_als': dget('als_NYGC', 'auroc'),
                'rec5_pd': clean(r_pd['recall_top5pct']),
                'rec10_pd': clean(r_pd['recall_top10pct']),
                'rec10_pp': clean(r_pp['recall_top10pct']),
                'pau_pd': clean(r_pd['pauroc_fpr10']),
                'pau_pd_p': clean(r_pd['pauroc_fpr10_p_vs_random_positives']),
                'pau_pp': clean(r_pp['pauroc_fpr10']),
                'pau_pr': clean(r_pr['pauroc_fpr10']) if r_pr is not None else None,
                'pau_asthma': dget('asthma_GSE152004', 'pauroc_fpr10'),
                'pau_ipf': dget('ipf', 'pauroc_fpr10'),
                'pau_als': dget('als_NYGC', 'pauroc_fpr10'),
                'med_pd': clean(r_pd['median_pos_percentile']),
                'med_asthma': dget('asthma_GSE152004', 'median_pos_percentile'),
                'med_ipf': dget('ipf', 'median_pos_percentile'),
                'med_als': dget('als_NYGC', 'median_pos_percentile'),
            })
        out[u] = rows
    return out


def build_step3_drug_percentiles():
    m_pos = pd.read_csv(S3_DIR / 'step3_positive_percentiles.tsv', sep='\t')
    d_pos = pd.read_csv(S3_DIR / 'step3_deg_positive_percentiles.tsv', sep='\t')
    pos = pd.concat([m_pos, d_pos], ignore_index=True)
    pos['variant'] = pos['representation'] + '|' + pos['summary'] + '|' + pos['pfilter']
    pos['pct'] = pos['q_negative_pool'] * 100.0

    out = {}
    dis_order = {'als_NYGC': 0, 'ipf': 1, 'asthma_GSE152004': 2}
    dis_short = {'als_NYGC': 'ALS', 'ipf': 'IPF', 'asthma_GSE152004': 'Asthma'}
    for u in ('shared', 'full'):
        sub = pos[pos['universe'] == u]
        drugs_df = sub[['disease', 'positive']].drop_duplicates().copy()
        drugs_df['ord'] = drugs_df['disease'].map(dis_order)
        drugs_df = drugs_df.sort_values(['ord', 'positive'])
        drugs = [{'id': f"{r['disease']}::{r['positive']}", 'drug': r['positive'], 'disease': dis_short[r['disease']]}
                 for _, r in drugs_df.iterrows()]

        rows = []
        for v, g in sub.groupby('variant', sort=False):
            rep, summ, pf = g.iloc[0]['representation'], g.iloc[0]['summary'], g.iloc[0]['pfilter']
            family = 'DEG' if rep.startswith('DEG') else 'MITHrIL'
            cells = {}
            hits10, hits25, vals = 0, 0, []
            for _, r in g.iterrows():
                did = f"{r['disease']}::{r['positive']}"
                pct = clean(r['pct'])
                miss = bool(r['missing_from_variant'])
                cells[did] = {'pct': pct, 'miss': miss}
                if pct is not None:
                    vals.append(pct)
                    if not miss and pct <= 10.0:
                        hits10 += 1
                    if not miss and pct <= 25.0:
                        hits25 += 1
            rows.append({
                'variant': v, 'label': f'{rep} | {summ} | {pf}',
                'rep': rep, 'summ': summ, 'pfilter': pf, 'family': family,
                'hits10': hits10, 'hits25': hits25,
                'med_all': clean(float(np.median(vals))) if vals else None,
                'cells': cells,
            })
        out[u] = {'drugs': drugs, 'rows': rows}
    return out


def build_grid_search_data():
    """All post-11/05/2026 bin_chen runs from logs/BinChen2017_chembl_validation_IC50_correlation_runs.tsv."""
    df = pd.read_csv(LOGS_DIR / 'BinChen2017_chembl_validation_IC50_correlation_runs.tsv', sep='\t', dtype=str)
    sub = df[(df['CS_METHOD'] == 'bin_chen') & (df['datetime'] >= '2026-05-11')].copy()

    def post_cutoff(rid):
        parts = str(rid).split('_')
        if len(parts) >= 3 and parts[2].isdigit() and len(parts[2]) == 4:
            return (int(parts[2]), int(parts[1]), int(parts[0])) >= (2026, 5, 11)
        return True

    sub = sub[sub['cs_run_id'].map(post_cutoff)].copy()
    sub['cancer'] = sub['disease_run_id'].str.replace('_LM$', '', regex=True)

    def rep_name(r):
        m = str(r['cs_mith']) in ('1', '1.0', 'True')
        lm = str(r['cs_on_LM']) in ('1', '1.0', 'True')
        pw = str(r['CS_ON_PATHWAYS']) in ('1', '1.0', 'True')
        if m and pw:
            return 'mith_pw'
        if m and lm:
            return 'mith_LM'
        if m:
            return 'mith'
        return 'DEG_LM' if lm else 'DEG'

    sub['rep'] = sub.apply(rep_name, axis=1)
    sub['lm_dis'] = sub['landmark_disease'].astype(str).str.lower() == 'true'
    sub['ic50_scope'] = sub['cell_line_IC50'].apply(lambda x: 'matched' if pd.notna(x) and str(x).strip() != '' else 'all_lines')
    sub['spearman_r_f'] = pd.to_numeric(sub['spearman_r'], errors='coerce')
    sub['spearman_p_f'] = pd.to_numeric(sub['spearman_pval'], errors='coerce')
    sub['n_f'] = pd.to_numeric(sub['n_unique_drugs'], errors='coerce')

    # Keep latest run per unique config x cancer
    key_cols = ['rep', 'lm_dis', 'LINCS_drug_collapse_method', 'IC50_drug_collapse_method', 'ic50_scope']
    sub = sub.sort_values('datetime').drop_duplicates(subset=key_cols + ['cancer'], keep='last')

    fig3_ref = {'BRCA': 0.33, 'LIHC': 0.58, 'COAD': 0.41}
    rows = [
        {
            'label': 'BinChen2017 Fig. 3 (paper, matched line srges)',
            'rep': 'BinChen2017_published', 'lm_dis': False, 'coll': 'srges',
            'ic50_coll': 'median', 'ic50_scope': 'matched', 'family': 'REF', 'is_ref': True, 'tag': 'FIG 3 REF',
            'cells': {
                'BRCA': {'r': 0.33, 'p': None, 'n': 100, 'd3': 0.0, 'rid': 'Chen 2017 Fig. 3'},
                'LIHC': {'r': 0.58, 'p': None, 'n': 24, 'd3': 0.0, 'rid': 'Chen 2017 Fig. 3'},
                'COAD': {'r': 0.41, 'p': None, 'n': 58, 'd3': 0.0, 'rid': 'Chen 2017 Fig. 3'},
            },
        },
        {
            'label': 'BinChen2017 Fig. 4 (SD5 all-line sRGES, line drugs)',
            'rep': 'BinChen2017_published', 'lm_dis': False, 'coll': 'sRGES_published',
            'ic50_coll': 'median', 'ic50_scope': 'matched', 'family': 'REF', 'is_ref': True, 'tag': 'FIG 4 REF',
            'cells': {
                'BRCA': {'r': 0.49, 'p': None, 'n': 100, 'd3': 0.16, 'rid': 'Chen 2017 Fig. 4 / SD5'},
                'LIHC': {'r': 0.61, 'p': None, 'n': 24, 'd3': 0.03, 'rid': 'Chen 2017 Fig. 4 / SD5'},
                'COAD': {'r': 0.30, 'p': None, 'n': 58, 'd3': -0.11, 'rid': 'Chen 2017 Fig. 4 / SD5'},
            },
        },
    ]

    for keys, g in sub.groupby(key_cols, sort=True):
        rep, lm_dis, coll, ic_coll, ic_scope = keys
        dis_tag = 'LMdis' if lm_dis else 'FullDis'
        ic_tag = f'IC50:{ic_coll}/{ic_scope}'
        label = f'{rep} ({dis_tag}) | {coll} [{ic_tag}]'
        family = 'DEG' if rep.startswith('DEG') else 'MITHrIL'
        cells = {}
        for c in ('BRCA', 'LIHC', 'COAD'):
            hit = g[g['cancer'] == c]
            if len(hit):
                r_v = clean(hit.iloc[0]['spearman_r_f'])
                p_v = clean(hit.iloc[0]['spearman_p_f'])
                n_v = clean(hit.iloc[0]['n_f'])
                d3 = None if r_v is None else round(r_v - fig3_ref[c], 6)
                cells[c] = {'r': r_v, 'p': p_v, 'n': n_v, 'd3': d3, 'rid': str(hit.iloc[0]['cs_run_id'])}
            else:
                cells[c] = None
        rows.append({
            'label': label, 'rep': rep, 'lm_dis': bool(lm_dis), 'coll': coll,
            'ic50_coll': ic_coll, 'ic50_scope': ic_scope, 'family': family, 'is_ref': False, 'tag': '',
            'cells': cells,
        })
    return {
        'panels': [
            {'id': 'BRCA', 'label': 'BRCA / MCF7'},
            {'id': 'LIHC', 'label': 'LIHC / HEPG2'},
            {'id': 'COAD', 'label': 'COAD / HT29'},
        ],
        'rows': rows,
    }


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>NetCoS Interactive Heatmaps — Step 3 &amp; Step 7</title>
<style>
  :root {
    --bg: #f7f9fc; --card: #ffffff; --border: #dce2ec; --text: #1b2430; --muted: #5a677a;
    --accent: #1f4e9c; --accent-soft: #e8f0fe; --ref: #b03a2e;
  }
  * { box-sizing: border-box; }
  body { margin: 0; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; background: var(--bg); color: var(--text); font-size: 13px; }
  header { background: #142238; color: #fff; padding: 14px 20px; display: flex; flex-wrap: wrap; align-items: baseline; justify-content: space-between; gap: 8px; }
  header h1 { margin: 0; font-size: 17px; font-weight: 600; }
  header p { margin: 0; font-size: 12px; color: #b9c8e0; }
  .tabs { display: flex; flex-wrap: wrap; gap: 6px; padding: 10px 20px 0; background: #fff; border-bottom: 1px solid var(--border); }
  .tab { padding: 8px 14px; border: 1px solid transparent; border-bottom: none; border-radius: 6px 6px 0 0; cursor: pointer; background: transparent; color: var(--muted); font-weight: 600; font-size: 12.5px; }
  .tab:hover { color: var(--accent); background: #f3f6fb; }
  .tab.active { background: var(--bg); color: var(--accent); border-color: var(--border); position: relative; top: 1px; }
  .controls { display: flex; flex-wrap: wrap; align-items: center; gap: 10px; padding: 10px 20px; background: var(--bg); border-bottom: 1px solid var(--border); }
  .ctrl-group { display: inline-flex; align-items: center; gap: 5px; background: #fff; border: 1px solid var(--border); border-radius: 6px; padding: 3px 8px; }
  .ctrl-group label { font-size: 12px; color: var(--muted); cursor: pointer; display: inline-flex; align-items: center; gap: 4px; }
  .btn { padding: 4px 10px; border: 1px solid var(--border); background: #fff; border-radius: 5px; cursor: pointer; font-size: 12px; color: var(--text); font-weight: 500; }
  .btn:hover { background: #eef3fb; border-color: var(--accent); }
  .btn.active { background: var(--accent); color: #fff; border-color: var(--accent); }
  input[type="text"] { padding: 5px 9px; border: 1px solid var(--border); border-radius: 5px; font-size: 12px; width: 210px; }
  .hint { font-size: 11.5px; color: var(--muted); margin-left: auto; }
  .wrap { padding: 12px 20px 28px; overflow-x: auto; }
  table { border-collapse: separate; border-spacing: 0; background: #fff; border: 1px solid var(--border); border-radius: 6px; }
  th, td { border-right: 1px solid #e6ebf2; border-bottom: 1px solid #e6ebf2; padding: 5px 8px; text-align: center; white-space: nowrap; }
  thead th { position: sticky; top: 0; background: #f1f4f9; color: #1b2430; font-weight: 600; font-size: 11.5px; cursor: pointer; user-select: none; z-index: 3; }
  thead th:hover { background: #e2eaf6; color: var(--accent); }
  thead th.sorted { background: #dce8fb; color: var(--accent); }
  thead th .arrow { margin-left: 4px; font-size: 10px; }
  thead th:first-child, tbody td:first-child { position: sticky; left: 0; text-align: left; z-index: 2; background: #fff; border-right: 2px solid #cbd5e1; min-width: 235px; font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 11.5px; }
  tbody td:first-child { cursor: help; }
  thead th:first-child { z-index: 4; background: #f1f4f9; }
  tbody tr:hover td:first-child { background: #f5f8ff; text-decoration: underline dotted #64748b; }
  tr.ref-row td { border-bottom: 2px solid #334155; }
  tr.ref-row td:first-child { font-weight: 700; color: var(--ref); background: #fdf2f2; }
  .badge { display: inline-block; font-family: system-ui, sans-serif; font-size: 9.5px; font-weight: 700; padding: 1px 5px; border-radius: 3px; margin-left: 6px; vertical-align: middle; }
  .badge-ref { background: #fde2e1; color: #922b21; }
  .badge-pick { background: #dbeafe; color: #1e40af; }
  .badge-top { background: #dcfce7; color: #166534; }
  .badge-deg { background: #f1f5f9; color: #475569; }
  .badge-mith { background: #ede9fe; color: #5b21b6; }
  td.cell-hit10 { outline: 2px solid #dc2626; outline-offset: -2px; font-weight: 700; }
  td.cell-na { background: #f1f5f9 !important; color: #94a3b8 !important; }
  td.cell-refband { background: #eceff1 !important; color: #922b21 !important; font-weight: 700; }
  #tooltip { position: fixed; pointer-events: none; display: none; background: rgba(20, 34, 56, 0.97); color: #fff; padding: 9px 12px; border-radius: 6px; font-size: 11.5px; line-height: 1.5; z-index: 99; box-shadow: 0 4px 18px rgba(0,0,0,0.28); max-width: 380px; }
  .subhdr { font-size: 10px; font-weight: 500; color: var(--muted); display: block; }
</style>
</head>
<body>
<header>
  <h1>NetCoS Interactive Sortable Heatmaps — Step 3 &amp; Step 7</h1>
  <p>Click any column header to sort best-on-top (click again to reverse) &bull; Hover cells for exact stats</p>
</header>

<div class="tabs" id="tabs">
  <button class="tab active" data-tab="s7">Step 7: TCGA IC50 (&rho; &amp; &Delta;&rho;)</button>
  <button class="tab" data-tab="grid">Fig. 3 / Grid Search (All Post-11/05 Runs)</button>
  <button class="tab" data-tab="s3_au">Step 3: AUROC &amp; Recall (MITHrIL + DEG)</button>
  <button class="tab" data-tab="s3_pau">Step 3: Early-Recall pAUROC (MITHrIL + DEG)</button>
  <button class="tab" data-tab="s3_pos_sh">Step 3: Positive Drugs — Shared (12)</button>
  <button class="tab" data-tab="s3_pos_fu">Step 3: Positive Drugs — Full (22)</button>
</div>

<div class="controls" id="controls"></div>
<div class="wrap" id="table-wrap"></div>
<div id="tooltip"></div>

<script>
const DATA = __DATA_JSON__;

const state = {
  tab: 's7',
  search: '',
  s7_mode: 'r',        // 'r' or 'd'
  s7_core: true,
  s7_pin_ref: true,
  s7_fam: 'ALL',       // ALL, MITHrIL, DEG
  g_lmdis: 'ALL',      // ALL, TRUE, FALSE
  g_iccoll: 'ALL',     // ALL, median, best
  g_icscope: 'ALL',    // ALL, matched, all_lines
  g_fam: 'ALL',
  g_pin_ref: true,
  s3_univ: 'shared',   // shared, full
  s3_unfilt: true,
  s3_fam: 'ALL',
  sortCol: null,
  sortDir: 'desc',
};

// Color helpers
function lerp(a, b, t) { return Math.round(a + (b - a) * Math.max(0, Math.min(1, t))); }
function rgb(c) { return `rgb(${c[0]},${c[1]},${c[2]})`; }
function interpStops(t, stops) {
  t = Math.max(0, Math.min(1, t));
  const n = stops.length - 1;
  const idx = Math.min(n - 1, Math.floor(t * n));
  const f = t * n - idx;
  const a = stops[idx], b = stops[idx + 1];
  return [lerp(a[0], b[0], f), lerp(a[1], b[1], f), lerp(a[2], b[2], f)];
}
const RDBU_R = [[33,102,172],[103,169,207],[247,247,247],[239,138,98],[178,24,43]];
const BRBG   = [[140,81,10],[216,179,101],[245,245,245],[90,180,172],[1,102,94]];
const VIRIDIS = [[68,1,84],[59,82,139],[33,145,140],[94,201,98],[253,231,37]];
const YLGNBU = [[255,255,217],[199,233,180],[65,182,196],[34,94,168],[8,29,88]];

function textCol(c) {
  const lum = (0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]) / 255;
  return lum < 0.54 ? '#ffffff' : '#111827';
}
function colorScale(val, minV, maxV, stops, invert=false) {
  let t = (val - minV) / (maxV - minV);
  if (invert) t = 1 - t;
  const c = interpStops(t, stops);
  return { bg: rgb(c), fg: textCol(c) };
}

function fmtP(p) {
  if (p == null) return '—';
  return p < 0.001 ? p.toExponential(1) : p.toFixed(3);
}
function sigStars(p) {
  if (p == null) return '';
  return p < 0.01 ? '**' : (p < 0.05 ? '*' : '');
}

const REP_DESC = {
  BinChen2017_published: 'Original published SD5 sRGES scores from Chen et al. (2017, Nature Comms) — loaded verbatim, not recomputed.',
  DEG__binchen_r: 'Differential expression (DEG) per-instance CS using Chen 2017\'s original R alphabetical-indexing offset assignment (binchen_r) and 58 CCLE cell lines.',
  DEG: 'Differential expression (DEG) connectivity score (bin_chen, post-11/05/2026 sign convention).',
  DEG_LM: 'Differential expression (DEG) restricted to the 978 LINCS landmark genes (TSR route only).',
  mith: 'MITHrIL network-propagated gene perturbations across all 15,825 pathway network nodes.',
  mith_LM: 'MITHrIL network-propagated gene perturbations restricted to the 763 LINCS landmark nodes.',
  mith_pw: 'MITHrIL pathway-level accumulator scores across all 2,159 Reactome + KEGG pathways.',
  mith_pw_filt: 'MITHrIL pathway-level accumulator scores across 2,073 filtered pathways (86 generic / high-level / >300-node pathways removed in Step 4).',
};
const COLL_DESC = {
  sRGES_published: 'Published Chen 2017 cell-line-weighted sRGES (lincs_cancer_sRGES.csv).',
  wsRGES: '64-line disease-similarity-weighted sRGES across LINCS cell lines (58 CCLE + 6 HPA/GEO) with corrected dose/time offsets.',
  sRGES: 'Unweighted sRGES across all 71 LINCS cell lines (equal weight = 1) with corrected dose/time offsets.',
  sRGES_all: 'Unweighted sRGES across all 71 LINCS cell lines (equal weight = 1) with corrected dose/time offsets.',
  topline_wsRGES: 'Similarity-weighted sRGES restricted to top-correlated cell lines above the random-pair median similarity cutoff.',
  topline_sRGES: 'Unweighted sRGES restricted to top-correlated cell lines above the random-pair median similarity cutoff.',
  srges: 'Matched validation-cell-line sRGES only (MCF7 for BRCA, HEPG2 for LIHC, HT29 for COAD).',
  best: 'Most negative (strongest reversal) single-instance CS on the matched validation cell line.',
  best_all: 'Most negative (strongest reversal) single-instance CS across all 71 LINCS cell lines.',
  wsRGES_chen2017w: 'Weighted sRGES using Chen 2017\'s original CCLE cell-line correlation weights with corrected offsets.',
  TSR: 'Transcriptome Signature Reversion (Koudijs 2023): drug signatures collapsed across LINCS instances via LMM BEFORE computing CS (pooled 6h/24h, ~3,221 drugs; no dose/time offsets).',
};
const PF_DESC = {
  none: 'Unfiltered — keeps all LINCS instances / drugs regardless of CS permutation p-value.',
  bh05f: 'BH-adjusted CS p <= 0.05 (from stored N=1,000 permutations), keeping dose/time offsets frozen from unfiltered instances.',
  bh05: 'BH-adjusted CS p <= 0.05 (from stored N=1,000 permutations), rebuilding dose/time offsets on surviving instances.',
};

function escAttr(s) {
  return String(s).replace(/\\/g, '\\\\').replace(/'/g, "\\'").replace(/"/g, '&quot;');
}
function modelTip(label, rep, coll, pfilter, extra) {
  let parts = [`<b>${label}</b>`];
  if (REP_DESC[rep]) parts.push(`<b>Representation:</b> ${REP_DESC[rep]}`);
  if (COLL_DESC[coll]) parts.push(`<b>Summarization:</b> ${COLL_DESC[coll]}`);
  if (pfilter && PF_DESC[pfilter]) parts.push(`<b>CS p-filter:</b> ${PF_DESC[pfilter]}`);
  if (extra) parts.push(`<b>Note:</b> ${extra}`);
  return parts.join('<br>');
}

const tt = document.getElementById('tooltip');
function showTip(e, html) {
  tt.innerHTML = html;
  tt.style.display = 'block';
  moveTip(e);
}
function moveTip(e) {
  const pad = 14;
  let x = e.clientX + pad, y = e.clientY + pad;
  if (x + 310 > window.innerWidth) x = e.clientX - 310;
  if (y + 140 > window.innerHeight) y = e.clientY - 120;
  tt.style.left = x + 'px';
  tt.style.top = y + 'px';
}
function hideTip() { tt.style.display = 'none'; }

function setSort(col, defaultDir) {
  if (state.sortCol === col) {
    state.sortDir = state.sortDir === 'desc' ? 'asc' : 'desc';
  } else {
    state.sortCol = col;
    state.sortDir = defaultDir;
  }
  renderTable();
}

function renderControls() {
  const c = document.getElementById('controls');
  let html = '';
  if (state.tab === 's7') {
    html += `<div class="ctrl-group">
      <button class="btn ${state.s7_mode==='r'?'active':''}" onclick="state.s7_mode='r';render()">Absolute &rho;</button>
      <button class="btn ${state.s7_mode==='d'?'active':''}" onclick="state.s7_mode='d';render()">&Delta;&rho; vs Bin Chen</button>
    </div>`;
    html += `<div class="ctrl-group">
      <button class="btn ${state.s7_fam==='ALL'?'active':''}" onclick="state.s7_fam='ALL';render()">All</button>
      <button class="btn ${state.s7_fam==='MITHrIL'?'active':''}" onclick="state.s7_fam='MITHrIL';render()">MITHrIL</button>
      <button class="btn ${state.s7_fam==='DEG'?'active':''}" onclick="state.s7_fam='DEG';render()">DEG</button>
    </div>`;
    html += `<div class="ctrl-group">
      <label><input type="checkbox" ${state.s7_core?'checked':''} onchange="state.s7_core=this.checked;render()"> Core summaries only</label>
    </div>`;
    html += `<div class="ctrl-group">
      <label><input type="checkbox" ${state.s7_pin_ref?'checked':''} onchange="state.s7_pin_ref=this.checked;render()"> Pin Bin Chen ref at top</label>
    </div>`;
  } else if (state.tab === 'grid') {
    html += `<div class="ctrl-group">
      <button class="btn ${state.g_lmdis==='ALL'?'active':''}" onclick="state.g_lmdis='ALL';render()">All Dis</button>
      <button class="btn ${state.g_lmdis==='TRUE'?'active':''}" onclick="state.g_lmdis='TRUE';render()">LM disease (*_LM)</button>
      <button class="btn ${state.g_lmdis==='FALSE'?'active':''}" onclick="state.g_lmdis='FALSE';render()">Full disease</button>
    </div>`;
    html += `<div class="ctrl-group">
      <button class="btn ${state.g_iccoll==='ALL'?'active':''}" onclick="state.g_iccoll='ALL';render()">IC50: All</button>
      <button class="btn ${state.g_iccoll==='median'?'active':''}" onclick="state.g_iccoll='median';render()">IC50: median</button>
      <button class="btn ${state.g_iccoll==='best'?'active':''}" onclick="state.g_iccoll='best';render()">IC50: best (min)</button>
    </div>`;
    html += `<div class="ctrl-group">
      <button class="btn ${state.g_icscope==='ALL'?'active':''}" onclick="state.g_icscope='ALL';render()">Lines: All</button>
      <button class="btn ${state.g_icscope==='matched'?'active':''}" onclick="state.g_icscope='matched';render()">Matched line</button>
      <button class="btn ${state.g_icscope==='all_lines'?'active':''}" onclick="state.g_icscope='all_lines';render()">All SD8 lines</button>
    </div>`;
    html += `<div class="ctrl-group">
      <button class="btn ${state.g_fam==='ALL'?'active':''}" onclick="state.g_fam='ALL';render()">All</button>
      <button class="btn ${state.g_fam==='MITHrIL'?'active':''}" onclick="state.g_fam='MITHrIL';render()">MITHrIL</button>
      <button class="btn ${state.g_fam==='DEG'?'active':''}" onclick="state.g_fam='DEG';render()">DEG</button>
    </div>`;
    html += `<div class="ctrl-group">
      <label><input type="checkbox" ${state.g_pin_ref?'checked':''} onchange="state.g_pin_ref=this.checked;render()"> Pin Fig. 3/4 refs</label>
    </div>`;
  } else {
    if (state.tab === 's3_au' || state.tab === 's3_pau') {
      html += `<div class="ctrl-group">
        <button class="btn ${state.s3_univ==='shared'?'active':''}" onclick="state.s3_univ='shared';render()">Shared (3,077 drugs, 12 pos)</button>
        <button class="btn ${state.s3_univ==='full'?'active':''}" onclick="state.s3_univ='full';render()">Full (12,438 / 3,221 drugs)</button>
      </div>`;
    }
    html += `<div class="ctrl-group">
      <button class="btn ${state.s3_fam==='ALL'?'active':''}" onclick="state.s3_fam='ALL';render()">All (MITHrIL + DEG)</button>
      <button class="btn ${state.s3_fam==='MITHrIL'?'active':''}" onclick="state.s3_fam='MITHrIL';render()">MITHrIL only</button>
      <button class="btn ${state.s3_fam==='DEG'?'active':''}" onclick="state.s3_fam='DEG';render()">DEG only</button>
    </div>`;
    html += `<div class="ctrl-group">
      <label><input type="checkbox" ${state.s3_unfilt?'checked':''} onchange="state.s3_unfilt=this.checked;render()"> Unfiltered (none) only</label>
    </div>`;
  }
  html += `<input type="text" id="searchBox" placeholder="Filter models (e.g. wsRGES, TSR, pw_filt)..." value="${state.search.replace(/"/g,'&quot;')}" oninput="state.search=this.value;renderTable()" />`;
  html += `<button class="btn" onclick="state.sortCol=null;state.search='';render()">Reset</button>`;
  html += `<span class="hint">Click any column header to sort</span>`;
  c.innerHTML = html;
}

function cmpVals(a, b, dir) {
  const an = (a === null || a === undefined || Number.isNaN(a));
  const bn = (b === null || b === undefined || Number.isNaN(b));
  if (an && bn) return 0;
  if (an) return 1;  // always push missing to bottom
  if (bn) return -1;
  return dir === 'desc' ? (b - a) : (a - b);
}

function renderStep7() {
  const { panels, rows } = DATA.step7;
  const q = state.search.trim().toLowerCase();
  let filtered = rows.filter(r => {
    if (r.is_ref) return true;
    if (state.s7_core && !r.is_core) return false;
    if (state.s7_fam !== 'ALL' && r.family !== state.s7_fam) return false;
    if (q && !r.label.toLowerCase().includes(q)) return false;
    return true;
  });

  const refRows = state.s7_pin_ref ? filtered.filter(r => r.is_ref) : [];
  let bodyRows = state.s7_pin_ref ? filtered.filter(r => !r.is_ref) : filtered.slice();

  if (state.sortCol) {
    if (state.sortCol === '__label') {
      bodyRows.sort((a, b) => state.sortDir === 'asc' ? a.label.localeCompare(b.label) : b.label.localeCompare(a.label));
    } else {
      const col = state.sortCol;
      const key = state.s7_mode;
      bodyRows.sort((a, b) => {
        const av = a.cells[col] ? a.cells[col][key] : null;
        const bv = b.cells[col] ? b.cells[col][key] : null;
        return cmpVals(av, bv, state.sortDir);
      });
    }
  }
  const allRows = [...refRows, ...bodyRows];

  let html = `<table><thead><tr>`;
  html += `<th class="${state.sortCol==='__label'?'sorted':''}" onclick="setSort('__label','asc')">Model (${allRows.length})${state.sortCol==='__label'?`<span class="arrow">${state.sortDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  for (const p of panels) {
    const isS = state.sortCol === p.id;
    const parts = p.label.split(' / ');
    html += `<th class="${isS?'sorted':''}" onclick="setSort('${p.id}','desc')">${parts[0]}<span class="subhdr">${parts[1]||''}</span>${isS?`<span class="arrow">${state.sortDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  }
  html += `</tr></thead><tbody>`;

  for (const r of allRows) {
    const badge = r.tag ? `<span class="badge ${r.is_ref?'badge-ref':(r.tag==='STEP3 PICK'?'badge-pick':'badge-top')}">${r.tag}</span>` : '';
    const extra = r.tag === 'STEP3 PICK' ? 'Pre-specified Step 3 MITHrIL selection highlight.' : (r.tag === 'STEP3 TOP AU' ? 'Highest AUROC across all 3 aggregations in Step 3.' : '');
    const mtip = escAttr(modelTip(r.label, r.config, r.collapse, null, extra));
    html += `<tr class="${r.is_ref?'ref-row':''}"><td onmouseenter="showTip(event, '${mtip}')" onmousemove="moveTip(event)" onmouseleave="hideTip()">${r.label}${badge}</td>`;
    for (const p of panels) {
      const cell = r.cells[p.id];
      if (!cell || cell.r === null) {
        html += `<td class="cell-na">—</td>`;
        continue;
      }
      const refLine = (!r.is_ref && cell.ref_r != null)
        ? `<br>&Delta;&rho; vs Bin Chen: <b>${cell.d>=0?'+':''}${cell.d.toFixed(3)}</b> (Bin Chen &rho; = ${cell.ref_r.toFixed(3)}, n = ${cell.ref_n})`
        : '';
      const tip = escAttr(`<b>${r.label}</b><br>${p.label}<br><b>Spearman &rho;:</b> ${cell.r.toFixed(3)} (p = ${fmtP(cell.p)})<br><b>Number of drugs:</b> n = ${cell.n}${refLine}`);
      if (state.s7_mode === 'd' && r.is_ref) {
        html += `<td class="cell-refband" onmouseenter="showTip(event, '${tip}')" onmousemove="moveTip(event)" onmouseleave="hideTip()">${cell.r.toFixed(2)}${sigStars(cell.p)}</td>`;
      } else if (state.s7_mode === 'r') {
        const st = colorScale(cell.r, -0.5, 0.7, RDBU_R);
        html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTip(event, '${tip}')" onmousemove="moveTip(event)" onmouseleave="hideTip()">${cell.r.toFixed(2)}${sigStars(cell.p)}</td>`;
      } else {
        const st = colorScale(cell.d, -0.45, 0.45, BRBG);
        html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTip(event, '${tip}')" onmousemove="moveTip(event)" onmouseleave="hideTip()">${cell.d>=0?'+':''}${cell.d.toFixed(2)}</td>`;
      }
    }
    html += `</tr>`;
  }
  html += `</tbody></table>`;
  document.getElementById('table-wrap').innerHTML = html;
}

function renderStep3Summary(mode) {
  const rows0 = DATA.step3_summary[state.s3_univ];
  const q = state.search.trim().toLowerCase();
  let rows = rows0.filter(r => {
    if (state.s3_unfilt && r.pfilter !== 'none') return false;
    if (state.s3_fam !== 'ALL' && r.family !== state.s3_fam) return false;
    if (q && !r.label.toLowerCase().includes(q)) return false;
    return true;
  });

  const cols = mode === 'au' ? [
    { id: 'au_pd', label: 'per_disease', sub: 'AUROC', dir: 'desc', min: 0, max: 1, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'au_pp', label: 'per_positive', sub: 'AUROC', dir: 'desc', min: 0, max: 1, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'au_pr', label: 'pooled_raw', sub: 'AUROC', dir: 'desc', min: 0, max: 1, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'au_asthma', label: 'Asthma', sub: 'AUROC', dir: 'desc', min: 0, max: 1, stops: VIRIDIS, fmt: v=>v.toFixed(2) },
    { id: 'au_ipf', label: 'IPF', sub: 'AUROC', dir: 'desc', min: 0, max: 1, stops: VIRIDIS, fmt: v=>v.toFixed(2) },
    { id: 'au_als', label: 'ALS', sub: 'AUROC', dir: 'desc', min: 0, max: 1, stops: VIRIDIS, fmt: v=>v.toFixed(2) },
    { id: 'rec5_pd', label: 'Rec@5%', sub: 'per_dis', dir: 'desc', min: 0, max: 0.5, stops: YLGNBU, fmt: v=>v.toFixed(2) },
    { id: 'rec10_pd', label: 'Rec@10%', sub: 'per_dis', dir: 'desc', min: 0, max: 0.5, stops: YLGNBU, fmt: v=>v.toFixed(2) },
    { id: 'rec10_pp', label: 'Rec@10%', sub: 'per_pos', dir: 'desc', min: 0, max: 0.5, stops: YLGNBU, fmt: v=>v.toFixed(2) },
    { id: 'med_pd', label: 'Med. pct.', sub: 'low=best', dir: 'asc', min: 0, max: 100, stops: VIRIDIS, inv: true, fmt: v=>v.toFixed(1) },
  ] : [
    { id: 'pau_pd', label: 'per_disease', sub: 'pAUROC', dir: 'desc', min: 0, max: 0.35, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'pau_pp', label: 'per_positive', sub: 'pAUROC', dir: 'desc', min: 0, max: 0.35, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'pau_pr', label: 'pooled_raw', sub: 'pAUROC', dir: 'desc', min: 0, max: 0.20, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'pau_asthma', label: 'Asthma', sub: 'pAUROC', dir: 'desc', min: 0, max: 0.5, stops: VIRIDIS, fmt: v=>v.toFixed(2) },
    { id: 'pau_ipf', label: 'IPF', sub: 'pAUROC', dir: 'desc', min: 0, max: 0.5, stops: VIRIDIS, fmt: v=>v.toFixed(2) },
    { id: 'pau_als', label: 'ALS', sub: 'pAUROC', dir: 'desc', min: 0, max: 1.0, stops: VIRIDIS, fmt: v=>v.toFixed(2) },
    { id: 'med_asthma', label: 'Asthma', sub: 'med pct', dir: 'asc', min: 0, max: 100, stops: VIRIDIS, inv: true, fmt: v=>v.toFixed(1) },
    { id: 'med_ipf', label: 'IPF', sub: 'med pct', dir: 'asc', min: 0, max: 100, stops: VIRIDIS, inv: true, fmt: v=>v.toFixed(1) },
    { id: 'med_als', label: 'ALS', sub: 'med pct', dir: 'asc', min: 0, max: 100, stops: VIRIDIS, inv: true, fmt: v=>v.toFixed(1) },
  ];

  const activeSort = state.sortCol || (mode === 'au' ? 'au_pd' : 'pau_pd');
  const activeDir = state.sortCol ? state.sortDir : 'desc';
  if (activeSort === '__label') {
    rows.sort((a, b) => activeDir === 'asc' ? a.label.localeCompare(b.label) : b.label.localeCompare(a.label));
  } else {
    rows.sort((a, b) => cmpVals(a[activeSort], b[activeSort], activeDir));
  }

  let html = `<table><thead><tr>`;
  html += `<th class="${activeSort==='__label'?'sorted':''}" onclick="setSort('__label','asc')">Variant (${rows.length})${activeSort==='__label'?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  for (const col of cols) {
    const isS = activeSort === col.id;
    html += `<th class="${isS?'sorted':''}" onclick="setSort('${col.id}','${col.dir}')">${col.label}<span class="subhdr">${col.sub}</span>${isS?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  }
  html += `</tr></thead><tbody>`;

  for (const r of rows) {
    const famBadge = `<span class="badge ${r.family==='DEG'?'badge-deg':'badge-mith'}">${r.family}</span>`;
    const tagBadge = r.tag ? `<span class="badge ${r.tag==='SELECTED'?'badge-pick':'badge-top'}">${r.tag}</span>` : '';
    const mtip = escAttr(modelTip(r.label, r.rep, r.summ, r.pfilter, ''));
    html += `<tr><td onmouseenter="showTip(event, '${mtip}')" onmousemove="moveTip(event)" onmouseleave="hideTip()">${r.label}${famBadge}${tagBadge}</td>`;
    for (const col of cols) {
      const v = r[col.id];
      if (v === null || v === undefined) {
        html += `<td class="cell-na">—</td>`;
        continue;
      }
      const st = colorScale(v, col.min, col.max, col.stops, !!col.inv);
      const pExtra = col.id === 'au_pd' ? `<br>Random-pos p = ${fmtP(r.au_pd_p)}` : (col.id === 'pau_pd' ? `<br>Random-pos p = ${fmtP(r.pau_pd_p)}` : '');
      const tip = `<b>${r.label}</b> (${state.s3_univ})<br>${col.label} ${col.sub}: <b>${col.fmt(v)}</b>${pExtra}`;
      html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTip(event, '${tip.replace(/'/g,"\\'")}')" onmousemove="moveTip(event)" onmouseleave="hideTip()">${col.fmt(v)}</td>`;
    }
    html += `</tr>`;
  }
  html += `</tbody></table>`;
  document.getElementById('table-wrap').innerHTML = html;
}

function renderStep3Pos(univ) {
  const { drugs, rows: rows0 } = DATA.step3_pos[univ];
  const q = state.search.trim().toLowerCase();
  let rows = rows0.filter(r => {
    if (state.s3_unfilt && r.pfilter !== 'none') return false;
    if (state.s3_fam !== 'ALL' && r.family !== state.s3_fam) return false;
    if (q && !r.label.toLowerCase().includes(q)) return false;
    return true;
  });

  const activeSort = state.sortCol || 'med_all';
  const activeDir = state.sortCol ? state.sortDir : 'asc';
  if (activeSort === '__label') {
    rows.sort((a, b) => activeDir === 'asc' ? a.label.localeCompare(b.label) : b.label.localeCompare(a.label));
  } else if (activeSort === 'hits10' || activeSort === 'hits25' || activeSort === 'med_all') {
    rows.sort((a, b) => cmpVals(a[activeSort], b[activeSort], activeDir));
  } else {
    rows.sort((a, b) => {
      const av = a.cells[activeSort] ? a.cells[activeSort].pct : null;
      const bv = b.cells[activeSort] ? b.cells[activeSort].pct : null;
      return cmpVals(av, bv, activeDir);
    });
  }

  let html = `<table><thead><tr>`;
  html += `<th class="${activeSort==='__label'?'sorted':''}" onclick="setSort('__label','asc')">Variant (${rows.length})${activeSort==='__label'?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  for (const sc of [
    { id: 'med_all', lbl: 'Med. pct', sub: 'low=best', dir: 'asc' },
    { id: 'hits10', lbl: '≤10%', sub: 'hits', dir: 'desc' },
    { id: 'hits25', lbl: '≤25%', sub: 'hits', dir: 'desc' },
  ]) {
    const isS = activeSort === sc.id;
    html += `<th class="${isS?'sorted':''}" onclick="setSort('${sc.id}','${sc.dir}')">${sc.lbl}<span class="subhdr">${sc.sub}</span>${isS?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  }
  for (const d of drugs) {
    const isS = activeSort === d.id;
    html += `<th class="${isS?'sorted':''}" onclick="setSort('${d.id}','asc')">${d.drug}<span class="subhdr">${d.disease}</span>${isS?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  }
  html += `</tr></thead><tbody>`;

  for (const r of rows) {
    const famBadge = `<span class="badge ${r.family==='DEG'?'badge-deg':'badge-mith'}">${r.family}</span>`;
    const mtip = escAttr(modelTip(r.label, r.rep, r.summ, r.pfilter, ''));
    html += `<tr><td onmouseenter="showTip(event, '${mtip}')" onmousemove="moveTip(event)" onmouseleave="hideTip()">${r.label}${famBadge}</td>`;
    const stM = r.med_all != null ? colorScale(r.med_all, 0, 100, VIRIDIS, true) : null;
    html += stM ? `<td style="background:${stM.bg};color:${stM.fg}">${r.med_all.toFixed(1)}</td>` : `<td class="cell-na">—</td>`;
    const st10 = colorScale(r.hits10, 0, 6, YLGNBU);
    const st25 = colorScale(r.hits25, 0, 10, YLGNBU);
    html += `<td style="background:${st10.bg};color:${st10.fg}">${r.hits10}</td>`;
    html += `<td style="background:${st25.bg};color:${st25.fg}">${r.hits25}</td>`;

    for (const d of drugs) {
      const c = r.cells[d.id];
      if (!c || c.pct === null) {
        html += `<td class="cell-na">N/A</td>`;
        continue;
      }
      const st = colorScale(c.pct, 0, 100, VIRIDIS, true);
      const cls = (!c.miss && c.pct <= 10.0) ? 'cell-hit10' : '';
      const txt = c.miss ? '100&dagger;' : c.pct.toFixed(1);
      const tip = `<b>${r.label}</b><br>${d.drug} (${d.disease})<br>Negative-pool percentile: <b>${c.pct.toFixed(2)}%</b>${c.miss?' (missing from variant, penalized to 100%)':''}`;
      html += `<td class="${cls}" style="background:${st.bg};color:${st.fg}" onmouseenter="showTip(event, '${tip.replace(/'/g,"\\'")}')" onmousemove="moveTip(event)" onmouseleave="hideTip()">${txt}</td>`;
    }
    html += `</tr>`;
  }
  html += `</tbody></table>`;
  document.getElementById('table-wrap').innerHTML = html;
}

function renderGrid() {
  const { panels, rows } = DATA.grid;
  const q = state.search.trim().toLowerCase();
  let filtered = rows.filter(r => {
    if (r.is_ref) return true;
    if (state.g_lmdis === 'TRUE' && !r.lm_dis) return false;
    if (state.g_lmdis === 'FALSE' && r.lm_dis) return false;
    if (state.g_iccoll !== 'ALL' && r.ic50_coll !== state.g_iccoll) return false;
    if (state.g_icscope !== 'ALL' && r.ic50_scope !== state.g_icscope) return false;
    if (state.g_fam !== 'ALL' && r.family !== state.g_fam) return false;
    if (q && !r.label.toLowerCase().includes(q)) return false;
    return true;
  });

  const refRows = state.g_pin_ref ? filtered.filter(r => r.is_ref) : [];
  let bodyRows = state.g_pin_ref ? filtered.filter(r => !r.is_ref) : filtered.slice();

  const activeSort = state.sortCol || 'LIHC';
  const activeDir = state.sortCol ? state.sortDir : 'desc';
  if (activeSort === '__label') {
    bodyRows.sort((a, b) => activeDir === 'asc' ? a.label.localeCompare(b.label) : b.label.localeCompare(a.label));
  } else {
    bodyRows.sort((a, b) => {
      const av = a.cells[activeSort] ? a.cells[activeSort].r : null;
      const bv = b.cells[activeSort] ? b.cells[activeSort].r : null;
      return cmpVals(av, bv, activeDir);
    });
  }
  const allRows = [...refRows, ...bodyRows];

  let html = `<table><thead><tr>`;
  html += `<th class="${activeSort==='__label'?'sorted':''}" onclick="setSort('__label','asc')">Grid Configuration (${allRows.length})${activeSort==='__label'?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  for (const p of panels) {
    const isS = activeSort === p.id;
    const parts = p.label.split(' / ');
    html += `<th class="${isS?'sorted':''}" onclick="setSort('${p.id}','desc')">${parts[0]}<span class="subhdr">${parts[1]||''}</span>${isS?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  }
  html += `</tr></thead><tbody>`;

  for (const r of allRows) {
    const badge = r.tag ? `<span class="badge badge-ref">${r.tag}</span>` : `<span class="badge ${r.family==='DEG'?'badge-deg':'badge-mith'}">${r.family}</span>`;
    const extra = r.is_ref ? '' : `Disease signature: ${r.lm_dis ? 'Landmark-only (*_LM)' : 'Full genome'}; IC50 collapse: ${r.ic50_coll}; IC50 cell lines: ${r.ic50_scope}.`;
    const mtip = escAttr(modelTip(r.label, r.rep, r.coll.replace('_lineDrugs',''), null, extra));
    html += `<tr class="${r.is_ref?'ref-row':''}"><td onmouseenter="showTip(event, '${mtip}')" onmousemove="moveTip(event)" onmouseleave="hideTip()">${r.label}${badge}</td>`;
    for (const p of panels) {
      const cell = r.cells[p.id];
      if (!cell || cell.r === null) {
        html += `<td class="cell-na">—</td>`;
        continue;
      }
      const st = colorScale(cell.r, -0.5, 0.7, RDBU_R);
      const dLine = !r.is_ref && cell.d3 != null ? `<br>&Delta;&rho; vs Bin Chen Fig. 3: <b>${cell.d3>=0?'+':''}${cell.d3.toFixed(3)}</b>` : '';
      const tip = escAttr(`<b>${r.label}</b><br>${p.label}<br><b>Spearman &rho;:</b> ${cell.r.toFixed(3)} (p = ${fmtP(cell.p)})<br><b>Number of drugs:</b> n = ${cell.n}${dLine}<br><b>Run ID:</b> ${cell.rid}`);
      html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTip(event, '${tip}')" onmousemove="moveTip(event)" onmouseleave="hideTip()">${cell.r.toFixed(2)}${sigStars(cell.p)}</td>`;
    }
    html += `</tr>`;
  }
  html += `</tbody></table>`;
  document.getElementById('table-wrap').innerHTML = html;
}

function renderTable() {
  if (state.tab === 's7') renderStep7();
  else if (state.tab === 'grid') renderGrid();
  else if (state.tab === 's3_au') renderStep3Summary('au');
  else if (state.tab === 's3_pau') renderStep3Summary('pau');
  else if (state.tab === 's3_pos_sh') renderStep3Pos('shared');
  else if (state.tab === 's3_pos_fu') renderStep3Pos('full');
}

function render() {
  document.querySelectorAll('.tab').forEach(el => el.classList.toggle('active', el.dataset.tab === state.tab));
  renderControls();
  renderTable();
}

document.querySelectorAll('.tab').forEach(el => {
  el.addEventListener('click', () => {
    state.tab = el.dataset.tab;
    state.sortCol = null;
    render();
  });
});

render();
</script>
</body>
</html>
"""


def main():
    payload = {
        'step7': build_step7_data(),
        'grid': build_grid_search_data(),
        'step3_summary': build_step3_summary_data(),
        'step3_pos': build_step3_drug_percentiles(),
    }
    OUT_HTML.parent.mkdir(parents=True, exist_ok=True)
    html = HTML_TEMPLATE.replace('__DATA_JSON__', json.dumps(payload, separators=(',', ':')))
    OUT_HTML.write_text(html, encoding='utf-8')
    print(f'Wrote {OUT_HTML} ({OUT_HTML.stat().st_size:,} bytes)')
    print(f"  Step 7 rows: {len(payload['step7']['rows'])}, Grid Search rows: {len(payload['grid']['rows'])}")
    print(f"  Step 3 shared rows: {len(payload['step3_summary']['shared'])}, full rows: {len(payload['step3_summary']['full'])}")
    print(f"  Step 3 pos drugs: shared={len(payload['step3_pos']['shared']['drugs'])}, full={len(payload['step3_pos']['full']['drugs'])}")


if __name__ == '__main__':
    main()

"""
Build a self-contained interactive HTML heatmap explorer for the NetCoS
validation benchmarks.

Views included
--------------
- Step 7: TCGA ChEMBL IC50 Spearman rho and paired delta-rho vs published Chen
  2017 scores across all evaluated representations and summarizations (with
  optional landmark-disease models from step7d).
- TCGA IC50 ROC/AUC & FDR: binary IC50 classification performance (Formulation
  B1 at 10 uM, Formulation B2 at panel median, delta-AUC vs matched n_instances
  depth baseline, and Formulation A at CS < 0) alongside profiling-depth
  baselines and nested likelihood-ratio tests.
- Step 3 (unified): case-study approved-drug AUROC, pAUROC@10%, AUPRC /
  prevalence enrichment, depth-controlled logistic regression p-values, and
  per-drug negative-pool percentiles across shared and full universes,
  including profiling-depth baselines.
- Exploratory Grid Search (Legacy): legacy rank-convention bin_chen TCGA IC50
  grid runs, retained for exploratory comparison and superseded by Step 7.

Inputs (paths from conf.py)
---------------------------
- conf.BINCHEN_VALIDATION_OUT_DIR: step7_tcga_ic50_all_models.tsv,
  step7d_ic50_by_cytotoxic_class.tsv
- conf.OOUT_DIR / 'validations' / <slug>:
  step3_unified_all_models_selection.tsv,
  step3_unified_all_models_per_disease.tsv,
  step3_unified_depth_control.tsv,
  step3_unified_all_models_positive_percentiles.tsv,
  task3_tcga_ic50_auc_all_models.tsv,
  task3_tcga_ic50_auc_baselines_and_cytotoxic.tsv
- conf.LOGS_DIR: BinChen2017_chembl_validation_IC50_correlation_runs.tsv

Outputs
-------
- conf.OOUT_DIR / 'validations' / <slug> / interactive_heatmaps_step3_and_step7.html
- mirrored to conf.OOUT_DIR / <slug> / interactive_heatmaps_step3_and_step7.html

Usage
-----
    cd src && PYTHONPATH=. python \
        validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/\
build_interactive_heatmaps.py
"""

import json
import math
import re

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import conf

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'

S7_DIR = conf.BINCHEN_VALIDATION_OUT_DIR
S3_DIR = conf.OOUT_DIR / 'validations' / SLUG
LOGS_DIR = conf.LOGS_DIR
OUT_HTML = S3_DIR / 'interactive_heatmaps.html'
MIRROR_HTML = conf.OOUT_DIR / SLUG / 'interactive_heatmaps.html'

TCGA_PANELS = [
    ('BRCA_LumA__MCF7__SD8', 'BRCA_LumA / MCF7 (SD8)'),
    ('BRCA__MCF7__SD8', 'BRCA bulk / MCF7 (SD8)'),
    ('LIHC__HUH7__ChEMBL37', 'LIHC / HUH7 (Ch37)'),
    ('LIHC__HUH7__SD8', 'LIHC / HUH7 (SD8)'),
    ('LIHC__HEPG2__SD8', 'LIHC / HEPG2 (SD8)'),
    ('LIHC__HEPG2__ChEMBL37', 'LIHC / HEPG2 (Ch37)'),
    ('COAD__HT29__SD8', 'COAD / HT29 (SD8)'),
]

TCGA_REPS_ORDER = [
    'BinChen2017_published',
    'DEG__binchen_r',
    'DEG',
    'DEG_LM',
    'mith',
    'mith_LM',
    'mith_pw',
    'mith_pw_filt',
    'mith_sig',
]

TCGA_LMDIS_REPS_ORDER = [
    'mith_LMdisease',
    'mith_LM_LMdisease',
    'mith_pw_LMdisease',
]

TCGA_COLL_ORDER = [
    'sRGES_published',
    'wsRGES',
    'sRGES_all',
    'topline_wsRGES',
    'topline_sRGES',
    'sRGES_MBL',
    'sRGES_MBL_71off',
    'TSR',
    'best_MBL',
    'best_all',
    'wsRGES_chen2017w',
]

TCGA_CORE_COLLS = {
    'sRGES_published',
    'wsRGES',
    'sRGES_all',
    'topline_wsRGES',
    'topline_sRGES',
    'sRGES_MBL',
    'sRGES_MBL_71off',
    'TSR',
}

BASELINE_LABEL_MAP = {
    'n_instances_64lines': 'baseline_n_instances_64lines',
    'n_instances_71lines': 'baseline_n_instances_71lines',
    'n_cell_lines': 'baseline_n_cell_lines',
}


def clean(v):
    if v is None:
        return None
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (float, np.floating)):
        if math.isnan(v) or math.isinf(v):
            return None
        return round(float(v), 6)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if pd.isna(v):
        return None
    return v


def _family_of(cfg, is_baseline=False):
    if is_baseline or str(cfg).startswith('baseline'):
        return 'BASELINE'
    if cfg == 'BinChen2017_published':
        return 'REF'
    if str(cfg).startswith('DEG'):
        return 'DEG'
    return 'MITHrIL'


def _truthy_col(series):
    return series.astype(str).str.lower().isin(['true', '1'])


def _extract_step3_badges(s7_df):
    """Derive Step 3 pick/top-AUROC (config, collapse) badges directly from step7 table."""
    pick_shared = set()
    pick_full = set()
    top_au = set()
    if 'is_step3_pick_shared' in s7_df.columns:
        sub = s7_df[_truthy_col(s7_df['is_step3_pick_shared'])]
        pick_shared = set(zip(sub['config'], sub['collapse']))
    if 'is_step3_pick_full' in s7_df.columns:
        sub = s7_df[_truthy_col(s7_df['is_step3_pick_full'])]
        pick_full = set(zip(sub['config'], sub['collapse']))
    if 'is_step3_top_auroc' in s7_df.columns:
        sub = s7_df[_truthy_col(s7_df['is_step3_top_auroc'])]
        top_au = set(zip(sub['config'], sub['collapse']))
    return {
        'pick_shared': pick_shared,
        'pick_full': pick_full,
        'top_au': top_au,
    }


def _tcga_tag(cfg, coll, badges):
    if cfg == 'BinChen2017_published':
        return 'REF'
    if (cfg, coll) in badges['pick_shared']:
        return 'STEP3 PICK'
    if (cfg, coll) in badges['top_au']:
        return 'STEP3 TOP AU'
    return ''


def build_step7_data(s7_df, badges):
    df = s7_df
    bc_ref = {}
    for pid, _ in TCGA_PANELS:
        hit = df[(df['panel'] == pid) & (df['config'] == 'BinChen2017_published')]
        if len(hit):
            bc_ref[pid] = (
                clean(hit.iloc[0]['spearman_r']),
                clean(hit.iloc[0]['spearman_pval']),
                clean(hit.iloc[0]['n_drugs']),
            )

    # Join IC50 <= 10 uM ROC AUC (and 95% CI / p-value) from Task 3 onto Tab 1 cells.
    t3_idx = {}
    t3_path = S3_DIR / 'task3_tcga_ic50_auc_all_models.tsv'
    if t3_path.exists():
        t3_df = pd.read_csv(t3_path, sep='\t')
        for _, tr in t3_df.iterrows():
            t3_idx[(str(tr['panel']), str(tr['config']), str(tr['collapse']))] = tr

    def _b10_fields(pid, cfg, coll):
        tr = t3_idx.get((pid, cfg, coll))
        if tr is None:
            return {'b10': None, 'b10_lo': None, 'b10_hi': None, 'p10': None}
        return {
            'b10': clean(tr['roc_auc_B_10uM']),
            'b10_lo': clean(tr['roc_auc_B_10uM_ci_lo']),
            'b10_hi': clean(tr['roc_auc_B_10uM_ci_hi']),
            'p10': clean(tr['mwu_pval_B_10uM']),
        }

    # Read exact HUH7 LINCS sparsity counts from Task 2 audit table for n<5 tooltips.
    huh7_audit = {'n_drugs': 129, 'sd8_ov': 1, 'ch37_ov': 4}
    audit_path = S3_DIR / 'task2_l1000_single_line_sparsity_audit.tsv'
    if audit_path.exists():
        adf = pd.read_csv(audit_path, sep='\t')
        h_sd8 = adf[adf['benchmark_panel'] == 'LIHC__HUH7__SD8']
        h_ch37 = adf[adf['benchmark_panel'] == 'LIHC__HUH7__ChEMBL37']
        if len(h_sd8):
            huh7_audit['n_drugs'] = int(h_sd8.iloc[0]['matched_val_n_drugs'])
            huh7_audit['sd8_ov'] = int(h_sd8.iloc[0]['matched_val_overlap'])
        if len(h_ch37):
            huh7_audit['n_drugs'] = int(h_ch37.iloc[0]['matched_val_n_drugs'])
            huh7_audit['ch37_ov'] = int(h_ch37.iloc[0]['matched_val_overlap'])

    # Preserve canonical order, plus append any extra config/collapse observed on disk.
    extra_reps = [c for c in sorted(df['config'].dropna().unique()) if c not in TCGA_REPS_ORDER]
    extra_colls = [c for c in sorted(df['collapse'].dropna().unique()) if c not in TCGA_COLL_ORDER]
    reps_order = TCGA_REPS_ORDER + extra_reps
    coll_order = TCGA_COLL_ORDER + extra_colls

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
            tag = _tcga_tag(cfg, coll, badges)
            label = 'BinChen2017 published | sRGES' if cfg == 'BinChen2017_published' else f'{cfg} | {coll}'
            family = _family_of(cfg)
            cells = {}
            for pid, _ in TCGA_PANELS:
                hit = sub[sub['panel'] == pid]
                if len(hit):
                    r0 = hit.iloc[0]
                    ref_r, _ref_p, ref_n = bc_ref.get(pid, (None, None, None))
                    cells[pid] = {
                        'r': clean(r0['spearman_r']),
                        'r_lo': clean(r0['r_ci_lo']) if 'r_ci_lo' in r0.index else None,
                        'r_hi': clean(r0['r_ci_hi']) if 'r_ci_hi' in r0.index else None,
                        'p': clean(r0['spearman_pval']),
                        'n': clean(r0['n_drugs']),
                        'd': clean(r0['delta_r_vs_binchen']),
                        'd_lo': clean(r0['delta_binchen_ci_lo']),
                        'd_hi': clean(r0['delta_binchen_ci_hi']),
                        'n_sh': clean(r0['n_shared_binchen']),
                        'bc_sh': clean(r0['binchen_r_on_shared']),
                        'ref_r': ref_r,
                        'ref_n': ref_n,
                        **_b10_fields(pid, cfg, coll),
                    }
                else:
                    cells[pid] = None
            rows.append({
                'label': label, 'config': cfg, 'collapse': coll, 'family': family,
                'tag': tag, 'is_core': coll in TCGA_CORE_COLLS,
                'is_ref': cfg == 'BinChen2017_published', 'is_lmdis': False,
                'cells': cells,
            })

    # Optional LMdisease rows from step7d (drug_class == 'all'), shown behind the toggle.
    s7d_path = S7_DIR / 'step7d_ic50_by_cytotoxic_class.tsv'
    if s7d_path.exists():
        s7d = pd.read_csv(s7d_path, sep='\t')
        s7d = s7d[(s7d['drug_class'] == 'all') & (s7d['config'].isin(TCGA_LMDIS_REPS_ORDER)) & (s7d['n_drugs'] >= 10)]
        for cfg in TCGA_LMDIS_REPS_ORDER:
            for coll in coll_order:
                sub = s7d[(s7d['config'] == cfg) & (s7d['collapse'] == coll)]
                if sub.empty or (cfg, coll) in seen:
                    continue
                seen.add((cfg, coll))
                cells = {}
                for pid, _ in TCGA_PANELS:
                    hit = sub[sub['panel'] == pid]
                    if len(hit):
                        r0 = hit.iloc[0]
                        ref_r, _ref_p, ref_n = bc_ref.get(pid, (None, None, None))
                        cells[pid] = {
                            'r': clean(r0['spearman_r']),
                            'r_lo': clean(r0['r_ci_lo']) if 'r_ci_lo' in r0.index else None,
                            'r_hi': clean(r0['r_ci_hi']) if 'r_ci_hi' in r0.index else None,
                            'p': clean(r0['spearman_pval']),
                            'n': clean(r0['n_drugs']),
                            'd': None, 'd_lo': None, 'd_hi': None,
                            'n_sh': None, 'bc_sh': None,
                            'ref_r': ref_r, 'ref_n': ref_n,
                            **_b10_fields(pid, cfg, coll),
                        }
                    else:
                        cells[pid] = None
                rows.append({
                    'label': f'{cfg} | {coll}', 'config': cfg, 'collapse': coll,
                    'family': _family_of(cfg), 'tag': '',
                    'is_core': coll in TCGA_CORE_COLLS,
                    'is_ref': False, 'is_lmdis': True,
                    'cells': cells,
                })

    # 3. Append trivial LINCS profiling-depth baselines (n_instances_64lines & n_instances_matched_line)
    #    computing exact Spearman rho(-n_instances, IC50), paired delta-rho vs BinChen2017 published,
    #    and IC50 <= 10 uM AUC from task3_tcga_ic50_auc_baselines_and_cytotoxic.tsv.
    s7d_html = conf.IMG_DIR / 'validations' / 'chembl' / 'step7d_ic50_score_profiles.html'
    t3b_path = S3_DIR / 'task3_tcga_ic50_auc_baselines_and_cytotoxic.tsv'
    t_tcga_p = S7_DIR / 'tcga_wsRGES_per_drug_corrected.tsv'
    t_luma_p = S7_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv'
    if s7d_html.exists() and t_tcga_p.exists() and t_luma_p.exists():
        raw_h = s7d_html.read_text(encoding='utf-8')
        p_list = json.loads(raw_h.split('const P=', 1)[1].split(';\n', 1)[0])
        panel_ic50 = {pobj['id']: pobj for pobj in p_list}

        t_pd = pd.concat([
            pd.read_csv(t_tcga_p, sep='\t', usecols=['cancer', 'config', 'collapse', 'pert_iname', 'n_instances']),
            pd.read_csv(t_luma_p, sep='\t', usecols=['cancer', 'config', 'collapse', 'pert_iname', 'n_instances']),
        ], ignore_index=True)

        t3_base_idx = {}
        if t3b_path.exists():
            t3b = pd.read_csv(t3b_path, sep='\t')
            bdf = t3b[(t3b['row_type'] == 'baseline') & (t3b['stratum'] == 'all')]
            for _, br in bdf.iterrows():
                t3_base_idx[(str(br['panel']), str(br['config']))] = br

        for bname, colls in (
            ('baseline_n_instances_64lines', ('wsRGES',)),
            ('baseline_n_instances_matched_line', ('sRGES_MBL', 'srges')),
        ):
            cells = {}
            for pid, _plbl in TCGA_PANELS:
                if bname == 'baseline_n_instances_matched_line' and '__HUH7__' in pid:
                    cells[pid] = None
                    continue
                pobj = panel_ic50.get(pid)
                if pobj is None:
                    cells[pid] = None
                    continue
                cancer = pid.split('__')[0]
                ic = pd.Series(pobj['ic50'], index=pobj['drugs'], dtype=float)
                sub = t_pd[(t_pd['cancer'] == cancer) & (t_pd['config'] == 'DEG') & (t_pd['collapse'].isin(colls))]
                if sub.empty:
                    cells[pid] = None
                    continue
                s_n = sub.set_index('pert_iname')['n_instances'].reindex(ic.index).dropna()
                if len(s_n) < 5:
                    cells[pid] = None
                    continue
                r_val, p_val = spearmanr(-s_n.values, ic.loc[s_n.index].values)
                ref_r, _ref_p, ref_n = bc_ref.get(pid, (None, None, None))
                d_val, bc_sh, n_sh = None, None, None
                bc_trace = next((tr for tr in pobj.get('traces', []) if 'BinChen2017' in str(tr.get('cfg', ''))), None)
                if bc_trace is not None and 'raw' in bc_trace:
                    bc_s = pd.Series(bc_trace['raw'], index=pobj['drugs'], dtype=float).dropna()
                    sh_idx = s_n.index.intersection(bc_s.index)
                    if len(sh_idx) >= 5:
                        r_sh, _ = spearmanr(-s_n.loc[sh_idx].values, ic.loc[sh_idx].values)
                        r_bc, _ = spearmanr(bc_s.loc[sh_idx].values, ic.loc[sh_idx].values)
                        d_val = clean(r_sh - r_bc)
                        bc_sh = clean(r_bc)
                        n_sh = int(len(sh_idx))
                br = t3_base_idx.get((pid, bname))
                cells[pid] = {
                    'r': clean(r_val), 'r_lo': None, 'r_hi': None,
                    'p': clean(p_val), 'n': int(len(s_n)),
                    'd': d_val, 'd_lo': None, 'd_hi': None,
                    'n_sh': n_sh, 'bc_sh': bc_sh,
                    'ref_r': ref_r, 'ref_n': ref_n,
                    'b10': clean(br['roc_auc_B_10uM']) if br is not None else None,
                    'b10_lo': clean(br['roc_auc_B_10uM_ci_lo']) if br is not None else None,
                    'b10_hi': clean(br['roc_auc_B_10uM_ci_hi']) if br is not None else None,
                    'p10': clean(br['roc_auc_B_10uM_pval']) if (br is not None and 'roc_auc_B_10uM_pval' in br.index) else None,
                }
            rows.append({
                'label': bname, 'config': bname, 'collapse': 'n_instances',
                'family': 'BASELINE', 'tag': 'BASELINE',
                'is_core': True, 'is_ref': False, 'is_baseline': True, 'is_lmdis': False,
                'cells': cells,
            })

    # Compute exact per-panel Spearman meta-correlation between IC50 <= 10 uM AUC and Step 7 rho.
    meta_corr = {}
    for pid, _plbl in TCGA_PANELS:
        xs, ys = [], []
        for row in rows:
            if row.get('is_baseline'):
                continue
            c = row['cells'].get(pid)
            if not c or c['r'] is None or c.get('b10') is None:
                continue
            xs.append(c['r'])
            ys.append(c['b10'])
        rho_val = clean(pd.Series(xs).corr(pd.Series(ys), method='spearman')) if len(xs) >= 3 else None
        meta_corr[pid] = {'rho': rho_val, 'n': len(xs)}

    return {
        'panels': [{'id': p[0], 'label': p[1]} for p in TCGA_PANELS],
        'rows': rows,
        'meta_corr': meta_corr,
        'huh7_audit': huh7_audit,
    }


def build_task3_auc_data(badges):
    t3 = pd.read_csv(S3_DIR / 'task3_tcga_ic50_auc_all_models.tsv', sep='\t')
    t3b = pd.read_csv(S3_DIR / 'task3_tcga_ic50_auc_baselines_and_cytotoxic.tsv', sep='\t')

    # Index model_vs_baseline and nested_lr (10uM and med) by (panel, config, collapse).
    mvb = t3b[(t3b['row_type'] == 'model_vs_baseline') & (t3b['stratum'] == 'all')]
    mvb_map = {}
    for _, r in mvb.iterrows():
        mvb_map[(r['panel'], r['config'], r['collapse'])] = {
            'baseline': clean(r['baseline']),
            'd10': clean(r['delta_auc_B_10uM_vs_baseline']),
            'd10_lo': clean(r['delta_auc_B_10uM_vs_baseline_ci_lo']),
            'd10_hi': clean(r['delta_auc_B_10uM_vs_baseline_ci_hi']),
            'dmed': clean(r['delta_auc_B_med_vs_baseline']),
            'dmed_lo': clean(r['delta_auc_B_med_vs_baseline_ci_lo']),
            'dmed_hi': clean(r['delta_auc_B_med_vs_baseline_ci_hi']),
        }

    nlr_10 = t3b[(t3b['row_type'] == 'nested_lr') & (t3b['stratum'] == 'all') & (t3b['cutoff'] == '10uM')]
    nlr_10_map = {}
    for _, r in nlr_10.iterrows():
        nlr_10_map[(r['panel'], r['config'], r['collapse'])] = {
            'baseline': clean(r['baseline']),
            'daic': clean(r['delta_aic_full_minus_null']),
            'p': clean(r['lr_pval']),
            'rho_nins': clean(r['rho_cs_nins']),
        }

    nlr_med = t3b[(t3b['row_type'] == 'nested_lr') & (t3b['stratum'] == 'all') & (t3b['cutoff'] == 'med')]
    nlr_med_map = {}
    for _, r in nlr_med.iterrows():
        nlr_med_map[(r['panel'], r['config'], r['collapse'])] = {
            'baseline': clean(r['baseline']),
            'daic': clean(r['delta_aic_full_minus_null']),
            'p': clean(r['lr_pval']),
        }

    rows = []

    # 1. Baseline rows from task3_tcga_ic50_auc_baselines_and_cytotoxic.tsv.
    base_df = t3b[(t3b['row_type'] == 'baseline') & (t3b['stratum'] == 'all')]
    for bname in ('baseline_n_instances_64lines', 'baseline_n_instances_matched_line'):
        sub = base_df[base_df['model'] == bname]
        if sub.empty:
            continue
        cells = {}
        for pid, _ in TCGA_PANELS:
            hit = sub[sub['panel'] == pid]
            if len(hit):
                r = hit.iloc[0]
                cells[pid] = {
                    'n': clean(r['n_drugs']),
                    'n_act10': clean(r['n_active_10uM']),
                    'n_actmed': clean(r['n_active_med']),
                    'med_ic50': clean(r['panel_median_ic50_nM']),
                    'b10': clean(r['roc_auc_B_10uM']),
                    'b10_lo': clean(r['roc_auc_B_10uM_ci_lo']),
                    'b10_hi': clean(r['roc_auc_B_10uM_ci_hi']),
                    'pr10': clean(r['pr_auc_B_10uM']),
                    'p10': clean(r['mwu_pval_B_10uM']),
                    'bmed': clean(r['roc_auc_B_med']),
                    'bmed_lo': clean(r['roc_auc_B_med_ci_lo']),
                    'bmed_hi': clean(r['roc_auc_B_med_ci_hi']),
                    'prmed': clean(r['pr_auc_B_med']),
                    'pmed': clean(r['mwu_pval_B_med']),
                    'a': None, 'a_lo': None, 'a_hi': None, 'pra': None,
                    'a_st': None, 'n_neg': None, 'n_pos': None,
                    'rfdr10': None, 'fdra10': None, 'rfdr_med': None, 'fdra_med': None,
                    'db10': 0.0, 'db10_lo': None, 'db10_hi': None, 'db_name': bname,
                    'lr10_daic': None, 'lr10_p': None, 'lrmed_daic': None, 'lrmed_p': None,
                }
            else:
                cells[pid] = None
        rows.append({
            'label': bname, 'config': bname, 'collapse': 'n_instances',
            'family': 'BASELINE', 'tag': 'BASELINE',
            'is_core': True, 'is_ref': False, 'is_baseline': True, 'is_lmdis': False,
            'cells': cells,
        })

    # 2. All evaluated model rows from task3_tcga_ic50_auc_all_models.tsv.
    all_reps = TCGA_REPS_ORDER + TCGA_LMDIS_REPS_ORDER
    extra_reps = [c for c in sorted(t3['config'].dropna().unique()) if c not in all_reps]
    extra_colls = [c for c in sorted(t3['collapse'].dropna().unique()) if c not in TCGA_COLL_ORDER]
    reps_order = all_reps + extra_reps
    coll_order = TCGA_COLL_ORDER + extra_colls

    seen = set()
    for cfg in reps_order:
        for coll in coll_order:
            sub = t3[(t3['config'] == cfg) & (t3['collapse'] == coll)]
            if sub.empty:
                continue
            key = (cfg, coll)
            if key in seen:
                continue
            seen.add(key)
            is_lmdis = bool(sub['is_lmdisease'].astype(str).str.lower().isin(['true', '1']).any())
            tag = _tcga_tag(cfg, coll, badges)
            label = 'BinChen2017 published | sRGES' if cfg == 'BinChen2017_published' else f'{cfg} | {coll}'
            family = _family_of(cfg)
            cells = {}
            for pid, _ in TCGA_PANELS:
                hit = sub[sub['panel'] == pid]
                if len(hit):
                    r = hit.iloc[0]
                    mv = mvb_map.get((pid, cfg, coll), {})
                    lr10 = nlr_10_map.get((pid, cfg, coll), {})
                    lrmed = nlr_med_map.get((pid, cfg, coll), {})
                    cells[pid] = {
                        'n': clean(r['n_drugs']),
                        'n_act10': clean(r['n_active_10uM']),
                        'n_actmed': clean(r['n_active_med']),
                        'med_ic50': clean(r['panel_median_ic50_nM']),
                        'b10': clean(r['roc_auc_B_10uM']),
                        'b10_lo': clean(r['roc_auc_B_10uM_ci_lo']),
                        'b10_hi': clean(r['roc_auc_B_10uM_ci_hi']),
                        'pr10': clean(r['pr_auc_B_10uM']),
                        'p10': clean(r['mwu_pval_B_10uM']),
                        'bmed': clean(r['roc_auc_B_med']),
                        'bmed_lo': clean(r['roc_auc_B_med_ci_lo']),
                        'bmed_hi': clean(r['roc_auc_B_med_ci_hi']),
                        'prmed': clean(r['pr_auc_B_med']),
                        'pmed': clean(r['mwu_pval_B_med']),
                        'a': clean(r['roc_auc_A']),
                        'a_lo': clean(r['roc_auc_A_ci_lo']),
                        'a_hi': clean(r['roc_auc_A_ci_hi']),
                        'pra': clean(r['pr_auc_A']),
                        'a_st': str(r['auc_A_status']) if pd.notna(r['auc_A_status']) else None,
                        'n_neg': clean(r['n_cs_neg']),
                        'n_pos': clean(r['n_cs_pos']),
                        'rfdr10': clean(r['repurp_fdr_at_10uM']),
                        'fdra10': clean(r['fdr_A_at_10uM']),
                        'rfdr_med': clean(r['repurp_fdr_at_med']),
                        'fdra_med': clean(r['fdr_A_at_med']),
                        'db10': mv.get('d10'),
                        'db10_lo': mv.get('d10_lo'),
                        'db10_hi': mv.get('d10_hi'),
                        'db_name': mv.get('baseline') or lr10.get('baseline'),
                        'lr10_daic': lr10.get('daic'),
                        'lr10_p': lr10.get('p'),
                        'lrmed_daic': lrmed.get('daic'),
                        'lrmed_p': lrmed.get('p'),
                    }
                else:
                    cells[pid] = None
            rows.append({
                'label': label, 'config': cfg, 'collapse': coll, 'family': family,
                'tag': tag, 'is_core': coll in TCGA_CORE_COLLS,
                'is_ref': cfg == 'BinChen2017_published', 'is_baseline': False,
                'is_lmdis': is_lmdis, 'cells': cells,
            })

    n_db10_cells = sum(
        1 for r in rows if not r['is_baseline']
        for c in r['cells'].values()
        if c is not None and c.get('db10') is not None
    )
    n_model_cells = sum(
        1 for r in rows if not r['is_baseline']
        for c in r['cells'].values()
        if c is not None
    )
    return {
        'panels': [{'id': p[0], 'label': p[1]} for p in TCGA_PANELS],
        'rows': rows,
        'meta': {'n_db10_cells': n_db10_cells, 'n_model_cells': n_model_cells},
    }


def _tcga_to_step3_variants(pairs):
    """Map TCGA (config, collapse) pairs to Step 3 variant IDs (rep|summ|none)."""
    out = set()
    for cfg, coll in pairs:
        summ = 'sRGES' if coll == 'sRGES_all' else coll
        out.add(f'{cfg}|{summ}|none')
    return out


def build_step3_summary_data(badges):
    ms = pd.read_csv(S3_DIR / 'step3_unified_all_models_selection.tsv', sep='\t')
    pdm = pd.read_csv(S3_DIR / 'step3_unified_all_models_per_disease.tsv', sep='\t')
    dc = pd.read_csv(S3_DIR / 'step3_unified_depth_control.tsv', sep='\t')

    pick_by_univ = {
        'shared': _tcga_to_step3_variants(badges['pick_shared']),
        'full': _tcga_to_step3_variants(badges['pick_full']),
    }

    out = {}
    meta = {}
    for u in ('shared', 'full'):
        ex_pd = ms[(ms['universe'] == u) & (ms['scheme'] == 'exact') & (ms['aggregation'] == 'per_disease')].set_index('variant')
        ex_pp = ms[(ms['universe'] == u) & (ms['scheme'] == 'exact') & (ms['aggregation'] == 'per_positive')].set_index('variant')
        ex_pr = ms[(ms['universe'] == u) & (ms['scheme'] == 'exact') & (ms['aggregation'] == 'pooled_raw')].set_index('variant')
        dis_u = pdm[(pdm['universe'] == u) & (pdm['scheme'] == 'exact')]
        dc_u = dc[dc['universe'] == u].set_index('variant')

        # Dynamic metadata counts and per-universe top AUROC model (no hand-written literals).
        n_pos_max = int(ex_pd['n_positives'].max()) if len(ex_pd) else 0
        n_variants = int(len(ex_pd))
        n_baselines = int(ex_pd['is_baseline'].astype(bool).sum()) if len(ex_pd) else 0
        n_models = n_variants - n_baselines
        ex_pd_models = ex_pd[~ex_pd['is_baseline'].astype(bool)]
        top_au_variant = str(ex_pd_models['auroc'].idxmax()) if len(ex_pd_models) else ''
        meta[u] = {
            'n_variants': n_variants,
            'n_models': n_models,
            'n_baselines': n_baselines,
            'n_positives': n_pos_max,
            'top_au_variant': top_au_variant,
        }

        rows = []
        for v, r_pd in ex_pd.iterrows():
            rep, summ, pf = str(r_pd['representation']), str(r_pd['summary']), str(r_pd['pfilter'])
            is_base = bool(r_pd['is_baseline'])
            family = _family_of(rep, is_baseline=is_base)
            if is_base:
                label = BASELINE_LABEL_MAP.get(summ, f'baseline_{summ}')
                tag = 'BASELINE'
            else:
                label = f'{rep} | {summ}'
                tag = ''
                if v in pick_by_univ[u]:
                    tag = 'STEP3 PICK'
                elif v == top_au_variant:
                    tag = 'STEP3 TOP AU'

            r_pp = ex_pp.loc[v] if v in ex_pp.index else None
            r_pr = ex_pr.loc[v] if v in ex_pr.index else None
            r_dc = dc_u.loc[v] if v in dc_u.index else None
            dv = dis_u[dis_u['variant'] == v].set_index('disease')

            def dget(dis, col):
                return clean(dv.loc[dis, col]) if (dis in dv.index and col in dv.columns) else None

            rows.append({
                'variant': v,
                'label': label,
                'rep': rep, 'summ': summ, 'pfilter': pf,
                'family': family, 'tag': tag, 'is_baseline': is_base,
                'eligible': clean(r_pd['eligible']),
                'n_pos': clean(r_pd['n_positives']),
                'au_pd': clean(r_pd['auroc']),
                'au_pd_p': clean(r_pd['auroc_p_vs_random_positives']),
                'au_pp': clean(r_pp['auroc']) if r_pp is not None else None,
                'au_pr': clean(r_pr['auroc']) if r_pr is not None else None,
                'pau_pd': clean(r_pd['pauroc_fpr10']),
                'pau_pd_p': clean(r_pd['pauroc_fpr10_p_vs_random_positives']),
                'pau_pd_se': clean(r_pd['pauroc_fpr10_jackknife_se']),
                'pau_pp': clean(r_pp['pauroc_fpr10']) if r_pp is not None else None,
                'pau_pr': clean(r_pr['pauroc_fpr10']) if r_pr is not None else None,
                'auprc_pd': clean(r_pd['auprc']),
                'auprc_x_pd': clean(r_pd['auprc_over_prevalence']),
                'rec5_pd': clean(r_pd['recall_top5pct']),
                'rec10_pd': clean(r_pd['recall_top10pct']),
                'rec10_pp': clean(r_pp['recall_top10pct']) if r_pp is not None else None,
                'med_pd': clean(r_pd['median_pos_percentile']),
                'dc_lr_p': clean(r_dc['lr_pval']) if r_dc is not None else None,
                'dc_daic': clean(r_dc['delta_aic_full_minus_null']) if r_dc is not None else None,
                'dc_perm_ex': clean(r_dc['depth_perm_excess_auroc']) if r_dc is not None else None,
                'dc_perm_p': clean(r_dc['depth_perm_pval']) if r_dc is not None else None,
                'dc_rho': clean(r_dc['rho_score_n71']) if r_dc is not None else None,
                'au_asthma': dget('asthma_GSE152004', 'auroc'),
                'au_ipf': dget('ipf', 'auroc'),
                'au_als': dget('als_NYGC', 'auroc'),
                'pau_asthma': dget('asthma_GSE152004', 'pauroc_fpr10'),
                'pau_ipf': dget('ipf', 'pauroc_fpr10'),
                'pau_als': dget('als_NYGC', 'pauroc_fpr10'),
                'auprc_asthma': dget('asthma_GSE152004', 'auprc'),
                'auprc_ipf': dget('ipf', 'auprc'),
                'auprc_als': dget('als_NYGC', 'auprc'),
                'auprcx_asthma': dget('asthma_GSE152004', 'auprc_over_prevalence'),
                'auprcx_ipf': dget('ipf', 'auprc_over_prevalence'),
                'auprcx_als': dget('als_NYGC', 'auprc_over_prevalence'),
                'med_asthma': dget('asthma_GSE152004', 'median_pos_percentile'),
                'med_ipf': dget('ipf', 'median_pos_percentile'),
                'med_als': dget('als_NYGC', 'median_pos_percentile'),
                'npos_asthma': dget('asthma_GSE152004', 'n_positives'),
                'npos_ipf': dget('ipf', 'n_positives'),
                'npos_als': dget('als_NYGC', 'n_positives'),
                'nneg_asthma': dget('asthma_GSE152004', 'n_negatives'),
                'nneg_ipf': dget('ipf', 'n_negatives'),
                'nneg_als': dget('als_NYGC', 'n_negatives'),
            })
        out[u] = rows
    return out, meta


def build_step3_drug_percentiles():
    pos = pd.read_csv(S3_DIR / 'step3_unified_all_models_positive_percentiles.tsv', sep='\t')
    pos['pct'] = pos['q_negative_pool'] * 100.0

    out = {}
    dis_order = {'als_NYGC': 0, 'ipf': 1, 'asthma_GSE152004': 2}
    dis_short = {'als_NYGC': 'ALS', 'ipf': 'IPF', 'asthma_GSE152004': 'Asthma'}
    for u in ('shared', 'full'):
        sub = pos[pos['universe'] == u]
        drugs_df = sub[['disease', 'positive']].drop_duplicates().copy()
        drugs_df['ord'] = drugs_df['disease'].map(dis_order)
        drugs_df = drugs_df.sort_values(['ord', 'positive'])
        drugs = [
            {'id': f"{r['disease']}::{r['positive']}", 'drug': r['positive'], 'disease': dis_short[r['disease']]}
            for _, r in drugs_df.iterrows()
        ]

        rows = []
        for v, g in sub.groupby('variant', sort=False):
            rep = str(g.iloc[0]['representation'])
            summ = str(g.iloc[0]['summary'])
            pf = str(g.iloc[0]['pfilter'])
            is_base = bool(g.iloc[0]['is_baseline'])
            family = _family_of(rep, is_baseline=is_base)
            label = BASELINE_LABEL_MAP.get(summ, f'baseline_{summ}') if is_base else f'{rep} | {summ}'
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
                'variant': v, 'label': label,
                'rep': rep, 'summ': summ, 'pfilter': pf,
                'family': family, 'is_baseline': is_base,
                'hits10': hits10, 'hits25': hits25,
                'med_all': clean(float(np.median(vals))) if vals else None,
                'cells': cells,
            })
        out[u] = {'drugs': drugs, 'rows': rows}
    return out


_RID_DATE_RE = re.compile(r'^(\d{2})_(\d{2})_(\d{4})_')


def _run_date_from_id(rid, fallback_dt=''):
    m = _RID_DATE_RE.match(str(rid))
    if m:
        return f'{m.group(3)}-{m.group(2)}-{m.group(1)}'
    return str(fallback_dt)[:10] if fallback_dt else ''


def build_step9_data():
    """Load Step 9 TCGA IC50 multi-representation regression tables (if present)."""
    p_pooled = S3_DIR / 'step9_tcga_ic50_regression_pooled_cv.tsv'
    p_loco = S3_DIR / 'step9_tcga_ic50_regression_loco.tsv'
    p_weights = S3_DIR / 'step9_tcga_ic50_regression_weights.tsv'
    p_conf = S3_DIR / 'step9_tcga_ic50_regression_confound_controls.tsv'
    p_s3 = S3_DIR / 'step9_tcga_ic50_regression_step3_transfer.tsv'
    if not all(p.exists() for p in (p_pooled, p_loco, p_weights, p_conf, p_s3)):
        return None

    pooled = pd.read_csv(p_pooled, sep='\t')
    loco = pd.read_csv(p_loco, sep='\t')
    weights = pd.read_csv(p_weights, sep='\t')
    conf_df = pd.read_csv(p_conf, sep='\t')
    s3_df = pd.read_csv(p_s3, sep='\t')

    def fv(x):
        return None if pd.isna(x) else round(float(x), 4)

    panel_sets = {
        'primary': {
            'label': 'Primary 3-Cancer Set (n = 291)',
            'panels': [
                {'id': 'BRCA_LumA__MCF7__SD8', 'short': 'BRCA_LumA'},
                {'id': 'LIHC__HUH7__ChEMBL37', 'short': 'LIHC (HUH7)'},
                {'id': 'COAD__HT29__SD8', 'short': 'COAD'},
            ],
        },
        'binchen2017': {
            'label': 'Bin Chen 2017 Reference Set (n = 234)',
            'panels': [
                {'id': 'BRCA__MCF7__SD8', 'short': 'BRCA bulk'},
                {'id': 'LIHC__HEPG2__SD8', 'short': 'LIHC (HEPG2)'},
                {'id': 'COAD__HT29__SD8', 'short': 'COAD'},
            ],
        },
    }

    reg_by_set = {}
    conf_by_set = {}
    for pset, meta in panel_sets.items():
        p_sub = pooled[pooled['panel_set'] == pset]
        l_sub = loco[loco['panel_set'] == pset]
        w_sub = weights[weights['panel_set'] == pset]
        w_map = {(r['feature_set'], r['model']): r for _, r in w_sub.iterrows()}

        # Unique (feature_set, model) preserving order
        seen = []
        for _, r in p_sub[p_sub['scope'] == 'pooled_3cancers'].iterrows():
            k = (str(r['feature_set']), str(r['model']))
            if k not in seen:
                seen.append(k)

        rows = []
        for fset, mname in seen:
            pr_all = p_sub[(p_sub['feature_set'] == fset) & (p_sub['model'] == mname)]
            pr_pool = pr_all[pr_all['scope'] == 'pooled_3cancers'].iloc[0]
            fam = str(pr_pool['family'])
            is_base = fam == 'single_baseline'
            pan_oof = {}
            for pm in meta['panels']:
                hit = pr_all[pr_all['scope'] == pm['id']]
                if len(hit):
                    h = hit.iloc[0]
                    pan_oof[pm['id']] = {
                        'r': fv(h['oof_spearman_r']), 'lo': fv(h['r_ci_lo']), 'hi': fv(h['r_ci_hi']),
                        'p': fv(h['oof_spearman_p']), 'n': int(h['n_rows']),
                        'd_deg': fv(h['delta_vs_deg']), 'd_nin': fv(h['delta_vs_ninst']),
                    }
            pan_loco = {}
            loco_vals = []
            if not is_base:
                lr_all = l_sub[(l_sub['feature_set'] == fset) & (l_sub['model'] == mname)]
                for pm in meta['panels']:
                    hit = lr_all[lr_all['test_panel'] == pm['id']]
                    if len(hit):
                        h = hit.iloc[0]
                        rv = fv(h['loco_spearman_r'])
                        if rv is not None:
                            loco_vals.append(rv)
                        pan_loco[pm['id']] = {
                            'r': rv, 'lo': fv(h['r_ci_lo']), 'hi': fv(h['r_ci_hi']),
                            'p': fv(h['loco_spearman_p']), 'n': int(h['n_test']),
                            'd_deg': fv(h['delta_vs_deg']), 'w': str(h['weights']),
                            'neg': bool(h['any_neg_weight']),
                        }
            wr = w_map.get((fset, mname))
            w_obj = None
            if wr is not None:
                w_obj = {
                    'mith': fv(wr['w_mith']), 'pw': fv(wr['w_mith_pw_filt']),
                    'sig': fv(wr['w_mith_sig']), 'deg': fv(wr['w_DEG']),
                    'neg': bool(wr['any_neg_weight']),
                }
            rows.append({
                'label': mname if is_base else f'{mname} ({fset})',
                'model': mname, 'feature_set': fset, 'family': fam,
                'is_base': is_base,
                'pool_r': fv(pr_pool['oof_spearman_r']),
                'pool_lo': fv(pr_pool['r_ci_lo']), 'pool_hi': fv(pr_pool['r_ci_hi']),
                'pool_p': fv(pr_pool['oof_spearman_p']), 'pool_n': int(pr_pool['n_rows']),
                'pool_r2': fv(pr_pool['oof_r2']), 'pool_rmse': fv(pr_pool['oof_rmse']),
                'd_deg': fv(pr_pool['delta_vs_deg']), 'd_deg_lo': fv(pr_pool['delta_deg_ci_lo']), 'd_deg_hi': fv(pr_pool['delta_deg_ci_hi']),
                'd_nin': fv(pr_pool['delta_vs_ninst']),
                'any_neg': bool(pr_pool['any_neg_weight']),
                'pan_oof': pan_oof,
                'pan_loco': pan_loco,
                'loco_mean': round(float(np.mean(loco_vals)), 4) if loco_vals else None,
                'weights': w_obj,
            })
        reg_by_set[pset] = rows

        c_rows = []
        for _, cr in conf_df[conf_df['panel_set'] == pset].iterrows():
            c_rows.append({
                'model': str(cr['model']), 'n': int(cr['n_annotated_rows']),
                'r': fv(cr['oof_spearman_r']), 'lo': fv(cr['r_ci_lo']), 'hi': fv(cr['r_ci_hi']),
                'r2': fv(cr['oof_r2']),
                'dr': fv(cr['delta_r_vs_confounds']), 'dlo': fv(cr['delta_ci_lo']), 'dhi': fv(cr['delta_ci_hi']),
            })
        conf_by_set[pset] = c_rows

    s3_rows = []
    for _, r in s3_df.iterrows():
        s3_rows.append({
            'train_set': str(r['train_panel_set']), 'feature_set': str(r['feature_set']),
            'model': str(r['model']), 'family': str(r['family']),
            'universe': str(r['universe']),
            'is_ref': str(r['train_panel_set']) == 'reference',
            'au_pd': fv(r['per_disease_auroc']), 'pau10': fv(r['per_disease_pauroc10']),
            'au_pr': fv(r['pooled_raw_auroc']),
            'asthma': fv(r['asthma_auroc']), 'ipf': fv(r['ipf_auroc']), 'als': fv(r['als_auroc']),
            'weights': str(r['weights']),
        })

    return {
        'panel_sets': panel_sets,
        'reg': reg_by_set,
        'confounds': conf_by_set,
        'step3_transfer': s3_rows,
    }


def build_grid_search_data(s7_df):
    """Exploratory legacy-rank-convention bin_chen grid runs from the IC50 correlation log."""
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

    # Read Fig. 4 / lincs_cancer_sRGES.csv matched-line SD8 reference dynamically from the log
    # before dropping landmark-disease DEG rows.
    sd5_ref = {}
    sd5_sub = sub[sub['spearman_r_SD5'].notna() & (sub['ic50_scope'] == 'matched')].copy()
    sd5_sub['sd5_r'] = pd.to_numeric(sd5_sub['spearman_r_SD5'], errors='coerce')
    sd5_sub['sd5_n'] = pd.to_numeric(sd5_sub['n_overlap_BC_SD5'], errors='coerce')
    for c in ('BRCA', 'LIHC', 'COAD'):
        h = sd5_sub[(sd5_sub['cancer'] == c) & sd5_sub['sd5_r'].notna()].sort_values('datetime')
        if len(h):
            sd5_ref[c] = (clean(h.iloc[-1]['sd5_r']), clean(h.iloc[-1]['sd5_n']))

    # Drop landmark-disease DEG and DEG_LM rows: without MITHrIL propagation,
    # landmark-restricted disease signatures are bit-identical to full DEG.
    sub = sub[~(sub['lm_dis'] & sub['rep'].isin(['DEG', 'DEG_LM']))].copy()

    key_cols = ['rep', 'lm_dis', 'LINCS_drug_collapse_method', 'IC50_drug_collapse_method', 'ic50_scope']
    sub = sub.sort_values('datetime').drop_duplicates(subset=key_cols + ['cancer'], keep='last')

    # Dynamic matched-line SD8 drug counts from step7_tcga_ic50_all_models.tsv.
    sd8_panel_map = {
        'BRCA': 'BRCA__MCF7__SD8',
        'LIHC': 'LIHC__HEPG2__SD8',
        'COAD': 'COAD__HT29__SD8',
    }
    matched_sd8_n = {}
    for c, pid in sd8_panel_map.items():
        hit = s7_df[(s7_df['panel'] == pid) & (s7_df['config'] == 'DEG') & (s7_df['collapse'] == 'sRGES_MBL')]
        matched_sd8_n[c] = clean(hit.iloc[0]['n_drugs']) if len(hit) else None

    # Published Chen et al. (2017, Nat. Commun. 8:16022) Fig. 3 matched-line sRGES values.
    fig3_ref = {'BRCA': 0.33, 'LIHC': 0.58, 'COAD': 0.41}
    fig3_cells = {}
    fig4_cells = {}
    for c in ('BRCA', 'LIHC', 'COAD'):
        fig3_cells[c] = {
            'r': fig3_ref[c], 'p': None, 'n': matched_sd8_n[c], 'd3': 0.0,
            'rid': 'Chen et al. 2017 (Nat. Commun. 8:16022), Fig. 3',
            'rdate': '2017 (published)',
            'src_note': f'Published Fig. 3 rho={fig3_ref[c]:.2f}; matched-line SD8 overlap n={matched_sd8_n[c]} from step7_tcga_ic50_all_models.tsv ({sd8_panel_map[c]}).',
        }
        r4, n4 = sd5_ref.get(c, (None, matched_sd8_n[c]))
        d4 = None if r4 is None else round(r4 - fig3_ref[c], 6)
        fig4_cells[c] = {
            'r': r4, 'p': None, 'n': n4, 'd3': d4,
            'rid': 'Chen et al. 2017 (Nat. Commun. 8:16022), Fig. 4 / lincs_cancer_sRGES.csv',
            'rdate': '2017 (published bundle)',
            'src_note': 'Loaded from spearman_r_SD5 / n_overlap_BC_SD5 in BinChen2017_chembl_validation_IC50_correlation_runs.tsv (lincs_cancer_sRGES.csv on matched-line SD8 drugs).',
        }

    rows = [
        {
            'label': 'BinChen2017 Fig. 3 (published, matched-line sRGES_MBL)',
            'rep': 'BinChen2017_published', 'lm_dis': False, 'coll': 'sRGES_MBL',
            'ic50_coll': 'median', 'ic50_scope': 'matched', 'family': 'REF', 'is_ref': True, 'tag': 'FIG 3 REF',
            'cells': fig3_cells,
        },
        {
            'label': 'BinChen2017 Fig. 4 (lincs_cancer_sRGES.csv, matched-line drugs)',
            'rep': 'BinChen2017_published', 'lm_dis': False, 'coll': 'sRGES_published',
            'ic50_coll': 'median', 'ic50_scope': 'matched', 'family': 'REF', 'is_ref': True, 'tag': 'FIG 4 REF',
            'cells': fig4_cells,
        },
    ]

    grid_coll_map = {'srges': 'sRGES_MBL', 'best': 'best_MBL'}
    for keys, g in sub.groupby(key_cols, sort=True):
        rep, lm_dis, coll_raw, ic_coll, ic_scope = keys
        coll = grid_coll_map.get(coll_raw, coll_raw)
        dis_tag = 'LMdis' if lm_dis else 'FullDis'
        ic_tag = f'IC50:{ic_coll}/{ic_scope}'
        label = f'{rep} ({dis_tag}) | {coll} [{ic_tag}]'
        family = _family_of(rep)
        cells = {}
        for c in ('BRCA', 'LIHC', 'COAD'):
            hit = g[g['cancer'] == c]
            if len(hit):
                h0 = hit.iloc[0]
                r_v = clean(h0['spearman_r_f'])
                p_v = clean(h0['spearman_p_f'])
                n_v = clean(h0['n_f'])
                d3 = None if r_v is None else round(r_v - fig3_ref[c], 6)
                rid = str(h0['cs_run_id'])
                rdate = _run_date_from_id(rid, str(h0['datetime']))
                cells[c] = {
                    'r': r_v, 'p': p_v, 'n': n_v, 'd3': d3,
                    'rid': rid, 'rdate': rdate,
                    'edate': str(h0['datetime'])[:10],
                }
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
<title>NetCoS Interactive Heatmaps — Step 3, Step 7 &amp; IC50 ROC/AUC</title>
<style>
  :root {
    --bg: #f7f9fc; --card: #ffffff; --border: #dce2ec; --text: #1b2430; --muted: #5a677a;
    --accent: #1f4e9c; --accent-soft: #e8f0fe; --ref: #b03a2e; --base: #7c2d12;
  }
  * { box-sizing: border-box; }
  body { margin: 0; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; background: var(--bg); color: var(--text); font-size: 13px; }
  header { background: #142238; color: #fff; padding: 14px 20px; display: flex; flex-wrap: wrap; align-items: baseline; justify-content: space-between; gap: 8px; }
  header h1 { margin: 0; font-size: 17px; font-weight: 600; }
  header p { margin: 0; font-size: 12px; color: #b9c8e0; }
  .tabs { display: flex; flex-wrap: wrap; gap: 6px; padding: 10px 20px 0; background: #fff; border-bottom: 1px solid var(--border); }
  .tab { padding: 8px 13px; border: 1px solid transparent; border-bottom: none; border-radius: 6px 6px 0 0; cursor: pointer; background: transparent; color: var(--muted); font-weight: 600; font-size: 12.5px; }
  .tab:hover { color: var(--accent); background: #f3f6fb; }
  .tab.active { background: var(--bg); color: var(--accent); border-color: var(--border); position: relative; top: 1px; }
  .controls { display: flex; flex-wrap: wrap; align-items: center; gap: 10px; padding: 10px 20px; background: var(--bg); border-bottom: 1px solid var(--border); }
  .ctrl-group { display: inline-flex; align-items: center; gap: 5px; background: #fff; border: 1px solid var(--border); border-radius: 6px; padding: 3px 8px; }
  .ctrl-group label { font-size: 12px; color: var(--muted); cursor: pointer; display: inline-flex; align-items: center; gap: 4px; }
  .btn { padding: 4px 10px; border: 1px solid var(--border); background: #fff; border-radius: 5px; cursor: pointer; font-size: 12px; color: var(--text); font-weight: 500; }
  .btn:hover { background: #eef3fb; border-color: var(--accent); }
  .btn.active { background: var(--accent); color: #fff; border-color: var(--accent); }
  input[type="text"] { padding: 5px 9px; border: 1px solid var(--border); border-radius: 5px; font-size: 12px; width: 215px; }
  .hint { font-size: 11.5px; color: var(--muted); margin-left: auto; }
  .wrap { padding: 12px 20px 28px; overflow-x: auto; }
  table { border-collapse: separate; border-spacing: 0; background: #fff; border: 1px solid var(--border); border-radius: 6px; }
  th, td { border-right: 1px solid #e6ebf2; border-bottom: 1px solid #e6ebf2; padding: 5px 8px; text-align: center; white-space: nowrap; }
  thead th { position: sticky; top: 0; background: #f1f4f9; color: #1b2430; font-weight: 600; font-size: 11.5px; cursor: pointer; user-select: none; z-index: 3; }
  thead th:hover { background: #e2eaf6; color: var(--accent); }
  thead th.sorted { background: #dce8fb; color: var(--accent); }
  thead th .arrow { margin-left: 4px; font-size: 10px; }
  thead th:first-child, tbody td:first-child { position: sticky; left: 0; text-align: left; z-index: 2; background: #fff; border-right: 2px solid #cbd5e1; min-width: 245px; font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 11.5px; }
  tbody td:first-child { cursor: help; }
  thead th:first-child { z-index: 4; background: #f1f4f9; }
  tbody tr:hover td:first-child { background: #f5f8ff; text-decoration: underline dotted #64748b; }
  tr.ref-row td { border-bottom: 2px solid #334155; }
  tr.ref-row td:first-child { font-weight: 700; color: var(--ref); background: #fdf2f2; }
  tr.base-row td { border-top: 1px dashed #b45309; border-bottom: 1px dashed #b45309; }
  tr.base-row td:first-child { font-weight: 700; color: var(--base); background: #fff7ed; }
  .badge { display: inline-block; font-family: system-ui, sans-serif; font-size: 9.5px; font-weight: 700; padding: 1px 5px; border-radius: 3px; margin-left: 6px; vertical-align: middle; }
  .badge-ref { background: #fde2e1; color: #922b21; }
  .badge-base { background: #ffedd5; color: #9a3412; border: 1px solid #fdba74; }
  .badge-pick { background: #dbeafe; color: #1e40af; }
  .badge-top { background: #dcfce7; color: #166534; }
  .badge-deg { background: #f1f5f9; color: #475569; }
  .badge-mith { background: #ede9fe; color: #5b21b6; }
  td.cell-hit10 { outline: 2px solid #dc2626; outline-offset: -2px; font-weight: 700; }
  td.cell-na { background: #f1f5f9 !important; color: #94a3b8 !important; }
  td.cell-refband { background: #eceff1 !important; color: #922b21 !important; font-weight: 700; }
  td.cell-baseband { background: #fff7ed !important; color: #9a3412 !important; font-weight: 700; }
  td.cell-dim { opacity: 0.52; font-style: italic; }
  #tooltip { position: fixed; pointer-events: none; display: none; background: rgba(20, 34, 56, 0.97); color: #fff; padding: 9px 12px; border-radius: 6px; font-size: 11.5px; line-height: 1.5; z-index: 99; box-shadow: 0 4px 18px rgba(0,0,0,0.28); max-width: 460px; }
  .subhdr { font-size: 10px; font-weight: 500; color: var(--muted); display: block; }
  .legend-bar { font-size: 11.5px; color: var(--muted); padding: 4px 20px 8px; }
  .legacy-banner { background: #fffbeb; color: #92400e; border: 1px solid #f59e0b; border-left: 4px solid #d97706; border-radius: 6px; padding: 8px 12px; margin-top: 4px; font-size: 12px; line-height: 1.45; }
  .filter-panels { display: grid; grid-template-columns: repeat(auto-fit, minmax(340px, 1fr)); gap: 10px; padding: 8px 20px 6px; background: var(--bg); border-bottom: 1px solid var(--border); }
  .fpanel { background: #fff; border: 1px solid var(--border); border-radius: 6px; padding: 7px 10px; }
  .fpanel-hdr { display: flex; flex-wrap: wrap; align-items: center; gap: 6px; margin-bottom: 6px; }
  .fpanel-title { font-size: 11.5px; font-weight: 700; color: var(--text); letter-spacing: 0.01em; }
  .fpanel-title .fcount { color: var(--accent); font-weight: 700; }
  .fpanel-presets { display: inline-flex; flex-wrap: wrap; gap: 4px; margin-left: auto; }
  .pbtn { padding: 2px 7px; border: 1px solid var(--border); background: #f8fafc; border-radius: 4px; cursor: pointer; font-size: 10.5px; color: var(--muted); font-weight: 600; }
  .pbtn:hover { background: #eef3fb; color: var(--accent); border-color: var(--accent); }
  .fpanel-pills { display: flex; flex-wrap: wrap; gap: 5px; }
  .fpill { display: inline-flex; align-items: center; gap: 4px; padding: 3px 8px; border: 1px solid #cbd5e1; border-radius: 999px; background: #f8fafc; color: #64748b; cursor: pointer; font-size: 11px; font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; user-select: none; transition: background 0.1s, border-color 0.1s, color 0.1s; }
  .fpill:hover { border-color: var(--accent); color: var(--text); }
  .fpill .pcnt { font-family: system-ui, sans-serif; font-size: 10px; opacity: 0.85; }
  .fpill.on { background: #e8f0fe; border-color: #1f4e9c; color: #142238; font-weight: 600; }
  .fpill.on.fam-MITHrIL { background: #ede9fe; border-color: #6d28d9; color: #4c1d95; }
  .fpill.on.fam-DEG { background: #e2e8f0; border-color: #475569; color: #0f172a; }
  .fpill.on.fam-REF { background: #fde2e1; border-color: #b03a2e; color: #7f1d1d; }
  .fpill.on.fam-BASELINE { background: #ffedd5; border-color: #c2410c; color: #7c2d12; }
  .fpanel-note { font-size: 10px; color: #94a3b8; margin-top: 4px; }
  .meta-strip { margin-top: 6px; padding: 8px 12px; background: #f8fafc; border: 1px solid #cbd5e1; border-left: 3px solid var(--accent); border-radius: 6px; font-size: 11.5px; color: var(--text); }
  .meta-strip-hdr { font-weight: 700; margin-bottom: 4px; display: flex; flex-wrap: wrap; align-items: baseline; gap: 8px; }
  .meta-strip-takehome { font-weight: 400; color: var(--muted); font-size: 11px; }
  .meta-chips { display: flex; flex-wrap: wrap; gap: 6px; }
  .meta-chip { background: #fff; border: 1px solid #dbe4f0; border-radius: 4px; padding: 2px 7px; font-size: 11px; }
  .meta-chip b { color: var(--accent); }
</style>
</head>
<body>
<header>
  <h1>NetCoS Interactive Sortable Heatmaps</h1>
  <p>Click any column header to sort best-on-top (click again to reverse) &bull; Hover cells for exact stats &amp; CIs</p>
</header>

<div class="tabs" id="tabs">
  <button class="tab active" data-tab="s7">Step 7: TCGA IC50 (&rho;, &Delta;&rho; &amp; AUC)</button>
  <button class="tab" data-tab="s3_au" id="tab-s3-au">Step 3: Case-Study Approved Drugs AUCs</button>
  <button class="tab" data-tab="s3_pau">Step 3: Early-Recall pAUROC</button>
  <button class="tab" data-tab="s3_pos_sh" id="tab-pos-sh">Step 3: Positive Drugs — Shared</button>
  <button class="tab" data-tab="s3_pos_fu" id="tab-pos-fu">Step 3: Positive Drugs — Full</button>
  <button class="tab" data-tab="s9_reg">Step 9: TCGA IC50 Regression</button>
  <button class="tab" data-tab="s9_s3">Step 9 &rarr; Case Studies (Frozen Transfer)</button>
  <button class="tab" data-tab="grid">Exploratory Grid Search (Legacy)</button>
</div>

<div class="controls" id="controls"></div>
<div class="filter-panels" id="filter-panels"></div>
<div class="legend-bar" id="legend-bar"></div>
<div class="wrap" id="table-wrap"></div>
<div id="tooltip"></div>

<script>
const DATA = __DATA_JSON__;

// Populate dynamic tab counts from loaded data.
document.getElementById('tab-pos-sh').textContent =
  `Step 3: Positive Drugs — Shared (${DATA.step3_pos.shared.drugs.length})`;
document.getElementById('tab-pos-fu').textContent =
  `Step 3: Positive Drugs — Full (${DATA.step3_pos.full.drugs.length})`;

const state = {
  tab: 's7',
  search: '',
  s7_mode: 'r',        // 'r', 'd', or 'b10'
  s7_lmdis: false,
  s7_pin_ref: true,
  t3_mode: 'b10',      // 'b10', 'bmed', 'db10', 'a'
  t3_lmdis: false,
  t3_pin_ref: true,
  s3_univ: 'shared',   // shared, full
  s3_pin_base: true,
  g_lmdis: 'ALL',      // ALL, TRUE, FALSE
  g_iccoll: 'ALL',     // ALL, median, best
  g_icscope: 'ALL',    // ALL, matched, all_lines
  g_pin_ref: true,
  s9_pset: 'primary',  // primary, binchen2017
  s9_fset: 'ALL',      // ALL, core4, mith3
  s9_pin_base: true,
  s9_s3_univ: 'shared', // shared, full
  s9_s3_tset: 'ALL',    // ALL, primary, binchen2017
  // Per-tab-group multi-select filters: null = all selected; Set<string> = explicit subset.
  filters: {
    s7: { reps: null, colls: null },
    t3: { reps: null, colls: null },
    s3: { reps: null, colls: null },
    grid: { reps: null, colls: null },
  },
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
function fmtF(v, d=3) {
  return (v == null || Number.isNaN(v)) ? '—' : Number(v).toFixed(d);
}
function fmtCI(lo, hi, d=3) {
  if (lo == null || hi == null) return '';
  return ` [${Number(lo).toFixed(d)}, ${Number(hi).toFixed(d)}]`;
}
function sigStars(p) {
  if (p == null) return '';
  return p < 0.01 ? '**' : (p < 0.05 ? '*' : '');
}

const REP_DESC = {
  BinChen2017_published: 'Published Chen et al. (2017, Nat. Commun.) sRGES scores from lincs_cancer_sRGES.csv (authors\' data bundle) — loaded verbatim, not recomputed.',
  DEG__binchen_r: 'Differential expression (DEG) per-instance CS using Chen 2017 R integer-index offset assignment (binchen_r).',
  DEG: 'Differential expression (DEG) connectivity score (1-based bin_chen).',
  DEG_LM: 'Differential expression (DEG) restricted to the 978 LINCS landmark genes at the CS stage (distinct from DEG on TSR profiles).',
  DEG_sig: 'Significant-DEG disease signature (adj.p.value <= 0.05) scored against LINCS L1000 profiles (distinct from DEG on non-cancer case studies).',
  mith: 'MITHrIL network-propagated gene perturbations across all pathway network nodes.',
  mith_LM: 'MITHrIL network-propagated gene perturbations restricted to the LINCS landmark nodes.',
  mith_pw: 'MITHrIL pathway-level accumulator scores across all Reactome + KEGG pathways.',
  mith_pw_filt: 'MITHrIL pathway-level accumulator scores after removing global/overview and >300-node pathways.',
  mith_sig: 'MITHrIL full-network perturbations filtered on both disease and drug sides to significant disease DEGs (adj.p.value <= 0.05).',
  mith_LMdisease: 'MITHrIL node perturbations propagated from a landmark-restricted disease signature.',
  mith_LM_LMdisease: 'MITHrIL landmark-node perturbations propagated from a landmark-restricted disease signature.',
  mith_pw_LMdisease: 'MITHrIL pathway perturbations propagated from a landmark-restricted disease signature.',
  baseline_depth: 'Trivial LINCS profiling-depth baseline (ranks drugs solely by number of LINCS instances or cell lines; no biological signature).',
  baseline_n_instances_64lines: 'Trivial LINCS profiling-depth baseline: number of LINCS instances per drug across the 64 weighted cell lines (no expression data).',
  baseline_n_instances_matched_line: 'Trivial LINCS profiling-depth baseline: number of LINCS instances per drug in the matched cancer cell line (no expression data).',
};
const COLL_DESC = {
  sRGES_published: 'Published Chen 2017 cell-line-weighted sRGES (lincs_cancer_sRGES.csv).',
  wsRGES: 'Disease-similarity-weighted sRGES across LINCS cell lines with corrected dose/time offsets.',
  sRGES: 'Unweighted sRGES across all LINCS cell lines (equal weight = 1) with corrected dose/time offsets.',
  sRGES_all: 'Unweighted sRGES across all LINCS cell lines (equal weight = 1) with corrected dose/time offsets.',
  topline_wsRGES: 'Similarity-weighted sRGES restricted to cell lines above the median random correlation cutoff.',
  topline_sRGES: 'Unweighted sRGES restricted to cell lines above the median random correlation cutoff.',
  sRGES_MBL: 'Matched Best Line sRGES (MCF7 for BRCA/LumA, HEPG2 for LIHC, HT29 for COAD, NEU for ALS), with dose/time offsets estimated on that line.',
  sRGES_MBL_71off: 'Matched Best Line sRGES using dose/time offsets estimated across all 71 LINCS cell lines.',
  best_MBL: 'Most negative (strongest reversal) single-instance CS on the Matched Best Line (no sRGES offset adjustment).',
  best_all: 'Most negative (strongest reversal) single-instance CS across all LINCS cell lines.',
  wsRGES_chen2017w: 'Weighted sRGES using Chen 2017 published TCGA cell-line correlation weights with corrected offsets.',
  TSR: 'Transcriptome Signature Reversion: drug signatures collapsed via LMM before computing CS (consensus profiles; no dose/time offsets).',
  n_instances: 'LINCS profiling depth (instance count per drug); higher count = better predicted rank.',
  n_instances_64lines: 'Number of LINCS instances per drug across the 64 weighted cell lines.',
  n_instances_71lines: 'Number of LINCS instances per drug across all 71 LINCS cell lines.',
  n_cell_lines: 'Number of distinct LINCS cell lines profiling each drug.',
};

function escHtml(s) {
  return String(s ?? '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;')
    .replace(/'/g, '&#39;');
}
function escAttr(s) { return escHtml(s); }
function escJsAttr(s) {
  return String(s ?? '')
    .replace(/\\/g, '\\\\')
    .replace(/'/g, "\\'")
    .replace(/\r/g, '\\r')
    .replace(/\n/g, '\\n')
    .replace(/&/g, '&amp;')
    .replace(/"/g, '&quot;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;');
}

let _tips = [];
let _pillTips = [];
function regTip(html) {
  const idx = _tips.length;
  _tips.push(html);
  return idx;
}
function showTipIdx(e, idx) {
  showTip(e, _tips[idx] || '');
}
function regPillTip(html) {
  const idx = _pillTips.length;
  _pillTips.push(html);
  return idx;
}
function showPillTipIdx(e, idx) {
  showTip(e, _pillTips[idx] || '');
}

function modelTip(label, rep, coll, extra) {
  let parts = [`<b>${escHtml(label)}</b>`];
  if (REP_DESC[rep]) parts.push(`<b>Representation:</b> ${escHtml(REP_DESC[rep])}`);
  if (COLL_DESC[coll]) parts.push(`<b>Summarization:</b> ${escHtml(COLL_DESC[coll])}`);
  if (extra) parts.push(`<b>Note:</b> ${escHtml(extra)}`);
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
  const r = tt.getBoundingClientRect();
  if (x + r.width > window.innerWidth - 10) x = e.clientX - r.width - pad;
  if (y + r.height > window.innerHeight - 10) y = e.clientY - r.height - pad;
  tt.style.left = Math.max(8, x) + 'px';
  tt.style.top = Math.max(8, y) + 'px';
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

function cmpVals(a, b, dir) {
  const an = (a === null || a === undefined || Number.isNaN(a));
  const bn = (b === null || b === undefined || Number.isNaN(b));
  if (an && bn) return 0;
  if (an) return 1;
  if (bn) return -1;
  return dir === 'desc' ? (b - a) : (a - b);
}

function famBadgeHtml(fam) {
  if (fam === 'BASELINE') return '<span class="badge badge-base">BASELINE</span>';
  if (fam === 'REF') return '<span class="badge badge-ref">REF</span>';
  if (fam === 'DEG') return '<span class="badge badge-deg">DEG</span>';
  return '<span class="badge badge-mith">MITHrIL</span>';
}

function tabGroup(tab) {
  if (tab === 's7') return 's7';
  if (tab === 't3_auc') return 't3';
  if (tab === 'grid') return 'grid';
  return 's3';
}

function getTabRowsForFacets() {
  if (state.tab === 's7') {
    return DATA.step7.rows.filter(r => !r.is_lmdis || state.s7_lmdis);
  }
  if (state.tab === 't3_auc') {
    return DATA.task3_auc.rows.filter(r => !r.is_lmdis || state.t3_lmdis);
  }
  if (state.tab === 'grid') {
    return DATA.grid.rows.filter(r => {
      if (r.is_ref) return true;
      if (state.g_lmdis === 'TRUE' && !r.lm_dis) return false;
      if (state.g_lmdis === 'FALSE' && r.lm_dis) return false;
      if (state.g_iccoll !== 'ALL' && r.ic50_coll !== state.g_iccoll) return false;
      if (state.g_icscope !== 'ALL' && r.ic50_scope !== state.g_icscope) return false;
      return true;
    });
  }
  if (state.tab === 's3_pos_sh') return DATA.step3_pos.shared.rows;
  if (state.tab === 's3_pos_fu') return DATA.step3_pos.full.rows;
  return DATA.step3_summary[state.s3_univ];
}

function rowRep(r) { return r.config !== undefined ? r.config : r.rep; }
function rowColl(r) { return r.collapse !== undefined ? r.collapse : (r.summ !== undefined ? r.summ : r.coll); }

function computeFacets(rows) {
  const repOrder = [], repCounts = {}, repFam = {};
  const collOrder = [], collCounts = {}, collCore = {};
  for (const r of rows) {
    const rep = rowRep(r);
    const coll = rowColl(r);
    if (!(rep in repCounts)) {
      repOrder.push(rep);
      repCounts[rep] = 0;
      repFam[rep] = r.family || 'MITHrIL';
    }
    repCounts[rep] += 1;
    if (!(coll in collCounts)) {
      collOrder.push(coll);
      collCounts[coll] = 0;
      collCore[coll] = !!r.is_core;
    }
    collCounts[coll] += 1;
    if (r.is_core) collCore[coll] = true;
  }
  return { repOrder, repCounts, repFam, collOrder, collCounts, collCore };
}

function activeSet(grp, kind, allItems) {
  const cur = state.filters[grp][kind];
  if (cur === null) return new Set(allItems);
  const out = new Set();
  for (const x of allItems) {
    if (cur.has(x)) out.add(x);
  }
  return out;
}

function toggleFacet(kind, val) {
  const grp = tabGroup(state.tab);
  const rows = getTabRowsForFacets();
  const f = computeFacets(rows);
  const allItems = kind === 'reps' ? f.repOrder : f.collOrder;
  const sel = activeSet(grp, kind, allItems);
  if (sel.has(val)) sel.delete(val);
  else sel.add(val);
  state.filters[grp][kind] = (sel.size === allItems.length) ? null : sel;
  render();
}

function isolateFacet(kind, val) {
  const grp = tabGroup(state.tab);
  state.filters[grp][kind] = new Set([val]);
  render();
}

function setRepPreset(mode) {
  const grp = tabGroup(state.tab);
  const rows = getTabRowsForFacets();
  const f = computeFacets(rows);
  if (mode === 'ALL') {
    state.filters[grp].reps = null;
  } else if (mode === 'NONE') {
    state.filters[grp].reps = new Set();
  } else {
    const sel = new Set();
    for (const rep of f.repOrder) {
      if (f.repFam[rep] === mode) sel.add(rep);
    }
    state.filters[grp].reps = sel;
  }
  render();
}

function setCollPreset(mode) {
  const grp = tabGroup(state.tab);
  const rows = getTabRowsForFacets();
  const f = computeFacets(rows);
  if (mode === 'ALL') {
    state.filters[grp].colls = null;
  } else if (mode === 'NONE') {
    state.filters[grp].colls = new Set();
  } else if (mode === 'CORE') {
    const sel = new Set();
    for (const coll of f.collOrder) {
      if (f.collCore[coll]) sel.add(coll);
    }
    state.filters[grp].colls = sel;
  }
  render();
}

function resetCurrentTab() {
  const grp = tabGroup(state.tab);
  state.filters[grp].reps = null;
  state.filters[grp].colls = null;
  if (grp === 'grid') {
    state.g_lmdis = 'ALL';
    state.g_iccoll = 'ALL';
    state.g_icscope = 'ALL';
  }
  state.sortCol = null;
  state.search = '';
  render();
}

function passesFacets(r, grp) {
  const fObj = state.filters[grp];
  if (fObj.reps !== null && !fObj.reps.has(rowRep(r))) return false;
  if (fObj.colls !== null && !fObj.colls.has(rowColl(r))) return false;
  return true;
}

function renderFilterPanels() {
  _pillTips = [];
  const fp = document.getElementById('filter-panels');
  if (state.tab === 's9_reg' || state.tab === 's9_s3') {
    fp.innerHTML = '';
    fp.style.display = 'none';
    return;
  }
  fp.style.display = '';
  const grp = tabGroup(state.tab);
  const rows = getTabRowsForFacets();
  const f = computeFacets(rows);
  const selReps = activeSet(grp, 'reps', f.repOrder);
  const selColls = activeSet(grp, 'colls', f.collOrder);

  const hasBase = f.repOrder.some(rep => f.repFam[rep] === 'BASELINE');
  const hasRef = f.repOrder.some(rep => f.repFam[rep] === 'REF');
  const hasCore = (grp === 's7' || grp === 't3') && f.collOrder.some(c => f.collCore[c]);

  let repPresets = `<button class="pbtn" onclick="setRepPreset('ALL')">All</button>`
    + `<button class="pbtn" onclick="setRepPreset('MITHrIL')">MITHrIL</button>`
    + `<button class="pbtn" onclick="setRepPreset('DEG')">DEG</button>`;
  if (hasRef) repPresets += `<button class="pbtn" onclick="setRepPreset('REF')">Ref</button>`;
  if (hasBase) repPresets += `<button class="pbtn" onclick="setRepPreset('BASELINE')">Baselines</button>`;
  repPresets += `<button class="pbtn" onclick="setRepPreset('NONE')">None</button>`;

  let repPills = '';
  for (const rep of f.repOrder) {
    const on = selReps.has(rep);
    const fam = f.repFam[rep] || 'MITHrIL';
    const desc = REP_DESC[rep] || rep;
    const tipIdx = regPillTip(`<b>${escHtml(rep)}</b> (${f.repCounts[rep]} rows)<br>${escHtml(desc)}<br><i>Click to toggle &bull; Double-click to isolate</i>`);
    repPills += `<button type="button" class="fpill ${on ? 'on fam-' + escAttr(fam) : ''}" onclick="toggleFacet('reps','${escJsAttr(rep)}')" ondblclick="isolateFacet('reps','${escJsAttr(rep)}')" onmouseenter="showPillTipIdx(event,${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${escHtml(rep)} <span class="pcnt">(${f.repCounts[rep]})</span></button>`;
  }

  let collPresets = `<button class="pbtn" onclick="setCollPreset('ALL')">All</button>`;
  if (hasCore) collPresets += `<button class="pbtn" onclick="setCollPreset('CORE')">Core</button>`;
  collPresets += `<button class="pbtn" onclick="setCollPreset('NONE')">None</button>`;

  let collPills = '';
  for (const coll of f.collOrder) {
    const on = selColls.has(coll);
    const desc = COLL_DESC[coll] || coll;
    const tipIdx = regPillTip(`<b>${escHtml(coll)}</b> (${f.collCounts[coll]} rows)<br>${escHtml(desc)}<br><i>Click to toggle &bull; Double-click to isolate</i>`);
    collPills += `<button type="button" class="fpill ${on ? 'on' : ''}" onclick="toggleFacet('colls','${escJsAttr(coll)}')" ondblclick="isolateFacet('colls','${escJsAttr(coll)}')" onmouseenter="showPillTipIdx(event,${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${escHtml(coll)} <span class="pcnt">(${f.collCounts[coll]})</span></button>`;
  }

  fp.innerHTML = `<div class="fpanel">
      <div class="fpanel-hdr">
        <span class="fpanel-title">Representations <span class="fcount">(${selReps.size}/${f.repOrder.length})</span></span>
        <div class="fpanel-presets">${repPresets}</div>
      </div>
      <div class="fpanel-pills">${repPills}</div>
      <div class="fpanel-note">Click to toggle &bull; Double-click a pill to isolate &bull; Hover for definition</div>
    </div>
    <div class="fpanel">
      <div class="fpanel-hdr">
        <span class="fpanel-title">Summarizations <span class="fcount">(${selColls.size}/${f.collOrder.length})</span></span>
        <div class="fpanel-presets">${collPresets}</div>
      </div>
      <div class="fpanel-pills">${collPills}</div>
      <div class="fpanel-note">Click to toggle &bull; Double-click a pill to isolate &bull; Hover for definition</div>
    </div>`;
}

function renderControls() {
  const c = document.getElementById('controls');
  const lb = document.getElementById('legend-bar');
  let html = '';
  lb.innerHTML = '';

  if (state.tab === 's7') {
    html += `<div class="ctrl-group">
      <button class="btn ${state.s7_mode==='r'?'active':''}" onclick="state.s7_mode='r';render()">Spearman &rho;</button>
      <button class="btn ${state.s7_mode==='d'?'active':''}" onclick="state.s7_mode='d';render()">&Delta;&rho; vs Bin Chen (paired)</button>
      <button class="btn ${state.s7_mode==='b10'?'active':''}" onclick="state.s7_mode='b10';render()">IC50 &le; 10 &mu;M AUC</button>
    </div>`;
    html += `<div class="ctrl-group">
      <label><input type="checkbox" ${state.s7_lmdis?'checked':''} onchange="state.s7_lmdis=this.checked;render()"> Include LMdisease</label>
    </div>`;
    html += `<div class="ctrl-group">
      <label><input type="checkbox" ${state.s7_pin_ref?'checked':''} onchange="state.s7_pin_ref=this.checked;render()"> Pin ref &amp; baselines at top</label>
    </div>`;
    if (state.s7_mode === 'd') {
      lb.textContent = 'Paired Δρ vs published Chen 2017 sRGES (delta_r_vs_binchen, computed on the exact n_shared_binchen drugs shared between each model and Chen 2017; bootstrap 95% CI in tooltip). Positive = model beats Chen 2017 on the same shared drugs. LMdisease rows from step7d have no paired Δρ (—).';
    } else if (state.s7_mode === 'b10') {
      const mc = DATA.step7.meta_corr || {};
      const chips = DATA.step7.panels.map(p => {
        const e = mc[p.id];
        const v = (e && e.rho != null) ? `&rho; = ${e.rho.toFixed(3)} (n=${e.n})` : '&mdash;';
        return `<span class="meta-chip">${escHtml(p.label)}: <b>${v}</b></span>`;
      }).join('');
      lb.innerHTML = `<div class="meta-strip">
        <div class="meta-strip-hdr">Meta-correlation vs Step 7 &rho; <span class="meta-strip-takehome">&mdash; Switching from Spearman &rho; to IC50 &le; 10 &mu;M AUC preserves nearly the same model ranking across all 7 TCGA panels.</span></div>
        <div class="meta-chips">${chips}</div>
      </div>`;
    } else {
      lb.textContent = 'Stars: * p < 0.05, ** p < 0.01 (Spearman rank correlation against drug IC50; 95% CI and IC50 <= 10 µM AUC in tooltip). Toggle "Include LMdisease" to view landmark-disease MITHrIL models from step7d.';
    }
  } else if (state.tab === 't3_auc') {
    html += `<div class="ctrl-group">
      <button class="btn ${state.t3_mode==='b10'?'active':''}" onclick="state.t3_mode='b10';render()">B1: ROC AUC (10 &mu;M)</button>
      <button class="btn ${state.t3_mode==='bmed'?'active':''}" onclick="state.t3_mode='bmed';render()">B2: ROC AUC (median)</button>
      <button class="btn ${state.t3_mode==='db10'?'active':''}" onclick="state.t3_mode='db10';render()">&Delta;AUC vs baseline (10 &mu;M)</button>
      <button class="btn ${state.t3_mode==='a'?'active':''}" onclick="state.t3_mode='a';render()">Formulation A: AUC<sub>A</sub></button>
    </div>`;
    html += `<div class="ctrl-group">
      <label><input type="checkbox" ${state.t3_lmdis?'checked':''} onchange="state.t3_lmdis=this.checked;render()"> Include LMdisease</label>
    </div>`;
    html += `<div class="ctrl-group">
      <label><input type="checkbox" ${state.t3_pin_ref?'checked':''} onchange="state.t3_pin_ref=this.checked;render()"> Pin ref &amp; baselines</label>
    </div>`;
    if (state.t3_mode === 'a') {
      lb.innerHTML = 'Formulation A: drug active class = CS &lt; 0, ranked by &minus;IC50. Dimmed cells marked <b>&dagger;</b> have minority class &lt; 10 (<code>low_minority_class</code>); <code>1 cls</code> = single class.';
    } else if (state.t3_mode === 'db10') {
      const nDb = DATA.task3_auc.meta ? DATA.task3_auc.meta.n_db10_cells : '';
      lb.textContent = `ΔAUC vs matched n_instances baseline at IC50 <= 10 µM (paired bootstrap 95% CI in tooltip; positive = model beats profiling-depth baseline). The baseline row displays the full-panel baseline AUC as reference while each model's ΔAUC is paired on the drugs shared between that model and its matched baseline. ΔAUC is computed for the core model grid (${nDb} cells; non-core collapses, binchen_r, and LMdisease rows show —).`;
    } else {
      lb.textContent = 'Formulation B: drug active class = IC50 <= cutoff (10 µM or panel median), ranked by −CS. Baselines rank solely by LINCS instance count (n_instances).';
    }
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
      <label><input type="checkbox" ${state.g_pin_ref?'checked':''} onchange="state.g_pin_ref=this.checked;render()"> Pin Fig. 3/4 refs</label>
    </div>`;
    lb.innerHTML = '<div class="legacy-banner"><strong>Exploratory Grid Search (legacy rank convention; superseded by Step 7)</strong> &mdash; These May/Nov 2026 grid-search runs pre-date the current 1-based rank convention and are retained for exploratory comparison only; use the <em>Step 7</em> and <em>TCGA IC50 ROC/AUC</em> tabs for current results.</div>';
  } else if (state.tab === 's9_reg') {
    html += `<div class="ctrl-group">
      <button class="btn ${state.s9_pset==='primary'?'active':''}" onclick="state.s9_pset='primary';render()">Primary 3-Cancer (n=291)</button>
      <button class="btn ${state.s9_pset==='binchen2017'?'active':''}" onclick="state.s9_pset='binchen2017';render()">Bin Chen 2017 Ref (n=234)</button>
    </div>`;
    html += `<div class="ctrl-group">
      <button class="btn ${state.s9_fset==='ALL'?'active':''}" onclick="state.s9_fset='ALL';render()">All feature sets</button>
      <button class="btn ${state.s9_fset==='core4'?'active':''}" onclick="state.s9_fset='core4';render()">core4 (mith+pw_filt+sig+DEG)</button>
      <button class="btn ${state.s9_fset==='mith3'?'active':''}" onclick="state.s9_fset='mith3';render()">mith3 (MITHrIL-only)</button>
    </div>`;
    html += `<div class="ctrl-group">
      <label><input type="checkbox" ${state.s9_pin_base?'checked':''} onchange="state.s9_pin_base=this.checked;render()"> Pin single baselines at top</label>
    </div>`;
    const cRows = (DATA.step9 && DATA.step9.confounds[state.s9_pset]) || [];
    const chips = cRows.map(cr => {
      const drStr = cr.dr === 0 ? 'ref' : `&Delta;&rho;=${cr.dr>=0?'+':''}${cr.dr.toFixed(3)} [${cr.dlo.toFixed(3)}, ${cr.dhi.toFixed(3)}]`;
      return `<span class="meta-chip">${escHtml(cr.model)}: <b>&rho;=${cr.r.toFixed(3)}</b> (R&sup2;=${cr.r2.toFixed(3)}, ${drStr})</span>`;
    }).join('');
    lb.innerHTML = `<div class="meta-strip">
      <div class="meta-strip-hdr">Incremental Confound Control (annotated drugs, pooled drug-grouped 5-fold OOF) <span class="meta-strip-takehome">&mdash; Positive-weight regressions (Pos_*) enforce w &ge; 0 to preserve the biological reversal sign; red weights flag negative sign-flips in unconstrained models.</span></div>
      <div class="meta-chips">${chips}</div>
    </div>`;
  } else if (state.tab === 's9_s3') {
    html += `<div class="ctrl-group">
      <button class="btn ${state.s9_s3_univ==='shared'?'active':''}" onclick="state.s9_s3_univ='shared';render()">Shared universe</button>
      <button class="btn ${state.s9_s3_univ==='full'?'active':''}" onclick="state.s9_s3_univ='full';render()">Full universe</button>
    </div>`;
    html += `<div class="ctrl-group">
      <button class="btn ${state.s9_s3_tset==='ALL'?'active':''}" onclick="state.s9_s3_tset='ALL';render()">All TCGA train sets</button>
      <button class="btn ${state.s9_s3_tset==='primary'?'active':''}" onclick="state.s9_s3_tset='primary';render()">Primary TCGA weights</button>
      <button class="btn ${state.s9_s3_tset==='binchen2017'?'active':''}" onclick="state.s9_s3_tset='binchen2017';render()">Bin Chen 2017 weights</button>
    </div>`;
    lb.textContent = 'Frozen cross-domain transfer: weights fit on the 3-cancer TCGA IC50 sets are applied without refitting to Asthma, IPF, and ALS wsRGES scores. Reference single models (mith|wsRGES = 0.766 shared) are pinned at top.';
  } else {
    const mSh = DATA.step3_meta.shared;
    const mFu = DATA.step3_meta.full;
    if (state.tab === 's3_au' || state.tab === 's3_pau') {
      html += `<div class="ctrl-group">
        <button class="btn ${state.s3_univ==='shared'?'active':''}" onclick="state.s3_univ='shared';render()">Shared (${mSh.n_positives} pos, ${mSh.n_variants} variants)</button>
        <button class="btn ${state.s3_univ==='full'?'active':''}" onclick="state.s3_univ='full';render()">Full (${mFu.n_positives} pos, ${mFu.n_variants} variants)</button>
      </div>`;
    }
    html += `<div class="ctrl-group">
      <label><input type="checkbox" ${state.s3_pin_base?'checked':''} onchange="state.s3_pin_base=this.checked;render()"> Pin depth baselines at top</label>
    </div>`;
    if (state.tab === 's3_au') {
      lb.textContent = 'Unified Step 3 table: all representations × collapses plus trivial LINCS profiling-depth baselines (BASELINE rows). Depth LR p = nested logistic regression likelihood-ratio test adding −score on top of log(1 + n_instances_71lines).';
    }
  }
  html += `<input type="text" id="searchBox" placeholder="Filter models (e.g. DEG_sig, mith_sig, TSR, baseline)..." value="${escAttr(state.search)}" oninput="state.search=this.value;renderTable()" />`;
  html += `<button class="btn" onclick="resetCurrentTab()">Reset</button>`;
  html += `<span class="hint">Click any column header to sort</span>`;
  c.innerHTML = html;
  renderFilterPanels();
}

const SINGLE_LINE_COLLS = new Set(['sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL']);
const HUH7_PANELS = new Set(['LIHC__HUH7__SD8', 'LIHC__HUH7__ChEMBL37']);

function emptyTcgaCellHtml(r, p) {
  if (SINGLE_LINE_COLLS.has(r.collapse) && HUH7_PANELS.has(p.id)) {
    const ha = (DATA.step7 && DATA.step7.huh7_audit) || { n_drugs: 129, sd8_ov: 1, ch37_ov: 4 };
    const tipIdx = regTip(
      `<b>${escHtml(r.label)}</b><br>${escHtml(p.label)}<br>`
      + `Not enough data: HUH7 has only ${ha.n_drugs} LINCS drugs, giving n = ${ha.sd8_ov} (SD8) / n = ${ha.ch37_ov} (ChEMBL 37) IC50 overlap (&lt; 5 minimum); single-line LIHC is evaluated on HEPG2 instead.`
    );
    return `<td class="cell-na cell-dim" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">n&lt;5</td>`;
  }
  const tipIdx = regTip(`<b>${escHtml(r.label)}</b><br>${escHtml(p.label)}<br>Not evaluated / not applicable on this panel.`);
  return `<td class="cell-na" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">—</td>`;
}

function renderStep7() {
  const { panels, rows } = DATA.step7;
  const q = state.search.trim().toLowerCase();
  let filtered = rows.filter(r => {
    if (r.is_lmdis && !state.s7_lmdis) return false;
    if (!passesFacets(r, 's7')) return false;
    if (q && !r.label.toLowerCase().includes(q) && !((r.is_ref || r.is_baseline) && state.s7_pin_ref)) return false;
    return true;
  });

  const refRows = state.s7_pin_ref ? filtered.filter(r => r.is_ref || r.is_baseline) : [];
  let bodyRows = state.s7_pin_ref ? filtered.filter(r => !r.is_ref && !r.is_baseline) : filtered.slice();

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
    html += `<th class="${isS?'sorted':''}" onclick="setSort('${escJsAttr(p.id)}','desc')">${escHtml(parts[0])}<span class="subhdr">${escHtml(parts[1]||'')}</span>${isS?`<span class="arrow">${state.sortDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  }
  html += `</tr></thead><tbody>`;

  for (const r of allRows) {
    const rowCls = r.is_ref ? 'ref-row' : (r.is_baseline ? 'base-row' : '');
    const badge = r.is_baseline
      ? '<span class="badge badge-base">BASELINE</span>'
      : (r.tag ? `<span class="badge ${r.is_ref?'badge-ref':(r.tag==='STEP3 PICK'?'badge-pick':'badge-top')}">${escHtml(r.tag)}</span>` : '');
    const extra = r.is_baseline ? 'Trivial LINCS profiling-depth baseline (no expression data; higher instance count = stronger predicted score).' : (r.tag === 'STEP3 PICK' ? 'Pre-specified Step 3 shared-universe selection highlight.' : (r.tag === 'STEP3 TOP AU' ? 'Top shared-universe per-disease AUROC in Step 3.' : (r.is_lmdis ? 'Landmark-disease MITHrIL model from step7d (drug_class=all).' : '')));
    const mtipIdx = regTip(modelTip(r.label, r.config, r.collapse, extra));
    html += `<tr class="${rowCls}"><td onmouseenter="showTipIdx(event, ${mtipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${escHtml(r.label)}${badge}</td>`;
    for (const p of panels) {
      const cell = r.cells[p.id];
      if (!cell || cell.r === null) {
        html += emptyTcgaCellHtml(r, p);
        continue;
      }
      let refLine = '';
      if (!r.is_ref && cell.d != null) {
        const sgn = cell.d >= 0 ? '+' : '';
        const ciStr = (cell.d_lo != null && cell.d_hi != null) ? ` [95% CI ${fmtF(cell.d_lo, 3)}, ${fmtF(cell.d_hi, 3)}]` : '';
        refLine = `<br><b>&Delta;&rho; (paired, n=${cell.n_sh}):</b> ${sgn}${cell.d.toFixed(3)}${ciStr}`
          + `<br><b>Bin Chen &rho; on same shared drugs:</b> ${fmtF(cell.bc_sh, 3)} (n = ${cell.n_sh})`;
      } else if (!r.is_ref && r.is_lmdis) {
        refLine = `<br><b>&Delta;&rho; vs Bin Chen:</b> not computed for LMdisease (step7d)`;
      }
      const rCi = fmtCI(cell.r_lo, cell.r_hi, 3);
      const aucLine = cell.b10 != null
        ? `<br><b>IC50 &le; 10 &mu;M AUC:</b> ${fmtF(cell.b10, 3)}${fmtCI(cell.b10_lo, cell.b10_hi, 3)}`
        : '';
      const tipIdx = regTip(`<b>${escHtml(r.label)}</b><br>${escHtml(p.label)}<br><b>Spearman &rho;:</b> ${cell.r.toFixed(3)}${rCi} (p = ${fmtP(cell.p)})${aucLine}<br><b>Number of drugs:</b> n = ${cell.n}${refLine}`);
      if (state.s7_mode === 'b10') {
        if (cell.b10 == null) {
          html += `<td class="cell-na" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">—</td>`;
        } else {
          const st = colorScale(cell.b10, 0.35, 0.85, VIRIDIS);
          html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${cell.b10.toFixed(2)}${sigStars(cell.p10)}</td>`;
        }
      } else if (state.s7_mode === 'd' && r.is_ref) {
        html += `<td class="cell-refband" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${cell.r.toFixed(2)}${sigStars(cell.p)}</td>`;
      } else if (state.s7_mode === 'r') {
        const st = colorScale(cell.r, -0.5, 0.7, RDBU_R);
        html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${cell.r.toFixed(2)}${sigStars(cell.p)}</td>`;
      } else if (cell.d == null) {
        html += `<td class="cell-na" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">—</td>`;
      } else {
        const st = colorScale(cell.d, -0.45, 0.45, BRBG);
        html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${cell.d>=0?'+':''}${cell.d.toFixed(2)}</td>`;
      }
    }
    html += `</tr>`;
  }
  html += `</tbody></table>`;
  document.getElementById('table-wrap').innerHTML = html;
}

function renderTask3Auc() {
  const { panels, rows } = DATA.task3_auc;
  const q = state.search.trim().toLowerCase();
  let filtered = rows.filter(r => {
    if (r.is_lmdis && !state.t3_lmdis) return false;
    if (!passesFacets(r, 't3')) return false;
    if (q && !r.label.toLowerCase().includes(q) && !((r.is_ref || r.is_baseline) && state.t3_pin_ref)) return false;
    return true;
  });

  const pinnedRows = state.t3_pin_ref ? filtered.filter(r => r.is_ref || r.is_baseline) : [];
  let bodyRows = state.t3_pin_ref ? filtered.filter(r => !r.is_ref && !r.is_baseline) : filtered.slice();

  const key = state.t3_mode; // 'b10', 'bmed', 'db10', 'a'
  const activeSort = state.sortCol || 'BRCA_LumA__MCF7__SD8';
  const activeDir = state.sortCol ? state.sortDir : 'desc';

  if (activeSort === '__label') {
    bodyRows.sort((a, b) => activeDir === 'asc' ? a.label.localeCompare(b.label) : b.label.localeCompare(a.label));
  } else {
    bodyRows.sort((a, b) => {
      const ca = a.cells[activeSort], cb = b.cells[activeSort];
      const av = ca ? ca[key] : null;
      const bv = cb ? cb[key] : null;
      return cmpVals(av, bv, activeDir);
    });
  }
  const allRows = [...pinnedRows, ...bodyRows];

  let html = `<table><thead><tr>`;
  html += `<th class="${activeSort==='__label'?'sorted':''}" onclick="setSort('__label','asc')">Model (${allRows.length})${activeSort==='__label'?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  for (const p of panels) {
    const isS = activeSort === p.id;
    const parts = p.label.split(' / ');
    html += `<th class="${isS?'sorted':''}" onclick="setSort('${escJsAttr(p.id)}','desc')">${escHtml(parts[0])}<span class="subhdr">${escHtml(parts[1]||'')}</span>${isS?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  }
  html += `</tr></thead><tbody>`;

  for (const r of allRows) {
    const rowCls = r.is_ref ? 'ref-row' : (r.is_baseline ? 'base-row' : '');
    let badge = '';
    if (r.is_baseline) badge = '<span class="badge badge-base">BASELINE</span>';
    else if (r.is_ref) badge = '<span class="badge badge-ref">REF</span>';
    else {
      badge = famBadgeHtml(r.family);
      if (r.tag) badge += `<span class="badge ${r.tag==='STEP3 PICK'?'badge-pick':'badge-top'}">${escHtml(r.tag)}</span>`;
    }
    const mtipIdx = regTip(modelTip(r.label, r.config, r.collapse, ''));
    html += `<tr class="${rowCls}"><td onmouseenter="showTipIdx(event, ${mtipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${escHtml(r.label)}${badge}</td>`;

    for (const p of panels) {
      const c = r.cells[p.id];
      if (!c) {
        html += emptyTcgaCellHtml(r, p);
        continue;
      }

      // Build comprehensive hover tooltip with every required Task 3 metric.
      let tLines = [
        `<b>${escHtml(r.label)}</b><br>${escHtml(p.label)}`,
        `<b>n_drugs:</b> ${c.n} (${c.n_act10 != null ? c.n_act10 + ' active ≤ 10 µM' : '—'}; panel median IC50 = ${c.med_ic50 != null ? Number(c.med_ic50).toLocaleString('en-US') + ' nM' : '—'})`,
        `<b>ROC AUC (10 µM):</b> ${fmtF(c.b10, 3)}${fmtCI(c.b10_lo, c.b10_hi, 3)} | <b>PR AUC:</b> ${fmtF(c.pr10, 3)}`,
        `<b>ROC AUC (median):</b> ${fmtF(c.bmed, 3)}${fmtCI(c.bmed_lo, c.bmed_hi, 3)} | <b>PR AUC:</b> ${fmtF(c.prmed, 3)}`,
      ];
      if (!r.is_baseline && c.db10 != null) {
        const sgn = c.db10 >= 0 ? '+' : '';
        tLines.push(`<b>&Delta;AUC vs matched baseline (10 µM):</b> ${sgn}${fmtF(c.db10, 3)}${fmtCI(c.db10_lo, c.db10_hi, 3)} (${escHtml(c.db_name || 'baseline')})`);
      }
      if (!r.is_baseline && (c.lr10_daic != null || c.lr10_p != null)) {
        tLines.push(`<b>Nested LR (10 µM):</b> &Delta;AIC = ${fmtF(c.lr10_daic, 2)}, p = ${fmtP(c.lr10_p)}`);
      }
      if (!r.is_baseline) {
        tLines.push(`<b>Repurposing FDR P(IC50 &gt; 10 µM | CS &lt; 0):</b> ${fmtF(c.rfdr10, 3)}`);
        tLines.push(`<b>FDR<sub>A</sub> P(CS &ge; 0 | IC50 &le; 10 µM):</b> ${fmtF(c.fdra10, 3)}`);
        const aNote = c.a_st ? ` (${escHtml(c.a_st)}, n<sub>CS&lt;0</sub>=${c.n_neg}, n<sub>CS&ge;0</sub>=${c.n_pos})` : '';
        tLines.push(`<b>Formulation A AUC<sub>A</sub>:</b> ${fmtF(c.a, 3)}${fmtCI(c.a_lo, c.a_hi, 3)}${aNote}`);
      }
      const tipIdx = regTip(tLines.join('<br>'));

      if (key === 'a') {
        if (r.is_baseline) {
          html += `<td class="cell-na" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">—</td>`;
        } else if (c.a_st === 'single_class' || c.a == null) {
          html += `<td class="cell-na cell-dim" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">1 cls</td>`;
        } else {
          const st = colorScale(c.a, 0.30, 0.85, VIRIDIS);
          const low = c.a_st === 'low_minority_class';
          const cls = low ? 'cell-dim' : '';
          html += `<td class="${cls}" style="background:${st.bg};color:${st.fg}" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${c.a.toFixed(2)}${low ? '&dagger;' : ''}</td>`;
        }
      } else if (key === 'db10') {
        if (r.is_baseline) {
          html += `<td class="cell-baseband" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${fmtF(c.b10, 2)} (ref)</td>`;
        } else if (c.db10 == null) {
          html += `<td class="cell-na" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">—</td>`;
        } else {
          const st = colorScale(c.db10, -0.35, 0.35, BRBG);
          html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${c.db10>=0?'+':''}${c.db10.toFixed(2)}</td>`;
        }
      } else {
        const val = c[key];
        if (val == null) {
          html += `<td class="cell-na" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">—</td>`;
        } else {
          const st = colorScale(val, 0.35, 0.85, VIRIDIS);
          const pVal = key === 'b10' ? c.p10 : c.pmed;
          html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${val.toFixed(2)}${sigStars(pVal)}</td>`;
        }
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
  let filtered = rows0.filter(r => {
    if (!passesFacets(r, 's3')) return false;
    if (q && !r.label.toLowerCase().includes(q)) return false;
    return true;
  });

  const cols = mode === 'au' ? [
    { id: 'au_pd', label: 'per_disease', sub: 'AUROC', dir: 'desc', min: 0.2, max: 0.9, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'au_pp', label: 'per_positive', sub: 'AUROC', dir: 'desc', min: 0.2, max: 0.9, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'au_pr', label: 'pooled_raw', sub: 'AUROC', dir: 'desc', min: 0.2, max: 0.9, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'pau_pd', label: 'pAUROC@10%', sub: 'per_dis', dir: 'desc', min: 0, max: 0.35, stops: YLGNBU, fmt: v=>v.toFixed(3) },
    { id: 'auprc_x_pd', label: 'AUPRC/prev', sub: '× fold', dir: 'desc', min: 0, max: 25, stops: YLGNBU, fmt: v=>v.toFixed(2)+'×' },
    { id: 'dc_lr_p', label: 'Depth LR p', sub: 'low=sig', dir: 'asc', min: 0, max: 1, stops: YLGNBU, inv: true, fmt: v=>fmtP(v) },
    { id: 'au_asthma', label: 'Asthma', sub: 'AUROC', dir: 'desc', min: 0.1, max: 0.95, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'au_ipf', label: 'IPF', sub: 'AUROC', dir: 'desc', min: 0.1, max: 0.95, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'au_als', label: 'ALS', sub: 'AUROC', dir: 'desc', min: 0.1, max: 0.95, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
  ] : [
    { id: 'pau_pd', label: 'per_disease', sub: 'pAUROC@10%', dir: 'desc', min: 0, max: 0.35, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'pau_pp', label: 'per_positive', sub: 'pAUROC@10%', dir: 'desc', min: 0, max: 0.35, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'pau_pr', label: 'pooled_raw', sub: 'pAUROC@10%', dir: 'desc', min: 0, max: 0.25, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'auprc_x_pd', label: 'AUPRC/prev', sub: '× fold', dir: 'desc', min: 0, max: 25, stops: YLGNBU, fmt: v=>v.toFixed(2)+'×' },
    { id: 'pau_asthma', label: 'Asthma', sub: 'pAUROC@10%', dir: 'desc', min: 0, max: 0.5, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'pau_ipf', label: 'IPF', sub: 'pAUROC@10%', dir: 'desc', min: 0, max: 0.5, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'pau_als', label: 'ALS', sub: 'pAUROC@10%', dir: 'desc', min: 0, max: 1.0, stops: VIRIDIS, fmt: v=>v.toFixed(3) },
    { id: 'med_asthma', label: 'Asthma', sub: 'med pct', dir: 'asc', min: 0, max: 100, stops: VIRIDIS, inv: true, fmt: v=>v.toFixed(1) },
    { id: 'med_ipf', label: 'IPF', sub: 'med pct', dir: 'asc', min: 0, max: 100, stops: VIRIDIS, inv: true, fmt: v=>v.toFixed(1) },
    { id: 'med_als', label: 'ALS', sub: 'med pct', dir: 'asc', min: 0, max: 100, stops: VIRIDIS, inv: true, fmt: v=>v.toFixed(1) },
  ];

  const activeSort = state.sortCol || (mode === 'au' ? 'au_pd' : 'pau_pd');
  const activeDir = state.sortCol ? state.sortDir : 'desc';

  const pinRows = state.s3_pin_base ? filtered.filter(r => r.is_baseline) : [];
  let bodyRows = state.s3_pin_base ? filtered.filter(r => !r.is_baseline) : filtered.slice();

  if (activeSort === '__label') {
    bodyRows.sort((a, b) => activeDir === 'asc' ? a.label.localeCompare(b.label) : b.label.localeCompare(a.label));
  } else {
    bodyRows.sort((a, b) => cmpVals(a[activeSort], b[activeSort], activeDir));
  }
  const rows = [...pinRows, ...bodyRows];

  let html = `<table><thead><tr>`;
  html += `<th class="${activeSort==='__label'?'sorted':''}" onclick="setSort('__label','asc')">Variant (${rows.length})${activeSort==='__label'?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  for (const col of cols) {
    const isS = activeSort === col.id;
    html += `<th class="${isS?'sorted':''}" onclick="setSort('${escJsAttr(col.id)}','${escJsAttr(col.dir)}')">${escHtml(col.label)}<span class="subhdr">${escHtml(col.sub)}</span>${isS?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  }
  html += `</tr></thead><tbody>`;

  for (const r of rows) {
    const rowCls = r.is_baseline ? 'base-row' : '';
    const fBadge = famBadgeHtml(r.family);
    const tagBadge = (!r.is_baseline && r.tag) ? `<span class="badge ${r.tag==='STEP3 PICK'?'badge-pick':'badge-top'}">${escHtml(r.tag)}</span>` : '';
    let extra = '';
    if (r.is_baseline) extra = 'Profiling-depth trivial baseline.';
    else if (r.tag === 'STEP3 PICK') extra = `Pre-specified Step 3 selection highlight (${state.s3_univ} universe).`;
    else if (r.tag === 'STEP3 TOP AU') extra = `Highest per-disease AUROC in the ${state.s3_univ} universe.`;
    else if (r.eligible === false) extra = 'Ineligible under positive-coverage filter.';
    const mtipIdx = regTip(modelTip(r.label, r.rep, r.summ, extra));
    html += `<tr class="${rowCls}"><td onmouseenter="showTipIdx(event, ${mtipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${escHtml(r.label)}${fBadge}${tagBadge}</td>`;

    for (const col of cols) {
      const v = r[col.id];
      if (v === null || v === undefined) {
        html += `<td class="cell-na">—</td>`;
        continue;
      }
      let st;
      if (col.id === 'dc_lr_p') {
        const logp = Math.min(4, -Math.log10(Math.max(v, 1e-6)));
        st = colorScale(logp, 0, 3.0, YLGNBU, false);
      } else {
        st = colorScale(v, col.min, col.max, col.stops, !!col.inv);
      }
      let extraLines = [];
      if (col.id === 'au_pd') {
        extraLines.push(`Random-positives p = ${fmtP(r.au_pd_p)}`);
        extraLines.push(`Recall@5% = ${fmtF(r.rec5_pd, 3)}, Recall@10% = ${fmtF(r.rec10_pd, 3)}, Med. pct = ${fmtF(r.med_pd, 1)}%`);
      } else if (col.id === 'pau_pd') {
        extraLines.push(`Random-positives p = ${fmtP(r.pau_pd_p)}, jackknife SE = ${fmtF(r.pau_pd_se, 3)}`);
      } else if (col.id === 'auprc_x_pd') {
        extraLines.push(`Raw AUPRC (per_disease) = ${fmtF(r.auprc_pd, 4)}`);
      } else if (col.id === 'dc_lr_p') {
        extraLines.push(`Nested LR &Delta;AIC (full &minus; null) = ${fmtF(r.dc_daic, 2)}`);
        extraLines.push(`Depth-stratified perm excess AUROC = ${r.dc_perm_ex != null ? (r.dc_perm_ex>=0?'+':'')+r.dc_perm_ex.toFixed(3) : '—'} (p = ${fmtP(r.dc_perm_p)})`);
        extraLines.push(`Spearman &rho;(score, n_instances_71lines) = ${fmtF(r.dc_rho, 3)}`);
      } else if (col.id.endsWith('_asthma')) {
        extraLines.push(`Asthma: AUROC=${fmtF(r.au_asthma, 3)}, pAUROC@10%=${fmtF(r.pau_asthma, 3)}, AUPRC=${fmtF(r.auprc_asthma, 4)} (${fmtF(r.auprcx_asthma, 2)}×)`);
        extraLines.push(`Med. pct=${fmtF(r.med_asthma, 1)}% | n_pos=${r.npos_asthma}, n_neg=${r.nneg_asthma}`);
      } else if (col.id.endsWith('_ipf')) {
        extraLines.push(`IPF: AUROC=${fmtF(r.au_ipf, 3)}, pAUROC@10%=${fmtF(r.pau_ipf, 3)}, AUPRC=${fmtF(r.auprc_ipf, 4)} (${fmtF(r.auprcx_ipf, 2)}×)`);
        extraLines.push(`Med. pct=${fmtF(r.med_ipf, 1)}% | n_pos=${r.npos_ipf}, n_neg=${r.nneg_ipf}`);
      } else if (col.id.endsWith('_als')) {
        extraLines.push(`ALS: AUROC=${fmtF(r.au_als, 3)}, pAUROC@10%=${fmtF(r.pau_als, 3)}, AUPRC=${fmtF(r.auprc_als, 4)} (${fmtF(r.auprcx_als, 2)}×)`);
        extraLines.push(`Med. pct=${fmtF(r.med_als, 1)}% | n_pos=${r.npos_als}, n_neg=${r.nneg_als}`);
      }
      const tipIdx = regTip(`<b>${escHtml(r.label)}</b> (${escHtml(state.s3_univ)})<br>${escHtml(col.label)} ${escHtml(col.sub)}: <b>${escHtml(col.fmt(v))}</b>` + (extraLines.length ? '<br>' + extraLines.join('<br>') : ''));
      html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${escHtml(col.fmt(v))}</td>`;
    }
    html += `</tr>`;
  }
  html += `</tbody></table>`;
  document.getElementById('table-wrap').innerHTML = html;
}

function renderStep3Pos(univ) {
  const { drugs, rows: rows0 } = DATA.step3_pos[univ];
  const q = state.search.trim().toLowerCase();
  let filtered = rows0.filter(r => {
    if (!passesFacets(r, 's3')) return false;
    if (q && !r.label.toLowerCase().includes(q)) return false;
    return true;
  });

  const pinRows = state.s3_pin_base ? filtered.filter(r => r.is_baseline) : [];
  let bodyRows = state.s3_pin_base ? filtered.filter(r => !r.is_baseline) : filtered.slice();

  const activeSort = state.sortCol || 'med_all';
  const activeDir = state.sortCol ? state.sortDir : 'asc';
  if (activeSort === '__label') {
    bodyRows.sort((a, b) => activeDir === 'asc' ? a.label.localeCompare(b.label) : b.label.localeCompare(a.label));
  } else if (activeSort === 'hits10' || activeSort === 'hits25' || activeSort === 'med_all') {
    bodyRows.sort((a, b) => cmpVals(a[activeSort], b[activeSort], activeDir));
  } else {
    bodyRows.sort((a, b) => {
      const av = a.cells[activeSort] ? a.cells[activeSort].pct : null;
      const bv = b.cells[activeSort] ? b.cells[activeSort].pct : null;
      return cmpVals(av, bv, activeDir);
    });
  }
  const rows = [...pinRows, ...bodyRows];

  let html = `<table><thead><tr>`;
  html += `<th class="${activeSort==='__label'?'sorted':''}" onclick="setSort('__label','asc')">Variant (${rows.length})${activeSort==='__label'?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  for (const sc of [
    { id: 'med_all', lbl: 'Med. pct', sub: 'low=best', dir: 'asc' },
    { id: 'hits10', lbl: '≤10%', sub: 'hits', dir: 'desc' },
    { id: 'hits25', lbl: '≤25%', sub: 'hits', dir: 'desc' },
  ]) {
    const isS = activeSort === sc.id;
    html += `<th class="${isS?'sorted':''}" onclick="setSort('${escJsAttr(sc.id)}','${escJsAttr(sc.dir)}')">${escHtml(sc.lbl)}<span class="subhdr">${escHtml(sc.sub)}</span>${isS?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  }
  for (const d of drugs) {
    const isS = activeSort === d.id;
    html += `<th class="${isS?'sorted':''}" onclick="setSort('${escJsAttr(d.id)}','asc')">${escHtml(d.drug)}<span class="subhdr">${escHtml(d.disease)}</span>${isS?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  }
  html += `</tr></thead><tbody>`;

  for (const r of rows) {
    const rowCls = r.is_baseline ? 'base-row' : '';
    const fBadge = famBadgeHtml(r.family);
    const mtipIdx = regTip(modelTip(r.label, r.rep, r.summ, ''));
    html += `<tr class="${rowCls}"><td onmouseenter="showTipIdx(event, ${mtipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${escHtml(r.label)}${fBadge}</td>`;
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
      const tipIdx = regTip(`<b>${escHtml(r.label)}</b><br>${escHtml(d.drug)} (${escHtml(d.disease)})<br>Negative-pool percentile: <b>${c.pct.toFixed(2)}%</b>${c.miss?' (missing from variant, penalized to 100%)':''}`);
      html += `<td class="${cls}" style="background:${st.bg};color:${st.fg}" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${txt}</td>`;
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
    if (!r.is_ref) {
      if (state.g_lmdis === 'TRUE' && !r.lm_dis) return false;
      if (state.g_lmdis === 'FALSE' && r.lm_dis) return false;
      if (state.g_iccoll !== 'ALL' && r.ic50_coll !== state.g_iccoll) return false;
      if (state.g_icscope !== 'ALL' && r.ic50_scope !== state.g_icscope) return false;
    }
    if (!passesFacets(r, 'grid')) return false;
    if (q && !r.label.toLowerCase().includes(q) && !(r.is_ref && state.g_pin_ref)) return false;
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
    html += `<th class="${isS?'sorted':''}" onclick="setSort('${escJsAttr(p.id)}','desc')">${escHtml(parts[0])}<span class="subhdr">${escHtml(parts[1]||'')}</span>${isS?`<span class="arrow">${activeDir==='desc'?'▼':'▲'}</span>`:''}</th>`;
  }
  html += `</tr></thead><tbody>`;

  for (const r of allRows) {
    const badge = r.tag ? `<span class="badge badge-ref">${escHtml(r.tag)}</span>` : famBadgeHtml(r.family);
    const extra = r.is_ref ? '' : `Disease signature: ${r.lm_dis ? 'Landmark-only (*_LM)' : 'Full genome'}; IC50 collapse: ${r.ic50_coll}; IC50 cell lines: ${r.ic50_scope}. Legacy rank convention (superseded by Step 7).`;
    const mtipIdx = regTip(modelTip(r.label, r.rep, r.coll.replace('_lineDrugs',''), extra));
    html += `<tr class="${r.is_ref?'ref-row':''}"><td onmouseenter="showTipIdx(event, ${mtipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${escHtml(r.label)}${badge}</td>`;
    for (const p of panels) {
      const cell = r.cells[p.id];
      if (!cell || cell.r === null) {
        html += `<td class="cell-na">—</td>`;
        continue;
      }
      const st = colorScale(cell.r, -0.5, 0.7, RDBU_R);
      const dLine = !r.is_ref && cell.d3 != null ? `<br>&Delta;&rho; vs Bin Chen Fig. 3: <b>${cell.d3>=0?'+':''}${cell.d3.toFixed(3)}</b>` : '';
      const dateLine = cell.rdate ? `<br><b>Run date:</b> ${escHtml(cell.rdate)}${cell.edate ? ' (eval ' + escHtml(cell.edate) + ')' : ''}` : '';
      const srcLine = cell.src_note ? `<br><b>Source:</b> ${escHtml(cell.src_note)}` : '';
      const tipIdx = regTip(`<b>${escHtml(r.label)}</b><br>${escHtml(p.label)}<br><b>Spearman &rho;:</b> ${cell.r.toFixed(3)} (p = ${fmtP(cell.p)})<br><b>Number of drugs:</b> n = ${cell.n}${dLine}${dateLine}<br><b>Run ID:</b> ${escHtml(cell.rid)}${srcLine}`);
      html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTipIdx(event, ${tipIdx})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${cell.r.toFixed(2)}${sigStars(cell.p)}</td>`;
    }
    html += `</tr>`;
  }
  html += `</tbody></table>`;
  document.getElementById('table-wrap').innerHTML = html;
}

function renderStep9Reg() {
  if (!DATA.step9) {
    document.getElementById('table-wrap').innerHTML = '<p style="padding:16px">Step 9 regression tables not found.</p>';
    return;
  }
  const pmeta = DATA.step9.panel_sets[state.s9_pset];
  const panels = pmeta.panels;
  const rows0 = DATA.step9.reg[state.s9_pset] || [];
  const q = state.search.trim().toLowerCase();
  let filtered = rows0.filter(r => {
    if (!r.is_base && state.s9_fset !== 'ALL' && r.feature_set !== state.s9_fset) return false;
    if (q && !r.label.toLowerCase().includes(q)) return false;
    return true;
  });

  const baseRows = state.s9_pin_base ? filtered.filter(r => r.is_base) : [];
  let mainRows = state.s9_pin_base ? filtered.filter(r => !r.is_base) : filtered.slice();

  const getVal = (r, col) => {
    if (col === 'pool_r') return r.pool_r;
    if (col === 'pool_r2') return r.pool_r2;
    if (col === 'loco_mean') return r.loco_mean;
    if (col.startsWith('oof:')) return (r.pan_oof[col.slice(4)] || {}).r ?? null;
    if (col.startsWith('loco:')) return (r.pan_loco[col.slice(5)] || {}).r ?? null;
    return null;
  };
  if (state.sortCol) {
    const dir = state.sortDir === 'desc' ? -1 : 1;
    mainRows.sort((a, b) => {
      const va = getVal(a, state.sortCol), vb = getVal(b, state.sortCol);
      if (va == null && vb == null) return 0;
      if (va == null) return 1;
      if (vb == null) return -1;
      return (va - vb) * dir;
    });
  }
  const allRows = [...baseRows, ...mainRows];

  const thSort = (id, title, sub) => {
    const cls = state.sortCol === id ? (state.sortDir === 'desc' ? 'sort-desc' : 'sort-asc') : '';
    return `<th class="${cls}" onclick="setSort('${id}','desc')">${title}<span class="sub">${sub}</span></th>`;
  };
  let html = `<table><thead><tr>
    <th style="text-align:left">Model (wsRGES features)<span class="sub">${allRows.length} rows</span></th>
    ${thSort('pool_r', 'Pooled OOF &rho;', '5-fold drug-grp')}
    ${thSort('pool_r2', 'OOF R&sup2;', 'z-scored y')}
    ${panels.map(p => thSort('oof:' + p.id, p.short, 'Pooled OOF')).join('')}
    ${thSort('loco_mean', 'LOCO Mean', '3-cancer avg')}
    ${panels.map(p => thSort('loco:' + p.id, p.short, 'LOCO test')).join('')}
    <th>Full-set weights<span class="sub">mith / pw / sig / DEG</span></th>
  </tr></thead><tbody>`;

  for (const r of allRows) {
    const rowCls = r.is_base ? 'base-row' : '';
    let badge = '';
    if (r.is_base) badge = '<span class="badge badge-base">BASELINE</span>';
    else if (r.family === 'primary_pos') badge = '<span class="badge badge-mith">POS w&ge;0</span>';
    else if (r.family === 'baseline') badge = '<span class="badge badge-ref">0-PARAM</span>';
    else badge = '<span class="badge badge-deg">UNCONSTR</span>';
    if (r.any_neg) badge += '<span class="badge" style="background:#fdecea;color:#b71c1c">NEG w</span>';

    html += `<tr class="${rowCls}"><td>${escHtml(r.label)}${badge}</td>`;

    // Pooled OOF rho
    const stP = colorScale(r.pool_r, -0.4, 0.55, RDBU_R);
    const dDegStr = r.d_deg != null ? `<br><b>&Delta;&rho; vs DEG|wsRGES:</b> ${r.d_deg>=0?'+':''}${r.d_deg.toFixed(3)}${fmtCI(r.d_deg_lo, r.d_deg_hi, 3)}` : '';
    const pTip = regTip(`<b>${escHtml(r.label)}</b><br>Pooled 5-fold drug-grouped OOF (n=${r.pool_n})<br><b>Spearman &rho;:</b> ${fmtF(r.pool_r, 3)}${fmtCI(r.pool_lo, r.pool_hi, 3)} (p=${fmtP(r.pool_p)})<br><b>OOF R&sup2;:</b> ${fmtF(r.pool_r2, 3)} | <b>RMSE:</b> ${fmtF(r.pool_rmse, 3)}${dDegStr}`);
    html += `<td style="background:${stP.bg};color:${stP.fg}" onmouseenter="showTipIdx(event,${pTip})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${fmtF(r.pool_r, 3)}${sigStars(r.pool_p)}</td>`;

    // OOF R2
    html += r.pool_r2 == null ? `<td class="cell-na">—</td>` : `<td>${r.pool_r2.toFixed(3)}</td>`;

    // Per-panel pooled OOF
    for (const p of panels) {
      const c = r.pan_oof[p.id];
      if (!c || c.r == null) { html += `<td class="cell-na">—</td>`; continue; }
      const st = colorScale(c.r, -0.4, 0.65, RDBU_R);
      const tip = regTip(`<b>${escHtml(r.label)}</b><br>${escHtml(p.short)} (Pooled OOF, n=${c.n})<br><b>&rho;:</b> ${c.r.toFixed(3)}${fmtCI(c.lo, c.hi, 3)} (p=${fmtP(c.p)})`);
      html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTipIdx(event,${tip})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${c.r.toFixed(2)}${sigStars(c.p)}</td>`;
    }

    // LOCO mean
    if (r.loco_mean == null) {
      html += `<td class="cell-na">—</td>`;
    } else {
      const stL = colorScale(r.loco_mean, -0.4, 0.55, RDBU_R);
      html += `<td style="background:${stL.bg};color:${stL.fg}">${r.loco_mean.toFixed(3)}</td>`;
    }

    // Per-panel LOCO
    for (const p of panels) {
      const c = r.pan_loco[p.id];
      if (!c || c.r == null) { html += `<td class="cell-na">—</td>`; continue; }
      const st = colorScale(c.r, -0.4, 0.65, RDBU_R);
      const tip = regTip(`<b>${escHtml(r.label)}</b><br>LOCO held-out: ${escHtml(p.short)} (n=${c.n})<br><b>&rho;:</b> ${c.r.toFixed(3)}${fmtCI(c.lo, c.hi, 3)} (p=${fmtP(c.p)})<br><b>&Delta;&rho; vs DEG:</b> ${c.d_deg>=0?'+':''}${fmtF(c.d_deg, 3)}<br><b>Trained weights:</b> ${escHtml(c.w)}`);
      html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTipIdx(event,${tip})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${c.r.toFixed(2)}${sigStars(c.p)}</td>`;
    }

    // Full-set weights cell
    if (!r.weights) {
      html += `<td class="cell-na">—</td>`;
    } else {
      const wParts = [
        ['mith', r.weights.mith], ['pw', r.weights.pw], ['sig', r.weights.sig], ['DEG', r.weights.deg]
      ].filter(x => x[1] != null).map(([k, v]) => {
        const style = v < -1e-6 ? 'color:#b71c1c;font-weight:700' : (v > 0.05 ? 'font-weight:700' : 'color:#888');
        return `<span style="${style}">${k}:${v.toFixed(2)}</span>`;
      }).join(' ');
      html += `<td style="text-align:left;font-size:11px;white-space:nowrap">${wParts}</td>`;
    }
    html += `</tr>`;
  }
  html += `</tbody></table>`;
  document.getElementById('table-wrap').innerHTML = html;
}

function renderStep9Step3Transfer() {
  if (!DATA.step9) {
    document.getElementById('table-wrap').innerHTML = '<p style="padding:16px">Step 9 transfer table not found.</p>';
    return;
  }
  const q = state.search.trim().toLowerCase();
  let filtered = DATA.step9.step3_transfer.filter(r => {
    if (r.universe !== state.s9_s3_univ) return false;
    if (!r.is_ref && state.s9_s3_tset !== 'ALL' && r.train_set !== state.s9_s3_tset) return false;
    const lbl = r.is_ref ? r.model : `${r.model} (${r.train_set} ${r.feature_set})`;
    if (q && !lbl.toLowerCase().includes(q)) return false;
    return true;
  });

  const refs = filtered.filter(r => r.is_ref);
  let mainRows = filtered.filter(r => !r.is_ref);
  if (state.sortCol) {
    const dir = state.sortDir === 'desc' ? -1 : 1;
    mainRows.sort((a, b) => ((a[state.sortCol] ?? -99) - (b[state.sortCol] ?? -99)) * dir);
  }
  const allRows = [...refs, ...mainRows];

  const cols = [
    { id: 'au_pd', label: 'per_disease', sub: 'AUROC', min: 0.25, max: 0.85, stops: VIRIDIS },
    { id: 'pau10', label: 'pAUROC@10%', sub: 'per_dis', min: 0, max: 0.35, stops: YLGNBU },
    { id: 'au_pr', label: 'pooled_raw', sub: 'AUROC', min: 0.25, max: 0.85, stops: VIRIDIS },
    { id: 'asthma', label: 'Asthma', sub: 'AUROC', min: 0.2, max: 0.9, stops: VIRIDIS },
    { id: 'ipf', label: 'IPF', sub: 'AUROC', min: 0.2, max: 0.9, stops: VIRIDIS },
    { id: 'als', label: 'ALS', sub: 'AUROC', min: 0.0, max: 1.0, stops: VIRIDIS },
  ];

  let html = `<table><thead><tr><th style="text-align:left">Model (frozen TCGA weights &rarr; Case Studies)<span class="sub">${allRows.length} rows (${state.s9_s3_univ})</span></th>`;
  for (const col of cols) {
    const cls = state.sortCol === col.id ? (state.sortDir === 'desc' ? 'sort-desc' : 'sort-asc') : '';
    html += `<th class="${cls}" onclick="setSort('${col.id}','desc')">${col.label}<span class="sub">${col.sub}</span></th>`;
  }
  html += `<th>Frozen weights</th></tr></thead><tbody>`;

  for (const r of allRows) {
    const lbl = r.is_ref ? r.model : `${r.model} (${r.train_set} · ${r.feature_set})`;
    const rowCls = r.is_ref ? 'ref-row' : '';
    let badge = '';
    if (r.is_ref) badge = '<span class="badge badge-ref">REF</span>';
    else if (r.family === 'primary_pos') badge = '<span class="badge badge-mith">POS w&ge;0</span>';
    else if (r.family === 'baseline') badge = '<span class="badge badge-base">0-PARAM</span>';
    else badge = '<span class="badge badge-deg">UNCONSTR</span>';
    html += `<tr class="${rowCls}"><td>${escHtml(lbl)}${badge}</td>`;
    for (const col of cols) {
      const v = r[col.id];
      if (v == null) { html += `<td class="cell-na">—</td>`; continue; }
      const st = colorScale(v, col.min, col.max, col.stops);
      const tip = regTip(`<b>${escHtml(lbl)}</b><br>${col.label} (${state.s9_s3_univ}): <b>${v.toFixed(3)}</b><br><b>Weights:</b> ${escHtml(r.weights)}`);
      html += `<td style="background:${st.bg};color:${st.fg}" onmouseenter="showTipIdx(event,${tip})" onmousemove="moveTip(event)" onmouseleave="hideTip()">${v.toFixed(3)}</td>`;
    }
    html += `<td style="text-align:left;font-size:11px;white-space:nowrap">${escHtml(r.weights)}</td></tr>`;
  }
  html += `</tbody></table>`;
  document.getElementById('table-wrap').innerHTML = html;
}

function renderTable() {
  _tips = [];
  if (state.tab === 's7') renderStep7();
  else if (state.tab === 't3_auc') renderTask3Auc();
  else if (state.tab === 's9_reg') renderStep9Reg();
  else if (state.tab === 's9_s3') renderStep9Step3Transfer();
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
    s7_df = pd.read_csv(S7_DIR / 'step7_tcga_ic50_all_models.tsv', sep='\t')
    badges = _extract_step3_badges(s7_df)
    step3_summary, step3_meta = build_step3_summary_data(badges)
    payload = {
        'step7': build_step7_data(s7_df, badges),
        'task3_auc': build_task3_auc_data(badges),
        'step9': build_step9_data(),
        'grid': build_grid_search_data(s7_df),
        'step3_summary': step3_summary,
        'step3_meta': step3_meta,
        'step3_pos': build_step3_drug_percentiles(),
    }

    # Self-check 1 (M1): exact match (<= 1e-6) and 0 sign diffs vs paired delta_r_vs_binchen.
    s7_row_map = {(r['config'], r['collapse']): r for r in payload['step7']['rows'] if not r['is_lmdis']}
    n_s7_checked = 0
    max_delta_diff = 0.0
    sign_diffs = 0
    for _, row in s7_df[s7_df['n_drugs'] >= 10].iterrows():
        key = (row['config'], row['collapse'])
        assert key in s7_row_map, f'missing step7 row {key}'
        cell = s7_row_map[key]['cells'][row['panel']]
        assert cell is not None, f'missing step7 cell {key} x {row["panel"]}'
        expected_d = float(row['delta_r_vs_binchen'])
        got_d = float(cell['d'])
        diff = abs(got_d - expected_d)
        max_delta_diff = max(max_delta_diff, diff)
        if np.sign(got_d) != np.sign(expected_d):
            sign_diffs += 1
        assert diff <= 1e-6, f'{key} {row["panel"]}: paired delta mismatch {got_d} vs {expected_d}'
        assert cell['n_sh'] == int(row['n_shared_binchen']), f'{key} {row["panel"]}: n_shared mismatch'
        assert abs(float(cell['bc_sh']) - float(row['binchen_r_on_shared'])) <= 1e-6
        n_s7_checked += 1
    assert sign_diffs == 0, f'{sign_diffs} sign diffs vs delta_r_vs_binchen'

    # Self-check 2 (M2a): zero landmark-disease DEG / DEG_LM rows in Grid Search.
    bad_grid = [r['label'] for r in payload['grid']['rows']
                if r['lm_dis'] and r['rep'] in ('DEG', 'DEG_LM')]
    assert not bad_grid, f'landmark-disease DEG/DEG_LM rows leaked into Grid Search: {bad_grid}'

    # Self-check 3 (m2): Step 3 TOP AU badge dynamically matches max per_disease AUROC per universe.
    for u in ('shared', 'full'):
        top_v = step3_meta[u]['top_au_variant']
        tagged_top = [r['variant'] for r in payload['step3_summary'][u] if r['tag'] == 'STEP3 TOP AU']
        assert tagged_top == [top_v], f'{u}: STEP3 TOP AU {tagged_top} != max AUROC {top_v}'

    # Sanity invariants computed directly from the loaded data.
    assert len(payload['step3_summary']['shared']) == step3_meta['shared']['n_variants']
    assert len(payload['step3_summary']['full']) == step3_meta['full']['n_variants']
    assert step3_meta['shared']['n_baselines'] == 3 and step3_meta['full']['n_baselines'] == 3
    t3_bases = [r['label'] for r in payload['task3_auc']['rows'] if r['is_baseline']]
    assert set(t3_bases) == {'baseline_n_instances_64lines', 'baseline_n_instances_matched_line'}

    OUT_HTML.parent.mkdir(parents=True, exist_ok=True)
    safe_json = json.dumps(payload, separators=(',', ':'), ensure_ascii=False).replace('</', r'<\/')
    html = HTML_TEMPLATE.replace('__DATA_JSON__', safe_json)
    OUT_HTML.write_text(html, encoding='utf-8')
    written = [OUT_HTML]
    if MIRROR_HTML.parent.exists():
        MIRROR_HTML.write_text(html, encoding='utf-8')
        written.append(MIRROR_HTML)

    s7_core_rows = sum(1 for r in payload['step7']['rows'] if not r['is_lmdis'])
    s7_lm_rows = sum(1 for r in payload['step7']['rows'] if r['is_lmdis'])
    for p in written:
        print(f'Wrote {p} ({p.stat().st_size:,} bytes)')
    print(f'  Step 7 rows: {s7_core_rows} (+ {s7_lm_rows} LMdisease behind toggle) | '
          f'paired delta_r_vs_binchen verified: {n_s7_checked} cells, max_diff={max_delta_diff:.2e}, sign_diffs={sign_diffs}')
    print(f"  Task 3 ROC/AUC rows: {len(payload['task3_auc']['rows'])} (incl. {len(t3_bases)} baselines, "
          f"{payload['task3_auc']['meta']['n_db10_cells']} paired dAUC cells)")
    print(f"  Step 3 unified variants: shared={step3_meta['shared']['n_variants']} ({step3_meta['shared']['n_models']} models + {step3_meta['shared']['n_baselines']} baselines, top_au={step3_meta['shared']['top_au_variant']}), "
          f"full={step3_meta['full']['n_variants']} ({step3_meta['full']['n_models']} models + {step3_meta['full']['n_baselines']} baselines, top_au={step3_meta['full']['top_au_variant']})")
    print(f"  Step 3 pos drugs: shared={len(payload['step3_pos']['shared']['drugs'])}, full={len(payload['step3_pos']['full']['drugs'])}")
    print(f"  Exploratory Grid Search rows: {len(payload['grid']['rows'])} (0 LMdis DEG/DEG_LM)")


if __name__ == '__main__':
    main()

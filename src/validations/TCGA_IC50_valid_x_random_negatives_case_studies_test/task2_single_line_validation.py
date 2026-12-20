"""
Single-best-line L1000 sparsity audit, ALS NEU single-line benchmark, and TCGA
ChEMBL-matched single-line IC50 validation (srges, srges_71off, best) across
all representations and both dose/time offset modes.

Design
------
1. L1000 single-line sparsity audit across the seven core diseases (als_NYGC,
   ipf, asthma_GSE152004, BRCA_LumA, BRCA, LIHC, COAD):
   - Computes per-cell-line LINCS L1000 sampling over all 71 cell lines
     (pert_dose > 0 and pert_time in {6, 24} h): unique drugs, 6 h and 24 h
     instance counts, and 10 uM / 24 h reference instance counts.
   - Identifies the strict #1 correlated cell line from each disease's 64-line
     transcriptomic similarity weights, its benchmark overlap (approved drugs
     with canonicalized aliases for case studies; ChEMBL / SD8 IC50 compounds
     for TCGA), the highest single-line overlap across all 71 lines, and the
     matched validation cell line for each cancer panel.
   - Evaluates the single evaluable non-cancer strict #1 line (als_NYGC -> NEU,
     676 drugs, 1 present positive: riluzole) across all six representations
     (DEG, mith, mith_LM, mith_pw, mith_pw_filt, mith_sig) under srges_71off
     (71-line dose/time offsets), srges (NEU-only dose/time offsets), and best
     (NEU minimum CS), reporting score, rank, percentile, and single-positive
     AUROC over the clean negative pool.

2. TCGA matched-line srges_71off computation and IC50 evaluation:
   - Computes the 28 srges_71off blocks (BRCA_LumA/MCF7, BRCA/MCF7, COAD/HT29,
     LIHC/HEPG2 x {DEG, DEG__binchen_r, mith, mith_LM, mith_pw, mith_pw_filt,
     mith_sig}): sRGES.compute_sRGES builds the four (dose_bin, pert_time)
     offsets across all 71 LINCS lines and scores only the single matched
     validation cell line (cell_line_weights={val_line: 1.0}).
   - Appends the 28 blocks non-destructively to the TCGA and BRCA_LumA per-drug
     tables, re-runs Step 7 (IC50 Spearman correlations with paired-bootstrap
     95% CIs), Step 7d (cytotoxic-class score profiles), and the model x
     disease coverage matrix, asserting every pre-existing row stays unchanged.
   - Compares srges (1-line offsets), srges_71off (71-line offsets), best
     (matched line), wsRGES, and published Chen 2017 sRGES across all five
     evaluable single-line panels (BRCA_LumA__MCF7__SD8, BRCA__MCF7__SD8,
     COAD__HT29__SD8, LIHC__HEPG2__SD8, LIHC__HEPG2__ChEMBL37); LIHC/HUH7
     (n = 1 SD8, n = 4 ChEMBL 37) is recorded as unestimable.

3. Dose/time offset assignment check (binchen_r vs corrected) on single-line
   scores (srges and srges_71off) across all six representations and all five
   evaluable single-line TCGA panels.

4. Independent pure-NumPy/pandas verification of srges_71off directly from raw
   Connectivity Score files without calling sRGES.py, plus non-corruption and
   coverage-matrix invariant checks.

Conventions
-----------
- Sign convention: more negative Connectivity Score / sRGES = stronger reversal
  of the disease signature; positive Spearman rho(score, IC50) = more negative
  score associated with lower IC50.
- All CS runs use CS_METHOD = 'bin_chen' and are resolved via
  loader.load_cs_run.
- Case-study drug keys use lower-case alphanumeric normalization with the
  canonical alias table of step3_case_study_random_negatives_benchmark.py.

Inputs (paths from conf.py)
---------------------------
- conf.LINCS_METADATA_PATH, conf.ic50_file, conf.cs_log_filename
- conf.BINCHEN_VALIDATION_OUT_DIR (weights, cs_runs_used, per-drug tables,
  LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv)
- conf.case_study_paths(<slug>).oout_dir (weights, cs_runs_used, srges_per_drug)
- conf.OOUT_DIR / 'validations' / <SLUG> / task1_mith_sig_cs_runs_used.tsv
- conf.OOUT_DIR / 'validations' / 'drug_disease_pairs_validation' /
  'ldddep_pairs_by_trial.tsv'

Outputs
-------
- conf.OOUT_DIR / 'validations' / <SLUG>/:
  * task2_l1000_single_line_sparsity_audit.tsv
  * task2_als_neu_single_line.tsv
  * task2_single_line_tcga_ic50_comparison.tsv
  * task2_offset_before_after_check.tsv
  * task2_checks.tsv
- conf.IMG_DIR / 'validations' / <SLUG>/:
  * task2_l1000_cell_line_drug_sampling.png
  * task2_single_line_tcga_ic50.png
- Updated per-drug tables (srges_71off blocks appended), Step 7 / Step 7d
  outputs, and the model x disease coverage matrix.

Usage
-----
    cd src && PYTHONPATH=. python \\
        validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/task2_single_line_validation.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '1'

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

import conf
import lfs_style
from case_study import known_drugs as kd
from loader import load_cs_run, read_lincs_metadata
from sRGES import build_reference_diff, compute_sRGES
from validations.TCGA_IC50_valid_x_random_negatives_case_studies_test import (
    build_model_disease_coverage_matrix as cov_matrix,
    step3_case_study_random_negatives_benchmark as s3,
)
from validations.chembl import (
    step7_tcga_ic50_comparison as s7,
    step7d_ic50_score_profiles_html as s7d,
)
from validations.chembl.step7a_append_pwfilt_and_topline_per_drug import (
    append_new_blocks,
    load_pwfilt_instances,
)
from validations.chembl.wsRGES_IC50_correlations import DRUG
from validations.chembl.wsRGES_tcga_corrected_offsets import (
    COLS as PD_COLS,
    load_instances as load_tcga_instances,
)

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
OUT_DIR = conf.OOUT_DIR / 'validations' / SLUG
IMG_DIR = conf.IMG_DIR / 'validations' / SLUG
B_DIR = conf.BINCHEN_VALIDATION_OUT_DIR

N_WORKERS = 12
CHECK_TOL = 1e-12
VALID_TIMES = (6, 24)
TOUCHSTONE_MIN_DRUGS = 1800
SPARSE_DRUG_CUTOFF = 500
OFFSET_REPORT_RHO_TH = 0.02
OFFSET_REPORT_SCORE_RHO_TH = 0.99

CORE_CASE_STUDIES = ('als_NYGC', 'ipf', 'asthma_GSE152004')
CORE_TCGA = ('BRCA_LumA', 'BRCA', 'LIHC', 'COAD')
CORE_DISEASES = CORE_CASE_STUDIES + CORE_TCGA
REPS_6 = ('DEG', 'mith', 'mith_LM', 'mith_pw', 'mith_pw_filt', 'mith_sig')
MATCHED_LINE = {'BRCA_LumA': 'MCF7', 'BRCA': 'MCF7', 'LIHC': 'HEPG2', 'COAD': 'HT29'}

SINGLE_LINE_TCGA_PANELS = (
    ('BRCA_LumA__MCF7__SD8', 'BRCA_LumA', 'MCF7', 'SD8', 'BRCA_LumA → MCF7 (SD8)'),
    ('BRCA__MCF7__SD8', 'BRCA', 'MCF7', 'SD8', 'BRCA bulk → MCF7 (SD8)'),
    ('COAD__HT29__SD8', 'COAD', 'HT29', 'SD8', 'COAD → HT29 (SD8)'),
    ('LIHC__HEPG2__SD8', 'LIHC', 'HEPG2', 'SD8', 'LIHC → HEPG2 (SD8)'),
    ('LIHC__HEPG2__ChEMBL37', 'LIHC', 'HEPG2', 'ChEMBL37', 'LIHC → HEPG2 (ChEMBL 37)'),
)

CHECKS = []


def add_check(group, check, max_abs_diff, passed, details=''):
    CHECKS.append({
        'group': group,
        'check': check,
        'max_abs_difference': float(max_abs_diff) if pd.notna(max_abs_diff) else np.nan,
        'pass': bool(passed),
        'details': str(details),
    })
    tag = 'PASS' if passed else 'FAIL'
    val_str = f'{max_abs_diff:.3e}' if pd.notna(max_abs_diff) else 'nan'
    print(f'  [{tag}] [{group}] {check}: val={val_str} | {details}', flush=True)


# ---------------------------------------------------------------------------
# Data loading helpers (all CS files via loader.load_cs_run)
# ---------------------------------------------------------------------------

def load_lincs_md():
    md = read_lincs_metadata(dtype={'id': str})[
        ['id', 'pert_id', DRUG, 'cell_id', 'pert_dose', 'pert_time']
    ].copy()
    md['pert_dose_num'] = pd.to_numeric(md['pert_dose'], errors='coerce')
    md['pert_time_num'] = pd.to_numeric(md['pert_time'], errors='coerce')
    return md


def cell_line_sampling_table(md):
    """Per-cell-line LINCS sampling over all 71 cell lines (including 0-kept lines)."""
    all_cells = sorted(md['cell_id'].dropna().astype(str).unique())
    kept = md[(md['pert_dose_num'] > 0) & (md['pert_time_num'].isin(VALID_TIMES))].copy()
    rows = []
    for cell in all_cells:
        g = kept[kept['cell_id'] == cell]
        n_inst = len(g)
        n_drugs = int(g[DRUG].nunique())
        n_6h = int((g['pert_time_num'] == 6).sum())
        n_24h = int((g['pert_time_num'] == 24).sum())
        n_ref = int(((g['pert_dose_num'] == 10.0) & (g['pert_time_num'] == 24.0)).sum())
        rows.append({
            'cell_id': cell,
            'n_inst_all_raw': int((md['cell_id'] == cell).sum()),
            'n_inst_kept': n_inst,
            'n_drugs': n_drugs,
            'n_inst_6h': n_6h,
            'n_inst_24h': n_24h,
            'n_ref_10uM_24h': n_ref,
            'is_6h_only': bool(n_inst > 0 and n_24h == 0),
            'has_ref_10uM_24h': bool(n_ref > 0),
            'is_touchstone_tier': bool(n_drugs >= TOUCHSTONE_MIN_DRUGS),
        })
    return pd.DataFrame(rows).sort_values(
        ['n_drugs', 'n_inst_kept', 'cell_id'], ascending=[False, False, True]
    ).reset_index(drop=True)


def load_disease_weights():
    """Return {disease: DataFrame[lincs_cell_id, cor]} for all 7 core diseases (64-line weights)."""
    wt = pd.read_csv(B_DIR / 'tcga_cell_line_weights.tsv', sep='\t')
    wt_luma = pd.read_csv(B_DIR / 'tcga_brca_lumA_cell_line_weights.tsv', sep='\t')
    out = {'BRCA_LumA': wt_luma[['lincs_cell_id', 'cor']].copy()}
    for c in ('BRCA', 'LIHC', 'COAD'):
        out[c] = wt.loc[wt['cancer'] == c, ['lincs_cell_id', 'cor']].copy()
    for slug in CORE_CASE_STUDIES:
        w = pd.read_csv(conf.case_study_paths(slug).oout_dir / f'{slug}_cell_line_weights.tsv', sep='\t')
        out[slug] = w[['lincs_cell_id', 'cor']].copy()
    for d, wdf in out.items():
        assert len(wdf) == 64, (d, len(wdf))
    return out


def load_all_ic50_panels():
    cov = pd.read_csv(B_DIR / 'LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv', sep='\t')
    return {
        'BRCA_LumA__MCF7__SD8': s7.load_sd8_ic50('BRCA', 'MCF7'),
        'BRCA__MCF7__SD8': s7.load_sd8_ic50('BRCA', 'MCF7'),
        'COAD__HT29__SD8': s7.load_sd8_ic50('COAD', 'HT29'),
        'LIHC__HEPG2__SD8': s7.load_coverage_ic50(cov, 'sd8_hepg2_ic50_median_nM'),
        'LIHC__HEPG2__ChEMBL37': s7.load_coverage_ic50(cov, 'chembl_hepg2_ic50_median_nM'),
        'LIHC__HUH7__SD8': s7.load_coverage_ic50(cov, 'sd8_huh7_ic50_median_nM'),
        'LIHC__HUH7__ChEMBL37': s7.load_coverage_ic50(cov, 'chembl_huh7_ic50_median_nM'),
    }


def load_71line_instances(disease, rep, *, tcga_used, luma_used, cs_runs_df, mith_sig_used, case_used=None):
    """Load the 71-line per-instance bin_chen CS runs for (disease, rep) via loader.load_cs_run."""
    if rep == 'mith_pw_filt':
        return load_pwfilt_instances(disease, cs_runs_df)[['LINCS_id', 'connectivity_score', 'cell_line']]

    if rep == 'mith_sig':
        sub = mith_sig_used[(mith_sig_used['disease'] == disease) & (mith_sig_used['cell_line'] != 'all')]
        assert len(sub) == 71 and sub['cell_line'].is_unique, (disease, len(sub))
        parts = []
        for _, r in sub.iterrows():
            df, _, rid = load_cs_run(
                disease=r['disease_run_id'],
                landmark_disease=False,
                selected_cs_run_id=r['cs_run_id'],
                verbose=False,
            )
            assert rid == r['cs_run_id'] and len(df) == int(r['n_rows']), (rid, len(df), r['n_rows'])
            parts.append(df[['LINCS_id', 'connectivity_score']].assign(cell_line=r['cell_line']))
        return pd.concat(parts, ignore_index=True)

    if disease in ('BRCA', 'COAD', 'LIHC'):
        return load_tcga_instances(disease, rep, tcga_used)[['LINCS_id', 'connectivity_score', 'cell_line']]

    if disease == 'BRCA_LumA':
        sub = luma_used[(luma_used['config'] == rep) & (luma_used['cell_line'] != 'all')]
        assert len(sub) == 71 and sub['cell_line'].is_unique, (disease, rep, len(sub))
        parts = []
        for _, r in sub.iterrows():
            df, _, rid = load_cs_run(
                disease='BRCA_LumA',
                landmark_disease=False,
                selected_cs_run_id=r['cs_run_id'],
                verbose=False,
            )
            assert rid == r['cs_run_id'] and len(df) == int(r['n_rows']), (rid, len(df), r['n_rows'])
            parts.append(df[['LINCS_id', 'connectivity_score']].assign(cell_line=r['cell_line']))
        return pd.concat(parts, ignore_index=True)

    # Case study (als_NYGC)
    sub = case_used[(case_used['config'] == rep) & case_used['cs_run_id'].notna()]
    assert len(sub) == 71 and sub['cell_line'].is_unique, (disease, rep, len(sub))
    parts = []
    for _, r in sub.iterrows():
        df, _, rid = load_cs_run(
            disease=disease,
            landmark_disease=False,
            selected_cs_run_id=r['cs_run_id'],
            verbose=False,
        )
        assert rid == r['cs_run_id'] and len(df) == int(r['n_rows']), (rid, len(df), r['n_rows'])
        parts.append(df[['LINCS_id', 'connectivity_score']].assign(cell_line=r['cell_line']))
    return pd.concat(parts, ignore_index=True)


def enrich_instances(inst, md):
    x = inst.assign(LINCS_id=inst['LINCS_id'].astype(str)).merge(
        md[['id', 'pert_id', DRUG, 'cell_id', 'pert_dose', 'pert_time']],
        left_on='LINCS_id', right_on='id',
    )
    for c in ('pert_dose', 'pert_time', 'connectivity_score'):
        x[c] = pd.to_numeric(x[c], errors='coerce')
    return x


def compute_single_line_variants(x, val_line, mode):
    """Compute sRGES_MBL_71off (71-line offsets, scored on val_line), sRGES_MBL (val_line offsets), and best_MBL (val_line)."""
    kept = x[(x['pert_dose'] > 0) & (x['pert_time'].isin(VALID_TIMES))]
    kept_line = kept[kept['cell_id'] == val_line]

    # 71-line offsets applied to val_line
    s71 = compute_sRGES(
        x,
        score_col='connectivity_score',
        drug_col=DRUG,
        cell_col='cell_id',
        cell_line_weights={val_line: 1.0},
        srges_diff_mode=mode,
    )
    df71 = pd.DataFrame({
        'collapse': 'sRGES_MBL_71off',
        DRUG: s71[DRUG].astype(str),
        'score': s71['sRGES'].astype(float),
        'n_instances': s71['n'].astype(int),
        'n_cell_lines': 1,
    })

    # 1-line offsets built on val_line only
    s1 = compute_sRGES(
        x,
        score_col='connectivity_score',
        drug_col=DRUG,
        cell_col='cell_id',
        cell_lines=[val_line],
        cell_line_weights=None,
        srges_diff_mode=mode,
    )
    df1 = pd.DataFrame({
        'collapse': 'sRGES_MBL',
        DRUG: s1[DRUG].astype(str),
        'score': s1['sRGES'].astype(float),
        'n_instances': s1['n'].astype(int),
        'n_cell_lines': 1,
    })

    # Best (min CS) on val_line kept instances
    g = kept_line.groupby(DRUG)['connectivity_score']
    df_best = pd.DataFrame({
        'collapse': 'best_MBL',
        DRUG: g.min().index.astype(str),
        'score': g.min().values.astype(float),
        'n_instances': g.size().values.astype(int),
        'n_cell_lines': 1,
    })

    diff71 = build_reference_diff(
        x.dropna(subset=['connectivity_score', 'pert_dose', 'pert_time', DRUG, 'cell_id']),
        score_col='connectivity_score', drug_col=DRUG, cell_col='cell_id',
    ).to_dict()
    x_line = x[x['cell_id'] == val_line].dropna(
        subset=['connectivity_score', 'pert_dose', 'pert_time', DRUG, 'cell_id']
    )
    diff1 = build_reference_diff(
        x_line, score_col='connectivity_score', drug_col=DRUG, cell_col='cell_id',
    ).to_dict()

    return {'sRGES_MBL_71off': df71, 'sRGES_MBL': df1, 'best_MBL': df_best}, {'sRGES_MBL_71off': diff71, 'sRGES_MBL': diff1}


# ---------------------------------------------------------------------------
# Part A: L1000 Single-Line Sparsity Audit, ALS NEU Evaluation, Sampling Plot
# ---------------------------------------------------------------------------

def run_part_a_audit(md, sampling_df, weights_by_dis, ic50_panels):
    print('\n=== Part A.1: L1000 Single-Line Sparsity Audit ===', flush=True)
    kept = md[(md['pert_dose_num'] > 0) & (md['pert_time_num'].isin(VALID_TIMES))].copy()
    kept['drug_key'] = s3.canon(kd.key(kept[DRUG]))
    samp_idx = sampling_df.set_index('cell_id')

    keys_by_cell = {c: set(g['drug_key']) for c, g in kept.groupby('cell_id')}
    names_by_cell = {c: set(g[DRUG].astype(str)) for c, g in kept.groupby('cell_id')}
    all_keys = set(kept['drug_key'])
    all_names = set(kept[DRUG].astype(str))

    ld = pd.read_csv(s3.LDDDEP, sep='\t')
    rows = []

    # 1) Non-cancer case studies
    for slug in CORE_CASE_STUDIES:
        cc = s3.load_case_conf(slug)
        pos, _excl = s3.positives_and_excluded(slug, cc, ld)
        n_tot = len(pos)
        n_all71 = sum(1 for cands in pos.values() if any(c in all_keys for c in cands))

        wdf = weights_by_dis[slug].sort_values('cor', ascending=False).reset_index(drop=True)
        top1 = str(wdf.loc[0, 'lincs_cell_id'])
        top1_cor = float(wdf.loc[0, 'cor'])
        top1_hits = sorted(name for name, cands in pos.items() if any(c in keys_by_cell.get(top1, set()) for c in cands))

        per_line = []
        for cell in sampling_df['cell_id']:
            ck = keys_by_cell.get(cell, set())
            hits = [name for name, cands in pos.items() if any(c in ck for c in cands)]
            per_line.append((len(hits), int(samp_idx.loc[cell, 'n_drugs']), cell, sorted(hits)))
        max_ov = max(x[0] for x in per_line)
        max_lines = sorted([x for x in per_line if x[0] == max_ov], key=lambda x: (-x[1], x[2]))

        status = (
            'blocked_0_positives' if len(top1_hits) == 0
            else ('evaluable_1_positive_only' if len(top1_hits) == 1 else 'evaluable_strict_top1')
        )
        rows.append({
            'disease': slug,
            'benchmark_panel': f'{slug}__approved_drugs',
            'benchmark_type': 'approved_drugs',
            'n_benchmark_total': n_tot,
            'n_benchmark_in_l1000_all71': n_all71,
            'strict_top1_line': top1,
            'strict_top1_cor': top1_cor,
            'strict_top1_n_drugs': int(samp_idx.loc[top1, 'n_drugs']),
            'strict_top1_n_inst_6h': int(samp_idx.loc[top1, 'n_inst_6h']),
            'strict_top1_n_inst_24h': int(samp_idx.loc[top1, 'n_inst_24h']),
            'strict_top1_n_ref_10uM_24h': int(samp_idx.loc[top1, 'n_ref_10uM_24h']),
            'strict_top1_overlap': len(top1_hits),
            'strict_top1_overlap_pct': 100.0 * len(top1_hits) / n_tot if n_tot else np.nan,
            'strict_top1_overlap_drugs': ';'.join(top1_hits),
            'max_single_line_overlap': max_ov,
            'max_single_line_overlap_pct': 100.0 * max_ov / n_tot if n_tot else np.nan,
            'max_single_line_names': ';'.join(x[2] for x in max_lines),
            'max_single_line_top_n_drugs': max_lines[0][1],
            'any_single_line_covers_all': bool(max_ov == n_tot),
            'matched_val_line': 'NA',
            'matched_val_cor': np.nan,
            'matched_val_n_drugs': np.nan,
            'matched_val_n_inst_6h': np.nan,
            'matched_val_n_inst_24h': np.nan,
            'matched_val_n_ref_10uM_24h': np.nan,
            'matched_val_overlap': np.nan,
            'matched_val_overlap_pct': np.nan,
            'single_line_status': status,
        })

    # 2) TCGA cancer IC50 panels
    tcga_specs = (
        ('BRCA_LumA', 'BRCA_LumA__MCF7__SD8', 'MCF7'),
        ('BRCA', 'BRCA__MCF7__SD8', 'MCF7'),
        ('COAD', 'COAD__HT29__SD8', 'HT29'),
        ('LIHC', 'LIHC__HEPG2__SD8', 'HEPG2'),
        ('LIHC', 'LIHC__HEPG2__ChEMBL37', 'HEPG2'),
        ('LIHC', 'LIHC__HUH7__SD8', 'HUH7'),
        ('LIHC', 'LIHC__HUH7__ChEMBL37', 'HUH7'),
    )
    for cancer, pid, vline in tcga_specs:
        dset = set(ic50_panels[pid].index.astype(str))
        n_tot = len(dset)
        n_all71 = len(dset & all_names)

        wdf = weights_by_dis[cancer].sort_values('cor', ascending=False).reset_index(drop=True)
        wmap = dict(zip(wdf['lincs_cell_id'], wdf['cor']))
        top1 = str(wdf.loc[0, 'lincs_cell_id'])
        top1_cor = float(wdf.loc[0, 'cor'])
        top1_ov = len(dset & names_by_cell.get(top1, set()))

        per_line = []
        for cell in sampling_df['cell_id']:
            ov = len(dset & names_by_cell.get(cell, set()))
            per_line.append((ov, int(samp_idx.loc[cell, 'n_drugs']), cell))
        max_ov = max(x[0] for x in per_line)
        max_lines = sorted([x for x in per_line if x[0] == max_ov], key=lambda x: (-x[1], x[2]))

        val_ov = len(dset & names_by_cell.get(vline, set()))
        status = 'unestimable_matched_n_lt_5' if val_ov < 5 else 'evaluable_matched_line'
        rows.append({
            'disease': cancer,
            'benchmark_panel': pid,
            'benchmark_type': 'IC50',
            'n_benchmark_total': n_tot,
            'n_benchmark_in_l1000_all71': n_all71,
            'strict_top1_line': top1,
            'strict_top1_cor': top1_cor,
            'strict_top1_n_drugs': int(samp_idx.loc[top1, 'n_drugs']),
            'strict_top1_n_inst_6h': int(samp_idx.loc[top1, 'n_inst_6h']),
            'strict_top1_n_inst_24h': int(samp_idx.loc[top1, 'n_inst_24h']),
            'strict_top1_n_ref_10uM_24h': int(samp_idx.loc[top1, 'n_ref_10uM_24h']),
            'strict_top1_overlap': top1_ov,
            'strict_top1_overlap_pct': 100.0 * top1_ov / n_tot if n_tot else np.nan,
            'strict_top1_overlap_drugs': '',
            'max_single_line_overlap': max_ov,
            'max_single_line_overlap_pct': 100.0 * max_ov / n_tot if n_tot else np.nan,
            'max_single_line_names': ';'.join(x[2] for x in max_lines),
            'max_single_line_top_n_drugs': max_lines[0][1],
            'any_single_line_covers_all': bool(max_ov == n_tot),
            'matched_val_line': vline,
            'matched_val_cor': float(wmap[vline]) if vline in wmap else np.nan,
            'matched_val_n_drugs': int(samp_idx.loc[vline, 'n_drugs']),
            'matched_val_n_inst_6h': int(samp_idx.loc[vline, 'n_inst_6h']),
            'matched_val_n_inst_24h': int(samp_idx.loc[vline, 'n_inst_24h']),
            'matched_val_n_ref_10uM_24h': int(samp_idx.loc[vline, 'n_ref_10uM_24h']),
            'matched_val_overlap': val_ov,
            'matched_val_overlap_pct': 100.0 * val_ov / n_tot if n_tot else np.nan,
            'single_line_status': status,
        })

    audit_df = pd.DataFrame(rows)
    out_path = OUT_DIR / 'task2_l1000_single_line_sparsity_audit.tsv'
    audit_df.to_csv(out_path, sep='\t', index=False, float_format='%.6g')
    print(f'Wrote {out_path} ({len(audit_df)} rows)', flush=True)
    print(audit_df[[
        'disease', 'benchmark_panel', 'n_benchmark_total', 'strict_top1_line',
        'strict_top1_cor', 'strict_top1_n_drugs', 'strict_top1_overlap',
        'max_single_line_overlap', 'max_single_line_names', 'matched_val_line',
        'matched_val_overlap', 'single_line_status',
    ]].to_string(index=False), flush=True)
    return audit_df


def run_part_a_als_neu(md, cs_runs_df, mith_sig_used):
    print('\n=== Part A.2: ALS NEU Single-Line Evaluation (all 6 representations) ===', flush=True)
    slug = 'als_NYGC'
    cell = 'NEU'
    P = conf.case_study_paths(slug)
    case_used = pd.read_csv(P.oout_dir / f'{slug}_srges_cs_runs_used.tsv', sep='\t', dtype=str)
    stored_pd = pd.read_csv(P.oout_dir / f'{slug}_srges_per_drug.tsv', sep='\t')
    cc = s3.load_case_conf(slug)
    ld = pd.read_csv(s3.LDDDEP, sep='\t')
    pos, excl = s3.positives_and_excluded(slug, cc, ld)
    pos_keys = {k for v in pos.values() for k in v}
    stems = sorted(k for k in (pos_keys | excl) if len(k) >= s3.MIN_STEM)

    def is_clean_neg(drug_key):
        if drug_key in pos_keys or drug_key in excl:
            return False
        return not any(drug_key.startswith(st) for st in stems)

    rows = []
    worst_q3_diff = 0.0
    worst_auroc_diff = 0.0
    als_neu_scores_cache = {}

    for rep in REPS_6:
        inst = load_71line_instances(
            slug, rep,
            tcga_used=None, luma_used=None,
            cs_runs_df=cs_runs_df, mith_sig_used=mith_sig_used, case_used=case_used,
        )
        x = enrich_instances(inst, md)
        variants, diffs = compute_single_line_variants(x, cell, 'corrected')
        als_neu_scores_cache[rep] = variants['sRGES_MBL_71off'].copy()

        # Verify sRGES_MBL_71off matches stored sRGES_weighted_top_q3 (NEU is sole q3 line for als_NYGC)
        st_q3 = stored_pd[
            (stored_pd['config'] == rep) & (stored_pd['collapse'] == 'sRGES_weighted_top_q3')
        ].set_index(DRUG)['score']
        cur71 = variants['sRGES_MBL_71off'].set_index(DRUG)['score']
        assert set(st_q3.index) == set(cur71.index), (rep, len(st_q3), len(cur71))
        diff_q3 = float((st_q3 - cur71.reindex(st_q3.index)).abs().max())
        worst_q3_diff = max(worst_q3_diff, diff_q3)

        for coll in ('sRGES_MBL_71off', 'sRGES_MBL', 'best_MBL'):
            df = variants[coll]
            rk = s3.to_ranking(kd.key(df[DRUG]), df[DRUG].values, df['score'].values)
            rk['rank'] = rk['score'].rank(method='min')
            rk['percentile'] = rk['score'].rank(pct=True) * 100.0
            n_inst_map = (
                df.assign(drug_key=s3.canon(kd.key(df[DRUG])))
                  .groupby('drug_key')['n_instances'].sum()
            )
            rk_idx = rk.set_index('drug_key')
            assert 'riluzole' in rk_idx.index and 'edaravone' not in rk_idx.index, (rep, coll)

            ril_score = float(rk_idx.loc['riluzole', 'score'])
            ril_rank = float(rk_idx.loc['riluzole', 'rank'])
            ril_pct = float(rk_idx.loc['riluzole', 'percentile'])
            ril_n_inst = int(n_inst_map.loc['riluzole'])

            neg_mask = rk['drug_key'].map(is_clean_neg).values
            neg_scores = rk.loc[neg_mask, 'score'].to_numpy(float)
            L, T = s3.disease_q(np.array([ril_score]), neg_scores)
            q = float((L[0] + 0.5 * T[0]) / len(neg_scores))
            auroc = float(1.0 - q)

            # Independent sklearn check on -score
            y_true = np.r_[np.ones(1), np.zeros(len(neg_scores))]
            y_pred = -np.r_[ril_score, neg_scores]
            sk_auroc = float(roc_auc_score(y_true, y_pred))
            worst_auroc_diff = max(worst_auroc_diff, abs(auroc - sk_auroc))

            d_off = diffs.get(coll, {})
            rows.append({
                'disease': slug,
                'cell_line': cell,
                'representation': rep,
                'collapse': coll,
                'n_drugs_ranked': int(len(rk)),
                'n_clean_negatives': int(len(neg_scores)),
                'positive_drug': 'riluzole',
                'n_positives_present': 1,
                'n_positives_total': 2,
                'missing_positive': 'edaravone',
                'riluzole_n_instances': ril_n_inst,
                'riluzole_score': ril_score,
                'riluzole_rank': ril_rank,
                'riluzole_percentile': ril_pct,
                'riluzole_clean_neg_q': q,
                'single_pos_auroc': auroc,
                'off_high_24': float(d_off.get('high 24', np.nan)),
                'off_high_6': float(d_off.get('high 6', np.nan)),
                'off_low_24': float(d_off.get('low 24', np.nan)),
                'off_low_6': float(d_off.get('low 6', np.nan)),
                'max_abs_diff_vs_stored_top_q3': diff_q3 if coll == 'sRGES_MBL_71off' else np.nan,
            })

    als_df = pd.DataFrame(rows)
    out_path = OUT_DIR / 'task2_als_neu_single_line.tsv'
    als_df.to_csv(out_path, sep='\t', index=False, float_format='%.6g')
    print(f'Wrote {out_path} ({len(als_df)} rows)', flush=True)
    print(als_df[[
        'representation', 'collapse', 'n_drugs_ranked', 'n_clean_negatives',
        'riluzole_score', 'riluzole_rank', 'riluzole_percentile', 'single_pos_auroc',
    ]].to_string(index=False), flush=True)

    add_check(
        'PartA_ALS_NEU',
        'srges_71off equals stored als_NYGC sRGES_weighted_top_q3 (6 reps x 676 drugs)',
        worst_q3_diff,
        worst_q3_diff <= CHECK_TOL,
        f'6 reps, max |diff|={worst_q3_diff:.3e}',
    )
    add_check(
        'PartA_ALS_NEU',
        'single-positive AUROC matches sklearn roc_auc_score(-score) (18 rows)',
        worst_auroc_diff,
        worst_auroc_diff <= CHECK_TOL,
        f'18 rows, max |diff|={worst_auroc_diff:.3e}',
    )
    return als_df, als_neu_scores_cache


def plot_part_a_sampling(sampling_df, weights_by_dis):
    print('\n=== Part A.3: L1000 Cell-Line Sampling Figure ===', flush=True)
    lfs_style.apply(**{'font.size': 9.5, 'axes.titlesize': 10.5, 'axes.labelsize': 9.5})
    BLUE, RED = lfs_style.BEFORE, lfs_style.AFTER
    DARK_BLUE = '#1040A8'
    DARK_RED = '#C81E1E'
    MUTED_GREY = '#8C96A6'

    n_total = len(sampling_df)
    n_touch = int(sampling_df['is_touchstone_tier'].sum())
    n_6h_only = int(sampling_df['is_6h_only'].sum())
    n_24h = int((~sampling_df['is_6h_only'] & (sampling_df['n_inst_kept'] > 0)).sum())
    n_zero = int((sampling_df['n_inst_kept'] == 0).sum())
    min_touch = int(sampling_df.loc[sampling_df['is_touchstone_tier'], 'n_drugs'].min())
    max_nontouch = int(sampling_df.loc[~sampling_df['is_touchstone_tier'], 'n_drugs'].max())

    fig = plt.figure(figsize=(16.5, 11.8))
    gs = GridSpec(3, 4, figure=fig, height_ratios=[1.25, 1.0, 1.0], hspace=0.38, wspace=0.28)

    # --- Panel A: sorted bar chart across all 71 LINCS cell lines ---
    ax_a = fig.add_subplot(gs[0, :])
    x = np.arange(n_total)
    colors = [
        MUTED_GREY if r.n_inst_kept == 0 else (DARK_RED if r.is_6h_only else DARK_BLUE)
        for r in sampling_df.itertuples()
    ]
    ax_a.bar(x, sampling_df['n_drugs'].to_numpy(), color=colors, width=0.78, edgecolor='none', zorder=3)
    ax_a.axvline(n_touch - 0.5, color='#333333', ls='--', lw=1.2, zorder=4)
    ax_a.text(
        n_touch - 0.1,
        float(sampling_df['n_drugs'].max()) * 0.87,
        f'Touchstone core ({n_touch} lines, ≥{min_touch:,} drugs)  |  '
        f'Non-Touchstone ({n_total - n_touch} lines, ≤{max_nontouch:,} drugs)',
        fontsize=9.0, fontweight='bold', color='#222222', va='top', ha='left',
        bbox=dict(boxstyle='round,pad=0.28', facecolor='white', edgecolor='#cccccc', alpha=0.92),
    )

    # Annotate key strict #1 and ChEMBL-matched lines (staggered non-overlapping callouts)
    ymax_a = float(sampling_df['n_drugs'].max())
    key_specs = {
        'MCF7':    (4,   0.78 * ymax_a, 'BRCA / LumA matched', DARK_BLUE),
        'HT29':    (11,  0.60 * ymax_a, 'COAD matched', DARK_BLUE),
        'HEPG2':   (17,  0.43 * ymax_a, 'LIHC #1 & matched', DARK_BLUE),
        'NEU':     (22,  0.26 * ymax_a, 'ALS #1', DARK_BLUE),
        'NCIH596': (34,  0.34 * ymax_a, 'Asthma / IPF / BRCA #1 (6 h only)', DARK_RED),
        'HUH7':    (47,  0.19 * ymax_a, 'LIHC alt. line', DARK_BLUE),
        'CL34':    (58,  0.30 * ymax_a, 'COAD #1 (6 h only)', DARK_RED),
    }
    cell_to_idx = {r.cell_id: i for i, r in enumerate(sampling_df.itertuples())}
    cell_to_n = dict(zip(sampling_df['cell_id'], sampling_df['n_drugs']))
    for cell, (x_txt, y_txt, desc, col) in key_specs.items():
        xi = cell_to_idx[cell]
        yi = int(cell_to_n[cell])
        ax_a.annotate(
            f'{cell} ({yi:,})\n{desc}',
            xy=(xi, yi),
            xytext=(x_txt, y_txt),
            fontsize=7.8,
            fontweight='bold',
            color=col,
            ha='center',
            va='bottom',
            arrowprops=dict(arrowstyle='->', color=col, lw=1.0, shrinkA=2, shrinkB=2),
            bbox=dict(boxstyle='round,pad=0.18', facecolor='white', edgecolor=col, lw=0.7, alpha=0.92),
            zorder=5,
        )

    ax_a.set_xticks(x)
    ax_a.set_xticklabels(sampling_df['cell_id'].tolist(), rotation=90, fontsize=6.6)
    for tl, cell in zip(ax_a.get_xticklabels(), sampling_df['cell_id']):
        if cell in key_specs:
            tl.set_fontweight('bold')
            tl.set_color(key_specs[cell][3])
    ax_a.set_xlim(-0.8, n_total - 0.2)
    ax_a.set_ylim(0, float(sampling_df['n_drugs'].max()) * 1.12)
    ax_a.set_ylabel('Unique LINCS drugs\n(dose > 0, 6 h / 24 h)')
    ax_a.set_title(
        f'A) LINCS L1000 drug coverage across all {n_total} cell lines '
        f'({n_24h} with 24 h / ref. instances, {n_6h_only} 6 h-only with 0 ref., {n_zero} with 0 kept)',
        fontweight='bold', loc='left',
    )
    lfs_style.grid(ax_a, axis='y')
    handles_a = [
        Patch(facecolor=DARK_BLUE, label=f'Has 24 h & 10 µM/24 h ref. instances (n = {n_24h})'),
        Patch(facecolor=DARK_RED, label=f'6 h-only, 0 ref. instances (n = {n_6h_only})'),
        Patch(facecolor=MUTED_GREY, label=f'0 kept instances at dose > 0, 6/24 h (n = {n_zero})'),
    ]
    ax_a.legend(handles=handles_a, loc='upper right', fontsize=8.3, frameon=True, framealpha=0.92)

    # --- Panel B: 7 sub-panels (disease correlation vs log10 unique LINCS drugs) ---
    panel_order = [
        (1, 0, 'als_NYGC', 'ALS (NYGC)', None),
        (1, 1, 'ipf', 'IPF', None),
        (1, 2, 'asthma_GSE152004', 'Asthma (GSE152004)', None),
        (2, 0, 'BRCA_LumA', 'TCGA BRCA_LumA', ['MCF7']),
        (2, 1, 'BRCA', 'TCGA BRCA (bulk)', ['MCF7']),
        (2, 2, 'LIHC', 'TCGA LIHC', ['HEPG2', 'HUH7']),
        (2, 3, 'COAD', 'TCGA COAD', ['HT29']),
    ]
    samp_idx = sampling_df.set_index('cell_id')

    for row_i, col_i, dis, title, matched_list in panel_order:
        ax = fig.add_subplot(gs[row_i, col_i])
        wdf = weights_by_dis[dis].copy()
        wdf['n_drugs'] = wdf['lincs_cell_id'].map(samp_idx['n_drugs']).fillna(0).astype(int)
        wdf['is_6h_only'] = wdf['lincs_cell_id'].map(samp_idx['is_6h_only']).fillna(False)
        wdf_pos = wdf[wdf['n_drugs'] > 0].copy()

        # Shade sparse non-Touchstone region (< SPARSE_DRUG_CUTOFF drugs)
        ax.axvspan(5, SPARSE_DRUG_CUTOFF, color='#FDECEC', alpha=0.55, zorder=1)
        ax.axvline(SPARSE_DRUG_CUTOFF, color=DARK_RED, ls=':', lw=0.9, alpha=0.75, zorder=2)

        m6 = wdf_pos['is_6h_only'].values
        ax.scatter(wdf_pos.loc[~m6, 'n_drugs'], wdf_pos.loc[~m6, 'cor'], s=22, color=DARK_BLUE,
                   alpha=0.68, edgecolors='white', lw=0.3, zorder=3)
        ax.scatter(wdf_pos.loc[m6, 'n_drugs'], wdf_pos.loc[m6, 'cor'], s=22, color=DARK_RED,
                   alpha=0.68, edgecolors='white', lw=0.3, zorder=3)

        # Highlight strict #1 line
        top1_row = wdf.sort_values('cor', ascending=False).iloc[0]
        top1_c = str(top1_row['lincs_cell_id'])
        top1_n = int(top1_row['n_drugs'])
        top1_r = float(top1_row['cor'])
        ax.scatter([top1_n], [top1_r], s=115, marker='*', color=RED, edgecolors='#111111', lw=0.7, zorder=6)

        # Highlight matched validation line(s)
        matched_set = set(matched_list or [])
        for mc in (matched_list or []):
            mrow = wdf[wdf['lincs_cell_id'] == mc]
            if len(mrow):
                mn = int(mrow['n_drugs'].iloc[0])
                mr = float(mrow['cor'].iloc[0])
                ax.scatter([mn], [mr], s=65, marker='D', color=BLUE, edgecolors='#111111', lw=0.8, zorder=5)
                if mc != top1_c:
                    if dis == 'LIHC' and mc == 'HUH7':
                        dx_off, dy_off, ha_m, va_m = 0, 10, 'center', 'bottom'
                    elif mn > 1000:
                        dx_off, dy_off, ha_m, va_m = -8, 8, 'right', 'bottom'
                    else:
                        dx_off, dy_off, ha_m, va_m = 8, 8, 'left', 'bottom'
                    ax.annotate(
                        f'{mc} (n={mn:,}, r={mr:.2f})',
                        xy=(mn, mr), xytext=(dx_off, dy_off), textcoords='offset points',
                        fontsize=7.2, fontweight='bold', color=DARK_BLUE, ha=ha_m, va=va_m,
                        bbox=dict(boxstyle='round,pad=0.14', facecolor='white', edgecolor=DARK_BLUE, lw=0.6, alpha=0.90),
                        zorder=7,
                    )

        # Annotate strict #1
        top_lbl = (
            f'#1 & matched: {top1_c}\n(n={top1_n:,}, r={top1_r:.2f})'
            if top1_c in matched_set
            else f'#1: {top1_c} (n={top1_n:,}, r={top1_r:.2f})'
        )
        dx_t = -8 if top1_n >= 500 else 7
        ha_t = 'right' if top1_n >= 500 else 'left'
        dy_t = -14 if top1_c in matched_set else -12
        ax.annotate(
            top_lbl,
            xy=(top1_n, top1_r), xytext=(dx_t, dy_t), textcoords='offset points',
            fontsize=7.2, fontweight='bold', color=DARK_RED if top1_c not in matched_set else DARK_BLUE,
            ha=ha_t, va='top',
            bbox=dict(boxstyle='round,pad=0.14', facecolor='white',
                      edgecolor=DARK_RED if top1_c not in matched_set else DARK_BLUE, lw=0.6, alpha=0.92),
            zorder=7,
        )

        ax.set_xscale('log')
        ax.set_xlim(6, 12000)
        y_lo = float(wdf_pos['cor'].min()) - 0.04
        y_hi = float(wdf_pos['cor'].max()) + 0.085
        ax.set_ylim(y_lo, y_hi)
        ax.set_title(title, fontweight='bold', fontsize=9.8)
        if col_i == 0:
            ax.set_ylabel('Disease similarity (Spearman r)')
        if row_i == 2 or (row_i == 1 and col_i in (0, 1, 2)):
            ax.set_xlabel('Unique LINCS drugs (log scale)')
        lfs_style.grid(ax, axis='both')

    # Legend slot at gs[1, 3]
    ax_leg = fig.add_subplot(gs[1, 3])
    ax_leg.axis('off')
    handles_b = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor=DARK_BLUE, markersize=6.5,
               label='Cell line with 24 h / ref. instances'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor=DARK_RED, markersize=6.5,
               label='6 h-only cell line (0 ref. instances)'),
        Line2D([0], [0], marker='*', color='w', markerfacecolor=RED, markeredgecolor='#111111',
               markersize=12, label='Strict #1 correlated line (64-line weights)'),
        Line2D([0], [0], marker='D', color='w', markerfacecolor=BLUE, markeredgecolor='#111111',
               markersize=8, label='Matched ChEMBL IC50 validation line'),
        Patch(facecolor='#FDECEC', edgecolor=DARK_RED, ls=':', lw=0.9,
              label=f'Sparse non-Touchstone (<{SPARSE_DRUG_CUTOFF} drugs)'),
    ]
    n_weighted = len(next(iter(weights_by_dis.values())))
    ax_leg.legend(
        handles=handles_b, loc='center', fontsize=8.5, frameon=True,
        title=f'B) Disease correlation vs drug sampling\n({n_weighted} weighted LINCS lines; {n_zero} line has 0 kept drugs)',
        title_fontsize=8.8,
    )

    fig.suptitle(
        'LINCS L1000 cell-line drug sampling cliff and strict #1 line placement across core diseases',
        fontsize=12.5, fontweight='bold', y=0.985,
    )
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    out_png = IMG_DIR / 'task2_l1000_cell_line_drug_sampling.png'
    fig.savefig(out_png, dpi=220, bbox_inches='tight')
    plt.close(fig)
    print(f'Wrote {out_png}', flush=True)


# ---------------------------------------------------------------------------
# Part B & C: Compute 28 srges_71off blocks, silent offset check, append & eval
# ---------------------------------------------------------------------------

def run_parts_b_and_c(md, cs_runs_df, mith_sig_used, ic50_panels):
    print('\n=== Part B.1 & Part C: Computing 28 srges_71off blocks & offset before/after check ===', flush=True)
    tcga_used = pd.read_csv(B_DIR / 'tcga_wsRGES_cs_runs_used.tsv', sep='\t')
    luma_used = pd.read_csv(B_DIR / 'brca_lumA_wsRGES_cs_runs_used.tsv', sep='\t')

    # Snapshot pre-existing rows BEFORE any edits
    pd_files = {
        'tcga_corr': B_DIR / 'tcga_wsRGES_per_drug_corrected.tsv',
        'luma_corr': B_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv',
        'tcga_bcr': B_DIR / 'tcga_wsRGES_per_drug_DEG__binchen_r.tsv',
        'luma_bcr': B_DIR / 'brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv',
    }
    pre_pd = {}
    for k, path in pd_files.items():
        df = pd.read_csv(path, sep='\t')
        pre_pd[k] = df[df['collapse'] != 'sRGES_MBL_71off'].reset_index(drop=True)

    s7_path = B_DIR / 'step7_tcga_ic50_all_models.tsv'
    pre_s7_full = pd.read_csv(s7_path, sep='\t')
    pre_s7_non71 = pre_s7_full[pre_s7_full['collapse'] != 'sRGES_MBL_71off'].reset_index(drop=True)
    assert len(pre_s7_non71) == 408, f'Expected 408 pre-existing Step 7 rows, got {len(pre_s7_non71)}'

    new_blocks = {'tcga_corr': [], 'luma_corr': [], 'tcga_bcr': [], 'luma_bcr': []}
    offset_check_rows = []
    worst_srges_recomp_corr = 0.0
    worst_srges_recomp_bcr = 0.0
    n_srges_checked_corr = 0
    n_srges_checked_bcr = 0

    panels_by_cancer = {}
    for pid, cancer, line, src, _lbl in SINGLE_LINE_TCGA_PANELS:
        panels_by_cancer.setdefault(cancer, []).append((pid, line, src))

    for cancer in CORE_TCGA:
        vline = MATCHED_LINE[cancer]
        corr_key = 'luma_corr' if cancer == 'BRCA_LumA' else 'tcga_corr'
        bcr_key = 'luma_bcr' if cancer == 'BRCA_LumA' else 'tcga_bcr'
        st_corr = pre_pd[corr_key]
        st_bcr = pre_pd[bcr_key]

        for rep in REPS_6:
            inst = load_71line_instances(
                cancer, rep,
                tcga_used=tcga_used, luma_used=luma_used,
                cs_runs_df=cs_runs_df, mith_sig_used=mith_sig_used,
            )
            x = enrich_instances(inst, md)

            vars_corr, diffs_corr = compute_single_line_variants(x, vline, 'corrected')
            vars_bcr, _diffs_bcr = compute_single_line_variants(x, vline, 'binchen_r')

            # Sanity-check our recomputed sRGES_MBL against stored sRGES_MBL
            st_s = st_corr[
                (st_corr['cancer'] == cancer) & (st_corr['config'] == rep) & (st_corr['collapse'] == 'sRGES_MBL')
            ].set_index(DRUG)['score']
            cur_s = vars_corr['sRGES_MBL'].set_index(DRUG)['score']
            assert set(st_s.index) == set(cur_s.index), (cancer, rep, len(st_s), len(cur_s))
            worst_srges_recomp_corr = max(worst_srges_recomp_corr, float((st_s - cur_s.reindex(st_s.index)).abs().max()))
            n_srges_checked_corr += 1

            # Ensure sRGES_MBL_71off and sRGES_MBL cover the exact same drug set & n_instances
            s71_idx = vars_corr['sRGES_MBL_71off'].set_index(DRUG)
            s1_idx = vars_corr['sRGES_MBL'].set_index(DRUG)
            assert set(s71_idx.index) == set(s1_idx.index), (cancer, rep)
            assert (s71_idx['n_instances'] == s1_idx.loc[s71_idx.index, 'n_instances']).all(), (cancer, rep)

            new_blocks[corr_key].append(
                vars_corr['sRGES_MBL_71off'].assign(cancer=cancer, config=rep)[PD_COLS]
            )

            if rep == 'DEG':
                st_sb = st_bcr[
                    (st_bcr['cancer'] == cancer) & (st_bcr['config'] == 'DEG') & (st_bcr['collapse'] == 'sRGES_MBL')
                ].set_index(DRUG)['score']
                cur_sb = vars_bcr['sRGES_MBL'].set_index(DRUG)['score']
                assert set(st_sb.index) == set(cur_sb.index), (cancer, 'DEG__binchen_r')
                worst_srges_recomp_bcr = max(
                    worst_srges_recomp_bcr, float((st_sb - cur_sb.reindex(st_sb.index)).abs().max())
                )
                n_srges_checked_bcr += 1
                new_blocks[bcr_key].append(
                    vars_bcr['sRGES_MBL_71off'].assign(cancer=cancer, config='DEG')[PD_COLS]
                )

            # Part C: before/after offset comparison (binchen_r vs corrected) on sRGES_MBL and sRGES_MBL_71off
            for coll in ('sRGES_MBL', 'sRGES_MBL_71off'):
                sc_c = vars_corr[coll].set_index(DRUG)['score']
                sc_b = vars_bcr[coll].set_index(DRUG)['score'].reindex(sc_c.index)
                rho_all = float(spearmanr(sc_c.values, sc_b.values).statistic)
                max_d_all = float((sc_c - sc_b).abs().max())
                d_off = diffs_corr[coll]

                for pid, line, src in panels_by_cancer[cancer]:
                    ic50 = ic50_panels[pid]
                    sh = sc_c.index.intersection(ic50.index).sort_values()
                    r_b = float(spearmanr(sc_b[sh].values, ic50[sh].values).statistic)
                    r_c = float(spearmanr(sc_c[sh].values, ic50[sh].values).statistic)
                    dr = r_c - r_b
                    rho_sh = float(spearmanr(sc_c[sh].values, sc_b[sh].values).statistic)
                    max_d_sh = float((sc_c[sh] - sc_b[sh]).abs().max())
                    offset_check_rows.append({
                        'panel': pid,
                        'cancer': cancer,
                        'cell_line': line,
                        'ic50_source': src,
                        'config': rep,
                        'collapse': coll,
                        'n_drugs_all': int(len(sc_c)),
                        'spearman_scores_all': rho_all,
                        'max_abs_delta_score_all': max_d_all,
                        'n_drugs_ic50': int(len(sh)),
                        'spearman_scores_ic50': rho_sh,
                        'max_abs_delta_score_ic50': max_d_sh,
                        'rho_ic50_binchen_r': r_b,
                        'rho_ic50_corrected': r_c,
                        'delta_rho_ic50': dr,
                        'abs_delta_rho_ic50': abs(dr),
                        'off_high_24': float(d_off.get('high 24', np.nan)),
                        'off_high_6': float(d_off.get('high 6', np.nan)),
                        'off_low_24': float(d_off.get('low 24', np.nan)),
                        'off_low_6': float(d_off.get('low 6', np.nan)),
                        'exceeds_report_threshold': bool(
                            abs(dr) >= OFFSET_REPORT_RHO_TH
                            or rho_all <= OFFSET_REPORT_SCORE_RHO_TH
                            or rho_sh <= OFFSET_REPORT_SCORE_RHO_TH
                        ),
                    })
            print(f'  Computed {cancer} | {rep} ({vline}): srges_71off n={len(s71_idx)} drugs', flush=True)

    add_check(
        'PartB_srges_recomp',
        f'Recomputed corrected srges matches stored srges ({n_srges_checked_corr} blocks)',
        worst_srges_recomp_corr,
        worst_srges_recomp_corr <= CHECK_TOL,
        f'{n_srges_checked_corr} blocks checked',
    )
    add_check(
        'PartB_srges_recomp',
        f'Recomputed binchen_r srges matches stored DEG__binchen_r srges ({n_srges_checked_bcr} blocks)',
        worst_srges_recomp_bcr,
        worst_srges_recomp_bcr <= CHECK_TOL,
        f'{n_srges_checked_bcr} blocks checked',
    )

    # Write Part C table
    off_df = pd.DataFrame(offset_check_rows)
    off_path = OUT_DIR / 'task2_offset_before_after_check.tsv'
    off_df.to_csv(off_path, sep='\t', index=False, float_format='%.6g')
    max_dr = float(off_df['abs_delta_rho_ic50'].max())
    min_score_rho_all = float(off_df['spearman_scores_all'].min())
    min_score_rho_ic50 = float(off_df['spearman_scores_ic50'].min())
    n_exceed = int(off_df['exceeds_report_threshold'].sum())
    print(
        f'\nWrote {off_path} ({len(off_df)} rows) | '
        f'max |Δρ_IC50|={max_dr:.4f}, min ρ(scores, all)={min_score_rho_all:.5f}, '
        f'min ρ(scores, IC50)={min_score_rho_ic50:.5f}, exceeding threshold={n_exceed}',
        flush=True,
    )

    # Non-destructive append of all 28 srges_71off blocks
    n_blocks_written = sum(len(v) for v in new_blocks.values())
    assert n_blocks_written == 28, f'Expected 28 blocks, got {n_blocks_written}'
    for k, path in pd_files.items():
        add_df = pd.concat(new_blocks[k], ignore_index=True)
        append_new_blocks(path, add_df)
        post = pd.read_csv(path, sep='\t')
        post_non71 = post[post['collapse'] != 'sRGES_MBL_71off'].reset_index(drop=True)
        pd.testing.assert_frame_equal(
            post_non71, pre_pd[k], check_exact=False, rtol=1e-12, atol=1e-15, check_dtype=False
        )
        max_num_diff = float((post_non71['score'] - pre_pd[k]['score']).abs().max())
        add_check(
            'PartB_non_destructive',
            f'Pre-existing rows unchanged in {path.name} ({len(pre_pd[k])} rows)',
            max_num_diff,
            max_num_diff <= CHECK_TOL and len(post_non71) == len(pre_pd[k]),
            f'appended {len(new_blocks[k])} srges_71off blocks ({len(add_df)} rows)',
        )

    # Re-run Step 7, Step 7d, and Coverage Matrix
    print('\n=== Part B.2: Re-running Step 7, Step 7d, and Coverage Matrix ===', flush=True)
    s7.main()
    post_s7 = pd.read_csv(s7_path, sep='\t')
    post_s7_non71 = post_s7[post_s7['collapse'] != 'sRGES_MBL_71off'].reset_index(drop=True)
    assert len(post_s7_non71) == 408, len(post_s7_non71)
    assert len(post_s7) == 408 + 35, f'Expected 443 Step 7 rows, got {len(post_s7)}'
    pd.testing.assert_frame_equal(post_s7_non71, pre_s7_non71, check_exact=True)
    n_pre_s7 = len(pre_s7_non71)
    add_check(
        'PartB_step7',
        f'All {n_pre_s7} pre-existing rows in step7_tcga_ic50_all_models.tsv bit-identical',
        0.0,
        True,
        f'total rows: {len(post_s7)} ({n_pre_s7} pre-existing + {len(post_s7) - n_pre_s7} srges_71off)',
    )

    s7d.main()
    cov_matrix.main()

    return post_s7, off_df


def build_part_b_comparison_and_plot(s7_df, ic50_panels, audit_df):
    print('\n=== Part B.3: Unified Single-Line TCGA IC50 Comparison Table & Plot ===', flush=True)
    tcga_corr = pd.read_csv(B_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', sep='\t')
    luma_corr = pd.read_csv(B_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', sep='\t')
    tcga_bcr = pd.read_csv(B_DIR / 'tcga_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')
    luma_bcr = pd.read_csv(B_DIR / 'brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')
    for d in (tcga_bcr, luma_bcr):
        if 'config' not in d:
            d['config'] = 'DEG'

    keep_colls = ('sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL', 'wsRGES', 'sRGES_published')
    keep_cfgs = ('BinChen2017_published', 'DEG', 'DEG__binchen_r', 'mith', 'mith_LM', 'mith_pw', 'mith_pw_filt', 'mith_sig')
    pids = [p[0] for p in SINGLE_LINE_TCGA_PANELS]

    sub = s7_df[
        s7_df['panel'].isin(pids) & s7_df['collapse'].isin(keep_colls) & s7_df['config'].isin(keep_cfgs)
    ].copy().reset_index(drop=True)

    # Add paired delta_r_vs_srges_1line (for srges_71off) and delta_r_vs_wsRGES_same_rep (for single-line collapses)
    extra = []
    for _, r in sub.iterrows():
        pid, cancer, cfg, coll = r['panel'], r['cancer'], r['config'], r['collapse']
        ic50 = ic50_panels[pid]
        if cfg == 'BinChen2017_published':
            extra.append((np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan))
            continue
        if cfg == 'DEG__binchen_r':
            sc = luma_bcr if cancer == 'BRCA_LumA' else tcga_bcr[tcga_bcr['cancer'] == cancer]
            cfg_key = 'DEG'
        else:
            sc = luma_corr[luma_corr['cancer'] == 'BRCA_LumA'] if cancer == 'BRCA_LumA' else tcga_corr[tcga_corr['cancer'] == cancer]
            cfg_key = cfg

        s_cur = s7.series(sc, cfg_key, coll)
        if coll == 'sRGES_MBL_71off':
            s_1 = s7.series(sc, cfg_key, 'sRGES_MBL')
            n1, _r1, d1, lo1, hi1, f1 = s7.delta_ci(s_cur, s_1, ic50)
        else:
            n1, d1, lo1, hi1 = (np.nan,) * 4

        if coll in ('sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL'):
            s_w = s7.series(sc, cfg_key, 'wsRGES')
            nw, _rw, dw, low, hiw, fw = s7.delta_ci(s_cur, s_w, ic50)
        else:
            nw, dw, low, hiw = (np.nan,) * 4

        extra.append((n1, d1, lo1, hi1, nw, dw, low, hiw))

    extra_cols = [
        'n_shared_srges_1line', 'delta_r_71off_minus_1line', 'delta_71off_ci_lo', 'delta_71off_ci_hi',
        'n_shared_wsRGES_same_rep', 'delta_r_minus_wsRGES_same_rep', 'delta_wsRGES_ci_lo', 'delta_wsRGES_ci_hi',
    ]
    for c_name, vals in zip(extra_cols, zip(*extra)):
        sub[c_name] = vals

    panel_rank = {p: i for i, p in enumerate(pids)}
    cfg_rank = {c: i for i, c in enumerate(keep_cfgs)}
    coll_rank = {c: i for i, c in enumerate(keep_colls)}
    sub = sub.assign(
        _pr=sub['panel'].map(panel_rank),
        _cr=sub['config'].map(cfg_rank),
        _kr=sub['collapse'].map(coll_rank),
    ).sort_values(['_pr', '_cr', '_kr']).drop(columns=['_pr', '_cr', '_kr']).reset_index(drop=True)

    out_tsv = OUT_DIR / 'task2_single_line_tcga_ic50_comparison.tsv'
    sub.to_csv(out_tsv, sep='\t', index=False, float_format='%.6g')
    print(f'Wrote {out_tsv} ({len(sub)} rows)', flush=True)

    # --- Plot: 2x3 forest/dot plot across the 5 evaluable panels + legend panel ---
    lfs_style.apply(**{'font.size': 9.5, 'axes.titlesize': 10.2, 'axes.labelsize': 9.5})
    BLUE, RED = lfs_style.BEFORE, lfs_style.AFTER
    coll_specs = [
        ('sRGES_MBL',       'sRGES_MBL (1-line off.)',  'o', '#0000FF',  0.24),
        ('sRGES_MBL_71off', 'sRGES_MBL_71off (71-line off.)', 's', '#2E86C1',  0.08),
        ('best_MBL',        'best_MBL (matched line)',  '^', '#7D3C98', -0.08),
        ('wsRGES',      'wsRGES (64-line)',     'D', '#FF0000', -0.24),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(16.5, 10.5), sharey=True)
    axes_flat = axes.ravel()
    y_base = np.arange(len(REPS_6))[::-1]

    for idx, (pid, cancer, line, src, label) in enumerate(SINGLE_LINE_TCGA_PANELS):
        ax = axes_flat[idx]
        p_df = sub[sub['panel'] == pid]
        bc_row = p_df[p_df['config'] == 'BinChen2017_published'].iloc[0]
        bc_r = float(bc_row['spearman_r'])
        bc_lo = float(bc_row['r_ci_lo'])
        bc_hi = float(bc_row['r_ci_hi'])
        bc_n = int(bc_row['n_drugs'])

        ax.axvline(0.0, color='0.35', lw=0.85, zorder=1)
        ax.axvspan(bc_lo, bc_hi, color='#FADBD8', alpha=0.35, zorder=1)
        ax.axvline(bc_r, color='#C0392B', ls='--', lw=1.25, zorder=2)

        n_single = int(p_df[(p_df['config'] == 'DEG') & (p_df['collapse'] == 'sRGES_MBL')]['n_drugs'].iloc[0])
        n_ws = int(p_df[(p_df['config'] == 'DEG') & (p_df['collapse'] == 'wsRGES')]['n_drugs'].iloc[0])

        for yi, rep in zip(y_base, REPS_6):
            if yi > 0:
                ax.axhline(yi - 0.5, color='#E5E8EC', lw=0.7, zorder=1)
            for coll, _clab, mk, col, dy in coll_specs:
                h = p_df[(p_df['config'] == rep) & (p_df['collapse'] == coll)]
                if not len(h):
                    continue
                r0 = h.iloc[0]
                rv, lo, hi = float(r0['spearman_r']), float(r0['r_ci_lo']), float(r0['r_ci_hi'])
                ax.errorbar(
                    rv, yi + dy,
                    xerr=[[rv - lo], [hi - rv]],
                    fmt=mk, color=col, ms=5.5, elinewidth=1.15, capsize=2.2, zorder=4,
                )

        ax.set_yticks(y_base)
        ax.set_yticklabels(list(REPS_6), fontsize=9.2, fontweight='bold')
        x_lo_all = min(float(sub['r_ci_lo'].min()), -0.20) - 0.05
        x_hi_all = max(float(sub['r_ci_hi'].max()), 0.85) + 0.05
        ax.set_xlim(x_lo_all, x_hi_all)
        ax.set_ylim(-0.55, len(REPS_6) - 0.45)
        ax.set_xlabel('Spearman ρ (score, IC50) with 95% bootstrap CI')
        ax.set_title(
            f'{label}\n(single-line n={n_single}, wsRGES n={n_ws}; Chen 2017 ρ={bc_r:.2f}, n={bc_n})',
            fontsize=9.3, fontweight='bold',
        )
        lfs_style.grid(ax, axis='x')

    # Legend in 6th slot
    ax_leg = axes_flat[5]
    ax_leg.axis('off')
    handles = [
        Line2D([0], [0], marker=mk, color=col, lw=1.2, ms=7, label=clab)
        for _c, clab, mk, col, _dy in coll_specs
    ]
    handles.append(
        Line2D([0], [0], color='#C0392B', ls='--', lw=1.4, label='Chen 2017 published sRGES (95% CI shaded)')
    )
    huh7_sd8 = int(audit_df.loc[audit_df['benchmark_panel'] == 'LIHC__HUH7__SD8', 'matched_val_overlap'].iloc[0])
    huh7_c37 = int(audit_df.loc[audit_df['benchmark_panel'] == 'LIHC__HUH7__ChEMBL37', 'matched_val_overlap'].iloc[0])
    ax_leg.legend(
        handles=handles, loc='center', fontsize=9.8, frameon=True,
        title=(f'Matched-line vs 64-line collapses\n({len(REPS_6)} representations, corrected offsets)\n'
               f'LIHC → HUH7 excluded (n = {huh7_sd8} SD8, n = {huh7_c37} ChEMBL 37)'),
        title_fontsize=9.2,
    )

    fig.suptitle(
        'TCGA ChEMBL-matched single-line IC50 validation: sRGES_MBL, sRGES_MBL_71off, best_MBL vs 64-line wsRGES',
        fontsize=12.5, fontweight='bold',
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out_png = IMG_DIR / 'task2_single_line_tcga_ic50.png'
    fig.savefig(out_png, dpi=220, bbox_inches='tight')
    plt.close(fig)
    print(f'Wrote {out_png}', flush=True)
    return sub


# ---------------------------------------------------------------------------
# Part E: Truly Independent Pure-NumPy/Pandas Verification Checks
# ---------------------------------------------------------------------------

def _independent_srges_71off_from_raw(disease_run_id, run_id_map, val_line, mode):
    """
    Pure-NumPy/pandas recomputation of srges_71off directly from raw CS .tsv files
    and LINCS metadata, without calling sRGES.py or loader.load_cs_run.
    """
    md_raw = pd.read_csv(conf.LINCS_METADATA_PATH, dtype={'id': str})[
        ['id', DRUG, 'cell_id', 'pert_dose', 'pert_time']
    ]
    md_raw['pert_dose'] = pd.to_numeric(md_raw['pert_dose'], errors='coerce')
    md_raw['pert_time'] = pd.to_numeric(md_raw['pert_time'], errors='coerce')

    out_dir = conf.CS_DIR / 'output' / disease_run_id
    frames = []
    for _cell, rid in run_id_map.items():
        df = pd.read_csv(out_dir / f'{rid}.tsv', sep='\t', usecols=['LINCS_id', 'connectivity_score'])
        df['LINCS_id'] = df['LINCS_id'].astype(str)
        df['connectivity_score'] = pd.to_numeric(df['connectivity_score'], errors='coerce')
        frames.append(df)
    all_cs = pd.concat(frames, ignore_index=True)

    m = all_cs.merge(md_raw, left_on='LINCS_id', right_on='id', how='inner')
    m = m.dropna(subset=['connectivity_score', 'pert_dose', 'pert_time', DRUG, 'cell_id'])
    m = m[(m['pert_dose'] > 0) & (m['pert_time'].isin([6, 24]))].copy()

    # Build (drug, cell_id) pairs manually where x is reference (10 uM, 24 h) and id_x != id_y
    ref = m[(m['pert_dose'] == 10.0) & (m['pert_time'] == 24.0)][
        ['id', DRUG, 'cell_id', 'connectivity_score']
    ]
    oth = m[['id', DRUG, 'cell_id', 'connectivity_score', 'pert_dose', 'pert_time']]
    pairs = ref.merge(oth, on=[DRUG, 'cell_id'], suffixes=('_x', '_y'))
    pairs = pairs[pairs['id_x'] != pairs['id_y']].copy()

    diff_val = pairs['connectivity_score_x'].to_numpy(float) - pairs['connectivity_score_y'].to_numpy(float)
    d_bin = np.where(pairs['pert_dose'].to_numpy(float) < 10.0, 'low', 'high')
    t_str = pairs['pert_time'].to_numpy(int).astype(str)
    buckets = np.char.add(np.char.add(d_bin, ' '), t_str)

    offsets = {}
    for b in ('high 24', 'high 6', 'low 24', 'low 6'):
        mask = buckets == b
        offsets[b] = float(diff_val[mask].mean()) if mask.any() else 0.0

    # Score val_line only
    vl = m[m['cell_id'] == val_line].copy()
    scores = vl['connectivity_score'].to_numpy(float).copy()
    d_low = vl['pert_dose'].to_numpy(float) < 10.0
    t_short = vl['pert_time'].to_numpy(float) < 24.0

    if mode == 'corrected':
        scores[t_short & d_low] += offsets['low 6']
        scores[(~t_short) & d_low] += offsets['low 24']
        scores[t_short & (~d_low)] += offsets['high 6']
    elif mode == 'binchen_r':
        scores[t_short & d_low] += offsets['low 6']
        scores[(~t_short) & d_low] += offsets['high 6']
        scores[t_short & (~d_low)] += offsets['high 24']
    else:
        raise ValueError(mode)

    vl['adj_score'] = scores
    return vl.groupby(DRUG)['adj_score'].mean()


def run_part_e_independent_checks(cs_runs_df, mith_sig_used, als_neu_cache):
    print('\n=== Part E: Truly Independent Pure-NumPy/Pandas Verification Checks ===', flush=True)
    tcga_used = pd.read_csv(B_DIR / 'tcga_wsRGES_cs_runs_used.tsv', sep='\t')
    luma_used = pd.read_csv(B_DIR / 'brca_lumA_wsRGES_cs_runs_used.tsv', sep='\t')

    tcga_corr = pd.read_csv(B_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', sep='\t')
    luma_corr = pd.read_csv(B_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', sep='\t')
    tcga_bcr = pd.read_csv(B_DIR / 'tcga_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')

    def run_map_for(disease, rep):
        if rep == 'mith_sig':
            sub = mith_sig_used[(mith_sig_used['disease'] == disease) & (mith_sig_used['cell_line'] != 'all')]
            return f'{disease}_mithsig', dict(zip(sub['cell_line'], sub['cs_run_id']))
        if rep == 'mith_pw_filt':
            dis_id = f'{disease}_pwfilt'
            sub = cs_runs_df[(cs_runs_df['disease_run_id'] == dis_id) & (cs_runs_df['CS_METHOD'] == 'bin_chen')]
            sub = sub[sub['drug_run_id'].str.endswith('_LM', na=False)]
            return dis_id, dict(zip(sub['drug_run_id'].str[:-3], sub['cs_run_id']))
        if disease == 'BRCA_LumA':
            sub = luma_used[(luma_used['config'] == rep) & (luma_used['cell_line'] != 'all')]
            return 'BRCA_LumA', dict(zip(sub['cell_line'], sub['cs_run_id']))
        sub = tcga_used[(tcga_used['cancer'] == disease) & (tcga_used['config'] == rep)]
        return disease, dict(zip(sub['cell_line'], sub['cs_run_id']))

    cases = [
        ('BRCA_LumA', 'mith_sig', 'MCF7', 'corrected', luma_corr, 'mith_sig'),
        ('BRCA_LumA', 'DEG', 'MCF7', 'corrected', luma_corr, 'DEG'),
        ('LIHC', 'mith_pw_filt', 'HEPG2', 'corrected', tcga_corr, 'mith_pw_filt'),
        ('COAD', 'DEG', 'HT29', 'binchen_r', tcga_bcr, 'DEG'),
    ]
    for cancer, rep, vline, mode, stored_df, stored_cfg in cases:
        dis_dir, rmap = run_map_for(cancer, rep)
        assert len(rmap) == 71, (cancer, rep, len(rmap))
        indep = _independent_srges_71off_from_raw(dis_dir, rmap, vline, mode)
        st = stored_df[
            (stored_df['cancer'] == cancer)
            & (stored_df['config'] == stored_cfg)
            & (stored_df['collapse'] == 'sRGES_MBL_71off')
        ].set_index(DRUG)['score']
        assert set(indep.index) == set(st.index), (cancer, rep, mode, len(indep), len(st))
        max_d = float((indep - st.reindex(indep.index)).abs().max())
        lbl = f'{cancer} | {rep} ({mode}) | {vline}'
        add_check(
            'PartE_independent_raw',
            f'Pure-NumPy/pandas srges_71off from raw CS files: {lbl}',
            max_d,
            max_d <= CHECK_TOL,
            f'n={len(st)} drugs, 71 raw files read directly (no sRGES.py)',
        )

    # Independent check on als_NYGC | mith_sig | NEU
    dis_dir, rmap = run_map_for('als_NYGC', 'mith_sig')
    indep_als = _independent_srges_71off_from_raw(dis_dir, rmap, 'NEU', 'corrected')
    st_als = als_neu_cache['mith_sig'].set_index(DRUG)['score']
    assert set(indep_als.index) == set(st_als.index)
    max_d_als = float((indep_als - st_als.reindex(indep_als.index)).abs().max())
    add_check(
        'PartE_independent_raw',
        'Pure-NumPy/pandas srges_71off from raw CS files: als_NYGC | mith_sig (corrected) | NEU',
        max_d_als,
        max_d_als <= CHECK_TOL,
        f'n={len(st_als)} drugs, 71 raw files read directly (no sRGES.py)',
    )

    # Coverage matrix core-7 invariants
    mat = pd.read_csv(OUT_DIR / 'netcos_all_models_coverage_matrix.tsv', sep='\t')
    core = mat[mat['disease'].isin(CORE_DISEASES)]
    vc = core['status'].value_counts().to_dict()
    n_eval = int(vc.get('eval', 0))
    n_ro = int(vc.get('run_only', 0))
    n_raw = int(vc.get('raw_cs', 0))
    n_nr = int(vc.get('not_run', 0))
    n_na = int(vc.get('na', 0))
    ok_cov = (n_eval == 399 and n_ro == 0 and n_raw == 0 and n_nr == 0 and n_na == 231)
    add_check(
        'PartD_coverage_matrix',
        'Core 7 diseases 100% complete (399 eval, 0 run_only, 0 raw_cs, 0 not_run, 231 na)',
        0.0 if ok_cov else float(abs(n_eval - 399) + n_ro + n_raw + n_nr),
        ok_cov,
        f'eval={n_eval}, run_only={n_ro}, raw_cs={n_raw}, not_run={n_nr}, na={n_na}',
    )

    # Check inventory reconciliation via build_matrix()
    data = cov_matrix.build_matrix()
    rec = data['reconciliation']
    ok_rec = (rec['claimed_runs'] == 3041 and rec['inventory_runs'] == 3041 and rec['unaccounted_run_groups'] == 0)
    add_check(
        'PartD_coverage_matrix',
        'Inventory reconciliation 3,041 / 3,041 accounted, 0 unaccounted groups',
        float(rec['unaccounted_run_groups']),
        ok_rec,
        f'claimed={rec["claimed_runs"]}/{rec["inventory_runs"]}, unaccounted={rec["unaccounted_run_groups"]}',
    )

    chk_df = pd.DataFrame(CHECKS)
    chk_path = OUT_DIR / 'task2_checks.tsv'
    chk_df.to_csv(chk_path, sep='\t', index=False, float_format='%.6g')
    print(f'\nWrote {chk_path} ({len(chk_df)} checks, all pass={bool(chk_df["pass"].all())})', flush=True)
    assert chk_df['pass'].all(), chk_df[~chk_df['pass']].to_string(index=False)
    return chk_df


def main():
    assert conf.srges_diff_mode == 'corrected'
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    IMG_DIR.mkdir(parents=True, exist_ok=True)

    md = load_lincs_md()
    sampling_df = cell_line_sampling_table(md)
    weights_by_dis = load_disease_weights()
    ic50_panels = load_all_ic50_panels()
    cs_runs_df = pd.read_csv(conf.cs_log_filename, sep='\t', dtype=str)
    mith_sig_used = pd.read_csv(OUT_DIR / 'task1_mith_sig_cs_runs_used.tsv', sep='\t', dtype=str)

    # Part A
    audit_df = run_part_a_audit(md, sampling_df, weights_by_dis, ic50_panels)
    _als_df, als_neu_cache = run_part_a_als_neu(md, cs_runs_df, mith_sig_used)
    plot_part_a_sampling(sampling_df, weights_by_dis)

    # Part B + C + D
    s7_df, _off_df = run_parts_b_and_c(md, cs_runs_df, mith_sig_used, ic50_panels)
    build_part_b_comparison_and_plot(s7_df, ic50_panels, audit_df)

    # Part E
    run_part_e_independent_checks(cs_runs_df, mith_sig_used, als_neu_cache)
    print('\nAll Task 2 stages completed and passed verification checks.', flush=True)


if __name__ == '__main__':
    main()

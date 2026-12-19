"""
Case-study DEG_sig connectivity scores, unified FDA-approved drug benchmark across all
representations and collapses (with profiling-depth baselines, depth-conditional controls, and
leave-one-disease-out sensitivity), and TCGA IC50 dose/time window restriction check.

Design
------
- Part 1 (DEG_sig on case studies):
  * Verifies that 100% of rows in the pre-filtered TCGA DEG signatures (BRCA, BRCA_LumA, COAD,
    LIHC; filtered to adj.p.value < 0.001 and |log2FC| > 1.5) already satisfy adj.p.value <=
    DEG_ALPHA (0.05), so DEG_sig is identical to DEG on TCGA by construction and no duplicate TCGA
    connectivity score runs are generated.
  * For the three non-cancer case studies (als_NYGC, ipf, asthma_GSE152004), filters the disease
    DEG signature to adj.p.value <= DEG_ALPHA (0.05) and computes 1-based bin_chen RGES
    (n_iterations = 0, cs_p_value = NaN, mith = 0, cs_on_LM = 0, CS_ON_PATHWAYS = 0) with exact
    canonical drug ranking matching connectivity_score.rank_genes (DataFrame.sort_values
    ascending=False on the signature row order) against the same 71 per-instance LINCS cell-line
    DEG signature directories (<cell_line>_LM) and 1 drug-wise TSR DEG signature directory (all)
    used by the reference DEG runs.
  * Logs all 216 runs under disease_run_id '<slug>_degsig' to conf.cs_log_filename (append-only;
    reused only if all 216 latest runs match canonical scores to <= 1e-12), updates
    conf.OOUT_DIR/cs_runs_inventory.tsv non-destructively, and collapses the 71 per-instance runs
    via case_study.per_drug_scores.collapse (srges_diff_mode = 'corrected', 64-line weights, study
    top-line cutoffs) into <slug>_srges_per_drug.tsv (config = 'DEG_sig').
- Part 2 (Unified Step-3 FDA-approved drug AUC master benchmark & depth-conditional control):
  * Evaluates 46 variants on the three case studies (asthma_GSE152004, ipf, als_NYGC):
    7 full representations (DEG, DEG_sig, mith, mith_LM, mith_pw, mith_pw_filt, mith_sig) x
    6 summaries (TSR, sRGES, wsRGES, topline_sRGES, topline_wsRGES, best_all) +
    DEG_LM | TSR + 3 trivial profiling-depth baselines with zero CS information:
    baseline_depth | n_instances_64lines (negated LINCS instance count over 64 weighted lines from
    DEG | sRGES_weighted), baseline_depth | n_instances_71lines (negated instance count over all
    71 lines from DEG | best), and baseline_depth | n_cell_lines (negated cell-line count over all
    71 lines from DEG | best).
  * Uses the exact universes (full, shared = mith TSR intersect mith sRGES), approved positives,
    excluded/salt-filtered negative pools, schemes (exact, 1:10, 1:50, B = 10,000, SEED = 42),
    aggregations (per_disease, per_positive, pooled_raw), and random-positive null (N_NULL =
    100,000, SEED + 1) of step3_case_study_random_negatives_benchmark.py.
  * Metrics: AUROC, normalised pAUROC (FPR <= 0.10), AUPRC (sklearn average_precision_score on
    y_score = -score; missing positives receive fill_val = max(present_scores) + 1.0 so they rank
    strictly below every present compound), prevalence, AUPRC / prevalence (fold-enrichment),
    positive_coverage, Recall@top 5%, Recall@top 10%, median positive percentile, random-positive
    null p-values, and per-cell Bonferroni-adjusted p-values over the 43 non-baseline variants.
  * Depth-conditional audit for all 43 non-baseline models in both full and shared universes:
    per-disease mean Spearman correlation with n_instances_71 among negatives, within-depth-decile
    permutation null (N_PERM = 2,000, fixed seed), and nested unpenalized binomial logistic
    regression MLE (positive ~ disease + z(log1p(n71)) vs + z(-score), exact gradient and Hessian
    verified to infinity-norm < 1e-5).
  * Leave-one-disease-out (LODO) exact per_disease AUROC, pAUROC (FPR <= 0.10), and AUPRC under
    all_3, drop_als, drop_ipf, and drop_asthma alongside per-disease metrics.
- Part 3 (TCGA IC50 restrict_to_valid_dose_time check):
  * Evaluates the effect of restrict_to_valid_dose_time (True vs False) in sRGES.compute_sRGES,
    which controls whether per-drug aggregation keeps only LINCS instances with pert_dose > 0 and
    pert_time in {6, 24} h or retains all instances, across BRCA, BRCA_LumA, LIHC, and COAD for
    DEG__binchen_r | wsRGES_chen2017w (58-line Chen weights, binchen_r offsets) and DEG | wsRGES
    (64-line weights, corrected offsets) over all 7 TCGA IC50 panels.

Conventions
-----------
- Sign convention: more negative connectivity score / sRGES = stronger reversal of the disease
  signature = higher predicted therapeutic rank.
- KS positions are 1-based (1..r) with bin_chen RGES (connectivity_score.bin_chen_connectivity).
- Non-destructive updates: pre-write snapshots of cs_runs.tsv, cs_runs_inventory.tsv, and
  <slug>_srges_per_drug.tsv are taken before modification and verified after writing; non-DEG_sig
  per-drug rows are additionally cross-checked against the pre-existing external
  <slug>_dose_time_mapping_percentiles.tsv artifacts; selected_mithril_model.tsv is untouched.

Inputs (paths from conf.py)
---------------------------
- conf.CS_DIR / 'input' / 'disease_signature_2025' / <disease>
- conf.TSR_OUT / 'disease_signature' / <slug>
- conf.CS_IN_DRUG_DIR / <drug_run>
- conf.cs_log_filename, conf.LINCS_METADATA_PATH, conf.OOUT_DIR / 'cs_runs_inventory.tsv'
- conf.case_study_paths(<slug>).oout_dir
- conf.BINCHEN_VALIDATION_OUT_DIR, conf.ic50_file
- conf.OOUT_DIR / 'validations' / 'drug_disease_pairs_validation' / 'ldddep_pairs_by_trial.tsv'

Outputs
-------
- conf.CS_DIR / 'input' / 'disease_signature_2025' / <slug>_degsig / <slug>_degsig_signature_gene_id.txt
- conf.CS_DIR / 'output' / <slug>_degsig / <cs_run_id>.tsv (216 files) + appended rows in
  conf.cs_log_filename and updated rows in conf.OOUT_DIR / 'cs_runs_inventory.tsv'
- 'DEG_sig' rows updated in conf.case_study_paths(<slug>).oout_dir / <slug>_srges_per_drug.tsv
- OUT_DIR = conf.OOUT_DIR / 'validations' / 'TCGA_IC50_valid_x_random_negatives_case_studies_test':
  * step3_deg_sig_cs_runs_used.tsv
  * step3_unified_all_models_selection.tsv
  * step3_unified_all_models_per_disease.tsv
  * step3_unified_all_models_positive_percentiles.tsv
  * step3_unified_depth_control.tsv
  * step3_unified_lodo_sensitivity.tsv
  * step7_restrict_dose_time_check.tsv
  * step3_unified_checks.tsv
  * step3_unified_all_models_summary.md
- IMG_DIR = conf.IMG_DIR / 'validations' / 'TCGA_IC50_valid_x_random_negatives_case_studies_test':
  * step3_unified_fig1_auroc_pauroc_auprc_heatmap.png
  * step3_unified_fig2_deg_vs_degsig_and_lodo.png

Usage
-----
    cd src && PYTHONPATH=. python \
        validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/step3_deg_sig_and_unified_benchmark.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '1'

import shutil
import socket
import tempfile
import time
from collections import defaultdict
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy import optimize, stats
from sklearn.metrics import average_precision_score, roc_auc_score

import conf
from case_study import known_drugs as kd
from case_study import per_drug_scores as pds
from case_study.common import apply_style
from connectivity_score import bin_chen_connectivity, get_common_genes
from cs_batch import add_pert_id_to_cs
from loader import (
    cor_weights_for_disease,
    load_cs_run,
    load_single_signature_cs_input,
    read_lincs_metadata,
)
from logger import append_run_metadata
from sRGES import compute_sRGES
from validations.TCGA_IC50_valid_x_random_negatives_case_studies_test import (
    step3_case_study_random_negatives_benchmark as s3,
)
from validations.TCGA_IC50_valid_x_random_negatives_case_studies_test.task1_mith_sig_cs_and_eval import (
    deg_table,
)
from validations.chembl import step7_tcga_ic50_comparison as s7
from validations.chembl.wsRGES_IC50_correlations import DRUG

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
OUT_DIR = conf.OOUT_DIR / 'validations' / SLUG
IMG_DIR = conf.IMG_DIR / 'validations' / SLUG
DIS_IN = conf.CS_DIR / 'input' / 'disease_signature_2025'
B_DIR = conf.BINCHEN_VALIDATION_OUT_DIR

TCGA = ('BRCA', 'BRCA_LumA', 'COAD', 'LIHC')
CASE_SLUGS = ('als_NYGC', 'ipf', 'asthma_GSE152004')
BENCH_DISEASES = s3.CASE_STUDIES  # ('asthma_GSE152004', 'ipf', 'als_NYGC')
TAG = '_degsig'
CONFIG = 'DEG_sig'
CS_METHOD = 'bin_chen'
DEG_ALPHA = 0.05
N_WORKERS = 16
N_RAW_PKL_CHECK = 40
MIN_MIXED_TIE_CHECK = 20
N_DEPTH_PERM = 2000
N_FIG_BOOT = 2000
LOGIT_GRAD_TOL = 1e-5
CHECK_TOL = 1e-12
SEED = s3.SEED

ID_COL, VAL_COL, PVAL_COL = 'gene_id', 'DE_log2_FC', 'adj.p.value'
DEG_COLS = [ID_COL, VAL_COL, PVAL_COL]
OUT_STATS = ['connectivity_score', 'pearson', 'pearson_p_value', 'spearman', 'spearman_p_value', 'cos_sim']

UNIFIED_REPS = ('DEG', 'DEG_LM', 'DEG_sig', 'mith', 'mith_LM', 'mith_pw', 'mith_pw_filt', 'mith_sig')
BASELINE_REP = 'baseline_depth'
BASELINE_SUMMARIES = ('n_instances_64lines', 'n_instances_71lines', 'n_cell_lines')
BASELINE_DISPLAY = {
    'n_instances_64lines': 'baseline_n_instances_64lines',
    'n_instances_71lines': 'baseline_n_instances_71lines',
    'n_cell_lines': 'baseline_n_cell_lines',
}
UNIFIED_SUMMARIES = ('TSR', 'sRGES', 'wsRGES', 'topline_sRGES', 'topline_wsRGES', 'best_all')
COLLAPSE_MAP = {
    'sRGES': 'sRGES_unweighted',
    'wsRGES': 'sRGES_weighted',
    'topline_sRGES': 'sRGES_unweighted_top_median',
    'topline_wsRGES': 'sRGES_weighted_top_median',
    'best_all': 'best',
}
COMPLEXITY_REP = {r: 0 for r in UNIFIED_REPS}
COMPLEXITY_REP[BASELINE_REP] = 0
COMPLEXITY_SUMM = {
    'TSR': 0,
    'sRGES': 0,
    'wsRGES': 1,
    'topline_sRGES': 1,
    'topline_wsRGES': 2,
    'best_all': 1,
    'n_instances_64lines': 0,
    'n_instances_71lines': 0,
    'n_cell_lines': 0,
}

CHECKS = []


def add_check(check_id, description, value, passed, threshold='', details=''):
    CHECKS.append({
        'check_id': check_id,
        'description': description,
        'value': float(value) if value is not None and not isinstance(value, bool) else value,
        'threshold': str(threshold),
        'pass': bool(passed),
        'details': str(details),
    })
    flag = 'PASS' if passed else 'FAIL'
    val_str = f'{value:.3e}' if isinstance(value, float) else str(value)
    print(f'  [{flag}] {check_id}: val={val_str} (thr={threshold}) {details}', flush=True)


# ---------------------------------------------------------------------------
# Fast canonical 1-based bin_chen RGES matching connectivity_score.rank_genes
# ---------------------------------------------------------------------------

def rges_positions(pos_up, pos_dn, r):
    """1-based bin_chen RGES from drug-rank positions of disease up and down genes."""
    def ks(v):
        v = np.sort(v)
        s = len(v)
        a = np.max(np.arange(1, s + 1) / s - v / r)
        b = np.max(v / r - np.arange(s) / s)
        return a, b

    au, bu = ks(pos_up)
    ad, bd = ks(pos_dn)
    ku = au if au > bu else -bu
    kd_ = ad if ad > bd else -bd
    return float(ku - kd_)


def drug_positions(drug_df):
    """1-based rank of each row of drug_df by decreasing VAL_COL, matching connectivity_score.rank_genes."""
    ordered_idx = drug_df.reset_index(drop=True).sort_values(by=VAL_COL, ascending=False).index.to_numpy()
    pos = np.empty(len(ordered_idx), dtype=np.int64)
    pos[ordered_idx] = np.arange(1, len(ordered_idx) + 1)
    return pos


def _has_mixed_tie_group(dis_common, drug_df):
    """Return True iff drug_df has a tied VAL_COL value spanning >1 disease class (+1, -1, 0)."""
    x = drug_df[VAL_COL].to_numpy(float)
    if len(np.unique(x)) == len(x):
        return False
    cls_map = dict(zip(dis_common[ID_COL].astype(str), np.sign(dis_common[VAL_COL].to_numpy(float))))
    cls = np.array([cls_map.get(g, 0.0) for g in drug_df[ID_COL].astype(str)])
    t = pd.DataFrame({'v': x, 'c': cls})
    g = t.groupby('v')['c'].agg(['size', 'nunique'])
    return bool(len(g[(g['size'] > 1) & (g['nunique'] > 1)]) > 0)


# ---------------------------------------------------------------------------
# Part 1: TCGA identity check + Case-study DEG_sig CS runs + per-drug collapse
# ---------------------------------------------------------------------------

def load_clean_deg(d):
    df = deg_table(d)[DEG_COLS].copy()
    df[ID_COL] = df[ID_COL].astype(str)
    df[VAL_COL] = pd.to_numeric(df[VAL_COL], errors='coerce')
    df[PVAL_COL] = pd.to_numeric(df[PVAL_COL], errors='coerce')
    return df


def verify_tcga_deg_identity():
    """Verify 100% of pre-filtered TCGA DEG signature rows already satisfy adj.p.value <= 0.05."""
    rows = []
    all_100 = True
    for c in TCGA:
        t = load_clean_deg(c)
        n_tot = len(t)
        n_na = int(t[PVAL_COL].isna().sum())
        n_sig = int((t[PVAL_COL] <= DEG_ALPHA).sum())
        pct = 100.0 * n_sig / n_tot if n_tot else 0.0
        max_p = float(t[PVAL_COL].max())
        min_abs_fc = float(t[VAL_COL].abs().min())
        ok = (n_na == 0) and (n_sig == n_tot) and (n_tot > 0)
        all_100 = all_100 and ok
        rows.append({
            'disease': c,
            'n_deg_total': n_tot,
            'n_deg_sig05': n_sig,
            'pct_sig05': pct,
            'min_abs_log2fc': min_abs_fc,
            'max_adj_p': max_p,
            'n_na_adj_p': n_na,
        })
    df = pd.DataFrame(rows)
    add_check(
        'tcga_deg_already_sig_100pct',
        f'100% of pre-filtered TCGA DEG rows across {len(TCGA)} cancers satisfy adj.p.value <= {DEG_ALPHA}',
        float(df['pct_sig05'].min()),
        all_100,
        '== 100.0',
        '; '.join(
            f'{r["disease"]}:{r["n_deg_sig05"]}/{r["n_deg_total"]} '
            f'(min|FC|={r["min_abs_log2fc"]:.2f}, max_p={r["max_adj_p"]:.2e})'
            for _, r in df.iterrows()
        ),
    )
    assert all_100, 'TCGA DEG tables were not 100% significant at adj.p.value <= 0.05!'
    return df


def reference_deg_runs():
    """Collect the 71 per-instance + 1 TSR reference DEG runs for each of the 3 case studies."""
    refs = []
    for s in CASE_SLUGS:
        u = pd.read_csv(conf.case_study_paths(s).oout_dir / f'{s}_srges_cs_runs_used.tsv', sep='\t', dtype=str)
        u = u[(u['config'] == 'DEG') & u['cs_run_id'].notna()]
        assert len(u) == 71, f'Expected 71 DEG per-instance runs for {s}, found {len(u)}'
        for _, r in u.iterrows():
            refs.append((s, r['cell_line'] + '_LM', r['cs_run_id']))
        _, _, tsr_rid = load_cs_run(
            disease=s, landmark_disease=False, drug_run_id='all',
            mith=0, cs_on_LM=0, CS_ON_PATHWAYS=0, CS_METHOD=CS_METHOD, verbose=False,
        )
        refs.append((s, 'all', tsr_rid))

    out = []
    for d, drug_run, rid in refs:
        df, _, _ = load_cs_run(disease=d, landmark_disease=False, selected_cs_run_id=rid, verbose=False)
        id_col = 'pert_id' if drug_run == 'all' else 'LINCS_id'
        out.append({
            'disease': d,
            'drug_run': drug_run,
            'ref_cs_run_id': rid,
            'id_col': id_col,
            'ids': df[id_col].astype(str).tolist(),
            'stored': df['connectivity_score'].to_numpy(float),
        })
    counts = defaultdict(int)
    for r in out:
        counts[r['disease']] += 1
    assert all(counts[d] == 72 for d in CASE_SLUGS), dict(counts)
    return out


def make_deg_jobs(refs):
    by_drug = defaultdict(list)
    for r in refs:
        by_drug[r['drug_run']].append(r)
    jobs = []
    for drug_run, rs in by_drug.items():
        ids = rs[0]['ids']
        for r in rs[1:]:
            assert r['ids'] == ids, f'Reference DEG runs on {drug_run} have mismatched row lists'
        jobs.append({'drug_run': drug_run, 'ids': ids, 'diseases': [r['disease'] for r in rs]})
    return sorted(jobs, key=lambda j: -len(j['ids']))


def score_deg_job(job, dis_full, dis_sig):
    """Score one drug input folder against all 3 case-study DEG_sig (and full DEG for known-answer check)."""
    t0 = time.time()
    folder = conf.CS_IN_DRUG_DIR / job['drug_run']
    first = load_single_signature_cs_input(job['ids'][0], folder, mith=False, pathway=False)
    first[ID_COL] = first[ID_COL].astype(str)
    genes = first[ID_COL].to_numpy()
    r_len = len(genes)
    gidx = {g: i for i, g in enumerate(genes)}

    prep = {}
    gene_counts = {}
    for d in job['diseases']:
        df_full = dis_full[d]
        fc_dis, _ = get_common_genes(df_full, first, id_col=ID_COL)
        f_sub = df_full.iloc[fc_dis].reset_index(drop=True)
        f_up = np.array([gidx[g] for g in f_sub.loc[f_sub[VAL_COL] > 0, ID_COL]], dtype=np.int64)
        f_dn = np.array([gidx[g] for g in f_sub.loc[f_sub[VAL_COL] < 0, ID_COL]], dtype=np.int64)

        df_sig = dis_sig[d]
        sc_dis, sc_drg = get_common_genes(df_sig, first, id_col=ID_COL)
        s_sub = df_sig.iloc[sc_dis].reset_index(drop=True)
        s_val = s_sub[VAL_COL].to_numpy(float)
        s_up = np.array([gidx[g] for g in s_sub.loc[s_sub[VAL_COL] > 0, ID_COL]], dtype=np.int64)
        s_dn = np.array([gidx[g] for g in s_sub.loc[s_sub[VAL_COL] < 0, ID_COL]], dtype=np.int64)

        cls_arr = np.zeros(r_len, dtype=np.int8)
        cls_arr[s_up] = 1
        cls_arr[s_dn] = -1

        prep[d] = {
            'full_up': f_up,
            'full_dn': f_dn,
            'sig_up': s_up,
            'sig_dn': s_dn,
            'sig_cls': cls_arr,
            'common_drug_idx': np.asarray(sc_drg, dtype=np.int64),
            'sig_common_val': s_val,
            'sig_common_norm': float(np.linalg.norm(s_val)),
        }
        gene_counts[d] = {
            'n_dis_before': len(df_sig),
            'n_drug_before': r_len,
            'n_common': len(s_sub),
            'n_up': len(s_up),
            'n_dn': len(s_dn),
        }

    out = {d: [] for d in job['diseases']}
    mixed_tie_sids = {d: [] for d in job['diseases']}
    non_mixed_sids = {d: [] for d in job['diseases']}
    n_reorder = 0
    for sid in job['ids']:
        drug = load_single_signature_cs_input(sid, folder, mith=False, pathway=False)
        g = drug[ID_COL].astype(str).to_numpy()
        x = drug[VAL_COL].to_numpy(float)
        pos = drug_positions(drug)
        if not np.array_equal(g, genes):
            n_reorder += 1
            x = pd.Series(x, index=g).reindex(genes).to_numpy(float)
            pos = pd.Series(pos, index=g).reindex(genes).to_numpy(np.int64)

        # Track up to 3 mixed-tie and 3 non-mixed-tie signature IDs per disease for stratified check
        need_samples = any(len(mixed_tie_sids[d]) < 3 or len(non_mixed_sids[d]) < 3 for d in job['diseases'])
        has_any_tie = False
        tie_groups = None
        if need_samples:
            uniq_v, inv_v, cnt_v = np.unique(x, return_inverse=True, return_counts=True)
            dup_mask = cnt_v > 1
            has_any_tie = bool(dup_mask.any())
            if has_any_tie:
                tie_groups = [np.where(inv_v == idx)[0] for idx in np.where(dup_mask)[0]]

        for d in job['diseases']:
            p = prep[d]
            cs_full = rges_positions(pos[p['full_up']], pos[p['full_dn']], r_len)
            cs = rges_positions(pos[p['sig_up']], pos[p['sig_dn']], r_len)
            xc = x[p['common_drug_idx']]
            pe = stats.pearsonr(p['sig_common_val'], xc)
            sp = stats.spearmanr(p['sig_common_val'], xc)
            denom = p['sig_common_norm'] * float(np.linalg.norm(xc))
            cos = float(np.dot(p['sig_common_val'], xc) / denom) if denom > 0 else np.nan
            out[d].append((sid, cs, float(pe[0]), float(pe[1]), float(sp[0]), float(sp[1]), cos, cs_full))

            if need_samples and (len(mixed_tie_sids[d]) < 3 or len(non_mixed_sids[d]) < 3):
                is_mixed = False
                if has_any_tie:
                    c_arr = p['sig_cls']
                    for idxs in tie_groups:
                        c0 = c_arr[idxs[0]]
                        if np.any(c_arr[idxs] != c0):
                            is_mixed = True
                            break
                if is_mixed and len(mixed_tie_sids[d]) < 3:
                    mixed_tie_sids[d].append(sid)
                elif (not is_mixed) and len(non_mixed_sids[d]) < 3:
                    non_mixed_sids[d].append(sid)

    res = {
        d: pd.DataFrame(rows, columns=['sid'] + OUT_STATS + ['cs_unmasked'])
        for d, rows in out.items()
    }
    return {
        'job': job,
        'res': res,
        'gene_counts': gene_counts,
        'mixed_tie_sids': mixed_tie_sids,
        'non_mixed_sids': non_mixed_sids,
        'n_reorder': n_reorder,
        'elapsed': time.time() - t0,
    }


def run_part1_deg_sig(md):
    print('\n======================================================================')
    print('PART 1: TCGA DEG Identity & Case-Study DEG_sig CS Runs + Per-Drug Collapse')
    print('======================================================================', flush=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tcga_audit = verify_tcga_deg_identity()

    dis_full, dis_sig, mask_rows = {}, {}, []
    for s in CASE_SLUGS:
        full = load_clean_deg(s)
        sig = full[full[PVAL_COL] <= DEG_ALPHA].reset_index(drop=True)
        dis_full[s] = full
        dis_sig[s] = sig
        n_up = int((sig[VAL_COL] > 0).sum())
        n_dn = int((sig[VAL_COL] < 0).sum())
        assert n_up > 0 and n_dn > 0, (s, n_up, n_dn)
        mask_rows.append({
            'disease': s,
            'n_deg_total': len(full),
            'n_deg_sig05': len(sig),
            'pct_sig05': 100.0 * len(sig) / len(full),
            'n_sig_up': n_up,
            'n_sig_down': n_dn,
        })
    case_audit = pd.DataFrame(mask_rows)
    print(case_audit.to_string(index=False), flush=True)

    # Sign check on DEG_sig disease signatures
    sign_ok = True
    for s, sig in dis_sig.items():
        v = sig[VAL_COL].to_numpy(float)
        up, dn = np.where(v > 0)[0], np.where(v < 0)[0]
        df_rev = pd.DataFrame({VAL_COL: -v})
        df_same = pd.DataFrame({VAL_COL: v})
        r_rev = rges_positions(drug_positions(df_rev)[up], drug_positions(df_rev)[dn], len(v))
        r_same = rges_positions(drug_positions(df_same)[up], drug_positions(df_same)[dn], len(v))
        sign_ok = sign_ok and (r_rev < 0 < r_same)
    add_check('deg_sig_sign_convention', 'Negated DEG_sig gives RGES < 0; identical gives RGES > 0',
              0.0, sign_ok, 'r_rev < 0 < r_same')
    assert sign_ok

    refs = reference_deg_runs()
    jobs = make_deg_jobs(refs)
    print(f'  Reference DEG runs: {len(refs)}; drug inputs: {len(jobs)}; scoring on {N_WORKERS} workers...', flush=True)
    t0 = time.time()
    results = Parallel(n_jobs=N_WORKERS)(
        delayed(score_deg_job)(j, dis_full, dis_sig) for j in jobs
    )
    print(f'  Scored all {len(refs)} DEG_sig runs in {time.time() - t0:.1f}s '
          f'(reordered drug files: {sum(r["n_reorder"] for r in results)})', flush=True)

    # Dynamic landmark & TSR gene-count verification
    lm_counts, tsr_counts = {}, {}
    for d in CASE_SLUGS:
        cl_vals = {r['gene_counts'][d]['n_common'] for r in results if r['job']['drug_run'] != 'all'}
        tsr_vals = {r['gene_counts'][d]['n_common'] for r in results if r['job']['drug_run'] == 'all'}
        assert len(cl_vals) == 1 and len(tsr_vals) == 1, (d, cl_vals, tsr_vals)
        lm_counts[d] = next(iter(cl_vals))
        tsr_counts[d] = next(iter(tsr_vals))
    case_audit['n_common_lincs_lm'] = case_audit['disease'].map(lm_counts)
    case_audit['n_common_tsr_all'] = case_audit['disease'].map(tsr_counts)
    print('  Common gene counts (LINCS 978 LM / TSR all):',
          {d: (lm_counts[d], tsr_counts[d]) for d in CASE_SLUGS}, flush=True)

    # Strict known-answer check: unmasked DEG scores must reproduce ALL 228,531 reference DEG rows to <= 1e-12
    ref_by = {(r['disease'], r['drug_run']): r for r in refs}
    diffs_ka = []
    n_gt_tol = 0
    for r in results:
        dr = r['job']['drug_run']
        for d, df in r['res'].items():
            stored = ref_by[(d, dr)]['stored']
            err = np.abs(df['cs_unmasked'].to_numpy(float) - stored)
            diffs_ka.append(err)
            n_gt_tol += int((err > CHECK_TOL).sum())
    diffs_ka = np.concatenate(diffs_ka)
    max_ka = float(diffs_ka.max())
    ka_pass = (max_ka <= CHECK_TOL) and (n_gt_tol == 0)
    add_check(
        'deg_sig_known_answer_unmasked',
        f'Unmasked DEG scores match all {len(diffs_ka)} rows of {len(refs)} reference DEG runs with 0 tie discrepancies',
        max_ka,
        ka_pass,
        f'<= {CHECK_TOL:g} (0 rows > tol)',
        f'n_rows={len(diffs_ka)}, n_gt_tol={n_gt_tol}',
    )
    assert ka_pass, f'Canonical tie-breaking mismatch on reference DEG: max_ka={max_ka}, n_gt_tol={n_gt_tol}'

    # Stratified raw-.pkl recomputation check: 40 rows including >= 20 verified mixed-tie rows
    rng = np.random.default_rng(SEED)
    by_dis_run = {(d, r['job']['drug_run']): r['res'][d].set_index('sid') for r in results for d in r['res']}
    mixed_pool = {d: [] for d in CASE_SLUGS}
    non_mixed_pool = {d: [] for d in CASE_SLUGS}
    for r in results:
        dr = r['job']['drug_run']
        if dr == 'all':
            continue
        for d in CASE_SLUGS:
            for sid in r['mixed_tie_sids'][d]:
                mixed_pool[d].append((dr, sid))
            for sid in r['non_mixed_sids'][d]:
                non_mixed_pool[d].append((dr, sid))

    # 8 mixed-tie per disease (24 total >= 20) + 10 non-mixed per-instance (4+3+3) + 6 TSR (2 per disease) = 40
    n_mixed_per_dis = 8
    n_nonmixed_per_dis = [4, 3, 3]
    n_tsr_per_dis = 2
    sample_specs = []
    for di, d in enumerate(CASE_SLUGS):
        mp = mixed_pool[d]
        assert len(mp) >= n_mixed_per_dis, (d, len(mp))
        for idx in rng.choice(len(mp), size=n_mixed_per_dis, replace=False):
            dr, sid = mp[int(idx)]
            sample_specs.append((d, dr, sid, True))
        nmp = non_mixed_pool[d]
        assert len(nmp) >= n_nonmixed_per_dis[di], (d, len(nmp))
        for idx in rng.choice(len(nmp), size=n_nonmixed_per_dis[di], replace=False):
            dr, sid = nmp[int(idx)]
            sample_specs.append((d, dr, sid, False))
        tsr_sids = by_dis_run[(d, 'all')].index.to_numpy()
        for idx in rng.choice(len(tsr_sids), size=n_tsr_per_dis, replace=False):
            sample_specs.append((d, 'all', str(tsr_sids[int(idx)]), False))

    assert len(sample_specs) == N_RAW_PKL_CHECK, len(sample_specs)
    max_ind_all = 0.0
    n_verified_mixed = 0
    all_p_nan = True
    for d, dr, sid, expect_mixed in sample_specs:
        drug = load_single_signature_cs_input(sid, conf.CS_IN_DRUG_DIR / dr, mith=False, pathway=False)
        drug[ID_COL] = drug[ID_COL].astype(str)
        dc, _ = get_common_genes(dis_sig[d], drug, id_col=ID_COL)
        dis_c = dis_sig[d].iloc[dc][DEG_COLS].reset_index(drop=True)
        if _has_mixed_tie_group(dis_c, drug):
            n_verified_mixed += 1
        elif expect_mixed:
            raise AssertionError(f'Expected mixed tie in {d} {dr} {sid}')
        ref_cs, ref_p = bin_chen_connectivity(dis_c, drug[DEG_COLS], id_col=ID_COL, n_iterations=0)
        all_p_nan = all_p_nan and bool(np.isnan(ref_p))
        scored_cs = float(by_dis_run[(d, dr)].loc[sid, 'connectivity_score'])
        err = abs(float(ref_cs) - scored_cs)
        max_ind_all = max(max_ind_all, err)

    ind_pass = (
        (len(sample_specs) == N_RAW_PKL_CHECK)
        and (n_verified_mixed >= MIN_MIXED_TIE_CHECK)
        and (max_ind_all <= CHECK_TOL)
        and all_p_nan
    )
    add_check(
        'deg_sig_raw_pkl_recomputation',
        f'{len(sample_specs)} stratified DEG_sig rows (>={MIN_MIXED_TIE_CHECK} mixed-tie) match bin_chen_connectivity(n_iterations=0)',
        max_ind_all,
        ind_pass,
        f'<= {CHECK_TOL:g} on all {N_RAW_PKL_CHECK}/{N_RAW_PKL_CHECK}',
        f'n_checked={len(sample_specs)}, n_verified_mixed_tie={n_verified_mixed}, all_p_nan={all_p_nan}',
    )
    assert ind_pass, f'Stratified raw-pkl check failed: max_err={max_ind_all}, mixed={n_verified_mixed}'

    # Take pre-write snapshots of cs_runs.tsv, cs_runs_inventory.tsv, and <slug>_srges_per_drug.tsv
    inv_path = conf.OOUT_DIR / 'cs_runs_inventory.tsv'
    cs_log_path = Path(conf.cs_log_filename)
    with tempfile.TemporaryDirectory(prefix='netcos_step3_snap_') as snap_dir_str:
        snap_dir = Path(snap_dir_str)
        snap_cs_log = snap_dir / 'cs_runs.tsv.bak'
        snap_inv = snap_dir / 'cs_runs_inventory.tsv.bak'
        shutil.copy2(cs_log_path, snap_cs_log)
        shutil.copy2(inv_path, snap_inv)
        snap_per_drug = {}
        for s in CASE_SLUGS:
            pd_src = conf.case_study_paths(s).oout_dir / f'{s}_srges_per_drug.tsv'
            pd_bak = snap_dir / f'{s}_srges_per_drug.tsv.bak'
            shutil.copy2(pd_src, pd_bak)
            snap_per_drug[s] = pd_bak

        # Check whether ALL 216 latest DEG_sig runs in cs_runs.tsv already match canonical scores to <= CHECK_TOL.
        # If any run is missing or diverges (e.g. non-canonical tie-breaking), regenerate all 216 as a coherent batch.
        log_df = pd.read_csv(cs_log_path, sep='\t', dtype=str)
        log_degsig = log_df[log_df['disease_run_id'].str.endswith(TAG, na=False)]
        existing_canonical = {}
        n_mismatched_prev = 0
        all_canonical_present = True
        for r in results:
            dr = r['job']['drug_run']
            for d, df in r['res'].items():
                drun = d + TAG
                ref = ref_by[(d, dr)]
                prev = log_degsig[
                    (log_degsig['disease_run_id'] == drun)
                    & (log_degsig['drug_run_id'] == dr)
                    & (log_degsig['mith'].astype(str) == '0')
                    & (log_degsig['cs_on_LM'].astype(str) == '0')
                    & (log_degsig['CS_ON_PATHWAYS'].astype(str).isin(['0', 'False']))
                    & (log_degsig['CS_METHOD'] == CS_METHOD)
                ]
                if not len(prev):
                    all_canonical_present = False
                    continue
                rid = prev.iloc[-1]['cs_run_id']
                old_df, _, _ = load_cs_run(disease=drun, landmark_disease=False, selected_cs_run_id=rid, verbose=False)
                if old_df[ref['id_col']].astype(str).tolist() != df['sid'].tolist():
                    all_canonical_present = False
                    n_mismatched_prev += 1
                    continue
                diff_r = float(np.abs(old_df['connectivity_score'].to_numpy(float) - df['connectivity_score'].to_numpy(float)).max())
                if diff_r > CHECK_TOL:
                    all_canonical_present = False
                    n_mismatched_prev += 1
                else:
                    existing_canonical[(d, dr)] = (rid, len(old_df), diff_r)

        used_rows = []
        n_written, n_reused, worst_reused = 0, 0, 0.0
        for r in results:
            dr = r['job']['drug_run']
            for d, df in r['res'].items():
                drun = d + TAG
                ref = ref_by[(d, dr)]
                gc = r['gene_counts'][d]
                if all_canonical_present:
                    rid, n_rows_written, diff_r = existing_canonical[(d, dr)]
                    worst_reused = max(worst_reused, diff_r)
                    n_reused += 1
                else:
                    fdir = DIS_IN / drun
                    fdir.mkdir(parents=True, exist_ok=True)
                    fsig = fdir / f'{drun}_signature_gene_id.txt'
                    dis_sig[d].to_csv(fsig, sep='\t', index=False)
                    cs_out = conf.CS_DIR / 'output' / drun
                    cs_out.mkdir(parents=True, exist_ok=True)
                    path, rid = conf.make_cs_filename(0, 0, 0, CS_METHOD, cs_out=cs_out)
                    id_col = ref['id_col']
                    o = pd.DataFrame({'disease': drun, id_col: df['sid']})
                    o['connectivity_score'] = df['connectivity_score'].to_numpy()
                    o['cs_p_value'] = np.nan
                    for c in OUT_STATS[1:]:
                        o[c] = df[c].to_numpy()
                    if id_col == 'LINCS_id':
                        o = add_pert_id_to_cs(conf.lincs_metadata_path, o)
                    o.to_csv(path, sep='\t', index=False)
                    n_rows_written = len(o)
                    append_run_metadata(conf.cs_log_filename, {
                        'cs_run_id': rid,
                        'timestamp': datetime.now().strftime('%Y-%m-%d %H:%M:%S'),
                        'hostname': socket.gethostname(),
                        'disease_run_id': drun,
                        'drug_run_id': dr,
                        'mith': 0,
                        'cs_on_LM': 0,
                        'CS_ON_PATHWAYS': 0,
                        'drug_collapsed_before_cs': int(dr == 'all'),
                        'rank_on': 'magnitude',
                        'drug_id_col': ID_COL,
                        'disease_id_col': ID_COL,
                        'drug_value_col': VAL_COL,
                        'drug_pval_col': PVAL_COL,
                        'disease_value_col': VAL_COL,
                        'disease_pval_col': PVAL_COL,
                        'n_drugs_total': len(df),
                        'n_results_rows': n_rows_written,
                        'n_disease_genes_before_common': gc['n_dis_before'],
                        'n_drug_genes_before_common': gc['n_drug_before'],
                        'n_disease_genes_after_second_lm': None,
                        'n_drug_genes_after_second_lm': None,
                        'n_disease_genes_after_common': gc['n_common'],
                        'n_drug_genes_after_common': gc['n_common'],
                        'n_jobs': N_WORKERS,
                        'elapsed_sec_total': r['elapsed'],
                        'drug_input_dir': str(conf.CS_IN_DRUG_DIR / dr),
                        'disease_input_dir': str(fdir),
                        'output_file': str(path),
                        'CS_METHOD': CS_METHOD,
                    })
                    n_written += 1
                used_rows.append({
                    'disease': d,
                    'disease_run_id': drun,
                    'config': CONFIG,
                    'cell_line': 'all' if dr == 'all' else dr[:-3],
                    'drug_run_id': dr,
                    'cs_run_id': rid,
                    'n_rows': n_rows_written,
                    'n_disease_genes_after_common': gc['n_common'],
                    'n_drug_genes_before_common': gc['n_drug_before'],
                    'ref_deg_cs_run_id': ref['ref_cs_run_id'],
                })

        used_df = pd.DataFrame(used_rows).sort_values(['disease', 'drug_run_id']).reset_index(drop=True)
        assert len(used_df) == 72 * len(CASE_SLUGS), len(used_df)
        used_df.to_csv(OUT_DIR / 'step3_deg_sig_cs_runs_used.tsv', sep='\t', index=False)
        print(f'  DEG_sig CS runs: {n_written} written (canonical batch), {n_reused} reused '
              f'(prev_mismatched={n_mismatched_prev}, max_reused_diff={worst_reused:.2e})', flush=True)

        # Verify strict append-only provenance on cs_runs.tsv against pre-write snapshot
        pre_log_df = pd.read_csv(snap_cs_log, sep='\t')
        post_log_df = pd.read_csv(cs_log_path, sep='\t')
        n_appended = len(post_log_df) - len(pre_log_df)
        prefix_exact = (n_appended == n_written)
        if prefix_exact:
            try:
                pd.testing.assert_frame_equal(
                    post_log_df.iloc[:len(pre_log_df)].reset_index(drop=True),
                    pre_log_df.reset_index(drop=True),
                    check_dtype=False,
                    check_exact=False,
                    rtol=1e-12,
                    atol=1e-12,
                )
            except AssertionError:
                prefix_exact = False
        log_append_ok = prefix_exact and (n_appended == n_written)
        add_check(
            'cs_runs_log_append_only_verified',
            'cs_runs.tsv preserves every pre-write row and appends only the new DEG_sig rows',
            float(n_appended),
            log_append_ok,
            f'prefix_exact=True, appended={n_written}',
            f'pre_rows={len(pre_log_df)}, post_rows={len(post_log_df)}, appended={n_appended}',
        )
        assert log_append_ok

        # Verify load_cs_run resolves every one of the 216 DEG_sig runs to the canonical cs_run_id
        n_resolved_match = 0
        for _, r in used_df.iterrows():
            _, _, latest_rid = load_cs_run(
                disease=r['disease_run_id'], landmark_disease=False, drug_run_id=r['drug_run_id'],
                mith=0, cs_on_LM=0, CS_ON_PATHWAYS=0, CS_METHOD=CS_METHOD, verbose=False,
            )
            if latest_rid == r['cs_run_id']:
                n_resolved_match += 1
        add_check(
            'deg_sig_load_cs_run_resolves_canonical',
            f'load_cs_run resolves all {len(used_df)} DEG_sig (disease, drug_run) pairs to the canonical cs_run_id',
            float(n_resolved_match),
            n_resolved_match == len(used_df),
            f'== {len(used_df)}',
            f'resolved={n_resolved_match}/{len(used_df)}',
        )
        assert n_resolved_match == len(used_df)

        # Non-destructively update cs_runs_inventory.tsv and verify against pre-write snapshot
        inv_pre = pd.read_csv(snap_inv, sep='\t', dtype=str, keep_default_na=False)
        kept_inv = inv_pre[inv_pre['configuration'] != CONFIG].reset_index(drop=True)
        new_inv_rows = []
        for _, r in used_df.iterrows():
            new_inv_rows.append({
                'panel': r['disease'],
                'route': 'TSR' if r['drug_run_id'] == 'all' else 'per-cell-line',
                'configuration': CONFIG,
                'cell_line': r['drug_run_id'],
                'cs_run_id': r['cs_run_id'],
                'n_instances': str(r['n_rows']),
                'n_disease_genes': str(r['n_disease_genes_after_common']),
                'n_drug_genes': str(r['n_disease_genes_after_common']),
                'CS_METHOD': CS_METHOD,
            })
        combined_inv = pd.concat([kept_inv, pd.DataFrame(new_inv_rows)[inv_pre.columns]], ignore_index=True)
        combined_inv.to_csv(inv_path, sep='\t', index=False)
        back_inv = pd.read_csv(inv_path, sep='\t', dtype=str, keep_default_na=False)
        pd.testing.assert_frame_equal(back_inv.iloc[:len(kept_inv)].reset_index(drop=True), kept_inv)
        n_dups_inv = int(back_inv.duplicated(subset=['panel', 'configuration', 'cell_line']).sum())
        expected_inv_rows = len(kept_inv) + len(new_inv_rows)
        inv_ok = (len(back_inv) == expected_inv_rows) and (n_dups_inv == 0)
        add_check(
            'inventory_reconciled',
            f'cs_runs_inventory.tsv has {expected_inv_rows} rows ({len(kept_inv)} pre-write kept + {len(new_inv_rows)} canonical DEG_sig) and 0 duplicate keys',
            float(n_dups_inv),
            inv_ok,
            'dups == 0',
            f'total_rows={len(back_inv)}, non_degsig_matches_pre_write_snapshot=True, dup_keys={n_dups_inv}',
        )
        assert inv_ok

        # Non-destructively collapse DEG_sig into <slug>_srges_per_drug.tsv and verify against BOTH
        # pre-write snapshot AND external <slug>_dose_time_mapping_percentiles.tsv
        assert conf.srges_diff_mode == 'corrected', conf.srges_diff_mode
        max_existing_diff = 0.0
        max_ext_diff = 0.0
        n_ext_rows_checked = 0
        collapse_summary = []
        for s in CASE_SLUGS:
            P = conf.case_study_paths(s)
            w_df = pd.read_csv(P.oout_dir / f'{s}_cell_line_weights.tsv', sep='\t')
            weights = dict(zip(w_df['lincs_cell_id'], w_df['cor']))
            t_df = pd.read_csv(P.oout_dir / f'{s}_top_cell_lines.tsv', sep='\t')
            top = {cut: g['lincs_cell_id'].dropna().tolist() for cut, g in t_df.groupby('cutoff', sort=False)}
            top = {cut: lines for cut, lines in top.items() if lines}

            parts = []
            for _, r in used_df[(used_df['disease'] == s) & (used_df['drug_run_id'] != 'all')].iterrows():
                df_c, _, rid_c = load_cs_run(
                    disease=s + TAG, landmark_disease=False, selected_cs_run_id=r['cs_run_id'], verbose=False
                )
                assert rid_c == r['cs_run_id'] and len(df_c) == int(r['n_rows'])
                parts.append(df_c[['LINCS_id', 'connectivity_score']])
            inst = pd.concat(parts, ignore_index=True)

            collapsed = pds.collapse(inst, md, weights, top)
            collapsed.insert(0, 'config', CONFIG)

            pd_path = P.oout_dir / f'{s}_srges_per_drug.tsv'
            pre_pd = pd.read_csv(snap_per_drug[s], sep='\t')
            kept = pre_pd[pre_pd['config'] != CONFIG].reset_index(drop=True)
            out_pd = pd.concat([kept, collapsed[pre_pd.columns]], ignore_index=True)
            out_pd.to_csv(pd_path, sep='\t', index=False)

            back = pd.read_csv(pd_path, sep='\t')
            back_kept = back.iloc[:len(kept)].reset_index(drop=True)
            assert list(back_kept.columns) == list(kept.columns) and len(back_kept) == len(kept)
            for col in kept.columns:
                if pd.api.types.is_numeric_dtype(kept[col]):
                    diff_col = float(np.nanmax(np.abs(back_kept[col].to_numpy(float) - kept[col].to_numpy(float))))
                    max_existing_diff = max(max_existing_diff, diff_col)
                else:
                    assert (back_kept[col].astype(str) == kept[col].astype(str)).all(), (s, col)

            # External cross-check against pre-existing <slug>_dose_time_mapping_percentiles.tsv (assignment='corrected')
            ext_path = P.oout_dir / f'{s}_dose_time_mapping_percentiles.tsv'
            ext_df = pd.read_csv(ext_path, sep='\t')
            ext_corr = ext_df[ext_df['assignment'] == 'corrected']
            for (cfg, coll), g_ext in ext_corr.groupby(['config', 'collapse']):
                g_cur = back[(back['config'] == cfg) & (back['collapse'] == coll)].copy()
                g_cur['drug_key'] = pds.compound_key(g_cur['pert_iname'])
                g_cur_agg = g_cur.groupby('drug_key')['score'].mean()
                g_ext_s = g_ext.set_index('drug_key')['score']
                assert set(g_ext_s.index) == set(g_cur_agg.index), (s, cfg, coll)
                diff_e = float((g_cur_agg.reindex(g_ext_s.index) - g_ext_s).abs().max())
                max_ext_diff = max(max_ext_diff, diff_e)
                n_ext_rows_checked += len(g_ext_s)

            collapse_summary.append(f'{s}:kept={len(kept)},added={len(collapsed)}')
            print(f'  Updated {pd_path.name}: {len(kept)} kept (exact), {len(collapsed)} {CONFIG} rows written '
                  f'({dict(collapsed.groupby("collapse").size())})', flush=True)

        add_check(
            'per_drug_existing_rows_unchanged',
            f'Non-DEG_sig rows of <slug>_srges_per_drug.tsv across {len(CASE_SLUGS)} case studies match pre-write snapshot',
            max_existing_diff,
            max_existing_diff == 0.0,
            '== 0.0',
            '; '.join(collapse_summary),
        )
        assert max_existing_diff == 0.0

        add_check(
            'per_drug_matches_external_dose_time_percentiles',
            f'Non-DEG_sig rows in <slug>_srges_per_drug.tsv match external <slug>_dose_time_mapping_percentiles.tsv ({n_ext_rows_checked} rows)',
            max_ext_diff,
            max_ext_diff <= CHECK_TOL,
            f'<= {CHECK_TOL:g}',
            f'n_rows_checked={n_ext_rows_checked}',
        )
        assert max_ext_diff <= CHECK_TOL

    return tcga_audit, case_audit, used_df


# ---------------------------------------------------------------------------
# Exact AUPRC (exact and vectorized MC from hypergeometric L, T counts)
# ---------------------------------------------------------------------------

def exact_auprc(ps, neg):
    """Exact sklearn average_precision_score(-score) with missing positives placed strictly last."""
    y_true = np.concatenate([np.ones(len(ps), dtype=int), np.zeros(len(neg), dtype=int)])
    present = ps[~np.isnan(ps)]
    max_present = max(
        float(np.max(present)) if len(present) else 0.0,
        float(np.max(neg)) if len(neg) else 0.0,
    )
    fill_val = max_present + 1.0
    ps_filled = np.where(np.isnan(ps), fill_val, ps)
    y_score = -np.concatenate([ps_filled, neg])
    return float(average_precision_score(y_true, y_score))


def mc_auprc_from_counts(pos, L, T, m):
    """Exact sklearn average_precision_score for each MC draw from hypergeometric counts (L, T)."""
    n_pos = len(pos)
    n_draws = L.shape[0]
    present_mask = ~np.isnan(pos)
    n_miss = int((~present_mask).sum())
    s = pos[present_mask]
    if len(s) == 0:
        return np.full(n_draws, n_pos / (n_pos + m), dtype=float)

    uniq_s, inv = np.unique(s, return_inverse=True)
    n_g = len(uniq_s)
    g_pos_cnt = np.bincount(inv, minlength=n_g).astype(float)
    rep_idx = np.array([int(np.where(inv == g)[0][0]) for g in range(n_g)], dtype=np.int64)

    tp_g = np.cumsum(g_pos_cnt)
    fp_g = L[:, rep_idx] + T[:, rep_idx]
    prec_g = tp_g[None, :] / (tp_g[None, :] + fp_g)
    ap = (prec_g * (g_pos_cnt[None, :] / n_pos)).sum(axis=1)

    if n_miss > 0:
        prec_miss = n_pos / (n_pos + m)
        ap = ap + prec_miss * (n_miss / n_pos)
    return ap


def check_mc_auprc_matches_sklearn():
    """Synthetic known-answer check verifying mc_auprc_from_counts matches sklearn with ties & missing positives."""
    rng = np.random.default_rng(SEED + 99)
    neg = rng.normal(size=500)
    pos = np.array([-2.1, -0.5, -0.5, float(neg[10]), 0.7, np.nan, np.nan])
    L, T = s3.disease_q(pos, neg)
    ap_fast = float(mc_auprc_from_counts(pos, L[None], T[None], len(neg))[0])
    ap_sk = exact_auprc(pos, neg)
    diff = abs(ap_fast - ap_sk)
    add_check(
        'synthetic_auprc_formula_matches_sklearn',
        'Vectorized (L, T) AUPRC matches sklearn average_precision_score with ties and missing positives',
        diff,
        diff <= CHECK_TOL,
        f'<= {CHECK_TOL:g}',
        f'fast={ap_fast:.12f}, sklearn={ap_sk:.12f}',
    )
    assert diff <= CHECK_TOL


# ---------------------------------------------------------------------------
# Unpenalized binomial logistic regression MLE (exact gradient + Hessian)
# ---------------------------------------------------------------------------

def fit_unpenalized_logit(X, y):
    """Exact unpenalized binomial logistic regression MLE via trust-ncg with exact gradient and Hessian."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    p_bar = np.clip(float(y.mean()), 1e-7, 1.0 - 1e-7)
    beta0 = np.zeros(X.shape[1], dtype=float)
    beta0[0] = np.log(p_bar / (1.0 - p_bar))

    def nll_and_grad(beta):
        eta = np.clip(X @ beta, -500.0, 500.0)
        nll = float(np.sum(np.logaddexp(0.0, eta) - y * eta))
        prob = 1.0 / (1.0 + np.exp(-eta))
        grad = X.T @ (prob - y)
        return nll, grad

    def hess(beta):
        eta = np.clip(X @ beta, -500.0, 500.0)
        prob = 1.0 / (1.0 + np.exp(-eta))
        w = prob * (1.0 - prob)
        return (X.T * w) @ X

    res = optimize.minimize(
        nll_and_grad, beta0, jac=True, hess=hess, method='trust-ncg',
        options={'gtol': 1e-11, 'maxiter': 200},
    )
    nll, grad = nll_and_grad(res.x)
    grad_norm = float(np.linalg.norm(grad, ord=np.inf))
    if grad_norm >= LOGIT_GRAD_TOL:
        res2 = optimize.minimize(
            nll_and_grad, res.x, jac=True, method='BFGS',
            options={'gtol': 1e-11, 'maxiter': 500},
        )
        nll2, grad2 = nll_and_grad(res2.x)
        gn2 = float(np.linalg.norm(grad2, ord=np.inf))
        if gn2 < grad_norm:
            res, nll, grad_norm = res2, nll2, gn2
    return res.x, nll, grad_norm


# ---------------------------------------------------------------------------
# Part 2: Unified Step-3 Master Benchmark (46 variants x 2 universes) + Depth Control + LODO
# ---------------------------------------------------------------------------

def load_all_case_rankings(slug):
    """Build all 46 unified rankings (43 CS models + 3 profiling-depth baselines) for one case study."""
    P = conf.case_study_paths(slug)
    sp = pd.read_csv(P.oout_dir / f'{slug}_srges_per_drug.tsv', sep='\t')
    rk = {}

    # 1) TSR rankings for all 8 representations
    tsr_specs = {
        'DEG': (slug, 0, 0, 0),
        'DEG_LM': (slug, 0, 1, 0),
        'DEG_sig': (slug + TAG, 0, 0, 0),
        'mith': (slug, 1, 0, 0),
        'mith_LM': (slug, 1, 1, 0),
        'mith_pw': (slug, 1, 0, 1),
        'mith_pw_filt': (slug + '_pwfilt', 1, 0, 1),
        'mith_sig': (slug + '_mithsig', 1, 0, 0),
    }
    for rep, (dis_name, m, lm, pw) in tsr_specs.items():
        df, _, _ = load_cs_run(
            disease=dis_name, landmark_disease=False, drug_run_id='all',
            mith=m, cs_on_LM=lm, CS_ON_PATHWAYS=pw, CS_METHOD=CS_METHOD, verbose=False,
        )
        dt = df['pert_id'].astype(str).map(kd.split_pert_id)
        df = df.assign(drug=dt.str[0], tp=dt.str[1])
        df = df[df['tp'] == '6h_24h'].reset_index(drop=True)
        df['drug_key'] = kd.key(df['drug'])
        rk[(rep, 'TSR', 'none')] = s3.to_ranking(
            df['drug_key'].values, df['drug'].values, df['connectivity_score'].values
        )

    # 2) Per-instance rankings for 7 representations (all except DEG_LM) x 5 summaries
    for rep in UNIFIED_REPS:
        if rep == 'DEG_LM':
            continue
        for summ, coll in COLLAPSE_MAP.items():
            sub = sp[(sp['config'] == rep) & (sp['collapse'] == coll)]
            assert len(sub) > 0, f'Missing {slug} {rep} {coll} in {slug}_srges_per_drug.tsv'
            rk[(rep, summ, 'none')] = s3.to_ranking(
                kd.key(sub['pert_iname']), sub['pert_iname'].values, sub['score'].values
            )

    # 3) Trivial profiling-depth baselines (zero CS information)
    base_64 = sp[(sp['config'] == 'DEG') & (sp['collapse'] == 'sRGES_weighted')]
    assert len(base_64) > 0, f'Missing {slug} DEG sRGES_weighted for baseline_n_instances_64lines'
    rk[(BASELINE_REP, 'n_instances_64lines', 'none')] = s3.to_ranking(
        kd.key(base_64['pert_iname']),
        base_64['pert_iname'].values,
        -base_64['n_instances'].to_numpy(float),
    )

    base_71 = sp[(sp['config'] == 'DEG') & (sp['collapse'] == 'best')]
    assert len(base_71) > 0, f'Missing {slug} DEG best for 71-line depth baselines'
    rk[(BASELINE_REP, 'n_instances_71lines', 'none')] = s3.to_ranking(
        kd.key(base_71['pert_iname']),
        base_71['pert_iname'].values,
        -base_71['n_instances'].to_numpy(float),
    )
    rk[(BASELINE_REP, 'n_cell_lines', 'none')] = s3.to_ranking(
        kd.key(base_71['pert_iname']),
        base_71['pert_iname'].values,
        -base_71['n_cell_lines'].to_numpy(float),
    )
    return rk


def run_depth_control_audit(data, variants, sel_df):
    """
    Depth-conditional audit across all 43 non-baseline variants in full and shared universes:
      - Per-disease mean Spearman correlation of score with n_instances_71 among negatives
      - Within-depth-decile permutation null (N_DEPTH_PERM = 2000, fixed seed)
      - Nested unpenalized binomial logistic regression:
          Null: y ~ disease + z(log1p(n71))
          Full: y ~ disease + z(log1p(n71)) + z(-score)
    """
    print('\n  Running profiling-depth conditional audit (within-decile perm + nested LR)...', flush=True)
    perm_rng = np.random.default_rng(SEED + 303)
    non_base_variants = [v for v in variants if v[0] != BASELINE_REP]
    n_models = len(non_base_variants)

    # Pre-extract drug_key -> n_instances_71 map per disease
    n71_by_dis = {}
    for slug in BENCH_DISEASES:
        r71 = data[slug]['rk'][(BASELINE_REP, 'n_instances_71lines', 'none')]
        n71_by_dis[slug] = dict(zip(r71['drug_key'], -r71['score'].to_numpy(float)))

    ex_pd_lookup = sel_df[
        (sel_df['scheme'] == 'exact') & (sel_df['aggregation'] == 'per_disease')
    ].set_index(['universe', 'variant'])['auroc'].to_dict()

    rows = []
    max_rank_auroc_diff = 0.0
    max_grad_norm = 0.0

    for universe in ('full', 'shared'):
        for v in non_base_variants:
            rep, summ, f = v
            v_str = f'{rep}|{summ}|{f}'
            obs_auroc = float(ex_pd_lookup[(universe, v_str)])

            rho_list = []
            perm_auroc_per_dis = []
            obs_rank_auroc_list = []
            y_all, dis_idx_all, n71_all, neg_score_all = [], [], [], []

            for di, slug in enumerate(BENCH_DISEASES):
                d = data[slug]
                n71_map = n71_by_dis[slug]
                r = d['rk'][v]
                family = d['rk'][(rep, 'TSR' if summ == 'TSR' else 'sRGES', 'none')]
                structural = set(family['drug_key'])
                if universe == 'shared':
                    r = r[r['drug_key'].isin(d['shared'])]
                    structural &= d['shared']

                ps, keys, active = s3.pos_scores(r, d['pos'], structural)
                ps = ps[active]
                keys = [k for k, a in zip(keys, active) if a]
                pos_keys = {k for c in d['pos'].values() for k in c}
                neg_df = r.loc[~r['drug_key'].isin(pos_keys | d['excl']), ['drug_key', 'score']]
                neg_scores = neg_df['score'].to_numpy(float)
                neg_n71 = np.array([n71_map.get(k, 0.0) for k in neg_df['drug_key']], dtype=float)
                pos_n71 = np.array([n71_map.get(k, 0.0) for k in keys], dtype=float)

                # Spearman correlation of score with n71 among negatives
                rho_d = float(stats.spearmanr(neg_scores, neg_n71).statistic)
                rho_list.append(rho_d)

                # Fill missing positives strictly below all present scores (matching benchmark rule)
                present_ps = ps[~np.isnan(ps)]
                fill_val = max(
                    float(np.max(present_ps)) if len(present_ps) else 0.0,
                    float(np.max(neg_scores)) if len(neg_scores) else 0.0,
                ) + 1.0
                ps_filled = np.where(np.isnan(ps), fill_val, ps)

                n_pos = len(ps_filled)
                n_neg = len(neg_scores)
                scores_d = np.concatenate([ps_filled, neg_scores])
                n71_d = np.concatenate([pos_n71, neg_n71])
                y_d = np.concatenate([np.ones(n_pos, dtype=int), np.zeros(n_neg, dtype=int)])

                # Exact midrank AUROC verification + within-depth-decile permutation
                # Higher rank = higher (-score) = better reversal
                ranks_d = stats.rankdata(-scores_d, method='average')
                obs_rank_auroc = float((ranks_d[:n_pos].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))
                obs_rank_auroc_list.append(obs_rank_auroc)

                bins = pd.qcut(n71_d, q=10, labels=False, duplicates='drop')
                bin_ids = np.asarray(bins, dtype=int)
                rank_sum_perm = np.zeros(N_DEPTH_PERM, dtype=float)
                for b in np.unique(bin_ids):
                    b_mask = (bin_ids == b)
                    p_b = int(y_d[b_mask].sum())
                    if p_b == 0:
                        continue
                    r_b = ranks_d[b_mask]
                    m_b = len(r_b)
                    if p_b == m_b:
                        rank_sum_perm += float(r_b.sum())
                    elif p_b == 1:
                        picks = perm_rng.integers(0, m_b, size=N_DEPTH_PERM)
                        rank_sum_perm += r_b[picks]
                    else:
                        # Exact sampling without replacement of p_b items from m_b per draw
                        for k_draw in range(N_DEPTH_PERM):
                            rank_sum_perm[k_draw] += float(r_b[perm_rng.choice(m_b, size=p_b, replace=False)].sum())
                auroc_perm_d = (rank_sum_perm - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)
                perm_auroc_per_dis.append(auroc_perm_d)

                # Accumulate pooled arrays for nested logistic regression
                y_all.append(y_d)
                dis_idx_all.append(np.full(len(y_d), di, dtype=int))
                n71_all.append(n71_d)
                neg_score_all.append(-scores_d)

            obs_rank_mean = float(np.mean(obs_rank_auroc_list))
            max_rank_auroc_diff = max(max_rank_auroc_diff, abs(obs_rank_mean - obs_auroc))

            perm_mean_auroc_draws = np.mean(perm_auroc_per_dis, axis=0)
            depth_perm_null_mean = float(perm_mean_auroc_draws.mean())
            depth_perm_pval = float(((perm_mean_auroc_draws >= obs_auroc - 1e-12).sum() + 1) / (N_DEPTH_PERM + 1))

            # Nested unpenalized logistic regression:
            # Null: positive ~ disease + z(log1p(n71))
            # Full: positive ~ disease + z(log1p(n71)) + z(-score)
            y_vec = np.concatenate(y_all).astype(float)
            dis_vec = np.concatenate(dis_idx_all)
            log_n71 = np.log1p(np.concatenate(n71_all))
            z_n71 = (log_n71 - log_n71.mean()) / log_n71.std(ddof=0)
            ns_vec = np.concatenate(neg_score_all)
            z_ns = (ns_vec - ns_vec.mean()) / ns_vec.std(ddof=0)

            X_null = np.column_stack([
                np.ones(len(y_vec), dtype=float),
                (dis_vec == 1).astype(float),
                (dis_vec == 2).astype(float),
                z_n71,
            ])
            X_full = np.column_stack([X_null, z_ns])

            beta_null, nll_null, gn_null = fit_unpenalized_logit(X_null, y_vec)
            beta_full, nll_full, gn_full = fit_unpenalized_logit(X_full, y_vec)
            max_grad_norm = max(max_grad_norm, gn_null, gn_full)

            lr_stat = max(0.0, 2.0 * (nll_null - nll_full))
            lr_pval = float(stats.chi2.sf(lr_stat, df=1))
            delta_aic = float(2.0 - lr_stat)  # AIC_full - AIC_null = 2*(5-4) + 2*(nll_full - nll_null)

            rows.append({
                'universe': universe,
                'representation': rep,
                'summary': summ,
                'pfilter': f,
                'variant': v_str,
                'auroc_per_disease': obs_auroc,
                'rho_score_n71': float(np.mean(rho_list)),
                'rho_score_n71_min': float(np.min(rho_list)),
                'rho_score_n71_max': float(np.max(rho_list)),
                'depth_perm_null_mean_auroc': depth_perm_null_mean,
                'depth_perm_excess_auroc': obs_auroc - depth_perm_null_mean,
                'depth_perm_pval': depth_perm_pval,
                'depth_perm_bonferroni_p': min(1.0, depth_perm_pval * n_models),
                'lr_stat': lr_stat,
                'lr_pval': lr_pval,
                'lr_bonferroni_p': min(1.0, lr_pval * n_models),
                'delta_aic_full_minus_null': delta_aic,
                'beta_neg_score': float(beta_full[-1]),
                'beta_log1p_n71_full': float(beta_full[3]),
                'grad_norm_null': gn_null,
                'grad_norm_full': gn_full,
            })

    depth_df = pd.DataFrame(rows)
    depth_df.to_csv(OUT_DIR / 'step3_unified_depth_control.tsv', sep='\t', index=False, float_format='%.10g')

    add_check(
        'depth_perm_rank_sum_matches_auroc',
        f'Midrank AUROC used in within-depth-decile permutation matches exact AUROC across all {len(depth_df)} rows',
        max_rank_auroc_diff,
        max_rank_auroc_diff <= CHECK_TOL,
        f'<= {CHECK_TOL:g}',
    )
    assert max_rank_auroc_diff <= CHECK_TOL

    add_check(
        'depth_logit_mle_gradient_norm',
        f'Unpenalized logistic MLE infinity-norm gradient < {LOGIT_GRAD_TOL:g} across all {len(depth_df) * 2} null/full fits',
        max_grad_norm,
        max_grad_norm < LOGIT_GRAD_TOL,
        f'< {LOGIT_GRAD_TOL:g}',
    )
    assert max_grad_norm < LOGIT_GRAD_TOL

    print(f'  Saved step3_unified_depth_control.tsv ({len(depth_df)} rows, max_grad_norm={max_grad_norm:.2e})', flush=True)
    return depth_df


def run_part2_unified_benchmark():
    print('\n======================================================================')
    print('PART 2: Unified Step-3 FDA-Approved Drug AUC Master Benchmark (46 variants)')
    print('======================================================================', flush=True)
    check_mc_auprc_matches_sklearn()

    sel_path = OUT_DIR / 'selected_mithril_model.tsv'
    sel_before = sel_path.read_bytes()

    variants = []
    for rep in UNIFIED_REPS:
        if rep == 'DEG_LM':
            variants.append((rep, 'TSR', 'none'))
        else:
            for summ in UNIFIED_SUMMARIES:
                variants.append((rep, summ, 'none'))
    for bsumm in BASELINE_SUMMARIES:
        variants.append((BASELINE_REP, bsumm, 'none'))
    n_non_baseline = sum(1 for r, _, _ in variants if r != BASELINE_REP)
    assert len(variants) == 46 and n_non_baseline == 43, (len(variants), n_non_baseline)

    ld = pd.read_csv(s3.LDDDEP, sep='\t', low_memory=False)
    data = {}
    for slug in BENCH_DISEASES:
        cc = s3.load_case_conf(slug)
        rk = load_all_case_rankings(slug)
        pos, excl = s3.positives_and_excluded(slug, cc, ld)
        pos_keys = {k for c in pos.values() for k in c}
        stems = {k for k in pos_keys | excl if len(k) >= s3.MIN_STEM}
        all_keys = set().union(*(set(r['drug_key']) for r in rk.values()))
        salts = {k for k in all_keys - pos_keys - excl if any(k.startswith(st) for st in stems)}
        excl = excl | salts
        shared = set(rk[('mith', 'TSR', 'none')]['drug_key']) & set(rk[('mith', 'sRGES', 'none')]['drug_key'])
        data[slug] = {'rk': rk, 'pos': pos, 'excl': excl, 'shared': shared}
        print(f'  {slug}: {len(rk)} rankings loaded, positives={len(pos)}, excl={len(excl)}, shared={len(shared)}',
              flush=True)

    rng = np.random.default_rng(SEED)
    null_rng = np.random.default_rng(SEED + 1)
    pooled_null_rng = np.random.default_rng(SEED + 2)
    schemes = [('exact', None)] + [(f'1:{r}', r) for r in s3.RATIOS]
    all_metrics = s3.METRICS + ['auprc']

    dis_rows, pos_rows, agg_rows, lodo_rows = [], [], [], []
    max_sk_dis_diff = 0.0
    max_sk_pool_diff = 0.0
    n_sk_dis = 0
    n_sk_pool = 0

    for universe in ('full', 'shared'):
        for v in variants:
            rep, summ, f = v
            is_base = (rep == BASELINE_REP)
            per_dis_q = {sch: [] for sch, _ in schemes}
            per_dis_rec = {sch: [] for sch, _ in schemes}
            per_dis_metric = {sch: [] for sch, _ in schemes}
            per_dis_prev = {sch: [] for sch, _ in schemes}
            per_dis_miss = []
            per_dis_ps, per_dis_neg, per_dis_n_pos = [], [], []
            exact_by_dis = {}

            for slug in BENCH_DISEASES:
                d = data[slug]
                r = d['rk'][v]
                if is_base:
                    family = d['rk'][('DEG', 'sRGES', 'none')]
                else:
                    family = d['rk'][(rep, 'TSR' if summ == 'TSR' else 'sRGES', 'none')]
                structural = set(family['drug_key'])
                if universe == 'shared':
                    r = r[r['drug_key'].isin(d['shared'])]
                    structural &= d['shared']

                ps, keys, active = s3.pos_scores(r, d['pos'], structural)
                ps = ps[active]
                names = [n for n, a in zip(d['pos'], active) if a]
                keys = [k for k, a in zip(keys, active) if a]
                pos_keys = {k for c in d['pos'].values() for k in c}
                neg = r.loc[~r['drug_key'].isin(pos_keys | d['excl']), 'score'].to_numpy()
                if len(ps) == 0:
                    continue

                per_dis_miss.append(np.isnan(ps))
                per_dis_ps.append(ps)
                per_dis_neg.append(neg)
                per_dis_n_pos.append(len(ps))

                for sch, ratio in schemes:
                    if ratio is None:
                        L, T = s3.disease_q(ps, neg)
                        L, T, m_neg = L[None], T[None], len(neg)
                    else:
                        m_neg = min(ratio * len(ps), len(neg))
                        L, T = s3.mc_counts(ps, neg, m_neg, s3.B, rng)
                    q, rec = s3.metrics_from_counts(ps, L, T, m_neg)
                    met = s3.summarise(q, rec)
                    if ratio is None:
                        ap_val = exact_auprc(ps, neg)
                        met['auprc'] = np.array([ap_val], dtype=float)
                    else:
                        met['auprc'] = mc_auprc_from_counts(ps, L, T, m_neg)
                    per_dis_q[sch].append(q)
                    per_dis_rec[sch].append(rec)
                    per_dis_metric[sch].append(met)
                    prev_d = float(len(ps) / (len(ps) + m_neg))
                    per_dis_prev[sch].append(prev_d)

                    row = {
                        'universe': universe,
                        'representation': rep,
                        'summary': summ,
                        'pfilter': f,
                        'variant': f'{rep}|{summ}|{f}',
                        'is_baseline': is_base,
                        'scheme': sch,
                        'disease': slug,
                        'n_positives': len(ps),
                        'n_positives_missing': int(np.isnan(ps).sum()),
                        'positive_coverage': float(1.0 - np.isnan(ps).mean()),
                        'n_negatives': m_neg,
                        'prevalence': prev_d,
                        'ratio_capped_at_pool': bool(ratio is not None and m_neg < ratio * len(ps)),
                    }
                    for k in all_metrics:
                        row[k] = float(met[k].mean())
                        if ratio is not None:
                            row[f'{k}_lo'], row[f'{k}_hi'] = np.percentile(met[k], [2.5, 97.5])
                    row['auprc_over_prevalence'] = float(row['auprc'] / prev_d) if prev_d > 0 else np.nan
                    dis_rows.append(row)

                    if ratio is None:
                        exact_by_dis[slug] = {
                            'auroc': row['auroc'],
                            'pauroc_fpr10': row['pauroc_fpr10'],
                            'auprc': row['auprc'],
                            'prevalence': prev_d,
                            'auprc_over_prevalence': row['auprc_over_prevalence'],
                            'n_positives': len(ps),
                        }
                        # Independent sklearn roc_auc_score(-score) check on every exact per-disease row
                        y_true = np.concatenate([np.ones(len(ps), dtype=int), np.zeros(len(neg), dtype=int)])
                        present_ps = ps[~np.isnan(ps)]
                        fill_val = max(
                            float(np.max(present_ps)) if len(present_ps) else 0.0,
                            float(np.max(neg)) if len(neg) else 0.0,
                        ) + 1.0
                        ps_sk = np.where(np.isnan(ps), fill_val, ps)
                        sk_a = float(roc_auc_score(y_true, -np.concatenate([ps_sk, neg])))
                        max_sk_dis_diff = max(max_sk_dis_diff, abs(row['auroc'] - sk_a))
                        n_sk_dis += 1

                        present_keys = set(r['drug_key'])
                        for n_p, k_p, qq in zip(names, keys, q[0]):
                            pos_rows.append({
                                'universe': universe,
                                'representation': rep,
                                'summary': summ,
                                'pfilter': f,
                                'variant': f'{rep}|{summ}|{f}',
                                'is_baseline': is_base,
                                'disease': slug,
                                'positive': n_p,
                                'drug_key': k_p,
                                'q_negative_pool': float(qq),
                                'missing_from_variant': bool(qq == 1.0 and k_p not in present_keys),
                            })

            # LODO row for this (universe, variant)
            w_dis = {
                'all_3': ('als_NYGC', 'ipf', 'asthma_GSE152004'),
                'drop_als': ('ipf', 'asthma_GSE152004'),
                'drop_ipf': ('als_NYGC', 'asthma_GSE152004'),
                'drop_asthma': ('als_NYGC', 'ipf'),
            }
            lrow = {
                'universe': universe,
                'representation': rep,
                'summary': summ,
                'pfilter': f,
                'variant': f'{rep}|{summ}|{f}',
                'is_baseline': is_base,
                'auroc_als': exact_by_dis['als_NYGC']['auroc'],
                'auroc_ipf': exact_by_dis['ipf']['auroc'],
                'auroc_asthma': exact_by_dis['asthma_GSE152004']['auroc'],
                'pauroc_fpr10_als': exact_by_dis['als_NYGC']['pauroc_fpr10'],
                'pauroc_fpr10_ipf': exact_by_dis['ipf']['pauroc_fpr10'],
                'pauroc_fpr10_asthma': exact_by_dis['asthma_GSE152004']['pauroc_fpr10'],
                'auprc_als': exact_by_dis['als_NYGC']['auprc'],
                'auprc_ipf': exact_by_dis['ipf']['auprc'],
                'auprc_asthma': exact_by_dis['asthma_GSE152004']['auprc'],
            }
            for sub_name, sub_dis in w_dis.items():
                for met_name in ('auroc', 'pauroc_fpr10', 'auprc'):
                    lrow[f'{met_name}_{sub_name}'] = float(np.mean([exact_by_dis[sd][met_name] for sd in sub_dis]))
            lodo_vals = [lrow['auroc_drop_als'], lrow['auroc_drop_ipf'], lrow['auroc_drop_asthma']]
            lrow['auroc_lodo_min'] = float(min(lodo_vals))
            lrow['auroc_lodo_max'] = float(max(lodo_vals))
            lrow['auroc_lodo_range'] = float(max(lodo_vals) - min(lodo_vals))
            lodo_rows.append(lrow)

            # Aggregations: per_disease & per_positive (exact, 1:10, 1:50)
            comp_c = COMPLEXITY_REP[rep] + COMPLEXITY_SUMM[summ]
            pos_weights = np.array(per_dis_n_pos, dtype=float)
            pos_weights = pos_weights / pos_weights.sum()
            miss_all = np.concatenate(per_dis_miss)
            cov_all = float(1.0 - miss_all.mean())

            for sch, ratio in schemes:
                pd_m = {k: np.mean([m_[k] for m_ in per_dis_metric[sch]], axis=0) for k in all_metrics}
                qa = np.concatenate(per_dis_q[sch], axis=-1)
                reca = {fr: np.concatenate([r_[fr] for r_ in per_dis_rec[sch]], axis=-1) for fr in s3.TOP_FRACS}
                pp_m = s3.summarise(qa, reca)
                pp_m['auprc'] = np.sum(
                    [w_i * m_['auprc'] for w_i, m_ in zip(pos_weights, per_dis_metric[sch])], axis=0
                )
                prev_pd = float(np.mean(per_dis_prev[sch]))
                prev_pp = float(np.sum(pos_weights * np.array(per_dis_prev[sch], dtype=float)))

                for agg, mm, prev_agg in (('per_disease', pd_m, prev_pd), ('per_positive', pp_m, prev_pp)):
                    row = {
                        'universe': universe,
                        'representation': rep,
                        'summary': summ,
                        'pfilter': f,
                        'variant': f'{rep}|{summ}|{f}',
                        'is_baseline': is_base,
                        'scheme': sch,
                        'aggregation': agg,
                        'n_diseases': len(per_dis_metric[sch]),
                        'n_positives': qa.shape[-1],
                        'positive_coverage': cov_all,
                        'prevalence': prev_agg,
                    }
                    for k in all_metrics:
                        row[k] = float(mm[k].mean())
                        if ratio is not None:
                            row[f'{k}_lo'], row[f'{k}_hi'] = np.percentile(mm[k], [2.5, 97.5])
                    row['auprc_over_prevalence'] = float(row['auprc'] / prev_agg) if prev_agg > 0 else np.nan
                    if ratio is None:
                        nul = s3.null_metrics(per_dis_miss, agg, null_rng)
                        for k in ('auroc', s3.PRIMARY):
                            row[f'{k}_null_mean'] = float(nul[k].mean())
                            row[f'{k}_p_vs_random_positives'] = float(
                                ((nul[k] >= row[k] - 1e-12).sum() + 1) / (s3.N_NULL + 1)
                            )
                    if agg == 'per_disease' and ratio is None:
                        qs = [x[0] for x in per_dis_q[sch]]
                        vals = []
                        for di, qd in enumerate(qs):
                            for i in range(len(qd)):
                                parts_j = [np.delete(qd, i) if dj == di else qq for dj, qq in enumerate(qs)]
                                parts_j = [p for p in parts_j if len(p)]
                                vals.append(np.mean([(np.maximum(0, s3.MAX_FPR - p) / s3.MAX_FPR).mean() for p in parts_j]))
                        vals = np.array(vals)
                        n_j = len(vals)
                        row[f'{s3.PRIMARY}_jackknife_se'] = float(
                            np.sqrt((n_j - 1) / n_j * ((vals - vals.mean()) ** 2).sum())
                        )
                    row['complexity'] = comp_c
                    agg_rows.append(row)

            # Exact single-table pooled_raw aggregation
            ps_all = np.concatenate(per_dis_ps)
            neg_all = np.concatenate(per_dis_neg)
            L_pool, T_pool = s3.disease_q(ps_all, neg_all)
            q_pool, rec_pool = s3.metrics_from_counts(ps_all, L_pool[None], T_pool[None], len(neg_all))
            pooled_m = s3.summarise(q_pool, rec_pool)
            pooled_m['auprc'] = np.array([exact_auprc(ps_all, neg_all)], dtype=float)
            prev_pool = float(len(ps_all) / (len(ps_all) + len(neg_all)))

            y_true_p = np.concatenate([np.ones(len(ps_all), dtype=int), np.zeros(len(neg_all), dtype=int)])
            present_p = ps_all[~np.isnan(ps_all)]
            fill_p = max(
                float(np.max(present_p)) if len(present_p) else 0.0,
                float(np.max(neg_all)) if len(neg_all) else 0.0,
            ) + 1.0
            ps_sk_p = np.where(np.isnan(ps_all), fill_p, ps_all)
            sk_pool = float(roc_auc_score(y_true_p, -np.concatenate([ps_sk_p, neg_all])))
            max_sk_pool_diff = max(max_sk_pool_diff, abs(float(pooled_m['auroc'].mean()) - sk_pool))
            n_sk_pool += 1

            prow = {
                'universe': universe,
                'representation': rep,
                'summary': summ,
                'pfilter': f,
                'variant': f'{rep}|{summ}|{f}',
                'is_baseline': is_base,
                'scheme': 'exact',
                'aggregation': 'pooled_raw',
                'n_diseases': len(per_dis_ps),
                'n_positives': len(ps_all),
                'positive_coverage': cov_all,
                'prevalence': prev_pool,
            }
            for k in all_metrics:
                prow[k] = float(pooled_m[k].mean())
            prow['auprc_over_prevalence'] = float(prow['auprc'] / prev_pool) if prev_pool > 0 else np.nan
            nul_p = s3.null_metrics(per_dis_miss, 'per_positive', pooled_null_rng)
            for k in ('auroc', s3.PRIMARY):
                prow[f'{k}_null_mean'] = float(nul_p[k].mean())
                prow[f'{k}_p_vs_random_positives'] = float(
                    ((nul_p[k] >= prow[k] - 1e-12).sum() + 1) / (s3.N_NULL + 1)
                )
            prow['complexity'] = comp_c
            agg_rows.append(prow)

        print(f'  Unified benchmark universe={universe}: {len(variants)} variants scored', flush=True)

    sel_df = pd.DataFrame(agg_rows)
    dis_df = pd.DataFrame(dis_rows)
    pos_df = pd.DataFrame(pos_rows)
    lodo_df = pd.DataFrame(lodo_rows)

    # Per-cell Bonferroni adjustment over the 43 non-baseline variants in each universe x exact aggregation
    for universe in ('full', 'shared'):
        for agg in ('per_disease', 'per_positive', 'pooled_raw'):
            mask = (
                (sel_df['universe'] == universe)
                & (sel_df['scheme'] == 'exact')
                & (sel_df['aggregation'] == agg)
                & (~sel_df['is_baseline'])
            )
            n_adj = int(mask.sum())
            assert n_adj == n_non_baseline, (universe, agg, n_adj)
            sel_df.loc[mask, 'auroc_p_bonferroni'] = np.minimum(
                1.0, sel_df.loc[mask, 'auroc_p_vs_random_positives'] * n_adj
            )
            sel_df.loc[mask, 'pauroc_fpr10_p_bonferroni'] = np.minimum(
                1.0, sel_df.loc[mask, 'pauroc_fpr10_p_vs_random_positives'] * n_adj
            )
            if agg == 'per_disease':
                sel_df.loc[mask, 'eligible'] = sel_df.loc[mask, 'auroc'] >= s3.MIN_AUROC
        bmask = (
            (sel_df['universe'] == universe)
            & (sel_df['scheme'] == 'exact')
            & (sel_df['aggregation'] == 'per_disease')
            & (sel_df['is_baseline'])
        )
        sel_df.loc[bmask, 'eligible'] = sel_df.loc[bmask, 'auroc'] >= s3.MIN_AUROC

    # Check: auroc_matches_sklearn
    max_sk_all = max(max_sk_dis_diff, max_sk_pool_diff)
    add_check(
        'auroc_matches_sklearn',
        f'All {n_sk_dis} per-disease and {n_sk_pool} pooled_raw AUROCs match sklearn roc_auc_score(-score)',
        max_sk_all,
        max_sk_all <= CHECK_TOL,
        f'<= {CHECK_TOL:g}',
        f'max_per_dis={max_sk_dis_diff:.2e}, max_pooled={max_sk_pool_diff:.2e}',
    )
    assert max_sk_all <= CHECK_TOL

    # Exact reproduction against stored step3, task1, task01 tables
    def _compare_stored(check_id, ref_file, rep_filter=None, summ_filter=None):
        ref = pd.read_csv(OUT_DIR / ref_file, sep='\t')
        ref_ex = ref[ref['scheme'] == 'exact'].copy()
        if rep_filter is not None:
            ref_ex = ref_ex[ref_ex['representation'].isin(rep_filter)]
        if summ_filter is not None:
            ref_ex = ref_ex[ref_ex['summary'].isin(summ_filter)]
        key_cols = ['universe', 'representation', 'summary', 'pfilter', 'aggregation']
        ref_idx = ref_ex.set_index(key_cols).sort_index()
        our_ex = sel_df[sel_df['scheme'] == 'exact'].set_index(key_cols).reindex(ref_idx.index)
        assert not our_ex[['auroc', 'pauroc_fpr10']].isna().any().any(), f'Missing rows vs {ref_file}'
        raw_diffs, fmt6_diffs = [], []
        for col in ('auroc', 'pauroc_fpr10'):
            a = our_ex[col].to_numpy(float)
            b = ref_idx[col].to_numpy(float)
            raw_diffs.append(np.abs(a - b))
            a6 = np.array([float(f'{x:.6g}') for x in a])
            fmt6_diffs.append(np.abs(a6 - b))
        max_raw = float(np.max(np.concatenate(raw_diffs)))
        max_fmt6 = float(np.max(np.concatenate(fmt6_diffs)))
        passed = (max_fmt6 <= CHECK_TOL) and (max_raw <= 5e-7)
        add_check(
            check_id,
            f'Unified exact AUROC & pAUROC match {ref_file} ({len(ref_idx)} rows across per_disease/per_positive/pooled_raw)',
            max_fmt6,
            passed,
            f'fmt6 <= {CHECK_TOL:g}; raw <= 5e-7',
            f'max_fmt6_diff={max_fmt6:.2e}, max_raw_vs_6g={max_raw:.2e}, n_rows={len(ref_idx)}',
        )
        assert passed, (check_id, max_fmt6, max_raw)

    _compare_stored('unified_reproduces_step3_mithril', 'step3_mithril_model_selection.tsv')
    _compare_stored('unified_reproduces_task1_mith_sig', 'task1_mith_sig_step3_model_selection.tsv',
                    rep_filter={'mith_sig'})
    _compare_stored('unified_reproduces_task01_mith_pw_filt', 'task01_backfill_step3_model_selection.tsv')

    # Depth-conditional audit
    depth_df = run_depth_control_audit(data, variants, sel_df)

    # Save unified tables (high precision)
    sel_df.to_csv(OUT_DIR / 'step3_unified_all_models_selection.tsv', sep='\t', index=False, float_format='%.10g')
    dis_df.to_csv(OUT_DIR / 'step3_unified_all_models_per_disease.tsv', sep='\t', index=False, float_format='%.10g')
    pos_df.to_csv(OUT_DIR / 'step3_unified_all_models_positive_percentiles.tsv', sep='\t', index=False, float_format='%.10g')
    lodo_df.to_csv(OUT_DIR / 'step3_unified_lodo_sensitivity.tsv', sep='\t', index=False, float_format='%.10g')

    assert sel_path.read_bytes() == sel_before, 'selected_mithril_model.tsv was modified!'
    add_check(
        'selected_mithril_model_untouched',
        'Pre-existing selected_mithril_model.tsv is byte-identical after unified benchmark',
        0.0,
        True,
        '== 0 bytes changed',
    )
    return sel_df, dis_df, pos_df, lodo_df, depth_df


# ---------------------------------------------------------------------------
# Part 3: TCGA IC50 dose/time window restriction check (restrict_to_valid_dose_time)
# ---------------------------------------------------------------------------

def load_tcga_deg_instances(cancer):
    """Load the 71 per-instance DEG CS runs for a TCGA cancer (including BRCA_LumA)."""
    if cancer == 'BRCA_LumA':
        u = pd.read_csv(B_DIR / 'brca_lumA_wsRGES_cs_runs_used.tsv', sep='\t', dtype=str)
        u = u[(u['config'] == 'DEG') & (u['cell_line'] != 'all')]
    else:
        u = pd.read_csv(B_DIR / 'tcga_wsRGES_cs_runs_used.tsv', sep='\t', dtype=str)
        u = u[(u['cancer'] == cancer) & (u['config'] == 'DEG') & (u['cell_line'] != 'all')]
    assert len(u) == 71 and u['cell_line'].is_unique, (cancer, len(u))
    parts = []
    for _, r in u.iterrows():
        df, _, rid = load_cs_run(disease=cancer, landmark_disease=False, selected_cs_run_id=r['cs_run_id'], verbose=False)
        assert rid == r['cs_run_id'] and len(df) == int(r['n_rows'])
        parts.append(df[['LINCS_id', 'connectivity_score']].assign(cell_line=r['cell_line']))
    return pd.concat(parts, ignore_index=True)


def run_part3_restrict_dose_time_check(md):
    print('\n======================================================================')
    print('PART 3: restrict_to_valid_dose_time (True vs False) TCGA IC50 Check')
    print('======================================================================', flush=True)
    wt64 = pd.read_csv(B_DIR / 'tcga_cell_line_weights.tsv', sep='\t')
    wl64 = pd.read_csv(B_DIR / 'tcga_brca_lumA_cell_line_weights.tsv', sep='\t')
    cov = pd.read_csv(B_DIR / 'LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv', sep='\t')

    tcga_corr = pd.read_csv(B_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', sep='\t')
    luma_corr = pd.read_csv(B_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', sep='\t')
    tcga_bcr = pd.read_csv(B_DIR / 'tcga_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')
    luma_bcr = pd.read_csv(B_DIR / 'brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')

    ic50_map = {
        'BRCA_LumA__MCF7__SD8': s7.load_sd8_ic50('BRCA', 'MCF7'),
        'BRCA__MCF7__SD8': s7.load_sd8_ic50('BRCA', 'MCF7'),
        'COAD__HT29__SD8': s7.load_sd8_ic50('COAD', 'HT29'),
        'LIHC__HUH7__SD8': s7.load_coverage_ic50(cov, 'sd8_huh7_ic50_median_nM'),
        'LIHC__HUH7__ChEMBL37': s7.load_coverage_ic50(cov, 'chembl_huh7_ic50_median_nM'),
        'LIHC__HEPG2__SD8': s7.load_coverage_ic50(cov, 'sd8_hepg2_ic50_median_nM'),
        'LIHC__HEPG2__ChEMBL37': s7.load_coverage_ic50(cov, 'chembl_hepg2_ic50_median_nM'),
    }

    scores = {}
    max_repro_diff = 0.0
    for cancer in TCGA:
        inst = load_tcga_deg_instances(cancer)
        x = inst.assign(LINCS_id=inst['LINCS_id'].astype(str)).merge(md, left_on='LINCS_id', right_on='id')
        for c in ('pert_dose', 'pert_time', 'connectivity_score'):
            x[c] = pd.to_numeric(x[c], errors='coerce')

        w_chen = cor_weights_for_disease('BRCA' if cancer == 'BRCA_LumA' else cancer)
        if cancer == 'BRCA_LumA':
            w_64 = dict(zip(wl64['lincs_cell_id'], wl64['cor']))
            ref_corr = luma_corr[(luma_corr['cancer'] == 'BRCA_LumA') & (luma_corr['config'] == 'DEG') & (luma_corr['collapse'] == 'wsRGES')]
            ref_bcr = luma_bcr[(luma_bcr['collapse'] == 'wsRGES_chen2017w')]
        else:
            w_64 = dict(zip(wt64.loc[wt64['cancer'] == cancer, 'lincs_cell_id'],
                            wt64.loc[wt64['cancer'] == cancer, 'cor']))
            ref_corr = tcga_corr[(tcga_corr['cancer'] == cancer) & (tcga_corr['config'] == 'DEG') & (tcga_corr['collapse'] == 'wsRGES')]
            ref_bcr = tcga_bcr[(tcga_bcr['cancer'] == cancer) & (tcga_bcr['collapse'] == 'wsRGES_chen2017w')]

        model_specs = [
            ('DEG__binchen_r | wsRGES_chen2017w', w_chen, 'binchen_r', ref_bcr.set_index(DRUG)['score']),
            ('DEG | wsRGES', w_64, 'corrected', ref_corr.set_index(DRUG)['score']),
        ]
        for mname, weights, mode, ref_s in model_specs:
            s_t = compute_sRGES(
                x, score_col='connectivity_score', drug_col=DRUG, cell_col='cell_id',
                cell_line_weights=weights, srges_diff_mode=mode, restrict_to_valid_dose_time=True,
            ).set_index(DRUG)['sRGES']
            s_f = compute_sRGES(
                x, score_col='connectivity_score', drug_col=DRUG, cell_col='cell_id',
                cell_line_weights=weights, srges_diff_mode=mode, restrict_to_valid_dose_time=False,
            ).set_index(DRUG)['sRGES']
            common_r = s_t.index.intersection(ref_s.index)
            assert len(common_r) == len(s_t) == len(ref_s), (cancer, mname, len(s_t), len(ref_s))
            max_repro_diff = max(max_repro_diff, float((s_t[common_r] - ref_s[common_r]).abs().max()))
            scores[(cancer, mname)] = {'true': s_t, 'false': s_f}

    add_check(
        'part3_reproduces_stored_tcga_scores',
        'restrict_to_valid_dose_time=True matches stored TCGA per-drug scores across 4 cancers x 2 models',
        max_repro_diff,
        max_repro_diff <= CHECK_TOL,
        f'<= {CHECK_TOL:g}',
    )
    assert max_repro_diff <= CHECK_TOL

    rows = []
    for pid, cancer, _line, _src, _role, _lab in s7.PANELS:
        y = ic50_map[pid]
        for mname in ('DEG__binchen_r | wsRGES_chen2017w', 'DEG | wsRGES'):
            s_t = scores[(cancer, mname)]['true']
            s_f = scores[(cancer, mname)]['false']

            all_sh = s_t.index.intersection(s_f.index)
            all_diff = (s_t[all_sh] - s_f[all_sh]).abs()
            n_all_diff = int((all_diff > CHECK_TOL).sum())
            max_all_diff = float(all_diff.max()) if len(all_sh) else np.nan
            rho_all = float(stats.spearmanr(s_t[all_sh], s_f[all_sh]).statistic)

            idx_t = s_t.index.intersection(y.index)
            idx_f = s_f.index.intersection(y.index)
            idx_sh = idx_t.intersection(idx_f)
            r_t = float(stats.spearmanr(s_t[idx_t], y[idx_t]).statistic)
            r_f = float(stats.spearmanr(s_f[idx_f], y[idx_f]).statistic)
            pan_diff = (s_t[idx_sh] - s_f[idx_sh]).abs()
            n_pan_diff = int((pan_diff > CHECK_TOL).sum())
            max_pan_diff = float(pan_diff.max()) if len(idx_sh) else np.nan
            rho_pan = float(stats.spearmanr(s_t[idx_sh], s_f[idx_sh]).statistic)

            rows.append({
                'panel': pid,
                'cancer': cancer,
                'model': mname,
                'n_drugs_true': len(idx_t),
                'n_drugs_false': len(idx_f),
                'n_drugs_diff_score': n_pan_diff,
                'max_abs_score_diff': max_pan_diff,
                'spearman_r_true': r_t,
                'spearman_r_false': r_f,
                'delta_rho': r_f - r_t,
                'rho_between_scores': rho_pan,
                'n_all_drugs_true': len(s_t),
                'n_all_drugs_false': len(s_f),
                'n_all_drugs_diff_score': n_all_diff,
                'max_abs_score_diff_all_drugs': max_all_diff,
                'rho_between_scores_all_drugs': rho_all,
            })

    res_df = pd.DataFrame(rows)
    res_df.to_csv(OUT_DIR / 'step7_restrict_dose_time_check.tsv', sep='\t', index=False, float_format='%.10g')
    print(res_df[['panel', 'model', 'n_drugs_true', 'n_drugs_false', 'n_drugs_diff_score',
                  'spearman_r_true', 'spearman_r_false', 'delta_rho', 'n_all_drugs_diff_score']].to_string(index=False),
          flush=True)
    return res_df


# ---------------------------------------------------------------------------
# Dynamic positive-count and positive-level bootstrap helpers (zero literals)
# ---------------------------------------------------------------------------

def _dynamic_pos_counts(dis_df):
    """Derive exact per-universe, per-family, and per-disease positive counts from dis_df."""
    ex = dis_df[dis_df['scheme'] == 'exact']
    info = {}
    for univ in ('shared', 'full'):
        u_ex = ex[ex['universe'] == univ]
        # Per-instance reference: DEG | wsRGES; TSR reference: DEG | TSR
        pi_sub = u_ex[(u_ex['representation'] == 'DEG') & (u_ex['summary'] == 'wsRGES')].set_index('disease')['n_positives']
        tsr_sub = u_ex[(u_ex['representation'] == 'DEG') & (u_ex['summary'] == 'TSR')].set_index('disease')['n_positives']
        pi_by_dis = {d: int(pi_sub.loc[d]) for d in BENCH_DISEASES}
        tsr_by_dis = {d: int(tsr_sub.loc[d]) for d in BENCH_DISEASES}
        info[univ] = {
            'per_inst_by_dis': pi_by_dis,
            'tsr_by_dis': tsr_by_dis,
            'per_inst_total': int(sum(pi_by_dis.values())),
            'tsr_total': int(sum(tsr_by_dis.values())),
        }
    return info


def _bootstrap_per_disease_auroc_ci(pos_df, universe, variant, disease, rng):
    """Positive-level bootstrap 95% CI of AUROC = mean(1 - q) for one (universe, variant, disease)."""
    q = pos_df[
        (pos_df['universe'] == universe)
        & (pos_df['variant'] == variant)
        & (pos_df['disease'] == disease)
    ]['q_negative_pool'].to_numpy(float)
    n = len(q)
    if n <= 1:
        val = float(1.0 - q.mean()) if n == 1 else np.nan
        return val, val
    aucs = 1.0 - q
    idx = rng.integers(0, n, size=(N_FIG_BOOT, n))
    boot_means = aucs[idx].mean(axis=1)
    lo, hi = np.percentile(boot_means, [2.5, 97.5])
    return float(lo), float(hi)


def _bootstrap_all3_auroc_ci(pos_df, universe, variant, rng):
    """Stratified positive-level bootstrap 95% CI of unweighted per-disease AUROC across all 3 diseases."""
    sub = pos_df[(pos_df['universe'] == universe) & (pos_df['variant'] == variant)]
    dis_boots = []
    for d in BENCH_DISEASES:
        q = sub.loc[sub['disease'] == d, 'q_negative_pool'].to_numpy(float)
        aucs = 1.0 - q
        n = len(aucs)
        idx = rng.integers(0, n, size=(N_FIG_BOOT, n))
        dis_boots.append(aucs[idx].mean(axis=1))
    mean_boot = np.mean(dis_boots, axis=0)
    lo, hi = np.percentile(mean_boot, [2.5, 97.5])
    return float(lo), float(hi)


# ---------------------------------------------------------------------------
# Figures (Potestio JCP style, 300 DPI, zero hardcoded counts, shared scales)
# ---------------------------------------------------------------------------

def plot_fig1_unified_heatmap(sel_df, dis_df, lodo_df):
    apply_style()
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    pc = _dynamic_pos_counts(dis_df)

    row_order = []
    for rep in UNIFIED_REPS:
        if rep == 'DEG_LM':
            row_order.append(f'{rep}|TSR|none')
        else:
            for summ in UNIFIED_SUMMARIES:
                row_order.append(f'{rep}|{summ}|none')
    for bsumm in BASELINE_SUMMARIES:
        row_order.append(f'{BASELINE_REP}|{bsumm}|none')
    n_rows = len(row_order)

    labels = []
    for v in row_order:
        rep, summ, _ = v.split('|')
        if rep == BASELINE_REP:
            labels.append(f'BASELINE: {summ}')
        else:
            labels.append(f'{rep} | {summ}')

    rep_list = [v.split('|')[0] for v in row_order]
    dividers = [i - 0.5 for i in range(1, n_rows) if rep_list[i] != rep_list[i - 1]]

    # Shared AUPRC / prevalence (fold-enrichment) colorbar scale across BOTH shared and full universes
    ex_pd_all = sel_df[
        (sel_df['scheme'] == 'exact') & (sel_df['aggregation'] == 'per_disease')
    ]
    fe_vmax = max(10.0, float(np.ceil(float(ex_pd_all['auprc_over_prevalence'].max()) * 1.05)))

    fig = plt.figure(figsize=(22.0, 17.5))
    gs = GridSpec(
        1, 8, figure=fig,
        width_ratios=[4.7, 1.15, 1.25, 0.55, 4.7, 1.15, 1.25, 0.05],
        wspace=0.14,
    )

    sh_d = pc['shared']['per_inst_by_dis']
    fu_pi = pc['full']['per_inst_by_dis']
    fu_tsr = pc['full']['tsr_by_dis']
    universes = [
        (
            'shared',
            (f"Shared universe (n={pc['shared']['per_inst_total']}: "
             f"Asthma={sh_d['asthma_GSE152004']}, IPF={sh_d['ipf']}, ALS={sh_d['als_NYGC']})"),
            (0, 1, 2),
        ),
        (
            'full',
            (f"Full universe (per-inst n={pc['full']['per_inst_total']} "
             f"[{fu_pi['asthma_GSE152004']}/{fu_pi['ipf']}/{fu_pi['als_NYGC']}]; "
             f"TSR n={pc['full']['tsr_total']} "
             f"[{fu_tsr['asthma_GSE152004']}/{fu_tsr['ipf']}/{fu_tsr['als_NYGC']}])"),
            (4, 5, 6),
        ),
    ]

    for u_idx, (univ, u_title, (c0, c1, c2)) in enumerate(universes):
        ex_pd = sel_df[
            (sel_df['universe'] == univ) & (sel_df['scheme'] == 'exact') & (sel_df['aggregation'] == 'per_disease')
        ].set_index('variant').reindex(row_order)
        ex_pool = sel_df[
            (sel_df['universe'] == univ) & (sel_df['scheme'] == 'exact') & (sel_df['aggregation'] == 'pooled_raw')
        ].set_index('variant').reindex(row_order)
        ld_u = lodo_df[lodo_df['universe'] == univ].set_index('variant').reindex(row_order)

        auroc_mat = np.column_stack([
            ex_pd['auroc'].to_numpy(float),
            ex_pool['auroc'].to_numpy(float),
            ld_u['auroc_asthma'].to_numpy(float),
            ld_u['auroc_ipf'].to_numpy(float),
            ld_u['auroc_als'].to_numpy(float),
        ])
        pauroc_mat = ex_pd['pauroc_fpr10'].to_numpy(float)[:, None]
        fe_mat = ex_pd['auprc_over_prevalence'].to_numpy(float)[:, None]
        npos_arr = ex_pd['n_positives'].to_numpy(int)

        ax_a = fig.add_subplot(gs[0, c0])
        ax_p = fig.add_subplot(gs[0, c1], sharey=ax_a)
        ax_r = fig.add_subplot(gs[0, c2], sharey=ax_a)

        im_a = ax_a.imshow(auroc_mat, aspect='auto', cmap='RdBu_r', vmin=0.0, vmax=1.0)
        im_p = ax_p.imshow(pauroc_mat, aspect='auto', cmap='YlGnBu', vmin=0.0, vmax=0.35)
        im_r = ax_r.imshow(fe_mat, aspect='auto', cmap='YlOrBr', vmin=0.0, vmax=fe_vmax)

        ax_a.set_xticks(range(5))
        ax_a.set_xticklabels(['per_dis\nAUROC', 'pooled\nAUROC', 'Asthma\nAUROC', 'IPF\nAUROC', 'ALS\nAUROC'], fontsize=8.5)
        ax_p.set_xticks([0])
        ax_p.set_xticklabels(['pAUROC\n@10%'], fontsize=8.5)
        ax_r.set_xticks([0])
        ax_r.set_xticklabels(['AUPRC /\nprev (x)'], fontsize=8.5)

        if u_idx == 0:
            ax_a.set_yticks(range(n_rows))
            ax_a.set_yticklabels(labels, fontsize=7.9)
            for tl, v in zip(ax_a.get_yticklabels(), row_order):
                if v.startswith(BASELINE_REP):
                    tl.set_fontweight('bold')
                    tl.set_color('#922b21')
                elif v.startswith('DEG_sig|'):
                    tl.set_color('#1f4e9c')
                    tl.set_fontweight('bold')
        else:
            # Show dynamic positive count per row on full-universe y-axis so TSR vs per-instance n is explicit
            ax_a.set_yticks(range(n_rows))
            ax_a.set_yticklabels([f'n={n}' for n in npos_arr], fontsize=6.8, color='0.35')
        ax_p.tick_params(axis='y', labelleft=False)
        ax_r.tick_params(axis='y', labelleft=False)

        for ax in (ax_a, ax_p, ax_r):
            ax.grid(False)
            for div in dividers:
                lw = 1.6 if div == dividers[-1] else 0.7
                col = '#111111' if div == dividers[-1] else '#444444'
                ax.axhline(div, color=col, lw=lw)

        for i in range(n_rows):
            for j in range(5):
                val = auroc_mat[i, j]
                if np.isfinite(val):
                    ax_a.text(j, i, f'{val:.2f}', ha='center', va='center', fontsize=6.5,
                              color='white' if (val < 0.22 or val > 0.78) else '#111111')
            vp = pauroc_mat[i, 0]
            if np.isfinite(vp):
                ax_p.text(0, i, f'{vp:.2f}', ha='center', va='center', fontsize=6.5,
                          color='white' if vp > 0.21 else '#111111')
            vf = fe_mat[i, 0]
            if np.isfinite(vf):
                ax_r.text(0, i, f'{vf:.1f}x', ha='center', va='center', fontsize=6.4,
                          color='white' if vf > 0.58 * fe_vmax else '#111111')

        panel_tag = 'a)' if u_idx == 0 else 'b)'
        ax_a.set_title(f'{panel_tag} {u_title}', fontsize=9.8, fontweight='bold', loc='left', pad=8)

        cb_a = fig.colorbar(im_a, ax=ax_a, orientation='horizontal', fraction=0.024, pad=0.04,
                            label='AUROC (0.50 = chance)')
        cb_a.ax.tick_params(labelsize=7.5)
        cb_p = fig.colorbar(im_p, ax=ax_p, orientation='horizontal', fraction=0.024, pad=0.04,
                            ticks=[0.0, 0.15, 0.30])
        cb_p.set_label('pAUROC\n@10%', fontsize=7.6)
        cb_p.ax.tick_params(labelsize=7.0)
        fe_ticks = [0.0, round(fe_vmax / 2.0, 1), round(fe_vmax, 1)]
        cb_r = fig.colorbar(im_r, ax=ax_r, orientation='horizontal', fraction=0.024, pad=0.04,
                            ticks=fe_ticks)
        cb_r.set_label('AUPRC/prev\n(shared)', fontsize=7.6)
        cb_r.ax.tick_params(labelsize=7.0)

    n_cs = n_rows - len(BASELINE_SUMMARIES)
    fig.suptitle(
        f'Unified FDA-Approved Drug Benchmark Across All {n_rows} Variants '
        f'({n_cs} CS Models Across {len(UNIFIED_REPS)} Representations + {len(BASELINE_SUMMARIES)} Depth Baselines)',
        fontsize=12.2, fontweight='bold', y=0.985,
    )
    fig.subplots_adjust(left=0.145, right=0.975, top=0.935, bottom=0.070)
    out_png = IMG_DIR / 'step3_unified_fig1_auroc_pauroc_auprc_heatmap.png'
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f'  Saved {out_png.name}', flush=True)


def plot_fig2_deg_vs_degsig_and_lodo(sel_df, dis_df, pos_df, lodo_df):
    apply_style()
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    pc = _dynamic_pos_counts(dis_df)
    boot_rng = np.random.default_rng(SEED + 777)

    fig, axes = plt.subplots(2, 2, figsize=(17.2, 13.0))

    rep_colors = {
        'DEG': '#5d6d7e',
        'DEG_sig': '#c0392b',
        'mith': '#1f4e9c',
        'mith_sig': '#e67e22',
        'mith_LM': '#2e86c1',
        'mith_pw': '#27ae60',
        'mith_pw_filt': '#8e44ad',
        BASELINE_REP: '#111111',
    }
    compare_reps = ('DEG', 'DEG_sig', 'mith', 'mith_sig')
    x = np.arange(len(UNIFIED_SUMMARIES))
    width = 0.19

    sh_d = pc['shared']['per_inst_by_dis']
    fu_pi = pc['full']['per_inst_by_dis']
    fu_tsr = pc['full']['tsr_by_dis']
    panel_titles = {
        'shared': (
            f"a) Shared universe (n={pc['shared']['per_inst_total']}: "
            f"Asthma={sh_d['asthma_GSE152004']}, IPF={sh_d['ipf']}, ALS={sh_d['als_NYGC']}): per-disease AUROC"
        ),
        'full': (
            f"b) Full universe (per-inst n={pc['full']['per_inst_total']}, "
            f"TSR n={pc['full']['tsr_total']}): per-disease AUROC"
        ),
    }

    # Panels a & b: Paired comparison DEG vs DEG_sig vs mith vs mith_sig vs depth baselines, y starting at 0.0
    for ax, univ in zip((axes[0, 0], axes[0, 1]), ('shared', 'full')):
        ex = sel_df[
            (sel_df['universe'] == univ) & (sel_df['scheme'] == 'exact') & (sel_df['aggregation'] == 'per_disease')
        ]
        b64 = float(ex.loc[(ex['representation'] == BASELINE_REP) & (ex['summary'] == 'n_instances_64lines'), 'auroc'].iloc[0])
        b71 = float(ex.loc[(ex['representation'] == BASELINE_REP) & (ex['summary'] == 'n_instances_71lines'), 'auroc'].iloc[0])
        bcl = float(ex.loc[(ex['representation'] == BASELINE_REP) & (ex['summary'] == 'n_cell_lines'), 'auroc'].iloc[0])

        ax.axhline(0.50, color='0.45', ls=':', lw=1.1, label='Chance (0.50)')
        ax.axhline(b64, color='#555555', ls='-.', lw=1.2, label=f'n_instances_64lines ({b64:.3f})')
        ax.axhline(b71, color='#111111', ls='--', lw=1.5, label=f'n_instances_71lines ({b71:.3f})')
        ax.axhline(bcl, color='#7b241c', ls=':', lw=1.4, label=f'n_cell_lines ({bcl:.3f})')

        for k, rep in enumerate(compare_reps):
            vals = [
                float(ex.loc[(ex['representation'] == rep) & (ex['summary'] == s), 'auroc'].iloc[0])
                for s in UNIFIED_SUMMARIES
            ]
            offs = (k - (len(compare_reps) - 1) / 2.0) * width
            bars = ax.bar(x + offs, vals, width=width * 0.92, color=rep_colors[rep], alpha=0.88,
                          label=rep, edgecolor='white', lw=0.4)
            for b, v in zip(bars, vals):
                ax.text(b.get_x() + b.get_width() / 2.0, v + 0.015, f'{v:.2f}',
                        ha='center', va='bottom', fontsize=6.4, rotation=90,
                        bbox={'facecolor': 'white', 'edgecolor': 'none', 'pad': 0.3, 'alpha': 0.80})

        # Dynamic n_positives per summary column on x-axis
        x_labels = []
        for s in UNIFIED_SUMMARIES:
            n_s = int(ex.loc[(ex['representation'] == 'DEG') & (ex['summary'] == s), 'n_positives'].iloc[0])
            x_labels.append(f'{s}\n(n={n_s})')
        ax.set_xticks(x)
        ax.set_xticklabels(x_labels, fontsize=8.3)
        ax.set_ylim(0.0, 1.06)
        ax.set_ylabel('Exact per-disease AUROC', fontsize=9.5)
        ax.set_title(panel_titles[univ], fontsize=10.0, fontweight='bold')
        ax.grid(True, axis='y', ls='--', color='0.82')
        ax.legend(fontsize=7.3, loc='upper right', ncol=2, frameon=True, framealpha=0.92)

    # Panel c: Per-disease AUROC breakdown (Asthma, IPF, ALS) at wsRGES + depth baselines with positive-level bootstrap 95% CIs
    ax_c = axes[1, 0]
    ld_full = lodo_df[lodo_df['universe'] == 'full']
    c_specs = (
        [(r, 'wsRGES') for r in ('DEG', 'DEG_sig', 'mith', 'mith_LM', 'mith_pw', 'mith_pw_filt', 'mith_sig')]
        + [(BASELINE_REP, 'n_instances_64lines'), (BASELINE_REP, 'n_instances_71lines'), (BASELINE_REP, 'n_cell_lines')]
    )
    xc = np.arange(len(c_specs))
    dis_cols = [
        ('asthma_GSE152004', 'auroc_asthma', f"Asthma (n={fu_pi['asthma_GSE152004']})", '#1f4e9c'),
        ('ipf', 'auroc_ipf', f"IPF (n={fu_pi['ipf']}; 2-drug span)", '#27ae60'),
        ('als_NYGC', 'auroc_als', f"ALS (n={fu_pi['als_NYGC']}; 2-drug span)", '#c0392b'),
    ]
    wc = 0.25
    ax_c.axhline(0.50, color='0.45', ls=':', lw=1.1)
    for j, (dslug, col, dlab, dcol) in enumerate(dis_cols):
        vals, lo_err, hi_err = [], [], []
        for r, s in c_specs:
            v_str = f'{r}|{s}|none'
            v = float(ld_full.loc[ld_full['variant'] == v_str, col].iloc[0])
            lo, hi = _bootstrap_per_disease_auroc_ci(pos_df, 'full', v_str, dslug, boot_rng)
            vals.append(v)
            lo_err.append(max(0.0, v - lo))
            hi_err.append(max(0.0, hi - v))
        offs = (j - 1.0) * wc
        ax_c.bar(
            xc + offs, vals, width=wc * 0.90, color=dcol, alpha=0.82, label=dlab,
            edgecolor='white', lw=0.4, yerr=[lo_err, hi_err],
            error_kw={'ecolor': '#222222', 'elinewidth': 0.85, 'capsize': 1.8, 'alpha': 0.75},
        )

    c_xlabels = []
    for r, s in c_specs:
        if r == BASELINE_REP:
            short = {'n_instances_64lines': 'base\nn64', 'n_instances_71lines': 'base\nn71', 'n_cell_lines': 'base\nnCells'}[s]
            c_xlabels.append(short)
        else:
            c_xlabels.append(f'{r}\n|wsRGES')
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels(c_xlabels, fontsize=7.6)
    ax_c.set_ylim(0.0, 1.12)
    ax_c.set_ylabel('Per-disease AUROC with 95% positive-bootstrap CI', fontsize=9.2)
    ax_c.set_title(
        f"c) Per-disease AUROC at wsRGES vs depth baselines (full universe, n={fu_pi['asthma_GSE152004']}/{fu_pi['ipf']}/{fu_pi['als_NYGC']})",
        fontsize=9.9, fontweight='bold',
    )
    ax_c.grid(True, axis='y', ls='--', color='0.82')
    ax_c.legend(fontsize=7.8, loc='upper right', frameon=True, framealpha=0.92)

    # Panel d: Leave-One-Disease-Out (LODO) sensitivity + stratified positive-bootstrap 95% CI + baseline lines in legend
    ax_d = axes[1, 1]
    key_models = [
        f'{BASELINE_REP}|n_instances_64lines|none',
        f'{BASELINE_REP}|n_instances_71lines|none',
        f'{BASELINE_REP}|n_cell_lines|none',
        'DEG|wsRGES|none',
        'DEG_sig|wsRGES|none',
        'DEG|sRGES|none',
        'DEG_sig|sRGES|none',
        'mith|wsRGES|none',
        'mith_sig|wsRGES|none',
        'mith|sRGES|none',
        'mith_sig|sRGES|none',
        'mith_LM|sRGES|none',
        'mith|TSR|none',
        'DEG_sig|TSR|none',
    ]
    top3 = ld_full[~ld_full['is_baseline']].sort_values('auroc_all_3', ascending=False)['variant'].head(3).tolist()
    for tv in top3:
        if tv not in key_models:
            key_models.append(tv)
    sub_lodo = ld_full[ld_full['variant'].isin(key_models)].sort_values('auroc_all_3').reset_index(drop=True)
    yd = np.arange(len(sub_lodo))

    b71_all3 = float(ld_full.loc[ld_full['variant'] == f'{BASELINE_REP}|n_instances_71lines|none', 'auroc_all_3'].iloc[0])
    bcl_all3 = float(ld_full.loc[ld_full['variant'] == f'{BASELINE_REP}|n_cell_lines|none', 'auroc_all_3'].iloc[0])
    ax_d.axvline(0.50, color='0.45', ls=':', lw=1.1, label='Chance (0.50)')
    ax_d.axvline(b71_all3, color='#111111', ls='--', lw=1.3, alpha=0.80,
                 label=f'baseline_n_instances_71lines ({b71_all3:.3f})')
    ax_d.axvline(bcl_all3, color='#7b241c', ls='-.', lw=1.2, alpha=0.75,
                 label=f'baseline_n_cell_lines ({bcl_all3:.3f})')

    # Stratified positive-level bootstrap 95% CI around all-3 mean (thin light band)
    ci_los, ci_his = [], []
    for _, r in sub_lodo.iterrows():
        lo, hi = _bootstrap_all3_auroc_ci(pos_df, 'full', r['variant'], boot_rng)
        ci_los.append(lo)
        ci_his.append(hi)
    ax_d.hlines(yd, ci_los, ci_his, color='#aed6f1', lw=5.0, alpha=0.65, zorder=1,
                label='95% positive-bootstrap CI (all 3)')

    ax_d.hlines(yd, sub_lodo['auroc_lodo_min'], sub_lodo['auroc_lodo_max'], color='0.45', lw=1.8, zorder=2,
                label='LODO range (min to max)')
    ax_d.scatter(sub_lodo['auroc_all_3'], yd, color='#111111', s=40, zorder=5, label='All 3 diseases')
    ax_d.scatter(sub_lodo['auroc_drop_als'], yd, color='#c0392b', marker='^', s=34, zorder=4,
                 label=f"Drop ALS (n={fu_pi['als_NYGC']}/{fu_tsr['als_NYGC']})")
    ax_d.scatter(sub_lodo['auroc_drop_ipf'], yd, color='#27ae60', marker='s', s=30, zorder=4,
                 label=f"Drop IPF (n={fu_pi['ipf']})")
    ax_d.scatter(sub_lodo['auroc_drop_asthma'], yd, color='#1f4e9c', marker='D', s=30, zorder=4,
                 label=f"Drop Asthma (n={fu_pi['asthma_GSE152004']}/{fu_tsr['asthma_GSE152004']})")

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([
        f"BASELINE: {r['summary']}" if r['representation'] == BASELINE_REP
        else f"{r['representation']} | {r['summary']}"
        for _, r in sub_lodo.iterrows()
    ], fontsize=7.9)
    for tl, (_, r) in zip(ax_d.get_yticklabels(), sub_lodo.iterrows()):
        if r['representation'] == BASELINE_REP:
            tl.set_fontweight('bold')
            tl.set_color('#922b21')
    ax_d.set_xlim(0.15, 1.02)
    ax_d.set_xlabel('Per-disease AUROC under LODO subsets & 95% positive-bootstrap CI (full universe)', fontsize=9.0)
    ax_d.set_title('d) Leave-One-Disease-Out (LODO) sensitivity & bootstrap uncertainty', fontsize=10.0, fontweight='bold')
    ax_d.grid(True, axis='x', ls='--', color='0.82')
    ax_d.legend(fontsize=7.0, loc='lower left', ncol=2, frameon=True, framealpha=0.92)

    fig.suptitle(
        'DEG vs DEG_sig vs MITHrIL vs Profiling-Depth Baselines, Per-Disease Breakdown, and LODO Sensitivity',
        fontsize=12.4, fontweight='bold',
    )
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    out_png = IMG_DIR / 'step3_unified_fig2_deg_vs_degsig_and_lodo.png'
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f'  Saved {out_png.name}', flush=True)


# ---------------------------------------------------------------------------
# Programmatic Summary Markdown (zero hand-transcribed numbers!)
# ---------------------------------------------------------------------------

def _fmt_table(df, cols, fmts=None):
    fmts = fmts or {}
    header = '| ' + ' | '.join(cols) + ' |'
    sep = '| ' + ' | '.join('---' for _ in cols) + ' |'
    lines = [header, sep]
    for _, r in df.iterrows():
        vals = []
        for c in cols:
            v = r[c]
            if pd.isna(v):
                vals.append('—')
            elif c in fmts:
                vals.append(fmts[c].format(v))
            elif isinstance(v, (float, np.floating)):
                vals.append(f'{v:.4f}')
            else:
                vals.append(str(v).replace('|', '\\|'))
        lines.append('| ' + ' | '.join(vals) + ' |')
    return '\n'.join(lines)


def _paired_wilcoxon_q(pos_df, universe, summary, rep_a='DEG_sig', rep_b='DEG'):
    """Exact paired two-sided Wilcoxon signed-rank test on positive quantile q (rep_a vs rep_b)."""
    sub = pos_df[(pos_df['universe'] == universe) & (pos_df['summary'] == summary)]
    a = sub[sub['representation'] == rep_a].set_index(['disease', 'positive'])['q_negative_pool']
    b = sub[sub['representation'] == rep_b].set_index(['disease', 'positive'])['q_negative_pool']
    common = a.index.intersection(b.index)
    assert len(common) == len(a) == len(b), (universe, summary, len(a), len(b))
    diff = (a.loc[common] - b.loc[common]).to_numpy(float)
    n_pos = len(diff)
    med_dq = float(np.median(diff))
    if np.all(np.abs(diff) <= 1e-15):
        return n_pos, med_dq, 1.0
    res = stats.wilcoxon(diff, zero_method='wilcox', alternative='two-sided')
    return n_pos, med_dq, float(res.pvalue)


def write_summary_markdown(tcga_audit, case_audit, used_df, sel_df, dis_df, pos_df, lodo_df, depth_df, dt_df, checks_df):
    n_variants_total = int(sel_df['variant'].nunique())
    n_non_base = int(sel_df.loc[~sel_df['is_baseline'], 'variant'].nunique())
    n_baselines = int(sel_df.loc[sel_df['is_baseline'], 'variant'].nunique())
    n_reps = len(UNIFIED_REPS)
    n_summs = len(UNIFIED_SUMMARIES)
    n_cs_runs = len(used_df)
    n_checks_pass = int(checks_df['pass'].sum())
    n_checks_total = len(checks_df)

    # Pull headline depth-confound numbers programmatically (ZERO hand-typed numbers!)
    dep_full = depth_df[depth_df['universe'] == 'full'].set_index('variant')
    dep_shared = depth_df[depth_df['universe'] == 'shared'].set_index('variant')
    ex_full = sel_df[
        (sel_df['universe'] == 'full') & (sel_df['scheme'] == 'exact') & (sel_df['aggregation'] == 'per_disease')
    ].set_index('variant')
    ex_shared = sel_df[
        (sel_df['universe'] == 'shared') & (sel_df['scheme'] == 'exact') & (sel_df['aggregation'] == 'per_disease')
    ].set_index('variant')

    best_all_full = dep_full[dep_full['summary'] == 'best_all']
    best_all_rho_lo = float(best_all_full['rho_score_n71_min'].min())
    best_all_rho_hi = float(best_all_full['rho_score_n71_max'].max())
    mlm_ba_f = dep_full.loc['mith_LM|best_all|none']
    m_ws_f = dep_full.loc['mith|wsRGES|none']
    m_ws_s = dep_shared.loc['mith|wsRGES|none']
    m_ba_f = dep_full.loc['mith|best_all|none']
    prev_full_pi = float(ex_full.loc['DEG|wsRGES|none', 'prevalence'])
    prev_shared_pi = float(ex_shared.loc['DEG|wsRGES|none', 'prevalence'])

    lines = [
        '# Unified Case-Study Approved-Drug Benchmark, `DEG_sig` Evaluation, Profiling-Depth Control, and TCGA Dose/Time Window Check',
        '',
        '## 1. Scope and Experimental Design',
        '',
        (f'- **Case-study `DEG_sig` representation:** Disease DEG signatures filtered to `adj.p.value <= {DEG_ALPHA}` '
         f'across the {len(CASE_SLUGS)} non-cancer case studies (`{", ".join(CASE_SLUGS)}`), scored with exact '
         f'canonical 1-based `bin_chen` RGES matching `connectivity_score.bin_chen_connectivity` '
         f'(`n_iterations = 0`, `cs_p_value = NaN`) across all 71 per-instance LINCS cell-line directories and '
         f'1 drug-wise TSR directory (`{n_cs_runs}` CS runs total).'),
        (f'- **Unified approved-drug benchmark:** `{n_variants_total}` variants evaluated across both the `shared` '
         f'and `full` universes (`{n_non_base}` CS models from `{n_reps}` representations `{", ".join(UNIFIED_REPS)}` '
         f'x `{n_summs}` collapses `{", ".join(UNIFIED_SUMMARIES)}`, with `DEG_LM` on `TSR` only; plus `{n_baselines}` '
         f'trivial profiling-depth baselines with zero CS information: `baseline_n_instances_64lines` from '
         f'`DEG | sRGES_weighted`, `baseline_n_instances_71lines` from `DEG | best`, and `baseline_n_cell_lines` '
         f'from `DEG | best`).'),
        (f'- **Multiplicity scope:** Bonferroni adjustments (`x{n_non_base}`) are computed **within each '
         f'`(universe x aggregation x metric)` cell** over the `{n_non_base}` non-baseline CS models. Because '
         f'2 universes x 3 aggregations x 2 primary metrics (plus depth-control tests) were all inspected, '
         f'per-cell Bonferroni p-values are not adjusted across the full multi-universe / multi-aggregation / '
         f'multi-metric family and should be interpreted accordingly.'),
        (f'- **AUPRC, prevalence, and missing-positive rule:** Exact per-disease and `pooled_raw` AUPRC are computed via '
         f'`sklearn.metrics.average_precision_score(y_true, -score)`. Missing positives (compounds present in the '
         f'structural family but absent from a subset variant such as top-line collapses) receive '
         f'`fill_val = max(present_scores) + 1.0`, placing them strictly below all present compounds. Because base '
         f'rates are very low (`prevalence = {prev_full_pi:.2e}` in `full` and `{prev_shared_pi:.2e}` in `shared` '
         f'for per-instance models), every summary table reports `prevalence`, `auprc_over_prevalence` '
         f'(fold-enrichment over random, `1.0x = chance`), and `positive_coverage`.'),
        (f'- **Profiling-depth conditional control (`step3_unified_depth_control.tsv`):** For all `{n_non_base}` CS '
         f'models in both universes, we report per-disease mean Spearman `rho_score_n71` among negatives, a '
         f'within-depth-decile permutation null (`N_PERM = {N_DEPTH_PERM}`, fixed seed) permuting drug scores '
         f'within `(disease x decile of n_instances_71)` bins, and nested unpenalized binomial logistic regression '
         f'MLE (`positive ~ disease + z(log1p(n71))` vs `+ z(-score)`, exact gradient infinity-norm `< {LOGIT_GRAD_TOL:g}`).'),
        (f'- **TCGA dose/time window restriction check:** `DEG__binchen_r | wsRGES_chen2017w` (58-line Chen weights, '
         f'`binchen_r` offsets) and `DEG | wsRGES` (64-line weights, `corrected` offsets) compared between '
         f'`restrict_to_valid_dose_time = True` and `False` across all `{dt_df["panel"].nunique()}` TCGA IC50 panels.'),
        '',
        '## 2. Part 1 — TCGA `DEG_sig ≡ DEG` Identity and Case-Study `DEG_sig` Gene Counts',
        '',
        '### 2.1 TCGA DEG Signature Audit',
        '',
        _fmt_table(
            tcga_audit,
            ['disease', 'n_deg_total', 'n_deg_sig05', 'pct_sig05', 'min_abs_log2fc', 'max_adj_p', 'n_na_adj_p'],
            {'pct_sig05': '{:.2f}%', 'min_abs_log2fc': '{:.3f}', 'max_adj_p': '{:.3e}'},
        ),
        '',
        (f'The TCGA DEG signature files across all `{len(tcga_audit)}` cancers are **pre-filtered** signatures '
         f'(`adj.p.value < 0.001` and `|log2FC| > 1.5`; observed `min |log2FC| = {tcga_audit["min_abs_log2fc"].min():.3f}`, '
         f'observed `max adj.p.value = {tcga_audit["max_adj_p"].max():.3e}`, `{tcga_audit["pct_sig05"].min():.1f}%` '
         f'at `adj.p.value <= {DEG_ALPHA}`). Therefore `DEG_sig ≡ DEG` on TCGA holds **by construction** because the '
         f'TCGA input signatures are already filtered more strictly than `adj.p.value <= {DEG_ALPHA}`, and no duplicate '
         f'TCGA CS runs were generated.'),
        '',
        '### 2.2 Case-Study `DEG_sig` Gene Retention and Intersection Counts',
        '',
        _fmt_table(
            case_audit,
            ['disease', 'n_deg_total', 'n_deg_sig05', 'pct_sig05', 'n_sig_up', 'n_sig_down',
             'n_common_lincs_lm', 'n_common_tsr_all'],
            {'pct_sig05': '{:.1f}%'},
        ),
        '',
        '## 3. Part 2 — Unified Approved-Drug Benchmark and Profiling-Depth Control',
        '',
        '### 3.0 Key Finding: Raw AUROC vs Profiling-Depth Confound',
        '',
        (f'The highest raw `per_disease` AUROC in `full` is `mith_LM | best_all` '
         f'(`{mlm_ba_f["auroc_per_disease"]:.3f}`), but `best_all` correlates strongly with LINCS profiling depth '
         f'among negatives (`Spearman rho = {best_all_rho_lo:.2f}` to `{best_all_rho_hi:.2f}` across all '
         f'representations and diseases) and sits against a within-depth-decile permutation null mean of '
         f'`{mlm_ba_f["depth_perm_null_mean_auroc"]:.3f}` (within-depth permutation p = '
         f'`{mlm_ba_f["depth_perm_pval"]:.4g}`, Bonferroni p = `{mlm_ba_f["depth_perm_bonferroni_p"]:.4g}`; '
         f'nested LR controlling for `log1p(n71)` yields `chi2 = {mlm_ba_f["lr_stat"]:.2f}`, '
         f'p = `{mlm_ba_f["lr_pval"]:.4g}`, `delta_AIC = {mlm_ba_f["delta_aic_full_minus_null"]:+.2f}`, '
         f'non-significant after multiplicity). Uniform-null p-values against 0.50 are therefore invalid as '
         f'evidence of biological signal for `best_all`. By contrast, `mith | wsRGES` (AUROC '
         f'`{m_ws_s["auroc_per_disease"]:.3f}` in `shared` / `{m_ws_f["auroc_per_disease"]:.3f}` in `full`) shows '
         f'virtually zero profiling-depth correlation (`rho_score_n71 = {m_ws_f["rho_score_n71"]:+.3f}` in `full`, '
         f'within-depth null = `{m_ws_f["depth_perm_null_mean_auroc"]:.3f}`) and strong conditional evidence beyond '
         f'depth (nested LR `chi2 = {m_ws_f["lr_stat"]:.2f}`, p = `{m_ws_f["lr_pval"]:.3e}`, Bonferroni p = '
         f'`{m_ws_f["lr_bonferroni_p"]:.3e}`, `delta_AIC = {m_ws_f["delta_aic_full_minus_null"]:+.2f}` in `full`; '
         f'p = `{m_ws_s["lr_pval"]:.4g}`, `delta_AIC = {m_ws_s["delta_aic_full_minus_null"]:+.2f}` in `shared`; '
         f'note also `mith | best_all` retains conditional signal in `full` with LR p = `{m_ba_f["lr_pval"]:.4g}`, '
         f'`delta_AIC = {m_ba_f["delta_aic_full_minus_null"]:+.2f}`, though not in `shared`). Because these three '
         f'case studies were also inspected during model selection, held-out case studies not used in model '
         f'selection are required to confirm `mith | wsRGES`.'),
        '',
    ]

    for univ in ('shared', 'full'):
        ex_pd = sel_df[
            (sel_df['universe'] == univ) & (sel_df['scheme'] == 'exact') & (sel_df['aggregation'] == 'per_disease')
        ].copy()
        ex_pool = sel_df[
            (sel_df['universe'] == univ) & (sel_df['scheme'] == 'exact') & (sel_df['aggregation'] == 'pooled_raw')
        ].set_index('variant')
        dep_u = depth_df[depth_df['universe'] == univ].set_index('variant')
        ex_pd['pooled_raw_auroc'] = ex_pd['variant'].map(ex_pool['auroc'])
        ex_pd['rho_score_n71'] = ex_pd['variant'].map(dep_u['rho_score_n71'])
        ex_pd['depth_perm_null'] = ex_pd['variant'].map(dep_u['depth_perm_null_mean_auroc'])
        ex_pd['depth_perm_p'] = ex_pd['variant'].map(dep_u['depth_perm_pval'])
        ex_pd['lr_pval'] = ex_pd['variant'].map(dep_u['lr_pval'])
        ex_pd['delta_aic'] = ex_pd['variant'].map(dep_u['delta_aic_full_minus_null'])

        base_df = ex_pd[ex_pd['is_baseline']].set_index('summary')
        b64 = base_df.loc['n_instances_64lines']
        b71 = base_df.loc['n_instances_71lines']
        bcl = base_df.loc['n_cell_lines']
        max_base_auroc = float(base_df['auroc'].max())

        non_base = ex_pd[~ex_pd['is_baseline']].sort_values('auroc', ascending=False).reset_index(drop=True)
        best_auroc = non_base.iloc[0]
        best_pauroc = non_base.sort_values('pauroc_fpr10', ascending=False).iloc[0]
        n_beat_b64 = int((non_base['auroc'] > b64['auroc']).sum())
        n_beat_b71 = int((non_base['auroc'] > b71['auroc']).sum())
        n_beat_bcl = int((non_base['auroc'] > bcl['auroc']).sum())
        n_beat_all_base = int((non_base['auroc'] > max_base_auroc).sum())
        dep_u_pos = dep_u[dep_u['beta_neg_score'] > 0]
        n_lr_bonf = int((dep_u_pos['lr_bonferroni_p'] <= 0.05).sum())
        n_dperm_bonf = int((dep_u['depth_perm_bonferroni_p'] <= 0.05).sum())

        lines += [
            f'### 3.{1 if univ == "shared" else 2} `{univ}` Universe (`n_positives = {int(b71["n_positives"])}` for per-instance/baselines; prevalence `{b71["prevalence"]:.4e}`)',
            '',
            (f'- **Trivial profiling-depth baselines (`per_disease` AUROC / `pooled_raw` AUROC / `pAUROC@10%` / `AUPRC / prev`):**\n'
             f'  * `baseline_n_instances_64lines`: `{b64["auroc"]:.4f}` / `{b64["pooled_raw_auroc"]:.4f}` / '
             f'`{b64["pauroc_fpr10"]:.4f}` / `{b64["auprc_over_prevalence"]:.2f}x`\n'
             f'  * `baseline_n_instances_71lines`: `{b71["auroc"]:.4f}` / `{b71["pooled_raw_auroc"]:.4f}` / '
             f'`{b71["pauroc_fpr10"]:.4f}` / `{b71["auprc_over_prevalence"]:.2f}x`\n'
             f'  * `baseline_n_cell_lines`: `{bcl["auroc"]:.4f}` / `{bcl["pooled_raw_auroc"]:.4f}` / '
             f'`{bcl["pauroc_fpr10"]:.4f}` / `{bcl["auprc_over_prevalence"]:.2f}x`'),
            (f'- **Models exceeding depth baselines (by `per_disease` AUROC):** '
             f'`{n_beat_b64}/{len(non_base)}` beat `n_instances_64lines` (`{b64["auroc"]:.4f}`); '
             f'`{n_beat_b71}/{len(non_base)}` beat `n_instances_71lines` (`{b71["auroc"]:.4f}`); '
             f'`{n_beat_bcl}/{len(non_base)}` beat `n_cell_lines` (`{bcl["auroc"]:.4f}`); '
             f'`{n_beat_all_base}/{len(non_base)}` beat all three baselines (`> {max_base_auroc:.4f}`).'),
            (f'- **Highest raw `per_disease` AUROC CS model:** `{best_auroc["representation"]} | {best_auroc["summary"]}` '
             f'(AUROC = `{best_auroc["auroc"]:.4f}`, `rho_score_n71 = {best_auroc["rho_score_n71"]:+.3f}`, '
             f'within-depth null = `{best_auroc["depth_perm_null"]:.3f}`, within-depth perm p = '
             f'`{best_auroc["depth_perm_p"]:.4g}`, nested LR p = `{best_auroc["lr_pval"]:.4g}`, '
             f'`delta_AIC = {best_auroc["delta_aic"]:+.2f}`).'),
            (f'- **Highest `pAUROC@10%` CS model:** `{best_pauroc["representation"]} | {best_pauroc["summary"]}` '
             f'(`pAUROC@10%` = `{best_pauroc["pauroc_fpr10"]:.4f}`, AUROC = `{best_pauroc["auroc"]:.4f}`, '
             f'coverage = `{best_pauroc["positive_coverage"]:.3f}`).'),
            (f'- **Models surviving depth-conditional per-cell Bonferroni (`p_bonf <= 0.05` over `{len(non_base)}` models):** '
             f'`{n_lr_bonf}` on nested LR (positive reversal direction `beta_neg_score > 0`); '
             f'`{n_dperm_bonf}` on within-depth-decile permutation.'),
            '',
            f'Top 10 CS models by `per_disease` AUROC in `{univ}` universe alongside all 3 profiling-depth baselines:',
            '',
        ]
        top_tbl = pd.concat([non_base.head(10), ex_pd[ex_pd['is_baseline']]], ignore_index=True)
        lines.append(_fmt_table(
            top_tbl,
            ['representation', 'summary', 'n_positives', 'positive_coverage', 'auroc', 'pooled_raw_auroc',
             'pauroc_fpr10', 'prevalence', 'auprc', 'auprc_over_prevalence',
             'rho_score_n71', 'depth_perm_null', 'depth_perm_p', 'lr_pval', 'delta_aic'],
            {
                'positive_coverage': '{:.3f}', 'auroc': '{:.4f}', 'pooled_raw_auroc': '{:.4f}',
                'pauroc_fpr10': '{:.4f}', 'prevalence': '{:.2e}', 'auprc': '{:.4f}',
                'auprc_over_prevalence': '{:.2f}x', 'rho_score_n71': '{:+.3f}',
                'depth_perm_null': '{:.3f}', 'depth_perm_p': '{:.4g}',
                'lr_pval': '{:.4g}', 'delta_aic': '{:+.2f}',
            },
        ))
        lines.append('')

    # Section 3.3: Depth-conditional audit highlight table (key models across both universes)
    lines += [
        '### 3.3 Profiling-Depth Conditional Audit Summary (Key & Top Models)',
        '',
    ]
    key_depth_vars = [
        'mith|wsRGES|none', 'mith|sRGES|none', 'mith|best_all|none', 'mith|TSR|none',
        'mith_LM|best_all|none', 'mith_LM|wsRGES|none', 'mith_LM|sRGES|none',
        'mith_sig|wsRGES|none', 'mith_pw|best_all|none', 'mith_pw_filt|wsRGES|none',
        'DEG_sig|wsRGES|none', 'DEG_sig|best_all|none', 'DEG|wsRGES|none',
    ]
    for univ in ('shared', 'full'):
        sub_d = depth_df[(depth_df['universe'] == univ) & (depth_df['variant'].isin(key_depth_vars))].sort_values(
            'lr_pval', ascending=True
        )
        lines += [
            f'**`{univ}` universe** (sorted by nested LR p-value controlling for `disease + z(log1p(n71))`):',
            '',
            _fmt_table(
                sub_d,
                ['representation', 'summary', 'auroc_per_disease', 'rho_score_n71',
                 'depth_perm_null_mean_auroc', 'depth_perm_pval', 'depth_perm_bonferroni_p',
                 'beta_neg_score', 'lr_stat', 'lr_pval', 'lr_bonferroni_p', 'delta_aic_full_minus_null'],
                {
                    'auroc_per_disease': '{:.4f}', 'rho_score_n71': '{:+.3f}',
                    'depth_perm_null_mean_auroc': '{:.3f}', 'depth_perm_pval': '{:.4g}',
                    'depth_perm_bonferroni_p': '{:.4g}', 'beta_neg_score': '{:+.3f}',
                    'lr_stat': '{:.2f}', 'lr_pval': '{:.4g}', 'lr_bonferroni_p': '{:.4g}',
                    'delta_aic_full_minus_null': '{:+.2f}',
                },
            ),
            '',
        ]

    # Section 3.4: Paired head-to-head comparison with exact paired Wilcoxon signed-rank test on q
    lines += [
        '### 3.4 Paired Comparison: `DEG` vs `DEG_sig` vs `mith` vs `mith_sig` (Exact Paired Wilcoxon on Positive Quantile `q`)',
        '',
    ]
    for univ in ('shared', 'full'):
        ex = sel_df[
            (sel_df['universe'] == univ) & (sel_df['scheme'] == 'exact') & (sel_df['aggregation'] == 'per_disease')
        ]
        b64_v = float(ex.loc[(ex['representation'] == BASELINE_REP) & (ex['summary'] == 'n_instances_64lines'), 'auroc'].iloc[0])
        b71_v = float(ex.loc[(ex['representation'] == BASELINE_REP) & (ex['summary'] == 'n_instances_71lines'), 'auroc'].iloc[0])
        bcl_v = float(ex.loc[(ex['representation'] == BASELINE_REP) & (ex['summary'] == 'n_cell_lines'), 'auroc'].iloc[0])
        comp_rows = []
        for summ in UNIFIED_SUMMARIES:
            vals = {r: float(ex.loc[(ex['representation'] == r) & (ex['summary'] == summ), 'auroc'].iloc[0])
                    for r in ('DEG', 'DEG_sig', 'mith', 'mith_sig')}
            n_p, med_dq, w_p = _paired_wilcoxon_q(pos_df, univ, summ, 'DEG_sig', 'DEG')
            comp_rows.append({
                'summary': summ,
                'n_pos': n_p,
                'DEG': vals['DEG'],
                'DEG_sig': vals['DEG_sig'],
                'delta_DEGsig_minus_DEG': vals['DEG_sig'] - vals['DEG'],
                'median_delta_q': med_dq,
                'wilcoxon_p_q': w_p,
                'mith': vals['mith'],
                'mith_sig': vals['mith_sig'],
                'delta_mith_minus_DEGsig': vals['mith'] - vals['DEG_sig'],
                'base_n71': b71_v,
            })
        comp_df = pd.DataFrame(comp_rows)
        w_ws = comp_df.loc[comp_df['summary'] == 'wsRGES'].iloc[0]
        w_tsr = comp_df.loc[comp_df['summary'] == 'TSR'].iloc[0]
        w_ba = comp_df.loc[comp_df['summary'] == 'best_all'].iloc[0]
        min_base = min(b64_v, b71_v, bcl_v)
        below_str = (
            f'remains **below** all three trivial depth baselines (lowest baseline AUROC = `{min_base:.4f}`)'
            if w_ws['DEG_sig'] < min_base
            else f'compares against the depth baselines (`{b64_v:.4f}` / `{b71_v:.4f}` / `{bcl_v:.4f}`)'
        )
        lines += [
            (f'**`{univ}` universe** — paired per-positive two-sided Wilcoxon signed-rank test on positive quantile '
             f'`q` (`DEG_sig` vs `DEG`; unadjusted across correlated collapses, asthma-dominated): '
             f'`wsRGES` shows nominal shift (`delta_AUROC = {w_ws["delta_DEGsig_minus_DEG"]:+.4f}`, '
             f'Wilcoxon p = `{w_ws["wilcoxon_p_q"]:.4g}`), whereas `TSR` (p = `{w_tsr["wilcoxon_p_q"]:.4g}`) and '
             f'`best_all` (p = `{w_ba["wilcoxon_p_q"]:.4g}`) show no statistically discernible shift; moreover '
             f'`DEG_sig | wsRGES` (`{w_ws["DEG_sig"]:.4f}`) {below_str}.'),
            '',
            _fmt_table(
                comp_df,
                ['summary', 'n_pos', 'DEG', 'DEG_sig', 'delta_DEGsig_minus_DEG', 'median_delta_q', 'wilcoxon_p_q',
                 'mith', 'mith_sig', 'delta_mith_minus_DEGsig', 'base_n71'],
                {
                    'DEG': '{:.4f}', 'DEG_sig': '{:.4f}', 'delta_DEGsig_minus_DEG': '{:+.4f}',
                    'median_delta_q': '{:+.4f}', 'wilcoxon_p_q': '{:.4g}',
                    'mith': '{:.4f}', 'mith_sig': '{:.4f}', 'delta_mith_minus_DEGsig': '{:+.4f}',
                    'base_n71': '{:.4f}',
                },
            ),
            '',
        ]

    # Section 4: LODO Sensitivity
    lines += [
        '## 4. Leave-One-Disease-Out (LODO) Sensitivity',
        '',
    ]
    for univ in ('shared', 'full'):
        ld_u = lodo_df[lodo_df['universe'] == univ].copy()
        key_set = {
            f'{BASELINE_REP}|n_instances_64lines|none',
            f'{BASELINE_REP}|n_instances_71lines|none',
            f'{BASELINE_REP}|n_cell_lines|none',
            'DEG|wsRGES|none', 'DEG_sig|wsRGES|none', 'mith|wsRGES|none', 'mith_sig|wsRGES|none',
            'DEG|sRGES|none', 'DEG_sig|sRGES|none', 'mith|sRGES|none', 'mith_LM|sRGES|none',
            'mith|TSR|none', 'DEG_sig|TSR|none',
        }
        top_u = set(ld_u[~ld_u['is_baseline']].sort_values('auroc_all_3', ascending=False)['variant'].head(3))
        sub_l = ld_u[ld_u['variant'].isin(key_set | top_u)].sort_values('auroc_all_3', ascending=False)
        b71_l = ld_u[ld_u['variant'] == f'{BASELINE_REP}|n_instances_71lines|none'].iloc[0]
        lines += [
            f'### 4.{1 if univ == "shared" else 2} `{univ}` Universe LODO Breakdown',
            '',
            (f'- `baseline_n_instances_71lines` per-disease AUROCs: Asthma = `{b71_l["auroc_asthma"]:.4f}`, '
             f'IPF = `{b71_l["auroc_ipf"]:.4f}`, ALS = `{b71_l["auroc_als"]:.4f}`; LODO range '
             f'`[{b71_l["auroc_lodo_min"]:.4f}, {b71_l["auroc_lodo_max"]:.4f}]` '
             f'(spread `{b71_l["auroc_lodo_range"]:.4f}`). Note that IPF and ALS have only 1–2 approved positives '
             f'each, so single-disease AUROCs on IPF and ALS are high-variance 1–2-drug point estimates.'),
            '',
            _fmt_table(
                sub_l,
                ['representation', 'summary', 'auroc_asthma', 'auroc_ipf', 'auroc_als',
                 'auroc_all_3', 'auroc_drop_als', 'auroc_drop_ipf', 'auroc_drop_asthma', 'auroc_lodo_range'],
                {c: '{:.4f}' for c in (
                    'auroc_asthma', 'auroc_ipf', 'auroc_als', 'auroc_all_3',
                    'auroc_drop_als', 'auroc_drop_ipf', 'auroc_drop_asthma', 'auroc_lodo_range'
                )},
            ),
            '',
        ]

    # Section 5: Part 3 restrict_to_valid_dose_time check
    max_abs_delta_rho = float(dt_df['delta_rho'].abs().max())
    n_panel_diffs = int((dt_df['n_drugs_diff_score'] > 0).sum())
    max_panel_diff_drugs = int(dt_df['n_drugs_diff_score'].max())
    max_all_diff_drugs = int(dt_df['n_all_drugs_diff_score'].max())
    impact_verdict = (
        f'has **zero effect** (`max |delta_rho| = {max_abs_delta_rho:.2e}`, `0` IC50-panel drugs changed score)'
        if max_abs_delta_rho == 0.0 and max_panel_diff_drugs == 0
        else f'produces a maximum `|delta_rho| = {max_abs_delta_rho:.4e}` across all `{len(dt_df)}` panel x model rows '
             f'(`{n_panel_diffs}/{len(dt_df)}` rows have at least one IC50 compound whose score changes; '
             f'at most `{max_panel_diff_drugs}` IC50 compounds and `{max_all_diff_drugs}` total LINCS compounds '
             f'change score)'
    )
    lines += [
        '## 5. Part 3 — `restrict_to_valid_dose_time` (`True` vs `False`) TCGA IC50 Check',
        '',
        (f'Switching `restrict_to_valid_dose_time` from `True` to `False` in `sRGES.compute_sRGES` '
         f'(retaining instances outside `pert_dose > 0` and `pert_time in {{6, 24}} h` instead of dropping them) '
         f'{impact_verdict}.'),
        '',
        _fmt_table(
            dt_df,
            ['panel', 'cancer', 'model', 'n_drugs_true', 'n_drugs_false', 'n_drugs_diff_score',
             'max_abs_score_diff', 'spearman_r_true', 'spearman_r_false', 'delta_rho',
             'rho_between_scores', 'n_all_drugs_diff_score'],
            {
                'max_abs_score_diff': '{:.3e}', 'spearman_r_true': '{:.4f}',
                'spearman_r_false': '{:.4f}', 'delta_rho': '{:+.4e}', 'rho_between_scores': '{:.6f}',
            },
        ),
        '',
        '## 6. Self-Verification Checks',
        '',
        f'All `{n_checks_pass}/{n_checks_total}` verification checks passed.',
        '',
        _fmt_table(
            checks_df,
            ['check_id', 'pass', 'value', 'threshold', 'details'],
            {'value': '{:.3e}'},
        ),
        '',
    ]

    out_md = OUT_DIR / 'step3_unified_all_models_summary.md'
    out_md.write_text('\n'.join(lines), encoding='utf-8')
    print(f'  Wrote programmatic summary {out_md.name} ({len(lines)} lines)', flush=True)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    md = read_lincs_metadata(dtype={'id': str})[['id', 'pert_id', DRUG, 'cell_id', 'pert_dose', 'pert_time']]

    tcga_audit, case_audit, used_df = run_part1_deg_sig(md)
    sel_df, dis_df, pos_df, lodo_df, depth_df = run_part2_unified_benchmark()
    dt_df = run_part3_restrict_dose_time_check(md)

    checks_df = pd.DataFrame(CHECKS)
    checks_df.to_csv(OUT_DIR / 'step3_unified_checks.tsv', sep='\t', index=False, float_format='%.6g')
    assert checks_df['pass'].all(), f'One or more checks failed!\n{checks_df[~checks_df["pass"]]}'

    plot_fig1_unified_heatmap(sel_df, dis_df, lodo_df)
    plot_fig2_deg_vs_degsig_and_lodo(sel_df, dis_df, pos_df, lodo_df)
    write_summary_markdown(tcga_audit, case_audit, used_df, sel_df, dis_df, pos_df, lodo_df, depth_df, dt_df, checks_df)

    print('\nALL PARTS COMPLETED AND ALL CHECKS PASSED.', flush=True)


if __name__ == '__main__':
    main()

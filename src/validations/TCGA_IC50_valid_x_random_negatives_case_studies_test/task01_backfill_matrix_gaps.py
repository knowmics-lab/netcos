"""
Backfill remaining model x disease gaps on the seven core panels (BRCA_LumA, BRCA, LIHC, COAD,
asthma_GSE152004, ipf, als_NYGC) across four bounded groups:

1. Missing TCGA drug-wise (TSR) Connectivity Score runs (10 runs):
   - DEG_LM | TSR on BRCA_LumA, BRCA, LIHC, COAD (mith=0, cs_on_LM=1, CS_ON_PATHWAYS=0)
   - mith_LM | TSR on BRCA, LIHC, COAD (mith=1, cs_on_LM=1, CS_ON_PATHWAYS=0)
   - mith_pw | TSR on BRCA, LIHC, COAD (mith=1, cs_on_LM=0, CS_ON_PATHWAYS=1)
   All computed with 1-based bin_chen RGES (n_iterations=0, cs_p_value=NaN) over all drug-wise
   signatures in conf.CS_IN_DRUG_DIR/'all', logged to conf.cs_log_filename, appended to
   conf.OOUT_DIR/'cs_runs_inventory.tsv' and conf.BINCHEN_VALIDATION_OUT_DIR/'tcga_tsr_cs_runs_used.tsv',
   and collapsed (6h_24h mean per normalized drug name) into the TCGA / BRCA_LumA per-drug tables.

2. Case-study mith_pw_filt per-drug collapses (als_NYGC, ipf, asthma_GSE152004):
   Computed from the existing 71-line <slug>_pwfilt bin_chen CS runs via
   case_study.per_drug_scores.collapse (srges_diff_mode='corrected', 64-line weights and top lines)
   and appended non-destructively to <slug>_srges_per_drug.tsv.

3. Case-study Step-3 approved-drug benchmark companion tables for mith_pw_filt (all 6 summaries:
   TSR, sRGES, wsRGES, topline_sRGES, topline_wsRGES, best_all) and for best_all across all six
   representations (DEG, mith, mith_LM, mith_pw, mith_pw_filt, mith_sig):
   Evaluated on the exact universes (full, shared), positives, excluded/salt-filtered negative pools,
   schemes (exact, 1:10, 1:50, B=10,000, seed=42), aggregations (per_disease, per_positive,
   pooled_raw), and random-positive null (N_NULL=100,000) of
   step3_case_study_random_negatives_benchmark.py, written to task01_backfill_step3_*.tsv without
   modifying selected_mithril_model.tsv or any pre-existing Step-3 table.

4. TCGA DEG__binchen_r top-line collapses (topline_wsRGES, topline_sRGES) for BRCA, LIHC, COAD
   and BRCA_LumA:
   Computed with srges_diff_mode='binchen_r' and the 58-line DepMap weights
   (tcga_cell_line_weights_ccle58.tsv / tcga_brca_lumA_cell_line_weights_ccle58.tsv) above the
   median random-correlation cutoff, appended non-destructively to
   tcga_wsRGES_per_drug_DEG__binchen_r.tsv and brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv.

Conventions
-----------
- Sign convention: more negative Connectivity Score / sRGES = stronger reversal of the disease
  signature.
- KS positions are 1-based (1..r) with bin_chen RGES (connectivity_score.bin_chen_connectivity).
- Non-destructive writes: every pre-existing row of every modified per-drug table and of the run
  inventory is asserted unchanged after writing.

Inputs (paths from conf.py)
---------------------------
- conf.CS_DIR / 'input' / 'disease_signature_2025' / <disease>
- conf.CS_IN_DRUG_DIR / 'all'
- conf.LINCS_BC_DATA (lincs_landmark.csv)
- conf.LINCS_METADATA_PATH
- conf.cs_log_filename
- conf.OOUT_DIR / 'cs_runs_inventory.tsv'
- conf.BINCHEN_VALIDATION_OUT_DIR (per-drug tables, cell-line weights, top lines, runs used)
- conf.case_study_paths(<slug>).oout_dir (weights, top lines, per-drug tables, runs used)
- conf.OOUT_DIR / 'validations' / 'drug_disease_pairs_validation' / 'ldddep_pairs_by_trial.tsv'

Outputs
-------
- conf.CS_DIR / 'output' / <cancer> / <cs_run_id>.tsv (10 new TCGA TSR runs) + rows in
  conf.cs_log_filename and conf.OOUT_DIR / 'cs_runs_inventory.tsv'
- Updated per-drug tables:
  * conf.BINCHEN_VALIDATION_OUT_DIR / tcga_wsRGES_per_drug_corrected.tsv
  * conf.BINCHEN_VALIDATION_OUT_DIR / brca_lumA_wsRGES_per_drug_corrected.tsv
  * conf.BINCHEN_VALIDATION_OUT_DIR / tcga_wsRGES_per_drug_DEG__binchen_r.tsv
  * conf.BINCHEN_VALIDATION_OUT_DIR / brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv
  * conf.case_study_paths(<slug>).oout_dir / <slug>_srges_per_drug.tsv
- conf.OOUT_DIR / 'validations' / <SLUG> / task01_backfill_step3_per_disease_metrics.tsv
- conf.OOUT_DIR / 'validations' / <SLUG> / task01_backfill_step3_model_selection.tsv
- conf.OOUT_DIR / 'validations' / <SLUG> / task01_backfill_step3_positives_and_pool.tsv
- conf.OOUT_DIR / 'validations' / <SLUG> / task01_backfill_step3_positive_percentiles.tsv
- conf.OOUT_DIR / 'validations' / <SLUG> / task01_backfill_step3_pooled_drug_disease_comparison.tsv
- conf.OOUT_DIR / 'validations' / <SLUG> / task01_backfill_checks.tsv

Usage
-----
    cd src && PYTHONPATH=. python \
        validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/task01_backfill_matrix_gaps.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '1'

import importlib.util
import socket
import time
from datetime import datetime

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy import stats
from sklearn.metrics import roc_auc_score

import conf
from case_study import cs_pvalue_filter as pf
from case_study import known_drugs as kd
from case_study import per_drug_scores as pds
from connectivity_score import bin_chen_connectivity, get_common_genes
from loader import (
    cor_weights_for_disease,
    load_cs_run,
    load_disease_signature,
    load_landmark_gene_ids,
    load_single_signature_cs_input,
    read_lincs_metadata,
)
from logger import append_run_metadata
from preprocessing_utils import get_signature_ids_list_from_cs_input
from validations.chembl.step7a_append_pwfilt_and_topline_per_drug import (
    append_new_blocks,
    median_cutoff,
    topline_collapses,
)
from validations.chembl.step7b_tcga_tsr_runs_and_per_drug import tsr_rows
from validations.chembl.wsRGES_IC50_correlations import CANCERS, DRUG
from validations.chembl.wsRGES_tcga_corrected_offsets import COLS as PD_COLS
from validations.chembl.wsRGES_tcga_corrected_offsets import load_instances as load_tcga_instances

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
OUT_DIR = conf.OOUT_DIR / 'validations' / SLUG
DIS_IN = conf.CS_DIR / 'input' / 'disease_signature_2025'
DRUG_TSR_DIR = conf.CS_IN_DRUG_DIR / 'all'
B_DIR = conf.BINCHEN_VALIDATION_OUT_DIR

CASE_SLUGS = ('asthma_GSE152004', 'ipf', 'als_NYGC')
CS_METHOD = 'bin_chen'
N_WORKERS = 16
N_SAMPLE_CHECK = 20
CHECK_TOL = 1e-12
SEED = 42

# Group 1 specifications: label -> (mith, cs_on_LM, CS_ON_PATHWAYS, diseases_to_run)
GROUP1_SPECS = {
    'DEG_LM': (0, 1, 0, ('BRCA_LumA', 'BRCA', 'LIHC', 'COAD')),
    'mith_LM': (1, 1, 0, ('BRCA', 'LIHC', 'COAD')),
    'mith_pw': (1, 0, 1, ('BRCA', 'LIHC', 'COAD')),
}

CHECKS = []


def add_check(group, check, max_abs_diff, passed, details=''):
    CHECKS.append({
        'group': group,
        'check': check,
        'max_abs_difference': max_abs_diff,
        'pass': bool(passed),
        'details': details,
    })
    status = 'PASS' if passed else 'FAIL'
    print(f'  [{status}] [{group}] {check}: val={max_abs_diff:.3e} {details}', flush=True)


def write_checks():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(CHECKS).to_csv(OUT_DIR / 'task01_backfill_checks.tsv', sep='\t', index=False, float_format='%.6g')


# ---------------------------------------------------------------------------
# Fast vectorized bin_chen RGES + correlation scorer (Group 1)
# ---------------------------------------------------------------------------

def rges_from_positions(pos_up, pos_dn, r):
    """1-based bin_chen RGES (compute_KS + calculate_RGES)."""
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


def drug_positions(x):
    """1-based rank of each entry of x by decreasing value (stable)."""
    order = np.argsort(-x, kind='stable')
    pos = np.empty(len(x), dtype=np.int64)
    pos[order] = np.arange(1, len(x) + 1)
    return pos


def _cols_for_config(mith, pw):
    if pw:
        return 'ID', 'Corrected Accumulator', 'Adjusted pValue'
    return 'gene_id', ('Perturbation' if mith else 'DE_log2_FC'), 'adj.p.value'


def _load_disease_df(disease, mith, cs_on_lm, pw, lm_ids):
    id_col, val_col, pval_col = _cols_for_config(mith, pw)
    src = 'cs_in' if disease == 'asthma_GSE152004' else 'other'
    df = load_disease_signature(
        disease,
        cs_input_dir=DIS_IN / disease,
        mith=bool(mith),
        pathway=bool(pw),
        source=src,
    )[[id_col, val_col, pval_col]].copy()
    df[id_col] = df[id_col].astype(str)
    n_before = len(df)
    n_after_lm = None
    if cs_on_lm:
        df = df[df[id_col].isin(lm_ids)].reset_index(drop=True)
        n_after_lm = len(df)
    return df, n_before, n_after_lm


def _score_tsr_chunk(sids, diseases, mith, cs_on_lm, pw, dis_map, lm_ids):
    """Score a chunk of TSR drug signatures against all diseases of one configuration."""
    id_col, val_col, _pval_col = _cols_for_config(mith, pw)
    first = load_single_signature_cs_input(sids[0], DRUG_TSR_DIR, mith=bool(mith), pathway=bool(pw))
    first[id_col] = first[id_col].astype(str)
    if cs_on_lm:
        first = first[first[id_col].isin(lm_ids)]
    first = first.reset_index(drop=True)
    drug_ids_ref = first[id_col].to_numpy()
    r_len = len(drug_ids_ref)
    gidx = {g: i for i, g in enumerate(drug_ids_ref)}

    prep = {}
    for d in diseases:
        dis = dis_map[d]
        dis_common_idx, drug_common_idx = get_common_genes(dis, first, id_col=id_col)
        dis_c = dis.iloc[dis_common_idx].reset_index(drop=True)
        drug_c_pos = np.asarray(drug_common_idx, dtype=np.int64)
        dv = dis_c[val_col].to_numpy(float)
        # Positions in drug_ids_ref of disease up and down genes
        up_ids = dis_c.loc[dis_c[val_col] > 0, id_col].to_numpy()
        dn_ids = dis_c.loc[dis_c[val_col] < 0, id_col].to_numpy()
        prep[d] = {
            'up_idx': np.array([gidx[g] for g in up_ids], dtype=np.int64),
            'dn_idx': np.array([gidx[g] for g in dn_ids], dtype=np.int64),
            'common_drug_idx': drug_c_pos,
            'dis_common_val': dv,
            'dis_common_norm': float(np.linalg.norm(dv)),
        }

    out = {d: [] for d in diseases}
    n_reorder = 0
    for sid in sids:
        drug = load_single_signature_cs_input(sid, DRUG_TSR_DIR, mith=bool(mith), pathway=bool(pw))
        drug[id_col] = drug[id_col].astype(str)
        if cs_on_lm:
            drug = drug[drug[id_col].isin(lm_ids)].reset_index(drop=True)
        g = drug[id_col].to_numpy()
        x = drug[val_col].to_numpy(float)
        if not np.array_equal(g, drug_ids_ref):
            n_reorder += 1
            x = pd.Series(x, index=g).reindex(drug_ids_ref).to_numpy(float)
        pos = drug_positions(x)
        tied = len(np.unique(x)) < len(x)
        for d in diseases:
            p = prep[d]
            cs = rges_from_positions(pos[p['up_idx']], pos[p['dn_idx']], r_len)
            xc = x[p['common_drug_idx']]
            pe = stats.pearsonr(p['dis_common_val'], xc)
            sp = stats.spearmanr(p['dis_common_val'], xc)
            cos = float(np.dot(p['dis_common_val'], xc) / (p['dis_common_norm'] * float(np.linalg.norm(xc))))
            out[d].append((sid, cs, float(pe[0]), float(pe[1]), float(sp[0]), float(sp[1]), cos, tied))
    return out, n_reorder


def _tie_mixing_check(dis_common, drug_df, id_col, val_col):
    """Check whether any block of tied drug values contains genes from >1 disease class."""
    cls_map = dict(zip(dis_common[id_col], np.sign(dis_common[val_col].to_numpy(float))))
    cls = np.array([cls_map.get(g, 0.0) for g in drug_df[id_col]])
    t = pd.DataFrame({'v': drug_df[val_col].to_numpy(float), 'c': cls})
    g = t.groupby('v')['c'].agg(['size', 'nunique'])
    mixing = g[(g['size'] > 1) & (g['nunique'] > 1)]
    return len(mixing) > 0


def run_group1(md):
    print('\n======================================================================')
    print('GROUP 1: 10 Missing TCGA TSR CS Runs (DEG_LM, mith_LM, mith_pw)')
    print('======================================================================', flush=True)
    lm_ids = set(str(x) for x in load_landmark_gene_ids(conf.LINCS_BC_DATA))
    rng = np.random.default_rng(SEED)
    log_df = pd.read_csv(conf.cs_log_filename, sep='\t', dtype=str)

    new_inv_rows = []
    new_tsr_used_rows = []
    tcga_per_drug_new = []
    luma_per_drug_new = []

    for label, (m, lm, pw, tcga_diseases) in GROUP1_SPECS.items():
        id_col, val_col, pval_col = _cols_for_config(m, pw)
        cols = [id_col, val_col, pval_col]
        all_diseases = ('asthma_GSE152004',) + tcga_diseases

        # Load asthma reference run first to confirm signature ID ordering and known answer
        ref_asthma_df, _, ref_asthma_rid = load_cs_run(
            disease='asthma_GSE152004',
            landmark_disease=False,
            drug_run_id='all',
            mith=m,
            cs_on_LM=lm,
            CS_ON_PATHWAYS=pw,
            CS_METHOD=CS_METHOD,
            verbose=False,
        )
        sids = get_signature_ids_list_from_cs_input(DRUG_TSR_DIR, mith=bool(m))
        assert set(sids) == set(ref_asthma_df['pert_id'].astype(str)), (label, len(sids), len(ref_asthma_df))

        dis_map, dis_meta = {}, {}
        for d in all_diseases:
            df_d, n_bef, n_alm = _load_disease_df(d, m, lm, pw, lm_ids)
            dis_map[d] = df_d
            dis_meta[d] = {'n_before': n_bef, 'n_after_lm': n_alm}

        drug0 = load_single_signature_cs_input(sids[0], DRUG_TSR_DIR, mith=bool(m), pathway=bool(pw))
        drug0[id_col] = drug0[id_col].astype(str)
        n_drug_before = len(drug0)
        n_drug_after_lm = None
        if lm:
            drug0 = drug0[drug0[id_col].isin(lm_ids)].reset_index(drop=True)
            n_drug_after_lm = len(drug0)

        for d in all_diseases:
            dis_c_idx, drug_c_idx = get_common_genes(dis_map[d], drug0, id_col=id_col)
            dis_meta[d]['n_after_common'] = len(dis_c_idx)
            dis_meta[d]['n_drug_after_common'] = len(drug_c_idx)
            dis_meta[d]['dis_common'] = dis_map[d].iloc[dis_c_idx].reset_index(drop=True)
            n_up = int((dis_meta[d]['dis_common'][val_col] > 0).sum())
            n_dn = int((dis_meta[d]['dis_common'][val_col] < 0).sum())
            assert n_up > 0 and n_dn > 0, (label, d, n_up, n_dn)
            print(f'  {label} | {d}: dis_before={dis_meta[d]["n_before"]}, '
                  f'dis_after_lm={dis_meta[d]["n_after_lm"]}, '
                  f'common={dis_meta[d]["n_after_common"]} (up={n_up}, dn={n_dn}), '
                  f'drug_r={len(drug0)}', flush=True)

        # Parallel scoring across chunks (each drug file read once for all diseases of this config)
        chunks = [sids[i::N_WORKERS] for i in range(N_WORKERS)]
        t0 = time.time()
        parts = Parallel(n_jobs=N_WORKERS)(
            delayed(_score_tsr_chunk)(ch, all_diseases, m, lm, pw, dis_map, lm_ids)
            for ch in chunks
        )
        elapsed = time.time() - t0
        n_reorder = sum(p[1] for p in parts)
        print(f'  Scored {label} ({len(sids)} signatures x {len(all_diseases)} diseases) '
              f'in {elapsed:.1f}s (reordered files: {n_reorder})', flush=True)

        res_cols = ['pert_id', 'connectivity_score', 'pearson', 'pearson_p_value',
                    'spearman', 'spearman_p_value', 'cos_sim', 'tied']
        scored = {}
        for d in all_diseases:
            rows = [r for part, _ in parts for r in part[d]]
            df_d = pd.DataFrame(rows, columns=res_cols).set_index('pert_id').reindex(sids).reset_index()
            scored[d] = df_d

        # 1) Known-answer test on asthma_GSE152004 BEFORE writing any TCGA run
        ast_new = scored['asthma_GSE152004'].set_index('pert_id')
        ast_ref = ref_asthma_df.set_index('pert_id')
        diff_cs = (ast_new['connectivity_score'] - ast_ref['connectivity_score'].reindex(ast_new.index)).abs()
        max_diff_all = float(diff_cs.max())
        off_ids = diff_cs[diff_cs > CHECK_TOL].index.tolist()
        all_off_are_ties = True
        for sid in off_ids:
            drug = load_single_signature_cs_input(sid, DRUG_TSR_DIR, mith=bool(m), pathway=bool(pw))
            drug[id_col] = drug[id_col].astype(str)
            if lm:
                drug = drug[drug[id_col].isin(lm_ids)].reset_index(drop=True)
            if not _tie_mixing_check(dis_meta['asthma_GSE152004']['dis_common'], drug, id_col, val_col):
                all_off_are_ties = False
                break
        passed_ka = (max_diff_all <= CHECK_TOL) or (len(off_ids) > 0 and all_off_are_ties)
        add_check(
            'Group1_known_answer',
            f'asthma_GSE152004 {label}|TSR vs stored {ref_asthma_rid}',
            max_diff_all,
            passed_ka,
            f'n_gt_tol={len(off_ids)}, all_explained_by_class_mixing_ties={all_off_are_ties}',
        )
        if not passed_ka:
            raise RuntimeError(f'Known-answer check failed for asthma_GSE152004 {label}|TSR: max_diff={max_diff_all}')

        # Also check pearson/spearman/cos_sim match on asthma
        for col in ('pearson', 'spearman', 'cos_sim'):
            d_c = float((ast_new[col] - ast_ref[col].reindex(ast_new.index)).abs().max())
            add_check('Group1_known_answer', f'asthma_GSE152004 {label}|TSR {col}', d_c, d_c <= 1e-11)
            assert d_c <= 1e-11, (label, col, d_c)

        # 2) Independent recomputation of 20 sampled rows per new TCGA TSR run via bin_chen_connectivity
        for d in tcga_diseases:
            df_d = scored[d]
            picks = rng.choice(len(df_d), size=N_SAMPLE_CHECK, replace=False)
            dis_c = dis_meta[d]['dis_common'][cols].reset_index(drop=True)
            max_nt, max_all, n_tied_off = 0.0, 0.0, 0
            all_p_nan = True
            for idx in picks:
                row = df_d.iloc[idx]
                sid = str(row['pert_id'])
                drug = load_single_signature_cs_input(sid, DRUG_TSR_DIR, mith=bool(m), pathway=bool(pw))
                drug[id_col] = drug[id_col].astype(str)
                if lm:
                    drug = drug[drug[id_col].isin(lm_ids)].reset_index(drop=True)
                ref_cs, ref_p = bin_chen_connectivity(dis_c, drug[cols], id_col=id_col, n_iterations=0)
                if not np.isnan(ref_p):
                    all_p_nan = False
                err = abs(float(ref_cs) - float(row['connectivity_score']))
                max_all = max(max_all, err)
                if err > CHECK_TOL:
                    assert _tie_mixing_check(dis_c, drug, id_col, val_col), (label, d, sid, err)
                    n_tied_off += 1
                else:
                    max_nt = max(max_nt, err)
            passed_ind = (max_nt <= CHECK_TOL) and all_p_nan
            add_check(
                'Group1_independent_recomp',
                f'{d} {label}|TSR 20-row bin_chen_connectivity(n_iterations=0)',
                max_all,
                passed_ind,
                f'max_non_tied={max_nt:.2e}, n_tie_diff={n_tied_off}, all_p_nan={all_p_nan}',
            )
            assert passed_ind

        # 3) Critical check on DEG_LM | TSR: verify it actually differs from DEG | TSR
        if label == 'DEG_LM':
            for d in tcga_diseases:
                deg_df, _, deg_rid = load_cs_run(
                    disease=d, landmark_disease=False, drug_run_id='all',
                    mith=0, cs_on_LM=0, CS_ON_PATHWAYS=0, CS_METHOD=CS_METHOD, verbose=False,
                )
                a = scored[d].set_index('pert_id')['connectivity_score']
                b = deg_df.set_index('pert_id')['connectivity_score'].reindex(a.index)
                max_d = float((a - b).abs().max())
                rho_d = float(stats.spearmanr(a, b).statistic)
                add_check(
                    'Group1_DEG_LM_vs_DEG',
                    f'{d} DEG_LM|TSR differs from DEG|TSR ({deg_rid})',
                    max_d,
                    max_d > 0.1,
                    f'spearman_rho={rho_d:.4f}',
                )
                assert max_d > 0.1, (d, max_d)

        # 4) Write CS output TSVs, log to cs_runs.tsv, build inventory + per-drug rows
        for d in tcga_diseases:
            df_d = scored[d]
            cs_out = conf.CS_DIR / 'output' / d
            cs_out.mkdir(parents=True, exist_ok=True)

            # Check if a matching 1-based run already exists (idempotency on re-run)
            prev = log_df[
                (log_df['disease_run_id'] == d)
                & (log_df['drug_run_id'] == 'all')
                & (log_df['mith'].astype(str) == str(m))
                & (log_df['cs_on_LM'].astype(str) == str(lm))
                & (log_df['CS_ON_PATHWAYS'].astype(str).isin([str(pw), str(bool(pw))]))
                & (log_df['drug_collapsed_before_cs'].astype(str) == '1')
                & (log_df['CS_METHOD'] == CS_METHOD)
            ]
            if len(prev):
                rid = prev.iloc[-1]['cs_run_id']
                old_df, _, _ = load_cs_run(disease=d, landmark_disease=False, selected_cs_run_id=rid, verbose=False)
                err = float((old_df.set_index('pert_id')['connectivity_score']
                             - df_d.set_index('pert_id')['connectivity_score']).abs().max())
                assert err <= CHECK_TOL, (d, label, rid, err)
                print(f'  Reusing already logged {d} {label}|TSR: {rid} (max |diff|={err:.2e})', flush=True)
            else:
                path, rid = conf.make_cs_filename(m, lm, pw, CS_METHOD, cs_out=cs_out)
                out_df = pd.DataFrame({
                    'disease': d,
                    'pert_id': df_d['pert_id'],
                    'connectivity_score': df_d['connectivity_score'],
                    'cs_p_value': np.nan,
                    'pearson': df_d['pearson'],
                    'pearson_p_value': df_d['pearson_p_value'],
                    'spearman': df_d['spearman'],
                    'spearman_p_value': df_d['spearman_p_value'],
                    'cos_sim': df_d['cos_sim'],
                })
                out_df.to_csv(path, sep='\t', index=False)
                meta_row = {
                    'cs_run_id': rid,
                    'timestamp': datetime.now().strftime('%Y-%m-%d %H:%M:%S'),
                    'hostname': socket.gethostname(),
                    'disease_run_id': d,
                    'drug_run_id': 'all',
                    'mith': int(m),
                    'cs_on_LM': int(lm),
                    'CS_ON_PATHWAYS': bool(pw),
                    'drug_collapsed_before_cs': 1,
                    'rank_on': 'magnitude',
                    'drug_id_col': id_col,
                    'disease_id_col': id_col,
                    'drug_value_col': val_col,
                    'drug_pval_col': pval_col,
                    'disease_value_col': val_col,
                    'disease_pval_col': pval_col,
                    'CS_METHOD': CS_METHOD,
                    'n_drugs_total': len(df_d),
                    'n_results_rows': len(out_df),
                    'n_disease_genes_before_common': dis_meta[d]['n_before'],
                    'n_drug_genes_before_common': n_drug_before,
                    'n_disease_genes_after_second_lm': dis_meta[d]['n_after_lm'],
                    'n_drug_genes_after_second_lm': n_drug_after_lm,
                    'n_disease_genes_after_common': dis_meta[d]['n_after_common'],
                    'n_drug_genes_after_common': dis_meta[d]['n_drug_after_common'],
                    'n_jobs': N_WORKERS,
                    'elapsed_sec_total': elapsed,
                    'drug_input_dir': str(DRUG_TSR_DIR),
                    'disease_input_dir': str(DIS_IN / d),
                    'output_file': str(path),
                }
                append_run_metadata(conf.cs_log_filename, meta_row)
                print(f'  Wrote & logged {d} {label}|TSR: {rid} ({len(out_df)} rows)', flush=True)

            new_inv_rows.append({
                'panel': d,
                'route': 'TSR',
                'configuration': label,
                'cell_line': 'all',
                'cs_run_id': rid,
                'n_instances': str(len(df_d)),
                'n_disease_genes': str(dis_meta[d]['n_after_common']),
                'n_drug_genes': str(dis_meta[d]['n_drug_after_common']),
                'CS_METHOD': CS_METHOD,
            })
            new_tsr_used_rows.append({
                'cancer': d,
                'config': label,
                'cell_line': 'all',
                'cs_run_id': rid,
                'n_rows': len(df_d),
            })

            # Extract 6h_24h per-drug rows using step7b.tsr_rows
            t_pd = tsr_rows(d, rid, len(df_d), md).assign(cancer=d, config=label)[PD_COLS]
            print(f'    per-drug TSR rows for {d} {label}: {len(t_pd)} drugs (6h_24h)', flush=True)
            if d == 'BRCA_LumA':
                luma_per_drug_new.append(t_pd)
            else:
                tcga_per_drug_new.append(t_pd)

    # Update cs_runs_inventory.tsv non-destructively
    inv_path = conf.OOUT_DIR / 'cs_runs_inventory.tsv'
    inv = pd.read_csv(inv_path, sep='\t', dtype=str, keep_default_na=False)
    new_keys = {(r['panel'], r['route'], r['configuration'], r['cell_line']) for r in new_inv_rows}
    in_new = [
        (r['panel'], r['route'], r['configuration'], r['cell_line']) in new_keys
        for _, r in inv.iterrows()
    ]
    kept_inv = inv.loc[~np.array(in_new)].reset_index(drop=True)
    pd.concat([kept_inv, pd.DataFrame(new_inv_rows)[inv.columns]], ignore_index=True).to_csv(
        inv_path, sep='\t', index=False
    )
    back_inv = pd.read_csv(inv_path, sep='\t', dtype=str, keep_default_na=False)
    pd.testing.assert_frame_equal(back_inv.iloc[:len(kept_inv)].reset_index(drop=True), kept_inv)
    add_check(
        'Group1_integrity',
        'cs_runs_inventory.tsv pre-existing rows untouched',
        0.0,
        True,
        f'kept={len(kept_inv)}, added={len(new_inv_rows)}',
    )

    # Update tcga_tsr_cs_runs_used.tsv non-destructively
    tsr_used_path = B_DIR / 'tcga_tsr_cs_runs_used.tsv'
    tsr_used = pd.read_csv(tsr_used_path, sep='\t')
    new_tu_keys = {(r['cancer'], r['config']) for r in new_tsr_used_rows}
    keep_tu = tsr_used[
        ~tsr_used.apply(lambda r: (r['cancer'], r['config']) in new_tu_keys, axis=1)
    ].reset_index(drop=True)
    pd.concat([keep_tu, pd.DataFrame(new_tsr_used_rows)[tsr_used.columns]], ignore_index=True).to_csv(
        tsr_used_path, sep='\t', index=False
    )

    # Append per-drug TSR rows non-destructively (append_new_blocks asserts all other rows unchanged)
    append_new_blocks(B_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', pd.concat(tcga_per_drug_new, ignore_index=True))
    append_new_blocks(B_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', pd.concat(luma_per_drug_new, ignore_index=True))
    add_check(
        'Group1_integrity',
        'TCGA + BRCA_LumA corrected per-drug tables pre-existing rows untouched',
        0.0,
        True,
        f'tcga_new={sum(len(x) for x in tcga_per_drug_new)}, luma_new={sum(len(x) for x in luma_per_drug_new)}',
    )


# ---------------------------------------------------------------------------
# Group 2: Case-study mith_pw_filt per-drug collapses
# ---------------------------------------------------------------------------

def load_case_pwfilt_instances(slug, log_df):
    dis_id = f'{slug}_pwfilt'
    sub = log_df[
        (log_df['disease_run_id'] == dis_id)
        & (log_df['CS_METHOD'] == CS_METHOD)
        & (log_df['drug_run_id'].str.endswith('_LM', na=False))
    ].copy()
    sub = sub.drop_duplicates(subset=['drug_run_id'], keep='last')
    assert len(sub) == 71, f'Expected 71 pwfilt cell-line runs for {dis_id}, got {len(sub)}'
    parts = []
    for _, r in sub.iterrows():
        df, _, rid = load_cs_run(
            disease=dis_id, landmark_disease=False, selected_cs_run_id=r['cs_run_id'], verbose=False
        )
        assert rid == r['cs_run_id'] and len(df) == int(r['n_results_rows']), (rid, len(df))
        parts.append(df[['LINCS_id', 'connectivity_score']].assign(cell_line=r['drug_run_id'][:-3]))
    inst = pd.concat(parts, ignore_index=True)
    assert inst['cell_line'].nunique() == 71
    return inst, sub


def append_case_per_drug(path, config_name, new_df):
    existing = pd.read_csv(path, sep='\t')
    kept = existing[existing['config'] != config_name].reset_index(drop=True)
    combined = pd.concat([kept, new_df[existing.columns]], ignore_index=True)
    combined.to_csv(path, sep='\t', index=False)
    back = pd.read_csv(path, sep='\t')
    pd.testing.assert_frame_equal(
        back.iloc[:len(kept)].reset_index(drop=True),
        kept,
        check_exact=False,
        rtol=1e-12,
        atol=1e-15,
        check_dtype=False,
    )
    return len(kept), len(new_df)


def run_group2(md):
    print('\n======================================================================')
    print('GROUP 2: Case-Study mith_pw_filt Per-Drug Collapses')
    print('======================================================================', flush=True)
    assert conf.srges_diff_mode == 'corrected', conf.srges_diff_mode
    log_df = pd.read_csv(conf.cs_log_filename, sep='\t', dtype=str)

    pwfilt_instances = {}
    for slug in CASE_SLUGS:
        P = conf.case_study_paths(slug)
        w_df = pd.read_csv(P.oout_dir / f'{slug}_cell_line_weights.tsv', sep='\t')
        weights = dict(zip(w_df['lincs_cell_id'], w_df['cor']))
        t_df = pd.read_csv(P.oout_dir / f'{slug}_top_cell_lines.tsv', sep='\t')
        top = {cut: g['lincs_cell_id'].dropna().tolist() for cut, g in t_df.groupby('cutoff', sort=False)}
        top = {cut: lines for cut, lines in top.items() if lines}

        inst, sub_runs = load_case_pwfilt_instances(slug, log_df)
        pwfilt_instances[slug] = (inst, sub_runs)
        collapsed = pds.collapse(inst[['LINCS_id', 'connectivity_score']], md, weights, top)
        collapsed.insert(0, 'config', 'mith_pw_filt')

        out_path = P.oout_dir / f'{slug}_srges_per_drug.tsv'
        n_kept, n_new = append_case_per_drug(out_path, 'mith_pw_filt', collapsed)
        counts_str = ', '.join(f'{c}={n}' for c, n in collapsed.groupby('collapse').size().items())
        print(f'  {slug} mith_pw_filt: {counts_str}', flush=True)
        add_check(
            'Group2_per_drug',
            f'{slug}_srges_per_drug.tsv pre-existing rows untouched',
            0.0,
            True,
            f'kept={n_kept}, mith_pw_filt_written={n_new}',
        )
    return pwfilt_instances


# ---------------------------------------------------------------------------
# Group 2 + Group 3: Step-3 Approved-Drug Evaluation
# ---------------------------------------------------------------------------

def _load_step3_module():
    path = conf.BASE_DIR / 'src' / 'validations' / SLUG / 'step3_case_study_random_negatives_benchmark.py'
    spec = importlib.util.spec_from_file_location('step3_backfill', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run_group2_and_3_step3():
    print('\n======================================================================')
    print('GROUPS 2 & 3: Case-Study Step-3 Evaluation (mith_pw_filt + all best_all)')
    print('======================================================================', flush=True)
    s3 = _load_step3_module()

    # Preserve snapshot of selected_mithril_model.tsv to assert untouched at end
    sel_path = OUT_DIR / 'selected_mithril_model.tsv'
    sel_before = sel_path.read_bytes()

    all_reps = ('DEG', 'mith', 'mith_LM', 'mith_pw', 'mith_pw_filt', 'mith_sig')
    pwfilt_summs = ('TSR', 'sRGES', 'wsRGES', 'topline_sRGES', 'topline_wsRGES', 'best_all')
    coll_map = {
        'sRGES': 'sRGES_unweighted',
        'wsRGES': 'sRGES_weighted',
        'topline_sRGES': 'sRGES_unweighted_top_median',
        'topline_wsRGES': 'sRGES_weighted_top_median',
        'best_all': 'best',
    }
    complexity_rep = {'DEG': 0, 'mith': 0, 'mith_LM': 0, 'mith_pw': 0, 'mith_pw_filt': 0, 'mith_sig': 0}
    complexity_summ = {
        'TSR': 0, 'sRGES': 0, 'wsRGES': 1, 'topline_sRGES': 1, 'topline_wsRGES': 2, 'best_all': 1,
    }

    # Target backfill variants (11 total: 6 for mith_pw_filt + 5 other reps for best_all)
    target_variants = (
        [('mith_pw_filt', summ, 'none') for summ in pwfilt_summs]
        + [(rep, 'best_all', 'none') for rep in all_reps if rep != 'mith_pw_filt']
    )

    ld = pd.read_csv(s3.LDDDEP, sep='\t', low_memory=False)
    data = {}
    for slug in s3.CASE_STUDIES:
        cc = s3.load_case_conf(slug)
        P = conf.case_study_paths(slug)
        sp = pd.read_csv(P.oout_dir / f'{slug}_srges_per_drug.tsv', sep='\t')
        rk = {}

        # Load mith | TSR (required for shared universe) and mith_pw_filt | TSR
        for rep, dis_name, (m, lm, pw) in [
            ('mith', slug, (1, 0, 0)),
            ('mith_pw_filt', f'{slug}_pwfilt', (1, 0, 1)),
        ]:
            df, _, rid = load_cs_run(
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

        # Load per-instance rankings from <slug>_srges_per_drug.tsv
        for rep in all_reps:
            summs_needed = ('sRGES', 'wsRGES', 'topline_sRGES', 'topline_wsRGES', 'best_all') if rep == 'mith_pw_filt' else ('sRGES', 'best_all')
            for summ in summs_needed:
                coll = coll_map[summ]
                d_sub = sp[(sp['config'] == rep) & (sp['collapse'] == coll)]
                assert len(d_sub) > 0, (slug, rep, coll)
                rk[(rep, summ, 'none')] = s3.to_ranking(
                    kd.key(d_sub['pert_iname']), d_sub['pert_iname'].values, d_sub['score'].values
                )

        # Exact same positive/excluded/salt/shared universe construction as step3
        pos, excl = s3.positives_and_excluded(slug, cc, ld)
        pos_keys = {k for c in pos.values() for k in c}
        stems = {k for k in pos_keys | excl if len(k) >= s3.MIN_STEM}
        all_keys = set().union(*(set(r['drug_key']) for r in rk.values()))
        salts = {k for k in all_keys - pos_keys - excl if any(k.startswith(st) for st in stems)}
        excl = excl | salts
        shared = set(rk[('mith', 'TSR', 'none')]['drug_key']) & set(rk[('mith', 'sRGES', 'none')]['drug_key'])
        data[slug] = {'rk': rk, 'pos': pos, 'excl': excl, 'shared': shared}
        print(f'  {slug}: positives={len(pos)}, excl={len(excl)}, shared={len(shared)}', flush=True)

    # Verify shared universe and negative-pool sizes match stored step3_positives_and_pool.tsv
    stored_pool = pd.read_csv(OUT_DIR / 'step3_positives_and_pool.tsv', sep='\t')
    for slug in s3.CASE_STUDIES:
        ref_row = stored_pool[
            (stored_pool['universe'] == 'shared')
            & (stored_pool['representation'] == 'mith')
            & (stored_pool['summary'] == 'sRGES')
            & (stored_pool['pfilter'] == 'none')
            & (stored_pool['disease'] == slug)
        ].iloc[0]
        assert len(data[slug]['shared']) == int(ref_row['n_drugs_ranked']), (slug, len(data[slug]['shared']), ref_row['n_drugs_ranked'])
    add_check('Group2_3_step3', 'shared universe sizes match stored step3_positives_and_pool.tsv', 0.0, True)

    rng = np.random.default_rng(s3.SEED)
    null_rng = np.random.default_rng(s3.SEED + 1)
    pooled_null_rng = np.random.default_rng(s3.SEED + 2)
    schemes = [('exact', None)] + [(f'1:{r}', r) for r in s3.RATIOS]

    dis_rows, pos_rows, pool_rows, agg_rows, pooled_comp_rows = [], [], [], [], []
    max_per_dis_sk_diff = 0.0
    max_pooled_sk_diff = 0.0
    n_sk_checked = 0

    for universe in ('full', 'shared'):
        for v in target_variants:
            rep, summ, f = v
            per_dis_q = {sch: [] for sch, _ in schemes}
            per_dis_rec = {sch: [] for sch, _ in schemes}
            per_dis_metric = {sch: [] for sch, _ in schemes}
            per_dis_miss = []
            per_dis_ps, per_dis_neg = [], []
            neg_stats = {}

            for slug in s3.CASE_STUDIES:
                d = data[slug]
                r = d['rk'][v]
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
                pool_rows.append({
                    'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                    'disease': slug, 'n_drugs_ranked': len(r), 'n_negative_pool': len(neg),
                    'n_positives': len(ps), 'n_positives_missing': int(np.isnan(ps).sum()),
                    'positives': ';'.join(names), 'positive_keys': ';'.join(keys),
                    'positives_structurally_absent': ';'.join(n for n, a in zip(d['pos'], active) if not a),
                })
                if len(ps) == 0:
                    continue
                per_dis_miss.append(np.isnan(ps))
                per_dis_ps.append(ps)
                per_dis_neg.append(neg)
                if len(neg):
                    q25, q50, q75 = np.percentile(neg, [25, 50, 75])
                    neg_stats[slug] = (float(q50), float(q25), float(q75))
                else:
                    neg_stats[slug] = (np.nan, np.nan, np.nan)

                for sch, ratio in schemes:
                    if ratio is None:
                        L, T = s3.disease_q(ps, neg)
                        L, T, m_neg = L[None], T[None], len(neg)
                    else:
                        m_neg = min(ratio * len(ps), len(neg))
                        L, T = s3.mc_counts(ps, neg, m_neg, s3.B, rng)
                    q, rec = s3.metrics_from_counts(ps, L, T, m_neg)
                    per_dis_q[sch].append(q)
                    per_dis_rec[sch].append(rec)
                    met = s3.summarise(q, rec)
                    per_dis_metric[sch].append(met)
                    row = {
                        'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                        'scheme': sch, 'disease': slug, 'n_positives': len(ps), 'n_negatives': m_neg,
                        'ratio_capped_at_pool': bool(ratio is not None and m_neg < ratio * len(ps)),
                    }
                    for k in s3.METRICS:
                        row[k] = float(met[k].mean())
                        if ratio is not None:
                            row[f'{k}_lo'], row[f'{k}_hi'] = np.percentile(met[k], [2.5, 97.5])
                    dis_rows.append(row)

                    if ratio is None:
                        # Independent sklearn roc_auc_score(-score) check on every exact per-disease row
                        y_true = np.concatenate([np.ones(len(ps), dtype=int), np.zeros(len(neg), dtype=int)])
                        fill_val = float(np.nanmax(neg) + 1e6) if len(neg) else 1e6
                        ps_sk = np.where(np.isnan(ps), fill_val, ps)
                        sk_a = float(roc_auc_score(y_true, -np.concatenate([ps_sk, neg])))
                        max_per_dis_sk_diff = max(max_per_dis_sk_diff, abs(row['auroc'] - sk_a))
                        n_sk_checked += 1
                        for n_pos, k_pos, qq in zip(names, keys, q[0]):
                            pos_rows.append({
                                'universe': universe, 'representation': rep, 'summary': summ,
                                'pfilter': f, 'disease': slug, 'positive': n_pos, 'drug_key': k_pos,
                                'q_negative_pool': qq,
                                'missing_from_variant': bool(qq == 1 and k_pos not in set(r['drug_key'])),
                            })

            exact_pd, exact_pp = None, None
            comp_c = complexity_rep[rep] + complexity_summ[summ]
            for sch, ratio in schemes:
                if not per_dis_metric[sch]:
                    continue
                pd_m = {k: np.mean([m_[k] for m_ in per_dis_metric[sch]], axis=0) for k in s3.METRICS}
                qa = np.concatenate(per_dis_q[sch], axis=-1)
                reca = {fr: np.concatenate([r_[fr] for r_ in per_dis_rec[sch]], axis=-1) for fr in s3.TOP_FRACS}
                pp_m = s3.summarise(qa, reca)
                if ratio is None:
                    exact_pd, exact_pp = pd_m, pp_m
                for agg, mm in (('per_disease', pd_m), ('per_positive', pp_m)):
                    row = {
                        'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                        'variant': f'{rep}|{summ}|{f}', 'scheme': sch, 'aggregation': agg,
                        'n_diseases': len(per_dis_metric[sch]), 'n_positives': qa.shape[-1],
                    }
                    for k in s3.METRICS:
                        row[k] = float(mm[k].mean())
                        if ratio is not None:
                            row[f'{k}_lo'], row[f'{k}_hi'] = np.percentile(mm[k], [2.5, 97.5])
                    if ratio is None:
                        nul = s3.null_metrics(per_dis_miss, agg, null_rng)
                        for k in ('auroc', s3.PRIMARY):
                            row[f'{k}_null_mean'] = float(nul[k].mean())
                            row[f'{k}_p_vs_random_positives'] = float(((nul[k] >= row[k] - 1e-12).sum() + 1) / (s3.N_NULL + 1))
                        miss = np.concatenate(per_dis_miss)
                        row['positive_coverage'] = float(1 - miss.mean())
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
                        row[f'{s3.PRIMARY}_jackknife_se'] = float(np.sqrt((n_j - 1) / n_j * ((vals - vals.mean()) ** 2).sum()))
                    row['complexity'] = comp_c
                    agg_rows.append(row)

            # Pooled raw-score aggregation (exact)
            if per_dis_ps:
                ps_all = np.concatenate(per_dis_ps)
                neg_all = np.concatenate(per_dis_neg)
                L_pool, T_pool = s3.disease_q(ps_all, neg_all)
                q_pool, rec_pool = s3.metrics_from_counts(ps_all, L_pool[None], T_pool[None], len(neg_all))
                pooled_m = s3.summarise(q_pool, rec_pool)
                y_true = np.concatenate([np.ones(len(ps_all), dtype=int), np.zeros(len(neg_all), dtype=int)])
                fill_val = float(np.nanmax(neg_all) + 1e6) if len(neg_all) else 1e6
                ps_sk = np.where(np.isnan(ps_all), fill_val, ps_all)
                sk_pool = float(roc_auc_score(y_true, -np.concatenate([ps_sk, neg_all])))
                max_pooled_sk_diff = max(max_pooled_sk_diff, abs(float(pooled_m['auroc'].mean()) - sk_pool))

                miss = np.concatenate(per_dis_miss)
                prow = {
                    'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                    'variant': f'{rep}|{summ}|{f}', 'scheme': 'exact', 'aggregation': 'pooled_raw',
                    'n_diseases': len(per_dis_ps), 'n_positives': len(ps_all),
                }
                for k in s3.METRICS:
                    prow[k] = float(pooled_m[k].mean())
                nul_p = s3.null_metrics(per_dis_miss, 'per_positive', pooled_null_rng)
                for k in ('auroc', s3.PRIMARY):
                    prow[f'{k}_null_mean'] = float(nul_p[k].mean())
                    prow[f'{k}_p_vs_random_positives'] = float(((nul_p[k] >= prow[k] - 1e-12).sum() + 1) / (s3.N_NULL + 1))
                prow['positive_coverage'] = float(1 - miss.mean())
                prow['complexity'] = comp_c
                agg_rows.append(prow)

                crow = {
                    'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                    'variant': f'{rep}|{summ}|{f}', 'complexity': comp_c,
                    'n_positives': len(ps_all), 'n_negatives_pooled': len(neg_all),
                    'positive_coverage': float(1 - miss.mean()),
                    'per_disease_auroc': float(exact_pd['auroc'].mean()),
                    'per_positive_auroc': float(exact_pp['auroc'].mean()),
                    'pooled_raw_auroc': float(pooled_m['auroc'].mean()),
                    'pooled_raw_auroc_p': prow['auroc_p_vs_random_positives'],
                    'per_disease_pauroc_fpr10': float(exact_pd[s3.PRIMARY].mean()),
                    'per_positive_pauroc_fpr10': float(exact_pp[s3.PRIMARY].mean()),
                    'pooled_raw_pauroc_fpr10': float(pooled_m[s3.PRIMARY].mean()),
                    'pooled_raw_pauroc_fpr10_p': prow[f'{s3.PRIMARY}_p_vs_random_positives'],
                    'pooled_raw_recall_top5pct': float(pooled_m['recall_top5pct'].mean()),
                    'pooled_raw_recall_top10pct': float(pooled_m['recall_top10pct'].mean()),
                    'pooled_raw_median_pos_percentile': float(pooled_m['median_pos_percentile'].mean()),
                }
                for slug in s3.CASE_STUDIES:
                    med, q25, q75 = neg_stats.get(slug, (np.nan, np.nan, np.nan))
                    crow[f'neg_med_{slug}'] = med
                    crow[f'neg_q25_{slug}'] = q25
                    crow[f'neg_q75_{slug}'] = q75
                pooled_comp_rows.append(crow)

    add_check(
        'Group2_3_step3',
        f'per-disease exact AUROC = sklearn roc_auc_score(-score) across all {n_sk_checked} rows',
        max_per_dis_sk_diff,
        max_per_dis_sk_diff <= CHECK_TOL,
    )
    add_check(
        'Group2_3_step3',
        f'pooled_raw AUROC = sklearn roc_auc_score(-score) across all {len(pooled_comp_rows)} rows',
        max_pooled_sk_diff,
        max_pooled_sk_diff <= CHECK_TOL,
    )
    assert max_per_dis_sk_diff <= CHECK_TOL and max_pooled_sk_diff <= CHECK_TOL

    dis_df = pd.DataFrame(dis_rows)
    sel_df = pd.DataFrame(agg_rows)
    pool_df = pd.DataFrame(pool_rows)
    pos_df = pd.DataFrame(pos_rows)
    pooled_df = pd.DataFrame(pooled_comp_rows)

    # Cross-check mith|best_all and mith_sig|best_all exact rows against task1_mith_sig_step3_best_all_per_disease_metrics.tsv
    t1_best_path = OUT_DIR / 'task1_mith_sig_step3_best_all_per_disease_metrics.tsv'
    if t1_best_path.exists():
        t1_b = pd.read_csv(t1_best_path, sep='\t')
        t1_ex = t1_b[t1_b['scheme'] == 'exact'].set_index(['universe', 'representation', 'summary', 'pfilter', 'scheme', 'disease']).sort_index()
        our_ex = dis_df[(dis_df['scheme'] == 'exact') & (dis_df['summary'] == 'best_all') & (dis_df['representation'].isin(['mith', 'mith_sig']))]
        our_ex = our_ex.set_index(['universe', 'representation', 'summary', 'pfilter', 'scheme', 'disease']).sort_index()
        assert t1_ex.index.equals(our_ex.index)
        unit_metrics = [m for m in s3.METRICS if m != 'median_pos_percentile']
        d_unit = float(np.nanmax(np.abs(t1_ex[unit_metrics].to_numpy(float) - our_ex[unit_metrics].to_numpy(float))))
        d_pct = float(np.nanmax(np.abs(t1_ex['median_pos_percentile'].to_numpy(float) - our_ex['median_pos_percentile'].to_numpy(float))))
        passed_t1 = (d_unit < 1e-6) and (d_pct < 1e-4)
        add_check(
            'Group3_repro',
            'mith & mith_sig best_all exact metrics vs task1 companion table (%.6g formatted)',
            d_unit,
            passed_t1,
            f'max_unit_metric_diff={d_unit:.2e}, max_pct_diff={d_pct:.2e}',
        )
        assert passed_t1

    # Add Bonferroni p and eligibility columns matching step3_mithril_model_selection.tsv schema
    for universe in ('full', 'shared'):
        base = sel_df[(sel_df['universe'] == universe) & (sel_df['scheme'] == 'exact') & (sel_df['aggregation'] == 'per_disease')]
        n_var = len(base)
        sel_df.loc[base.index, f'{s3.PRIMARY}_p_bonferroni'] = np.minimum(1.0, base[f'{s3.PRIMARY}_p_vs_random_positives'] * n_var)
        sel_df.loc[base.index, 'eligible'] = base['auroc'] >= s3.MIN_AUROC

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    dis_df.to_csv(OUT_DIR / 'task01_backfill_step3_per_disease_metrics.tsv', sep='\t', index=False, float_format='%.6g')
    sel_df.to_csv(OUT_DIR / 'task01_backfill_step3_model_selection.tsv', sep='\t', index=False, float_format='%.6g')
    pool_df.to_csv(OUT_DIR / 'task01_backfill_step3_positives_and_pool.tsv', sep='\t', index=False)
    pos_df.to_csv(OUT_DIR / 'task01_backfill_step3_positive_percentiles.tsv', sep='\t', index=False, float_format='%.6g')
    pooled_df.to_csv(OUT_DIR / 'task01_backfill_step3_pooled_drug_disease_comparison.tsv', sep='\t', index=False, float_format='%.6g')

    assert sel_path.read_bytes() == sel_before, 'selected_mithril_model.tsv was modified!'
    add_check('Group2_3_integrity', 'selected_mithril_model.tsv byte-identical untouched', 0.0, True)
    print(f'  Wrote task01_backfill_step3_* tables ({len(dis_df)} per-disease rows, {len(sel_df)} selection rows, {len(pool_df)} pool rows)', flush=True)


# ---------------------------------------------------------------------------
# Group 4: TCGA DEG__binchen_r topline_wsRGES and topline_sRGES
# ---------------------------------------------------------------------------

def run_group4(md):
    print('\n======================================================================')
    print('GROUP 4: TCGA DEG__binchen_r topline_wsRGES & topline_sRGES')
    print('======================================================================', flush=True)
    wt58 = pd.read_csv(B_DIR / 'tcga_cell_line_weights_ccle58.tsv', sep='\t')
    wl58 = pd.read_csv(B_DIR / 'tcga_brca_lumA_cell_line_weights_ccle58.tsv', sep='\t')
    top_df = pd.read_csv(B_DIR / 'tcga_top_cell_lines.tsv', sep='\t')
    cutoff = median_cutoff(top_df)

    used_tcga = pd.read_csv(B_DIR / 'tcga_wsRGES_cs_runs_used.tsv', sep='\t')
    tcga_new = []
    for cancer in CANCERS:
        w58 = dict(zip(wt58.loc[wt58['cancer'] == cancer, 'lincs_cell_id'], wt58.loc[wt58['cancer'] == cancer, 'cor']))
        top58 = {c for c, v in w58.items() if v > cutoff}
        inst = load_tcga_instances(cancer, 'DEG', used_tcga)
        t_top = topline_collapses(inst, md, w58, top58, mode='binchen_r').assign(cancer=cancer, config='DEG')[PD_COLS]
        tcga_new.append(t_top)
        print(f'  {cancer} DEG__binchen_r: {len(top58)} ccle58 top lines -> '
              + ', '.join(f'{c}={n}' for c, n in t_top.groupby('collapse').size().items()), flush=True)

    # BRCA_LumA
    w58_luma = dict(zip(wl58['lincs_cell_id'], wl58['cor']))
    top58_luma = {c for c, v in w58_luma.items() if v > cutoff}
    used_luma = pd.read_csv(B_DIR / 'brca_lumA_wsRGES_cs_runs_used.tsv', sep='\t')
    used_luma = used_luma[(used_luma['config'] == 'DEG') & (used_luma['cell_line'].isin(set(md['cell_id'])))]
    assert len(used_luma) == 71 and used_luma['cell_line'].is_unique
    parts = []
    for _, r in used_luma.iterrows():
        df, _, rid = load_cs_run(disease='BRCA_LumA', landmark_disease=False, selected_cs_run_id=r['cs_run_id'], verbose=False)
        assert rid == r['cs_run_id'] and len(df) == int(r['n_rows'])
        parts.append(df[['LINCS_id', 'connectivity_score']].assign(cell_line=r['cell_line']))
    inst_luma = pd.concat(parts, ignore_index=True)
    luma_new = topline_collapses(inst_luma, md, w58_luma, top58_luma, mode='binchen_r').assign(cancer='BRCA_LumA', config='DEG')[PD_COLS]
    print(f'  BRCA_LumA DEG__binchen_r: {len(top58_luma)} ccle58 top lines -> '
          + ', '.join(f'{c}={n}' for c, n in luma_new.groupby('collapse').size().items()), flush=True)

    # Append ONLY topline_wsRGES & topline_sRGES, asserting all pre-existing rows (wsRGES, srges, sRGES_all, wsRGES_chen2017w, best, best_all) untouched
    tcga_bcr_path = B_DIR / 'tcga_wsRGES_per_drug_DEG__binchen_r.tsv'
    luma_bcr_path = B_DIR / 'brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv'
    append_new_blocks(tcga_bcr_path, pd.concat(tcga_new, ignore_index=True))
    append_new_blocks(luma_bcr_path, luma_new)
    add_check(
        'Group4_integrity',
        'TCGA + BRCA_LumA DEG__binchen_r pre-existing rows untouched',
        0.0,
        True,
        f'tcga_new={sum(len(x) for x in tcga_new)}, luma_new={len(luma_new)}',
    )


def main():
    md = read_lincs_metadata(dtype={'id': str})[['id', 'pert_id', DRUG, 'cell_id', 'pert_dose', 'pert_time']]
    run_group1(md)
    run_group2(md)
    run_group2_and_3_step3()
    run_group4(md)
    write_checks()
    print('\nAll backfill groups completed. Checks written to task01_backfill_checks.tsv.', flush=True)


if __name__ == '__main__':
    main()

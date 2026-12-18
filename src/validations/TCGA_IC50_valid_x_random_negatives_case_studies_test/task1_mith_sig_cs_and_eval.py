"""
mith_sig: bin_chen connectivity scores of the MITHrIL node perturbations restricted to the
significant DEG genes of the disease, their per-drug collapses, and their evaluation.

Design
------
- Representation 'mith_sig': the full-network MITHrIL perturbation vectors (15,825 nodes, disease
  '<disease>_mith3_signature.csv', drug '<id>.pkl') of the 'mith' representation, with BOTH the
  disease and every drug vector restricted to the mask M = significant DEG genes of the disease
  intersected with the MITHrIL nodes. MITHrIL output p-values are not used.
  * TCGA (BRCA, BRCA_LumA, COAD, LIHC): every gene of '<cancer>_signature_gene_id.txt'
    (pre-filtered at padj < 0.001 and |log2FC| > 1.5).
  * Case studies (als_NYGC, ipf, asthma_GSE152004): genes with adj.p.value <= DEG_ALPHA in the
    disease DEG table '<slug>_signature_gene_id.csv' (sep ';', decimal ',').
- Connectivity score: bin_chen RGES (Chen 2017 KS statistics as in connectivity_score.rank_genes /
  compute_KS / calculate_RGES) with KS positions 1..r, r = |M|; up / down = genes of M with disease
  perturbation > 0 / < 0. No permutation null (cs_p_value empty). The drug vector is ranked by
  decreasing perturbation over M (stable order). Pearson, Spearman and cosine similarity are
  computed between disease and drug over M.
- Rows: each mith_sig run scores the rows of the reference 'mith' run of the same disease and drug
  input (71 per-instance LINCS lines '<line>_LM', and the drug-wise TSR input 'all' with its 6h,
  24h and 6h_24h signatures).
- Stage A (cs): gene-mask audit, scoring, checks, CS files and run-log rows.
  Checks (the stage stops before writing if one fails):
  * gene-mask counts equal EXPECTED_MASK; up and down sets non-empty;
  * known answer: the same code without the mask reproduces the stored 'mith' score of the rows of
    the reference runs; every row above CHECK_TOL must contain a block of tied drug values spanning
    disease up / down / unchanged nodes (the order within such a tie is not fixed by the stored
    runs); those rows are listed with their score from connectivity_score.bin_chen_connectivity;
  * independent recomputation: N_CHECK sampled rows per disease and route are rescored with
    connectivity_score.bin_chen_connectivity (n_iterations = 0) on the masked data frames;
    max |diff| <= CHECK_TOL on rows without tied drug values in M (all rows reported);
  * sign: the negated (identical) masked disease signature as drug gives RGES < 0 (> 0).
- Stage B (per_drug): per-drug collapses with srges_diff_mode = 'corrected'.
  * TCGA: wsRGES_tcga_corrected_offsets.collapse (wsRGES, wsRGES_chen2017w, sRGES_all, best_all,
    best, srges), step7a_append_pwfilt_and_topline_per_drug.topline_collapses (topline_wsRGES,
    topline_sRGES) and step7b_tcga_tsr_runs_and_per_drug.tsr_rows (TSR), config 'mith_sig',
    appended with step7a.append_new_blocks.
  * Case studies: case_study.per_drug_scores.collapse with the 64-line weights and top lines of the
    case study, config 'mith_sig', appended to '<slug>_srges_per_drug.tsv' (other rows checked
    unchanged).
- Stage C (step3): the case-study benchmark of step3_case_study_random_negatives_benchmark.py run
  with representations mith, mith_LM, mith_pw, mith_sig (same positives, negatives, universes,
  schemes, B, seeds), outputs written to a temporary folder and copied under task1_* names; a
  second run with summaries TSR, sRGES and best_all (collapse 'best') gives the best_all rows.
  The exact-scheme rows of mith, mith_LM and mith_pw are checked equal to the stored step3 tables.
- Stage D (inventory): the mith_sig runs are appended to the CS run inventory.
- Stage A writes only the (disease, drug input) runs not yet logged with disease run
  '<disease>_mithsig'; a logged run is reused after its stored scores are checked equal to the
  scores computed in the same execution.

Inputs
------
conf.CS_DIR/input/disease_signature_2025/<disease>/ (mith3 signature, TCGA DEG list),
conf.TSR_OUT/disease_signature/<slug>/ (als_NYGC, ipf DEG tables), conf.CS_IN_DRUG_DIR/<run>/,
conf.BINCHEN_VALIDATION_OUT_DIR (runs used, weights, top lines, per-drug tables),
conf.case_study_paths(slug).oout_dir (runs used, weights, top lines, per-drug tables),
conf.cs_log_filename, conf.LINCS_METADATA_PATH.

Outputs
-------
- conf.CS_DIR/input/disease_signature_2025/<disease>_mithsig/<disease>_mithsig_mith3_signature.csv
  (masked disease signature)
- conf.CS_DIR/output/<disease>_mithsig/<cs_run_id>.tsv (conf.make_cs_filename), one row each in
  conf.cs_log_filename (disease_run_id <disease>_mithsig, mith 1, cs_on_LM 0, CS_ON_PATHWAYS 0,
  CS_METHOD bin_chen, drug_collapsed_before_cs 0 per instance / 1 for drug run 'all')
- OUT_DIR = conf.OOUT_DIR/validations/<SLUG>/:
  task1_mith_sig_gene_mask_audit.tsv, task1_mith_sig_checks.tsv (independent recomputation rows),
  task1_mith_sig_check_summary.tsv, task1_mith_sig_known_answer_tie_rows.tsv, task1_mith_sig_cs_runs_used.tsv,
  task1_mith_sig_step3_model_selection.tsv, task1_mith_sig_step3_per_disease_metrics.tsv,
  task1_mith_sig_step3_positives_and_pool.tsv, task1_mith_sig_step3_positive_percentiles.tsv,
  task1_mith_sig_step3_selected_model.tsv, task1_mith_sig_step3_checks.tsv,
  task1_mith_sig_step3_best_all_model_selection.tsv, task1_mith_sig_step3_best_all_per_disease_metrics.tsv
- 'mith_sig' blocks of conf.BINCHEN_VALIDATION_OUT_DIR/tcga_wsRGES_per_drug_corrected.tsv,
  brca_lumA_wsRGES_per_drug_corrected.tsv and of <slug>_srges_per_drug.tsv
- conf.IMG_DIR/validations/<SLUG>/task1_mith_sig_step3_mithril_model_selection.png
- 'mith_sig' rows of conf.OOUT_DIR/cs_runs_inventory.tsv (stage 'inventory'; panel = disease,
  cell_line = drug run id, gene counts after the common-gene step)

Usage
-----
    cd src && PYTHONPATH=. python validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/task1_mith_sig_cs_and_eval.py
(stages in STAGES, run in order; a stage reads what the previous ones wrote)
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '1'

import importlib.util
import pickle
import shutil
import socket
import sys
import tempfile
import time
from collections import defaultdict
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy import stats

import conf
from loader import load_cs_run, read_lincs_metadata
from connectivity_score import bin_chen_connectivity
from cs_batch import add_pert_id_to_cs
from logger import append_run_metadata

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
OUT_DIR = conf.OOUT_DIR / 'validations' / SLUG
IMG_DIR = conf.IMG_DIR / 'validations' / SLUG
DIS_IN = conf.CS_DIR / 'input' / 'disease_signature_2025'

TCGA = ['BRCA', 'BRCA_LumA', 'COAD', 'LIHC']
CASE_SLUGS = ['als_NYGC', 'ipf', 'asthma_GSE152004']
DISEASES = TCGA + CASE_SLUGS
TAG = '_mithsig'
CONFIG = 'mith_sig'
CS_METHOD = 'bin_chen'
DEG_ALPHA = 0.05
EXPECTED_MASK = {'BRCA': 1027, 'BRCA_LumA': 937, 'COAD': 1196, 'LIHC': 734,
                 'als_NYGC': 6783, 'ipf': 3981, 'asthma_GSE152004': 2527}
N_WORKERS = 20
N_CHECK = 20
SEED = 42
CHECK_TOL = 1e-12
STAGES = ['cs', 'per_drug', 'step3', 'inventory']

ID, UOM, PCOL = 'gene_id', 'Perturbation', 'adj.p.value'
COLS = [ID, UOM, PCOL]
OUT_STATS = ['connectivity_score', 'pearson', 'pearson_p_value', 'spearman', 'spearman_p_value', 'cos_sim']
CHECKS = []


def _module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ------------------------------------------------------------------ gene mask

def deg_table(d):
    if d in TCGA:
        t = pd.read_csv(DIS_IN / d / f'{d}_signature_gene_id.txt', sep='\t', dtype={ID: str})
    elif d == 'asthma_GSE152004':
        t = pd.read_csv(DIS_IN / d / f'{d}_signature_gene_id.csv', sep=';', decimal=',', dtype={ID: str})
    else:
        t = pd.read_csv(conf.TSR_OUT / 'disease_signature' / d / f'{d}_signature_gene_id.csv', sep=';',
                        decimal=',', dtype={ID: str})
    t[PCOL] = pd.to_numeric(t[PCOL], errors='coerce')
    return t


def mith_signature(d):
    return pd.read_csv(DIS_IN / d / f'{d}_mith3_signature.csv', sep='\t', dtype={ID: str})


def gene_masks():
    """Mask genes per disease and the audit table."""
    masks, rows = {}, []
    for d in DISEASES:
        deg = deg_table(d)
        sig = deg.loc[deg[PCOL] <= DEG_ALPHA, ID].astype(str)
        mith = mith_signature(d)
        m = mith[mith[ID].isin(set(sig))].reset_index(drop=True)
        masks[d] = m
        rows.append({'disease': d, 'n_deg_total': len(deg), 'n_deg_sig05': int(sig.nunique()),
                     'n_in_mithril': len(m), 'n_mith_up': int((m[UOM] > 0).sum()),
                     'n_mith_down': int((m[UOM] < 0).sum()), 'n_mith_zero': int((m[UOM] == 0).sum()),
                     'n_mithril_nodes': len(mith)})
    audit = pd.DataFrame(rows)
    return masks, audit


# ------------------------------------------------------------------ scoring

def rges_positions(pos_up, pos_dn, r):
    """bin_chen RGES from the 1-based drug-rank positions of the up and down genes (compute_KS + calculate_RGES)."""
    def ks(v):
        v = np.sort(v)
        s = len(v)
        a = np.max(np.arange(1, s + 1) / s - v / r)
        b = np.max(v / r - np.arange(s) / s)
        return a, b
    au, bu = ks(pos_up)
    ad, bd = ks(pos_dn)
    ku = au if au > bu else -bu
    kd = ad if ad > bd else -bd
    return ku - kd


def drug_positions(x):
    """1-based rank of each entry of x by decreasing value (stable; NaN last)."""
    order = np.argsort(-x, kind='stable')
    pos = np.empty(len(x), dtype=np.int64)
    pos[order] = np.arange(1, len(x) + 1)
    return pos


def score_job(job, dis_full, masks):
    """Masked (and unmasked, for the known answer) scores of every row of one drug input."""
    t0 = time.time()
    folder = conf.CS_IN_DRUG_DIR / job['drug_run']
    first = pickle.load(open(folder / f'{job["ids"][0]}.pkl', 'rb'))
    genes = first[ID].astype(str).to_numpy()
    gidx = {g: i for i, g in enumerate(genes)}
    prep = {}
    for d in job['diseases']:
        full = dis_full[d].set_index(ID)[UOM].reindex(genes).to_numpy(float)
        m = masks[d]
        idx = np.array([gidx[g] for g in m[ID]])
        v = m[UOM].to_numpy(float)
        prep[d] = {'full_up': np.where(full > 0)[0], 'full_dn': np.where(full < 0)[0], 'full_v': full,
                   'idx': idx, 'v': v, 'up': np.where(v > 0)[0], 'dn': np.where(v < 0)[0]}
    out = {d: [] for d in job['diseases']}
    n_reorder = 0
    for sid in job['ids']:
        drug = pickle.load(open(folder / f'{sid}.pkl', 'rb'))
        g = drug[ID].astype(str).to_numpy()
        x = drug[UOM].to_numpy(float)
        if not np.array_equal(g, genes):
            n_reorder += 1
            x = pd.Series(x, index=g).reindex(genes).to_numpy(float)
        pos_full = drug_positions(x)
        tied_full = len(np.unique(x)) < len(x)
        for d in job['diseases']:
            p = prep[d]
            cs_full = rges_positions(pos_full[p['full_up']], pos_full[p['full_dn']], len(x))
            xm = x[p['idx']]
            pos = drug_positions(xm)
            cs = rges_positions(pos[p['up']], pos[p['dn']], len(xm))
            pe = stats.pearsonr(p['v'], xm)
            sp = stats.spearmanr(p['v'], xm)
            cos = float(np.dot(p['v'], xm) / (np.linalg.norm(p['v']) * np.linalg.norm(xm)))
            out[d].append((sid, cs, pe[0], pe[1], sp[0], sp[1], cos, cs_full, tied_full,
                           len(np.unique(xm)) < len(xm)))
    res = {d: pd.DataFrame(rows, columns=['sid'] + OUT_STATS + ['cs_unmasked', 'tied_full', 'tied_mask'])
           for d, rows in out.items()}
    return {'job': job, 'res': res, 'n_reorder': n_reorder, 'elapsed': time.time() - t0}


# ------------------------------------------------------------------ reference runs

def reference_runs():
    """Reference 'mith' runs: one per (disease, drug run), with rows and stored scores."""
    B = conf.BINCHEN_VALIDATION_OUT_DIR
    refs = []
    u = pd.read_csv(B / 'tcga_wsRGES_cs_runs_used.tsv', sep='\t', dtype=str)
    refs += [(r['cancer'], r['cell_line'] + '_LM', r['cs_run_id']) for _, r in u[u['config'] == 'mith'].iterrows()]
    u = pd.read_csv(B / 'brca_lumA_wsRGES_cs_runs_used.tsv', sep='\t', dtype=str)
    u = u[(u['config'] == 'mith') & (u['cell_line'] != 'all')]
    refs += [(r['cancer'], r['cell_line'] + '_LM', r['cs_run_id']) for _, r in u.iterrows()]
    u = pd.read_csv(B / 'tcga_tsr_cs_runs_used.tsv', sep='\t', dtype=str)
    refs += [(r['cancer'], 'all', r['cs_run_id']) for _, r in u[u['config'] == 'mith'].iterrows()]
    for s in CASE_SLUGS:
        u = pd.read_csv(conf.case_study_paths(s).oout_dir / f'{s}_srges_cs_runs_used.tsv', sep='\t', dtype=str)
        u = u[(u['config'] == 'mith') & u['cs_run_id'].notna()]
        refs += [(s, r['cell_line'] + '_LM', r['cs_run_id']) for _, r in u.iterrows()]
        _, _, rid = load_cs_run(disease=s, landmark_disease=False, drug_run_id='all', mith=1, cs_on_LM=0,
                                CS_ON_PATHWAYS=0, CS_METHOD=CS_METHOD, verbose=False)
        refs.append((s, 'all', rid))
    out = []
    for d, drug_run, rid in refs:
        df, _, _ = load_cs_run(disease=d, landmark_disease=False, selected_cs_run_id=rid, verbose=False)
        id_col = 'pert_id' if drug_run == 'all' else 'LINCS_id'
        out.append({'disease': d, 'drug_run': drug_run, 'ref_cs_run_id': rid, 'id_col': id_col,
                    'ids': df[id_col].astype(str).tolist(), 'stored': df['connectivity_score'].to_numpy(float)})
    n = defaultdict(int)
    for r in out:
        n[r['disease']] += 1
    assert all(n[d] == 72 for d in DISEASES), dict(n)
    return out


def make_jobs(refs):
    by = defaultdict(list)
    for r in refs:
        by[r['drug_run']].append(r)
    jobs = []
    for drug_run, rs in by.items():
        ids = rs[0]['ids']
        for r in rs[1:]:
            assert r['ids'] == ids, f'reference runs on {drug_run} have different rows'
        jobs.append({'drug_run': drug_run, 'ids': ids, 'diseases': [r['disease'] for r in rs]})
    return sorted(jobs, key=lambda j: -len(j['ids']))


# ------------------------------------------------------------------ tie audit

def tie_audit(off, dis_full):
    """Rows whose unmasked score differs from the stored mith score: does a block of tied drug values contain
    nodes of different disease classes (up / down / unchanged), so that the order within the tie changes the KS
    positions? Each row is also rescored with connectivity_score.bin_chen_connectivity on the full vectors."""
    rows = []
    for d, drug_run, sid, cs_mine, stored in off:
        drug = pickle.load(open(conf.CS_IN_DRUG_DIR / drug_run / f'{sid}.pkl', 'rb'))
        drug = drug.assign(**{ID: drug[ID].astype(str)})
        cls = np.sign(dis_full[d].set_index(ID)[UOM].reindex(drug[ID]).to_numpy(float))
        t = pd.DataFrame({'v': drug[UOM].to_numpy(float), 'c': cls})
        g = t.groupby('v')['c'].agg(['size', 'nunique'])
        mixing = g[(g['size'] > 1) & (g['nunique'] > 1)]
        lib, _ = bin_chen_connectivity(dis_full[d][COLS], drug[COLS], id_col=ID, n_iterations=0)
        rows.append({'disease': d, 'drug_run_id': drug_run, 'signature_id': sid, 'cs_stable_order': cs_mine,
                     'cs_stored_mith': stored, 'abs_diff': abs(cs_mine - stored),
                     'cs_bin_chen_connectivity_now': lib, 'abs_diff_library_vs_stored': abs(lib - stored),
                     'n_tie_blocks_mixing_classes': len(mixing),
                     'largest_mixing_tie_block': int(mixing['size'].max()) if len(mixing) else 0,
                     'tie_block_mixes_disease_classes': len(mixing) > 0})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ independent check

def independent_check(results, masks):
    """Rescore sampled rows with connectivity_score.bin_chen_connectivity on the masked frames."""
    rng = np.random.default_rng(SEED)
    rows = []
    for d in DISEASES:
        dis = masks[d][COLS].reset_index(drop=True)
        for route in ('per_instance', 'tsr'):
            pool = [(r['job']['drug_run'], i) for r in results if d in r['res']
                    and ((r['job']['drug_run'] == 'all') == (route == 'tsr'))
                    for i in range(len(r['res'][d]))]
            pick = rng.choice(len(pool), size=N_CHECK, replace=False)
            by_run = {r['job']['drug_run']: r['res'][d] for r in results if d in r['res']}
            for k in pick:
                drug_run, i = pool[k]
                row = by_run[drug_run].iloc[i]
                drug = pickle.load(open(conf.CS_IN_DRUG_DIR / drug_run / f'{row["sid"]}.pkl', 'rb'))
                drug = drug.assign(**{ID: drug[ID].astype(str)})
                drug = drug[drug[ID].isin(set(dis[ID]))][COLS].reset_index(drop=True)
                ref, p = bin_chen_connectivity(dis, drug, id_col=ID, n_iterations=0)
                rows.append({'disease': d, 'route': route, 'drug_run_id': drug_run, 'signature_id': row['sid'],
                             'cs_task1': row['connectivity_score'], 'cs_bin_chen_connectivity': ref,
                             'abs_diff': abs(ref - row['connectivity_score']), 'tied_drug_values_in_mask': row['tied_mask'],
                             'p_value_is_nan': bool(np.isnan(p))})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ stage cs

def stage_cs():
    os.makedirs(OUT_DIR, exist_ok=True)
    print('[A1] gene masks', flush=True)
    masks, audit = gene_masks()
    print(audit.to_string(index=False), flush=True)
    audit.to_csv(OUT_DIR / 'task1_mith_sig_gene_mask_audit.tsv', sep='\t', index=False)
    for _, r in audit.iterrows():
        assert r['n_mith_up'] > 0 and r['n_mith_down'] > 0, r['disease']
        assert r['n_in_mithril'] == EXPECTED_MASK[r['disease']], (r['disease'], r['n_in_mithril'])
    CHECKS.append(('gene-mask sizes equal the expected counts (7 diseases); up and down non-empty', 0.0, True))

    sign = []
    for d, m in masks.items():
        v = m[UOM].to_numpy(float)
        up, dn = np.where(v > 0)[0], np.where(v < 0)[0]
        r_rev = rges_positions(drug_positions(-v)[up], drug_positions(-v)[dn], len(v))
        r_same = rges_positions(drug_positions(v)[up], drug_positions(v)[dn], len(v))
        sign.append(r_rev < 0 < r_same)
        print(f'      {d}: RGES(negated disease) = {r_rev:+.4f}, RGES(disease) = {r_same:+.4f}', flush=True)
    CHECKS.append(('sign: negated masked disease as drug gives RGES < 0, the disease itself > 0', 0.0, all(sign)))
    assert all(sign)

    dis_full = {d: mith_signature(d) for d in DISEASES}
    print('[A2] reference mith runs', flush=True)
    refs = reference_runs()
    jobs = make_jobs(refs)
    print(f'      reference runs {len(refs)}; drug inputs {len(jobs)}; rows x diseases '
          f'{sum(len(j["ids"]) * len(j["diseases"]) for j in jobs)}', flush=True)

    print(f'[A3] scoring on {N_WORKERS} workers', flush=True)
    t0 = time.time()
    results = Parallel(n_jobs=N_WORKERS, verbose=5)(delayed(score_job)(j, dis_full, masks) for j in jobs)
    print(f'      scored in {time.time() - t0:.0f} s; drug files with another gene order: '
          f'{sum(r["n_reorder"] for r in results)}', flush=True)

    print('[A4] checks', flush=True)
    ref_by = {(r['disease'], r['drug_run']): r for r in refs}
    diffs, off = [], []
    for r in results:
        for d, df in r['res'].items():
            ref = ref_by[(d, r['job']['drug_run'])]
            x = np.abs(df['cs_unmasked'].to_numpy() - ref['stored'])
            diffs.append(x)
            off += [(d, r['job']['drug_run'], df['sid'].iloc[i], df['cs_unmasked'].iloc[i], ref['stored'][i])
                    for i in np.where(x > CHECK_TOL)[0]]
    diffs = np.concatenate(diffs)
    worst_known = float(diffs.max())
    ties = tie_audit(off, dis_full)
    ties.to_csv(OUT_DIR / 'task1_mith_sig_known_answer_tie_rows.tsv', sep='\t', index=False, float_format='%.17g')
    explained = bool(ties['tie_block_mixes_disease_classes'].all()) if len(ties) else True
    lib_ok = float(ties['abs_diff_library_vs_stored'].max()) if len(ties) else 0.0
    CHECKS.append((f'known answer: unmasked scores vs stored mith runs, all {len(diffs)} rows of the 504 runs, max |diff| '
                   '(reported)', worst_known, True))
    CHECKS.append((f'known answer: rows above tolerance ({len(off)}) all have a block of tied drug values spanning '
                   'disease up / down / unchanged nodes (rank order within ties not fixed by the stored runs)',
                   float(len(off)), explained))
    CHECKS.append(('known answer: rows above tolerance rescored with bin_chen_connectivity (n_iterations=0) on the '
                   'full vectors vs stored, max |diff| (reported)', lib_ok, True))
    print(f'      unmasked vs stored mith: max |diff| {worst_known:.2e} over {len(diffs)} rows; {len(off)} above '
          f'{CHECK_TOL:g}, all with class-mixing ties: {explained}; library vs stored on them {lib_ok:.2e}', flush=True)
    chk = independent_check(results, masks)
    chk.to_csv(OUT_DIR / 'task1_mith_sig_checks.tsv', sep='\t', index=False, float_format='%.17g')
    nt = chk[~chk['tied_drug_values_in_mask']]
    worst_ind = float(nt['abs_diff'].max())
    CHECKS.append((f'independent: bin_chen_connectivity(n_iterations=0) on the {len(nt)} of {len(chk)} sampled '
                   f'rows without tied drug values in the mask, max |diff|', worst_ind, worst_ind <= CHECK_TOL))
    CHECKS.append((f'independent: bin_chen_connectivity(n_iterations=0) on all {len(chk)} sampled rows, max |diff| '
                   '(reported)', float(chk['abs_diff'].max()), True))
    CHECKS.append(('independent: p-value NaN with n_iterations = 0', 0.0, bool(chk['p_value_is_nan'].all())))
    print(f'      independent recomputation: max |diff| {worst_ind:.2e} on {len(nt)} non-tied rows '
          f'(all rows: {chk["abs_diff"].max():.2e})', flush=True)
    write_checks()
    if not all(c[2] for c in CHECKS):
        raise SystemExit('a check failed: nothing written')

    print('[A5] writing CS runs', flush=True)
    log = pd.read_csv(conf.cs_log_filename, sep='\t', dtype=str)
    log = log[log['disease_run_id'].str.endswith(TAG, na=False)]
    nm = audit.set_index('disease')
    used, n_reused, worst_reused = [], 0, 0.0
    for r in results:
        drug_run = r['job']['drug_run']
        for d, df in r['res'].items():
            drun = d + TAG
            ref = ref_by[(d, drug_run)]
            prev = log[(log['disease_run_id'] == drun) & (log['drug_run_id'] == drug_run)]
            if len(prev):
                # a run already logged by this script: reused after checking it equals the scores computed now
                rid = prev.iloc[-1]['cs_run_id']
                old, _, _ = load_cs_run(disease=drun, landmark_disease=False, selected_cs_run_id=rid, verbose=False)
                assert old[ref['id_col']].astype(str).tolist() == df['sid'].tolist(), rid
                worst_reused = max(worst_reused, float(np.abs(old['connectivity_score'].to_numpy()
                                                              - df['connectivity_score'].to_numpy()).max()))
                n_reused += 1
                used.append({'disease': d, 'disease_run_id': drun, 'config': CONFIG,
                             'cell_line': 'all' if drug_run == 'all' else drug_run[:-3], 'drug_run_id': drug_run,
                             'cs_run_id': rid, 'n_rows': len(old), 'ref_mith_cs_run_id': ref['ref_cs_run_id']})
                continue
            fdir = DIS_IN / drun
            fdir.mkdir(parents=True, exist_ok=True)
            fsig = fdir / f'{drun}_mith3_signature.csv'
            if not fsig.exists():
                masks[d].to_csv(fsig, sep='\t', index=False)
            cs_out = conf.CS_DIR / 'output' / drun
            cs_out.mkdir(parents=True, exist_ok=True)
            path, rid = conf.make_cs_filename(1, 0, 0, CS_METHOD, cs_out=cs_out)
            id_col = ref['id_col']
            o = pd.DataFrame({'disease': drun, id_col: df['sid']})
            o['connectivity_score'] = df['connectivity_score'].to_numpy()
            o['cs_p_value'] = np.nan
            for c in OUT_STATS[1:]:
                o[c] = df[c].to_numpy()
            if id_col == 'LINCS_id':
                o = add_pert_id_to_cs(conf.lincs_metadata_path, o)
            o.to_csv(path, sep='\t', index=False)
            n_mask = int(nm.loc[d, 'n_in_mithril'])
            now = datetime.now()
            append_run_metadata(conf.cs_log_filename, {
                'cs_run_id': rid, 'timestamp': now.strftime('%Y-%m-%d %H:%M:%S'), 'hostname': socket.gethostname(),
                'disease_run_id': drun, 'drug_run_id': drug_run, 'mith': 1, 'cs_on_LM': 0, 'CS_ON_PATHWAYS': 0,
                'drug_collapsed_before_cs': int(drug_run == 'all'), 'rank_on': 'magnitude',
                'drug_id_col': ID, 'disease_id_col': ID, 'drug_value_col': UOM, 'drug_pval_col': PCOL,
                'disease_value_col': UOM, 'disease_pval_col': PCOL, 'n_drugs_total': len(df),
                'n_results_rows': len(o), 'n_disease_genes_before_common': n_mask,
                'n_drug_genes_before_common': int(nm.loc[d, 'n_mithril_nodes']),
                'n_disease_genes_after_second_lm': None, 'n_drug_genes_after_second_lm': None,
                'n_disease_genes_after_common': n_mask, 'n_drug_genes_after_common': n_mask,
                'n_jobs': N_WORKERS, 'elapsed_sec_total': r['elapsed'],
                'drug_input_dir': str(conf.CS_IN_DRUG_DIR / drug_run), 'disease_input_dir': str(fdir),
                'output_file': str(path), 'CS_METHOD': CS_METHOD})
            used.append({'disease': d, 'disease_run_id': drun, 'config': CONFIG,
                         'cell_line': 'all' if drug_run == 'all' else drug_run[:-3], 'drug_run_id': drug_run,
                         'cs_run_id': rid, 'n_rows': len(o), 'ref_mith_cs_run_id': ref['ref_cs_run_id']})
    CHECKS.append((f'runs already logged by this script ({n_reused}): stored scores vs scores computed now',
                   worst_reused, worst_reused <= CHECK_TOL))
    write_checks()
    assert worst_reused <= CHECK_TOL, worst_reused
    pd.DataFrame(used).to_csv(OUT_DIR / 'task1_mith_sig_cs_runs_used.tsv', sep='\t', index=False)
    print(f'      {len(used) - n_reused} runs written, {n_reused} reused', flush=True)


def write_checks():
    p = OUT_DIR / 'task1_mith_sig_check_summary.tsv'
    old = pd.read_csv(p, sep='\t') if p.exists() else pd.DataFrame(columns=['check', 'max_abs_difference', 'pass'])
    new = pd.DataFrame(CHECKS, columns=['check', 'max_abs_difference', 'pass'])
    old = old[~old['check'].isin(new['check'])]
    pd.concat([old, new], ignore_index=True).to_csv(p, sep='\t', index=False, float_format='%.3g')


# ------------------------------------------------------------------ stage per_drug

def used_runs():
    u = pd.read_csv(OUT_DIR / 'task1_mith_sig_cs_runs_used.tsv', sep='\t', dtype={'n_rows': int})
    assert len(u) == 72 * len(DISEASES) and u.groupby('disease').size().eq(72).all(), len(u)
    return u


def instances(u, d):
    parts = []
    for _, r in u[(u['disease'] == d) & (u['drug_run_id'] != 'all')].iterrows():
        df, _, rid = load_cs_run(disease=d + TAG, landmark_disease=False, selected_cs_run_id=r['cs_run_id'],
                                 verbose=False)
        assert rid == r['cs_run_id'] and len(df) == r['n_rows'], rid
        parts.append(df[['LINCS_id', 'connectivity_score', 'cs_p_value']].assign(cell_line=r['cell_line']))
    inst = pd.concat(parts, ignore_index=True)
    assert inst['cell_line'].nunique() == 71
    return inst


def append_case_rows(path, new):
    existing = pd.read_csv(path, sep='\t')
    kept = existing[existing['config'] != CONFIG].reset_index(drop=True)
    pd.concat([kept, new[existing.columns]], ignore_index=True).to_csv(path, sep='\t', index=False)
    back = pd.read_csv(path, sep='\t')
    pd.testing.assert_frame_equal(back.iloc[:len(kept)].reset_index(drop=True), kept, check_exact=False,
                                  rtol=1e-12, atol=1e-15, check_dtype=False)
    print(f'Updated {path.name}: {len(kept)} rows kept (checked unchanged), {len(new)} {CONFIG} rows written',
          flush=True)


def stage_per_drug():
    from validations.chembl.wsRGES_IC50_correlations import CANCERS
    from validations.chembl.wsRGES_tcga_corrected_offsets import collapse, COLS as PD_COLS
    from validations.chembl.step7a_append_pwfilt_and_topline_per_drug import (
        topline_collapses, append_new_blocks, median_cutoff)
    from validations.chembl.step7b_tcga_tsr_runs_and_per_drug import tsr_rows
    from loader import cor_weights_for_disease
    from case_study import per_drug_scores as pds
    assert conf.srges_diff_mode == 'corrected', conf.srges_diff_mode
    B = conf.BINCHEN_VALIDATION_OUT_DIR
    u = used_runs()
    md = read_lincs_metadata(dtype={'id': str})[['id', 'pert_id', 'pert_iname', 'cell_id', 'pert_dose', 'pert_time']]

    wt = pd.read_csv(B / 'tcga_cell_line_weights.tsv', sep='\t')
    top_df = pd.read_csv(B / 'tcga_top_cell_lines.tsv', sep='\t')
    cutoff = median_cutoff(top_df)
    wt_luma = pd.read_csv(B / 'tcga_brca_lumA_cell_line_weights.tsv', sep='\t')
    tcga_new, luma_new = [], []
    for cancer in TCGA:
        if cancer == 'BRCA_LumA':
            w = dict(zip(wt_luma['lincs_cell_id'], wt_luma['cor']))
            w_chen, line = cor_weights_for_disease('BRCA'), 'MCF7'
            top = set(wt_luma.loc[wt_luma['cor'] > cutoff, 'lincs_cell_id'])
        else:
            w = dict(zip(wt.loc[wt.cancer == cancer, 'lincs_cell_id'], wt.loc[wt.cancer == cancer, 'cor']))
            w_chen, line = cor_weights_for_disease(cancer), CANCERS[cancer]
            top = set(top_df.loc[(top_df['cancer'] == cancer) & (top_df['cutoff'] == 'median'), 'lincs_cell_id'].dropna())
        inst = instances(u, cancer)
        t = pd.concat([collapse(inst, md, line, w, w_chen, 'corrected'), topline_collapses(inst, md, w, top)],
                      ignore_index=True)
        ts = u[(u['disease'] == cancer) & (u['drug_run_id'] == 'all')].iloc[0]
        t = pd.concat([t, tsr_rows(cancer + TAG, ts['cs_run_id'], int(ts['n_rows']), md)], ignore_index=True)
        t = t.assign(cancer=cancer, config=CONFIG)[PD_COLS]
        print(f'  {cancer} {CONFIG}: ' + ', '.join(f'{c} {n}' for c, n in t.groupby('collapse').size().items()),
              flush=True)
        (luma_new if cancer == 'BRCA_LumA' else tcga_new).append(t)
    append_new_blocks(B / 'tcga_wsRGES_per_drug_corrected.tsv', pd.concat(tcga_new, ignore_index=True))
    append_new_blocks(B / 'brca_lumA_wsRGES_per_drug_corrected.tsv', pd.concat(luma_new, ignore_index=True))

    for s in CASE_SLUGS:
        P = conf.case_study_paths(s)
        w = pd.read_csv(P.oout_dir / f'{s}_cell_line_weights.tsv', sep='\t')
        weights = dict(zip(w['lincs_cell_id'], w['cor']))
        t = pd.read_csv(P.oout_dir / f'{s}_top_cell_lines.tsv', sep='\t')
        top = {cut: g['lincs_cell_id'].dropna().tolist() for cut, g in t.groupby('cutoff', sort=False)}
        top = {cut: lines for cut, lines in top.items() if lines}
        r = pds.collapse(instances(u, s), md, weights, top)
        r.insert(0, 'config', CONFIG)
        print(f'  {s} {CONFIG}: ' + ', '.join(f'{c} {n}' for c, n in r.groupby('collapse').size().items()), flush=True)
        append_case_rows(P.oout_dir / f'{s}_srges_per_drug.tsv', r)


# ------------------------------------------------------------------ stage step3

STEP3_FILES = {  # step3 output -> task1 companion name
    'step3_mithril_model_selection.tsv': 'task1_mith_sig_step3_model_selection.tsv',
    'step3_per_disease_metrics.tsv': 'task1_mith_sig_step3_per_disease_metrics.tsv',
    'step3_positives_and_pool.tsv': 'task1_mith_sig_step3_positives_and_pool.tsv',
    'step3_positive_percentiles.tsv': 'task1_mith_sig_step3_positive_percentiles.tsv',
    'selected_mithril_model.tsv': 'task1_mith_sig_step3_selected_model.tsv',
    'step3_checks.tsv': 'task1_mith_sig_step3_checks.tsv',
}


def step3_module(u, summaries, reps):
    """step3 benchmark module with mith_sig added: its CS runs are read from the '<slug>_mithsig' runs."""
    s3 = _module(Path(__file__).resolve().parent / 'step3_case_study_random_negatives_benchmark.py', 'step3_task1')
    pf, kd = s3.pf, s3.kd
    s3.REPRESENTATIONS = {r: v for r, v in {**s3.REPRESENTATIONS, CONFIG: (1, 0, 0)}.items() if r in reps}
    s3.COMPLEXITY['rep'][CONFIG] = 0
    s3.SUMMARIES = summaries
    s3.COMPLEXITY['summary'].setdefault('best_all', 1)

    def tsr_rankings(slug):
        out, raw = {}, {}
        for rep, (m, lm, pw) in s3.REPRESENTATIONS.items():
            dis = slug + TAG if rep == CONFIG else slug
            df, _, run_id = load_cs_run(disease=dis, landmark_disease=False, drug_run_id='all', mith=m, cs_on_LM=lm,
                                        CS_ON_PATHWAYS=pw, CS_METHOD='bin_chen', verbose=False)
            dt = df['pert_id'].astype(str).map(kd.split_pert_id)
            df = df.assign(drug=dt.str[0], tp=dt.str[1])
            df = df[df['tp'] == '6h_24h'].reset_index(drop=True)
            df['drug_key'] = kd.key(df['drug'])
            raw[rep] = (df, run_id)
            out[(rep, 'none')] = s3.to_ranking(df['drug_key'].values, df['drug'].values, df['connectivity_score'].values)
        return out, raw

    def instance_rankings(cc):
        md, weights, top, used = pf.load_inputs(cc)
        top = {'median': top['median']}
        slug = cc.P.slug
        mine = u[(u['disease'] == slug) & (u['drug_run_id'] != 'all')][['config', 'cell_line', 'cs_run_id', 'n_rows']]
        out, runs = {}, []
        for rep in s3.REPRESENTATIONS:
            if rep == CONFIG:
                inst, st = pf.load_instances(slug + TAG, mine, rep)
            else:
                inst, st = pf.load_instances(slug, used, rep)
            runs.append(st)
            t = pf.instance_table(inst, md, weights, top, None, None)
            for summ, coll in s3.SUMMARIES.items():
                if coll is None:
                    continue
                d = t[t['collapse'] == coll]
                out[(rep, summ, 'none')] = s3.to_ranking(kd.key(d['pert_iname']), d['pert_iname'].values, d['score'].values)
        return out, pd.concat(runs, ignore_index=True)

    orig_repro = s3.reproduction_check

    def reproduction_check(slug, rk):
        rows = orig_repro(slug, {k: v for k, v in rk.items() if k[1] != 'best_all'})
        sp = pd.read_csv(conf.case_study_paths(slug).oout_dir / f'{slug}_srges_per_drug.tsv', sep='\t')
        for (rep, summ, f), r in rk.items():
            if summ != 'best_all':
                continue
            d = sp[(sp['config'] == rep) & (sp['collapse'] == 'best')]
            sref = s3.to_ranking(kd.key(d['pert_iname']), d['pert_iname'].values, d['score'].values).set_index('drug_key')['score']
            j = r.set_index('drug_key')['score'].to_frame('a').join(sref.rename('b'), how='outer')
            v = float((j['a'] - j['b']).abs().max())
            rows.append({'check': f'reproduction {slug} {rep}_best_all vs srges_per_drug best', 'value': v,
                         'pass': v < 1e-9 and not j.isna().any().any()})
        return rows

    s3.tsr_rankings, s3.instance_rankings, s3.reproduction_check = tsr_rankings, instance_rankings, reproduction_check
    return s3


def run_step3(s3):
    with tempfile.TemporaryDirectory() as tmp:
        s3.OUT_DIR = Path(tmp)
        s3.IMG_DIR = Path(tmp)
        s3.main()
        return {f.name: pd.read_csv(f, sep='\t') for f in Path(tmp).glob('*.tsv')}, \
            {f.name: f.read_bytes() for f in Path(tmp).glob('*.png')}


def stage_step3():
    u = used_runs()
    base = {'TSR': None, 'sRGES': 'sRGES_unweighted', 'wsRGES': 'sRGES_weighted',
            'topline_sRGES': 'sRGES_unweighted_top_median', 'topline_wsRGES': 'sRGES_weighted_top_median'}
    s3 = step3_module(u, base, ['mith', 'mith_LM', 'mith_pw', CONFIG])
    tabs, pngs = run_step3(s3)
    for src, dst in STEP3_FILES.items():
        tabs[src].to_csv(OUT_DIR / dst, sep='\t', index=False, float_format='%.6g')
    os.makedirs(IMG_DIR, exist_ok=True)
    for name, data in pngs.items():
        (IMG_DIR / name.replace('step3_', 'task1_mith_sig_step3_')).write_bytes(data)

    # stored exact rows of mith, mith_LM, mith_pw are reproduced
    key = ['universe', 'representation', 'summary', 'pfilter', 'scheme', 'disease']
    old = pd.read_csv(OUT_DIR / 'step3_per_disease_metrics.tsv', sep='\t')
    new = tabs['step3_per_disease_metrics.tsv']
    o = old[old['scheme'] == 'exact'].set_index(key).sort_index()
    n = new[(new['scheme'] == 'exact') & (new['representation'] != CONFIG)].set_index(key).sort_index()
    met = [c for c in o.columns if c in n.columns and pd.api.types.is_numeric_dtype(o[c]) and not c.endswith(('_lo', '_hi'))]
    assert o.index.equals(n.index), 'variant rows differ from the stored step3 table'
    v = float(np.nanmax(np.abs(o[met].to_numpy(float) - n[met].to_numpy(float))))
    CHECKS.append(('step3 companion: exact per-disease metrics of mith, mith_LM, mith_pw vs stored step3_per_disease_metrics.tsv',
                   v, v < 1e-5))
    ch = tabs['step3_checks.tsv']
    CHECKS.append(('step3 companion: all step3 known-answer and reproduction checks pass', 0.0, bool(ch['pass'].all())))

    s3b = step3_module(u, {'TSR': None, 'sRGES': 'sRGES_unweighted', 'best_all': 'best'}, ['mith', CONFIG])
    tabs_b, _ = run_step3(s3b)
    sel = tabs_b['step3_mithril_model_selection.tsv']
    dis = tabs_b['step3_per_disease_metrics.tsv']
    sel[sel['summary'] == 'best_all'].to_csv(OUT_DIR / 'task1_mith_sig_step3_best_all_model_selection.tsv',
                                             sep='\t', index=False, float_format='%.6g')
    dis[dis['summary'] == 'best_all'].to_csv(OUT_DIR / 'task1_mith_sig_step3_best_all_per_disease_metrics.tsv',
                                             sep='\t', index=False, float_format='%.6g')
    CHECKS.append(('step3 best_all run: all known-answer and reproduction checks pass', 0.0,
                   bool(tabs_b['step3_checks.tsv']['pass'].all())))
    write_checks()
    assert all(c[2] for c in CHECKS), CHECKS


# ------------------------------------------------------------------ stage inventory

def stage_inventory():
    """Append the mith_sig runs to conf.OOUT_DIR/cs_runs_inventory.tsv (configuration 'mith_sig', panel =
    disease); every existing row is checked unchanged."""
    path = conf.OOUT_DIR / 'cs_runs_inventory.tsv'
    inv = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    log = pd.read_csv(conf.cs_log_filename, sep='\t', dtype=str)
    # a run id is unique within one disease folder only: rows are keyed by (cs_run_id, disease_run_id)
    log = log[log['disease_run_id'].str.endswith(TAG, na=False)]
    assert not log.duplicated(['cs_run_id', 'disease_run_id']).any()
    log = log.set_index(['cs_run_id', 'disease_run_id'])
    u = used_runs()
    rows = []
    for _, r in u.iterrows():
        g = log.loc[(r['cs_run_id'], r['disease_run_id'])]
        rows.append({'panel': r['disease'], 'route': 'TSR' if r['drug_run_id'] == 'all' else 'per-cell-line',
                     'configuration': CONFIG, 'cell_line': r['drug_run_id'], 'cs_run_id': r['cs_run_id'],
                     'n_instances': g['n_results_rows'], 'n_disease_genes': g['n_disease_genes_after_common'],
                     'n_drug_genes': g['n_drug_genes_after_common'], 'CS_METHOD': g['CS_METHOD']})
    kept = inv[inv['configuration'] != CONFIG].reset_index(drop=True)
    pd.concat([kept, pd.DataFrame(rows)[inv.columns]], ignore_index=True).to_csv(path, sep='\t', index=False)
    back = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    pd.testing.assert_frame_equal(back.iloc[:len(kept)].reset_index(drop=True), kept)
    print(f'Updated {path.name}: {len(kept)} rows kept (checked unchanged), {len(rows)} {CONFIG} rows', flush=True)


if __name__ == '__main__':
    if 'cs' in STAGES:
        stage_cs()
    if 'per_drug' in STAGES:
        stage_per_drug()
    if 'step3' in STAGES:
        stage_step3()
    if 'inventory' in STAGES:
        stage_inventory()
    write_checks()

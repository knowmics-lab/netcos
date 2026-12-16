"""
Re-run the logged per-instance connectivity-score runs used by the TCGA IC50 validation and by
the case-study / random-negatives benchmark with the current scoring code, and compare the new
scores with the stored ones.

Design
------
- Target runs: every (disease_run_id, cs_run_id) pair listed in the run tables of RUN_TABLES whose
  cs_run_id predates CS_KS_CUTOFF, the date from which connectivity_score.rank_genes returns the
  KS positions 1..r of Lamb 2006 / Chen 2017 (compute_KS pairs them with j = 1..s).
- Re-run: conf.cs_batch.run_cs_batch_for_conf with the parameters of the run's own registry row
  (mith, cs_on_LM, CS_ON_PATHWAYS, drug_collapsed, CS_METHOD) and the run's own
  drug_input_dir / disease_input_dir, so the inputs are those of the stored run and no conf
  switch is consulted. n_iterations = 0: the RGES is computed, the Monte Carlo null is not, and
  cs_p_value is written empty.
- Each re-run is a new run: it writes its own output file and its own row in conf.cs_log_filename.
  The stored runs are left in place.
- Idempotent: a target whose (disease_run_id, drug_run_id, mith, cs_on_LM, CS_ON_PATHWAYS,
  CS_METHOD, drug_collapsed) key already has a run at or after CS_KS_CUTOFF is skipped.
- Comparison: per target, the Spearman correlation between the stored and the new per-instance
  scores, the fraction of instances whose score differs by more than DIFF_TOL, and the maximum
  and median absolute difference.

Inputs
------
- conf.cs_log_filename: the run registry, for the parameters and the input directories of every
  target run and for the skip check.
- The run tables of RUN_TABLES (columns cancer or disease, config, cell_line, cs_run_id).
- Connectivity-score inputs under conf.CS_DIR/input, as recorded in the registry.

Outputs
-------
- conf.CS_DIR/output/<disease_run_id>/<new cs_run_id>.tsv: one new run per target.
- conf.LOGS_DIR/cs_runs.tsv: one appended row per new run.
- conf.LOGS_DIR/cs_runs_ks1_remap.tsv: one row per target, with the stored and the new cs_run_id,
  the run parameters and the comparison of the two score vectors.

Usage
-----
    cd src && PYTHONPATH=. python rerun_logged_cs_runs.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '1'

import time
from pathlib import Path
from datetime import datetime

import numpy as np
import pandas as pd
from scipy import stats

import conf
from cs_batch import run_cs_batch_for_conf
from loader import load_cs_run

STAGES = ['rerun', 'compare']

CS_KS_CUTOFF = pd.Timestamp('2026-11-18 09:27:36')
RUN_TABLES = [
    conf.BINCHEN_VALIDATION_OUT_DIR / 'tcga_wsRGES_cs_runs_used.tsv',
    (conf.OOUT_DIR / 'validations' / 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
     / 'step3_cs_runs_used.tsv'),
    (conf.OOUT_DIR / 'validations' / 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
     / 'step3_deg_cs_runs_used.tsv'),
]
KEY = ['disease_run_id', 'drug_run_id', 'mith', 'cs_on_LM', 'CS_ON_PATHWAYS', 'CS_METHOD',
       'drug_collapsed_before_cs']
N_JOBS = 24
DIFF_TOL = 1e-12
REMAP = conf.LOGS_DIR / 'cs_runs_ks1_remap.tsv'


def read_log():
    log = pd.read_csv(conf.cs_log_filename, sep='\t', dtype=str)
    log['ts'] = pd.to_datetime(log['cs_run_id'].str.slice(0, 16), format='%d_%m_%Y_%H_%M',
                               errors='coerce')
    return log


def targets(log):
    """The (disease_run_id, cs_run_id) pairs of RUN_TABLES that predate CS_KS_CUTOFF."""
    pairs = []
    for path in RUN_TABLES:
        t = pd.read_csv(path, sep='\t')
        dis = 'disease' if 'disease' in t.columns else 'cancer'
        pairs.append(t[[dis, 'cs_run_id']].rename(columns={dis: 'disease_run_id'}))
    pairs = pd.concat(pairs, ignore_index=True).drop_duplicates()
    rows = log.merge(pairs, on=['disease_run_id', 'cs_run_id'], how='inner')
    assert len(rows) == len(pairs), f'{len(pairs) - len(rows)} listed runs are not in the registry'
    return rows[rows['ts'] < CS_KS_CUTOFF].reset_index(drop=True)


def already_done(log, row):
    """True when a run with the same key exists at or after CS_KS_CUTOFF."""
    m = log['ts'] >= CS_KS_CUTOFF
    for k in KEY:
        m &= log[k].astype(str) == str(row[k])
    return log[m]


def split_run_name(name, suffix='_LM'):
    """('A375_LM') -> ('A375', True); ('all') -> ('all', False)."""
    name = str(name)
    return (name[:-len(suffix)], True) if name.endswith(suffix) else (name, False)


def signature_source(row):
    """The disease-signature source of a run and the directory of the 'tsr' source, as
    (source, tsr_dir): the source whose file exists for the run's disease. (None, None) for
    MITHrIL runs, whose signature does not depend on the source."""
    if int(row['mith']):
        return None, None
    d, dis = Path(row['disease_input_dir']), row['disease_run_id']
    for name, source in ((f'{dis}_signature_gene_id.txt', 'other'),
                         (f'{dis}_signature_gene_id.csv', 'cs_in')):
        if (d / name).exists():
            return source, None
    tsr_dir = conf.TSR_OUT / 'disease_signature' / dis
    if (tsr_dir / f'{dis}_signature_gene_id.csv').exists():
        return 'tsr', tsr_dir
    raise FileNotFoundError(f'no DEG signature for {dis} in {d} nor in {tsr_dir}')


def rerun_one(row):
    cell_line, landmark_drug = split_run_name(row['drug_run_id'])
    disease, landmark_disease = split_run_name(row['disease_run_id'])
    n_rows = int(row['n_results_rows'])
    source, tsr_dir = signature_source(row)
    meta = run_cs_batch_for_conf(
        cell_line=cell_line,
        landmark_drug=landmark_drug,
        landmark_disease=landmark_disease,
        DISEASE=disease,
        CS_METHOD=row['CS_METHOD'],
        cs_mith=int(row['mith']),
        cs_on_LM=int(row['cs_on_LM']),
        CS_ON_PATHWAYS=str(row['CS_ON_PATHWAYS']).lower() in ('1', 'true'),
        drug_collapsed=str(row['drug_collapsed_before_cs']).lower() in ('1', 'true'),
        cs_batch_threads=max(1, min(N_JOBS, n_rows // 2)),
        CS_IN_DRUG=Path(row['drug_input_dir']),
        CS_IN_DISEASE=Path(row['disease_input_dir']),
        disease_signature_source=source,
        disease_signature_tsr_dir=tsr_dir,
        n_iterations=0,
    )
    assert int(meta['n_results_rows']) == n_rows, (meta['cs_run_id'], meta['n_results_rows'], n_rows)
    return meta


def compare_one(disease_run_id, old_id, new_id):
    """Spearman, differing fraction and absolute differences between the two score vectors."""
    old, _, rid_o = load_cs_run(disease=disease_run_id, landmark_disease=False,
                                selected_cs_run_id=old_id, verbose=False)
    new, _, rid_n = load_cs_run(disease=disease_run_id, landmark_disease=False,
                                selected_cs_run_id=new_id, verbose=False)
    assert rid_o == old_id and rid_n == new_id
    idc = 'LINCS_id' if 'LINCS_id' in old.columns else 'pert_id'
    m = old[[idc, 'connectivity_score']].merge(new[[idc, 'connectivity_score']], on=idc,
                                               suffixes=('_old', '_new'))
    if not (len(m) == len(old) == len(new)):
        return {'status': f'instance mismatch: {len(old)} old, {len(new)} new, {len(m)} shared',
                'n_instances': len(m)}
    d = (m['connectivity_score_old'] - m['connectivity_score_new']).abs()
    return {
        'status': 'ok',
        'n_instances': len(m),
        'spearman_old_new': float(stats.spearmanr(m['connectivity_score_old'],
                                                  m['connectivity_score_new']).statistic),
        'frac_differing': float((d > DIFF_TOL).mean()),
        'max_abs_diff': float(d.max()),
        'median_abs_diff': float(d.median()),
    }


def stage_rerun():
    log = read_log()
    todo = targets(log)
    print(f'{len(todo)} target runs predating {CS_KS_CUTOFF:%d/%m/%Y}', flush=True)
    done = []
    t0 = time.time()
    for i, row in todo.iterrows():
        log = read_log()
        prev = already_done(log, row)
        if len(prev):
            new_id = prev.sort_values('ts')['cs_run_id'].iloc[-1]
            print(f'[{i + 1}/{len(todo)}] {row.disease_run_id} {row.drug_run_id}: already re-run '
                  f'({new_id}), skipped', flush=True)
        else:
            meta = rerun_one(row)
            new_id = meta['cs_run_id']
            print(f'[{i + 1}/{len(todo)}] {row.disease_run_id} {row.drug_run_id} -> {new_id} '
                  f'({row.n_results_rows} rows, {time.time() - t0:.0f} s elapsed)', flush=True)
        done.append({'disease_run_id': row.disease_run_id, 'old_cs_run_id': row.cs_run_id,
                     'new_cs_run_id': new_id, 'drug_run_id': row.drug_run_id, 'mith': row.mith,
                     'cs_on_LM': row.cs_on_LM, 'CS_ON_PATHWAYS': row.CS_ON_PATHWAYS,
                     'n_results_rows': row.n_results_rows})
    out = pd.DataFrame(done)
    out.to_csv(REMAP, sep='\t', index=False)
    print(f'\n{len(out)} runs re-run in {time.time() - t0:.0f} s -> {REMAP.name}', flush=True)
    return out


COMPARE_COLS = ['status', 'n_instances', 'spearman_old_new', 'frac_differing', 'max_abs_diff',
                'median_abs_diff']


def stage_compare():
    out = pd.read_csv(REMAP, sep='\t').drop(columns=COMPARE_COLS, errors='ignore')
    rows = []
    for _, r in out.iterrows():
        rows.append(compare_one(r.disease_run_id, r.old_cs_run_id, r.new_cs_run_id))
    res = pd.concat([out.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
    res.to_csv(REMAP, sep='\t', index=False, float_format='%.6g')
    bad = res[res['status'] != 'ok']
    if len(bad):
        print(f'\n{len(bad)} targets not compared:', flush=True)
        print(bad[['disease_run_id', 'drug_run_id', 'new_cs_run_id', 'status']].to_string(),
              flush=True)
    res = res[res['status'] == 'ok']
    summ = res.groupby(['disease_run_id']).agg(
        runs=('new_cs_run_id', 'size'), instances=('n_instances', 'sum'),
        min_spearman=('spearman_old_new', 'min'), max_frac_differing=('frac_differing', 'max'),
        max_abs_diff=('max_abs_diff', 'max'), median_abs_diff=('median_abs_diff', 'median'))
    print(summ.to_string(), flush=True)
    return res


def main():
    print(f'[{datetime.now():%d/%m %H:%M:%S}] stages: {STAGES}', flush=True)
    stage_rerun()
    stage_compare()


if __name__ == '__main__':
    main()

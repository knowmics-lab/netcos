#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
MITHrIL propagation of the TCGA-BRCA Luminal A disease signature
('BRCA_LumA') and its per-instance connectivity scores against the LINCS
drug instances of every cell line.

Design
------
- Stage 'mithril': MITHrIL 3 on conf.MITH_IN_DISEASE/BRCA_LumA_signature_gene_id.mi
  with the command of step2_disease_run_MITHrIL.run_mithril (Reactome,
  customised pathway matrix, seed 1234, fast-cpu factories), MITH_THREADS
  threads, logged in conf.LOGS_DIR/mithril_disease_runs.tsv. The gene-level
  perturbations are converted with step3_mith_out_to_cs_in_disease
  (BRCA_LumA_mith3_signature.csv) and the pathway table with
  step2b_7b_drug_and_disease_mith_out_to_cs_in.convert_one_file
  (BRCA_LumA_mith3_pathways.tsv, logged in conf.LOGS_DIR/BRCA_LumA_step2b_7b_runs.tsv).
  Skipped when the MITHrIL outputs exist.
- Stage 'mithril_check': MITHrIL with the same command on the bulk BRCA
  input conf.MITH_IN_DISEASE/BRCA_signature_gene_id.mi (Chen 2017 BRCA
  signature), written to a temporary directory and logged as
  'BRCA_mithril_check'; its gene-level CS input (mith_to_cs_in) and pathway
  corrected accumulators are compared with the stored BRCA outputs
  (reproduction: max |difference|). The rerun is skipped when the checks
  table already holds its result and MITH_CHECK_RERUN is False. Stored bulk
  BRCA vs BRCA_LumA outputs: Spearman correlation, median, fraction of nodes
  with perturbation > 0, fraction of nodes (all, and among those > 0) with
  |perturbation| <= NEAR_ZERO; input genes
  up / down of both signatures and the Spearman correlation of the log2 fold
  changes of their shared genes.
- Stage 'cs': one cs_batch.run_cs_batch_for_conf run per (configuration,
  LINCS cell line), as run_cs_all_cell_lines.py: drug inputs
  conf.CS_DIR/input/drug_signature_2025/<cell_id>_LM/ (one file per LINCS
  instance, drugs not collapsed before CS), disease 'BRCA_LumA', CS_METHOD
  'bin_chen', configurations CONFIGS ((cs_mith, cs_on_LM, CS_ON_PATHWAYS)),
  min(N_JOBS, instances) worker processes per run, one run per minute (the
  CS file names carry the minute). A (configuration, cell line) already in
  conf.cs_log_filename for 'BRCA_LumA' is skipped. 'DEG' reads
  BRCA_LumA_signature_gene_id.csv (DISEASE_SIGNATURE_SOURCE = "cs_in").
- Stage 'tsr': one cs_batch.run_cs_batch_for_conf run per configuration on
  the drug-wise meta-analysis signatures (conf.CS_DIR/input/drug_signature_2025/all/,
  one signature per drug and time point: 6h, 24h and 6h_24h; drugs collapsed
  before CS), disease 'BRCA_LumA', CS_METHOD 'bin_chen', N_JOBS worker
  processes. A configuration already in conf.cs_log_filename for 'BRCA_LumA'
  and drug run 'all' is skipped.
- Stage 'used': the run table of the per-drug scores: for every
  (configuration, cell line) the latest 'BRCA_LumA' run of conf.cs_log_filename,
  and for every configuration the latest drug-wise run (cell_line 'all');
  the number of rows of its CS file is checked against the log.
- Sign convention: more negative connectivity score = stronger reversal.

Inputs
------
- conf.MITH_IN_DISEASE/BRCA_LumA_signature_gene_id.mi and
  conf.CS_DIR/input/disease_signature_2025/BRCA_LumA/ (tcga_brca_lumA_signature.py)
- conf.MITH_APP, conf.LINCS_METADATA_PATH, the LINCS drug CS inputs

Outputs
-------
- conf.MITH_OUT_DISEASE/BRCA_LumA_mith3.output.txt / .perturbations.txt
- conf.CS_DIR/input/disease_signature_2025/BRCA_LumA/BRCA_LumA_mith3_signature.csv,
  BRCA_LumA_mith3_pathways.tsv
- conf.CS_DIR/output/BRCA_LumA/<timestamp>_<config>_bin_chen_connectivity_score.tsv,
  one row per run in conf.cs_log_filename
- conf.BINCHEN_VALIDATION_OUT_DIR/brca_lumA_mithril_checks.tsv
    check, value: the quantities of stage 'mithril_check'.
- conf.BINCHEN_VALIDATION_OUT_DIR/brca_lumA_wsRGES_cs_runs_used.tsv
    cancer, config, cell_line, cs_run_id, n_rows (columns of
    tcga_wsRGES_cs_runs_used.tsv); cell_line 'all' = the drug-wise run.

Usage
-----
    cd src && PYTHONPATH=. python validations/chembl/brca_lumA_mithril_and_cs_runs.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '1'

import shutil
import tempfile
import time
from datetime import datetime
from pathlib import Path

import pandas as pd
from scipy.stats import spearmanr

import conf
import step2_disease_run_MITHrIL as step2
from step3_mith_out_to_cs_in_disease import mith_to_cs_in, write_cs_input
from step2b_7b_drug_and_disease_mith_out_to_cs_in import convert_one_file
from logger import append_run_metadata
from cs_batch import run_cs_batch_for_conf
from loader import read_lincs_metadata

DISEASE_LUMA = 'BRCA_LumA'
STAGES = ['mithril', 'mithril_check', 'cs', 'tsr', 'used']
MITH_THREADS = 14
N_JOBS = 13
TSR_RUN = 'all'
MITH_CHECK_RERUN = False   # rerun MITHrIL on the bulk input even when the checks table holds its result
NEAR_ZERO = 1e-3
CS_METHOD = 'bin_chen'
CONFIGS = {  # label: (cs_mith, cs_on_LM, CS_ON_PATHWAYS)
    'DEG': (0, 0, False),
    'mith_LM': (1, 1, False),
    'mith_pw': (1, 0, True),
    'mith': (1, 0, False),
}
RUN_CONFIGS = ['DEG', 'mith_LM', 'mith_pw', 'mith']
ONLY_CELL_LINES = None
CS_IN_LUMA = conf.CS_DIR / 'input' / 'disease_signature_2025' / DISEASE_LUMA
OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR


def stage_mithril():
    out_main = Path(conf.MITH_OUT_DISEASE) / f'{DISEASE_LUMA}_mith3.output.txt'
    out_pert = Path(conf.MITH_OUT_DISEASE) / f'{DISEASE_LUMA}_mith3.perturbations.txt'
    if not (out_main.exists() and out_pert.exists()):
        step2.DISEASE = DISEASE_LUMA          # logged as disease_symbol
        step2.landmark_disease = False
        rc = step2.run_mithril(DISEASE_LUMA, conf.MITH_APP, conf.MITH_IN_DISEASE, conf.MITH_OUT_DISEASE,
                               organism=conf.mith_organism, n_thread=str(MITH_THREADS), verbose=False, printc=False)
        assert rc == 0, f'MITHrIL returned {rc}'
    cs = mith_to_cs_in(out_pert)
    write_cs_input(cs, f'{DISEASE_LUMA}_mith3_signature.csv', CS_IN_LUMA)
    meta = convert_one_file(out_main, CS_IN_LUMA / f'{DISEASE_LUMA}_mith3_pathways.tsv')
    append_run_metadata(Path(conf.LOGS_DIR) / f'{DISEASE_LUMA}_step2b_7b_runs.tsv',
                        {'timestamp': datetime.now().strftime('%d_%m_%Y_%H_%M_%S'),
                         'step': 'step2b_7b_mith_pathway_to_cs_input', 'mode': 'disease',
                         'disease': DISEASE_LUMA, **meta})
    print(f'MITHrIL CS inputs: {len(cs)} genes, {meta["n_output_rows"]} pathways', flush=True)


def stage_mithril_check():
    out = Path(conf.MITH_OUT_DISEASE)
    chk_file = OUT_DIR / 'brca_lumA_mithril_checks.tsv'
    repro = ['nodes_rerun_vs_stored_max_abs_diff', 'pathways_rerun_vs_stored_max_abs_diff']
    if chk_file.exists() and not MITH_CHECK_RERUN:
        old = pd.read_csv(chk_file, sep='\t').set_index('check')['value']
        if set(repro) <= set(old.index):
            return node_stats({k: float(old[k]) for k in repro})
    with tempfile.TemporaryDirectory() as td:
        tin, tout = Path(td) / 'in', Path(td) / 'out'
        tin.mkdir()
        shutil.copy(Path(conf.MITH_IN_DISEASE) / 'BRCA_signature_gene_id.mi', tin / 'BRCA_mithril_check_signature_gene_id.mi')
        step2.DISEASE = 'BRCA_mithril_check'
        step2.landmark_disease = False
        rc = step2.run_mithril('BRCA_mithril_check', conf.MITH_APP, tin, tout, organism=conf.mith_organism,
                               n_thread=str(MITH_THREADS), verbose=False, printc=False)
        assert rc == 0, f'MITHrIL returned {rc}'
        rr = mith_to_cs_in(tout / 'BRCA_mithril_check_mith3.perturbations.txt')
        pr = pd.read_csv(tout / 'BRCA_mithril_check_mith3.output.txt', sep='\t')
    g = mith_to_cs_in(out / 'BRCA_mith3.perturbations.txt').set_index('gene_id')['Perturbation']
    acc = 'Corrected Accumulator'
    p = pd.read_csv(out / 'BRCA_mith3.output.txt', sep='\t').set_index('# Pathway Id')[acc]
    return node_stats({'nodes_rerun_vs_stored_max_abs_diff':
                       float((rr.set_index('gene_id')['Perturbation'] - g).abs().max()),
                       'pathways_rerun_vs_stored_max_abs_diff':
                       float((pr.set_index('# Pathway Id')[acc] - p).abs().max())})


def node_stats(repro):
    out = Path(conf.MITH_OUT_DISEASE)
    rb = mith_to_cs_in(out / 'BRCA_mith3.perturbations.txt')
    rl = mith_to_cs_in(out / f'{DISEASE_LUMA}_mith3.perturbations.txt')
    g = pd.concat({k: x.set_index('gene_id')['Perturbation'] for k, x in (('stored', rb), ('lumA', rl))}, axis=1)
    acc = 'Corrected Accumulator'
    p = pd.concat({k: pd.read_csv(out / f, sep='\t').set_index('# Pathway Id')[acc] for k, f in
                   (('stored', 'BRCA_mith3.output.txt'), ('lumA', f'{DISEASE_LUMA}_mith3.output.txt'))}, axis=1)
    mi = {k: pd.read_csv(Path(conf.MITH_IN_DISEASE) / f'{k}_signature_gene_id.mi', sep='\t', header=None,
                         names=['g', 'v']).set_index('g')['v'] for k in ('BRCA', DISEASE_LUMA)}
    sh = mi['BRCA'].index.intersection(mi[DISEASE_LUMA].index)
    pos_b, pos_l = g['stored'] > 0, g['lumA'] > 0
    chk = {'n_nodes': len(g), 'n_nodes_missing_any': int(g.isna().any(axis=1).sum()), **repro,
           'n_pathways': len(p),
           f'nodes_frac_abs_le_{NEAR_ZERO:g}_bulk': float((g['stored'].abs() <= NEAR_ZERO).mean()),
           f'nodes_frac_abs_le_{NEAR_ZERO:g}_lumA': float((g['lumA'].abs() <= NEAR_ZERO).mean()),
           f'pos_nodes_frac_le_{NEAR_ZERO:g}_bulk': float((g.loc[pos_b, 'stored'] <= NEAR_ZERO).mean()),
           f'pos_nodes_frac_le_{NEAR_ZERO:g}_lumA': float((g.loc[pos_l, 'lumA'] <= NEAR_ZERO).mean()),
           'nodes_spearman_bulk_vs_lumA': spearmanr(g['stored'], g['lumA'], nan_policy='omit').statistic,
           'pathways_spearman_bulk_vs_lumA': spearmanr(p['stored'], p['lumA'], nan_policy='omit').statistic,
           'nodes_median_bulk': float(g['stored'].median()), 'nodes_median_lumA': float(g['lumA'].median()),
           'nodes_frac_pos_bulk': float((g['stored'] > 0).mean()), 'nodes_frac_pos_lumA': float((g['lumA'] > 0).mean()),
           'input_up_bulk': int((mi['BRCA'] > 0).sum()), 'input_down_bulk': int((mi['BRCA'] < 0).sum()),
           'input_up_lumA': int((mi[DISEASE_LUMA] > 0).sum()), 'input_down_lumA': int((mi[DISEASE_LUMA] < 0).sum()),
           'input_shared_genes': len(sh),
           'input_shared_spearman_lfc': spearmanr(mi['BRCA'][sh], mi[DISEASE_LUMA][sh]).statistic}
    s = pd.Series(chk, name='value').rename_axis('check').reset_index()
    s.to_csv(OUT_DIR / 'brca_lumA_mithril_checks.tsv', sep='\t', index=False)
    print(s.to_string(index=False), flush=True)
    return s


def logged(log, run_name, cfg, collapsed=0):
    if log is None:
        return log
    m, lm, pw = cfg
    return log[(log['disease_run_id'] == DISEASE_LUMA) & (log['drug_run_id'] == run_name)
               & (log['mith'] == m) & (log['cs_on_LM'] == lm)
               & (log['CS_ON_PATHWAYS'].astype(str).isin([str(pw), str(int(pw))]))
               & (log['CS_METHOD'] == CS_METHOD) & (log['drug_collapsed_before_cs'] == collapsed)]


def stage_tsr():
    last_minute = None
    for label in RUN_CONFIGS:
        cfg = CONFIGS[label]
        log = pd.read_csv(conf.cs_log_filename, sep='\t', low_memory=False)
        if len(logged(log, TSR_RUN, cfg, collapsed=1)):
            continue
        while datetime.now().strftime('%d%m%Y%H%M') == last_minute:
            time.sleep(5)
        last_minute = datetime.now().strftime('%d%m%Y%H%M')
        print(f'[{datetime.now():%d/%m %H:%M:%S}] {label} {TSR_RUN} (drug-wise)', flush=True)
        t0 = time.time()
        run_cs_batch_for_conf(cell_line=TSR_RUN, landmark_drug=False, landmark_disease=False, CS_METHOD=CS_METHOD,
                              cs_mith=cfg[0], cs_on_LM=cfg[1], CS_ON_PATHWAYS=cfg[2], cs_batch_threads=N_JOBS,
                              DISEASE=DISEASE_LUMA, drug_collapsed=True)
        print(f'    done in {time.time() - t0:.0f} s', flush=True)


def stage_cs(md):
    cells = ONLY_CELL_LINES or md.groupby('cell_id').size().sort_values().index.tolist()
    last_minute = None
    for label in RUN_CONFIGS:
        cfg = CONFIGS[label]
        for c in cells:
            run_name = c + '_LM'
            ids = md.loc[md['cell_id'] == c, 'id'].tolist()
            log = pd.read_csv(conf.cs_log_filename, sep='\t') if conf.cs_log_filename.exists() else None
            if log is not None and len(logged(log, run_name, cfg)):
                continue
            while datetime.now().strftime('%d%m%Y%H%M') == last_minute:
                time.sleep(5)
            last_minute = datetime.now().strftime('%d%m%Y%H%M')
            print(f'[{datetime.now():%d/%m %H:%M:%S}] {label} {run_name} ({len(ids)} instances)', flush=True)
            t0 = time.time()
            run_cs_batch_for_conf(cell_line=c, landmark_drug=True, landmark_disease=False, CS_METHOD=CS_METHOD,
                                  cs_mith=cfg[0], cs_on_LM=cfg[1], CS_ON_PATHWAYS=cfg[2],
                                  cs_batch_threads=min(N_JOBS, len(ids)), DISEASE=DISEASE_LUMA,
                                  drug_collapsed=False)
            print(f'    done in {time.time() - t0:.0f} s', flush=True)


def stage_used(md):
    log = pd.read_csv(conf.cs_log_filename, sep='\t', low_memory=False)
    rows = []
    for label, cfg in CONFIGS.items():
        for c in sorted(md['cell_id'].unique()) + [TSR_RUN]:
            sel = logged(log, c + '_LM', cfg) if c != TSR_RUN else logged(log, TSR_RUN, cfg, collapsed=1)
            if not len(sel):
                continue
            r = sel.iloc[-1]
            n = sum(1 for _ in open(r['output_file'])) - 1
            assert n == r['n_results_rows'], f'{r["cs_run_id"]}: {n} rows on disk, {r["n_results_rows"]} logged'
            rows.append({'cancer': DISEASE_LUMA, 'config': label, 'cell_line': c, 'cs_run_id': r['cs_run_id'],
                         'n_rows': int(n)})
    u = pd.DataFrame(rows)
    u.to_csv(OUT_DIR / 'brca_lumA_wsRGES_cs_runs_used.tsv', sep='\t', index=False)
    print(u.groupby('config').agg(n_lines=('cell_line', 'nunique'), n_rows=('n_rows', 'sum')).to_string())


if __name__ == '__main__':
    assert conf.CS_METHOD == CS_METHOD
    md = read_lincs_metadata()
    md['id'] = md['id'].astype(str)
    if 'mithril' in STAGES:
        stage_mithril()
    if 'mithril_check' in STAGES:
        stage_mithril_check()
    if 'cs' in STAGES:
        stage_cs(md)
    if 'tsr' in STAGES:
        stage_tsr()
    if 'used' in STAGES:
        stage_used(md)

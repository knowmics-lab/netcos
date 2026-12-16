"""
Drug-wise (TSR) connectivity scores of the TCGA cancers and their per-drug rows.

Design
------
- TSR (transcriptome signature reversion): each drug is summarised before the CS. The drug input is
  the drug-wise meta-analysis signature (conf.CS_DIR/input/drug_signature_2025/all/; one signature per
  drug and time point 6h, 24h, 6h_24h; a linear mixed model with the drug as fixed effect and cell line
  and RNA plate as random intercepts), and one `bin_chen` CS is computed per signature.
- Stage 'tsr': one cs_batch.run_cs_batch_for_conf run per (disease, configuration) of RUNS, with
  drug run 'all', drugs collapsed before CS, N_JOBS worker processes, one run per minute (the CS file
  name carries the minute). A (disease, configuration) already in conf.cs_log_filename with drug run
  'all' is skipped. Configurations: DEG (cs_mith 0), mith (cs_mith 1, gene level), mith_pw_filt
  (cs_mith 1, pathways, disease run '<cancer>_pwfilt'). DEG reads the TCGA signature
  `<cancer>_signature_gene_id.txt`, so this stage runs with DISEASE_SIGNATURE_SOURCE = "other".
  In the pathway runs of this stage the disease side holds the 2,073 kept pathways and the drug side
  is ranked over all 2,159 pathways.
- Stage 'pwfilt_rescore': the `mith_pw_filt` score, as in
  step4_filter_mithril_pathways.py (prepare / score_one with the kept pathway set): disease and drug
  restricted to the 2,073 kept pathways (KS over r = 2,073). Every 6h, 24h and 6h_24h signature of
  the drug-wise input is scored against each '<cancer>_pwfilt' disease and written as a run
  '<timestamp>_mith_pw_filt_bin_chen_connectivity_score' (cs_p_value empty: no permutation null is
  computed). The same signature is also scored with all 2,159 pathways on the drug side and
  reported as cs_unfiltered_drug. Checks before writing: the filtered scores reproduce the stored
  asthma_GSE152004_pwfilt drug-wise run of step4_filter_mithril_pathways.py, and the filtered score
  of each cancer reproduces its stored run of this stage.
- Stage 'per_drug': for every TSR run of USED (DEG and mith runs of stage 'tsr', the
  'mith_pw_filt' runs of stage 'pwfilt_rescore', and the BRCA_LumA DEG / mith runs), the 6h_24h rows are averaged per normalised drug name (lower case, letters and digits) and
  mapped to the L1000 pert_iname; written as collapse 'TSR' (n_instances, n_cell_lines empty) into
  tcga_wsRGES_per_drug_corrected.tsv / brca_lumA_wsRGES_per_drug_corrected.tsv with
  step7a_append_pwfilt_and_topline_per_drug.append_new_blocks (all other rows checked unchanged).
  Known-answer check before writing: the function reproduces the stored BRCA_LumA DEG and mith TSR rows.
- Sign convention: more negative connectivity score = stronger reversal.

Inputs
------
conf.CS_DIR/input/disease_signature_2025/<disease>/ (DEG: <cancer>_signature_gene_id.txt; mith:
<cancer>_mith3_signature.csv; mith_pw_filt: <cancer>_pwfilt_mith3_pathways.tsv);
conf.CS_DIR/input/drug_signature_2025/all/; conf.LINCS_METADATA_PATH; conf.cs_log_filename.

Outputs
-------
- conf.CS_DIR/output/<disease>/<timestamp>_<config>_bin_chen_connectivity_score.tsv, one row per run in
  conf.cs_log_filename (stage 'tsr')
- conf.CS_DIR/output/<cancer>_pwfilt/<timestamp>_mith_pw_filt_bin_chen_connectivity_score.tsv, one row
  per run in conf.cs_log_filename (stage 'pwfilt_rescore')
- conf.BINCHEN_VALIDATION_OUT_DIR/step7b_tsr_checks.tsv: check, max_abs_difference (the maximum |difference| of every
  check of stages 'pwfilt_rescore' and 'per_drug'; the checks run whether or not the runs already exist)
- conf.BINCHEN_VALIDATION_OUT_DIR/tcga_tsr_cs_runs_used.tsv: cancer, config, cell_line ('all'),
  cs_run_id, n_rows (stage 'per_drug')
- TSR blocks of conf.BINCHEN_VALIDATION_OUT_DIR/tcga_wsRGES_per_drug_corrected.tsv and
  brca_lumA_wsRGES_per_drug_corrected.tsv (stage 'per_drug')

Usage
-----
    cd src && PYTHONPATH=. python validations/chembl/step7b_tcga_tsr_runs_and_per_drug.py
(stages in STAGES, run in order; stage 'tsr' needs a conf with DISEASE_SIGNATURE_SOURCE = "other")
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

import conf
from loader import load_cs_run, read_lincs_metadata

DRUG = 'pert_iname'
OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR
CS_METHOD = 'bin_chen'
TSR_RUN = 'all'
N_JOBS = 13
STAGES = ['tsr', 'pwfilt_rescore', 'per_drug']
RESCORE_WORKERS = 12
CHECK_TOL = 1e-12
PWFILT_LABEL = 'mith_pw_filt'
ASTHMA_PWFILT = 'asthma_GSE152004_pwfilt'
CHECKS = []
TIMEPOINTS = ('6h_24h', '24h', '6h')

CONFIGS = {  # label: (cs_mith, cs_on_LM, CS_ON_PATHWAYS, disease suffix)
    'DEG': (0, 0, 0, ''),
    'mith': (1, 0, 0, ''),
    'mith_pw_filt': (1, 0, 1, '_pwfilt'),
}
RUNS = [(c, label) for c in ('BRCA', 'LIHC', 'COAD') for label in ('DEG', 'mith', 'mith_pw_filt')] + \
       [('BRCA_LumA', 'mith_pw_filt')]
LUMA_EXISTING = [('BRCA_LumA', 'DEG'), ('BRCA_LumA', 'mith')]


# ---------------------------------------------------------------- run log

def tsr_logged(log, cancer, label):
    m, lm, pw, suf = CONFIGS[label]
    sub = log[(log['disease_run_id'] == cancer + suf) & (log['drug_run_id'] == TSR_RUN)
              & (log['mith'].astype(str) == str(m)) & (log['cs_on_LM'].astype(str) == str(lm))
              & (log['CS_ON_PATHWAYS'].astype(str).isin([str(pw), str(bool(pw))]))
              & (log['CS_METHOD'] == CS_METHOD) & (log['drug_collapsed_before_cs'].astype(str) == '1')]
    sub = sub.assign(_ts=pd.to_datetime(sub['timestamp'], format='mixed', dayfirst=True))
    return sub.sort_values('_ts')


def rescored_logged(log, cancer):
    """Runs of stage 'pwfilt_rescore' (run id tagged mith_pw_filt) for one cancer."""
    sub = tsr_logged(log, cancer, 'mith_pw_filt')
    return sub[sub['cs_run_id'].str.contains(f'_{PWFILT_LABEL}_', regex=False)]


def tsr_stage_run(log, cancer, label):
    """Run of stage 'tsr' (for mith_pw_filt: the run id without the mith_pw_filt tag)."""
    sub = tsr_logged(log, cancer, label)
    if label == 'mith_pw_filt':
        sub = sub[~sub['cs_run_id'].str.contains(f'_{PWFILT_LABEL}_', regex=False)]
    return sub


# ---------------------------------------------------------------- stage tsr

def stage_tsr():
    from cs_batch import run_cs_batch_for_conf
    assert conf.DISEASE_SIGNATURE_SOURCE == 'other', 'DEG TCGA signatures need DISEASE_SIGNATURE_SOURCE = "other"'
    last_minute = None
    for cancer, label in RUNS:
        if label == PWFILT_LABEL:
            # The '<cancer>_pwfilt' runs are written by stage 'pwfilt_rescore', which scores the kept
            # pathway set; no stage reads a drug-unfiltered pathway run of those diseases.
            continue
        m, lm, pw, suf = CONFIGS[label]
        log = pd.read_csv(conf.cs_log_filename, sep='\t', dtype=str)
        if len(tsr_stage_run(log, cancer, label)):
            print(f'{cancer} {label}: already logged, skipped', flush=True)
            continue
        while datetime.now().strftime('%d%m%Y%H%M') == last_minute:
            time.sleep(5)
        last_minute = datetime.now().strftime('%d%m%Y%H%M')
        print(f'[{datetime.now():%d/%m %H:%M:%S}] {cancer}{suf} {label} {TSR_RUN} (drug-wise)', flush=True)
        t0 = time.time()
        run_cs_batch_for_conf(cell_line=TSR_RUN, landmark_drug=False, landmark_disease=False, CS_METHOD=CS_METHOD,
                              cs_mith=m, cs_on_LM=lm, CS_ON_PATHWAYS=bool(pw), cs_batch_threads=N_JOBS,
                              DISEASE=cancer + suf, drug_collapsed=True)
        print(f'    done in {time.time() - t0:.0f} s', flush=True)


# ---------------------------------------------------------------- stage pwfilt_rescore

def _step4():
    """step4_filter_mithril_pathways.py as a module (its folder name is not a package name)."""
    from pathlib import Path
    path = (Path(__file__).resolve().parents[1] / 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
            / 'step4_filter_mithril_pathways.py')
    spec = importlib.util.spec_from_file_location('step4_pwfilt', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _score_chunk(sids, diseases):
    """Filtered and unfiltered scores of a chunk of drug-wise signatures against every disease."""
    s4 = _step4()
    from loader import load_disease_signature, load_single_signature_cs_input
    folder = conf.CS_DIR / 'input' / 'drug_signature_2025' / TSR_RUN
    dis = {}
    for d in diseases:
        filt = load_disease_signature(d + '_pwfilt', mith=True, pathway=True,
                                      cs_input_dir=conf.CS_DIR / 'input' / 'disease_signature_2025' / (d + '_pwfilt'))
        dis[d] = filt
    drug0 = load_single_signature_cs_input(sids[0], folder, mith=True, pathway=True)
    preps = {d: (s4.prepare(dis[d], drug0, None), s4.prepare(dis[d], drug0, set(dis[d][s4.ID_COL])))
             for d in diseases}
    out = []
    for sid in sids:
        drug = load_single_signature_cs_input(sid, folder, mith=True, pathway=True)
        for d in diseases:
            p_none, p_keep = preps[d]
            cs_none = s4.rges(p_none['dis'], drug[s4.COLS])
            cs, pe, pe_p, sp, sp_p, cos = s4.score_one(p_keep, drug)
            out.append((d, sid, cs_none, cs, pe, pe_p, sp, sp_p, cos, p_keep['r'], p_none['r']))
    return out


def stage_pwfilt_rescore():
    from joblib import Parallel, delayed
    from logger import append_run_metadata
    cancers = [c for c, label in RUNS if label == 'mith_pw_filt']
    log = pd.read_csv(conf.cs_log_filename, sep='\t', dtype=str)
    todo = [c for c in cancers if not len(rescored_logged(log, c))]
    ref, stored = {}, {}
    for c in cancers:
        logged = rescored_logged(log, c)
        if not len(logged):
            raise FileNotFoundError(
                f'{c}_pwfilt: no run of stage pwfilt_rescore in {conf.cs_log_filename}. The signature '
                'order and the registry row of a new run are taken from the last rescored run of the '
                'same cancer.')
        s = logged.iloc[-1]
        df, _, _ = load_cs_run(disease=c + '_pwfilt', landmark_disease=False,
                               selected_cs_run_id=s['cs_run_id'], verbose=False)
        df = df.set_index('pert_id')
        ref[c] = (s, df)
        if c not in todo:
            stored[c] = (s['cs_run_id'], df['connectivity_score'])
    a = log[(log['disease_run_id'] == ASTHMA_PWFILT) & (log['drug_run_id'] == TSR_RUN)]
    assert len(a) == 1, len(a)
    asthma_ref, _, _ = load_cs_run(disease=ASTHMA_PWFILT, landmark_disease=False, selected_cs_run_id=a.iloc[0]['cs_run_id'], verbose=False)
    asthma_ref = asthma_ref.set_index('pert_id')['connectivity_score']

    sids = list(ref[cancers[0]][1].index)
    for c in cancers:
        assert set(ref[c][1].index) == set(sids), c
    assert set(asthma_ref.index) == set(sids)
    diseases = cancers + ['asthma_GSE152004']
    chunks = [sids[i::RESCORE_WORKERS] for i in range(RESCORE_WORKERS)]
    t0 = time.time()
    print(f'[{datetime.now():%d/%m %H:%M:%S}] pwfilt_rescore: {len(sids)} signatures x {diseases}', flush=True)
    res = Parallel(n_jobs=RESCORE_WORKERS)(delayed(_score_chunk)(ch, diseases) for ch in chunks)
    elapsed = time.time() - t0
    cols = ['disease', 'pert_id', 'cs_unfiltered_drug', 'connectivity_score', 'pearson', 'pearson_p_value',
            'spearman', 'spearman_p_value', 'cos_sim', 'r_filtered', 'r_unfiltered']
    allres = pd.DataFrame([row for part in res for row in part], columns=cols)
    print(f'    scored in {elapsed:.0f} s', flush=True)

    # checks
    x = allres[allres['disease'] == 'asthma_GSE152004'].set_index('pert_id')
    d_ast = float((x['connectivity_score'] - asthma_ref.reindex(x.index)).abs().max())
    CHECKS.append(('asthma_GSE152004_pwfilt drug-wise: filtered score vs stored run of step4_filter_mithril_pathways', d_ast))
    print(f'    known answer asthma_GSE152004_pwfilt (drug and disease filtered): max |diff| {d_ast:.1e}', flush=True)
    assert d_ast < CHECK_TOL, d_ast
    for c in cancers:
        x = allres[allres['disease'] == c].set_index('pert_id')
        # The drug-unfiltered score is reported, not checked against a stored run: no drug-unfiltered
        # pathway run of a '<cancer>_pwfilt' disease is logged in conf.cs_log_filename. The scoring
        # code is checked end to end by the asthma_GSE152004_pwfilt known answer above, and the
        # filtered score of each cancer against its stored run below.
        print(f'    {c}_pwfilt: r = {x["r_filtered"].iloc[0]} (filtered) / '
              f'{x["r_unfiltered"].iloc[0]} (drug unfiltered); filtered vs drug-unfiltered '
              f'max |diff| {float((x["connectivity_score"] - x["cs_unfiltered_drug"]).abs().max()):.3f}',
              flush=True)
        assert x['connectivity_score'].notna().all()
        if c in stored:
            d_st = float((x['connectivity_score'] - stored[c][1].reindex(x.index)).abs().max())
            CHECKS.append((f'{c}_pwfilt: filtered score vs stored run {stored[c][0]}', d_st))
            print(f'    {c}_pwfilt: filtered scores vs stored {stored[c][0]} max |diff| {d_st:.1e}', flush=True)
            assert d_st < CHECK_TOL, (c, d_st)

    # write runs not yet logged
    last_minute = None
    for c in todo:
        while datetime.now().strftime('%d%m%Y%H%M') == last_minute:
            time.sleep(5)
        now = datetime.now()
        last_minute = now.strftime('%d%m%Y%H%M')
        r0, refdf = ref[c]
        drun = c + '_pwfilt'
        x = allres[allres['disease'] == c].set_index('pert_id').reindex(refdf.index)
        rid = f'{now:%d_%m_%Y_%H_%M}_{PWFILT_LABEL}_{CS_METHOD}_connectivity_score'
        path = conf.CS_DIR / 'output' / drun / f'{rid}.tsv'
        assert not path.exists(), path
        o = pd.DataFrame({'disease': drun, 'pert_id': refdf.index})
        o['connectivity_score'] = x['connectivity_score'].to_numpy()
        o['cs_p_value'] = np.nan
        for col in ['pearson', 'pearson_p_value', 'spearman', 'spearman_p_value', 'cos_sim']:
            o[col] = x[col].to_numpy()
        o.to_csv(path, sep='\t', index=False)
        row = {k: r0[k] for k in r0.index if k in log.columns}
        row.update({'cs_run_id': rid, 'timestamp': now.strftime('%Y-%m-%d %H:%M:%S'), 'hostname': socket.gethostname(),
                    'n_results_rows': len(o), 'n_drug_genes_after_common': int(x['r_filtered'].iloc[0]),
                    'n_jobs': RESCORE_WORKERS, 'elapsed_sec_total': elapsed, 'output_file': str(path)})
        append_run_metadata(conf.cs_log_filename, row)
        print(f'    {drun}: {rid} ({len(o)} rows)', flush=True)


# ---------------------------------------------------------------- stage per_drug

def key(s):
    return pd.Series(s, dtype=str).str.lower().str.replace(r'[^a-z0-9]', '', regex=True).values


def split_pert_id(pid):
    for tp in TIMEPOINTS:
        if pid.endswith('_' + tp):
            return pid[:-(len(tp) + 1)], tp
    return pid, None


def tsr_rows(disease_run, run_id, n_rows, md):
    """Per-drug TSR score: mean CS of the 6h_24h signatures per normalised drug name, named by L1000 pert_iname."""
    df, _, rid = load_cs_run(disease=disease_run, landmark_disease=False, selected_cs_run_id=run_id, verbose=False)
    assert rid == run_id and len(df) == n_rows, (run_id, len(df), n_rows)
    dt = df['pert_id'].astype(str).map(split_pert_id)
    df = df.assign(drug=dt.str[0], tp=dt.str[1])
    assert df['tp'].notna().all(), 'pert_id without a time-point suffix'
    df = df[df['tp'] == '6h_24h'].assign(drug_key=lambda d: key(d['drug']))
    names = md[[DRUG]].drop_duplicates().assign(drug_key=lambda d: key(d[DRUG])).sort_values(DRUG)
    k2n = names.drop_duplicates('drug_key').set_index('drug_key')[DRUG]
    g = df.groupby('drug_key').agg(score=('connectivity_score', 'mean'), drug=('drug', 'first')).reset_index()
    g[DRUG] = g['drug_key'].map(k2n).fillna(g['drug'])
    assert not g[DRUG].duplicated().any(), disease_run
    return g.assign(collapse='TSR', n_instances=np.nan, n_cell_lines=np.nan)


def stage_per_drug():
    from validations.chembl.step7a_append_pwfilt_and_topline_per_drug import append_new_blocks, COLS
    md = read_lincs_metadata(dtype={'id': str})[['id', DRUG]]
    log = pd.read_csv(conf.cs_log_filename, sep='\t', dtype=str)

    used = []
    for cancer, label in LUMA_EXISTING + RUNS:
        sub = rescored_logged(log, cancer) if label == 'mith_pw_filt' else tsr_stage_run(log, cancer, label)
        assert len(sub) >= 1, f'{cancer} {label}: no TSR run logged'
        r = sub.iloc[-1]
        used.append({'cancer': cancer, 'config': label, 'cell_line': TSR_RUN, 'cs_run_id': r['cs_run_id'],
                     'n_rows': int(r['n_results_rows']), 'disease_run': cancer + CONFIGS[label][3],
                     'timestamp': r['timestamp']})
    used = pd.DataFrame(used)
    print(used.to_string(index=False), flush=True)

    # known-answer check: the stored BRCA_LumA DEG / mith TSR rows
    luma = pd.read_csv(OUT_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', sep='\t')
    for label in ('DEG', 'mith'):
        u = used[(used['cancer'] == 'BRCA_LumA') & (used['config'] == label)].iloc[0]
        new = tsr_rows(u['disease_run'], u['cs_run_id'], u['n_rows'], md).set_index(DRUG)['score']
        old = luma[(luma['config'] == label) & (luma['collapse'] == 'TSR')].set_index(DRUG)['score']
        assert set(new.index) == set(old.index), (label, len(new), len(old))
        d = float((new - old.reindex(new.index)).abs().max())
        assert d < 1e-12, (label, d)
        CHECKS.append((f'BRCA_LumA {label} TSR rows: recomputed from run {u["cs_run_id"]} vs stored rows', d))
        print(f'known answer BRCA_LumA {label} TSR: {len(new)} drugs, max |diff| {d:.1e}', flush=True)

    tcga_new, luma_new = [], []
    for _, u in used.iterrows():
        if (u['cancer'], u['config']) in LUMA_EXISTING:
            continue
        t = tsr_rows(u['disease_run'], u['cs_run_id'], u['n_rows'], md).assign(cancer=u['cancer'], config=u['config'])
        print(f"  {u['cancer']} {u['config']}: {len(t)} drugs (6h_24h), {u['cs_run_id']}", flush=True)
        (luma_new if u['cancer'] == 'BRCA_LumA' else tcga_new).append(t[COLS])

    used[['cancer', 'config', 'cell_line', 'cs_run_id', 'n_rows']].to_csv(OUT_DIR / 'tcga_tsr_cs_runs_used.tsv',
                                                                         sep='\t', index=False)
    append_new_blocks(OUT_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', pd.concat(tcga_new, ignore_index=True))
    append_new_blocks(OUT_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', pd.concat(luma_new, ignore_index=True))


if __name__ == '__main__':
    if 'tsr' in STAGES:
        stage_tsr()
    if 'pwfilt_rescore' in STAGES:
        stage_pwfilt_rescore()
    if 'per_drug' in STAGES:
        stage_per_drug()
    if CHECKS:
        pd.DataFrame(CHECKS, columns=['check', 'max_abs_difference']).to_csv(
            OUT_DIR / 'step7b_tsr_checks.tsv', sep='\t', index=False, float_format='%.3g')

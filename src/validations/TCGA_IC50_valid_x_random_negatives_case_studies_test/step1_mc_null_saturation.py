"""
Monte Carlo null of the bin_chen connectivity score (RGES) at 100,000 draws, and the
Benjamini-Hochberg filter of the stored connectivity scores computed with it.

Design
------
- Score: bin_chen RGES of a disease signature against one drug (LINCS instance or pooled
  drug row), as in connectivity_score.bin_chen_connectivity. Fixed: the disease up/down
  gene counts (s_up, s_down) after the common-gene restriction, and the drug gene count r.
  Varying: the placement of the disease genes among the r drug positions.
- Null: for every distinct triplet (s_up, s_down, r) one seeded sample of N_DRAWS random
  placements (numpy default_rng, seed SEED). Each draw takes the first s_up + s_down
  positions of a random permutation of r drug genes, the first s_up as up genes and the
  rest as down genes, then applies the Lamb 2006 / Chen 2017 KS statistics. The same
  law as connectivity_score.montecarlo_connectivity, with one null per triplet instead
  of one per run.
- p-value at N_DRAWS: p = #{|null| > |observed|} / N_DRAWS (strict, as in
  connectivity_score.bin_chen_connectivity). Filter: p' = (k + 1) / (N_DRAWS + 1),
  Benjamini-Hochberg adjustment over the rows of one CS run, keep if p_adj <= 0.05.
- The same filter is computed on the stored cs_p_value (1,000 draws) for comparison.
- Triplets are resolved per run from the run's output file: the disease signature and
  the drug signatures are rebuilt with the preprocessing of cs_batch.py (disease loaded
  from the run's disease folder, landmark restriction when cs_on_LM, common genes with
  the first drug signature). Every run is checked by recomputing the RGES of a sample of
  its instances and comparing with the stored connectivity_score.

Inputs
------
- Per-instance runs (TCGA BRCA, LIHC, COAD; case studies asthma_GSE152004, ipf,
  als_NYGC): the run tables tcga_wsRGES_cs_runs_used.tsv and <slug>_srges_cs_runs_used.tsv
  listed in conf.BINCHEN_VALIDATION_OUT_DIR and conf.case_study_paths(slug).oout_dir.
- TSR runs (case studies, drug_run_id 'all', pooled 6h_24h rows), configurations of
  known_drugs.TSR_CONFIGS.
- CS outputs resolved through loader.load_cs_run; signatures from conf.CS_DIR/input.

Outputs
-------
- other_outputs/validations/<slug>/step1_mc_null_saturation_100k.tsv: per disease,
  configuration and mode, null and observed |RGES| quantiles, fraction of p = 0, fraction
  kept by BH, validation-line retention.
- other_outputs/validations/<slug>/step1_null_by_triplet.tsv: one row per distinct
  triplet, with the null quantiles and the number of runs using it.
- other_outputs/validations/<slug>/step1_run_triplets.tsv: one row per run, with its
  triplet and the reproduction check of its stored scores.
- imgs/validations/<slug>/step1_mc_null_vs_observed.png: per-instance |RGES| null density
  against the observed |RGES|, per disease and configuration.
- imgs/validations/<slug>/step1_mc_null_vs_observed_tsr.png: the same for the TSR rows.

Usage
-----
    cd src && PYTHONPATH=. python validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/step1_mc_null_saturation.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import glob
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from joblib import Parallel, delayed

import conf
import loader
from loader import (load_cs_run, load_single_signature_cs_input, load_disease_signature,
                    load_landmark_gene_ids, standardize_disease_signature)
from connectivity_score import compute_KS, calculate_RGES, get_common_genes, rank_genes
from case_study import known_drugs as kd

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
OUT_DIR = conf.OOUT_DIR / 'validations' / SLUG
IMG_DIR = conf.IMG_DIR / 'validations' / SLUG

N_DRAWS = 100_000
SEED = 42
N_WORKERS = 16
N_CHECK = 5          # instances per run whose stored RGES is recomputed
CHECK_TOL = 1e-9
ALPHA = 0.05
N_STORED = 1000      # draws behind the stored cs_p_value
QUANTILES = (0.5, 0.95, 0.99, 0.999, 1.0)

TCGA_CANCERS = ['BRCA', 'LIHC', 'COAD']
TCGA_VALIDATION_LINE = {'BRCA': 'MCF7', 'LIHC': 'HEPG2', 'COAD': 'HT29'}
CASE_SLUGS = ['asthma_GSE152004', 'ipf', 'als_NYGC']
PER_INSTANCE_CONFIGS = ['DEG', 'mith', 'mith_LM', 'mith_pw']


# ---------------------------------------------------------------- triplets

_DIS = {}
_DRUG_INDEX = {}


def disease_source(disease_run, mith, pw):
    """Source of the non-MITHrIL disease signature: the CSV of the disease folder, else the
    Bin Chen text file, else the TSR disease output."""
    if mith or pw:
        return loader.DISEASE_SIGNATURE_SOURCE
    folder = conf.CS_DIR / 'input' / 'disease_signature_2025' / disease_run
    if (folder / f'{disease_run}_signature_gene_id.csv').exists():
        return 'cs_in'
    if (folder / f'{disease_run}_signature_gene_id.txt').exists():
        return 'other'
    return 'tsr'


def disease_signature(disease_run, mith, pw):
    key = (disease_run, bool(mith), bool(pw))
    if key not in _DIS:
        src = disease_source(disease_run, mith, pw)
        if src == 'tsr':
            path = conf.TSR_OUT / 'disease_signature' / disease_run / f'{disease_run}_signature_gene_id.csv'
            raw = pd.read_csv(path, sep=';', decimal=',', dtype={'gene_id': 'str'})
            _DIS[key] = standardize_disease_signature(raw, source='tsr')
        else:
            _DIS[key] = load_disease_signature(
                disease_run, cs_input_dir=conf.CS_DIR / 'input' / 'disease_signature_2025' / disease_run,
                mith=bool(mith), pathway=bool(pw), source=src)
    return _DIS[key]


def drug_dir_index(mith, pw):
    """Map LINCS instance id -> drug signature folder, for the file naming of the configuration."""
    key = (bool(mith), bool(pw))
    if key not in _DRUG_INDEX:
        suffix = '_pathways.tsv' if pw else ('.pkl' if mith else '_signature_gene_id.pkl')
        root = conf.CS_DIR / 'input' / 'drug_signature_2025'
        idx = {}
        for folder in sorted(os.listdir(root)):
            for f in glob.glob(str(root / folder / f'*{suffix}')):
                idx.setdefault(os.path.basename(f)[:-len(suffix)], folder)
        _DRUG_INDEX[key] = idx
    return _DRUG_INDEX[key]


def run_columns(mith, pw):
    if pw:
        return 'Corrected Accumulator', 'ID', 'Adjusted pValue'
    return ('Perturbation' if mith else 'DE_log2_FC'), 'gene_id', 'adj.p.value'


def triplet_of_run(disease_run, mith, lm, pw, drug_dir, example_id):
    """(s_up, s_down, r) and the common-gene disease signature, as in cs_batch.run_connectivity_score_drugs_batch."""
    uom, id_col, pcol = run_columns(mith, pw)
    cols = [id_col, uom, pcol]
    dis = disease_signature(disease_run, mith, pw)[cols]
    lm_ids = None
    if lm:
        lm_ids = [str(x) for x in load_landmark_gene_ids(conf.LINCS_BC_DATA)]
        dis = dis[dis[id_col].isin(lm_ids)].reset_index(drop=True)
    drug0 = load_single_signature_cs_input(example_id, drug_dir, mith=bool(mith), pathway=bool(pw))
    if lm:
        drug0 = drug0[drug0[id_col].isin(lm_ids)].reset_index(drop=True)
    dci, _ = get_common_genes(dis, drug0, id_col=id_col)
    dis = dis.iloc[dci].reset_index(drop=True)
    v = dis[uom]
    return {'s_up': int((v > 0).sum()), 's_down': int((v < 0).sum()), 'r': int(len(drug0)),
            'dis': dis, 'uom': uom, 'id_col': id_col, 'cols': cols, 'lm_ids': lm_ids}


def measured_rges(tr, drug):
    """RGES of one drug signature, with the preprocessing of the run (landmark restriction, common genes)."""
    uom, id_col = tr['uom'], tr['id_col']
    if tr['lm_ids'] is not None:
        drug = drug[drug[id_col].isin(tr['lm_ids'])].reset_index(drop=True)
    drug = drug[tr['cols']]
    dis = tr['dis']
    up, dn = dis[dis[uom] > 0], dis[dis[uom] < 0]
    v_up = rank_genes(drug, up, uom, uom, id_col=id_col)
    v_dn = rank_genes(drug, dn, uom, uom, id_col=id_col)
    au, bu, _, _ = compute_KS(up[id_col], v_up, drug[id_col])
    ad, bd, _, _ = compute_KS(dn[id_col], v_dn, drug[id_col])
    return calculate_RGES(au, ad, bu, bd)


def check_run(tr, rows, ids, folder, mith, pw, rng):
    """Recompute N_CHECK random instances of a per-instance run; return the largest difference."""
    diffs = []
    for i in rng.choice(len(rows), min(N_CHECK, len(rows)), replace=False):
        drug = load_single_signature_cs_input(ids[i], folder, mith=bool(mith), pathway=bool(pw))
        diffs.append(abs(measured_rges(tr, drug) - rows[i]))
    return float(max(diffs))


def per_instance_runs():
    """One record per per-instance CS run: stored rows, triplet and the reproduction check."""
    tables = [('tcga', conf.BINCHEN_VALIDATION_OUT_DIR / 'tcga_wsRGES_cs_runs_used.tsv', 'cancer')]
    tables += [(s, conf.case_study_paths(s).oout_dir / f'{s}_srges_cs_runs_used.tsv', None) for s in CASE_SLUGS]
    rng = np.random.default_rng(7)
    recs = []
    for label, path, cancer_col in tables:
        used = pd.read_csv(path, sep='\t', dtype=str)
        for _, r in used.iterrows():
            group = r[cancer_col] if cancer_col else label
            mith, lm, pw = kd.TSR_CONFIGS[r['config']]
            df, out_path, _ = load_cs_run(disease=group, landmark_disease=False,
                                          selected_cs_run_id=r['cs_run_id'], verbose=False)
            ids = df['LINCS_id'].astype(str).tolist()
            folders = {drug_dir_index(mith, pw).get(i) for i in ids}
            rec = {'mode': 'per_instance', 'group': group, 'config': r['config'],
                   'cell_line': r['cell_line'], 'cs_run_id': r['cs_run_id'],
                   'disease_run': out_path.parent.name, 'n_rows': len(df),
                   'obs': df['connectivity_score'].to_numpy(float),
                   'p_stored': df['cs_p_value'].to_numpy(float), 'ids': ids}
            if len(folders) != 1 or None in folders:
                rec['status'] = 'drug_folder_not_unique'
                recs.append(rec)
                continue
            folder = conf.CS_DIR / 'input' / 'drug_signature_2025' / folders.pop()
            try:
                tr = triplet_of_run(rec['disease_run'], mith, lm, pw, folder, ids[0])
            except Exception as e:
                rec['status'] = f'error: {type(e).__name__}: {str(e)[:120]}'
                recs.append(rec)
                continue
            worst = check_run(tr, df['connectivity_score'].to_numpy(float), ids, folder, mith, pw, rng)
            rec.update(s_up=tr['s_up'], s_down=tr['s_down'], r=tr['r'], n_checked=N_CHECK,
                       max_abs_diff_checked=worst,
                       status='ok' if worst < CHECK_TOL else 'mismatch')
            recs.append(rec)
    return recs


def tsr_runs():
    """One record per TSR run (pooled 6h_24h rows), with the reproduction check on those rows."""
    rng = np.random.default_rng(11)
    recs = []
    for slug in CASE_SLUGS:
        for label, (mith, lm, pw) in kd.TSR_CONFIGS.items():
            df, out_path, rid = load_cs_run(disease=slug, landmark_disease=False, drug_run_id='all', mith=mith,
                                            cs_on_LM=lm, CS_ON_PATHWAYS=pw, CS_METHOD='bin_chen', verbose=False)
            dt = df['pert_id'].astype(str).map(kd.split_pert_id)
            d = df.assign(drug=dt.str[0], tp=dt.str[1])
            d = d[d['tp'] == '6h_24h'].reset_index(drop=True)
            ids = d['pert_id'].astype(str).tolist()
            rec = {'mode': 'tsr', 'group': slug, 'config': label, 'cell_line': 'all drugs',
                   'cs_run_id': rid, 'disease_run': out_path.parent.name, 'n_rows': len(d),
                   'obs': d['connectivity_score'].to_numpy(float),
                   'p_stored': d['cs_p_value'].to_numpy(float), 'ids': ids}
            folder = conf.CS_DIR / 'input' / 'drug_signature_2025' / 'all'
            try:
                tr = triplet_of_run(slug, mith, lm, pw, folder, ids[0])
            except Exception as e:
                rec['status'] = f'error: {type(e).__name__}: {str(e)[:120]}'
                recs.append(rec)
                continue
            worst = check_run(tr, rec['obs'], ids, folder, mith, pw, rng)
            rec.update(s_up=tr['s_up'], s_down=tr['s_down'], r=tr['r'], n_checked=N_CHECK,
                       max_abs_diff_checked=worst, status='ok' if worst < CHECK_TOL else 'mismatch')
            recs.append(rec)
    return recs


# -------------------------------------------------------------------- null

def null_draws(s_up, s_down, r, n_draws, seed):
    """n_draws bin_chen RGES under uniform placement of the disease genes among the r drug positions."""
    rng = np.random.default_rng(seed)
    k = s_up + s_down
    up_ref, dn_ref, drug_genes = np.arange(s_up), np.arange(s_down), np.arange(r)
    out = np.empty(n_draws)
    for i in range(n_draws):
        idx = rng.permutation(r)[:k] + 1
        vu = np.sort(idx[:s_up])
        vd = np.sort(idx[s_up:])
        au, bu, _, _ = compute_KS(up_ref, vu, drug_genes)
        ad, bd, _, _ = compute_KS(dn_ref, vd, drug_genes)
        out[i] = calculate_RGES(au, ad, bu, bd)
    return out


# ------------------------------------------------------------- statistics

def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    o = np.argsort(p, kind='mergesort')
    adj = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(adj, 1.0)
    return out


def p_null(obs_abs, null_abs_sorted):
    """k = #{|null| > |obs|} and p = k / N_DRAWS, by binary search on the sorted null."""
    k = len(null_abs_sorted) - np.searchsorted(null_abs_sorted, obs_abs, side='right')
    return k, k / len(null_abs_sorted)


def bh_keep(k, n_draws):
    """BH keep mask of p' = (k + 1) / (n_draws + 1) over one CS run."""
    pp = (k + 1) / (n_draws + 1)
    return bh(pp) <= ALPHA


def quantiles(x):
    return {(f'q{round(q * 1000)}' if q < 1 else 'qmax'): float(np.quantile(x, q)) for q in QUANTILES}


# --------------------------------------------------------------- main

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(IMG_DIR, exist_ok=True)

    print('[1/4] resolving runs (triplets and reproduction checks)', flush=True)
    recs = per_instance_runs() + tsr_runs()
    ok = [r for r in recs if r.get('status') in ('ok', 'mismatch')]
    trip = pd.DataFrame([{'s_up': r['s_up'], 's_down': r['s_down'], 'r': r['r']} for r in ok]).drop_duplicates()
    trip = trip.sort_values(['r', 's_up']).reset_index(drop=True)
    print(f'      runs resolved: {len(ok)} of {len(recs)}; distinct triplets: {len(trip)}', flush=True)

    print(f'[2/4] null: {len(trip)} triplets x {N_DRAWS} draws, seed {SEED}, {N_WORKERS} workers', flush=True)
    nulls = Parallel(n_jobs=N_WORKERS)(
        delayed(null_draws)(int(t.s_up), int(t.s_down), int(t.r), N_DRAWS, SEED) for t in trip.itertuples())
    null_sorted = {}
    for t, x in zip(trip.itertuples(), nulls):
        null_sorted[(int(t.s_up), int(t.s_down), int(t.r))] = np.sort(np.abs(x))

    print('[3/4] p-values at N_DRAWS and at the stored N_STORED, BH per run', flush=True)
    rows = []
    for rec in ok:
        key = (int(rec['s_up']), int(rec['s_down']), int(rec['r']))
        srt = null_sorted[key]
        obs_abs = np.abs(rec['obs'])
        k_big, p_big = p_null(obs_abs, srt)
        k_small = np.rint(rec['p_stored'] * N_STORED)
        keep_big = bh_keep(k_big, N_DRAWS)
        keep_small = bh_keep(k_small, N_STORED)
        rows.append(pd.DataFrame({
            'mode': rec['mode'], 'group': rec['group'], 'config': rec['config'], 'cell_line': rec['cell_line'],
            'cs_run_id': rec['cs_run_id'], 'row_id': rec['ids'], 'obs': rec['obs'],
            'p_stored': rec['p_stored'], 'k_big': k_big, 'p_big': p_big,
            'keep_big': keep_big, 'keep_small': keep_small,
            'triplet': f"{key[0]}|{key[1]}|{key[2]}"}))
    rows = pd.concat(rows, ignore_index=True)

    print('[4/4] tables and figures', flush=True)
    summary = []
    for (mode, group, config), g in rows.groupby(['mode', 'group', 'config'], sort=False):
        trips = sorted(g['triplet'].unique())
        pooled = np.concatenate([null_sorted[tuple(int(x) for x in t.split('|'))] for t in trips])
        rec = {'mode': mode, 'disease': group, 'config': config, 'n_runs': g['cs_run_id'].nunique(),
               'n_rows': len(g), 'triplet_s_up_s_down_r': ';'.join(trips)}
        rec.update({f'null_abs_{k}': v for k, v in quantiles(pooled).items()})
        rec.update({f'obs_abs_{k}': v for k, v in quantiles(np.abs(g['obs'])).items()})
        rec.update({
            'frac_p0_N1000': float((g['p_stored'] == 0).mean()),
            'frac_p0_N100k': float((g['k_big'] == 0).mean()),
            'frac_p_le_005_N1000': float((g['p_stored'] <= ALPHA).mean()),
            'frac_p_le_005_N100k': float((g['p_big'] <= ALPHA).mean()),
            'frac_bh05_N1000': float(g['keep_small'].mean()),
            'frac_bh05_N100k': float(g['keep_big'].mean()),
            'n_kept_bh05_N1000': int(g['keep_small'].sum()),
            'n_kept_bh05_N100k': int(g['keep_big'].sum())})
        if mode == 'per_instance' and group in TCGA_VALIDATION_LINE:
            vl = g[g['cell_line'] == TCGA_VALIDATION_LINE[group]]
            rec.update({'validation_line': TCGA_VALIDATION_LINE[group],
                        'n_valline_rows': len(vl),
                        'n_valline_kept_bh05_N1000': int(vl['keep_small'].sum()),
                        'n_valline_kept_bh05_N100k': int(vl['keep_big'].sum())})
        summary.append(rec)
    summary = pd.DataFrame(summary)
    summary.to_csv(OUT_DIR / 'step1_mc_null_saturation_100k.tsv', sep='\t', index=False, float_format='%.6g')

    trip_rows = []
    for t in trip.itertuples():
        key = f'{int(t.s_up)}|{int(t.s_down)}|{int(t.r)}'
        srt = null_sorted[(int(t.s_up), int(t.s_down), int(t.r))]
        users = [r for r in ok if (r['s_up'], r['s_down'], r['r']) == (t.s_up, t.s_down, t.r)]
        rec = {'s_up': int(t.s_up), 's_down': int(t.s_down), 'r': int(t.r),
               'n_runs': len(users), 'n_instances_or_rows': int(sum(r['n_rows'] for r in users)),
               'groups': ';'.join(sorted({f"{r['mode']}:{r['group']}:{r['config']}" for r in users}))}
        rec.update({f'null_abs_{k}': v for k, v in quantiles(srt).items()})
        rec['frac_null_abs_eq_0'] = float((srt == 0).mean())
        trip_rows.append(rec)
    pd.DataFrame(trip_rows).to_csv(OUT_DIR / 'step1_null_by_triplet.tsv', sep='\t', index=False, float_format='%.6g')

    run_rows = pd.DataFrame([{k: r.get(k) for k in ['mode', 'group', 'config', 'cell_line', 'cs_run_id',
                                                 'disease_run', 'n_rows', 's_up', 's_down', 'r', 'n_checked',
                                                 'max_abs_diff_checked', 'status']} for r in recs])
    run_rows.to_csv(OUT_DIR / 'step1_run_triplets.tsv', sep='\t', index=False, float_format='%.6g')

    plot_null_vs_observed(rows, null_sorted, 'per_instance', 'step1_mc_null_vs_observed.png')
    plot_null_vs_observed(rows, null_sorted, 'tsr', 'step1_mc_null_vs_observed_tsr.png')
    print('done:', OUT_DIR, flush=True)


def plot_null_vs_observed(rows, null_sorted, mode, name):
    """Null density (grey) against the observed |RGES| (blue), one panel per disease and configuration."""
    sub = rows[rows['mode'] == mode]
    diseases = list(dict.fromkeys(sub['group']))
    configs = list(dict.fromkeys(sub['config']))
    fig, axes = plt.subplots(len(diseases), len(configs), figsize=(3.0 * len(configs), 2.4 * len(diseases)),
                             squeeze=False, sharex=True)
    edges = np.linspace(0, 1.2, 121)
    for i, dis in enumerate(diseases):
        for j, cfg in enumerate(configs):
            ax = axes[i][j]
            g = sub[(sub['group'] == dis) & (sub['config'] == cfg)]
            ax.grid(True, linestyle='--', color='0.8')
            if len(g) == 0:
                ax.set_axis_off()
                continue
            trips = sorted(g['triplet'].unique())
            pooled = np.concatenate([null_sorted[tuple(int(x) for x in t.split('|'))] for t in trips])
            ax.hist(pooled, bins=edges, density=True, color='0.6', alpha=0.8, label='null')
            ax.hist(np.abs(g['obs']), bins=edges, density=True, histtype='step', color='tab:blue', lw=1.4,
                    label='observed')
            p0 = float((g['k_big'] == 0).mean())
            ax.set_title(f'{dis} {cfg}\nfrac p=0 (N=100k): {p0:.2f}', fontsize=8)
            ax.tick_params(labelsize=7)
            ax.set_yscale('log')
            if i == len(diseases) - 1:
                ax.set_xlabel('|RGES|', fontsize=8)
    axes[0][0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(IMG_DIR / name, dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    sys.exit(main())

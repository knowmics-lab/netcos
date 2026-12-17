"""
bin_chen connectivity score with the MITHrIL disease signature restricted to its significant
items (MITHrIL adjusted p-value <= DISEASE_ADJP_CUTOFF), and its Monte Carlo p-value at
100,000 draws.

Design
------
- Configurations: mith (MITHrIL gene perturbations, column 'Perturbation', p column
  'adj.p.value') and mith_pw (MITHrIL pathway accumulators, 'Corrected Accumulator',
  'Adjusted pValue'). Drug signatures are unchanged (all r items of the configuration).
- Disease signature: the items with adjusted p-value <= DISEASE_ADJP_CUTOFF, then the items
  shared with the drug signature; up = value > 0, down = value < 0. A disease and
  configuration with no up or no down item has no bin_chen score and is reported as such.
- Score: bin_chen RGES as in connectivity_score.bin_chen_connectivity: drug items ranked by
  value (descending, pandas sort_values), positions 1..r, KS statistics of
  connectivity_score.compute_KS, RGES of connectivity_score.calculate_RGES. The same score is
  computed with the unrestricted disease signature as a reproduction check against the
  stored connectivity_score of the case-study runs.
- Null: one seeded sample of N_DRAWS draws per distinct (s_up, s_down, r), with the
  sampler of step1_mc_null_saturation.null_draws (same law as
  connectivity_score.montecarlo_connectivity). p = #{|null| > |obs|} / N_DRAWS;
  filter p' = (k + 1) / (N_DRAWS + 1), Benjamini-Hochberg per run (per-instance: per
  disease, configuration and cell line; TSR: per disease and configuration), keep if
  p_adj <= ALPHA.
- Known-answer check of the null: for N_SHUFFLE_INST instances per disease and
  configuration, the drug item labels are permuted N_SHUFFLE times and the RGES recomputed
  through the same ranking code; the shuffled |RGES| sample is compared with the null by a
  two-sample Kolmogorov-Smirnov test.
- Instances: the per-instance runs listed in tcga_wsRGES_cs_runs_used.tsv and
  <slug>_srges_cs_runs_used.tsv (TCGA BRCA, LIHC, COAD; asthma_GSE152004, ipf, als_NYGC),
  and the pooled 6h_24h TSR rows of the three case studies, resolved through
  loader.load_cs_run.

Outputs
-------
- other_outputs/validations/<slug>/step1b_mith_adjp_cutoff_saturation.tsv: per mode,
  disease and configuration: signature sizes before and after the cutoff, null and
  observed |RGES| quantiles, fraction p = 0, fraction kept by BH at 100,000 draws,
  Spearman correlation with the unrestricted RGES, validation-line retention (TCGA);
  the same fractions of the unrestricted signature from step1_mc_null_saturation_100k.tsv.
- other_outputs/validations/<slug>/step1b_mith_adjp_cutoff_rows.tsv.gz: one row per
  instance or TSR row: unrestricted and restricted RGES, k, p, BH keep.
- other_outputs/validations/<slug>/step1b_mith_adjp_cutoff_shuffle_check.tsv: the
  known-answer check, one row per disease and configuration.
- imgs/validations/<slug>/step1b_mith_adjp_cutoff_null_vs_observed.png: null |RGES|
  density against observed |RGES| after the cutoff, per-instance and TSR.

Usage
-----
    cd src && PYTHONPATH=. python validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/step1b_mith_disease_adjp_cutoff.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '1'

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from joblib import Parallel, delayed
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))

import conf
from loader import load_cs_run, load_single_signature_cs_input
from connectivity_score import compute_KS, calculate_RGES
from case_study import known_drugs as kd
import step1_mc_null_saturation as s1

SLUG = s1.SLUG
OUT_DIR = s1.OUT_DIR
IMG_DIR = s1.IMG_DIR

DISEASE_ADJP_CUTOFF = 0.05
N_DRAWS = 100_000
SEED = 42
ALPHA = 0.05
N_WORKERS = 24            # <= 30 cores on Dionco, one thread each
N_SHUFFLE_INST = 3
N_SHUFFLE = 2000
CONFIGS = ['mith', 'mith_pw']
DISEASES = s1.TCGA_CANCERS + s1.CASE_SLUGS


# ------------------------------------------------------------- signatures

def disease_sets(config):
    """Per disease: (up ids, down ids) of the unrestricted and restricted signature, sizes."""
    mith, lm, pw = kd.TSR_CONFIGS[config]
    uom, id_col, pcol = s1.run_columns(mith, pw)
    out = {}
    for dis in DISEASES:
        d = s1.disease_signature(dis, mith, pw)[[id_col, uom, pcol]].copy()
        d[id_col] = d[id_col].astype(str)
        sig = d[d[pcol] <= DISEASE_ADJP_CUTOFF]
        out[dis] = {
            'all': (d.loc[d[uom] > 0, id_col].to_numpy(), d.loc[d[uom] < 0, id_col].to_numpy()),
            'cut': (sig.loc[sig[uom] > 0, id_col].to_numpy(), sig.loc[sig[uom] < 0, id_col].to_numpy()),
            'n_all': len(d)}
    return out


def drug_positions(drug, uom, id_col):
    """1-based position of every drug item in the descending ranking of rank_genes."""
    srt = drug.sort_values(by=uom, ascending=False).reset_index(drop=True)
    return pd.Series(np.arange(1, len(srt) + 1), index=srt[id_col].astype(str).to_numpy())


def rges_from_pos(pos, up, dn, r):
    """bin_chen RGES from the positions of the disease up and down items (items absent from
    the drug are dropped, as by the common-gene restriction)."""
    vu = pos.reindex(up).dropna().to_numpy(float)
    vd = pos.reindex(dn).dropna().to_numpy(float)
    if len(vu) == 0 or len(vd) == 0:
        return np.nan
    drug_items = np.arange(r)
    au, bu, _, _ = compute_KS(np.arange(len(vu)), vu, drug_items)
    ad, bd, _, _ = compute_KS(np.arange(len(vd)), vd, drug_items)
    return calculate_RGES(au, ad, bu, bd)


def score_chunk(config, folder, ids, sets):
    """Unrestricted and restricted RGES of each instance against every disease."""
    mith, lm, pw = kd.TSR_CONFIGS[config]
    uom, id_col, _ = s1.run_columns(mith, pw)
    rows = []
    for i in ids:
        drug = load_single_signature_cs_input(i, folder, mith=mith, pathway=pw)
        pos = drug_positions(drug, uom, id_col)
        r = len(drug)
        for dis, s in sets.items():
            rows.append((i, dis, r, rges_from_pos(pos, *s['all'], r), rges_from_pos(pos, *s['cut'], r)))
    return rows


def shuffle_chunk(config, folder, i, sets, seed):
    """|RGES| of N_SHUFFLE label permutations of one drug signature, restricted signature."""
    mith, lm, pw = kd.TSR_CONFIGS[config]
    uom, id_col, _ = s1.run_columns(mith, pw)
    drug = load_single_signature_cs_input(i, folder, mith=mith, pathway=pw)
    rng = np.random.default_rng(seed)
    out = {dis: [] for dis in sets}
    for _ in range(N_SHUFFLE):
        d = drug.copy()
        d[id_col] = rng.permutation(d[id_col].to_numpy())
        pos = drug_positions(d, uom, id_col)
        for dis, s in sets.items():
            out[dis].append(abs(rges_from_pos(pos, *s['cut'], len(d))))
    return out


# ------------------------------------------------------------------ runs

def runs(config):
    """(mode, disease, cell_line, cs_run_id, folder, ids, stored scores) for every run of config."""
    mith, lm, pw = kd.TSR_CONFIGS[config]
    idx = s1.drug_dir_index(mith, pw)
    tables = [(conf.BINCHEN_VALIDATION_OUT_DIR / 'tcga_wsRGES_cs_runs_used.tsv', 'cancer', None)]
    tables += [(conf.case_study_paths(s).oout_dir / f'{s}_srges_cs_runs_used.tsv', None, s) for s in s1.CASE_SLUGS]
    out = []
    for path, col, slug in tables:
        used = pd.read_csv(path, sep='\t', dtype=str)
        used = used[used['config'] == config]
        for _, u in used.iterrows():
            dis = u[col] if col else slug
            df, _, _ = load_cs_run(disease=dis, landmark_disease=False, selected_cs_run_id=u['cs_run_id'], verbose=False)
            ids = df['LINCS_id'].astype(str).tolist()
            folders = {idx.get(i) for i in ids}
            assert len(folders) == 1 and None not in folders, (dis, u['cell_line'])
            out.append(('per_instance', dis, u['cell_line'], u['cs_run_id'],
                        conf.CS_DIR / 'input' / 'drug_signature_2025' / folders.pop(), ids,
                        df['connectivity_score'].to_numpy(float)))
    for slug in s1.CASE_SLUGS:
        df, _, rid = load_cs_run(disease=slug, landmark_disease=False, drug_run_id='all', mith=mith,
                                 cs_on_LM=lm, CS_ON_PATHWAYS=pw, CS_METHOD='bin_chen', verbose=False)
        tp = df['pert_id'].astype(str).map(kd.split_pert_id).str[1]
        d = df[tp == '6h_24h']
        out.append(('tsr', slug, 'all drugs', rid, conf.CS_DIR / 'input' / 'drug_signature_2025' / 'all',
                    d['pert_id'].astype(str).tolist(), d['connectivity_score'].to_numpy(float)))
    return out


# ------------------------------------------------------------------ main

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(IMG_DIR, exist_ok=True)
    all_rows, summary, shuffle_rows, null_sorted = [], [], [], {}
    base = pd.read_csv(OUT_DIR / 'step1_mc_null_saturation_100k.tsv', sep='\t')

    for config in CONFIGS:
        sets = disease_sets(config)
        rr = runs(config)
        print(f'[{config}] {len(rr)} runs', flush=True)

        # one scoring task per (folder, ids chunk); every instance scored once against all diseases
        todo = {}
        for mode, dis, cl, rid, folder, ids, _ in rr:
            todo.setdefault(folder, set()).update(ids)
        tasks = []
        for folder, ids in todo.items():
            ids = sorted(ids)
            for j in range(0, len(ids), 500):
                tasks.append((folder, ids[j:j + 500]))
        print(f'[{config}] scoring {sum(len(t[1]) for t in tasks)} signatures in {len(tasks)} tasks', flush=True)
        res = Parallel(n_jobs=N_WORKERS)(delayed(score_chunk)(config, f, ids, sets) for f, ids in tasks)
        sc = {}
        for (folder, _), chunk in zip(tasks, res):
            for i, dis, r, a, c in chunk:
                sc[(str(folder), i, dis)] = (r, a, c)

        # triplets and nulls
        frames = []
        for mode, dis, cl, rid, folder, ids, stored in rr:
            v = np.array([sc[(str(folder), i, dis)] for i in ids], dtype=float)
            frames.append(pd.DataFrame({'mode': mode, 'disease': dis, 'config': config, 'cell_line': cl,
                                        'cs_run_id': rid, 'row_id': ids, 'r': v[:, 0].astype(int),
                                        'stored': stored, 'rges_all': v[:, 1], 'rges_cut': v[:, 2]}))
        rows = pd.concat(frames, ignore_index=True)
        trip = {}
        for dis in DISEASES:
            up, dn = sets[dis]['cut']
            for r in rows.loc[rows['disease'] == dis, 'r'].unique():
                if len(up) and len(dn):
                    trip[(dis, int(r))] = (len(up), len(dn), int(r))
        keys = sorted(set(trip.values()) - set(null_sorted))
        print(f'[{config}] null: {len(keys)} triplets x {N_DRAWS} draws', flush=True)
        nulls = Parallel(n_jobs=min(N_WORKERS, max(1, len(keys))))(
            delayed(s1.null_draws)(su, sd, r, N_DRAWS, SEED) for su, sd, r in keys)
        for k, x in zip(keys, nulls):
            null_sorted[k] = np.sort(np.abs(x))

        rows['triplet'] = [trip.get((d, int(r))) for d, r in zip(rows['disease'], rows['r'])]
        rows['k'] = -1
        rows['p'] = np.nan
        rows['keep'] = False
        for (mode, dis, cl), g in rows.groupby(['mode', 'disease', 'cell_line']):
            t = g['triplet'].iloc[0]
            if t is None:
                continue
            k, p = s1.p_null(np.abs(g['rges_cut'].to_numpy()), null_sorted[t])
            rows.loc[g.index, 'k'] = k
            rows.loc[g.index, 'p'] = p
            rows.loc[g.index, 'keep'] = s1.bh_keep(k, N_DRAWS)
        all_rows.append(rows)

        # known-answer check: label shuffles vs null, restricted signature
        sh_tasks = []
        for mode in ['per_instance', 'tsr']:
            pool = rows[rows['mode'] == mode].drop_duplicates('row_id')
            pick = pool.sample(N_SHUFFLE_INST, random_state=3)
            for _, p in pick.iterrows():
                folder = [x[4] for x in rr if x[0] == mode and x[3] == p['cs_run_id']][0]
                sh_tasks.append((mode, folder, p['row_id']))
        sh = Parallel(n_jobs=min(N_WORKERS, len(sh_tasks)))(
            delayed(shuffle_chunk)(config, f, i, sets, 100 + n) for n, (_, f, i) in enumerate(sh_tasks))
        for dis in DISEASES:
            t = [v for (d, r), v in trip.items() if d == dis]
            if not t:
                continue
            x = np.concatenate([o[dis] for o in sh])
            nul = null_sorted[t[0]]
            ks = stats.ks_2samp(x, nul)
            shuffle_rows.append({'config': config, 'disease': dis, 'triplet_s_up_s_down_r': '|'.join(map(str, t[0])),
                                 'n_shuffles': len(x), 'shuffle_abs_median': float(np.median(x)),
                                 'null_abs_median': float(np.median(nul)),
                                 'shuffle_abs_q95': float(np.quantile(x, .95)), 'null_abs_q95': float(np.quantile(nul, .95)),
                                 'ks_stat': float(ks.statistic), 'ks_p': float(ks.pvalue)})

        # summary
        for (mode, dis), g in rows.groupby(['mode', 'disease'], sort=False):
            up_all, dn_all = sets[dis]['all']
            up, dn = sets[dis]['cut']
            rec = {'mode': mode, 'disease': dis, 'config': config, 'adjp_cutoff': DISEASE_ADJP_CUTOFF,
                   'n_items_signature': sets[dis]['n_all'], 's_up_all': len(up_all), 's_down_all': len(dn_all),
                   's_up_cut': len(up), 's_down_cut': len(dn), 'n_runs': g['cs_run_id'].nunique(), 'n_rows': len(g)}
            cs_runs = g[g['mode'] == 'per_instance'] if dis in s1.CASE_SLUGS else g
            if mode == 'tsr' or dis in s1.CASE_SLUGS:
                rec['max_abs_diff_unrestricted_vs_stored'] = float(np.nanmax(np.abs(g['rges_all'] - g['stored'])))
            else:
                rec['frac_unrestricted_eq_stored'] = float((np.abs(g['rges_all'] - g['stored']) < 1e-9).mean())
            if g['triplet'].iloc[0] is None:
                rec['note'] = 'no up or no down item after the cutoff: no bin_chen score'
                summary.append(rec)
                continue
            nul = np.concatenate([null_sorted[t] for t in g['triplet'].unique()])
            rec.update({f'null_abs_{k}': v for k, v in s1.quantiles(nul).items()})
            rec.update({f'obs_abs_{k}': v for k, v in s1.quantiles(np.abs(g['rges_cut'])).items()})
            rec['frac_p0_N100k'] = float((g['k'] == 0).mean())
            rec['frac_bh05_N100k'] = float(g['keep'].mean())
            rec['n_kept_bh05_N100k'] = int(g['keep'].sum())
            rec['spearman_cut_vs_all'] = float(stats.spearmanr(g['rges_cut'], g['rges_all'])[0])
            b = base[(base['mode'] == mode) & (base['disease'] == dis) & (base['config'] == config)]
            if len(b):
                rec['unrestricted_frac_p0_N100k'] = float(b['frac_p0_N100k'].iloc[0])
                rec['unrestricted_frac_bh05_N100k'] = float(b['frac_bh05_N100k'].iloc[0])
            if mode == 'per_instance' and dis in s1.TCGA_VALIDATION_LINE:
                vl = g[g['cell_line'] == s1.TCGA_VALIDATION_LINE[dis]]
                rec.update({'validation_line': s1.TCGA_VALIDATION_LINE[dis], 'n_valline_rows': len(vl),
                            'n_valline_kept_bh05_N100k': int(vl['keep'].sum())})
            summary.append(rec)

    rows = pd.concat(all_rows, ignore_index=True)
    rows['triplet'] = rows['triplet'].map(lambda t: '' if t is None else '|'.join(map(str, t)))
    rows.to_csv(OUT_DIR / 'step1b_mith_adjp_cutoff_rows.tsv.gz', sep='\t', index=False, float_format='%.8g')
    pd.DataFrame(summary).to_csv(OUT_DIR / 'step1b_mith_adjp_cutoff_saturation.tsv', sep='\t', index=False,
                                 float_format='%.6g')
    pd.DataFrame(shuffle_rows).to_csv(OUT_DIR / 'step1b_mith_adjp_cutoff_shuffle_check.tsv', sep='\t',
                                      index=False, float_format='%.6g')
    plot(rows, null_sorted)
    print('done', flush=True)


def plot(rows, null_sorted):
    """Null |RGES| (grey) against observed |RGES| after the cutoff (blue), per disease, configuration and mode."""
    panels = [(m, c) for m in ['per_instance', 'tsr'] for c in CONFIGS]
    fig, axes = plt.subplots(len(DISEASES), len(panels), figsize=(3.0 * len(panels), 2.2 * len(DISEASES)),
                             squeeze=False)
    for i, dis in enumerate(DISEASES):
        for j, (mode, cfg) in enumerate(panels):
            ax = axes[i][j]
            g = rows[(rows['mode'] == mode) & (rows['disease'] == dis) & (rows['config'] == cfg)]
            if len(g) == 0 or g['triplet'].iloc[0] == '':
                ax.set_axis_off()
                if len(g):
                    ax.text(0.5, 0.5, f'{dis} {cfg}\nno up or no down item', ha='center', fontsize=7,
                            transform=ax.transAxes)
                continue
            nul = np.concatenate([null_sorted[tuple(int(x) for x in t.split('|'))] for t in g['triplet'].unique()])
            obs = np.abs(g['rges_cut'].to_numpy())
            edges = np.linspace(0, max(nul.max(), obs.max()) * 1.02, 80)
            ax.grid(True, linestyle='--', color='0.8')
            ax.hist(nul, bins=edges, density=True, color='0.6', alpha=0.8, label='null')
            ax.hist(obs, bins=edges, density=True, histtype='step', color='tab:blue', lw=1.4, label='observed')
            ax.set_yscale('log')
            ax.set_title(f'{dis} {cfg} ({mode})\nfrac p=0: {(g["k"] == 0).mean():.2f}, '
                         f'BH kept: {g["keep"].mean():.2f}', fontsize=7)
            ax.tick_params(labelsize=6)
            ax.set_xlabel('|RGES|', fontsize=7)
    axes[0][0].legend(fontsize=6)
    fig.suptitle(f'MITHrIL disease signature restricted to adj. p <= {DISEASE_ADJP_CUTOFF}; '
                 f'null of {N_DRAWS:,} draws per (s_up, s_down, r)', fontsize=9)
    fig.tight_layout()
    fig.savefig(IMG_DIR / 'step1b_mith_adjp_cutoff_null_vs_observed.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    sys.exit(main())

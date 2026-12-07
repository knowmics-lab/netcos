"""
Seed sensitivity of the N = 100,000 Monte Carlo null for the filtered (mith_pw_filt) and
unfiltered (mith_pw) per-instance connectivity scores of the case studies.

Design
------
- Rows: the per-instance runs of asthma_GSE152004, ipf and als_NYGC (71 LINCS cell lines),
  filtered runs from step4_mith_pw_filt_runs.tsv (cs_run_id, disease_run_id <disease>_pwfilt) and
  their unfiltered reference runs (ref_cs_run_id). Both use KS positions 1..r.
- Null: step1_mc_null_saturation.null_draws (bin_chen RGES under uniform placement of the
  disease items among the r drug positions), N_DRAWS = 100,000, for each seed in SEEDS and each
  (s_up, s_down, r) triplet.
- Per disease, representation and seed: fraction of rows with p = 0 (|RGES| above every null
  draw), fraction with BH-adjusted p <= 0.05 (BH over the rows of each run on (k + 1) / (N + 1)),
  and the largest |null| draw.

Inputs
------
- other_outputs/validations/<slug>/step4_mith_pw_filt_runs.tsv
- CS runs resolved with loader.load_cs_run (disease and run id)

Outputs
-------
- other_outputs/validations/<slug>/step4b_pwfilt_null_seed_sensitivity.tsv: one row per
  (disease, representation, seed).

Usage
-----
    cd src && PYTHONPATH=. python validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/step4b_pwfilt_null_seed_sensitivity.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '1'

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

import conf
from loader import load_cs_run

sys.path.insert(0, str(Path(__file__).resolve().parent))
from step1_mc_null_saturation import null_draws, bh  # noqa: E402

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
OUT_DIR = conf.OOUT_DIR / 'validations' / SLUG
CASES = ['asthma_GSE152004', 'ipf', 'als_NYGC']
SEEDS = [42, 1, 2, 3, 4]
N_DRAWS = 100_000
ALPHA = 0.05
N_WORKERS = 12


def main():
    runs = pd.read_csv(OUT_DIR / 'step4_mith_pw_filt_runs.tsv', sep='\t')
    runs = runs[(runs['mode'] == 'per_instance') & runs['disease'].isin(CASES)]
    if (runs['ref_reproduced_with'] != '1-based').any():
        raise SystemExit('unfiltered reference runs not all 1-based')
    scores = []  # (disease, representation, triplet, |RGES| array)
    for _, r in runs.iterrows():
        for rep, dis, rid, trip in [
                ('mith_pw_filt', r['disease_run_id'], r['cs_run_id'], (r['s_up_filt'], r['s_down_filt'], r['r_filt'])),
                ('mith_pw', r['disease'], r['ref_cs_run_id'], (r['s_up_all'], r['s_down_all'], r['r_all']))]:
            df, _, _ = load_cs_run(disease=dis, landmark_disease=False, selected_cs_run_id=rid, verbose=False)
            scores.append((r['disease'], rep, tuple(int(x) for x in trip),
                           np.abs(df['connectivity_score'].to_numpy(float))))
    trips = sorted({s[2] for s in scores})
    keys = [(t, sd) for t in trips for sd in SEEDS]
    print(f'{len(scores)} runs; {len(trips)} triplets x {len(SEEDS)} seeds', flush=True)
    draws = Parallel(n_jobs=N_WORKERS, verbose=5)(delayed(null_draws)(t[0], t[1], t[2], N_DRAWS, sd)
                                                  for t, sd in keys)
    nulls = {k: np.sort(np.abs(x)) for k, x in zip(keys, draws)}
    out = []
    for d in CASES:
        for rep in ('mith_pw', 'mith_pw_filt'):
            sub = [s for s in scores if s[0] == d and s[1] == rep]
            for sd in SEEDS:
                n = n0 = nb = 0
                qmax = []
                for _, _, t, a in sub:
                    srt = nulls[(t, sd)]
                    k = len(srt) - np.searchsorted(srt, a, side='right')
                    n += len(a)
                    n0 += int((k == 0).sum())
                    nb += int((bh((k + 1) / (N_DRAWS + 1)) <= ALPHA).sum())
                    qmax.append(srt[-1])
                out.append({'disease': d, 'representation': rep, 'seed': sd, 'n_runs': len(sub), 'n_rows': n,
                            'triplets': ';'.join(sorted({f'{a}|{b}|{c}' for _, _, (a, b, c), _ in sub})),
                            'null_abs_max': float(np.max(qmax)), 'frac_p0': n0 / n, 'frac_bh05': nb / n})
    out = pd.DataFrame(out)
    out.to_csv(OUT_DIR / 'step4b_pwfilt_null_seed_sensitivity.tsv', sep='\t', index=False, float_format='%.6g')
    print(out.groupby(['disease', 'representation'])[['null_abs_max', 'frac_p0', 'frac_bh05']]
          .agg(['min', 'max']).round(4).to_string())


if __name__ == '__main__':
    main()

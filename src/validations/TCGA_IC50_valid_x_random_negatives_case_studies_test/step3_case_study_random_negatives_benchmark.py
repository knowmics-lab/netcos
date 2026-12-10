"""
Model selection among the MITHrIL variants on the three case studies (asthma_GSE152004, ipf,
als_NYGC): approved drugs of each disease (positives) against random drugs without trial
annotation for that disease (negatives).

Design
------
- Variants (only MITHrIL representations are scored): representation in REPRESENTATIONS
  (mith, mith_LM, mith_pw) x drug summarisation in SUMMARIES x connectivity-score p-value filter
  in PFILTERS.
  * Summaries: 'TSR' (drug-collapsed CS run, drug input 'all', pooled 6h_24h rows), 'sRGES'
    (unweighted), 'wsRGES' (weighted by the cell-line similarity weights), 'topline_sRGES' and
    'topline_wsRGES' (sRGES / wsRGES on the top cell lines, median cutoff of
    <slug>_top_cell_lines.tsv). Per-instance summaries use conf.srges_diff_mode = 'corrected'
    and the 64-line weights of the case study (case_study.per_drug_scores.collapse).
  * p-value filters (case_study.cs_pvalue_filter, cs_p_value of the stored CS runs, N_ITER =
    1000, BH over the rows of each CS run): 'none'; 'bh05f' = instances with BH-adjusted p <= 0.05,
    dose/time offsets of the unfiltered instances (frozen); 'bh05' = same instances, offsets
    rebuilt from them. For TSR there are no offsets, so 'bh05f' = 'bh05' and only 'none' and
    'bh05' are scored.
  * Drug key: lower-case alphanumeric name (case_study.known_drugs.key) mapped through ALIAS; a key
    reached by more than one name takes the mean score.
- Positives (POSITIVES): asthma = the 18 drugs labelled 'approved' for Asthma (C0004096) in
  ldddep_pairs_by_trial.tsv; ipf = pirfenidone, nintedanib; als_NYGC = riluzole, edaravone.
- Negative pool of a disease: every drug of the ranking except the positives and the excluded
  drugs: all drugs annotated in ldddep_pairs_by_trial.tsv for the indications of EXCLUDE_IND
  (any label), the KNOWN_DRUGS of the case_conf of the study, and their salt / ester forms (drug
  keys that start with a positive or excluded key of at least MIN_STEM characters, e.g.
  hydrocortisone acetate).
- Universes:
  * 'full': the drugs scored by the variant. A positive absent from the unfiltered, all-line
    ranking of the same representation and summary family (TSR, or per-instance sRGES) is not a
    positive of that variant (structural absence). A positive present there but absent from the
    variant (removed by the p-value filter or not measured on the top lines) counts as not
    recovered: negative-pool fraction q = 1, bottom rank.
  * 'shared': drugs scored by both the unfiltered TSR and the unfiltered per-instance sRGES of
    mith (case-study shared set); positives outside it are dropped, every ranking is restricted
    to it, and the same missing-positive rule applies.
- Metrics of one disease (lower score = stronger reversal = better rank). For positive i with
  score s_i against m negatives: q_i = (#neg < s_i + 0.5 #neg = s_i) / m;
  AUROC = mean_i (1 - q_i); normalised partial AUROC at FPR <= MAX_FPR =
  mean_i max(0, MAX_FPR - q_i) / MAX_FPR; Recall@top f = fraction of positives whose rank
  (1 + negatives and other positives with lower score, ties counted 1/2) is <= f x
  (n_positives + m); median positive percentile = median_i 100 q_i.
- Random negatives: for each disease and variant, B draws of RATIO x n_positives negatives
  without replacement from the pool (capped at the pool size, flagged ratio_capped_at_pool; seed SEED; stratified by disease: every draw has its own
  negatives in each disease). A draw is sampled exactly as the multivariate hypergeometric
  counts of the pool in the bins cut by the positive scores, which fixes every metric.
  'exact' = the whole pool as negatives.
- Aggregation: 'per_disease' = mean over the three diseases of the disease metric (primary);
  'per_positive' = mean over all positives pooled (each against its own disease's negatives,
  identical to pooling after within-disease percentile normalization); 'pooled_raw' = exact
  single-table pooling of all (drug, disease) raw scores across the three diseases into one
  unified ranking without within-disease normalization (tests cross-disease score calibration).
  For MC rows, per draw then mean and 2.5 / 97.5 percentiles over draws.
- Random-positive null (exact scheme): each present positive gets q ~ U(0, 1) independently, missing
  positives keep q = 1, N_NULL draws (seed SEED + 1), same aggregation; one-sided p =
  (1 + #{null >= observed}) / (N_NULL + 1), for AUROC and pAUROC. Under it the expected normalised
  pAUROC at FPR <= 0.10 of a present positive is 0.05.
- Selection rule (universe SELECTION_UNIVERSE = 'shared', where every variant is scored on the same
  positives): eligible variants have per_disease AUROC >= MIN_AUROC; primary metric =
  per_disease normalised pAUROC (FPR <= 0.10), exact. One-standard-error rule: the standard error
  of the best eligible variant is the jackknife over positives (leave one positive out; a
  disease left without positives leaves the mean); among the eligible variants within one SE of
  the best, the one with the lowest COMPLEXITY is selected, ties broken by the primary metric,
  then Recall@top 10%, then AUROC. The random-positive p-value of every variant is also given
  Bonferroni-adjusted over the variants of the universe; selection_status states whether the
  selected variant beats random positives after that adjustment. The same rule on universe
  'full' is reported in a second row.
- Checks run before scoring (the script stops if one fails):
  * synthetic known answer: positives at the most negative scores give AUROC = pAUROC =
    Recall = 1; at the most positive scores AUROC = 0; random scores give mean MC AUROC 0.5;
    exact AUROC equals sklearn roc_auc_score on -score; hypergeometric draws match explicit
    random draws of the negatives (mean AUROC and pAUROC within MC error);
  * reproduction: the unfiltered, 'bh05' and 'bh05f' MITHrIL rankings recomputed here match the
    stored <slug>_drug_rankings*.tsv tables and the unfiltered per-instance scores match
    <slug>_srges_per_drug.tsv (max |score difference|).

Inputs
------
- conf.case_study_paths(slug) outputs of the three case studies (_srges_cs_runs_used.tsv,
  _cell_line_weights.tsv, _top_cell_lines.tsv, stored drug rankings) and the CS runs resolved
  with loader.load_cs_run
- conf.OOUT_DIR/validations/drug_disease_pairs_validation/ldddep_pairs_by_trial.tsv
- src/case_studies/<slug>/case_conf.py (KNOWN_DRUGS)

Outputs (SLUG = TCGA_IC50_valid_x_random_negatives_case_studies_test)
-------
- conf.OOUT_DIR/validations/SLUG/step3_mithril_model_selection.tsv: one row per variant x
  universe x negative scheme (exact, 1:10, 1:50) x aggregation, with the metrics, MC intervals,
  positive coverage, eligibility, Bonferroni p, complexity, rank (per universe) and selection flag
  (per universe).
- conf.OOUT_DIR/validations/SLUG/step3_per_disease_metrics.tsv: one row per variant x universe x
  scheme x disease.
- conf.OOUT_DIR/validations/SLUG/step3_positive_percentiles.tsv: q of every positive per variant
  and universe (exact).
- conf.OOUT_DIR/validations/SLUG/step3_positives_and_pool.tsv: positives, their matched keys and
  the size of the negative pool per disease and variant.
- conf.OOUT_DIR/validations/SLUG/step3_checks.tsv: known-answer and reproduction checks.
- conf.OOUT_DIR/validations/SLUG/selected_mithril_model.tsv: the selected variant (universe
  'shared', is_selection = True) and the variant the same rule picks on universe 'full', with
  the random-positive p-values and selection_status.
- conf.IMG_DIR/validations/SLUG/step3_mithril_model_selection.png

Usage
-----
    cd src && PYTHONPATH=. python validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/step3_case_study_random_negatives_benchmark.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '4'

import importlib.util

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

import conf
from loader import load_cs_run
from case_study import cs_pvalue_filter as pf
from case_study import known_drugs as kd
from case_study import per_drug_scores as pds
from case_study.common import apply_style

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
OUT_DIR = conf.OOUT_DIR / 'validations' / SLUG
IMG_DIR = conf.IMG_DIR / 'validations' / SLUG

CASE_STUDIES = ('asthma_GSE152004', 'ipf', 'als_NYGC')
REPRESENTATIONS = {'mith': (1, 0, 0), 'mith_LM': (1, 1, 0), 'mith_pw': (1, 0, 1)}   # (mith, cs_on_LM, CS_ON_PATHWAYS)
SUMMARIES = {'TSR': None, 'sRGES': 'sRGES_unweighted', 'wsRGES': 'sRGES_weighted',
             'topline_sRGES': 'sRGES_unweighted_top_median', 'topline_wsRGES': 'sRGES_weighted_top_median'}
PFILTERS = ('none', 'bh05f', 'bh05')
COMPLEXITY = {'rep': {'mith': 0, 'mith_LM': 0, 'mith_pw': 0},
              'summary': {'TSR': 0, 'sRGES': 0, 'wsRGES': 1, 'topline_sRGES': 1, 'topline_wsRGES': 2},
              'pfilter': {'none': 0, 'bh05f': 1, 'bh05': 2}}

B = 10_000
SEED = 42
RATIOS = (10, 50)
TOP_FRACS = (0.05, 0.10)
MAX_FPR = 0.10
MIN_STEM = 6          # salt / ester forms: drug keys starting with a positive or excluded key of >= MIN_STEM characters
SELECTION_UNIVERSE = 'shared'
MIN_AUROC = 0.5       # eligibility for the selection
N_NULL = 100_000
PRIMARY = 'pauroc_fpr10'

LDDDEP = conf.OOUT_DIR / 'validations' / 'drug_disease_pairs_validation' / 'ldddep_pairs_by_trial.tsv'
EXCLUDE_IND = {'asthma_GSE152004': ['Asthma', 'Allergic asthma'],
               'ipf': ['Idiopathic Pulmonary Fibrosis', 'Pulmonary Fibrosis'],
               'als_NYGC': ['Amyotrophic Lateral Sclerosis']}
POSITIVE_IND = {'asthma_GSE152004': 'Asthma'}             # positives = 'approved' rows of this indication
POSITIVES_FIXED = {'ipf': ['pirfenidone', 'nintedanib'], 'als_NYGC': ['riluzole', 'edaravone']}
# drug-key aliases (DrugBank / L1000 per-instance / TSR input names of the same compound)
ALIAS = {'beclometasone': 'beclomethasonedipropionate', 'beclometasonedipropionate': 'beclomethasonedipropionate',
         'cortisol': 'hydrocortisone', 'dyphylline': 'diprophylline', 'cromoglicicacid': 'cromoglicicacid',
         'cromolyn': 'cromoglicicacid', 'cromolynsodium': 'cromoglicicacid', 'metaproterenol': 'orciprenaline',
         'salbutamol': 'albuterol', 'levalbuterol': 'albuterol'}


def canon(keys):
    return np.array([ALIAS.get(k, k) for k in keys])


def names_to_keys(names):
    out = []
    for n in names:
        for part in str(n).split('|'):
            out.append(canon(kd.key([part.replace('-', ' ')]))[0])
    return out


# ------------------------------------------------------------------ metrics

def disease_q(pos, neg):
    """Exact negative-pool fractions: L (neg < s), T (neg == s) per positive score (NaN = missing)."""
    neg = np.sort(neg)
    s = pos[~np.isnan(pos)]
    lo = np.searchsorted(neg, s, side='left')
    hi = np.searchsorted(neg, s, side='right')
    return lo.astype(float), (hi - lo).astype(float)


def mc_counts(pos, neg, m, n_draws, rng):
    """Hypergeometric draws of m negatives: arrays L, T of shape (n_draws, n_present)."""
    neg = np.sort(neg)
    s = pos[~np.isnan(pos)]
    u = np.unique(s)
    edges_lo = np.searchsorted(neg, u, side='left')
    edges_hi = np.searchsorted(neg, u, side='right')
    bins = []
    prev = 0
    for a, b in zip(edges_lo, edges_hi):
        bins += [a - prev, b - a]
        prev = b
    bins.append(len(neg) - prev)
    draws = rng.multivariate_hypergeometric(np.array(bins, dtype=np.int64), m, size=n_draws)
    cum = np.cumsum(draws, axis=1)
    j = np.searchsorted(u, s)                      # index of each positive's value in u
    L = cum[:, 2 * j]                              # bins 0..2j inclusive: strictly below u_j
    T = draws[:, 2 * j + 1]
    return L.astype(float), T.astype(float)


def metrics_from_counts(pos, L, T, m):
    """Per-positive q and recall flags (last axis = all positives incl. missing) and disease metrics."""
    present = ~np.isnan(pos)
    s = pos[present]
    n_pos = len(pos)
    shape = L.shape[:-1]
    q = np.ones(shape + (n_pos,))
    q[..., present] = (L + 0.5 * T) / m
    # rank among positives + negatives of the sample
    other_lo = np.array([(s < x).sum() + 0.5 * ((s == x).sum() - 1) for x in s])
    rank = np.full(shape + (n_pos,), np.inf)
    rank[..., present] = 1 + L + 0.5 * T + other_lo
    n_tot = n_pos + m
    rec = {f: (rank <= f * n_tot).astype(float) for f in TOP_FRACS}
    return q, rec


def summarise(q, rec):
    """Metric dict (arrays over the leading axes) from per-positive q and recall flags."""
    out = {'auroc': (1 - q).mean(-1), PRIMARY: (np.maximum(0, MAX_FPR - q) / MAX_FPR).mean(-1),
           'median_pos_percentile': np.median(100 * q, axis=-1)}
    for f, r in rec.items():
        out[f'recall_top{int(round(f * 100))}pct'] = r.mean(-1)
    return out


def null_metrics(miss, agg, rng):
    """Random-positive null of AUROC and pAUROC (exact scheme): every present positive gets q ~ U(0, 1)
    independently, missing positives keep q = 1; N_NULL draws, aggregated as `agg`."""
    qs = []
    for mi in miss:
        q = np.ones((N_NULL, len(mi)))
        q[:, ~mi] = rng.random((N_NULL, int((~mi).sum())))
        qs.append(q)
    f = {'auroc': lambda q: (1 - q).mean(-1), PRIMARY: lambda q: (np.maximum(0, MAX_FPR - q) / MAX_FPR).mean(-1)}
    if agg == 'per_disease':
        return {k: np.mean([fn(q) for q in qs], axis=0) for k, fn in f.items()}
    qa = np.concatenate(qs, axis=1)
    return {k: fn(qa) for k, fn in f.items()}


METRICS = ['auroc', PRIMARY, 'recall_top5pct', 'recall_top10pct', 'median_pos_percentile']


# ------------------------------------------------------------- known answer

def known_answer_checks(rng):
    rows = []
    neg = rng.normal(size=3000)
    pos_best = np.array([-10.0, -9.0, -8.0])
    L, T = disease_q(pos_best, neg)
    q, rec = metrics_from_counts(pos_best, L[None], T[None], len(neg))
    m = summarise(q, rec)
    ok = all(abs(m[k][0] - 1) < 1e-12 for k in ['auroc', PRIMARY, 'recall_top5pct', 'recall_top10pct'])
    rows.append({'check': 'synthetic: positives most negative -> AUROC = pAUROC = Recall = 1', 'value': float(m['auroc'][0]),
                 'pass': ok})
    pos_worst = -pos_best
    L, T = disease_q(pos_worst, neg)
    q, rec = metrics_from_counts(pos_worst, L[None], T[None], len(neg))
    m = summarise(q, rec)
    rows.append({'check': 'synthetic: positives most positive -> AUROC = 0', 'value': float(m['auroc'][0]),
                 'pass': abs(m['auroc'][0]) < 1e-12})
    # exact AUROC vs sklearn on -score (lower score = predicted positive)
    pos = rng.normal(-0.5, 1, size=7)
    pos = np.append(pos, neg[5])     # one tie
    L, T = disease_q(pos, neg)
    q, rec = metrics_from_counts(pos, L[None], T[None], len(neg))
    a = summarise(q, rec)['auroc'][0]
    sk = roc_auc_score(np.r_[np.ones(len(pos)), np.zeros(len(neg))], -np.r_[pos, neg])
    rows.append({'check': 'exact AUROC = sklearn roc_auc_score(-score)', 'value': float(a - sk), 'pass': abs(a - sk) < 1e-12})
    # random positives -> MC AUROC ~ 0.5
    pos_r = rng.normal(size=10)
    vals = []
    for _ in range(50):
        pr = rng.normal(size=10)
        Lm, Tm = mc_counts(pr, neg, 100, 200, rng)
        q, rec = metrics_from_counts(pr, Lm, Tm, 100)
        vals.append(summarise(q, rec)['auroc'].mean())
    v = float(np.mean(vals))
    rows.append({'check': 'synthetic: random positives -> mean MC AUROC 0.5 (50 x 200 draws)', 'value': v,
                 'pass': abs(v - 0.5) < 0.03})
    # hypergeometric draws vs explicit draws of the negatives
    n_d = 20000
    Lm, Tm = mc_counts(pos_r, neg, 50, n_d, rng)
    q, rec = metrics_from_counts(pos_r, Lm, Tm, 50)
    hm = summarise(q, rec)
    ex = np.empty((n_d, len(pos_r)))
    exT = np.zeros_like(ex)
    for b in range(n_d):
        ns = rng.choice(neg, 50, replace=False)
        ex[b] = (ns[None, :] < pos_r[:, None]).sum(1)
    q2, rec2 = metrics_from_counts(pos_r, ex, exT, 50)
    em = summarise(q2, rec2)
    for k in ['auroc', PRIMARY, 'recall_top10pct']:
        d = hm[k].mean() - em[k].mean()
        se = np.sqrt(hm[k].var() / n_d + em[k].var() / n_d)
        rows.append({'check': f'hypergeometric vs explicit draws: mean {k} difference (SE {se:.4f})', 'value': float(d),
                     'pass': abs(d) < 4 * se + 1e-12})
    nul = null_metrics([np.zeros(5, bool)], 'per_disease', rng)
    v = float(nul[PRIMARY].mean())
    rows.append({'check': 'random-positive null: mean pAUROC (FPR <= 0.10) = 0.05', 'value': v, 'pass': abs(v - 0.05) < 0.002})
    v = float(nul['auroc'].mean())
    rows.append({'check': 'random-positive null: mean AUROC = 0.5', 'value': v, 'pass': abs(v - 0.5) < 0.002})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ inputs

def load_case_conf(slug):
    path = conf.CASE_STUDIES_SRC / slug / 'case_conf.py'
    spec = importlib.util.spec_from_file_location(f'case_conf_{slug}', path)
    cc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cc)
    return cc


def to_ranking(drug_key, drug, score):
    r = pd.DataFrame({'drug_key': canon(drug_key), 'drug': drug, 'score': score})
    return r.groupby('drug_key').agg(score=('score', 'mean'), drug=('drug', 'first')).reset_index()


def tsr_rankings(slug):
    """{(rep, pfilter): ranking} of the drug-collapsed runs (pooled 6h_24h), and the raw rows."""
    out, raw = {}, {}
    for rep, (m, lm, pw) in REPRESENTATIONS.items():
        df, _, run_id = load_cs_run(disease=slug, landmark_disease=False, drug_run_id='all', mith=m, cs_on_LM=lm,
                                    CS_ON_PATHWAYS=pw, CS_METHOD='bin_chen', verbose=False)
        dt = df['pert_id'].astype(str).map(kd.split_pert_id)
        df = df.assign(drug=dt.str[0], tp=dt.str[1])
        df = df[df['tp'] == '6h_24h'].reset_index(drop=True)
        df = pd.concat([df, pf.flag(df['cs_p_value'])], axis=1)
        df['drug_key'] = kd.key(df['drug'])
        raw[rep] = (df, run_id)
        for f in ('none', 'bh05'):
            d = df if f == 'none' else df[df['keep_bh05']]
            out[(rep, f)] = to_ranking(d['drug_key'].values, d['drug'].values, d['connectivity_score'].values)
    return out, raw


def instance_rankings(cc):
    """{(rep, summary, pfilter): ranking} of the per-instance summaries, and the CS run ids used."""
    md, weights, top, used = pf.load_inputs(cc)
    top = {'median': top['median']}
    out, runs = {}, []
    for rep in REPRESENTATIONS:
        inst, st = pf.load_instances(cc.P.slug, used, rep)
        runs.append(st)
        frozen = pds.offsets(inst[['LINCS_id', 'connectivity_score']], md)
        for f in PFILTERS:
            keep = None if f == 'none' else inst['keep_bh05']
            t = pf.instance_table(inst, md, weights, top, keep, frozen if f == 'bh05f' else None)
            for summ, coll in SUMMARIES.items():
                if coll is None:
                    continue
                d = t[t['collapse'] == coll]
                out[(rep, summ, f)] = to_ranking(kd.key(d['pert_iname']), d['pert_iname'].values, d['score'].values)
    return out, pd.concat(runs, ignore_index=True)


def reproduction_check(slug, rk):
    """Max |score difference| between the rankings here and the stored case-study tables (raw drug keys)."""
    P = conf.case_study_paths(slug)
    files = {'none': P.oout_dir / f'{slug}_drug_rankings.tsv',
             'bh05': P.oout_dir / f'{slug}_drug_rankings_pvalue_filtered.tsv',
             'bh05f': P.oout_dir / f'{slug}_drug_rankings_pvalue_filtered_frozen_offsets.tsv'}
    names = {'TSR': 'TSR', 'sRGES': 'sRGES', 'wsRGES': 'wsRGES', 'topline_sRGES': 'sRGES_topMed',
             'topline_wsRGES': 'wsRGES_topMed'}
    rows = []
    sp = pd.read_csv(P.oout_dir / f'{slug}_srges_per_drug.tsv', sep='\t')
    worst, n = 0.0, 0
    for (rep, summ, f), r in rk.items():
        if f != 'none' or SUMMARIES[summ] is None:
            continue
        d = sp[(sp['config'] == rep) & (sp['collapse'] == SUMMARIES[summ])]
        s = to_ranking(kd.key(d['pert_iname']), d['pert_iname'].values, d['score'].values).set_index('drug_key')['score']
        j = r.set_index('drug_key')['score'].to_frame('a').join(s.rename('b'), how='outer')
        if j.isna().any().any():
            rows.append({'check': f'reproduction {slug} none {rep}_{summ} vs srges_per_drug: drug sets differ',
                         'value': int(j.isna().any(axis=1).sum()), 'pass': False})
        worst = max(worst, float((j['a'] - j['b']).abs().max()))
        n += 1
    rows.append({'check': f'reproduction {slug} none: max |score diff| vs {slug}_srges_per_drug.tsv over {n} rankings',
                 'value': worst, 'pass': worst < 1e-9 and n > 0})
    for f, path in files.items():
        if not path.exists():
            rows.append({'check': f'reproduction {slug} {f}: not checked, stored table absent ({path.name})',
                         'value': np.nan, 'pass': True})
            continue
        st = pd.read_csv(path, sep='\t', usecols=['ranking', 'drug_key', 'score'], dtype={'drug_key': str})
        st['drug_key'] = canon(st['drug_key'].values)
        st = st.groupby(['ranking', 'drug_key'])['score'].mean()
        worst, n = 0.0, 0
        for (rep, summ, ff), r in rk.items():
            if ff != f:
                continue
            name = f'{rep}_{names[summ]}'
            if name not in st.index.get_level_values(0):
                continue
            s = st.loc[name]
            j = r.set_index('drug_key')['score'].to_frame('a').join(s.rename('b'), how='outer')
            if j.isna().any().any():
                rows.append({'check': f'reproduction {slug} {f} {name}: drug sets differ', 'value': int(j.isna().any(axis=1).sum()),
                             'pass': False})
            worst = max(worst, float((j['a'] - j['b']).abs().max()))
            n += 1
        rows.append({'check': f'reproduction {slug} {f}: max |score diff| over {n} rankings', 'value': worst,
                     'pass': worst < 1e-9 and n > 0})
    return rows


def positives_and_excluded(slug, cc, ld):
    if slug in POSITIVE_IND:
        a = ld[(ld['ind_name'] == POSITIVE_IND[slug]) & (ld['label'] == 'approved')]
        pos = {}
        for _, r in a.drop_duplicates('drug_name').iterrows():
            cands = names_to_keys([r['drug_name']] + str(r['lincs_pert_inames']).split('|'))
            pos[r['drug_name']] = sorted(set(cands))
    else:
        pos = {n: names_to_keys([n]) for n in POSITIVES_FIXED[slug]}
    e = ld[ld['ind_name'].isin(EXCLUDE_IND[slug])]
    excl = set(names_to_keys(e['drug_name'].dropna())) | set(names_to_keys(e['lincs_pert_inames'].dropna()))
    excl |= set(names_to_keys(getattr(cc, 'KNOWN_DRUGS', {}).keys()))
    pos_keys = {k for v in pos.values() for k in v}
    return pos, excl - pos_keys


def pos_scores(r, pos, structural):
    """Score of each positive (NaN = missing), its key, and whether it is a positive of the variant."""
    s = r.set_index('drug_key')['score']
    vals, keys, active = [], [], []
    for name, cands in pos.items():
        k = next((c for c in cands if c in structural), None)
        active.append(k is not None)
        keys.append(k)
        vals.append(s.get(k, np.nan) if k is not None else np.nan)
    return np.array(vals, dtype=float), keys, np.array(active)


# -------------------------------------------------------------------- main

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(IMG_DIR, exist_ok=True)
    assert conf.srges_diff_mode == 'corrected', conf.srges_diff_mode
    rng = np.random.default_rng(SEED)
    null_rng = np.random.default_rng(SEED + 1)
    checks = known_answer_checks(np.random.default_rng(SEED))
    print(checks.to_string(), flush=True)
    if not checks['pass'].all():
        raise SystemExit('known-answer check failed')

    runs = pd.read_csv(conf.cs_log_filename, sep='\t', dtype=str)
    pwfilt = runs[runs['disease_run_id'].isin([f'{s}_pwfilt' for s in CASE_STUDIES])]
    print(f'mith_pw_filt CS runs of the case studies in {conf.cs_log_filename.name}: {len(pwfilt)}', flush=True)

    ld = pd.read_csv(LDDDEP, sep='\t', low_memory=False)
    data, check_rows, pool_rows, run_rows = {}, [], [], []
    for slug in CASE_STUDIES:
        cc = load_case_conf(slug)
        print(f'\n=== {slug}', flush=True)
        tsr, raw = tsr_rankings(slug)
        for rep, (_, rid) in raw.items():
            run_rows.append({'disease': slug, 'route': 'tsr', 'config': rep, 'cell_line': 'all drugs', 'cs_run_id': rid})
        inst, st = instance_rankings(cc)
        run_rows += st.assign(disease=slug)[['disease', 'route', 'config', 'cell_line', 'cs_run_id']].to_dict('records')
        rk = {(rep, 'TSR', f): r for (rep, f), r in tsr.items()}
        rk.update(inst)
        check_rows += reproduction_check(slug, rk)
        pos, excl = positives_and_excluded(slug, cc, ld)
        pos_keys = {k for c in pos.values() for k in c}
        stems = {k for k in pos_keys | excl if len(k) >= MIN_STEM}
        all_keys = set().union(*(set(r['drug_key']) for r in rk.values()))
        salts = {k for k in all_keys - pos_keys - excl if any(k.startswith(st) for st in stems)}
        excl = excl | salts
        print(f'  salt / ester forms of positives or excluded drugs removed from the pool: {sorted(salts)}', flush=True)
        shared = set(rk[('mith', 'TSR', 'none')]['drug_key']) & set(rk[('mith', 'sRGES', 'none')]['drug_key'])
        data[slug] = {'rk': rk, 'pos': pos, 'excl': excl, 'shared': shared}
        print(f'  positives {len(pos)}, excluded from the pool {len(excl)}, shared universe {len(shared)}', flush=True)
    checks = pd.concat([checks, pd.DataFrame(check_rows)], ignore_index=True)
    checks.to_csv(OUT_DIR / 'step3_checks.tsv', sep='\t', index=False, float_format='%.6g')
    print(pd.DataFrame(check_rows).to_string(), flush=True)
    if not checks['pass'].all():
        raise SystemExit('reproduction check failed')
    pd.DataFrame(run_rows).to_csv(OUT_DIR / 'step3_cs_runs_used.tsv', sep='\t', index=False)

    variants = [(rep, summ, f) for rep in REPRESENTATIONS for summ in SUMMARIES for f in PFILTERS
                if not (summ == 'TSR' and f == 'bh05f')]
    schemes = [('exact', None)] + [(f'1:{r}', r) for r in RATIOS]
    dis_rows, pos_rows, agg_rows, pooled_comp_rows = [], [], [], []
    pooled_null_rng = np.random.default_rng(SEED + 2)
    max_pooled_sklearn_diff = 0.0
    for universe in ('full', 'shared'):
        for v in variants:
            rep, summ, f = v
            per_dis_q = {sch: [] for sch, _ in schemes}
            per_dis_rec = {sch: [] for sch, _ in schemes}
            per_dis_metric = {sch: [] for sch, _ in schemes}
            per_dis_miss = []
            per_dis_ps, per_dis_neg = [], []
            neg_stats = {}
            for slug in CASE_STUDIES:
                d = data[slug]
                r = d['rk'][v]
                family = d['rk'][(rep, 'TSR' if summ == 'TSR' else 'sRGES', 'none')]
                structural = set(family['drug_key'])
                if universe == 'shared':
                    r = r[r['drug_key'].isin(d['shared'])]
                    structural &= d['shared']
                ps, keys, active = pos_scores(r, d['pos'], structural)
                ps = ps[active]
                names = [n for n, a in zip(d['pos'], active) if a]
                keys = [k for k, a in zip(keys, active) if a]
                pos_keys = {k for c in d['pos'].values() for k in c}
                neg = r.loc[~r['drug_key'].isin(pos_keys | d['excl']), 'score'].to_numpy()
                pool_rows.append({'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                                  'disease': slug, 'n_drugs_ranked': len(r), 'n_negative_pool': len(neg),
                                  'n_positives': len(ps), 'n_positives_missing': int(np.isnan(ps).sum()),
                                  'positives': ';'.join(names), 'positive_keys': ';'.join(keys),
                                  'positives_structurally_absent': ';'.join(n for n, a in zip(d['pos'], active) if not a)})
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
                        L, T = disease_q(ps, neg)
                        L, T, m = L[None], T[None], len(neg)
                    else:
                        m = min(ratio * len(ps), len(neg))
                        L, T = mc_counts(ps, neg, m, B, rng)
                    q, rec = metrics_from_counts(ps, L, T, m)
                    per_dis_q[sch].append(q)
                    per_dis_rec[sch].append(rec)
                    met = summarise(q, rec)
                    per_dis_metric[sch].append(met)
                    row = {'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                           'scheme': sch, 'disease': slug, 'n_positives': len(ps), 'n_negatives': m,
                           'ratio_capped_at_pool': bool(ratio is not None and m < ratio * len(ps))}
                    for k in METRICS:
                        row[k] = float(met[k].mean())
                        if ratio is not None:
                            row[f'{k}_lo'], row[f'{k}_hi'] = np.percentile(met[k], [2.5, 97.5])
                    dis_rows.append(row)
                    if ratio is None:
                        for n, k, qq in zip(names, keys, q[0]):
                            pos_rows.append({'universe': universe, 'representation': rep, 'summary': summ,
                                             'pfilter': f, 'disease': slug, 'positive': n, 'drug_key': k,
                                             'q_negative_pool': qq, 'missing_from_variant': bool(qq == 1 and k not in set(r['drug_key']))})
            exact_pd, exact_pp = None, None
            for sch, ratio in schemes:
                if not per_dis_metric[sch]:
                    continue
                pd_m = {k: np.mean([m_[k] for m_ in per_dis_metric[sch]], axis=0) for k in METRICS}
                qa = np.concatenate(per_dis_q[sch], axis=-1)
                reca = {fr: np.concatenate([r_[fr] for r_ in per_dis_rec[sch]], axis=-1) for fr in TOP_FRACS}
                pp_m = summarise(qa, reca)
                if ratio is None:
                    exact_pd, exact_pp = pd_m, pp_m
                for agg, mm in (('per_disease', pd_m), ('per_positive', pp_m)):
                    row = {'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                           'variant': f'{rep}|{summ}|{f}', 'scheme': sch, 'aggregation': agg,
                           'n_diseases': len(per_dis_metric[sch]), 'n_positives': qa.shape[-1]}
                    for k in METRICS:
                        row[k] = float(mm[k].mean())
                        if ratio is not None:
                            row[f'{k}_lo'], row[f'{k}_hi'] = np.percentile(mm[k], [2.5, 97.5])
                    if ratio is None:
                        nul = null_metrics(per_dis_miss, agg, null_rng)
                        for k in ('auroc', PRIMARY):
                            row[f'{k}_null_mean'] = float(nul[k].mean())
                            row[f'{k}_p_vs_random_positives'] = float(((nul[k] >= row[k] - 1e-12).sum() + 1) / (N_NULL + 1))
                    if agg == 'per_disease' and ratio is None:
                        # jackknife over positives of the per-disease primary metric
                        qs = [x[0] for x in per_dis_q[sch]]
                        vals = []
                        for di, qd in enumerate(qs):
                            for i in range(len(qd)):
                                parts = [np.delete(qd, i) if dj == di else qq for dj, qq in enumerate(qs)]
                                parts = [p for p in parts if len(p)]
                                vals.append(np.mean([(np.maximum(0, MAX_FPR - p) / MAX_FPR).mean() for p in parts]))
                        vals = np.array(vals)
                        n = len(vals)
                        row[f'{PRIMARY}_jackknife_se'] = float(np.sqrt((n - 1) / n * ((vals - vals.mean()) ** 2).sum()))
                    if ratio is None:
                        miss = np.concatenate(per_dis_miss)
                        row['positive_coverage'] = float(1 - miss.mean())
                    row['complexity'] = (COMPLEXITY['rep'][rep] + COMPLEXITY['summary'][summ] +
                                         COMPLEXITY['pfilter'][f])
                    agg_rows.append(row)
            # True single-table (drug, disease) pooled raw-score aggregation (exact)
            if per_dis_ps:
                ps_all = np.concatenate(per_dis_ps)
                neg_all = np.concatenate(per_dis_neg)
                L_pool, T_pool = disease_q(ps_all, neg_all)
                q_pool, rec_pool = metrics_from_counts(ps_all, L_pool[None], T_pool[None], len(neg_all))
                pooled_m = summarise(q_pool, rec_pool)
                y_true = np.concatenate([np.ones(len(ps_all), dtype=int), np.zeros(len(neg_all), dtype=int)])
                fill_val = float(np.nanmax(neg_all) + 1e6) if len(neg_all) else 1e6
                ps_sk = np.where(np.isnan(ps_all), fill_val, ps_all)
                sk_auroc = float(roc_auc_score(y_true, -np.concatenate([ps_sk, neg_all])))
                max_pooled_sklearn_diff = max(max_pooled_sklearn_diff, abs(float(pooled_m['auroc'].mean()) - sk_auroc))
                miss = np.concatenate(per_dis_miss)
                comp_c = COMPLEXITY['rep'][rep] + COMPLEXITY['summary'][summ] + COMPLEXITY['pfilter'][f]
                prow = {'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                        'variant': f'{rep}|{summ}|{f}', 'scheme': 'exact', 'aggregation': 'pooled_raw',
                        'n_diseases': len(per_dis_ps), 'n_positives': len(ps_all)}
                for k in METRICS:
                    prow[k] = float(pooled_m[k].mean())
                nul_p = null_metrics(per_dis_miss, 'per_positive', pooled_null_rng)
                for k in ('auroc', PRIMARY):
                    prow[f'{k}_null_mean'] = float(nul_p[k].mean())
                    prow[f'{k}_p_vs_random_positives'] = float(((nul_p[k] >= prow[k] - 1e-12).sum() + 1) / (N_NULL + 1))
                prow['positive_coverage'] = float(1 - miss.mean())
                prow['complexity'] = comp_c
                agg_rows.append(prow)
                crow = {'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                        'variant': f'{rep}|{summ}|{f}', 'complexity': comp_c,
                        'n_positives': len(ps_all), 'n_negatives_pooled': len(neg_all),
                        'positive_coverage': float(1 - miss.mean()),
                        'per_disease_auroc': float(exact_pd['auroc'].mean()),
                        'per_positive_auroc': float(exact_pp['auroc'].mean()),
                        'pooled_raw_auroc': float(pooled_m['auroc'].mean()),
                        'pooled_raw_auroc_p': prow['auroc_p_vs_random_positives'],
                        'per_disease_pauroc_fpr10': float(exact_pd[PRIMARY].mean()),
                        'per_positive_pauroc_fpr10': float(exact_pp[PRIMARY].mean()),
                        'pooled_raw_pauroc_fpr10': float(pooled_m[PRIMARY].mean()),
                        'pooled_raw_pauroc_fpr10_p': prow[f'{PRIMARY}_p_vs_random_positives'],
                        'pooled_raw_recall_top5pct': float(pooled_m['recall_top5pct'].mean()),
                        'pooled_raw_recall_top10pct': float(pooled_m['recall_top10pct'].mean()),
                        'pooled_raw_median_pos_percentile': float(pooled_m['median_pos_percentile'].mean())}
                for slug in CASE_STUDIES:
                    med, q25, q75 = neg_stats.get(slug, (np.nan, np.nan, np.nan))
                    crow[f'neg_med_{slug}'] = med
                    crow[f'neg_q25_{slug}'] = q25
                    crow[f'neg_q75_{slug}'] = q75
                pooled_comp_rows.append(crow)
        print(f'universe {universe}: done', flush=True)

    checks = pd.concat([checks, pd.DataFrame([{
        'check': 'pooled_raw AUROC = sklearn roc_auc_score(-score) across 84 universe x variant tables',
        'value': max_pooled_sklearn_diff,
        'pass': bool(max_pooled_sklearn_diff <= 1e-12),
    }])], ignore_index=True)
    checks.to_csv(OUT_DIR / 'step3_checks.tsv', sep='\t', index=False, float_format='%.6g')
    if not checks['pass'].all():
        raise SystemExit('pooled_raw sklearn check failed')
    pd.DataFrame(pooled_comp_rows).to_csv(OUT_DIR / 'step3_pooled_drug_disease_comparison.tsv',
                                          sep='\t', index=False, float_format='%.6g')

    sel = pd.DataFrame(agg_rows)
    dis = pd.DataFrame(dis_rows)
    pd.DataFrame(pool_rows).to_csv(OUT_DIR / 'step3_positives_and_pool.tsv', sep='\t', index=False)
    pd.DataFrame(pos_rows).to_csv(OUT_DIR / 'step3_positive_percentiles.tsv', sep='\t', index=False, float_format='%.6g')
    dis.to_csv(OUT_DIR / 'step3_per_disease_metrics.tsv', sep='\t', index=False, float_format='%.6g')

    # selection: exact, per-disease, primary metric, one-SE rule; universe 'full' = the selection,
    # universe 'shared' (same positives for every variant) reported alongside
    sel_rows, winners = [], {}
    for universe in ('full', 'shared'):
        base = sel[(sel['universe'] == universe) & (sel['scheme'] == 'exact') & (sel['aggregation'] == 'per_disease')]
        n_var = len(base)
        sel.loc[base.index, f'{PRIMARY}_p_bonferroni'] = np.minimum(1, base[f'{PRIMARY}_p_vs_random_positives'] * n_var)
        sel.loc[base.index, 'eligible'] = base['auroc'] >= MIN_AUROC
        base = sel.loc[base.index]
        base = base[base['eligible'].astype(bool)]
        base = base.sort_values([PRIMARY, 'recall_top10pct', 'auroc'], ascending=False)
        best = base.iloc[0]
        thr = best[PRIMARY] - best[f'{PRIMARY}_jackknife_se']
        cand = base[base[PRIMARY] >= thr].sort_values(['complexity', PRIMARY, 'recall_top10pct', 'auroc'],
                                                      ascending=[True, False, False, False])
        winner = cand.iloc[0]
        winners[universe] = winner['variant']
        rank = {v: k + 1 for k, v in enumerate(base['variant'])}
        m = sel['universe'] == universe
        sel.loc[m, 'rank_primary_exact'] = sel.loc[m, 'variant'].map(rank)
        sel.loc[m, 'within_one_se_of_best'] = sel.loc[m, 'variant'].isin(set(cand['variant']))
        sel.loc[m, 'selected'] = sel.loc[m, 'variant'] == winner['variant']
        mc = sel[(sel['universe'] == universe) & (sel['scheme'] == '1:50') & (sel['aggregation'] == 'per_disease')]
        w_mc = mc[mc['variant'] == winner['variant']].iloc[0]
        pw = winner[f'{PRIMARY}_p_vs_random_positives']
        sel_rows.append({
            'universe': universe, 'is_selection': universe == SELECTION_UNIVERSE,
            'selected_variant': winner['variant'], 'representation': winner['representation'],
            'summary': winner['summary'], 'pfilter': winner['pfilter'],
            'selection_metric': f'{PRIMARY} (per_disease, exact)', 'selection_value': winner[PRIMARY],
            'selection_p_vs_random_positives': pw, 'selection_p_bonferroni': winner[f'{PRIMARY}_p_bonferroni'],
            'selection_status': ('beats random positives (Bonferroni p <= 0.05)' if winner[f'{PRIMARY}_p_bonferroni'] <= 0.05
                                 else 'not distinguishable from random positives; pick set by the complexity rule'),
            'positive_coverage': winner['positive_coverage'], 'n_variants_eligible': len(base),
            'auroc': winner['auroc'], 'auroc_p_vs_random_positives': winner['auroc_p_vs_random_positives'],
            'recall_top5pct': winner['recall_top5pct'], 'recall_top10pct': winner['recall_top10pct'],
            'median_pos_percentile': winner['median_pos_percentile'], 'n_positives': winner['n_positives'],
            'complexity': winner['complexity'],
            'best_variant_by_metric': best['variant'], 'best_value': best[PRIMARY],
            'best_p_vs_random_positives': best[f'{PRIMARY}_p_vs_random_positives'],
            'best_p_bonferroni': best[f'{PRIMARY}_p_bonferroni'],
            'best_jackknife_se': best[f'{PRIMARY}_jackknife_se'], 'one_se_threshold': thr,
            'n_variants_within_one_se': len(cand), 'variants_within_one_se': ';'.join(cand['variant']),
            f'{PRIMARY}_mc1to50_mean': w_mc[PRIMARY], f'{PRIMARY}_mc1to50_lo': w_mc[f'{PRIMARY}_lo'],
            f'{PRIMARY}_mc1to50_hi': w_mc[f'{PRIMARY}_hi'],
            'n_variants_scored': n_var, 'mith_pw_filt_runs_available': len(pwfilt), 'B': B, 'seed': SEED})
    sel.to_csv(OUT_DIR / 'step3_mithril_model_selection.tsv', sep='\t', index=False, float_format='%.6g')
    out = pd.DataFrame(sel_rows)
    out.to_csv(OUT_DIR / 'selected_mithril_model.tsv', sep='\t', index=False, float_format='%.6g')
    print('\nselected:', out.T.to_string(), flush=True)
    plot(sel, dis, winners[SELECTION_UNIVERSE], SELECTION_UNIVERSE)


def plot(sel, dis, winner, universe):
    apply_style()
    colours = {'none': '#1f4e9c', 'bh05f': '#c0392b', 'bh05': '#e59866'}
    fig, axes = plt.subplots(1, 3, figsize=(17, 11), gridspec_kw={'width_ratios': [1.4, 1, 1]})
    b = sel[(sel['universe'] == universe) & (sel['aggregation'] == 'per_disease')]
    ex = b[b['scheme'] == 'exact'].sort_values(PRIMARY)
    mc = b[b['scheme'] == '1:50'].set_index('variant').loc[ex['variant']]
    y = np.arange(len(ex))
    ax = axes[0]
    ax.hlines(y + 0.2, mc[f'{PRIMARY}_lo'], mc[f'{PRIMARY}_hi'], color='0.6', lw=1)
    ax.scatter(ex[f'{PRIMARY}_null_mean'], y, marker='x', color='0.4', s=18, zorder=2,
               label='random positives, same missing positives (mean)')
    ax.set_ylim(-0.5, len(ex) - 0.5)
    ax.scatter(ex[PRIMARY], y, c=[colours[f] for f in ex['pfilter']], s=30, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([v.replace('|', ' | ') + (' *' if v == winner else '') +
                        ('' if ok else ' (AUROC < 0.5)') for v, ok in zip(ex['variant'], ex['eligible'].astype(bool))],
                       fontsize=7)
    ax.set_xlabel('pAUROC (FPR <= 0.10, normalised), mean over 3 diseases')
    ax.set_title(f'a) {universe} universe: exact (dot), random negatives 1:50, 95% of draws (bar); * selected', fontsize=10)
    for f, c in colours.items():
        ax.scatter([], [], c=c, label={'none': 'unfiltered', 'bh05f': 'BH <= 0.05 frozen offsets',
                                         'bh05': 'BH <= 0.05 rebuilt offsets'}[f])
    ax.legend(fontsize=8, loc='upper center', bbox_to_anchor=(0.5, -0.05), ncol=2)
    ax.grid(True, ls='--', color='0.8')
    for ax, metric, title in ((axes[1], PRIMARY, 'b) pAUROC (FPR <= 0.10) per disease'),
                              (axes[2], 'median_pos_percentile', 'c) median positive percentile per disease')):
        d = dis[(dis['universe'] == universe) & (dis['scheme'] == 'exact')].copy()
        d['variant'] = d['representation'] + '|' + d['summary'] + '|' + d['pfilter']
        m = d.pivot(index='variant', columns='disease', values=metric).reindex(ex['variant'])[list(CASE_STUDIES)]
        cmap = 'viridis' if metric == PRIMARY else 'viridis_r'
        im = ax.imshow(m.values, aspect='auto', cmap=cmap, origin='lower')
        lo, hi = np.nanmin(m.values), np.nanmax(m.values)
        # viridis is light at its top end: dark labels on the light cells
        frac = (lambda v: (v - lo) / (hi - lo)) if metric == PRIMARY else (lambda v: (hi - v) / (hi - lo))
        light = lambda v: hi > lo and frac(v) > 0.6
        ax.set_xticks(range(len(CASE_STUDIES)))
        ax.set_xticklabels(['asthma', 'IPF', 'ALS'])
        ax.set_yticks(y)
        ax.set_yticklabels([])
        for i in range(m.shape[0]):
            for j in range(m.shape[1]):
                v = m.values[i, j]
                if np.isfinite(v):
                    ax.text(j, i, f'{v:.2f}' if metric == PRIMARY else f'{v:.0f}', ha='center', va='center',
                            fontsize=6, color='k' if light(v) else 'w')
        ax.set_title(title, fontsize=10)
        fig.colorbar(im, ax=ax, fraction=0.04)
    fig.tight_layout()
    fig.savefig(IMG_DIR / 'step3_mithril_model_selection.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    main()

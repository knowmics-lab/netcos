"""
Completeness companion to step3_case_study_random_negatives_benchmark.py:
Evaluates all DEG representations across the three case studies
(asthma_GSE152004, ipf, als_NYGC) on the exact same universes, positives,
clean negative pools, metrics, Monte Carlo schemes (exact, 1:10, 1:50),
aggregations (per_disease, per_positive, pooled_raw), and random-positive null
as the 42-variant MITHrIL benchmark — without modifying selected_mithril_model.tsv
or any step3_mithril_* file.

Variants evaluated (28 total)
-----------------------------
- DEG (corrected offset assignment, srges_diff_mode='corrected'):
  4 per-instance summaries (sRGES, wsRGES, topline_sRGES, topline_wsRGES)
  x 3 p-value filters (none, bh05f, bh05) = 12 variants.
- DEG__binchen_r (Chen 2017 original R offset assignment, srges_diff_mode='binchen_r'):
  4 per-instance summaries x 3 p-value filters = 12 variants.
- DEG | TSR (drug-collapsed before CS; no dose/time offsets):
  2 p-value filters (none, bh05) = 2 variants.
- DEG_LM | TSR (landmark-only TSR; no per-instance DEG_LM runs exist because
  per-instance LINCS profiles are already landmark-only):
  2 p-value filters (none, bh05) = 2 variants.

Outputs (SLUG = TCGA_IC50_valid_x_random_negatives_case_studies_test)
---------------------------------------------------------------------
- step3_deg_model_selection.tsv
- step3_deg_per_disease_metrics.tsv
- step3_deg_positive_percentiles.tsv
- step3_deg_positives_and_pool.tsv
- step3_deg_pooled_drug_disease_comparison.tsv
- step3_deg_cs_runs_used.tsv
- step3_deg_checks.tsv

Usage
-----
    cd src && PYTHONPATH=. python validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/step3b_deg_completeness_benchmark.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '4'

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

import conf
from loader import load_cs_run
from sRGES import compute_sRGES
from case_study import cs_pvalue_filter as pf
from case_study import known_drugs as kd
from case_study import per_drug_scores as pds
from validations.TCGA_IC50_valid_x_random_negatives_case_studies_test.step3_case_study_random_negatives_benchmark import (
    B,
    CASE_STUDIES,
    COMPLEXITY,
    LDDDEP,
    MAX_FPR,
    METRICS,
    MIN_AUROC,
    MIN_STEM,
    N_NULL,
    OUT_DIR,
    PFILTERS,
    PRIMARY,
    RATIOS,
    SEED,
    TOP_FRACS,
    disease_q,
    load_case_conf,
    mc_counts,
    metrics_from_counts,
    null_metrics,
    pos_scores,
    positives_and_excluded,
    summarise,
    to_ranking,
)

TSR_DEG_REPS = {
    'DEG': (0, 0, 0),
    'DEG_LM': (0, 1, 0),
}
INST_SUMMARIES = ('sRGES', 'wsRGES', 'topline_sRGES', 'topline_wsRGES')
DRUG_COL = 'pert_iname'


def deg_tsr_rankings(slug):
    out, raw = {}, {}
    for rep, (m, lm, pw) in TSR_DEG_REPS.items():
        df, _, run_id = load_cs_run(
            disease=slug, landmark_disease=False, drug_run_id='all',
            mith=m, cs_on_LM=lm, CS_ON_PATHWAYS=pw, CS_METHOD='bin_chen', verbose=False
        )
        dt = df['pert_id'].astype(str).map(kd.split_pert_id)
        df = df.assign(drug=dt.str[0], tp=dt.str[1])
        df = df[df['tp'] == '6h_24h'].reset_index(drop=True)
        df = pd.concat([df, pf.flag(df['cs_p_value'])], axis=1)
        df['drug_key'] = kd.key(df['drug'])
        raw[rep] = (df, run_id)
        for f in ('none', 'bh05'):
            d = df if f == 'none' else df[df['keep_bh05']]
            out[(rep, 'TSR', f)] = to_ranking(d['drug_key'].values, d['drug'].values, d['connectivity_score'].values)
    return out, raw


def collapse_mode(inst, md, weights, top_lines, mode, keep=None, frozen=None):
    sub = inst if keep is None else inst[keep]
    x = sub[['LINCS_id', 'connectivity_score']].assign(LINCS_id=sub['LINCS_id'].astype(str)).merge(
        md, left_on='LINCS_id', right_on='id'
    )
    for c in ('pert_dose', 'pert_time', 'connectivity_score'):
        x[c] = pd.to_numeric(x[c], errors='coerce')
    w_top = {c: weights[c] for c in top_lines if c in weights}
    w_top_unw = {c: 1.0 for c in top_lines}

    def run_all():
        res = {}
        for summ, w in (
            ('sRGES', None),
            ('wsRGES', weights),
            ('topline_sRGES', w_top_unw),
            ('topline_wsRGES', w_top),
        ):
            s = compute_sRGES(
                x, score_col='connectivity_score', drug_col=DRUG_COL,
                cell_col='cell_id', cell_line_weights=w, srges_diff_mode=mode
            )
            res[summ] = to_ranking(kd.key(s[DRUG_COL]), s[DRUG_COL].values, s['sRGES'].values)
        return res

    if frozen is None:
        return run_all()
    with pf.frozen_offsets(frozen):
        return run_all()


def deg_instance_rankings(cc):
    md, weights, top, used = pf.load_inputs(cc)
    top_lines = set(top['median'])
    inst, st = pf.load_instances(cc.P.slug, used, 'DEG')
    frozen = pds.offsets(inst[['LINCS_id', 'connectivity_score']], md)

    out = {}
    for rep_lbl, mode in (('DEG', 'corrected'), ('DEG__binchen_r', 'binchen_r')):
        for f in PFILTERS:
            keep = None if f == 'none' else inst['keep_bh05']
            res = collapse_mode(inst, md, weights, top_lines, mode, keep=keep, frozen=frozen if f == 'bh05f' else None)
            for summ, rk in res.items():
                out[(rep_lbl, summ, f)] = rk
    return out, st


def mith_shared_universe(slug, cc):
    """Exact same 3,077-compound shared universe as step3 MITHrIL (mith TSR ∩ mith sRGES)."""
    df_t, _, _ = load_cs_run(
        disease=slug, landmark_disease=False, drug_run_id='all',
        mith=1, cs_on_LM=0, CS_ON_PATHWAYS=0, CS_METHOD='bin_chen', verbose=False
    )
    dt = df_t['pert_id'].astype(str).map(kd.split_pert_id)
    df_t = df_t.assign(drug=dt.str[0], tp=dt.str[1])
    df_t = df_t[df_t['tp'] == '6h_24h']
    tsr_keys = set(to_ranking(kd.key(df_t['drug']), df_t['drug'].values, df_t['connectivity_score'].values)['drug_key'])

    sp = pd.read_csv(cc.P.oout_dir / f'{slug}_srges_per_drug.tsv', sep='\t')
    sp_m = sp[(sp['config'] == 'mith') & (sp['collapse'] == 'sRGES_unweighted')]
    srges_keys = set(to_ranking(kd.key(sp_m[DRUG_COL]), sp_m[DRUG_COL].values, sp_m['score'].values)['drug_key'])
    return tsr_keys & srges_keys


def reproduction_check_deg(slug, rk):
    P = conf.case_study_paths(slug)
    rows = []
    sp = pd.read_csv(P.oout_dir / f'{slug}_srges_per_drug.tsv', sep='\t')
    col_map = {
        'sRGES': 'sRGES_unweighted',
        'wsRGES': 'sRGES_weighted',
        'topline_sRGES': 'sRGES_unweighted_top_median',
        'topline_wsRGES': 'sRGES_weighted_top_median',
    }
    diffs = []
    for summ, coll in col_map.items():
        g = sp[(sp['config'] == 'DEG') & (sp['collapse'] == coll)]
        if g.empty:
            continue
        ref = to_ranking(kd.key(g[DRUG_COL]), g[DRUG_COL].values, g['score'].values).set_index('drug_key')['score']
        cur = rk[('DEG', summ, 'none')].set_index('drug_key')['score']
        sh = cur.index.intersection(ref.index)
        assert len(sh) == len(ref) == len(cur), f'{slug} DEG {summ} key mismatch'
        diffs.append(float((cur.loc[sh] - ref.loc[sh]).abs().max()))
    mx = max(diffs)
    rows.append({
        'check': f'reproduction {slug} DEG corrected none vs {slug}_srges_per_drug.tsv ({len(diffs)} collapses)',
        'value': mx,
        'pass': bool(mx < 1e-12),
    })

    # Verify binchen_r actually differs from corrected where offsets are non-zero
    b_diffs = []
    for summ in ('sRGES', 'wsRGES'):
        a = rk[('DEG', summ, 'none')].set_index('drug_key')['score']
        b = rk[('DEG__binchen_r', summ, 'none')].set_index('drug_key')['score']
        sh = a.index.intersection(b.index)
        b_diffs.append(float((a.loc[sh] - b.loc[sh]).abs().max()))
    rows.append({
        'check': f'offset separation {slug}: max |DEG corrected - DEG binchen_r| > 1e-4',
        'value': max(b_diffs),
        'pass': bool(max(b_diffs) > 1e-4),
    })
    return rows


def main():
    assert conf.srges_diff_mode == 'corrected'
    rng = np.random.default_rng(SEED)
    null_rng = np.random.default_rng(SEED + 1)
    pooled_null_rng = np.random.default_rng(SEED + 2)

    ld = pd.read_csv(LDDDEP, sep='\t', low_memory=False)
    data, check_rows, run_rows = {}, [], []

    for slug in CASE_STUDIES:
        cc = load_case_conf(slug)
        print(f'\n=== {slug}', flush=True)
        tsr, raw = deg_tsr_rankings(slug)
        for rep, (_, rid) in raw.items():
            run_rows.append({'disease': slug, 'route': 'tsr', 'config': rep, 'cell_line': 'all drugs', 'cs_run_id': rid})
        inst_rk, st = deg_instance_rankings(cc)
        run_rows += st.assign(disease=slug)[['disease', 'route', 'config', 'cell_line', 'cs_run_id']].to_dict('records')
        rk = dict(tsr)
        rk.update(inst_rk)
        check_rows += reproduction_check_deg(slug, rk)

        pos, excl = positives_and_excluded(slug, cc, ld)
        pos_keys = {k for c in pos.values() for k in c}
        stems = {k for k in pos_keys | excl if len(k) >= MIN_STEM}
        all_keys = set().union(*(set(r['drug_key']) for r in rk.values()))
        salts = {k for k in all_keys - pos_keys - excl if any(k.startswith(st_s) for st_s in stems)}
        excl = excl | salts
        shared = mith_shared_universe(slug, cc)
        assert len(shared) == 3077, f'Expected 3077 shared drugs for {slug}, got {len(shared)}'
        data[slug] = {'rk': rk, 'pos': pos, 'excl': excl, 'shared': shared}
        print(f'  positives {len(pos)}, excluded {len(excl)}, shared universe {len(shared)}', flush=True)

    pd.DataFrame(run_rows).to_csv(OUT_DIR / 'step3_deg_cs_runs_used.tsv', sep='\t', index=False)

    variants = (
        [('DEG', 'TSR', f) for f in ('none', 'bh05')]
        + [('DEG_LM', 'TSR', f) for f in ('none', 'bh05')]
        + [('DEG', s, f) for s in INST_SUMMARIES for f in PFILTERS]
        + [('DEG__binchen_r', s, f) for s in INST_SUMMARIES for f in PFILTERS]
    )
    schemes = [('exact', None)] + [(f'1:{r}', r) for r in RATIOS]

    pool_rows, dis_rows, pos_rows, agg_rows, pooled_comp_rows = [], [], [], [], []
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
                fam_key = (rep, 'TSR', 'none') if summ == 'TSR' else (rep, 'sRGES', 'none')
                structural = set(d['rk'][fam_key]['drug_key'])
                if universe == 'shared':
                    r = r[r['drug_key'].isin(d['shared'])]
                    structural &= d['shared']
                ps, keys, active = pos_scores(r, d['pos'], structural)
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
                    row = {
                        'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                        'scheme': sch, 'disease': slug, 'n_positives': len(ps), 'n_negatives': m,
                        'ratio_capped_at_pool': bool(ratio is not None and m < ratio * len(ps)),
                    }
                    for k in METRICS:
                        row[k] = float(met[k].mean())
                        if ratio is not None:
                            row[f'{k}_lo'], row[f'{k}_hi'] = np.percentile(met[k], [2.5, 97.5])
                    dis_rows.append(row)
                    if ratio is None:
                        for n, k, qq in zip(names, keys, q[0]):
                            pos_rows.append({
                                'universe': universe, 'representation': rep, 'summary': summ,
                                'pfilter': f, 'disease': slug, 'positive': n, 'drug_key': k,
                                'q_negative_pool': qq,
                                'missing_from_variant': bool(qq == 1 and k not in set(r['drug_key'])),
                            })

            exact_pd, exact_pp = None, None
            comp_c = COMPLEXITY['summary'][summ] + COMPLEXITY['pfilter'][f]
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
                    row = {
                        'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                        'variant': f'{rep}|{summ}|{f}', 'scheme': sch, 'aggregation': agg,
                        'n_diseases': len(per_dis_metric[sch]), 'n_positives': qa.shape[-1],
                    }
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
                        qs = [x[0] for x in per_dis_q[sch]]
                        vals = []
                        for di, qd in enumerate(qs):
                            for i in range(len(qd)):
                                parts = [np.delete(qd, i) if dj == di else qq for dj, qq in enumerate(qs)]
                                parts = [p for p in parts if len(p)]
                                vals.append(np.mean([(np.maximum(0, MAX_FPR - p) / MAX_FPR).mean() for p in parts]))
                        vals = np.array(vals)
                        n_v = len(vals)
                        row[f'{PRIMARY}_jackknife_se'] = float(np.sqrt((n_v - 1) / n_v * ((vals - vals.mean()) ** 2).sum()))
                    if ratio is None:
                        miss = np.concatenate(per_dis_miss)
                        row['positive_coverage'] = float(1 - miss.mean())
                    row['complexity'] = comp_c
                    agg_rows.append(row)

            # Pooled raw single-table (drug, disease)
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
                prow = {
                    'universe': universe, 'representation': rep, 'summary': summ, 'pfilter': f,
                    'variant': f'{rep}|{summ}|{f}', 'scheme': 'exact', 'aggregation': 'pooled_raw',
                    'n_diseases': len(per_dis_ps), 'n_positives': len(ps_all),
                }
                for k in METRICS:
                    prow[k] = float(pooled_m[k].mean())
                nul_p = null_metrics(per_dis_miss, 'per_positive', pooled_null_rng)
                for k in ('auroc', PRIMARY):
                    prow[f'{k}_null_mean'] = float(nul_p[k].mean())
                    prow[f'{k}_p_vs_random_positives'] = float(((nul_p[k] >= prow[k] - 1e-12).sum() + 1) / (N_NULL + 1))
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
                    'per_disease_pauroc_fpr10': float(exact_pd[PRIMARY].mean()),
                    'per_positive_pauroc_fpr10': float(exact_pp[PRIMARY].mean()),
                    'pooled_raw_pauroc_fpr10': float(pooled_m[PRIMARY].mean()),
                    'pooled_raw_pauroc_fpr10_p': prow[f'{PRIMARY}_p_vs_random_positives'],
                    'pooled_raw_recall_top5pct': float(pooled_m['recall_top5pct'].mean()),
                    'pooled_raw_recall_top10pct': float(pooled_m['recall_top10pct'].mean()),
                    'pooled_raw_median_pos_percentile': float(pooled_m['median_pos_percentile'].mean()),
                }
                for slug in CASE_STUDIES:
                    med, q25, q75 = neg_stats.get(slug, (np.nan, np.nan, np.nan))
                    crow[f'neg_med_{slug}'] = med
                    crow[f'neg_q25_{slug}'] = q25
                    crow[f'neg_q75_{slug}'] = q75
                pooled_comp_rows.append(crow)
        print(f'universe {universe}: done', flush=True)

    check_rows.append({
        'check': f'pooled_raw AUROC = sklearn roc_auc_score(-score) across {2 * len(variants)} universe x variant tables',
        'value': max_pooled_sklearn_diff,
        'pass': bool(max_pooled_sklearn_diff <= 1e-12),
    })
    checks_df = pd.DataFrame(check_rows)
    checks_df.to_csv(OUT_DIR / 'step3_deg_checks.tsv', sep='\t', index=False, float_format='%.6g')
    print('\n=== CHECKS ===\n' + checks_df.to_string(index=False), flush=True)
    if not checks_df['pass'].all():
        raise SystemExit('DEG benchmark check failed')

    sel = pd.DataFrame(agg_rows)
    for universe in ('full', 'shared'):
        base = sel[(sel['universe'] == universe) & (sel['scheme'] == 'exact') & (sel['aggregation'] == 'per_disease')]
        sel.loc[base.index, f'{PRIMARY}_p_bonferroni'] = np.minimum(1, base[f'{PRIMARY}_p_vs_random_positives'] * len(base))
        sel.loc[base.index, 'eligible'] = base['auroc'] >= MIN_AUROC

    pd.DataFrame(pool_rows).to_csv(OUT_DIR / 'step3_deg_positives_and_pool.tsv', sep='\t', index=False)
    pd.DataFrame(pos_rows).to_csv(OUT_DIR / 'step3_deg_positive_percentiles.tsv', sep='\t', index=False, float_format='%.6g')
    pd.DataFrame(dis_rows).to_csv(OUT_DIR / 'step3_deg_per_disease_metrics.tsv', sep='\t', index=False, float_format='%.6g')
    sel.to_csv(OUT_DIR / 'step3_deg_model_selection.tsv', sep='\t', index=False, float_format='%.6g')
    pd.DataFrame(pooled_comp_rows).to_csv(
        OUT_DIR / 'step3_deg_pooled_drug_disease_comparison.tsv', sep='\t', index=False, float_format='%.6g'
    )

    for u in ('shared', 'full'):
        print(f'\n=== UNFILTERED DEG RESULTS ({u.upper()}, exact, per_disease) ===')
        sub = sel[(sel['universe'] == u) & (sel['scheme'] == 'exact') & (sel['aggregation'] == 'per_disease') & (sel['pfilter'] == 'none')]
        pr = sel[(sel['universe'] == u) & (sel['scheme'] == 'exact') & (sel['aggregation'] == 'pooled_raw') & (sel['pfilter'] == 'none')].set_index('variant')['auroc']
        pp = sel[(sel['universe'] == u) & (sel['scheme'] == 'exact') & (sel['aggregation'] == 'per_positive') & (sel['pfilter'] == 'none')].set_index('variant')['auroc']
        sub = sub.assign(per_pos_auroc=sub['variant'].map(pp), pooled_raw_auroc=sub['variant'].map(pr))
        cols = ['variant', 'auroc', 'auroc_p_vs_random_positives', 'per_pos_auroc', 'pooled_raw_auroc', PRIMARY, f'{PRIMARY}_p_vs_random_positives', 'recall_top10pct', 'median_pos_percentile']
        print(sub.sort_values('auroc', ascending=False)[cols].round(3).to_string(index=False))


if __name__ == '__main__':
    main()

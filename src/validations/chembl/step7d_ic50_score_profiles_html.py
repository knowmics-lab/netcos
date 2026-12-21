"""
Interactive per-panel profile of drug IC50 and every per-drug score of the TCGA IC50 benchmark, with the
score-IC50 correlations recomputed within cytotoxic and non-cytotoxic drugs.

Design
------
- One view per validation panel of the TCGA IC50 benchmark (cancer signature -> cell line, IC50 source).
- Drug class from the Broad Drug Repurposing Hub MoA annotation (`moa`). A LINCS pert_iname is matched to a Hub
  name exactly (case-insensitive), else by the name without hyphens and spaces when that key is unique in the
  Hub, else through HUB_SYNONYMS (LINCS name -> Hub name, for code names and synonyms).
  'cytotoxic' = at least one MoA in CYTOTOXIC_MOA (classical cytotoxic mechanisms: DNA damage and synthesis,
  topoisomerase, microtubules, antimetabolites, protein synthesis, RNA polymerase, proteasome);
  'non_cytotoxic' = annotated with MoAs none of which is in CYTOTOXIC_MOA; 'unannotated' = no Hub match
  (excluded from both classes). CLASS_OVERRIDES fixes the class of named drugs: non-anticancer drugs (anti-infectives,
  disulfiram) whose Hub MoA is in CYTOTOXIC_MOA (-> non_cytotoxic), cytotoxic drugs with a non-cytotoxic or
  missing Hub MoA (-> cytotoxic); the class table records the match type and the class source.
- x axis: the drugs of the panel with an IC50 and a score, ordered by increasing IC50; a selector restricts
  the view to all drugs, annotated drugs (cytotoxic + non-cytotoxic), cytotoxic or non-cytotoxic drugs.
- Left y axis: IC50 (nM, log scale), markers coloured by drug class.
- Right y axis: every per-drug score available for the panel, one trace per model (representation x
  collapse): wsRGES, sRGES_all, topline_wsRGES, topline_sRGES, the single validation-line collapses srges,
  srges_71off and best, best_all, wsRGES_chen2017w, TSR; the published Chen 2017 sRGES and the 58-line
  `binchen_r` DEG scores. On HUH7 panels the validation-line collapses (computed on HEPG2) are not shown.
- LMDIS_REPS are the configurations scored against the landmark-only disease signature `<cancer>_LM`
  (step7e_lmdis_per_drug.py), which exist only on the validation line and only for the MITHrIL
  configurations; they appear on the panels of BRCA, LIHC and COAD with the collapses srges and best.
- Each model has its own scale; a selector switches the right axis between per-model min-max rescaling to
  [0, 1] (over all drugs of the panel), per-model rank percentile, and raw score. The hover shows the raw score.
- Statistic, per panel x model x drug class (all, annotated = cytotoxic + non_cytotoxic, cytotoxic,
  non_cytotoxic): Spearman rho(score, IC50) on the drugs with both values, two-sided p, 95% paired-bootstrap CI
  (step-7 bootstrap); NaN when n < MIN_N_CLASS; BH q over the cytotoxic and non_cytotoxic rows.
  Positive rho = more negative score with lower IC50.
- Class effect, per panel x model with >= MIN_N_CLASS drugs in each class (annotated drugs):
  class-adjusted rho = partial Spearman of score and IC50 given the class (Pearson correlation of the ranks
  after subtracting each class's mean rank; t test with n - 3 df); delta = rho(non_cytotoxic) - rho(cytotoxic)
  with a two-sided permutation p (class labels permuted N_PERM times, class sizes fixed); BH q over models for
  both p values.
- Legend entries carry n and rho of the selected class; the annotated view also carries the class-adjusted rho,
  the class views the permutation p of delta.
- Below the plot, a sortable table of the selected panel: one row per model with rho on all drugs, rho on the
  annotated drugs, class-adjusted rho (p, BH q), rho within each class (n) and delta (permutation p, BH q);
  clicking a row shows that model alone in the plot.

Inputs
------
Same as `step7_tcga_ic50_comparison.py` (conf.BINCHEN_VALIDATION_OUT_DIR per-drug tables, SD8.xlsx,
LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv, lincs_cancer_sRGES.csv); conf.DATA_DIR/repurposing_hub/
repurposing_drugs_20200324.txt.

Outputs
-------
- conf.IMG_DIR/validations/chembl/step7d_ic50_score_profiles.html (self-contained data; plotly.js from CDN)
- conf.BINCHEN_VALIDATION_OUT_DIR/step7d_drug_cytotoxic_class.tsv (pert_iname, Hub name, match type, MoA,
  class, class source, for every IC50 drug)
- conf.BINCHEN_VALIDATION_OUT_DIR/step7d_ic50_by_cytotoxic_class.tsv (one row per panel x model x class)
- conf.BINCHEN_VALIDATION_OUT_DIR/step7d_ic50_class_effect.tsv (one row per panel x model: class-adjusted rho,
  delta and permutation p, BH q)

Usage
-----
    cd src && PYTHONPATH=. python validations/chembl/step7d_ic50_score_profiles_html.py
"""

import json

import numpy as np
import pandas as pd
from scipy.stats import rankdata, t as t_dist

import conf
from validations.chembl.step7_tcga_ic50_comparison import (
    ALL_COLLAPSES, OUT_DIR, IMG_DIR, PANELS, REP_COLORS, REPS_ORDER, load_binchen_published,
    load_coverage_ic50, load_sd8_ic50, rho_ci, series, _rho_rows)

OUT_HTML = IMG_DIR / 'step7d_ic50_score_profiles.html'
HUB_FILE = conf.DATA_DIR / 'repurposing_hub' / 'repurposing_drugs_20200324.txt'
MIN_N_CLASS = 5
CLASSES = ['all', 'annotated', 'cytotoxic', 'non_cytotoxic']
N_PERM = 5000
SEED = 11
CYTOTOXIC_MOA = {
    'topoisomerase inhibitor', 'tubulin polymerization inhibitor', 'microtubule inhibitor',
    'DNA synthesis inhibitor', 'DNA alkylating agent', 'DNA inhibitor', 'DNA replication inhibitor',
    'DNA directed DNA polymerase inhibitor', 'ribonucleotide reductase inhibitor',
    'dihydrofolate reductase inhibitor', 'thymidylate synthase inhibitor', 'purine antagonist',
    'adenosine deaminase inhibitor', 'DNA methyltransferase inhibitor', 'protein synthesis inhibitor',
    'RNA polymerase inhibitor', 'proteasome inhibitor', 'microtubule stabilizing agent',
}
HUB_SYNONYMS = {  # LINCS pert_iname -> Hub pert_iname
    'fluorouracil': '5-fluorouracil', 'BRD-K63784565': '10-hydroxycamptothecin', 'NPI-2358': 'plinabulin',
    'MLN-4924': 'pevonedistat', 'ON-01910': 'rigosertib', 'SR-48692': 'meclinertant', 'TG-101348': 'fedratinib',
    'XMD-1150': 'LRRK2-IN-1', 'alpha-tocopherol': 'alpha-tochopherol', 'aminosalicylic-acid': 'aminosalicylate',
    'rifampicin': 'rifampin', 'AZD-1152HQPA': 'barasertib-HQPA',
}
CLASS_OVERRIDES = {
    # non-anticancer drugs whose Hub MoA is in CYTOTOXIC_MOA (anti-infectives; disulfiram, alcohol-use drug)
    'enoxacin': 'non_cytotoxic', 'penciclovir': 'non_cytotoxic', 'primaquine': 'non_cytotoxic',
    'pyrimethamine': 'non_cytotoxic', 'artemisinin': 'non_cytotoxic', 'artesunate': 'non_cytotoxic',
    'suramin': 'non_cytotoxic', 'disulfiram': 'non_cytotoxic', 'rifampicin': 'non_cytotoxic',
    # cytotoxic agents with a non-cytotoxic or missing Hub MoA
    'thiotepa': 'cytotoxic',     # alkylating agent (Hub: cytochrome P450 inhibitor)
    'tegafur': 'cytotoxic',      # fluorouracil prodrug, not in the Hub
    'ellipticine': 'cytotoxic',  # DNA intercalator / topoisomerase II inhibitor, not in the Hub
}
SINGLE_LINE = {'sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL'}
# Configurations scored against the landmark-only disease signature `<cancer>_LM` (step7e): only the
# validation-line collapses exist, and only for the MITHrIL configurations (the landmark filter of the
# disease signature leaves a DEG configuration unchanged).
LMDIS_REPS = ['mith_LMdisease', 'mith_LM_LMdisease', 'mith_pw_LMdisease']
LMDIS_COLORS = {'mith_LMdisease': '#16a085', 'mith_LM_LMdisease': '#7f8c8d', 'mith_pw_LMdisease': '#d35400',
                'baseline_n_instances_64lines': '#111827', 'baseline_n_instances_matched_line': '#4b5563'}
SYMBOLS = {'wsRGES': 'circle', 'sRGES_all': 'square', 'topline_wsRGES': 'diamond', 'topline_sRGES': 'diamond-open',
           'sRGES_MBL': 'star', 'sRGES_MBL_71off': 'star-diamond', 'best_MBL': 'star-open', 'best_all': 'triangle-up',
           'wsRGES_chen2017w': 'circle-open', 'TSR': 'x', 'sRGES_published': 'hexagon', 'n_instances': 'cross'}
DEFAULT_ON = {('BinChen2017_published', 'sRGES_published'), ('baseline_n_instances_64lines', 'n_instances'),
              ('baseline_n_instances_matched_line', 'n_instances'), ('DEG', 'wsRGES'), ('DEG', 'sRGES_MBL'),
              ('mith', 'sRGES_MBL'), ('mith_LM', 'sRGES_MBL')}


def load_hub():
    hub = pd.read_csv(HUB_FILE, sep='	', comment='!').dropna(subset=['moa'])
    hub['pert_iname'] = hub['pert_iname'].astype(str)
    hub['key'] = hub['pert_iname'].str.lower()
    assert not hub['key'].duplicated().any()
    hub['nkey'] = hub['key'].str.replace(r'[- ]', '', regex=True)
    return hub


def match_hub(d, hub):
    """(hub name, moa, match type) of a LINCS pert_iname."""
    m = hub[hub['key'] == d.lower()]
    if len(m) == 1:
        return m['pert_iname'].iloc[0], m['moa'].iloc[0], 'exact'
    m = hub[hub['nkey'] == d.lower().replace('-', '').replace(' ', '')]
    if len(m) == 1:
        return m['pert_iname'].iloc[0], m['moa'].iloc[0], 'normalized'
    if d in HUB_SYNONYMS:
        m = hub[hub['key'] == HUB_SYNONYMS[d].lower()]
        assert len(m) == 1, d
        return m['pert_iname'].iloc[0], m['moa'].iloc[0], 'synonym'
    return None, None, 'none'


def drug_class(drugs, hub):
    rows = []
    for d in sorted(drugs):
        name, m, how = match_hub(d, hub)
        if m is None:
            c = 'unannotated'
        else:
            c = 'cytotoxic' if set(m.split('|')) & CYTOTOXIC_MOA else 'non_cytotoxic'
        src = 'hub' if m is not None else 'none'
        if d in CLASS_OVERRIDES:
            c, src = CLASS_OVERRIDES[d], 'override'
        rows.append({'pert_iname': d, 'hub_name': name, 'match': how, 'moa': m, 'drug_class': c,
                     'class_source': src})
    return pd.DataFrame(rows).set_index('pert_iname')


def bh(p):
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    if ok.any():
        v = p[ok]
        o = np.argsort(v)
        r = v[o] * len(v) / np.arange(1, len(v) + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        out = np.empty_like(v)
        out[o] = np.minimum(r, 1)
        q[ok] = out
    return q


def class_effect(s, ic50, cls):
    """Class-adjusted rho and permutation test of rho(non) - rho(cyto) on the annotated drugs."""
    c = cls['drug_class']
    i = s.index.intersection(ic50.index).intersection(c.index[c != 'unannotated']).sort_values()
    g = (c[i] == 'cytotoxic').values
    nc, nn = int(g.sum()), int((~g).sum())
    out = {'n_cytotoxic': nc, 'n_non_cytotoxic': nn}
    if nc < MIN_N_CLASS or nn < MIN_N_CLASS:
        return out
    a, y = s[i].values, ic50[i].values
    ra, ry = rankdata(a), rankdata(y)
    res = lambda r: r - np.where(g, r[g].mean(), r[~g].mean())
    xa, xy = res(ra), res(ry)
    pr = float((xa * xy).sum() / np.sqrt((xa ** 2).sum() * (xy ** 2).sum()))
    df = len(i) - 3
    tt = pr * np.sqrt(df / max(1 - pr ** 2, 1e-12))
    rho2 = lambda A, Y: _rho_rows(A, Y)
    d0 = float(rho2(a[None, ~g], y[None, ~g])[0] - rho2(a[None, g], y[None, g])[0])
    perm = np.argsort(np.random.default_rng([SEED, len(i), nc]).random((N_PERM, len(i))), axis=1)
    ic_, in_ = perm[:, :nc], perm[:, nc:]
    ds = rho2(a[in_], y[in_]) - rho2(a[ic_], y[ic_])
    out.update({'rho_class_adjusted': pr, 'p_class_adjusted': float(2 * t_dist.sf(abs(tt), df)),
                'delta_non_minus_cyto': d0,
                'perm_p_delta': float((np.sum(np.abs(ds) >= abs(d0) - 1e-12) + 1) / (N_PERM + 1))})
    return out


def trace(name, cfg, coll, s, ic50, order, cls, meta, stats, effects):
    i = s.index.intersection(ic50.index)
    if len(i) < 3:
        return None
    tag = ' (validation line)' if coll in SINGLE_LINE else ''
    eff = {**meta, 'config': cfg, 'collapse': coll, 'model': f'{cfg} | {coll}', **class_effect(s, ic50, cls)}
    effects.append(eff)
    fmt = lambda v: 'n/a' if v is None or np.isnan(v) else f'{v:.2f}'
    labels = {}
    for k in CLASSES:
        if k == 'all':
            drugs = ic50.index
        elif k == 'annotated':
            drugs = cls.index[cls['drug_class'] != 'unannotated']
        else:
            drugs = cls.index[cls['drug_class'] == k]
        n, r, p, lo, hi = rho_ci(s, ic50[ic50.index.intersection(drugs)])
        if k != 'all' and n < MIN_N_CLASS:
            r = p = lo = hi = np.nan
        stats.append({**meta, 'config': cfg, 'collapse': coll, 'model': f'{cfg} | {coll}', 'drug_class': k,
                      'n_drugs': n, 'spearman_r': r, 'spearman_pval': p, 'r_ci_lo': lo, 'r_ci_hi': hi})
        labels[k] = f'{name}{tag} · n={n} · ρ={fmt(r)}'
        if k == 'annotated':
            labels[k] += f' · ρ|class={fmt(eff.get("rho_class_adjusted", np.nan))}'
        elif k != 'all':
            pp = eff.get('perm_p_delta', np.nan)
            labels[k] += ' · Δ p=' + ('n/a' if np.isnan(pp) else f'{pp:.3f}')
    raw = s.reindex(order)
    v = raw.dropna()
    mm = (raw - v.min()) / (v.max() - v.min()) if v.max() > v.min() else raw * 0
    rk = pd.Series(np.nan, index=order)
    rk[v.index] = (rankdata(v.values) - 1) / max(len(v) - 1, 1)
    js = lambda x: [None if pd.isna(a) else round(float(a), 10) for a in x]
    return {'labels': labels, 'cfg': cfg, 'coll': coll,
            'color': LMDIS_COLORS.get(cfg, REP_COLORS.get(cfg, '#7f8c8d')), 'symbol': SYMBOLS.get(coll, 'circle'),
            'on': (cfg, coll) in DEFAULT_ON, 'raw': js(raw), 'minmax': js(mm), 'rank': js(rk)}


def main():
    tcga = pd.read_csv(OUT_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', sep='\t')
    luma = pd.read_csv(OUT_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', sep='\t')
    bcr_tcga = pd.read_csv(OUT_DIR / 'tcga_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')
    bcr_luma = pd.read_csv(OUT_DIR / 'brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')
    for d in (bcr_tcga, bcr_luma):
        if 'config' not in d:
            d['config'] = 'DEG'
    cov = pd.read_csv(OUT_DIR / 'LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv', sep='\t')
    bc = {c: load_binchen_published(c) for c in ('BRCA', 'LIHC', 'COAD')}
    ic50s = {
        'BRCA_LumA__MCF7__SD8': load_sd8_ic50('BRCA', 'MCF7'),
        'BRCA__MCF7__SD8': load_sd8_ic50('BRCA', 'MCF7'),
        'COAD__HT29__SD8': load_sd8_ic50('COAD', 'HT29'),
        'LIHC__HUH7__SD8': load_coverage_ic50(cov, 'sd8_huh7_ic50_median_nM'),
        'LIHC__HUH7__ChEMBL37': load_coverage_ic50(cov, 'chembl_huh7_ic50_median_nM'),
        'LIHC__HEPG2__SD8': load_coverage_ic50(cov, 'sd8_hepg2_ic50_median_nM'),
        'LIHC__HEPG2__ChEMBL37': load_coverage_ic50(cov, 'chembl_hepg2_ic50_median_nM'),
    }

    cls = drug_class(set().union(*[set(v.index) for v in ic50s.values()]), load_hub())
    cls.to_csv(OUT_DIR / 'step7d_drug_cytotoxic_class.tsv', sep='\t')
    print('drug classes (all IC50 drugs):', cls['drug_class'].value_counts().to_dict(),
          '| match:', cls['match'].value_counts().to_dict(), flush=True)

    panels, stats, effects = [], [], []
    for pid, cancer, line, src, role, label in PANELS:
        if cancer == 'BRCA_LumA':
            sc, bcr, ref = luma[luma['cancer'] == 'BRCA_LumA'], bcr_luma, bc['BRCA']
        else:
            sc, bcr, ref = tcga[tcga['cancer'] == cancer], bcr_tcga[bcr_tcga['cancer'] == cancer], bc[cancer]
        ic50 = ic50s[pid]
        scored = set(sc['pert_iname'].astype(str)) | set(ref.index)
        ic50 = ic50[ic50.index.isin(scored)].sort_values()
        order = list(ic50.index)
        meta = {'panel': pid, 'cancer': cancer, 'cell_line': line, 'ic50_source': src, 'panel_role': role}
        args = (ic50, order, cls, meta, stats, effects)
        traces = [trace('Chen 2017 published | sRGES', 'BinChen2017_published', 'sRGES_published', ref, *args)]
        # Trivial LINCS profiling-depth baselines (-n_instances so higher instance count = more negative = stronger reversal)
        for bname, bcoll, blbl in (
            ('baseline_n_instances_64lines', 'wsRGES', 'Baseline: n_instances (64 lines)'),
            ('baseline_n_instances_matched_line', 'sRGES_MBL', 'Baseline: n_instances (matched line)'),
        ):
            if bname == 'baseline_n_instances_matched_line' and line == 'HUH7':
                continue
            bsub = sc[(sc['config'] == 'DEG') & (sc['collapse'] == bcoll)]
            if len(bsub):
                bs = -bsub.set_index(bsub['pert_iname'].astype(str))['n_instances'].astype(float)
                bs = bs[~bs.index.duplicated(keep='first')]
                traces.append(trace(blbl, bname, 'n_instances', bs, *args))
        bcr_colls = (
            ('wsRGES', 'sRGES_all', 'wsRGES_chen2017w', 'topline_wsRGES', 'topline_sRGES')
            if line == 'HUH7'
            else ('wsRGES', 'sRGES_MBL', 'sRGES_MBL_71off', 'sRGES_all', 'wsRGES_chen2017w', 'topline_wsRGES', 'topline_sRGES')
        )
        for coll in bcr_colls:
            s = series(bcr, 'DEG', coll)
            s.index = s.index.astype(str)
            traces.append(trace(f'DEG binchen_r | {coll}', 'DEG__binchen_r', coll, s, *args))
        for cfg in REPS_ORDER + LMDIS_REPS:
            for coll in ALL_COLLAPSES:
                if line == 'HUH7' and coll in SINGLE_LINE:
                    continue
                s = series(sc, cfg, coll)
                s.index = s.index.astype(str)
                traces.append(trace(f'{cfg} | {coll}', cfg, coll, s, *args))
        traces = [t for t in traces if t is not None]
        dcls = [cls.loc[d, 'drug_class'] for d in order]
        nc = {k: dcls.count(k) for k in ('cytotoxic', 'non_cytotoxic', 'unannotated')}
        panels.append({'id': pid, 'label': f'{label} — {role}', 'drugs': order, 'cls': dcls, 'ncls': nc,
                       'moa': [f"{cls.loc[d, 'moa'] or 'not in Repurposing Hub'} [{cls.loc[d, 'class_source']}]"
                               for d in order],
                       'ic50': [round(float(x), 4) for x in ic50.values], 'traces': traces})
        print(f'{pid}: {len(order)} drugs {nc}, {len(traces)} models', flush=True)

    res = pd.DataFrame(stats)
    cc = res['drug_class'].isin(['cytotoxic', 'non_cytotoxic'])
    res['bh_q'] = np.nan
    res.loc[cc, 'bh_q'] = bh(res.loc[cc, 'spearman_pval'])
    eff = pd.DataFrame(effects)
    eff['bh_q_class_adjusted'] = bh(eff['p_class_adjusted'])
    eff['bh_q_perm_delta'] = bh(eff['perm_p_delta'])
    eff.to_csv(OUT_DIR / 'step7d_ic50_class_effect.tsv', sep='\t', index=False, float_format='%.6g')
    print(f'Wrote step7d_ic50_class_effect.tsv ({len(eff)} rows, {eff["perm_p_delta"].notna().sum()} tested)', flush=True)
    wide = res.pivot_table(index=['panel', 'config', 'collapse'], columns='drug_class',
                           values=['spearman_r', 'n_drugs']).reset_index()
    wide.columns = ['_'.join(c).strip('_') for c in wide.columns]
    tab = eff.merge(wide, on=['panel', 'config', 'collapse'], how='left')
    cols = ['spearman_r_all', 'n_drugs_all', 'spearman_r_annotated', 'n_drugs_annotated', 'rho_class_adjusted',
            'p_class_adjusted', 'bh_q_class_adjusted', 'spearman_r_cytotoxic', 'n_cytotoxic',
            'spearman_r_non_cytotoxic', 'n_non_cytotoxic', 'delta_non_minus_cyto', 'perm_p_delta', 'bh_q_perm_delta']
    for p in panels:
        sub = tab[tab['panel'] == p['id']]
        rows = {(r.config, r.collapse): [None if pd.isna(getattr(r, c)) else round(float(getattr(r, c)), 4)
                                         for c in cols] for r in sub.itertuples()}
        p['table'] = [rows[(tr['cfg'], tr['coll'])] for tr in p['traces']]
    res.to_csv(OUT_DIR / 'step7d_ic50_by_cytotoxic_class.tsv', sep='\t', index=False, float_format='%.6g')
    print(f'Wrote step7d_ic50_by_cytotoxic_class.tsv ({len(res)} rows)', flush=True)

    html = TEMPLATE.replace('__DATA__', json.dumps(panels)).replace(
        '__CYTO__', ', '.join(sorted(CYTOTOXIC_MOA))).replace('__MINN__', str(MIN_N_CLASS))
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    OUT_HTML.write_text(html, encoding='utf-8')
    print(f'Wrote {OUT_HTML}', flush=True)


TEMPLATE = r"""<!doctype html><html><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>IC50 score profiles</title>
<script src="https://cdnjs.cloudflare.com/ajax/libs/plotly.js/2.27.0/plotly.min.js"></script>
<style>
body{font-family:Helvetica,Arial,sans-serif;margin:16px;background:#fff;color:#222}
.ctl{display:flex;gap:16px;flex-wrap:wrap;align-items:center;margin-bottom:8px}
select,button{font-size:14px;padding:3px 6px}
#plot{width:100%;height:82vh}
table{border-collapse:collapse;font-size:12px;margin-top:12px}
th,td{border:1px solid #ddd;padding:3px 6px;text-align:right;white-space:nowrap}
th{background:#f2f2f2;cursor:pointer;position:sticky;top:0}
td:first-child,th:first-child{text-align:left}
tr:hover td{background:#fffbe6;cursor:pointer}
.sig{font-weight:bold}
#tabwrap{max-height:70vh;overflow:auto;max-width:100%}
.note{font-size:12px;color:#555;max-width:1100px}
</style></head><body>
<div class="ctl">
 <label>Panel <select id="panel"></select></label>
 <label>Drugs <select id="cls">
   <option value="all">all</option>
   <option value="annotated">annotated (cytotoxic + non-cytotoxic)</option>
   <option value="cytotoxic">cytotoxic</option>
   <option value="non_cytotoxic">non-cytotoxic</option></select></label>
 <label>Score scale <select id="scale">
   <option value="minmax">per-model min–max [0,1]</option>
   <option value="rank">per-model rank percentile</option>
   <option value="raw">raw score</option></select></label>
 <button id="all">show all</button><button id="none">hide all</button>
 <button id="single">validation-line only (srges, srges_71off, best)</button>
 <span id="counts" style="font-size:13px;color:#444"></span>
</div>
<div id="plot"></div>
<h3 id="tabtitle" style="font-size:15px;margin:14px 0 2px"></h3>
<div class="note">ρ = Spearman(score, IC50). ρ|class = class-adjusted (partial) Spearman ρ given the drug class, on the annotated
drugs. Δ = ρ(non-cytotoxic) − ρ(cytotoxic), permutation p. q = Benjamini–Hochberg over all models and panels. Bold: q &lt; 0.05.
Cell colour: red = positive ρ, blue = negative ρ. Click a column header to sort, a row to show that model alone in the plot.</div>
<div id="tabwrap"><table id="tab"></table></div>
<p class="note">x: drugs with an IC50 on the panel's cell line, ordered by increasing IC50. Left axis: IC50 (nM, log);
IC50 markers coloured by drug class (red cytotoxic, blue non-cytotoxic, grey not in the Repurposing Hub).
Right axis: each model's per-drug score, rescaled per model by the selected scale over all drugs of the panel
(hover shows the raw score). Colour = representation, marker = collapse; stars = single validation-line collapses (srges, srges_71off, best).
Legend: n = drugs of the selected class with score and IC50; ρ = Spearman(score, IC50), positive = more negative score
with lower IC50; n/a when n &lt; __MINN__. Annotated view: ρ|class = class-adjusted (partial) Spearman ρ given the
drug class. Class views: Δ p = permutation p of ρ(non-cytotoxic) − ρ(cytotoxic) (class labels permuted, sizes fixed). Click a legend entry to toggle that model, double-click to isolate it.<br>
Cytotoxic = Repurposing Hub MoA in: __CYTO__.</p>
<script>
const P=__DATA__;
const CC={cytotoxic:'#c0392b',non_cytotoxic:'#1f4e9c',unannotated:'#999'};
const sel=document.getElementById('panel'),sc=document.getElementById('scale'),cl=document.getElementById('cls');
P.forEach((p,i)=>{const o=document.createElement('option');o.value=i;o.textContent=p.label;sel.appendChild(o)});
let vis=null;
function draw(keep){
 const p=P[sel.value],s=sc.value,k=cl.value;
 if(!keep||!vis||vis.length!==p.traces.length) vis=p.traces.map(t=>t.on);
 const idx=p.drugs.map((d,i)=>i).filter(i=>k==='all'||(k==='annotated'?p.cls[i]!=='unannotated':p.cls[i]===k));
 const pick=a=>idx.map(i=>a[i]);
 document.getElementById('counts').textContent=`cytotoxic ${p.ncls.cytotoxic} · non-cytotoxic ${p.ncls.non_cytotoxic} · unannotated ${p.ncls.unannotated}`;
 const X=pick(p.drugs);
 const data=[{x:X,y:pick(p.ic50),customdata:pick(p.moa),name:'IC50 (nM)',mode:'lines+markers',line:{color:'#000',width:2},
   marker:{size:7,color:pick(p.cls).map(c=>CC[c])},yaxis:'y',
   hovertemplate:'%{x}<br>IC50 %{y:.4g} nM<br>%{customdata}<extra></extra>'}];
 p.traces.forEach((t,i)=>data.push({x:X,y:pick(t[s]),customdata:pick(t.raw),name:t.labels[k],mode:'markers',yaxis:'y2',
   visible:vis[i]?true:'legendonly',legendgroup:t.cfg,
   marker:{color:t.color,symbol:t.symbol,size:t.coll==='sRGES_MBL'||t.coll==='sRGES_MBL_71off'||t.coll==='best_MBL'?11:8,line:{width:1,color:t.color}},
   hovertemplate:'%{x}<br>'+t.labels[k]+'<br>score %{customdata:.4f}<extra></extra>'}));
 const y2t={minmax:'score (per-model min–max)',rank:'score (per-model rank percentile)',raw:'score (raw)'}[s];
 Plotly.react('plot',data,{title:{text:p.label+(k==='all'?'':' — '+k.replace('_','-')+' drugs')},hovermode:'closest',
   xaxis:{title:'drug (ordered by IC50)',tickangle:-60,tickfont:{size:9},showgrid:true,griddash:'dash',gridcolor:'#ccc'},
   yaxis:{title:'IC50 (nM)',type:'log',showgrid:true,griddash:'dash',gridcolor:'#ccc'},
   yaxis2:{title:y2t,overlaying:'y',side:'right',showgrid:false},
   legend:{x:1.06,y:1,font:{size:10},groupclick:'toggleitem'},margin:{r:380,b:160}});
}
function keepVis(){const g=document.getElementById('plot');if(g.data) vis=g.data.slice(1).map(d=>d.visible===true)}
sel.onchange=()=>draw(false);
sc.onchange=()=>{keepVis();draw(true)};
cl.onchange=()=>{keepVis();draw(true)};
document.getElementById('all').onclick=()=>{vis=P[sel.value].traces.map(()=>true);draw(true)};
document.getElementById('none').onclick=()=>{vis=P[sel.value].traces.map(()=>false);draw(true)};
document.getElementById('single').onclick=()=>{vis=P[sel.value].traces.map(t=>t.coll==='sRGES_MBL'||t.coll==='sRGES_MBL_71off'||t.coll==='best_MBL');draw(true)};
const HEAD=['model','ρ all','n','ρ annotated','n','ρ|class','p','q','ρ cytotoxic','n','ρ non-cytotoxic','n','Δ (non − cyto)','perm p','q'];
const RHO=new Set([1,3,5,8,10,12]),QCOL={6:7,13:14};
let sortCol=5,sortDir=-1;
function cell(v,j){if(v===null||v===undefined) return '<td>–</td>';
 let s=(j===6||j===7||j===13||j===14)?(v<0.001?v.toExponential(1):v.toFixed(3)):(RHO.has(j)?v.toFixed(2):String(v));
 let st='';if(RHO.has(j)){const a=Math.min(Math.abs(v),0.8)/0.8;st=` style="background:${v>0?`rgba(192,57,43,${a*0.55})`:`rgba(31,78,156,${a*0.55})`}"`}
 return `<td${st}>${s}</td>`}
function table(){
 const p=P[sel.value];document.getElementById('tabtitle').textContent='Correlations by drug class — '+p.label;
 const rows=p.traces.map((t,i)=>({i,name:t.labels.all.split(' · ')[0],v:p.table[i]}));
 rows.sort((a,b)=>{const x=sortCol===0?a.name:a.v[sortCol-1],y=sortCol===0?b.name:b.v[sortCol-1];
   if(x===null)return 1;if(y===null)return -1;return (x>y?1:x<y?-1:0)*sortDir});
 let h='<tr>'+HEAD.map((c,j)=>`<th data-j="${j}">${c}${j===sortCol?(sortDir>0?' ▲':' ▼'):''}</th>`).join('')+'</tr>';
 rows.forEach(r=>{const q1=r.v[6],q2=r.v[13];
   h+=`<tr data-i="${r.i}"><td>${r.name}</td>`+r.v.map((v,k)=>{const j=k+1;let c=cell(v,j);
     if((j===5&&q1!==null&&q1<0.05)||(j===12&&q2!==null&&q2<0.05)) c=c.replace('<td','<td class="sig"');return c}).join('')+'</tr>'});
 const T=document.getElementById('tab');T.innerHTML=h;
 T.querySelectorAll('th').forEach(th=>th.onclick=()=>{const j=+th.dataset.j;sortDir=(j===sortCol)?-sortDir:-1;sortCol=j;table()});
 T.querySelectorAll('tr[data-i]').forEach(tr=>tr.onclick=()=>{const i=+tr.dataset.i;vis=P[sel.value].traces.map((_,k)=>k===i);draw(true);
   document.getElementById('plot').scrollIntoView({behavior:'smooth'})});
}
const _draw=draw;draw=function(k){_draw(k);table()};
draw(false);
</script></body></html>
"""

if __name__ == '__main__':
    main()

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Per-drug scores of the TCGA-BRCA Luminal A disease ('BRCA_LumA'): 64-line
weighted sRGES with the 'corrected' dose/time offsets (unfiltered and after
the connectivity-score p-value filter) and the 58-line 'binchen_r' DEG
reference, with the code of wsRGES_tcga_corrected_offsets.py.

Design
------
- Instances: the CS runs of OUT_DIR/brca_lumA_wsRGES_cs_runs_used.tsv
  (configuration x LINCS cell line, brca_lumA_mithril_and_cs_runs.py),
  loaded with wsRGES_tcga_corrected_offsets.load_instances (loader.load_cs_run
  with selected_cs_run_id); instance metadata from conf.LINCS_METADATA_PATH.
- Collapses of wsRGES_tcga_corrected_offsets.collapse (drug = pert_iname):
  'wsRGES' (weights OUT_DIR/tcga_brca_lumA_cell_line_weights.tsv, 64 lines),
  'wsRGES_chen2017w' (Chen 2017 BRCA line correlations,
  loader.cor_weights_for_disease('BRCA')), 'sRGES_all', 'best_all' over all
  lines, 'best' / 'srges' over the validation line MCF7.
- Tables: 'corrected' (unfiltered, every configuration); 'bh05' and 'bh05f'
  (Benjamini-Hochberg p_adj <= 0.05 within a CS run on p' = (k + 1) / 1001,
  offsets rebuilt from the kept instances / frozen from the unfiltered
  instances); 'binchen_r' DEG reference: configuration 'DEG', assignment
  'binchen_r', weights of the 58 DepMap lines
  (OUT_DIR/tcga_brca_lumA_cell_line_weights_ccle58.tsv), unfiltered.
- TSR rows (collapse 'TSR', 'corrected' table only): the pooled 6h_24h
  connectivity score of the drug-wise run (cell_line 'all' in
  brca_lumA_wsRGES_cs_runs_used.tsv) of each configuration; drug key = the
  compound name in lower case, alphanumerics only (the drug part of pert_id),
  names with the same key averaged; pert_iname = the L1000 pert_iname of
  conf.LINCS_METADATA_PATH with that key (the first in alphabetical order
  when several share it), else the drug part of pert_id (whose spelling can
  differ between configurations); n_instances and n_cell_lines empty.
- Breast-line availability: per breast LINCS line (BREAST), LINCS instances
  (conf.LINCS_METADATA_PATH; with dose > 0 and time 6 or 24 h), IC50 rows
  and compounds of the SD8.xlsx BRCA sheet (conf.ic50_file, standard_type
  'IC50', cell_line upper-cased with non-alphanumerics removed), and SD8
  compounds with an 'srges' score and with a 'TSR' score on that line (DEG,
  'corrected'; IC50 values are not read).
- Recomputation check: the same functions on the bulk BRCA runs of
  OUT_DIR/tcga_wsRGES_cs_runs_used.tsv with the bulk weights are compared with
  the stored BRCA rows of OUT_DIR/tcga_wsRGES_per_drug_corrected.tsv and of
  OUT_DIR/tcga_wsRGES_per_drug_DEG__binchen_r.tsv (read only).
- Comparison with bulk BRCA: per configuration and collapse, drugs scored in
  both tables and Spearman correlation of the scores on them.
- Sign convention: more negative = stronger reversal of the disease signature.

Inputs
------
- OUT_DIR/brca_lumA_wsRGES_cs_runs_used.tsv, OUT_DIR/tcga_brca_lumA_cell_line_weights.tsv,
  OUT_DIR/tcga_brca_lumA_cell_line_weights_ccle58.tsv
- OUT_DIR/tcga_wsRGES_cs_runs_used.tsv, OUT_DIR/tcga_cell_line_weights.tsv,
  OUT_DIR/tcga_cell_line_weights_ccle58.tsv, OUT_DIR/tcga_wsRGES_per_drug_corrected.tsv,
  OUT_DIR/tcga_wsRGES_per_drug_DEG__binchen_r.tsv
- conf.LINCS_METADATA_PATH, the CS runs of loader.load_cs_run

Outputs (OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR)
-------
- OUT_DIR/brca_lumA_wsRGES_per_drug_corrected.tsv
- OUT_DIR/brca_lumA_wsRGES_per_drug_corrected_pvalue_filtered.tsv
- OUT_DIR/brca_lumA_wsRGES_per_drug_corrected_pvalue_filtered_frozen_offsets.tsv
- OUT_DIR/brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv
    columns of tcga_wsRGES_per_drug_corrected.tsv: cancer ('BRCA_LumA'),
    config, collapse, pert_iname, score, n_instances, n_cell_lines.
- OUT_DIR/brca_lumA_wsRGES_summary.tsv
    one row per (config, collapse): instances, instances kept by the filter,
    drugs per table, drugs and Spearman vs bulk BRCA ('corrected'), and the
    known-answer differences of the bulk recomputation.
- OUT_DIR/brca_lumA_breast_line_availability.tsv
    one row per breast line: lincs_cell_id, in_lincs, n_instances,
    n_instances_6h_24h_dose, n_sd8_ic50_rows, n_sd8_ic50_compounds,
    n_sd8_compounds_with_srges_DEG, n_sd8_compounds_with_TSR_DEG.

Usage
-----
    cd src && PYTHONPATH=. python validations/chembl/brca_lumA_wsRGES_per_drug.py
"""

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import conf
from loader import read_lincs_metadata, cor_weights_for_disease, load_cs_run
from validations.chembl.wsRGES_tcga_corrected_offsets import (collapse, load_instances, offsets_of, COLS, DRUG,
                                                              CORR_MODE)

DISEASE_LUMA = 'BRCA_LumA'
VLINE = 'MCF7'
OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR
TSR_RUN = 'all'
TIMEPOINTS = ('6h_24h', '24h', '6h')
BREAST = ['MCF7', 'T47D', 'BT474', 'SKBR3', 'HCC1954', 'MDAMB231', 'HS578T', 'BT20', 'MDAMB468', 'MCF10A']


def key(s):
    return pd.Series(s, dtype=str).str.lower().str.replace(r'[^a-z0-9]', '', regex=True).values


def split_pert_id(pid):
    for tp in TIMEPOINTS:
        if pid.endswith('_' + tp):
            return pid[:-(len(tp) + 1)], tp
    return pid, None


def tsr_rows(run_id, n_rows, md):
    df, _, rid = load_cs_run(disease=DISEASE_LUMA, landmark_disease=False, selected_cs_run_id=run_id, verbose=False)
    assert rid == run_id and len(df) == n_rows
    dt = df['pert_id'].astype(str).map(split_pert_id)
    df = df.assign(drug=dt.str[0], tp=dt.str[1])
    assert df['tp'].notna().all(), 'pert_id without a time-point suffix'
    df = df[df['tp'] == '6h_24h'].assign(drug_key=lambda d: key(d['drug']))
    names = md[[DRUG]].drop_duplicates().assign(drug_key=lambda d: key(d[DRUG])).sort_values(DRUG)
    k2n = names.drop_duplicates('drug_key').set_index('drug_key')[DRUG]
    g = df.groupby('drug_key').agg(score=('connectivity_score', 'mean'), drug=('drug', 'first')).reset_index()
    g[DRUG] = g['drug_key'].map(k2n).fillna(g['drug'])
    return g.assign(collapse='TSR', n_instances=np.nan, n_cell_lines=np.nan), int(g['drug_key'].isin(k2n.index).sum())


def availability(md, srges_deg, tsr_deg):
    sd8 = pd.read_excel(conf.ic50_file, sheet_name='BRCA')
    print('SD8 BRCA sheet: standard_type', sd8['standard_type'].value_counts().to_dict(),
          '| units', sd8['standard_units'].value_counts().to_dict())
    print('SD8 BRCA cell_line values:', sd8['cell_line'].value_counts().to_dict())
    sd8 = sd8[sd8['standard_type'] == 'IC50'].copy()
    assert set(sd8['standard_units']) == {'nM'}
    sd8['cl'] = sd8['cell_line'].astype(str).str.upper().str.replace(r'[^A-Z0-9]', '', regex=True)
    use = md[(md['pert_dose'].astype(float) > 0) & md['pert_time'].astype(float).isin([6, 24])]
    sc, tc = set(srges_deg[DRUG]), set(tsr_deg[DRUG])
    rows = []
    for c in BREAST:
        s = sd8[sd8['cl'] == c]
        rows.append({'lincs_cell_id': c, 'in_lincs': bool((md['cell_id'] == c).any()),
                     'n_instances': int((md['cell_id'] == c).sum()),
                     'n_instances_6h_24h_dose': int((use['cell_id'] == c).sum()),
                     'n_sd8_ic50_rows': len(s), 'n_sd8_ic50_compounds': int(s[DRUG].nunique()),
                     'n_sd8_compounds_with_srges_DEG': len(set(s[DRUG]) & sc) if c == VLINE else np.nan,
                     'n_sd8_compounds_with_TSR_DEG': len(set(s[DRUG]) & tc) if c == VLINE else np.nan})
    return pd.DataFrame(rows)


def weights(fn, cancer):
    w = pd.read_csv(OUT_DIR / fn, sep='\t')
    w = w[w.cancer == cancer]
    return dict(zip(w['lincs_cell_id'], w['cor']))


def scores(inst, md, w64, w58, w_chen):
    keep = inst['keep_bh05']
    f_all = offsets_of(inst, md)
    f_line = offsets_of(inst[inst['LINCS_id'].astype(str).isin(md.loc[md['cell_id'] == VLINE, 'id'])], md)
    return {'binchen_r58': collapse(inst, md, VLINE, w58, w_chen, 'binchen_r'),
            'corrected': collapse(inst, md, VLINE, w64, w_chen, CORR_MODE),
            'bh05': collapse(inst[keep], md, VLINE, w64, w_chen, CORR_MODE),
            'bh05f': collapse(inst[keep], md, VLINE, w64, w_chen, CORR_MODE, f_all, f_line)}


def max_diff(a, b):
    j = a.set_index(['collapse', DRUG])['score'].to_frame('a').join(
        b.set_index(['collapse', DRUG])['score'].rename('b'), how='outer')
    return float((j['a'] - j['b']).abs().max()), int(j.isna().any(axis=1).sum())


if __name__ == '__main__':
    assert conf.srges_diff_mode == 'corrected'
    md = read_lincs_metadata(dtype={'id': str})[['id', 'pert_id', DRUG, 'cell_id', 'pert_dose', 'pert_time']]
    w_chen = cor_weights_for_disease('BRCA')
    used_all = pd.read_csv(OUT_DIR / 'brca_lumA_wsRGES_cs_runs_used.tsv', sep='\t')
    used, used_tsr = used_all[used_all['cell_line'] != TSR_RUN], used_all[used_all['cell_line'] == TSR_RUN]
    assert (used.groupby('config')['cell_line'].nunique() == 71).all(), 'a configuration has fewer than 71 lines'
    assert used_tsr['config'].is_unique
    used_b = pd.read_csv(OUT_DIR / 'tcga_wsRGES_cs_runs_used.tsv', sep='\t')
    st_corr = pd.read_csv(OUT_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', sep='\t')
    st_deg = pd.read_csv(OUT_DIR / 'tcga_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')
    w64, w58 = weights('tcga_brca_lumA_cell_line_weights.tsv', DISEASE_LUMA), \
        weights('tcga_brca_lumA_cell_line_weights_ccle58.tsv', DISEASE_LUMA)
    b64, b58 = weights('tcga_cell_line_weights.tsv', 'BRCA'), weights('tcga_cell_line_weights_ccle58.tsv', 'BRCA')
    assert len(w64) == 64 and len(w58) == 58 and set(w64) == set(b64) and set(w58) == set(b58)

    tabs = {m: [] for m in ('binchen_r58', 'corrected', 'bh05', 'bh05f')}
    summ = []
    for label in ['DEG', 'mith', 'mith_LM', 'mith_pw']:
        inst = load_instances(DISEASE_LUMA, label, used)
        print(f'{DISEASE_LUMA} {label}: {inst["cell_line"].nunique()} lines, {len(inst)} instances', flush=True)
        res = scores(inst, md, w64, w58, w_chen)
        for m, t in res.items():
            tabs[m].append(t.assign(cancer=DISEASE_LUMA, config=label)[COLS])
        tsr_n = tsr_named = None
        if label in set(used_tsr['config']):
            r = used_tsr[used_tsr['config'] == label].iloc[0]
            t, tsr_named = tsr_rows(r['cs_run_id'], r['n_rows'], md)
            tsr_n = len(t)
            tabs['corrected'].append(t.assign(cancer=DISEASE_LUMA, config=label)[COLS])
            print(f'  TSR {r["cs_run_id"]}: {tsr_n} drugs (6h_24h), {tsr_named} matched to an L1000 pert_iname',
                  flush=True)
        # known answer on the bulk BRCA runs
        ib = load_instances('BRCA', label, used_b)
        rb = scores(ib, md, b64, b58, w_chen)
        ka_corr = max_diff(rb['corrected'], st_corr[(st_corr.cancer == 'BRCA') & (st_corr.config == label)])
        ka_deg = max_diff(rb['binchen_r58'], st_deg[st_deg.cancer == 'BRCA']) if label == 'DEG' else (None, None)
        print(f'  known answer (bulk BRCA {label}): corrected max |diff| {ka_corr[0]:.3g} '
              f'({ka_corr[1]} rows in one table only); DEG binchen_r58 {ka_deg}', flush=True)
        bulk = rb['corrected']
        for coll, a in res['corrected'].groupby('collapse'):
            a = a.set_index(DRUG)['score']
            b = bulk[bulk['collapse'] == coll].set_index(DRUG)['score']
            sh = a.index.intersection(b.index)
            summ.append({'config': label, 'collapse': coll, 'n_instances': len(inst),
                         'n_instances_kept_bh05': int(inst['keep_bh05'].sum()),
                         'n_drugs_corrected': len(a),
                         'n_drugs_bh05': int((res['bh05']['collapse'] == coll).sum()),
                         'n_drugs_binchen_r58': int((res['binchen_r58']['collapse'] == coll).sum()),
                         'n_drugs_shared_with_bulk': len(sh),
                         'spearman_vs_bulk_corrected': spearmanr(a[sh], b[sh]).statistic,
                         'n_drugs_tsr_6h_24h': tsr_n, 'n_drugs_tsr_matched_pert_iname': tsr_named,
                         'known_answer_bulk_corrected_max_abs_diff': ka_corr[0],
                         'known_answer_bulk_corrected_rows_one_table_only': ka_corr[1],
                         'known_answer_bulk_DEG_binchen_r58_max_abs_diff': ka_deg[0],
                         'known_answer_bulk_DEG_binchen_r58_rows_one_table_only': ka_deg[1]})
    for m, fn in [('corrected', 'brca_lumA_wsRGES_per_drug_corrected.tsv'),
                  ('bh05', 'brca_lumA_wsRGES_per_drug_corrected_pvalue_filtered.tsv'),
                  ('bh05f', 'brca_lumA_wsRGES_per_drug_corrected_pvalue_filtered_frozen_offsets.tsv')]:
        pd.concat(tabs[m], ignore_index=True).to_csv(OUT_DIR / fn, sep='\t', index=False)
    deg = pd.concat(tabs['binchen_r58'], ignore_index=True)
    deg[deg['config'] == 'DEG'].to_csv(OUT_DIR / 'brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t', index=False)
    s = pd.DataFrame(summ)
    s.to_csv(OUT_DIR / 'brca_lumA_wsRGES_summary.tsv', sep='\t', index=False)
    print(s.round(4).to_string(index=False))
    corr = pd.concat(tabs['corrected'], ignore_index=True)
    av = availability(md, corr[(corr['config'] == 'DEG') & (corr['collapse'] == 'srges')],
                      corr[(corr['config'] == 'DEG') & (corr['collapse'] == 'TSR')])
    av.to_csv(OUT_DIR / 'brca_lumA_breast_line_availability.tsv', sep='\t', index=False)
    print(av.to_string(index=False))

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
LIHC ChEMBL IC50 validation line: HuH-7 next to Hep G2. IC50 values of both
lines from the Chen 2017 curated table (SD8.xlsx, LIHC sheet) and from ChEMBL,
mapped to the L1000 compounds, and their coverage in the per-drug score
tables of the TCGA LIHC models.

Design
------
- Validation lines: HuH-7 (adult hepatocellular carcinoma, LINCS cell_id
  HUH7) for the new models; Hep G2 (hepatoblastoma, LINCS HEPG2) kept as the
  paired reference and as the line of the Chen 2017 reproduction
  (OUT_DIR/tcga_wsRGES_per_drug_DEG__binchen_r.tsv, read only).
- SD8 IC50 (source 'sd8'): rows of the LIHC sheet with standard_type 'IC50'
  (Recipe A, the recipe of the existing validation); cell line matched on
  the cell_line column upper-cased with non-alphanumerics removed (SD8 writes
  'Huh-7 ' with a trailing space, so loader.load_IC50(..., 'HUH7') finds no
  row); per pert_iname: number of rows, median and minimum of standard_value
  (nM). The SD8 column standard_value_median is not used. C3A (a Hep G2
  derivative) and SNU-387 are not used.
- ChEMBL IC50 (source 'chembl'): activities of the ChEMBL cell-line targets
  CHEMBL614039 (Huh-7) and CHEMBL395 (HepG2), REST API
  (CHEMBL_API), standard_type 'IC50', then standard_units 'nM' and
  standard_relation '=' (the rows removed by each filter are counted); the
  download is cached in CHEMBL_CACHE and re-used when present. The Huh-7
  cell_line record is CHEMBL3307515 (Cellosaurus CVCL_0336); CHEMBL3307705
  is the 'CNS cell' record and is not used (both records are fetched and
  written to the summary as a check). Molecule -> L1000 compound:
  (1) the standard InChI of the parent molecule equals a standard_inchi of
  SD8 (any sheet), whose pert_iname is the L1000 name; else (2) the parent's
  preferred name or one of its synonyms equals an L1000 pert_iname after
  lower-casing and removing non-alphanumerics. A molecule matching several
  L1000 names is assigned to each of them (map_method suffix '_multi'); an
  InChI shared by several SD8 names is restricted to the names that also
  match the molecule's own names, when any do. Rows with a
  data_validity_comment are kept; rows in other units (e.g. ug.mL-1) and
  censored rows ('>', '<') are not used. Per L1000 compound: rows, median,
  minimum (nM).
- Active: IC50 <= IC50_ACTIVE_NM (10,000 nM = 10 uM).
- Coverage universes (drug key = pert_iname, the key of the per-drug tables):
  * 'wsRGES64_<config>' / 'sRGES71_<config>': drugs with a wsRGES / sRGES_all
    score in OUT_DIR/tcga_wsRGES_per_drug_corrected.tsv (LIHC, 64 weighted
    lines / all 71 lines, 'corrected' offsets);
  * 'wsRGES58_DEG_binchen_r': drugs of the Chen 2017 reproduction table;
  * 'line_<LINE>_<config>': drugs with at least one instance on the line,
    pert_dose > 0 and pert_time 6 or 24 h, in the LIHC CS run of that line
    listed in OUT_DIR/tcga_wsRGES_cs_runs_used.tsv (loader.load_cs_run with
    selected_cs_run_id): the drug set of the matched-line 'best' / 'srges'
    collapses. Known answer: for HEPG2 this set equals the 'best' drugs of
    the per-drug table;
  * 'TSR': drugs with a 6h_24h drug-level signature in
    conf.CS_IN_DRUG_DIR / 'all' (name key: lower case, alphanumerics only).
    No TCGA LIHC CS run on the drug-level signatures is in the CS registry.
- Frozen baseline check: sha256 of the Chen 2017 reproduction table against
  FROZEN_SHA256, before and after the run.

Inputs
------
- conf.ic50_file (SD8.xlsx), conf.LINCS_METADATA_PATH, conf.CS_IN_DRUG_DIR
- OUT_DIR/tcga_wsRGES_per_drug_corrected.tsv,
  OUT_DIR/tcga_wsRGES_per_drug_DEG__binchen_r.tsv,
  OUT_DIR/tcga_wsRGES_cs_runs_used.tsv, the CS runs listed there
- ChEMBL REST API, or the cache CHEMBL_CACHE

Outputs (OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR)
-------
- CHEMBL_CACHE/{HuH7_CHEMBL614039,HepG2_CHEMBL395}_IC50_activities.tsv,
  molecules.tsv, assays_HuH7.tsv, cell_line_records.json, README.md
- OUT_DIR/LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv
    one row per compound with an IC50 of either line in either source
    (pert_iname = L1000 name; ChEMBL molecules not mapped to an L1000
    compound are only counted, in the checks file; SD8 names absent from the
    LINCS metadata have in_L1000 = False): in_L1000, standard_inchi,
    per (source, line) in {sd8, chembl} x {huh7, hepg2}: <src>_<line>_n_rows,
    <src>_<line>_ic50_median_nM, <src>_<line>_ic50_min_nM,
    <src>_<line>_active; chembl_map_method, chembl_molecule_ids;
    one boolean column per coverage universe (in_<universe>);
    n_inst_HUH7, n_inst_HEPG2 (DEG run instances, dose > 0, 6 / 24 h).
- OUT_DIR/LIHC_HUH7_vs_HEPG2_IC50_coverage_counts.tsv
    one row per (source, line, universe): n_compounds, n_active.
- OUT_DIR/step6_huh7_audit_checks.json: checks and counts used in the notes.
- IMG_OUT/LIHC_HUH7_vs_HEPG2_IC50.png: HuH-7 vs Hep G2 median IC50 of the
  compounds measured on both lines (SD8 and ChEMBL), and the coverage
  counts of the matched-line and all-line universes.

Usage
-----
    cd src && PYTHONPATH=. python validations/chembl/step6_lihc_huh7_ic50_audit.py
"""

import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ.setdefault(_v, '2')

import hashlib
import json
import re
import time
import urllib.parse
import urllib.request
import warnings
from datetime import datetime

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

warnings.filterwarnings('ignore', message='Unknown extension is not supported', category=UserWarning)

import conf
from loader import load_cs_run, read_lincs_metadata

OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR
IMG_OUT = conf.IMG_DIR / 'validations' / 'chembl'
CHEMBL_CACHE = conf.DATA_DIR / 'ChEMBL' / 'cell_line_IC50_HuH7_HepG2'
CHEMBL_API = 'https://www.ebi.ac.uk/chembl/api/data'
CANCER = 'LIHC'
DRUG = 'pert_iname'
LINES = {'huh7': {'lincs': 'HUH7', 'sd8': 'HUH7', 'target': 'CHEMBL614039', 'file': 'HuH7_CHEMBL614039'},
         'hepg2': {'lincs': 'HEPG2', 'sd8': 'HEPG2', 'target': 'CHEMBL395', 'file': 'HepG2_CHEMBL395'}}
HUH7_CELL_ID, WRONG_CELL_ID = 'CHEMBL3307515', 'CHEMBL3307705'
CONFIGS = ['DEG', 'mith', 'mith_LM', 'mith_pw']
IC50_ACTIVE_NM = 10_000.0
FROZEN = OUT_DIR / 'tcga_wsRGES_per_drug_DEG__binchen_r.tsv'
FROZEN_SHA256 = '99b9d6ba1283d4a50f7871380ecbbeade7cd678ecaf6f31b04dadb56968c99de'
ACT_FIELDS = ['activity_id', 'assay_chembl_id', 'assay_description', 'assay_type', 'molecule_chembl_id',
              'parent_molecule_chembl_id', 'molecule_pref_name', 'standard_type', 'standard_relation',
              'standard_value', 'standard_units', 'data_validity_comment', 'potential_duplicate',
              'document_chembl_id', 'document_year', 'target_chembl_id', 'target_pref_name']


def key(s):
    return re.sub(r'[^a-z0-9]', '', str(s).lower())


def norm_cl(s):
    return re.sub(r'[^A-Z0-9]', '', str(s).upper())


# ---------------------------------------------------------------- ChEMBL REST
def get_json(path, params, tries=5):
    url = f'{CHEMBL_API}/{path}?{urllib.parse.urlencode(params)}'
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.load(r)
        except Exception as e:  # network hiccup: retry with backoff
            if i == tries - 1:
                raise
            print(f'  retry {i + 1} ({e}) {url[:120]}')
            time.sleep(5 * (i + 1))


def fetch_paged(path, params, item):
    out, offset = [], 0
    while True:
        d = get_json(path, {**params, 'limit': 1000, 'offset': offset})
        out += d[item]
        total = d['page_meta']['total_count']
        offset += 1000
        if offset >= total:
            return out, total


def fetch_in_batches(path, field, ids, item, size=50):
    out = []
    ids = sorted(set(ids))
    for i in range(0, len(ids), size):
        d = get_json(path, {f'{field}__in': ','.join(ids[i:i + size]), 'limit': 1000})
        out += d[item]
    return out


def chembl_download():
    """Download (once) the IC50 activities of the two cell-line targets, their
    parent molecules and the HuH-7 assays; written to CHEMBL_CACHE."""
    CHEMBL_CACHE.mkdir(parents=True, exist_ok=True)
    status = get_json('status.json', {})
    recs = {c: get_json(f'cell_line/{c}.json', {}) for c in (HUH7_CELL_ID, WRONG_CELL_ID)}
    recs['targets'] = {v['target']: get_json(f'target/{v["target"]}.json', {}) for v in LINES.values()}
    recs['status'] = status
    recs['downloaded'] = datetime.now().isoformat(timespec='seconds')
    acts = {}
    for ln, v in LINES.items():
        rows, total = fetch_paged('activity.json', {'target_chembl_id': v['target'], 'standard_type': 'IC50'},
                                  'activities')
        df = pd.DataFrame(rows)[ACT_FIELDS]
        assert len(df) == total, (ln, len(df), total)
        df.to_csv(CHEMBL_CACHE / f'{v["file"]}_IC50_activities.tsv', sep='\t', index=False)
        recs[f'{ln}_n_activities_api'] = total
        acts[ln] = df
        print(f'ChEMBL {ln}: {total} IC50 activities downloaded')
    mol_ids = pd.concat([a['parent_molecule_chembl_id'].fillna(a['molecule_chembl_id']) for a in acts.values()])
    mols = fetch_in_batches('molecule.json', 'molecule_chembl_id', mol_ids.dropna(), 'molecules')
    pd.DataFrame([{'molecule_chembl_id': m['molecule_chembl_id'], 'pref_name': m.get('pref_name'),
                   'standard_inchi': (m.get('molecule_structures') or {}).get('standard_inchi'),
                   'standard_inchi_key': (m.get('molecule_structures') or {}).get('standard_inchi_key'),
                   'synonyms': '|'.join(sorted({s['molecule_synonym'] for s in (m.get('molecule_synonyms') or [])}))}
                  for m in mols]).to_csv(CHEMBL_CACHE / 'molecules.tsv', sep='\t', index=False)
    assays = fetch_in_batches('assay.json', 'assay_chembl_id', acts['huh7']['assay_chembl_id'], 'assays', size=100)
    pd.DataFrame([{k: a.get(k) for k in ('assay_chembl_id', 'cell_chembl_id', 'target_chembl_id', 'assay_type',
                                         'description')} for a in assays]).to_csv(
        CHEMBL_CACHE / 'assays_HuH7.tsv', sep='\t', index=False)
    (CHEMBL_CACHE / 'cell_line_records.json').write_text(json.dumps(recs, indent=1))
    (CHEMBL_CACHE / 'README.md').write_text(
        f'# ChEMBL IC50 of the HuH-7 and HepG2 cell-line targets\n\n'
        f'Downloaded {recs["downloaded"]} from {CHEMBL_API} ({status.get("chembl_db_version")}, '
        f'released {status.get("chembl_release_date")}) by '
        f'src/validations/chembl/step6_lihc_huh7_ic50_audit.py.\n\n'
        f'- *_IC50_activities.tsv: activity.json, target_chembl_id = CHEMBL614039 (Huh-7) / CHEMBL395 (HepG2), '
        f'standard_type = IC50, no other filter.\n'
        f'- molecules.tsv: parent molecules of those activities (standard InChI, synonyms).\n'
        f'- assays_HuH7.tsv: assays of the HuH-7 activities (cell_chembl_id).\n'
        f'- cell_line_records.json: cell_line CHEMBL3307515 (Huh-7) and CHEMBL3307705 (CNS cell), the two '
        f'target records, API status.\n')


def load_chembl():
    if not (CHEMBL_CACHE / 'README.md').exists():
        chembl_download()
    acts = {ln: pd.read_csv(CHEMBL_CACHE / f'{v["file"]}_IC50_activities.tsv', sep='\t', low_memory=False)
            for ln, v in LINES.items()}
    mols = pd.read_csv(CHEMBL_CACHE / 'molecules.tsv', sep='\t')
    assays = pd.read_csv(CHEMBL_CACHE / 'assays_HuH7.tsv', sep='\t')
    recs = json.loads((CHEMBL_CACHE / 'cell_line_records.json').read_text())
    return acts, mols, assays, recs


# ------------------------------------------------------------------- IC50 side
def sd8_per_line(sd8, line):
    raw = sd8[(sd8['cl_norm'] == line) & (sd8['standard_type'] == 'IC50')]
    g = raw.groupby(DRUG)['standard_value']
    return raw, pd.DataFrame({'n_rows': g.size(), 'ic50_median_nM': g.median(), 'ic50_min_nM': g.min()})


def map_chembl(mols, sd8_all, l1000):
    """One row per (molecule, L1000 name); a molecule whose InChI or names match
    several L1000 names is assigned to each of them."""
    inchi2names = (sd8_all.dropna(subset=['standard_inchi']).drop_duplicates()
                   .groupby('standard_inchi')[DRUG].agg(lambda x: sorted(set(x))))
    k2n = pd.Series(sorted(l1000)).groupby(pd.Series(sorted(l1000)).map(key)).agg(list)
    rows = []
    for _, m in mols.iterrows():
        names, how = [], None
        cands = [m.pref_name] + (str(m.synonyms).split('|') if pd.notna(m.synonyms) else [])
        by_name = sorted({n for c in cands if pd.notna(c) and key(c) in k2n.index for n in k2n[key(c)]})
        if pd.notna(m.standard_inchi) and m.standard_inchi in inchi2names.index:
            names, how = inchi2names[m.standard_inchi], 'inchi_sd8'
            if len(names) > 1 and by_name:  # InChI shared by 2+ SD8 names: keep those the molecule's names confirm
                conf_names = [n for n in names if n in by_name]
                if conf_names:
                    names = conf_names
        elif by_name:
            names, how = by_name, 'name'
        if len(names) > 1:
            how += '_multi'
        for n in (names or [None]):
            rows.append({'molecule_chembl_id': m.molecule_chembl_id, DRUG: n, 'map_method': how})
    return pd.DataFrame(rows)


def chembl_per_line(act, mp):
    n0 = len(act)
    a = act[act['standard_type'] == 'IC50']
    a_nm = a[a['standard_units'] == 'nM']
    a_eq = a_nm[a_nm['standard_relation'] == '='].dropna(subset=['standard_value'])
    a_eq = a_eq.assign(parent=a_eq['parent_molecule_chembl_id'].fillna(a_eq['molecule_chembl_id']))
    flt = {'n_ic50': len(a), 'n_api': n0, 'n_nM': len(a_nm), 'n_nM_eq': len(a_eq),
           'n_nM_eq_validity_flag': int(a_eq['data_validity_comment'].notna().sum()),
           'n_molecules': a_eq['parent'].nunique()}
    # one row per (activity, L1000 name): a multi-mapped molecule appears once per name
    a_eq = a_eq.merge(mp, left_on='parent', right_on='molecule_chembl_id', how='left', suffixes=('', '_map'))
    flt['n_molecules_mapped'] = a_eq.loc[a_eq[DRUG].notna(), 'parent'].nunique()
    m = a_eq[a_eq[DRUG].notna()]
    g = m.groupby(DRUG)
    per = pd.DataFrame({'n_rows': g.size(), 'ic50_median_nM': g['standard_value'].median(),
                        'ic50_min_nM': g['standard_value'].min(),
                        'map_method': g['map_method'].agg(lambda x: '|'.join(sorted(set(x)))),
                        'molecule_ids': g['parent'].agg(lambda x: '|'.join(sorted(set(x))))})
    flt['n_l1000_compounds'] = len(per)
    unm = a_eq[a_eq[DRUG].isna()].groupby('parent').agg(n_rows=('standard_value', 'size'),
                                                       ic50_median_nM=('standard_value', 'median'),
                                                       ic50_min_nM=('standard_value', 'min'))
    return a_eq, per, unm, flt


# --------------------------------------------------------------- coverage side
def line_drugs(md, runs, line, config):
    r = runs[(runs.cancer == CANCER) & (runs.config == config) & (runs.cell_line == line)]
    if r.empty:
        return None, None, None
    df, _, run_id = load_cs_run(disease=CANCER, landmark_disease=False, selected_cs_run_id=r['cs_run_id'].iloc[0],
                                verbose=False)
    assert run_id == r['cs_run_id'].iloc[0] and len(df) == r['n_rows'].iloc[0]
    x = df[['LINCS_id']].astype(str).merge(md, left_on='LINCS_id', right_on='id')
    x = x[(x.pert_dose > 0) & x.pert_time.isin([6, 24]) & (x.cell_id == line)]
    return set(x[DRUG]), x.groupby(DRUG).size(), run_id


def main():
    checks = {'run_at': datetime.now().isoformat(timespec='seconds')}

    # manual data checks, SD8 LIHC sheet
    sd8 = pd.read_excel(conf.ic50_file, sheet_name=CANCER)
    print('SD8 LIHC cell_line values (repr):', {repr(k): v for k, v in sd8['cell_line'].value_counts().items()})
    print('SD8 LIHC standard_type:', sd8['standard_type'].value_counts().to_dict(),
          '| units:', sd8['standard_units'].value_counts().to_dict(),
          '| relation:', sd8['relation'].value_counts().to_dict())
    print('cell_line vs cell_line_name:', sd8.groupby(['cell_line', 'cell_line_name']).size().to_dict())
    assert set(sd8['standard_units']) == {'nM'}
    sd8['cl_norm'] = sd8['cell_line'].map(norm_cl)
    sd8_all = pd.concat([pd.read_excel(conf.ic50_file, sheet_name=s, usecols=[DRUG, 'standard_inchi'])
                         for s in ('BRCA', 'LIHC', 'COAD')])
    # the same pert_iname <-> InChI in every sheet?
    amb = sd8_all.dropna().drop_duplicates().groupby('standard_inchi')[DRUG].nunique()
    checks['sd8_inchi_with_2plus_names'] = int((amb > 1).sum())

    ic = {}
    for ln, v in LINES.items():
        raw, per = sd8_per_line(sd8, v['sd8'])
        ic[('sd8', ln)] = per
        checks[f'sd8_{ln}'] = {'n_rows_all_types': int((sd8.cl_norm == v['sd8']).sum()), 'n_ic50_rows': len(raw),
                               'n_compounds': len(per),
                               'n_relation_not_eq': int((raw['relation'] != '=').sum()),
                               'n_doc_ids': int(raw['doc_id'].nunique()),
                               'top_doc_ids': raw['doc_id'].value_counts().head(3).to_dict(),
                               'n_rows_sanger_description': int(raw['description'].astype(str)
                                                                .str.startswith('SANGER').sum()),
                               'n_compounds_median_gt_10uM': int((per['ic50_median_nM'] > IC50_ACTIVE_NM).sum()),
                               'max_ic50_nM': float(raw['standard_value'].max())}

    # known answer: Hep G2 median per drug == the existing loader + collapse route
    from loader import load_IC50
    from validations.chembl.final_step_correlations_IC50_CS import collapse_profiles_to_drug
    ref, _ = load_IC50(conf.ic50_file, CANCER, cell_line='HEPG2', IC50_ONLY=True, IC_50_binchen_SD5=True)
    ref = collapse_profiles_to_drug(ref, score_col='standard_value', drug_col=DRUG, how='median')
    ref = ref.set_index(DRUG)['standard_value']
    d = ic[('sd8', 'hepg2')]['ic50_median_nM'].reindex(ref.index)
    checks['known_answer_hepg2_median_vs_loader'] = {'n': len(ref), 'n_same_drugs':
                                                     int(set(ref.index) == set(ic[('sd8', 'hepg2')].index)),
                                                     'max_abs_diff': float((d - ref).abs().max())}
    raw_h, _ = load_IC50(conf.ic50_file, CANCER, cell_line='HUH7', IC50_ONLY=True, IC_50_binchen_SD5=True)
    checks['loader_load_IC50_HUH7_rows'] = len(raw_h)

    # L1000
    md = read_lincs_metadata(dtype={'id': str})[['id', 'pert_id', DRUG, 'cell_id', 'pert_dose', 'pert_time']]
    md['pert_dose'] = pd.to_numeric(md['pert_dose'], errors='coerce')
    md['pert_time'] = pd.to_numeric(md['pert_time'], errors='coerce')
    l1000 = set(md[DRUG].dropna())

    # ChEMBL
    acts, mols, assays, recs = load_chembl()
    checks['chembl_status'] = recs['status']
    checks['chembl_cell_records'] = {c: {k: recs[c].get(k) for k in ('cell_name', 'cellosaurus_id', 'efo_id',
                                                                      'cell_source_tissue')}
                                     for c in (HUH7_CELL_ID, WRONG_CELL_ID)}
    checks['chembl_targets'] = {t: {k: r.get(k) for k in ('pref_name', 'target_type', 'cell_line')}
                                for t, r in recs['targets'].items()}
    mp = map_chembl(mols, sd8_all, l1000)
    checks['chembl_map_methods'] = mp['map_method'].fillna('unmapped').value_counts().to_dict()
    unmapped = {}
    for ln in LINES:
        a_eq, per, unm, flt = chembl_per_line(acts[ln], mp)
        ic[('chembl', ln)] = per
        unmapped[ln] = unm
        flt['n_nM_eq_rows_sanger'] = int(a_eq.drop_duplicates('activity_id')['assay_description'].astype(str)
                                         .str.startswith('SANGER').sum())
        flt['n_unmapped_molecules'] = len(unm)
        flt['n_l1000_compounds_in_lincs_metadata'] = int(per.index.isin(l1000).sum())
        checks[f'chembl_{ln}'] = flt
        if ln == 'huh7':
            ac = a_eq.merge(assays[['assay_chembl_id', 'cell_chembl_id']], on='assay_chembl_id', how='left')
            checks['chembl_huh7_rows_by_assay_cell_id'] = ac['cell_chembl_id'].fillna('none').value_counts().to_dict()
            # known answer: SD8 HuH-7 rows found in ChEMBL 37 (same compound, same value)
            sraw = sd8[(sd8.cl_norm == 'HUH7') & (sd8.standard_type == 'IC50')]
            pairs = set(zip(a_eq[DRUG], a_eq['standard_value'].round(3)))
            hit = [(r[DRUG], round(r.standard_value, 3)) in pairs for _, r in sraw.iterrows()]
            checks['known_answer_sd8_huh7_rows_in_chembl'] = {'n_sd8_rows': len(sraw), 'n_found': int(sum(hit))}
            # SD8 SANGER rows vs the SANGER rows of the ChEMBL release, same compound
            sang = a_eq[a_eq['assay_description'].astype(str).str.startswith('SANGER')]
            sm = sang[sang[DRUG].notna()].groupby(DRUG)['standard_value'].median()
            checks['chembl_huh7_sanger_documents'] = sang.drop_duplicates('activity_id')['document_chembl_id'].value_counts().to_dict()
            checks['sd8_huh7_vs_chembl_sanger_median_nM'] = {
                n: {'sd8': float(sraw.loc[sraw[DRUG] == n, 'standard_value'].median()), 'chembl': float(sm[n])}
                for n in sorted(set(sm.index) & set(sraw[DRUG]))}
        if ln == 'hepg2':
            sraw = sd8[(sd8.cl_norm == 'HEPG2') & (sd8.standard_type == 'IC50')]
            pairs = set(zip(a_eq[DRUG], a_eq['standard_value'].round(3)))
            hit = [(r[DRUG], round(r.standard_value, 3)) in pairs for _, r in sraw.iterrows()]
            checks['known_answer_sd8_hepg2_rows_in_chembl'] = {'n_sd8_rows': len(sraw), 'n_found': int(sum(hit))}

    # coverage universes
    pdc = pd.read_csv(OUT_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', sep='\t')
    pdc = pdc[pdc.cancer == CANCER]
    h0 = hashlib.sha256(FROZEN.read_bytes()).hexdigest()
    frz = pd.read_csv(FROZEN, sep='\t')
    frz = frz[frz.cancer == CANCER]
    uni = {}
    for c in CONFIGS:
        uni[f'wsRGES64_{c}'] = set(pdc[(pdc.config == c) & (pdc.collapse == 'wsRGES')][DRUG])
        uni[f'sRGES71_{c}'] = set(pdc[(pdc.config == c) & (pdc.collapse == 'sRGES_all')][DRUG])
    uni['wsRGES58_DEG_binchen_r'] = set(frz[frz.collapse == 'wsRGES'][DRUG])
    runs = pd.read_csv(OUT_DIR / 'tcga_wsRGES_cs_runs_used.tsv', sep='\t')
    n_inst, run_ids = {}, {}
    for ln, v in LINES.items():
        for c in CONFIGS:
            s, n, rid = line_drugs(md, runs, v['lincs'], c)
            if s is None:
                continue
            uni[f'line_{v["lincs"]}_{c}'] = s
            run_ids[f'{v["lincs"]}_{c}'] = rid
            if c == 'DEG':
                n_inst[v['lincs']] = n
    checks['cs_run_ids'] = run_ids
    best_hep = set(pdc[(pdc.config == 'DEG') & (pdc.collapse == 'best')][DRUG])
    checks['known_answer_line_HEPG2_DEG_vs_best'] = {'n_line': len(uni['line_HEPG2_DEG']), 'n_best': len(best_hep),
                                                     'equal': uni['line_HEPG2_DEG'] == best_hep}
    checks['wsRGES64_sets_equal_across_configs'] = all(uni[f'wsRGES64_{c}'] == uni['wsRGES64_DEG'] for c in CONFIGS)
    checks['line_HUH7_sets_equal_across_configs'] = all(uni.get(f'line_HUH7_{c}') == uni['line_HUH7_DEG']
                                                        for c in CONFIGS)
    tsr_files = [p.name for p in (conf.CS_IN_DRUG_DIR / 'all').glob('*_6h_24h_signature_gene_id.pkl')]
    tsr_keys = {key(n[:-len('_6h_24h_signature_gene_id.pkl')]) for n in tsr_files}
    uni['TSR'] = {d for d in l1000 if key(d) in tsr_keys}
    checks['tsr_n_signatures'] = len(tsr_files)
    checks['tsr_n_l1000_names'] = len(uni['TSR'])
    checks['universe_n_drugs'] = {u: len(s) for u, s in uni.items()}

    # coverage table
    names = set().union(*[set(v.index) for v in ic.values()])
    tab = pd.DataFrame(index=sorted(names))
    tab.index.name = DRUG
    tab['in_L1000'] = tab.index.isin(l1000)
    inchi = sd8_all.dropna().drop_duplicates(DRUG).set_index(DRUG)['standard_inchi']
    tab['standard_inchi'] = tab.index.map(inchi)
    for (src, ln), per in ic.items():
        p = f'{src}_{ln}'
        tab[f'{p}_n_rows'] = per['n_rows'].reindex(tab.index).fillna(0).astype(int)
        tab[f'{p}_ic50_median_nM'] = per['ic50_median_nM'].reindex(tab.index)
        tab[f'{p}_ic50_min_nM'] = per['ic50_min_nM'].reindex(tab.index)
        tab[f'{p}_active'] = (tab[f'{p}_ic50_median_nM'] <= IC50_ACTIVE_NM).where(tab[f'{p}_n_rows'] > 0)
    cm = pd.concat([ic[('chembl', ln)][['map_method', 'molecule_ids']] for ln in LINES])
    cm = cm.groupby(level=0).agg(lambda x: '|'.join(sorted(set('|'.join(x).split('|')))))
    tab['chembl_map_method'] = cm['map_method'].reindex(tab.index)
    tab['chembl_molecule_ids'] = cm['molecule_ids'].reindex(tab.index)
    for u, s in uni.items():
        tab[f'in_{u}'] = tab.index.isin(s)
    for l_, n in n_inst.items():
        tab[f'n_inst_{l_}'] = n.reindex(tab.index).fillna(0).astype(int)
    for c in tab.columns:
        if c.startswith('in_') and c != 'in_L1000':
            tab[c] = tab[c].fillna(False).astype(bool)
        if c.endswith('_n_rows') or c.startswith('n_inst_'):
            tab[c] = tab[c].fillna(0).astype(int)
    tab = tab.reset_index()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tab.to_csv(OUT_DIR / 'LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv', sep='\t', index=False)

    # counts
    cnt = []
    for src in ('sd8', 'chembl'):
        for ln in LINES:
            m = tab[(tab[f'{src}_{ln}_n_rows'] > 0) & tab['in_L1000']]
            cnt.append({'source': src, 'line': ln, 'universe': 'L1000', 'n_compounds': len(m),
                        'n_active': int(m[f'{src}_{ln}_active'].astype(bool).sum())})
            for u in uni:
                mm = m[m[f'in_{u}']]
                cnt.append({'source': src, 'line': ln, 'universe': u, 'n_compounds': len(mm),
                            'n_active': int(mm[f'{src}_{ln}_active'].astype(bool).sum())})
    cnt = pd.DataFrame(cnt)
    cnt.to_csv(OUT_DIR / 'LIHC_HUH7_vs_HEPG2_IC50_coverage_counts.tsv', sep='\t', index=False)

    # agreement between sources and lines
    agr = {}
    for a, b in [(('sd8', 'huh7'), ('sd8', 'hepg2')), (('chembl', 'huh7'), ('chembl', 'hepg2')),
                 (('sd8', 'huh7'), ('chembl', 'huh7')), (('sd8', 'hepg2'), ('chembl', 'hepg2'))]:
        ca, cb = f'{a[0]}_{a[1]}_ic50_median_nM', f'{b[0]}_{b[1]}_ic50_median_nM'
        s = tab[tab['in_L1000']].dropna(subset=[ca, cb])
        r = spearmanr(s[ca], s[cb]).statistic if len(s) > 2 else np.nan
        agr[f'{"_".join(a)}__vs__{"_".join(b)}'] = {'n': len(s), 'spearman': float(r),
                                                   'n_active_both': int(((s[ca] <= IC50_ACTIVE_NM) &
                                                                         (s[cb] <= IC50_ACTIVE_NM)).sum())}
    checks['agreement'] = agr

    h1 = hashlib.sha256(FROZEN.read_bytes()).hexdigest()
    checks['frozen_binchen_r'] = {'sha256_before': h0, 'sha256_after': h1, 'expected': FROZEN_SHA256,
                                  'identical': h0 == h1 == FROZEN_SHA256,
                                  'mtime': datetime.fromtimestamp(FROZEN.stat().st_mtime).isoformat()}
    (OUT_DIR / 'step6_huh7_audit_checks.json').write_text(json.dumps(checks, indent=1, default=str))

    # figure
    IMG_OUT.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    for i, src in enumerate(('sd8', 'chembl')):
        ca, cb = f'{src}_hepg2_ic50_median_nM', f'{src}_huh7_ic50_median_nM'
        s = tab[tab['in_L1000']].dropna(subset=[ca, cb])
        ax[i].scatter(np.log10(s[ca]), np.log10(s[cb]), s=18, alpha=.7)
        lim = [min(np.log10(s[[ca, cb]]).min().min(), 0) - .3, np.log10(s[[ca, cb]]).max().max() + .3] \
            if len(s) else [0, 5]
        ax[i].plot(lim, lim, 'k:', lw=.8)
        ax[i].axvline(4, c='grey', lw=.6, ls='--')
        ax[i].axhline(4, c='grey', lw=.6, ls='--')
        ax[i].set_xlabel('Hep G2 median IC50, log10 nM')
        ax[i].set_ylabel('HuH-7 median IC50, log10 nM')
        ax[i].set_title(f'{"SD8 (Chen 2017)" if src == "sd8" else "ChEMBL 37"}: n = {len(s)} L1000 compounds, '
                        f'Spearman {agr[f"{src}_huh7__vs__{src}_hepg2"]["spearman"]:.2f}', fontsize=9)
    us = ['L1000', 'line_HUH7_DEG', 'line_HEPG2_DEG', 'wsRGES64_DEG', 'sRGES71_DEG', 'wsRGES58_DEG_binchen_r', 'TSR']
    piv = cnt[cnt.universe.isin(us)].pivot_table(index='universe', columns=['source', 'line'],
                                                 values='n_compounds').reindex(us)
    piv.plot.barh(ax=ax[2])
    ax[2].invert_yaxis()
    ax[2].set_xlabel('L1000 compounds with IC50')
    ax[2].set_title('Coverage of the IC50 compounds', fontsize=9)
    ax[2].legend(fontsize=7, loc='lower right')
    fig.tight_layout()
    fig.savefig(IMG_OUT / 'LIHC_HUH7_vs_HEPG2_IC50.png', dpi=150)

    print(json.dumps(checks, indent=1, default=str))
    print(cnt.pivot_table(index='universe', columns=['source', 'line'], values='n_compounds').to_string())


if __name__ == '__main__':
    main()

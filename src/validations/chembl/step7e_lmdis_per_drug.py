"""
Per-drug scores of the landmark-only disease signatures (`<cancer>_LM`) of BRCA, LIHC and COAD,
appended to the per-drug `corrected` table of the TCGA cancers.

Design
------
- Configurations: CONFIGS (DEG, DEG_LM, mith, mith_LM, mith_pw) scored against the landmark-filtered
  disease signature `<cancer>_LM` instead of the full-genome signature `<cancer>`. The connectivity
  score runs are the `bin_chen` runs of conf.cs_log_filename with disease run `<cancer>_LM` and drug
  run `<line>_LM` (the validation line of the cancer: MCF7, HEPG2, HT29), from CS_CUTOFF on; the most
  recent run of each configuration is used. `mith_pw_filt` has no `<cancer>_LM` run and is not scored.
- A configuration whose per-drug scores equal those of a configuration already in the per-drug table
  for the same cancer (same drugs, every collapse they share, within DUP_TOL) is not written, and the
  configuration it duplicates is reported: the landmark filter of the disease signature changes
  nothing when the configuration does not run MITHrIL, because the common genes of the disease
  signature and the landmark-only drug signature are the landmark genes either way. Any such block
  already in the per-drug table is removed.
- Instance scores: recomputed from the run's disease and drug inputs with
  connectivity_score.rank_genes / compute_KS / calculate_RGES, KS positions 1..r (the convention of
  the per-instance runs of the other configurations). Known-answer check: the same computation with
  positions 0..r-1 reproduces the stored scores of every run (max |difference| per run, written to
  step7e_lmdis_checks.tsv).
- Collapses: `best_MBL` (most negative instance score on the matched line) and `sRGES_MBL`
  (final_step_correlations_IC50_CS.collapse_profiles_to_drug, srges_diff_mode 'corrected') over the
  instances of the validation line with dose > 0 and time 6 or 24 h. The all-line collapses
  (wsRGES, wsRGES_chen2017w, sRGES_all, best_all, topline_*) have no `<cancer>_LM` runs on the other
  LINCS lines and are not computed.
- Configuration label in the output table: `<config>_LMdisease`.
- Every block (cancer, config, collapse) written here replaces the block of the same key if present;
  all other rows are kept and checked unchanged after the write.
- Sign convention: more negative = stronger reversal of the disease signature.

Inputs
------
conf.cs_log_filename; CS runs via loader.load_cs_run; the disease signatures of
conf.CS_DIR/input/disease_signature_2025/<cancer>_LM and the drug signatures of
conf.CS_DIR/input/drug_signature_2025/<line>_LM; conf.LINCS_METADATA_PATH; conf.LINCS_BC_DATA
(landmark gene ids).

Outputs (conf.BINCHEN_VALIDATION_OUT_DIR)
-----------------------------------------
- tcga_wsRGES_per_drug_corrected.tsv, updated in place (columns: cancer, config, collapse,
  pert_iname, score, n_instances, n_cell_lines).
- step7e_lmdis_per_drug.tsv: the appended rows alone, same columns.
- step7e_lmdis_checks.tsv: one row per (cancer, config): cs_run_id, instances, max |0..r-1
  recomputation - stored score|, fraction of instances whose score differs between the two KS
  conventions, max and median |difference|, drugs after each collapse, the configuration
  the block duplicates (empty if none) and whether it was written.

Usage
-----
    cd src && PYTHONPATH=. python validations/chembl/step7e_lmdis_per_drug.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '1'

import time

import pandas as pd
from joblib import Parallel, delayed

import conf
from connectivity_score import calculate_RGES, compute_KS, get_common_genes, rank_genes
from loader import (load_cs_run, load_disease_signature, load_landmark_gene_ids,
                    load_single_signature_cs_input, read_lincs_metadata)
from validations.chembl.final_step_correlations_IC50_CS import collapse_profiles_to_drug
from validations.chembl.step7a_append_pwfilt_and_topline_per_drug import append_new_blocks
from validations.chembl.step7c_ks_convention_effect import cols_of
from validations.chembl.wsRGES_IC50_correlations import CANCERS, CS_CUTOFF, DRUG, LINE_COLLAPSES
from validations.chembl.wsRGES_tcga_corrected_offsets import COLS, CORR_MODE, OUT_DIR

CONFIGS = {  # label: (mith, cs_on_LM, CS_ON_PATHWAYS)
    'DEG': (0, 0, 0),
    'DEG_LM': (0, 1, 0),
    'mith': (1, 0, 0),
    'mith_LM': (1, 1, 0),
    'mith_pw': (1, 0, 1),
}
LABEL_SUFFIX = '_LMdisease'
RUN_RE = r'(\d\d_\d\d_\d{4}_\d\d_\d\d)_(.*)_bin_chen_connectivity_score'
N_WORKERS = 10
DIFF_TOL = 1e-12
DUP_TOL = 1e-12  # a block this close to the full-genome block of the same configuration is not written


def lmdis_runs():
    """The most recent post-CS_CUTOFF `bin_chen` run of each (cancer, configuration) on the landmark
    disease signature and the validation line."""
    log = pd.read_csv(conf.cs_log_filename, sep='\t')
    ex = log['cs_run_id'].astype(str).str.extract(RUN_RE)
    log = log.assign(_ts=pd.to_datetime(ex[0], format='%d_%m_%Y_%H_%M'), config=ex[1]).dropna(subset=['config'])
    rows = []
    for cancer, line in CANCERS.items():
        sub = log[(log['disease_run_id'] == f'{cancer}_LM') & (log['drug_run_id'] == f'{line}_LM')
                  & (log['_ts'] >= CS_CUTOFF) & log['config'].isin(CONFIGS)]
        for label, g in sub.groupby('config'):
            r = g.loc[g['_ts'].idxmax()]
            m, lm, pw = CONFIGS[label]
            assert (int(r['mith']), int(r['cs_on_LM']), int(bool(r['CS_ON_PATHWAYS']))) == (m, lm, pw), label
            rows.append({'cancer': cancer, 'line': line, 'config': label, 'cs_run_id': r['cs_run_id'],
                         'n_rows': int(r['n_results_rows'])})
        missing = sorted(set(CONFIGS) - set(sub['config']))
        assert not missing, f'{cancer}_LM: no post-cutoff bin_chen run for {missing}'
    return pd.DataFrame(rows)


def score_run(cancer, line, label, cs_run_id, n_rows):
    """Instance scores of one `<cancer>_LM` run under both KS conventions."""
    mith, lm, pw = CONFIGS[label]
    id_col, uom, pcol = cols_of(mith, pw)
    disease = f'{cancer}_LM'
    stored, _, rid = load_cs_run(disease=disease, landmark_disease=False, selected_cs_run_id=cs_run_id,
                                 verbose=False)
    assert rid == cs_run_id and len(stored) == n_rows, (rid, len(stored), n_rows)
    folder = conf.CS_DIR / 'input' / 'drug_signature_2025' / f'{line}_LM'
    dis = load_disease_signature(disease, cs_input_dir=conf.CS_DIR / 'input' / 'disease_signature_2025' / disease,
                                 mith=bool(mith), pathway=bool(pw), source='other')[[id_col, uom, pcol]]
    ids = stored['LINCS_id'].astype(str).tolist()
    drug0 = load_single_signature_cs_input(ids[0], folder, mith=bool(mith), pathway=bool(pw))
    lm_ids = None
    if lm:
        lm_ids = [str(x) for x in load_landmark_gene_ids(conf.LINCS_BC_DATA)]
        dis = dis[dis[id_col].isin(lm_ids)].reset_index(drop=True)
        drug0 = drug0[drug0[id_col].isin(lm_ids)].reset_index(drop=True)
    dci, _ = get_common_genes(dis, drug0, id_col=id_col)
    dis = dis.iloc[dci].reset_index(drop=True)
    up, dn = dis[dis[uom] > 0], dis[dis[uom] < 0]
    rows = []
    for sid in ids:
        drug = load_single_signature_cs_input(sid, folder, mith=bool(mith), pathway=bool(pw))
        if lm:
            drug = drug[drug[id_col].isin(lm_ids)].reset_index(drop=True)
        drug = drug[[id_col, uom, pcol]]
        v_up = rank_genes(drug, up, uom, uom, id_col=id_col)
        v_dn = rank_genes(drug, dn, uom, uom, id_col=id_col)
        s = []
        for shift in (1, 0):  # 0..r-1, then 1..r
            au, bu, _, _ = compute_KS(up[id_col], v_up - shift, drug[id_col])
            ad, bd, _, _ = compute_KS(dn[id_col], v_dn - shift, drug[id_col])
            s.append(calculate_RGES(au, ad, bu, bd))
        rows.append((sid, s[0], s[1]))
    out = pd.DataFrame(rows, columns=['LINCS_id', 'cs_0based', 'cs_1based'])
    out['stored'] = stored['connectivity_score'].to_numpy()
    out['cancer'], out['config'], out['cell_line'] = cancer, label, line
    return out


def collapse_line(inst, md):
    """`best_MBL` and `sRGES_MBL` of the instances of one run (dose > 0, time 6 or 24 h)."""
    x = inst.assign(LINCS_id=inst['LINCS_id'].astype(str)).merge(md, left_on='LINCS_id', right_on='id')
    for c in ('pert_dose', 'pert_time', 'connectivity_score'):
        x[c] = pd.to_numeric(x[c], errors='coerce')
    x = x[(x['pert_dose'] > 0) & x['pert_time'].isin([6, 24])][['LINCS_id', DRUG, 'connectivity_score']]
    out = []
    line_label = {'best': 'best_MBL', 'srges': 'sRGES_MBL'}
    for how in LINE_COLLAPSES:
        kw = {'srges_kwargs': {'srges_diff_mode': CORR_MODE}} if how == 'srges' else {}
        s = collapse_profiles_to_drug(x, score_col='connectivity_score', drug_col=DRUG, how=how, **kw)
        out.append(pd.DataFrame({'collapse': line_label.get(how, how), DRUG: s[DRUG], 'score': s['connectivity_score'],
                                 'n_instances': s[DRUG].map(x.groupby(DRUG).size()), 'n_cell_lines': 1}))
    return pd.concat(out, ignore_index=True)


def duplicate_of(per_drug, cands, cancer):
    """The configuration of `cands` (cancer, config, collapse, drug, score) whose scores equal those
    of `per_drug` on the same cancer -- same drugs, every collapse, within DUP_TOL -- or None."""
    sub = cands[cands['cancer'] == cancer]
    want = {c: g.set_index(DRUG)['score'] for c, g in per_drug.groupby('collapse')}
    for config, g in sub.groupby('config'):
        have = {c: h.set_index(DRUG)['score'] for c, h in g.groupby('collapse')}
        shared = set(have) & set(want)
        if not shared:
            continue
        if all(a.index.equals(b.index) and float((a - b).abs().max()) <= DUP_TOL
               for c, a in ((c, want[c].sort_index()) for c in shared)
               for b in [have[c].sort_index()]):
            return config
    return None


def drop_stale_blocks(path, keep_labels):
    """Remove the `*_LMdisease` blocks of `path` whose configuration is not in `keep_labels`."""
    df = pd.read_csv(path, sep='\t')
    stale = df['config'].astype(str).str.endswith(LABEL_SUFFIX) & ~df['config'].isin(keep_labels)
    if stale.any():
        df.loc[~stale].to_csv(path, sep='\t', index=False)
        print(f'{path.name}: removed {int(stale.sum())} rows of '
              f'{sorted(df.loc[stale, "config"].unique())}', flush=True)


def main():
    assert conf.srges_diff_mode == CORR_MODE
    md = read_lincs_metadata(dtype={'id': str})[['id', 'pert_id', DRUG, 'cell_id', 'pert_dose', 'pert_time']]
    runs = lmdis_runs()
    print(runs.to_string(index=False), flush=True)
    t0 = time.time()
    parts = Parallel(n_jobs=N_WORKERS, verbose=5)(
        delayed(score_run)(r['cancer'], r['line'], r['config'], r['cs_run_id'], r['n_rows'])
        for _, r in runs.iterrows())
    print(f'scored {sum(len(p) for p in parts)} instances in {time.time() - t0:.0f} s', flush=True)

    path = OUT_DIR / 'tcga_wsRGES_per_drug_corrected.tsv'
    full = pd.read_csv(path, sep='\t')
    full = full[~full['config'].astype(str).str.endswith(LABEL_SUFFIX)]  # blocks of an earlier run of this script
    tabs, checks = [], []
    for (_, r), inst in zip(runs.iterrows(), parts):
        d_stored = (inst['cs_0based'] - inst['stored']).abs()
        d_conv = (inst['cs_1based'] - inst['cs_0based']).abs()
        per_drug = collapse_line(inst.rename(columns={'cs_1based': 'connectivity_score'}), md)
        label = r['config'] + LABEL_SUFFIX
        block = per_drug.assign(cancer=r['cancer'], config=label)[COLS]
        cands = pd.concat([full] + tabs, ignore_index=True)
        dup = duplicate_of(per_drug, cands, r['cancer'])
        if dup is None:
            tabs.append(block)
        checks.append({'cancer': r['cancer'], 'config': label, 'cs_run_id': r['cs_run_id'],
                       'n_instances': len(inst), 'max_abs_0based_minus_stored': float(d_stored.max()),
                       'frac_instances_differing': float((d_conv > DIFF_TOL).mean()),
                       'max_abs_conv_diff': float(d_conv.max()), 'median_abs_conv_diff': float(d_conv.median()),
                       **{f'n_drugs_{c}': int((per_drug['collapse'] == c).sum()) for c in LINE_COLLAPSES},
                       'duplicate_of': dup or '', 'written': dup is None})
    new = pd.concat(tabs, ignore_index=True)
    chk = pd.DataFrame(checks)
    assert (chk['max_abs_0based_minus_stored'] < 1e-9).all(), 'stored scores not reproduced with 0..r-1'

    new.to_csv(OUT_DIR / 'step7e_lmdis_per_drug.tsv', sep='\t', index=False)
    chk.to_csv(OUT_DIR / 'step7e_lmdis_checks.tsv', sep='\t', index=False, float_format='%.6g')
    drop_stale_blocks(path, set(new['config']))
    append_new_blocks(path, new)
    print(chk.to_string(index=False), flush=True)
    print(f'\n{len(new)} rows written, {new.groupby(["cancer", "config"]).ngroups} (cancer, config) blocks; '
          f'{int((~chk["written"]).sum())} configurations identical to the full-genome disease signature',
          flush=True)


if __name__ == '__main__':
    main()

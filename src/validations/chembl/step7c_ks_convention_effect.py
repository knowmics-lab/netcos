"""
Effect of the KS position convention (0..r-1 vs 1..r) on the TCGA per-instance connectivity scores
and on their Spearman correlation with IC50.

Design
------
- Runs: every per-instance CS run of tcga_wsRGES_cs_runs_used.tsv (BRCA, LIHC, COAD x DEG, mith,
  mith_LM, mith_pw x 71 LINCS lines), as stored (computed with KS positions 0..r-1).
- Recomputation: for every instance of every run, the bin_chen RGES (connectivity_score.rank_genes,
  compute_KS, calculate_RGES; the body of bin_chen_connectivity without its permutation p-value) on
  the run's disease and drug inputs, prepared as in cs_batch.run_connectivity_score_drugs_batch
  (common items; landmark genes for mith_LM; DEG disease signature `<cancer>_signature_gene_id.txt`).
  rank_genes returns positions 1..r; positions 0..r-1 are the same minus 1.
  Known-answer check: the 0..r-1 scores reproduce the stored scores (max |difference| per run).
- Per-drug scores: wsRGES and sRGES_all of wsRGES_tcga_corrected_offsets.collapse ('corrected'
  assignment, 64-line TCGA weights) from the 0..r-1 and from the 1..r instance scores.
- IC50 comparison: Spearman rho with IC50 of both versions on the panels of
  step7_tcga_ic50_comparison.py (BRCA bulk, LIHC and COAD panels), the difference
  rho(1..r) - rho(0..r-1), and the paired-bootstrap 95% CI of that difference (step7 delta_ci).
- No CS run is written and conf.cs_log_filename is not modified.

Inputs
------
conf.BINCHEN_VALIDATION_OUT_DIR/tcga_wsRGES_cs_runs_used.tsv, tcga_cell_line_weights.tsv,
LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv; CS runs via loader.load_cs_run; disease and drug CS inputs in
conf.CS_DIR/input/; conf.ic50_file (SD8.xlsx); LINCS metadata.

Outputs (conf.BINCHEN_VALIDATION_OUT_DIR)
-----------------------------------------
- step7c_ks_convention_instances.tsv: per (cancer, config): instances, max |0..r-1 recompute - stored|,
  fraction of instances whose score differs between conventions (|difference| > 1e-12), max and
  median |difference|.
- step7c_ks_convention_ic50.tsv: per (panel, config, collapse): n, rho with 0..r-1, rho with 1..r,
  difference and its 95% CI.

Usage
-----
    cd src && PYTHONPATH=. python validations/chembl/step7c_ks_convention_effect.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '1'

import time

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

import conf
from connectivity_score import calculate_RGES, compute_KS, get_common_genes, rank_genes
from loader import (cor_weights_for_disease, load_cs_run, load_disease_signature, load_landmark_gene_ids,
                    load_single_signature_cs_input, read_lincs_metadata)

OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR
CANCERS = {'BRCA': 'MCF7', 'LIHC': 'HEPG2', 'COAD': 'HT29'}
CONFIGS = {  # label: (mith, cs_on_LM, CS_ON_PATHWAYS)
    'DEG': (0, 0, 0),
    'mith': (1, 0, 0),
    'mith_LM': (1, 1, 0),
    'mith_pw': (1, 0, 1),
}
N_WORKERS = 12
DIFF_TOL = 1e-12


def cols_of(mith, pw):
    if pw:
        return 'ID', 'Corrected Accumulator', 'Adjusted pValue'
    return 'gene_id', ('Perturbation' if mith else 'DE_log2_FC'), 'adj.p.value'


def score_both(dis, drug, id_col, uom):
    up, dn = dis[dis[uom] > 0], dis[dis[uom] < 0]
    v_up = rank_genes(drug, up, uom, uom, id_col=id_col)
    v_dn = rank_genes(drug, dn, uom, uom, id_col=id_col)
    out = []
    for shift in (1, 0):  # 0..r-1, then 1..r
        au, bu, _, _ = compute_KS(up[id_col], v_up - shift, drug[id_col])
        ad, bd, _, _ = compute_KS(dn[id_col], v_dn - shift, drug[id_col])
        out.append(calculate_RGES(au, ad, bu, bd))
    return out


def run_line(cancer, label, cell_line, cs_run_id):
    """0..r-1 and 1..r scores of every instance of one stored per-instance run."""
    mith, lm, pw = CONFIGS[label]
    id_col, uom, pcol = cols_of(mith, pw)
    stored, _, rid = load_cs_run(disease=cancer, landmark_disease=False, selected_cs_run_id=cs_run_id, verbose=False)
    assert rid == cs_run_id
    folder = conf.CS_DIR / 'input' / 'drug_signature_2025' / f'{cell_line}_LM'
    dis = load_disease_signature(cancer, cs_input_dir=conf.CS_DIR / 'input' / 'disease_signature_2025' / cancer,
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
    rows = []
    for sid in ids:
        drug = load_single_signature_cs_input(sid, folder, mith=bool(mith), pathway=bool(pw))
        if lm:
            drug = drug[drug[id_col].isin(lm_ids)].reset_index(drop=True)
        s0, s1 = score_both(dis, drug[[id_col, uom, pcol]], id_col, uom)
        rows.append((sid, s0, s1))
    out = pd.DataFrame(rows, columns=['LINCS_id', 'cs_0based', 'cs_1based'])
    out['stored'] = stored['connectivity_score'].to_numpy()
    out['cancer'], out['config'], out['cell_line'] = cancer, label, cell_line
    return out


def main():
    from validations.chembl.wsRGES_tcga_corrected_offsets import collapse
    from validations.chembl import step7_tcga_ic50_comparison as s7

    used = pd.read_csv(OUT_DIR / 'tcga_wsRGES_cs_runs_used.tsv', sep='\t')
    used = used[used['cell_line'] != 'all']
    jobs = [(r['cancer'], r['config'], r['cell_line'], r['cs_run_id']) for _, r in used.iterrows()
            if r['cancer'] in CANCERS and r['config'] in CONFIGS]
    print(f'{len(jobs)} runs', flush=True)
    t0 = time.time()
    parts = Parallel(n_jobs=N_WORKERS, verbose=5)(delayed(run_line)(*j) for j in jobs)
    inst = pd.concat(parts, ignore_index=True)
    print(f'scored {len(inst)} instances in {time.time() - t0:.0f} s', flush=True)

    inst['d_stored'] = (inst['cs_0based'] - inst['stored']).abs()
    inst['d_conv'] = (inst['cs_1based'] - inst['cs_0based']).abs()
    summ = inst.groupby(['cancer', 'config']).agg(
        n_instances=('LINCS_id', 'size'), max_abs_0based_minus_stored=('d_stored', 'max'),
        frac_instances_differing=('d_conv', lambda x: float((x > DIFF_TOL).mean())),
        max_abs_conv_diff=('d_conv', 'max'), median_abs_conv_diff=('d_conv', 'median')).reset_index()
    summ.to_csv(OUT_DIR / 'step7c_ks_convention_instances.tsv', sep='\t', index=False, float_format='%.6g')
    print(summ.to_string(index=False), flush=True)
    assert (summ['max_abs_0based_minus_stored'] < 1e-9).all(), 'stored scores not reproduced with 0..r-1'

    md = read_lincs_metadata(dtype={'id': str})[['id', 'pert_id', 'pert_iname', 'cell_id', 'pert_dose', 'pert_time']]
    wt = pd.read_csv(OUT_DIR / 'tcga_cell_line_weights.tsv', sep='\t')
    cov = pd.read_csv(OUT_DIR / 'LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv', sep='\t')
    bc = {c: s7.load_binchen_published(c) for c in CANCERS}
    ic50 = {
        'BRCA__MCF7__SD8': s7.load_sd8_ic50('BRCA', 'MCF7'),
        'COAD__HT29__SD8': s7.load_sd8_ic50('COAD', 'HT29'),
        'LIHC__HUH7__SD8': s7.load_coverage_ic50(cov, 'sd8_huh7_ic50_median_nM'),
        'LIHC__HUH7__ChEMBL37': s7.load_coverage_ic50(cov, 'chembl_huh7_ic50_median_nM'),
        'LIHC__HEPG2__SD8': s7.load_coverage_ic50(cov, 'sd8_hepg2_ic50_median_nM'),
        'LIHC__HEPG2__ChEMBL37': s7.load_coverage_ic50(cov, 'chembl_hepg2_ic50_median_nM'),
    }
    stored_tab = pd.read_csv(OUT_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', sep='\t')
    rows = []
    for (cancer, label), g in inst.groupby(['cancer', 'config']):
        w_tcga = dict(zip(wt.loc[wt.cancer == cancer, 'lincs_cell_id'], wt.loc[wt.cancer == cancer, 'cor']))
        w_chen = cor_weights_for_disease(cancer)
        per = {}
        for conv, col in (('0based', 'cs_0based'), ('1based', 'cs_1based')):
            x = g[['LINCS_id', col]].rename(columns={col: 'connectivity_score'})
            t = collapse(x, md, CANCERS[cancer], w_tcga, w_chen, 'corrected')
            per[conv] = {c: t[t['collapse'] == c].set_index('pert_iname')['score'] for c in ('wsRGES', 'sRGES_all')}
        for c in ('wsRGES', 'sRGES_all'):
            s = stored_tab[(stored_tab['cancer'] == cancer) & (stored_tab['config'] == label)
                           & (stored_tab['collapse'] == c)].set_index('pert_iname')['score']
            d = float((per['0based'][c] - s.reindex(per['0based'][c].index)).abs().max())
            print(f'known answer {cancer} {label} {c}: 0..r-1 collapse vs stored table max |diff| {d:.1e}', flush=True)
            assert d < 1e-9 and len(s) == len(per['0based'][c]), (cancer, label, c, d)
        for pid, y in ic50.items():
            if not pid.startswith(cancer + '__'):
                continue
            for coll in ('wsRGES', 'sRGES_all'):
                a, b = per['1based'][coll], per['0based'][coll]
                n0, r0, _, _, _ = s7.rho_ci(b, y)
                n1, r1, _, _, _ = s7.rho_ci(a, y)
                nd, _, d, lo, hi, _ = s7.delta_ci(a, b, y)
                rows.append({'panel': pid, 'cancer': cancer, 'config': label, 'collapse': coll, 'n_drugs': n0,
                             'rho_0based': r0, 'rho_1based': r1, 'delta_rho': d, 'delta_ci_lo': lo, 'delta_ci_hi': hi,
                             'n_shared': nd})
    res = pd.DataFrame(rows)
    res.to_csv(OUT_DIR / 'step7c_ks_convention_ic50.tsv', sep='\t', index=False, float_format='%.6g')
    print(res.round(4).to_string(index=False), flush=True)


if __name__ == '__main__':
    main()

"""
Append `mith_pw_filt` (all collapses) and `topline_wsRGES` / `topline_sRGES`
(median random-pair similarity cutoff > 0.450997, across all representations)
to the existing unfiltered `corrected` per-drug tables:
  - other_outputs/binchen2017_validation/tcga_wsRGES_per_drug_corrected.tsv
  - other_outputs/binchen2017_validation/brca_lumA_wsRGES_per_drug_corrected.tsv

Pre-existing rows are verified unchanged; only new (cancer, config, collapse)
blocks are appended. Reuses collapse() and load_instances() from
validations/chembl/wsRGES_tcga_corrected_offsets.py.

Usage:
    cd src && PYTHONPATH=. python validations/chembl/step7a_append_pwfilt_and_topline_per_drug.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '4'

import pandas as pd

import conf
from loader import load_cs_run, read_lincs_metadata, cor_weights_for_disease
from sRGES import compute_sRGES
from validations.chembl.wsRGES_IC50_correlations import CANCERS, DRUG
from validations.chembl.wsRGES_tcga_corrected_offsets import (
    OUT_DIR,
    COLS,
    CORR_MODE,
    collapse,
    load_instances,
)

MEDIAN_CUTOFF = 0.4509971048587436


def load_pwfilt_instances(cancer, runs_df):
    dis_id = f'{cancer}_pwfilt'
    sub = runs_df[(runs_df['disease_run_id'] == dis_id) & (runs_df['CS_METHOD'] == 'bin_chen')].copy()
    sub = sub[sub['drug_run_id'].str.endswith('_LM', na=False)]
    # Keep latest run per cell line if duplicates exist
    sub = sub.sort_values('timestamp').drop_duplicates(subset=['drug_run_id'], keep='last')
    assert len(sub) == 71, f'Expected 71 pwfilt runs for {dis_id}, got {len(sub)}'
    parts = []
    for _, r in sub.iterrows():
        df, _, run_id = load_cs_run(
            disease=dis_id, landmark_disease=False, selected_cs_run_id=r['cs_run_id'], verbose=False
        )
        assert run_id == r['cs_run_id']
        cell = r['drug_run_id'][:-3]
        parts.append(df[['LINCS_id', 'connectivity_score', 'cs_p_value']].assign(cell_line=cell))
    return pd.concat(parts, ignore_index=True)


def topline_collapses(inst, md, w_tcga, top_lines, mode=CORR_MODE):
    x = inst.assign(LINCS_id=inst['LINCS_id'].astype(str)).merge(md, left_on='LINCS_id', right_on='id')
    for c in ('pert_dose', 'pert_time', 'connectivity_score'):
        x[c] = pd.to_numeric(x[c], errors='coerce')
    x_top = x[x['cell_id'].isin(top_lines)].copy()
    kept_top = x_top[(x_top['pert_dose'] > 0) & x_top['pert_time'].isin([6, 24])]
    w_top = {k: v for k, v in w_tcga.items() if k in top_lines}
    out = []
    for name, w in [('topline_wsRGES', w_top), ('topline_sRGES', None)]:
        s = compute_sRGES(
            x_top,
            score_col='connectivity_score',
            drug_col=DRUG,
            cell_col='cell_id',
            cell_line_weights=w,
            srges_diff_mode=mode,
        )
        k = kept_top[kept_top['cell_id'].isin(w)] if w is not None else kept_top
        out.append(
            pd.DataFrame({
                'collapse': name,
                DRUG: s[DRUG],
                'score': s['sRGES'],
                'n_instances': s['n'],
                'n_cell_lines': s[DRUG].map(k.groupby(DRUG)['cell_id'].nunique()),
            })
        )
    return pd.concat(out, ignore_index=True)


def append_new_blocks(path, new_df):
    existing = pd.read_csv(path, sep='\t')
    new_keys = set(zip(new_df['cancer'], new_df['config'], new_df['collapse']))
    # Remove any prior run of the exact new keys (idempotent re-run) while preserving all other rows verbatim
    mask_keep = ~pd.Series(
        [(c, cfg, col) in new_keys for c, cfg, col in zip(existing['cancer'], existing['config'], existing['collapse'])],
        index=existing.index,
    )
    kept = existing.loc[mask_keep]
    combined = pd.concat([kept, new_df[COLS]], ignore_index=True)
    combined.to_csv(path, sep='\t', index=False)
    print(f'Updated {path.name}: kept {len(kept)} existing rows + appended {len(new_df)} new rows = {len(combined)} total', flush=True)


def main():
    assert conf.srges_diff_mode == 'corrected'
    md = read_lincs_metadata(dtype={'id': str})[['id', 'pert_id', DRUG, 'cell_id', 'pert_dose', 'pert_time']]
    runs_df = pd.read_csv(conf.cs_log_filename, sep='\t', dtype=str)

    # 1) Standard TCGA cancers: BRCA, LIHC, COAD
    wt = pd.read_csv(OUT_DIR / 'tcga_cell_line_weights.tsv', sep='\t')
    top_df = pd.read_csv(OUT_DIR / 'tcga_top_cell_lines.tsv', sep='\t')
    used = pd.read_csv(OUT_DIR / 'tcga_wsRGES_cs_runs_used.tsv', sep='\t')

    tcga_new = []
    for cancer, line in CANCERS.items():
        w_tcga = dict(zip(wt.loc[wt.cancer == cancer, 'lincs_cell_id'], wt.loc[wt.cancer == cancer, 'cor']))
        w_chen = cor_weights_for_disease(cancer)
        top_lines = set(top_df.loc[(top_df['cancer'] == cancer) & (top_df['cutoff'] == 'median'), 'lincs_cell_id'].dropna())
        print(f'\n=== {cancer} (val line={line}, {len(top_lines)} median top lines)', flush=True)

        # topline collapses for existing configs (DEG, mith, mith_LM, mith_pw)
        for label in used.loc[used['cancer'] == cancer, 'config'].unique():
            inst = load_instances(cancer, label, used)
            t_top = topline_collapses(inst, md, w_tcga, top_lines)
            tcga_new.append(t_top.assign(cancer=cancer, config=label)[COLS])
            print(f'  {cancer} {label}: topline_wsRGES + topline_sRGES ({len(t_top)} rows)', flush=True)

        # mith_pw_filt: all standard collapses + topline collapses
        inst_pf = load_pwfilt_instances(cancer, runs_df)
        t_std = collapse(inst_pf, md, line, w_tcga, w_chen, CORR_MODE)
        t_top = topline_collapses(inst_pf, md, w_tcga, top_lines)
        t_all = pd.concat([t_std, t_top], ignore_index=True)
        tcga_new.append(t_all.assign(cancer=cancer, config='mith_pw_filt')[COLS])
        print(f'  {cancer} mith_pw_filt: all collapses + topline ({len(t_all)} rows)', flush=True)

    append_new_blocks(OUT_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', pd.concat(tcga_new, ignore_index=True))

    # 2) BRCA_LumA
    wt_luma = pd.read_csv(OUT_DIR / 'tcga_brca_lumA_cell_line_weights.tsv', sep='\t')
    w_luma = dict(zip(wt_luma['lincs_cell_id'], wt_luma['cor']))
    w_chen_brca = cor_weights_for_disease('BRCA')
    top_luma = set(wt_luma.loc[wt_luma['cor'] > MEDIAN_CUTOFF, 'lincs_cell_id'])
    used_luma = pd.read_csv(OUT_DIR / 'brca_lumA_wsRGES_cs_runs_used.tsv', sep='\t')
    used_luma = used_luma[used_luma['cell_line'].isin(set(md['cell_id']))].copy()
    print(f'\n=== BRCA_LumA (val line=MCF7, {len(top_luma)} median top lines: {sorted(top_luma)})', flush=True)

    luma_new = []
    for label in used_luma['config'].unique():
        sub_u = used_luma[used_luma['config'] == label]
        parts = []
        for _, r in sub_u.iterrows():
            df, _, run_id = load_cs_run(
                disease='BRCA_LumA', landmark_disease=False, selected_cs_run_id=r['cs_run_id'], verbose=False
            )
            assert run_id == r['cs_run_id']
            parts.append(df[['LINCS_id', 'connectivity_score', 'cs_p_value']].assign(cell_line=r['cell_line']))
        inst = pd.concat(parts, ignore_index=True)
        t_top = topline_collapses(inst, md, w_luma, top_luma)
        luma_new.append(t_top.assign(cancer='BRCA_LumA', config=label)[COLS])
        print(f'  BRCA_LumA {label}: topline_wsRGES + topline_sRGES ({len(t_top)} rows)', flush=True)

    inst_pf_luma = load_pwfilt_instances('BRCA_LumA', runs_df)
    t_std = collapse(inst_pf_luma, md, 'MCF7', w_luma, w_chen_brca, CORR_MODE)
    t_top = topline_collapses(inst_pf_luma, md, w_luma, top_luma)
    t_all = pd.concat([t_std, t_top], ignore_index=True)
    luma_new.append(t_all.assign(cancer='BRCA_LumA', config='mith_pw_filt')[COLS])
    print(f'  BRCA_LumA mith_pw_filt: all collapses + topline ({len(t_all)} rows)', flush=True)

    append_new_blocks(OUT_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', pd.concat(luma_new, ignore_index=True))


if __name__ == '__main__':
    main()

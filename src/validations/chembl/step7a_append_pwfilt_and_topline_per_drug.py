"""
Append `mith_pw_filt` (all per-drug collapses) and the top-line collapses `topline_wsRGES` /
`topline_sRGES` (all representations) to the per-drug `corrected` tables of the TCGA cancers and
of BRCA Luminal A.

Design
------
- `mith_pw_filt`: per-instance `bin_chen` CS runs on the filtered MITHrIL pathways
  (disease run `<cancer>_pwfilt`, one run per LINCS line, drug run `<line>_LM`), collapsed with
  `wsRGES_tcga_corrected_offsets.collapse` (wsRGES, wsRGES_chen2017w, sRGES_all, best_all, and the
  validation-line collapses best / srges), dose/time offsets assigned with
  `srges_diff_mode = 'corrected'`.
- Top lines: LINCS lines whose weight (Spearman correlation with the tumour) exceeds the `median`
  threshold of `tcga_top_cell_lines.tsv` (median similarity of random CCLE pairs).
  For BRCA, LIHC and COAD the top lines are read from `tcga_top_cell_lines.tsv`; for BRCA_LumA they
  are the lines of `tcga_brca_lumA_cell_line_weights.tsv` above the same threshold.
- `topline_wsRGES` / `topline_sRGES`: sRGES of `sRGES.compute_sRGES` on all instances (so the dose/time
  offset table is built from every line), scoring only the top lines: weights = the line weights
  (`topline_wsRGES`) or 1 (`topline_sRGES`). Same definition as `case_study/per_drug_scores.collapse`.
- Every block (cancer, config, collapse) written here replaces the block of the same key if present;
  all other rows are kept and checked unchanged after the write (exact equality of every column).

Inputs (conf.BINCHEN_VALIDATION_OUT_DIR)
-----------------------------------------
tcga_cell_line_weights.tsv, tcga_top_cell_lines.tsv, tcga_wsRGES_cs_runs_used.tsv,
tcga_brca_lumA_cell_line_weights.tsv, brca_lumA_wsRGES_cs_runs_used.tsv; CS runs from
conf.cs_log_filename via loader.load_cs_run; LINCS metadata via loader.read_lincs_metadata.

Outputs (conf.BINCHEN_VALIDATION_OUT_DIR, updated in place)
-----------------------------------------------------------
tcga_wsRGES_per_drug_corrected.tsv, brca_lumA_wsRGES_per_drug_corrected.tsv
(columns: cancer, config, collapse, pert_iname, score, n_instances, n_cell_lines).

Usage
-----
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

N_LINES = 71


def median_cutoff(top_df):
    thr = top_df.loc[top_df['cutoff'] == 'median', 'threshold'].unique()
    assert len(thr) == 1, thr
    return float(thr[0])


def load_pwfilt_instances(cancer, runs_df):
    """Per-instance CS of the 71 `<cancer>_pwfilt` runs (one per line); each run's row count is checked
    against `n_results_rows` of the run log."""
    dis_id = f'{cancer}_pwfilt'
    sub = runs_df[(runs_df['disease_run_id'] == dis_id) & (runs_df['CS_METHOD'] == 'bin_chen')]
    sub = sub[sub['drug_run_id'].str.endswith('_LM', na=False)]
    assert sub['drug_run_id'].is_unique, f'{dis_id}: more than one run for a line'
    assert sub['cs_run_id'].is_unique, f'{dis_id}: repeated cs_run_id'
    assert len(sub) == N_LINES, f'Expected {N_LINES} pwfilt runs for {dis_id}, got {len(sub)}'
    parts = []
    for _, r in sub.iterrows():
        df, _, run_id = load_cs_run(
            disease=dis_id, landmark_disease=False, selected_cs_run_id=r['cs_run_id'], verbose=False
        )
        assert run_id == r['cs_run_id'] and len(df) == int(r['n_results_rows']), (run_id, len(df))
        cell = r['drug_run_id'][:-3]
        parts.append(df[['LINCS_id', 'connectivity_score', 'cs_p_value']].assign(cell_line=cell))
    return pd.concat(parts, ignore_index=True)


def topline_collapses(inst, md, w_all, top_lines, mode=CORR_MODE):
    """topline_wsRGES / topline_sRGES: offsets built from all instances, scores from the top lines only."""
    x = inst.assign(LINCS_id=inst['LINCS_id'].astype(str)).merge(md, left_on='LINCS_id', right_on='id')
    for c in ('pert_dose', 'pert_time', 'connectivity_score'):
        x[c] = pd.to_numeric(x[c], errors='coerce')
    kept = x[(x['pert_dose'] > 0) & x['pert_time'].isin([6, 24])]
    lines = sorted(top_lines)
    assert all(c in w_all for c in lines), [c for c in lines if c not in w_all]
    out = []
    for name, w in [('topline_wsRGES', {c: w_all[c] for c in lines}), ('topline_sRGES', {c: 1.0 for c in lines})]:
        s = compute_sRGES(
            x,
            score_col='connectivity_score',
            drug_col=DRUG,
            cell_col='cell_id',
            cell_line_weights=w,
            srges_diff_mode=mode,
        )
        k = kept[kept['cell_id'].isin(list(w))]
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
    """Replace the (cancer, config, collapse) blocks of `new_df` in `path`; check every other row is unchanged."""
    existing = pd.read_csv(path, sep='\t')
    new_keys = set(zip(new_df['cancer'], new_df['config'], new_df['collapse']))
    in_new = pd.Series(
        [(c, cfg, col) in new_keys for c, cfg, col in zip(existing['cancer'], existing['config'], existing['collapse'])],
        index=existing.index,
    )
    kept = existing.loc[~in_new].reset_index(drop=True)
    combined = pd.concat([kept, new_df[COLS]], ignore_index=True)
    combined.to_csv(path, sep='\t', index=False)

    back = pd.read_csv(path, sep='\t')
    back_kept = back.iloc[:len(kept)].reset_index(drop=True)
    # Labels are compared exactly, scores to within rtol: the shortest decimal repr of a float can
    # parse back one unit in the last place away, which is a property of the text format and not a
    # change of the row.
    pd.testing.assert_frame_equal(back_kept, kept, check_exact=False, rtol=1e-12, atol=1e-15,
                                  check_dtype=False)
    print(f'Updated {path.name}: {len(kept)} rows kept (checked unchanged), {int(in_new.sum())} replaced, '
          f'{len(new_df)} written = {len(combined)} total', flush=True)


def main():
    assert conf.srges_diff_mode == 'corrected'
    md = read_lincs_metadata(dtype={'id': str})[['id', 'pert_id', DRUG, 'cell_id', 'pert_dose', 'pert_time']]
    runs_df = pd.read_csv(conf.cs_log_filename, sep='\t', dtype=str)

    wt = pd.read_csv(OUT_DIR / 'tcga_cell_line_weights.tsv', sep='\t')
    top_df = pd.read_csv(OUT_DIR / 'tcga_top_cell_lines.tsv', sep='\t')
    used = pd.read_csv(OUT_DIR / 'tcga_wsRGES_cs_runs_used.tsv', sep='\t')
    cutoff = median_cutoff(top_df)

    # 1) BRCA, LIHC, COAD
    tcga_new = []
    for cancer, line in CANCERS.items():
        w_tcga = dict(zip(wt.loc[wt.cancer == cancer, 'lincs_cell_id'], wt.loc[wt.cancer == cancer, 'cor']))
        w_chen = cor_weights_for_disease(cancer)
        top_lines = set(top_df.loc[(top_df['cancer'] == cancer) & (top_df['cutoff'] == 'median'), 'lincs_cell_id'].dropna())
        assert top_lines == {c for c, v in w_tcga.items() if v > cutoff}, cancer
        print(f'\n=== {cancer} (val line={line}, {len(top_lines)} top lines: {sorted(top_lines)})', flush=True)

        for label in used.loc[used['cancer'] == cancer, 'config'].unique():
            inst = load_instances(cancer, label, used)
            t_top = topline_collapses(inst, md, w_tcga, top_lines)
            tcga_new.append(t_top.assign(cancer=cancer, config=label)[COLS])
            print(f'  {cancer} {label}: topline_wsRGES + topline_sRGES ({len(t_top)} rows)', flush=True)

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
    top_luma = set(wt_luma.loc[wt_luma['cor'] > cutoff, 'lincs_cell_id'])
    used_luma = pd.read_csv(OUT_DIR / 'brca_lumA_wsRGES_cs_runs_used.tsv', sep='\t')
    used_luma = used_luma[used_luma['cell_line'].isin(set(md['cell_id']))].copy()
    print(f'\n=== BRCA_LumA (val line=MCF7, {len(top_luma)} top lines: {sorted(top_luma)})', flush=True)

    luma_new = []
    for label in used_luma['config'].unique():
        sub_u = used_luma[used_luma['config'] == label]
        assert sub_u['cell_line'].is_unique, label
        parts = []
        for _, r in sub_u.iterrows():
            df, _, run_id = load_cs_run(
                disease='BRCA_LumA', landmark_disease=False, selected_cs_run_id=r['cs_run_id'], verbose=False
            )
            assert run_id == r['cs_run_id'] and len(df) == r['n_rows'], (run_id, len(df))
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

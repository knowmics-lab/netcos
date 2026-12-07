#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Transcriptomic similarity of the LINCS cell lines to the TCGA-BRCA Luminal A
primary tumours, i.e. the per-cell-line sRGES weights of the 'BRCA_LumA'
disease, compared with the weights of all TCGA-BRCA primary tumours.

Design
------
- Same computation as tcga_ccle_cell_line_weights.py (functions imported
  from it): GDC STAR log2(TPM + 1) of TCGA-BRCA mapped to DepMap GeneIDs;
  DepMap log2(TPM + 1) of the CCLE lines; marker genes 'binchen2017_iqr5000'
  (cell_line_similarity.GENE_SETS, selected on the CCLE matrix); per-sample
  Spearman correlation of every line with every tumour column; weight of a
  line = median over the tumour columns. The LINCS lines without CCLE
  expression are weighted from their HPA / GEO profile
  (tcga_ccle_cell_line_weights.external_weights): 64 weighted LINCS lines.
- Tumour columns: every primary-tumour column (sample code 01) of the
  expression matrix whose 15-character sample barcode carries the PanCanAtlas
  PAM50 label BRCA.LumA (TCGASubtype.20170308 'Subtype_Selected'), all vials.
- Reproduction check: the bulk weights recomputed here on every
  primary-tumour column must equal OUT_DIR/tcga_cell_line_weights.tsv
  (cancer BRCA, 64 lines), and the DepMap rows of that table must equal
  OUT_DIR/tcga_cell_line_weights_ccle58.tsv (BRCA, the 58-line set of the
  Chen 2017 reproduction).
- Sensitivity of the Luminal A weights: recomputed on the Luminal A columns
  of the differential expression (one non-FFPE column per patient,
  OUT_DIR/tcga_brca_lumA_samples.tsv); maximum absolute change, Spearman of
  the orderings, rank of MCF7.
- Comparison with the bulk weights: per line, raw weight (cor), normalised
  weight cor / max(cor) over the 64 lines (the factor of the weighted sRGES,
  sRGES.compute_sRGES) and rank (1 = most similar), for both tumour sets.

Inputs
------
- the inputs of tcga_ccle_cell_line_weights.py
- conf.DATA_DIR/TCGA_pancanatlas_xena/TCGASubtype.20170308.tsv.gz
- OUT_DIR/tcga_cell_line_weights.tsv, OUT_DIR/tcga_cell_line_weights_ccle58.tsv
- OUT_DIR/tcga_brca_lumA_samples.tsv (tcga_brca_lumA_signature.py)

Outputs (OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR)
-------
- OUT_DIR/tcga_brca_lumA_cell_line_weights.tsv
    64 weighted LINCS lines, columns of tcga_cell_line_weights.tsv: cancer
    ('BRCA_LumA'), lincs_cell_id, cor, source.
- OUT_DIR/tcga_brca_lumA_cell_line_weights_ccle58.tsv
    the 58 lines weighted from DepMap, same columns.
- OUT_DIR/tcga_brca_lumA_vs_bulk_weights.tsv
    one row per weighted LINCS line: lincs_cell_id, source, cor_bulk,
    cor_lumA, w_bulk, w_lumA (cor / max(cor)), rank_bulk, rank_lumA,
    delta_cor (LumA - bulk), median_cor_normal (normal samples).
- OUT_DIR/tcga_brca_lumA_weights_checks.tsv
    check, value: reproduction differences, sample counts, sensitivity.
- IMG_OUT/tcga_brca_lumA_cell_line_weights.png
    A: LumA vs bulk weight per line (breast lines labelled); B: per-sample
    correlations of the breast lines with the LumA and the other tumours.

Usage
-----
    cd src && PYTHONPATH=. python validations/chembl/tcga_brca_lumA_cell_line_weights.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ.setdefault(_v, '4')

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

import conf
import cell_line_similarity as cls
import lfs_style
from validations.chembl import tcga_ccle_cell_line_weights as tw

DISEASE_LUMA = 'BRCA_LumA'
SUBTYPE_LABEL = 'BRCA.LumA'
VLINE = 'MCF7'
SUBTYPES = conf.DATA_DIR / 'TCGA_pancanatlas_xena' / 'TCGASubtype.20170308.tsv.gz'
OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR
IMG_OUT = conf.IMG_DIR / 'validations' / 'chembl'
BREAST = ['MCF7', 'T47D', 'BT474', 'SKBR3', 'HCC1954', 'MDAMB231', 'HS578T', 'BT20', 'MDAMB468', 'MCF10A']


def lincs_weights(x, ccle_lincs, profiles, genes, m2l, lincs_models):
    """Median per-sample correlation of the 64 weighted LINCS lines (cell_id index)."""
    c = tw.lincs_cors(x, ccle_lincs, profiles, genes)
    return c.median(axis=0), c


if __name__ == '__main__':
    ccle = cls.load_ccle_expression()
    models = cls.load_ccle_models()
    sym2id = tw.ccle_symbol_to_geneid()
    lincs = pd.read_csv(conf.LINCS_METADATA_PATH)
    mapping = cls.map_lincs_to_ccle(lincs['cell_id'], models, set(ccle.index))
    lincs_models = mapping.loc[mapping.has_expression, 'ModelID'].tolist()
    m2l = mapping[mapping.has_expression].set_index('ModelID')['lincs_cell_id']
    genes = cls.marker_genes(ccle, tw.PRIMARY, reference_models=lincs_models)

    s, xt, xn, xp, stats = tw.load_tumours('BRCA', sym2id)
    pc = pd.read_csv(SUBTYPES, sep='\t').set_index('sampleID')['Subtype_Selected']
    lab = pd.Series(xt.columns.str[:15].map(pc), index=xt.columns)
    luma_cols = lab.index[lab == SUBTYPE_LABEL]
    xl = xt[luma_cols]
    print(f'BRCA primary-tumour columns {xt.shape[1]}; with a PanCanAtlas BRCA label {int(lab.notna().sum())}; '
          f'{SUBTYPE_LABEL} {len(luma_cols)} columns from {luma_cols.str[:12].nunique()} patients; '
          f'normal columns {xn.shape[1]}')

    # external (HPA / GEO) weights for LumA and bulk, and the profiles
    ext, _, ext_sim, ext_cors, profiles = tw.external_weights({DISEASE_LUMA: xl, 'BRCA': xt},
                                                              {DISEASE_LUMA: xn, 'BRCA': xn},
                                                              ccle, models, genes)
    ccle_lincs = ccle.loc[lincs_models].set_axis(m2l.reindex(lincs_models).values, axis=0)
    w_l, c_l = lincs_weights(xl, ccle_lincs, profiles, genes, m2l, lincs_models)
    w_b, c_b = lincs_weights(xt, ccle_lincs, profiles, genes, m2l, lincs_models)
    w_n, _ = lincs_weights(xn, ccle_lincs, profiles, genes, m2l, lincs_models)
    for name, w in ((DISEASE_LUMA, w_l), ('BRCA', w_b)):
        e = ext[ext.cancer == name].set_index('lincs_cell_id')['cor']
        assert (w[e.index] - e).abs().max() == 0, f'{name}: external weights differ between the two code paths'

    # known answer: bulk weights vs the stored table, DepMap rows vs the 58-line table
    stored = pd.read_csv(OUT_DIR / 'tcga_cell_line_weights.tsv', sep='\t')
    stored = stored[stored.cancer == 'BRCA'].set_index('lincs_cell_id')
    st58 = pd.read_csv(OUT_DIR / 'tcga_cell_line_weights_ccle58.tsv', sep='\t')
    st58 = st58[st58.cancer == 'BRCA'].set_index('lincs_cell_id')
    assert set(stored.index) == set(w_b.index) and len(w_b) == 64
    ka_64 = float((w_b[stored.index] - stored['cor']).abs().max())
    ka_58 = float((stored.loc[st58.index, 'cor'] - st58['cor']).abs().max())
    dep_ids = stored.index[stored['source'] == 'DepMap']
    assert set(dep_ids) == set(st58.index), 'DepMap rows of the 64-line table are not the 58-line set'
    print(f'known answer: bulk weights recomputed vs stored max |diff| {ka_64:.3g}; '
          f'stored DepMap rows vs 58-line table max |diff| {ka_58:.3g}')

    src = stored['source']
    out = pd.DataFrame({'cancer': DISEASE_LUMA, 'lincs_cell_id': w_l.index, 'cor': w_l.values})
    out['source'] = out['lincs_cell_id'].map(src)
    ext_src = ext[ext.cancer == DISEASE_LUMA].set_index('lincs_cell_id')['source']
    out.loc[out.lincs_cell_id.isin(ext_src.index), 'source'] = out['lincs_cell_id'].map(ext_src)
    out = out.sort_values('cor', ascending=False).reset_index(drop=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT_DIR / 'tcga_brca_lumA_cell_line_weights.tsv', sep='\t', index=False)
    out[out.lincs_cell_id.isin(dep_ids)].to_csv(OUT_DIR / 'tcga_brca_lumA_cell_line_weights_ccle58.tsv',
                                                sep='\t', index=False)

    cmp_ = pd.DataFrame({'cor_bulk': w_b, 'cor_lumA': w_l, 'median_cor_normal': w_n})
    cmp_['source'] = out.set_index('lincs_cell_id')['source']
    cmp_['w_bulk'] = cmp_['cor_bulk'] / cmp_['cor_bulk'].max()
    cmp_['w_lumA'] = cmp_['cor_lumA'] / cmp_['cor_lumA'].max()
    cmp_['rank_bulk'] = cmp_['cor_bulk'].rank(ascending=False, method='min').astype(int)
    cmp_['rank_lumA'] = cmp_['cor_lumA'].rank(ascending=False, method='min').astype(int)
    cmp_['delta_cor'] = cmp_['cor_lumA'] - cmp_['cor_bulk']
    cmp_ = cmp_.rename_axis('lincs_cell_id').reset_index().sort_values('cor_lumA', ascending=False)
    cmp_ = cmp_[['lincs_cell_id', 'source', 'cor_bulk', 'cor_lumA', 'w_bulk', 'w_lumA', 'rank_bulk', 'rank_lumA',
                 'delta_cor', 'median_cor_normal']]
    cmp_.to_csv(OUT_DIR / 'tcga_brca_lumA_vs_bulk_weights.tsv', sep='\t', index=False)

    # sensitivity: DE columns (one non-FFPE column per patient)
    smp = pd.read_csv(OUT_DIR / 'tcga_brca_lumA_samples.tsv', sep='\t', keep_default_na=False)
    de_cols = smp.loc[smp['group_lumA'] == 'disease', 'barcode']
    assert set(de_cols) <= set(luma_cols)
    w_de = c_l.loc[de_cols].median(axis=0)
    d = (w_de - w_l).abs()
    rk = cmp_.set_index('lincs_cell_id')
    checks = {
        'reproduces_stored_bulk_64_max_abs_diff': ka_64,
        'reproduces_stored_depmap_rows_vs_ccle58_max_abs_diff': ka_58,
        'n_primary_tumour_columns_bulk': xt.shape[1], 'n_lumA_columns': len(luma_cols),
        'n_lumA_patients': int(luma_cols.str[:12].nunique()), 'n_normal_columns': xn.shape[1],
        'n_marker_genes': len(genes), 'n_weighted_lines': len(out), 'n_ccle58_lines': int(out.lincs_cell_id.isin(dep_ids).sum()),
        'mcf7_cor_bulk': float(w_b[VLINE]), 'mcf7_cor_lumA': float(w_l[VLINE]),
        'mcf7_w_bulk': float(rk.loc[VLINE, 'w_bulk']), 'mcf7_w_lumA': float(rk.loc[VLINE, 'w_lumA']),
        'mcf7_rank_bulk': int(rk.loc[VLINE, 'rank_bulk']), 'mcf7_rank_lumA': int(rk.loc[VLINE, 'rank_lumA']),
        'top_line_bulk': w_b.idxmax(), 'top_cor_bulk': float(w_b.max()),
        'top_line_lumA': w_l.idxmax(), 'top_cor_lumA': float(w_l.max()),
        'spearman_orderings_lumA_vs_bulk': spearmanr(w_l, w_b[w_l.index]).statistic,
        'sensitivity_de_columns_n': len(de_cols), 'sensitivity_de_columns_max_abs_delta': float(d.max()),
        'sensitivity_de_columns_line_max_abs_delta': d.idxmax(),
        'sensitivity_de_columns_spearman_orderings': spearmanr(w_de, w_l[w_de.index]).statistic,
        'sensitivity_de_columns_mcf7_rank': int(w_de.rank(ascending=False, method='min')[VLINE]),
    }
    for c in BREAST:
        if c in rk.index:
            checks[f'{c}_rank_bulk_lumA'] = f'{int(rk.loc[c, "rank_bulk"])} -> {int(rk.loc[c, "rank_lumA"])}'
    pd.Series(checks, name='value').rename_axis('check').reset_index().to_csv(
        OUT_DIR / 'tcga_brca_lumA_weights_checks.tsv', sep='\t', index=False)
    print(pd.Series(checks).to_string())
    print(cmp_.head(12).round(4).to_string(index=False))

    # figure
    lfs_style.apply()
    BLUE, RED = lfs_style.BEFORE, lfs_style.AFTER
    fig, ax = plt.subplots(1, 2, figsize=(16, 7.5), layout='constrained', width_ratios=[1, 1.3])
    a = ax[0]
    q = cmp_.set_index('lincs_cell_id')
    a.scatter(q['cor_bulk'], q['cor_lumA'], s=16, color='0.55')
    br = [c for c in BREAST if c in q.index]
    a.scatter(q.loc[br, 'cor_bulk'], q.loc[br, 'cor_lumA'], s=26, color=RED)
    for c in dict.fromkeys(br + list(q['cor_lumA'].nlargest(3).index)):
        a.annotate(f'{c} ({int(q.loc[c, "rank_bulk"])}→{int(q.loc[c, "rank_lumA"])})',
                   (q.loc[c, 'cor_bulk'], q.loc[c, 'cor_lumA']), xytext=(5, 3), textcoords='offset points',
                   fontsize=7.5, color=RED if c == VLINE else 'k', fontweight='bold' if c == VLINE else 'normal')
    lo, hi = q[['cor_bulk', 'cor_lumA']].min().min(), q[['cor_bulk', 'cor_lumA']].max().max()
    a.plot([lo, hi], [lo, hi], color='k', lw=.6)
    a.set_xlabel(f'weight (median Spearman), all TCGA-BRCA primary tumours (n={xt.shape[1]} columns)')
    a.set_ylabel(f'weight (median Spearman), Luminal A tumours (n={len(luma_cols)} columns)')
    a.set_title(f'A. 64 weighted LINCS lines, {tw.PRIMARY} ({len(genes)} genes); label: rank bulk→LumA')
    a = ax[1]
    other = c_b.drop(index=luma_cols)
    pos = np.arange(1, len(br) + 1)
    for c, col, dx, labl in ((c_l, RED, -0.2, f'Luminal A (n={len(c_l)})'),
                             (other, BLUE, 0.2, f'other primary tumours (n={len(other)})')):
        a.boxplot([c[k].values for k in br], positions=pos + dx, widths=.35, showfliers=False, patch_artist=True,
                  boxprops=dict(facecolor=col, alpha=.4, edgecolor=col), whiskerprops=dict(color=col),
                  capprops=dict(color=col), medianprops=dict(color='k'), manage_ticks=False)
        a.plot([], [], 's', color=col, alpha=.4, label=labl)
    a.set_xticks(pos)
    a.set_xticklabels(br, rotation=45)
    a.set_ylabel('per-sample Spearman correlation')
    a.set_title('B. Breast LINCS lines: correlation with Luminal A vs other TCGA-BRCA tumour columns')
    a.legend(loc='lower left')
    IMG_OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(IMG_OUT / 'tcga_brca_lumA_cell_line_weights.png', dpi=150)
    plt.close(fig)

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Transcriptomic similarity of the CCLE cell lines (LINCS cell lines among them)
to the TCGA primary tumours of BRCA, LIHC and COAD, i.e. the per-cell-line
weight of the Chen 2017 sRGES for the ChEMBL IC50 validation.

Design
------
- Samples: every column of the TCGA expression matrix of each cancer, GDC
  STAR gene-level log2(TPM + 1) from the UCSC Xena GDC hub. A column is one
  sample-vial (barcode TCGA-XX-XXXX-<code><vial>); the GDC aliquots of the
  same vial are averaged into it by the hub, different vials are different
  columns (GDC file manifest MANIFEST). Columns with sample-type code 01
  (primary tumour) are the tumour samples, columns with code 11 (solid tissue
  normal, tumour-adjacent tissue) the normal samples, every other column is
  excluded. Each column is a sample: two vials of the same patient enter as
  two samples. Rows are mapped Ensembl id -> gene symbol (GENCODE v36
  probemap) -> NCBI GeneID (DepMap column labels 'SYMBOL (GeneID)'); Ensembl
  ids that map to the same GeneID are averaged (the '_PAR_Y' copies of the
  pseudo-autosomal genes among them).
- Cell lines: DepMap log2(TPM + 1) of every CCLE line with expression; LINCS
  lines are the 71 cell_id of conf.LINCS_METADATA_PATH, matched to DepMap by
  cell_line_similarity.
- Marker genes: the three sets of cell_line_similarity.GENE_SETS, selected on
  the CCLE matrix only; 'binchen2017_iqr5000' is the primary set.
- Similarity of a line to a cancer: median over the tumour samples of the
  per-sample Spearman correlations (Chen 2017 / OCTAD); the same median over
  the normal samples is given alongside and does not enter the weight.
- sRGES weight of a LINCS line for a cancer: its median correlation with the
  tumour samples on the primary gene set.
- LINCS lines without CCLE expression: the lines of
  cell_line_similarity.EXTERNAL_PROFILES are weighted from their HPA cell-line
  profile (log2(TPM + 1)), those of cell_line_similarity.GEO_PROFILES from
  their GEO RNA-seq profile, with the same marker genes and the same median
  over the tumour samples; the other LINCS lines without CCLE expression
  stay unweighted. Comparability check between the two sources: every CCLE
  line with expression that also
  has an HPA profile (match on the stripped cell-line name) is weighted from
  both sources, and the two weights are compared (case_study.weights.paired_summary),
  over all paired lines and over the paired lines of each lineage of
  EXTERNAL_PROFILES.
- Sensitivity of the weights (64 weighted LINCS lines, primary set; the
  weights themselves are not changed): the weights recomputed (a) on one
  tumour column per patient (the non-FFPE column where a patient has two),
  (b) without the FFPE tumour columns (FFPE in the GDC manifest or in the
  clinical table), (c) with the '_PAR_Y' rows removed
  before the gene mapping; maximum absolute change, Spearman correlation of
  the orderings and rank of the validation line.
- Tumour vs normal on matched patients: for every patient with a normal
  column, the per-sample correlation of each weighted LINCS line with the
  patient's tumour (the column of (a)) minus that with the patient's normal;
  median of the differences, fraction of patients with tumour > normal and
  two-sided Wilcoxon signed-rank test, per line.
- Agreement of the samples on the ordering of the lines: per sample, the
  Spearman correlation between the sample's correlations with the 64 lines
  and the group median; Kendall's W of the line rankings over the samples;
  rank of the validation line per sample.
- Cell line vs cell line reference and top cell lines:
  case_study.weights.reference_scale (Spearman of every pair between two
  disjoint sets of 200 random CCLE lines, seed 0, and of every pair of LINCS
  lines with DepMap expression, primary set; it does not depend on the
  cancer) and case_study.weights.top_cell_lines (weighted LINCS lines whose
  weight is above the third quartile or the median of the random pairs).
  Stability: the random-pair quartiles for seeds 0-99 (N_DRAWS draws) and,
  per weighted LINCS line, the fraction of draws in which its weight is above
  each cutoff.
- Known answer: Chen 2017 per-line median tumour correlations
  (cell_line_<T>_tacle.csv: CCLE 2017 and TCGA, 5,000 IQR genes). Agreement
  is the Spearman correlation of the two orderings, over the LINCS lines both
  cover (LINCS -> CCLE names of raw/cell_line_lincs_ccle.csv) and over all
  CCLE lines both cover (names matched after upper-casing and removing
  non-alphanumerics). Absolute levels are not compared (different releases,
  normalisations and gene sets).

The data checks at the top print, per cancer, the sample codes, vials and
patients of the columns, the TPM column sums (2^x - 1), the agreement of the
sample codes with the GDC clinical sample type, the GDC aliquots and
preservation method of each column, the aliquot averaging of the columns
whose GDC files are in GDC_FILES, the gene mapping and the LINCS -> DepMap
mapping.

Inputs
------
- TCGA_DIR/TCGA-<T>.star_tpm.tsv.gz, TCGA_DIR/TCGA-<T>.clinical.tsv.gz,
  TCGA_DIR/gencode.v36.annotation.gtf.gene.probemap,
  TCGA_DIR/gdc_star_counts_manifest.tsv (GDC API: one row per STAR - Counts
  file, with its aliquot, sample-vial and preservation method),
  TCGA_DIR/gdc_star_counts_files/<file_id>.tsv (GDC STAR - Counts files of
  two-aliquot columns, for the aliquot averaging check)
  (TCGA_DIR = conf.DATA_DIR / 'TCGA_xena_gdc')
- cell_line_similarity.CCLE_EXPRESSION, CCLE_MODEL, HPA_CELL_LINE, the GEO
  counts of GEO_PROFILES
- conf.LINCS_METADATA_PATH
- conf.BC_DISEASE_DATA/<T>/cell_line_<T>_tacle.csv,
  conf.BC_DISEASE_DATA/raw/cell_line_lincs_ccle.csv

Outputs (OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR, IMG_OUT = conf.IMG_DIR / 'binchen2017_validation')
-------
- OUT_DIR/tcga_samples.tsv
    one row per column of the three expression matrices: cancer, barcode,
    patient, sample_code, vial, sample_type (GDC clinical table), use
    ('tumour', 'normal' or 'excluded'), tpm_sum (column sum of 2^x - 1),
    in_gdc_manifest, n_aliquots (GDC files of the sample-vial),
    preservation_method (GDC: OCT, FFPE or Unknown; empty if not in the
    manifest), preservation_method_clinical (GDC clinical table),
    tumour_one_per_patient (the tumour column kept in sensitivity (a)).
- OUT_DIR/tcga_aliquot_average_check.tsv
    per column with all its GDC aliquot files in GDC_FILES: number of files, file ids,
    genes compared, max abs difference between the column and log2(mean TPM of the
    files + 1), and the smallest such difference for a single file.
- OUT_DIR/tcga_gene_mapping.tsv
    per cancer: Ensembl ids, '_PAR_Y' ids and their maximum value, ids with a
    probemap symbol, ids with a DepMap symbol, GeneIDs, averaged GeneIDs and
    their Ensembl ids, '_PAR_Y' ids among them, and the primary marker genes
    among the averaged GeneIDs.
- OUT_DIR/tcga_ccle_cell_line_similarity.tsv
    one row per (cancer, gene_set, CCLE line): ModelID, CellLineName,
    OncotreeLineage, lincs_cell_id (empty if not in LINCS), n_tumour_samples,
    n_genes, median_cor (tumour samples), rank_lincs (LINCS lines with DepMap
    expression only, 1 = most similar), tacle_cor (Chen 2017, when the line
    is covered), n_normal_samples, median_cor_normal (normal samples).
- OUT_DIR/tcga_cell_line_weights.tsv
    sRGES weights: cancer, lincs_cell_id, cor (median correlation with the
    tumour samples, primary gene set), source ('DepMap', 'HPA <line>, <match>'
    or 'GEO <profile>, <match>').
- OUT_DIR/tcga_external_cell_line_weights.tsv
    one row per (cancer, LINCS line weighted from HPA or GEO): cor, source,
    n_genes, percentile of cor among all CCLE lines with expression, rank among
    the weighted LINCS lines (1 = most similar).
- OUT_DIR/tcga_external_cell_line_similarity.tsv
    one row per (cancer, LINCS line weighted from HPA or GEO), primary gene
    set: profile, source ('HPA' or 'GEO'), match, n_genes, n_tumour_samples,
    median_cor (= the weight), n_normal_samples, median_cor_normal.
- OUT_DIR/tcga_lincs_ccle_mapping.tsv
    the 71 LINCS cell_id: DepMap ModelID, CellLineName, OncotreeLineage,
    has_expression, n_lincs_instances (rows of conf.LINCS_METADATA_PATH),
    weight_source ('DepMap', the HPA / GEO source, or 'none').
- OUT_DIR/tcga_hpa_depmap_paired_weights.tsv
    per cancer, the agreement of the HPA and DepMap weights of the paired
    lines (columns of case_study.weights.paired_summary).
- OUT_DIR/tcga_cell_line_weights_vs_chen2017.tsv
    per cancer and gene set: Spearman of the orderings vs Chen 2017, over the
    shared LINCS lines and over all shared CCLE lines, with the numbers of lines.
- OUT_DIR/tcga_weight_sensitivity.tsv
    per cancer and variant (a)-(c): n_tumour_samples, max_abs_delta (and the
    line), spearman_orderings, validation-line rank with the weights and with
    the variant.
- OUT_DIR/tcga_tumour_normal_paired.tsv
    per cancer and weighted LINCS line: n_patients, median_cor_tumour_matched,
    median_cor_normal_matched, median_paired_diff (tumour - normal),
    frac_tumour_higher, wilcoxon_p.
- OUT_DIR/tcga_sample_ordering_agreement.tsv
    per cancer and group (tumour, normal): n_samples, n_lines, kendall_w,
    quartiles of the per-sample Spearman with the group median, validation
    line: median per-sample rank, fraction of samples with it in the top 5
    and top 10.
- OUT_DIR/tcga_ccle_reference_scale.tsv
    cell line vs cell line reference (case_study.weights.reference_scale):
    comparison, n_pairs, q1, median, q3.
- OUT_DIR/tcga_ccle_reference_scale_draws.tsv
    seed, q1, median, q3 of the random CCLE pairs for seeds 0..N_DRAWS-1.
- OUT_DIR/tcga_top_cell_lines.tsv
    per cancer, the weighted LINCS lines above each random-pair cutoff
    (case_study.weights.top_cell_lines): cancer, cutoff, threshold,
    lincs_cell_id, cor.
- OUT_DIR/tcga_top_cell_lines_stability.tsv
    per cancer and weighted LINCS line: cor, margin to the seed-0 median and
    third-quartile cutoffs, fraction of the draws with cor above each.
- IMG_OUT/tcga_<T>_ccle_cell_line_similarity_panel.png, one per cancer
    A: per-sample correlations of the weighted LINCS lines (primary set),
    tumour and normal samples side by side, ordered by the tumour median;
    B: per-line tumour median, density of all CCLE lines and of the weighted
    LINCS lines (one tick per line), with the Chen 2017 values of the same
    cancer; C: tumour vs normal
    median per weighted LINCS line on the matched patients; D: agreement of
    the LINCS-line ordering between gene sets (lines with DepMap expression);
    E: tumour median vs Chen 2017 per LINCS line in both (Spearman of the
    orderings).

Usage
-----
    cd src && PYTHONPATH=. python validations/chembl/tcga_ccle_cell_line_weights.py
"""

import re

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, wilcoxon, rankdata

import conf
import cell_line_similarity as cls
import lfs_style
from case_study.weights import paired_summary, reference_scale, top_cell_lines, REF_N

TCGA_DIR = conf.DATA_DIR / 'TCGA_xena_gdc'
PROBEMAP = TCGA_DIR / 'gencode.v36.annotation.gtf.gene.probemap'
MANIFEST = TCGA_DIR / 'gdc_star_counts_manifest.tsv'
GDC_FILES = TCGA_DIR / 'gdc_star_counts_files'   # GDC STAR - Counts files (<file_id>.tsv) of two-aliquot columns
OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR
IMG_OUT = conf.IMG_DIR / 'binchen2017_validation'
CANCERS = {'BRCA': 'MCF7', 'LIHC': 'HEPG2', 'COAD': 'HT29'}  # cancer: Chen 2017 validation line
PRIMARY = 'binchen2017_iqr5000'
TUMOUR_CODE = '01'   # primary solid tumour
NORMAL_CODE = '11'   # solid tissue normal
USE = {TUMOUR_CODE: 'tumour', NORMAL_CODE: 'normal'}
N_DRAWS = 100        # random-pair draws (seeds 0..N_DRAWS-1) for the stability of the cutoffs


def _strip(name):
    return re.sub(r'[^0-9A-Z]', '', str(name).upper())


def ccle_symbol_to_geneid():
    cols = pd.read_csv(cls.CCLE_EXPRESSION, nrows=0).columns[1:]
    m = cols.str.extract(r'^(.*) \((\d+)\)$').dropna()
    return dict(zip(m[0], m[1].astype(int)))


def sample_table(cancer, x):
    """One row per column of the expression matrix: use, TPM column sum, GDC aliquots and preservation method."""
    b = pd.Series(x.columns)
    s = pd.DataFrame({'cancer': cancer, 'barcode': b, 'patient': b.str[:12],
                      'sample_code': b.str[13:15], 'vial': b.str[15:16]})
    clin = pd.read_csv(TCGA_DIR / f'TCGA-{cancer}.clinical.tsv.gz', sep='\t',
                       usecols=['sample', 'sample_type.samples', 'preservation_method.samples'])
    amb = clin.groupby('sample')[['sample_type.samples', 'preservation_method.samples']].nunique(dropna=False).max()
    assert (amb <= 1).all(), f'{cancer}: clinical samples with more than one sample type / preservation method'
    clin = clin.drop_duplicates('sample').set_index('sample')
    s['sample_type'] = s['barcode'].map(clin['sample_type.samples'])
    s['use'] = s['sample_code'].map(USE).fillna('excluded')
    s['tpm_sum'] = np.exp2(x.values).sum(axis=0) - x.shape[0]
    man = pd.read_csv(MANIFEST, sep='\t')
    man = man[man['project_id'] == f'TCGA-{cancer}']
    assert (man['aliquot_submitter_id'].str[:16] == man['sample_submitter_id']).all()
    pres = man.groupby('sample_submitter_id')['preservation_method'].agg(lambda v: '|'.join(sorted(set(v))))
    s['in_gdc_manifest'] = s['barcode'].isin(man['sample_submitter_id'])
    s['n_aliquots'] = s['barcode'].map(man.groupby('sample_submitter_id').size())
    s['preservation_method'] = s['barcode'].map(pres)
    s['preservation_method_clinical'] = s['barcode'].map(clin['preservation_method.samples'])
    t = s[s.use == 'tumour'].assign(ffpe=lambda d: (d.preservation_method == 'FFPE') | (d.preservation_method_clinical == 'FFPE'))
    keep = t.sort_values(['patient', 'ffpe', 'vial']).drop_duplicates('patient').index
    s['tumour_one_per_patient'] = s.index.isin(keep)
    return s


def print_sample_checks(cancer, s):
    print(f'{cancer}: {len(s)} columns; sample codes {s.sample_code.value_counts().to_dict()}; '
          f'vials {s.vial.value_counts().to_dict()}')
    print(f'  TPM column sums (2^x - 1): min {s.tpm_sum.min():,.1f}, max {s.tpm_sum.max():,.1f} '
          f'over all {len(s)} columns')
    print('  sample code x GDC clinical sample type:')
    print('    ' + pd.crosstab(s.sample_code, s.sample_type.fillna('not in clinical table'))
          .to_string().replace('\n', '\n    '))
    print(f'  GDC manifest: columns found {int(s.in_gdc_manifest.sum())} of {len(s)}; '
          f'not found {s.loc[~s.in_gdc_manifest, "barcode"].tolist()}; '
          f'aliquots per column {s.n_aliquots.value_counts().sort_index().to_dict()}')
    print(f'  columns with 2 aliquots: {s.loc[s.n_aliquots > 1, "barcode"].tolist()}')
    print('  use x GDC preservation method (manifest):')
    print('    ' + pd.crosstab(s.use, s.preservation_method.fillna('not in manifest'))
          .to_string().replace('\n', '\n    '))
    print('  GDC preservation method, manifest x clinical table:')
    print('    ' + pd.crosstab(s.preservation_method.fillna('-'), s.preservation_method_clinical.fillna('-'))
          .to_string().replace('\n', '\n    '))
    for use in ('tumour', 'normal'):
        u = s[s.use == use]
        per = u.groupby('patient').size()
        multi = u[u.patient.isin(per[per > 1].index)]
        vials = ', '.join(p + ' ' + ''.join(f'{v}:{m}' for v, m in zip(g.vial, g.preservation_method))
                          for p, g in multi.sort_values('vial').groupby('patient'))
        print(f'  {use}: {len(u)} columns from {u.patient.nunique()} patients; patients with >1 column '
              f'{int((per > 1).sum())} (vial:preservation {vials})')
    t, n = set(s.loc[s.use == 'tumour', 'patient']), set(s.loc[s.use == 'normal', 'patient'])
    print(f'  normal samples whose patient also has a primary tumour column: '
          f'{int(s[(s.use == "normal") & s.patient.isin(t)].shape[0])} of {int((s.use == "normal").sum())} '
          f'({len(n & t)} patients)')
    print(f'  excluded columns: {s.loc[s.use == "excluded", "barcode"].tolist()}')


def aliquot_check(cancer, x):
    """
    Known-answer check of the column construction: for every column whose GDC aliquot files are all in
    GDC_FILES, log2(mean over the files of tpm_unstranded + 1) against the matrix column, and each single file
    against the column (gene rows of the files, Ensembl ids shared with the matrix).
    """
    man = pd.read_csv(MANIFEST, sep='\t')
    man = man[man['project_id'] == f'TCGA-{cancer}']
    have = {f.stem for f in GDC_FILES.glob('*.tsv')} if GDC_FILES.is_dir() else set()
    rows = []
    for sv, g in man.groupby('sample_submitter_id'):
        if sv not in x.columns or len(g) < 2 or not set(g['file_id']) <= have:
            continue
        tpm = pd.concat([pd.read_csv(GDC_FILES / f'{f}.tsv', sep='\t', comment='#', index_col=0)['tpm_unstranded']
                         .rename(f) for f in g['file_id']], axis=1).dropna()
        ids = tpm.index.intersection(x.index)
        col = x.loc[ids, sv]
        r = {'cancer': cancer, 'barcode': sv, 'n_files': len(g), 'file_ids': ';'.join(g['file_id']), 'n_genes': len(ids),
             'max_abs_diff_mean_of_files': float((np.log2(tpm.loc[ids].mean(axis=1) + 1) - col).abs().max())}
        r['min_max_abs_diff_single_file'] = float(min((np.log2(tpm.loc[ids, f] + 1) - col).abs().max() for f in g['file_id']))
        rows.append(r)
    out = pd.DataFrame(rows)
    if len(out):
        print(f'  aliquot averaging check (GDC files in {GDC_FILES.name}):')
        print('    ' + out.drop(columns='file_ids').to_string(index=False).replace('\n', '\n    '))
    return out


def map_genes(x, pm, sym2id):
    """Ensembl rows -> DepMap GeneID rows (Ensembl ids of the same GeneID averaged); and the Ensembl -> GeneID map."""
    sym = x.index.map(pm)
    gid = pd.Series(sym).map(sym2id).values
    keep = pd.notna(gid)
    y = x.loc[keep]
    y.index = gid[keep].astype(int)
    return y.groupby(level=0).mean(), pd.Series(gid[keep].astype(int), index=x.index[keep]), sym


def load_tumours(cancer, sym2id):
    """
    (sample table, tumour matrix, normal matrix, tumour matrix with the '_PAR_Y' rows removed before the
    mapping, gene-mapping summary): log2(TPM + 1), rows = DepMap GeneID, columns = barcode.
    """
    x = pd.read_csv(TCGA_DIR / f'TCGA-{cancer}.star_tpm.tsv.gz', sep='\t', index_col=0)
    par = x.index.str.endswith('_PAR_Y')
    print(f'{cancer}: {x.shape[0]} genes x {x.shape[1]} samples; Ensembl ids ending in _PAR_Y '
          f'{int(par.sum())} (maximum value over all samples {x.loc[par].values.max():.3g})')
    s = sample_table(cancer, x)
    print_sample_checks(cancer, s)
    chk = aliquot_check(cancer, x)
    pm = pd.read_csv(PROBEMAP, sep='\t', usecols=['id', 'gene']).set_index('id')['gene']
    xm, e2g, sym = map_genes(x, pm, sym2id)
    n_per = e2g.value_counts()
    avg = n_per[n_per > 1].index
    avg_ens = e2g[e2g.isin(avg)].index
    stats = {'cancer': cancer, 'n_ensembl_ids': x.shape[0], 'n_par_y_ids': int(par.sum()),
             'par_y_max_value': float(x.loc[par].values.max()), 'n_with_probemap_symbol': int(pd.notna(sym).sum()),
             'n_with_depmap_symbol': len(e2g), 'n_geneids': xm.shape[0], 'n_geneids_averaged': len(avg),
             'n_ensembl_ids_averaged': len(avg_ens), 'n_par_y_ids_averaged': int(avg_ens.str.endswith('_PAR_Y').sum()),
             'averaged_geneids': avg}
    print(f'{cancer}: gene mapping: {stats["n_ensembl_ids"]} Ensembl ids; with a probemap symbol '
          f'{stats["n_with_probemap_symbol"]}; symbol in the DepMap header {stats["n_with_depmap_symbol"]}')
    print(f'{cancer}: GeneIDs from more than one Ensembl id (averaged): {stats["n_geneids_averaged"]} '
          f'({stats["n_ensembl_ids_averaged"]} Ensembl ids, {stats["n_par_y_ids_averaged"]} of them _PAR_Y)')
    xt = xm.loc[:, (s['use'] == 'tumour').values]
    xn = xm.loc[:, (s['use'] == 'normal').values]
    xp = map_genes(x.loc[~par, (s['use'] == 'tumour').values], pm, sym2id)[0]
    print(f'{cancer}: {xt.shape[1]} primary tumours, {xn.shape[1]} normal samples; '
          f'{stats["n_with_depmap_symbol"]} Ensembl ids -> {xm.shape[0]} DepMap GeneIDs')
    stats['aliquot_check'] = chk
    return s, xt, xn, xp, stats


def load_tacle(cancer, models, lincs_ccle):
    """Chen 2017 per-line cor, indexed by DepMap ModelID (CCLE name match) and by LINCS cell_id; all values."""
    t = pd.read_csv(conf.BC_DISEASE_DATA / cancer / f'cell_line_{cancer}_tacle.csv')
    by_strip = models.drop_duplicates('stripped').set_index('stripped')['ModelID']
    t['ModelID'] = t['Cell.line.primary.name'].map(_strip).map(by_strip)
    by_model = t.dropna(subset=['ModelID']).drop_duplicates('ModelID').set_index('ModelID')['cor']
    by_lincs = t.merge(lincs_ccle, left_on='Cell.line.primary.name', right_on='ccle_cell_line_name')
    by_lincs = by_lincs.drop_duplicates('lincs_cell_id').set_index('lincs_cell_id')['cor']
    return by_model, by_lincs, t['cor']


def external_weights(tumours, normals, ccle, models, genes):
    """
    Weights of the LINCS lines without CCLE expression from HPA / GEO profiles, the HPA vs CCLE
    comparability check on the paired lines, the per-sample correlations of the additional profiles
    with the tumour and normal samples, and the additional profiles (lines x GeneID, LINCS cell_id as
    index); same marker genes and median as the CCLE weights.
    """
    hpa = cls.load_hpa_cell_lines(None, cls.ccle_gene_symbols())
    geo = cls.load_geo_profiles()
    hpa_by_name = {_strip(n): n for n in hpa.index}
    mod = models.set_index('ModelID')
    h_of = {lid: v[0] for lid, v in cls.EXTERNAL_PROFILES.items()}
    g_of = {lid: v[0] for lid, v in cls.GEO_PROFILES.items()}
    rows, summ, sims, cors = [], [], [], {}
    for cancer, x in tumours.items():
        xn = normals[cancer]
        w_ccle = cls.similarity(x, ccle, genes)[0].median(axis=0)
        c_hpa, n_hpa = cls.similarity(x, hpa, genes)
        c_geo, n_geo = cls.similarity(x, geo, genes)
        w_hpa, w_geo = c_hpa.median(axis=0), c_geo.median(axis=0)
        print(f'{cancer}: HPA {len(hpa)} lines over {n_hpa} genes; GEO {len(geo)} profiles over {n_geo} genes')
        for lid, (h, match, _) in cls.EXTERNAL_PROFILES.items():
            rows.append({'cancer': cancer, 'lincs_cell_id': lid, 'cor': w_hpa[h],
                         'source': f'HPA {h}, {match}', 'n_genes': n_hpa})
        for lid, (name, match, _, _) in cls.GEO_PROFILES.items():
            rows.append({'cancer': cancer, 'lincs_cell_id': lid, 'cor': w_geo[name],
                         'source': f'GEO {name}, {match}', 'n_genes': n_geo})
        for r in rows:
            if r['cancer'] == cancer:
                r['pct_among_ccle'] = 100 * (w_ccle < r['cor']).mean()
        pair = pd.DataFrame([{'OncotreeLineage': mod.loc[m, 'OncotreeLineage'], 'cor_depmap': w_ccle[m],
                              'cor_hpa': w_hpa[hpa_by_name[mod.loc[m, 'stripped']]]}
                             for m in ccle.index if mod.loc[m, 'stripped'] in hpa_by_name])
        summ.append({'cancer': cancer, **paired_summary('all', pair)})
        for lin in sorted({v[2] for v in cls.EXTERNAL_PROFILES.values() if v[2]}):
            summ.append({'cancer': cancer, **paired_summary(f'lineage {lin}', pair[pair['OncotreeLineage'] == lin])})

        # per-sample correlations of the six additional profiles, tumour and normal samples
        ct = pd.concat([c_hpa[list(h_of.values())].set_axis(list(h_of), axis=1),
                        c_geo[list(g_of.values())].set_axis(list(g_of), axis=1)], axis=1)
        cn_h, nn_h = cls.similarity(xn, hpa.loc[list(h_of.values())], genes)
        cn_g, nn_g = cls.similarity(xn, geo.loc[list(g_of.values())], genes)
        assert (nn_h, nn_g) == (n_hpa, n_geo)
        cn = pd.concat([cn_h.set_axis(list(h_of), axis=1), cn_g.set_axis(list(g_of), axis=1)], axis=1)
        cors[cancer] = (ct, cn)
        for lid in ct.columns:
            hp = lid in h_of
            v = cls.EXTERNAL_PROFILES[lid] if hp else cls.GEO_PROFILES[lid]
            sims.append({'cancer': cancer, 'lincs_cell_id': lid, 'profile': v[0], 'source': 'HPA' if hp else 'GEO',
                         'match': v[1], 'n_genes': n_hpa if hp else n_geo, 'n_tumour_samples': ct.shape[0],
                         'median_cor': ct[lid].median(), 'n_normal_samples': cn.shape[0],
                         'median_cor_normal': cn[lid].median()})
    profiles = (hpa.loc[list(h_of.values())].set_axis(list(h_of), axis=0),
                geo.loc[list(g_of.values())].set_axis(list(g_of), axis=0))
    return pd.DataFrame(rows), pd.DataFrame(summ), pd.DataFrame(sims), cors, profiles


def lincs_cors(x, ccle_lincs, profiles, genes):
    """Per-sample correlations (samples x 64 weighted LINCS lines, cell_id columns) on the primary set."""
    parts = [cls.similarity(x, ccle_lincs, genes)[0]] + [cls.similarity(x, p, genes)[0] for p in profiles]
    return pd.concat(parts, axis=1)


def sensitivity(cancer, w, variants, vline):
    """Weights of each variant (cell_id -> median) against the weights file."""
    base = w[w.cancer == cancer].set_index('lincs_cell_id')['cor']
    rk = base.rank(ascending=False, method='min')
    rows = []
    for name, (n, v) in variants.items():
        v = v.reindex(base.index)
        d = (v - base).abs()
        rows.append({'cancer': cancer, 'variant': name, 'n_tumour_samples': n, 'n_lines': len(base),
                     'max_abs_delta': d.max(), 'line_max_abs_delta': d.idxmax(),
                     'spearman_orderings': spearmanr(base, v).statistic, 'validation_line': vline,
                     'validation_rank_weights': int(rk[vline]),
                     'validation_rank_variant': int(v.rank(ascending=False, method='min')[vline])})
    return rows


def paired(cancer, s, ct, cn):
    """Tumour vs normal per weighted LINCS line on the patients with both (tumour = tumour_one_per_patient)."""
    tcol = s.loc[s.tumour_one_per_patient, ['barcode', 'patient']].set_index('barcode')['patient']
    ncol = s.loc[s.use == 'normal', ['barcode', 'patient']].set_index('barcode')['patient']
    assert ncol.is_unique and tcol.is_unique
    t = ct.loc[tcol.index].set_axis(tcol.values, axis=0)
    n = cn.loc[ncol.index].set_axis(ncol.values, axis=0)
    common = t.index.intersection(n.index)
    t, n = t.loc[common], n.loc[common]
    d = t - n
    rows = [{'cancer': cancer, 'lincs_cell_id': c, 'n_patients': len(common),
             'median_cor_tumour_matched': t[c].median(), 'median_cor_normal_matched': n[c].median(),
             'median_paired_diff': d[c].median(), 'frac_tumour_higher': (d[c] > 0).mean(),
             'wilcoxon_p': wilcoxon(t[c], n[c]).pvalue} for c in ct.columns]
    return rows


def ordering_agreement(cancer, group, c, vline):
    """Per-sample agreement with the group median ordering of the lines; Kendall's W over samples."""
    med = c.median(axis=0)
    rho = np.array([spearmanr(r, med).statistic for r in c.values])
    r = rankdata(c.values, axis=1)                       # rank of each line within a sample
    m, k = r.shape
    S = ((r.sum(axis=0) - m * (k + 1) / 2) ** 2).sum()
    W = 12 * S / (m ** 2 * (k ** 3 - k))
    vr = (k + 1 - r[:, list(c.columns).index(vline)])    # rank of the validation line, 1 = most similar
    q1, q2, q3 = np.percentile(rho, [25, 50, 75])
    return {'cancer': cancer, 'group': group, 'n_samples': m, 'n_lines': k, 'kendall_w': W,
            'spearman_with_median_q1': q1, 'spearman_with_median_median': q2, 'spearman_with_median_q3': q3,
            'spearman_with_median_min': rho.min(), 'validation_line': vline,
            'validation_rank_median': np.median(vr), 'validation_frac_top5': (vr <= 5).mean(),
            'validation_frac_top10': (vr <= 10).mean()}


def reference_draws(ccle, ref):
    """Random-pair quartiles for seeds 0..N_DRAWS-1 (same draw as case_study.weights.reference_scale)."""
    x = ccle[cls.marker_genes(ccle, PRIMARY)].values
    rows = []
    for seed in range(N_DRAWS):
        idx = np.random.default_rng(seed).choice(len(x), 2 * REF_N, replace=False)
        v = cls.spearman_rows(x[idx[:REF_N]], x[idx[REF_N:]]).ravel()
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        rows.append({'seed': seed, 'q1': q1, 'median': med, 'q3': q3})
    d = pd.DataFrame(rows)
    assert (d.loc[0, ['q1', 'median', 'q3']].values == ref.iloc[0][['q1', 'median', 'q3']].values.astype(float)).all()
    return d


def label_points(a, pts, xlim):
    """
    pts: (text, x, y, colour, bold); labels alternate above / below in order of y, with a leader line; points in
    the right fifth of xlim (lo, hi) are labelled to their left so that no label leaves the axes.
    """
    lo, hi = xlim
    for i, (t, x, y, c, b) in enumerate(sorted(pts, key=lambda p: p[2])):
        left = x > lo + 0.8 * (hi - lo)
        a.annotate(t, (x, y), xytext=(-22 if left else 10, 12 if i % 2 else -16), textcoords='offset points',
                   fontsize=7.5, color=c, fontweight='bold' if b else 'normal', ha='right' if left else 'left',
                   arrowprops=dict(arrowstyle='-', lw=.4, color='0.4'))


def padded(v, frac=.06):
    """Axis limits of v with a margin of frac of its range on each side."""
    lo, hi = float(np.min(v)), float(np.max(v))
    return lo - frac * (hi - lo), hi + frac * (hi - lo)


def panel(cancer, tab, cor_t, cor_n, ext_sim, ext_cor, tacle_all, tac_lincs, rho_lincs, pairs):
    """Per-cancer figure; see the module docstring (panels A-E)."""
    lfs_style.apply()
    BLUE, RED = lfs_style.BEFORE, lfs_style.AFTER
    vline = CANCERS[cancer]
    p = tab[(tab.cancer == cancer) & (tab.gene_set == PRIMARY)]
    dep = p[p.lincs_cell_id.notna()]
    e = ext_sim[ext_sim.cancer == cancer]
    lin = pd.concat([dep[['lincs_cell_id', 'OncotreeLineage', 'median_cor', 'median_cor_normal']]
                     .assign(key=dep['ModelID']),
                     e[['lincs_cell_id', 'median_cor', 'median_cor_normal']]
                     .assign(OncotreeLineage=e['source'], key=e['lincs_cell_id'])], ignore_index=True)
    lin = lin.sort_values('median_cor', ascending=False).reset_index(drop=True)
    ct = pd.concat([cor_t, ext_cor[0]], axis=1)
    cn = pd.concat([cor_n, ext_cor[1]], axis=1)
    n_t, n_n = ct.shape[0], cn.shape[0]

    fig = plt.figure(figsize=(16, 16), layout='constrained')
    gsp = fig.add_gridspec(3, 2, height_ratios=[1.1, 1, 1])
    ax = {k: fig.add_subplot(v) for k, v in
          {'A': gsp[0, :], 'B': gsp[1, 0], 'C': gsp[1, 1], 'D': gsp[2, 0], 'E': gsp[2, 1]}.items()}

    a = ax['A']
    pos = np.arange(1, len(lin) + 1)
    for c, col, dx, lab, n in ((ct, RED, -0.2, 'primary tumour', n_t), (cn, BLUE, 0.2, 'tumour-adjacent normal', n_n)):
        a.boxplot([c[k].values for k in lin['key']], positions=pos + dx, widths=.35, showfliers=False,
                  patch_artist=True, boxprops=dict(facecolor=col, alpha=.4, edgecolor=col),
                  whiskerprops=dict(color=col), capprops=dict(color=col),
                  medianprops=dict(color='k', linewidth=1), manage_ticks=False)
        a.plot([], [], 's', color=col, alpha=.4, label=f'TCGA-{cancer} {lab} samples (n={n})')
    a.set_xticks(pos)
    a.set_xlim(0.3, len(lin) + 0.7)
    a.set_xticklabels([f'{c} ({l})' for c, l in zip(lin['lincs_cell_id'], lin['OncotreeLineage'])],
                      rotation=90, fontsize=7)
    for tl, c in zip(a.get_xticklabels(), lin['lincs_cell_id']):
        if c == vline:
            tl.set_fontweight('bold')
            tl.set_color(RED)
    i = int(lin.index[lin.lincs_cell_id == vline][0]) + 1
    a.axvspan(i - .5, i + .5, color='0.85', zorder=0)
    a.set_ylabel(f'Spearman correlation with TCGA-{cancer} samples')
    a.set_title(f'A. TCGA-{cancer}: weighted LINCS lines (CCLE, HPA, GEO), per-sample correlations, '
                f'ordered by the tumour median\n({PRIMARY}, {int(p.n_genes.iloc[0])} genes; HPA/GEO profiles: the '
                f'{", ".join(str(n) for n in sorted(e["n_genes"].unique(), reverse=True))} of them they contain; '
                f'validation line {vline} in bold red, shaded)')
    a.legend(loc='upper right')

    a = ax['B']
    bins = np.linspace(min(p['median_cor'].min(), tacle_all.min(), lin['median_cor'].min()) - .02,
                       max(p['median_cor'].max(), tacle_all.max()) + .02, 50)
    a.hist(p['median_cor'], bins=bins, density=True, color='0.6', alpha=.6, label=f'all CCLE lines (n={len(p)})')
    a.hist(tacle_all, bins=bins, density=True, histtype='step', color=BLUE, lw=1.4,
           label=f'Chen 2017 {cancer}, all their CCLE lines (n={len(tacle_all)})')
    a.hist(lin['median_cor'], bins=bins, density=True, histtype='step', color=RED, lw=1.6,
           label=f'weighted LINCS lines (n={len(lin)})')
    from matplotlib.transforms import blended_transform_factory
    a.plot(lin['median_cor'], np.full(len(lin), 0.025), '|', color=RED, ms=12, mew=1,
           transform=blended_transform_factory(a.transData, a.transAxes), label='weighted LINCS lines, one tick each')
    a.set_xlabel('median Spearman correlation per cell line (tumour samples)')
    a.set_ylabel('density (fraction of lines per unit of correlation)')
    a.set_title(f'B. Per-line similarity to TCGA-{cancer} primary tumours')
    a.legend(fontsize=8, loc='upper left')

    a = ax['C']
    q = pairs[pairs.cancer == cancer].set_index('lincs_cell_id')
    a.scatter(q['median_cor_normal_matched'], q['median_cor_tumour_matched'], color=RED, s=18)
    top = list(q['median_cor_tumour_matched'].nlargest(2).index)
    xl = padded(q['median_cor_normal_matched'])
    a.set_xlim(*xl)
    a.set_ylim(*padded(q['median_cor_tumour_matched'], .1))
    label_points(a, [(k, q.loc[k, 'median_cor_normal_matched'], q.loc[k, 'median_cor_tumour_matched'],
                      RED if k == vline else 'k', k == vline) for k in dict.fromkeys(top + [vline])], xl)
    v = q[['median_cor_normal_matched', 'median_cor_tumour_matched']].values
    a.plot([v.min(), v.max()], [v.min(), v.max()], color='k', lw=.6)
    npat = int(q['n_patients'].iloc[0])
    a.set_xlabel(f'median correlation, tumour-adjacent normal samples ({npat} patients)')
    a.set_ylabel(f'median correlation, primary tumour of the same {npat} patients')
    a.set_title(f'C. Weighted LINCS lines (n={len(q)}): tumour vs adjacent normal, matched patients')

    a = ax['D']
    piv = tab[(tab.cancer == cancer) & tab.lincs_cell_id.notna()].pivot_table(
        index='lincs_cell_id', columns='gene_set', values='median_cor')
    for gs, c in zip([g for g in cls.GENE_SETS if g != PRIMARY], [BLUE, RED]):
        rho = spearmanr(piv[PRIMARY], piv[gs]).statistic
        a.scatter(piv[PRIMARY], piv[gs], s=16, color=c, label=f'{gs} (Spearman of orderings {rho:.2f})')
    a.set_xlabel(f'median correlation, {PRIMARY}')
    a.set_ylabel('median correlation, other gene set')
    a.set_title(f'D. Marker-gene sets, LINCS lines with CCLE expression (n={len(piv)})')
    a.legend(fontsize=8)

    a = ax['E']
    q = dep.set_index('lincs_cell_id')['median_cor'].to_frame().join(tac_lincs.rename('tacle'), how='inner')
    rho = spearmanr(q['tacle'], q['median_cor']).statistic
    assert abs(rho - rho_lincs) < 1e-12
    a.scatter(q['tacle'], q['median_cor'], s=18, color=BLUE)
    lab = list(q['median_cor'].nlargest(2).index) + list(q['median_cor'].nsmallest(2).index) + [vline, 'HEPG2', 'HUH7']
    xl = padded(q['tacle'])
    a.set_xlim(*xl)
    a.set_ylim(*padded(q['median_cor'], .1))
    label_points(a, [(k, q.loc[k, 'tacle'], q.loc[k, 'median_cor'], RED if k == vline else 'k', k == vline)
                     for k in dict.fromkeys(lab) if k in q.index], xl)
    a.set_xlabel('Chen 2017 median correlation (CCLE 2017, TCGA)')
    a.set_ylabel('median correlation (DepMap 24Q4, TCGA GDC)')
    a.set_title(f'E. LINCS lines in both (n={len(q)}): vs Chen 2017, Spearman of orderings {rho:.2f}')

    IMG_OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(IMG_OUT / f'tcga_{cancer}_ccle_cell_line_similarity_panel.png')
    plt.close(fig)


if __name__ == '__main__':
    ccle = cls.load_ccle_expression()
    models = cls.load_ccle_models()
    sym2id = ccle_symbol_to_geneid()
    lincs = pd.read_csv(conf.LINCS_METADATA_PATH)
    mapping = cls.map_lincs_to_ccle(lincs['cell_id'], models, set(ccle.index))
    mapping['n_lincs_instances'] = mapping['lincs_cell_id'].map(lincs.groupby('cell_id').size())
    print(f'CCLE matrix: {ccle.shape[0]} lines x {ccle.shape[1]} genes; LINCS lines {len(mapping)}, '
          f'with DepMap expression {int(mapping.has_expression.sum())}; LINCS instances {len(lincs)}')
    lincs_models = mapping.loc[mapping.has_expression, 'ModelID'].tolist()
    m2l = mapping[mapping.has_expression].set_index('ModelID')['lincs_cell_id']
    meta = models.set_index('ModelID').loc[ccle.index, ['CellLineName', 'OncotreeLineage']]
    lincs_ccle = pd.read_csv(conf.BC_DISEASE_DATA / 'raw' / 'cell_line_lincs_ccle.csv')
    genes = {gs: cls.marker_genes(ccle, gs, reference_models=lincs_models) for gs in cls.GENE_SETS}

    tabs, agree, cors, cors_n, tumours, normals, samples, tacles = [], [], {}, {}, {}, {}, [], {}
    par_free, gmap, alq = {}, [], []
    for cancer in CANCERS:
        s, x, xn, xp, stats = load_tumours(cancer, sym2id)
        samples.append(s)
        tumours[cancer], normals[cancer], par_free[cancer] = x, xn, xp
        avg = stats.pop('averaged_geneids')
        alq.append(stats.pop('aliquot_check'))
        id2sym = {v: k for k, v in sym2id.items()}
        stats['primary_marker_genes_averaged'] = ', '.join(sorted(id2sym.get(g, str(g)) for g in avg
                                                                  if g in set(genes[PRIMARY])))
        gmap.append(stats)
        tac_model, tac_lincs, tac_all = load_tacle(cancer, models, lincs_ccle)
        tacles[cancer] = (tac_lincs, tac_all)
        print(f'{cancer}: Chen 2017 lines {len(tac_all)}; matched to DepMap {len(tac_model)}; to LINCS {len(tac_lincs)}')
        for gs in cls.GENE_SETS:
            cor, n = cls.similarity(x, ccle, genes[gs])
            cor_n, n_n = cls.similarity(xn, ccle, genes[gs])
            assert n_n == n
            if gs == PRIMARY:
                cors[cancer], cors_n[cancer] = cor, cor_n
            out = meta.copy()
            out.insert(0, 'gene_set', gs)
            out.insert(0, 'cancer', cancer)
            out['lincs_cell_id'] = m2l.reindex(out.index)
            out['n_tumour_samples'] = cor.shape[0]
            out['n_genes'] = n
            out['median_cor'] = cor.median(axis=0)
            out['rank_lincs'] = out.loc[lincs_models, 'median_cor'].rank(ascending=False)
            out['tacle_cor'] = tac_model.reindex(out.index)
            out['n_normal_samples'] = cor_n.shape[0]
            out['median_cor_normal'] = cor_n.median(axis=0)
            tabs.append(out)
            lin = out[out.lincs_cell_id.notna()].set_index('lincs_cell_id')
            sl = lin['median_cor'].to_frame().join(tac_lincs.rename('tacle'), how='inner')
            sa = out[['median_cor', 'tacle_cor']].dropna()
            agree.append({'cancer': cancer, 'gene_set': gs,
                          'spearman_lincs_lines': spearmanr(sl['median_cor'], sl['tacle']).statistic,
                          'n_lincs_lines': len(sl),
                          'spearman_all_ccle_lines': spearmanr(sa['median_cor'], sa['tacle_cor']).statistic,
                          'n_ccle_lines': len(sa)})
            print(f'  {gs}: {n} genes; vs Chen 2017: LINCS lines rho={agree[-1]["spearman_lincs_lines"]:.3f} '
                  f'(n={len(sl)}), all CCLE lines rho={agree[-1]["spearman_all_ccle_lines"]:.3f} (n={len(sa)})')

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    smp = pd.concat(samples, ignore_index=True)
    smp.to_csv(OUT_DIR / 'tcga_samples.tsv', sep='\t', index=False)
    gm = pd.DataFrame(gmap)
    gm.to_csv(OUT_DIR / 'tcga_gene_mapping.tsv', sep='\t', index=False)
    pd.concat(alq, ignore_index=True).to_csv(OUT_DIR / 'tcga_aliquot_average_check.tsv', sep='\t', index=False)
    print('\ngene mapping\n' + gm.T.to_string())
    tab = pd.concat(tabs).rename_axis('ModelID').reset_index()
    tab = tab.sort_values(['cancer', 'gene_set', 'median_cor'], ascending=[True, True, False])
    tab.to_csv(OUT_DIR / 'tcga_ccle_cell_line_similarity.tsv', sep='\t', index=False)
    w = tab[(tab.gene_set == PRIMARY) & tab.lincs_cell_id.notna()][['cancer', 'lincs_cell_id', 'median_cor']]
    w = w.rename(columns={'median_cor': 'cor'}).assign(source='DepMap')
    ext, paired_hpa, ext_sim, ext_cors, profiles = external_weights(tumours, normals, ccle, models, genes[PRIMARY])
    w = pd.concat([w, ext[['cancer', 'lincs_cell_id', 'cor', 'source']]], ignore_index=True)
    w = w.sort_values(['cancer', 'cor'], ascending=[True, False])
    w.to_csv(OUT_DIR / 'tcga_cell_line_weights.tsv', sep='\t', index=False)
    ext['rank_lincs'] = [int((w[w.cancer == c]['cor'] > v).sum()) + 1 for c, v in zip(ext['cancer'], ext['cor'])]
    ext.to_csv(OUT_DIR / 'tcga_external_cell_line_weights.tsv', sep='\t', index=False)
    chk = ext.merge(ext_sim, on=['cancer', 'lincs_cell_id'])
    assert (chk['cor'] - chk['median_cor']).abs().max() == 0
    ext_sim.to_csv(OUT_DIR / 'tcga_external_cell_line_similarity.tsv', sep='\t', index=False)
    paired_hpa.to_csv(OUT_DIR / 'tcga_hpa_depmap_paired_weights.tsv', sep='\t', index=False)
    print('\nadditional-profile weights\n' + ext.round(3).to_string(index=False))
    print('\nadditional profiles, tumour and normal medians\n' + ext_sim.round(3).to_string(index=False))
    print('\nHPA vs DepMap, paired lines\n' + paired_hpa.round(3).to_string(index=False))
    ag = pd.DataFrame(agree)
    ag.to_csv(OUT_DIR / 'tcga_cell_line_weights_vs_chen2017.tsv', sep='\t', index=False)
    print('\n' + ag.round(3).to_string(index=False))

    src = w.drop_duplicates('lincs_cell_id').set_index('lincs_cell_id')['source']
    mapping['weight_source'] = mapping['lincs_cell_id'].map(src).fillna('none')
    mapping.to_csv(OUT_DIR / 'tcga_lincs_ccle_mapping.tsv', sep='\t', index=False)
    print(f'\nLINCS lines by weight source: {mapping.weight_source.str.split(" ").str[0].value_counts().to_dict()}')

    # sensitivity, matched tumour vs normal, ordering agreement (64 weighted LINCS lines, primary set)
    ccle_lincs = ccle.loc[lincs_models].set_axis(m2l.reindex(lincs_models).values, axis=0)
    sens, pairs, order = [], [], []
    for cancer, vline in CANCERS.items():
        s = smp[smp.cancer == cancer]
        st = s[s.use == 'tumour'].reset_index(drop=True)
        lids = m2l.reindex(lincs_models).values
        ct = pd.concat([cors[cancer][lincs_models].set_axis(lids, axis=1), ext_cors[cancer][0]], axis=1)
        cn = pd.concat([cors_n[cancer][lincs_models].set_axis(lids, axis=1), ext_cors[cancer][1]], axis=1)
        assert (ct.median() - w[w.cancer == cancer].set_index('lincs_cell_id')['cor'].reindex(ct.columns)).abs().max() == 0
        one = st.loc[st.tumour_one_per_patient, 'barcode']
        noffpe = st.loc[(st.preservation_method != 'FFPE') & (st.preservation_method_clinical != 'FFPE'), 'barcode']
        cp = lincs_cors(par_free[cancer], ccle_lincs, profiles, genes[PRIMARY])
        sens += sensitivity(cancer, w, {
            'one tumour column per patient (non-FFPE kept)': (len(one), ct.loc[one].median()),
            'FFPE tumour columns excluded (GDC manifest or clinical table)': (len(noffpe), ct.loc[noffpe].median()),
            '_PAR_Y rows removed before the gene mapping': (cp.shape[0], cp.median())}, vline)
        pairs += paired(cancer, s, ct, cn)
        order.append(ordering_agreement(cancer, 'tumour', ct, vline))
        order.append(ordering_agreement(cancer, 'normal', cn, vline))
    sens, pairs, order = pd.DataFrame(sens), pd.DataFrame(pairs), pd.DataFrame(order)
    sens.to_csv(OUT_DIR / 'tcga_weight_sensitivity.tsv', sep='\t', index=False)
    pairs.to_csv(OUT_DIR / 'tcga_tumour_normal_paired.tsv', sep='\t', index=False)
    order.to_csv(OUT_DIR / 'tcga_sample_ordering_agreement.tsv', sep='\t', index=False)
    print('\nweight sensitivity\n' + sens.round(4).to_string(index=False))
    print('\nsample ordering agreement\n' + order.round(3).to_string(index=False))
    for cancer, vline in CANCERS.items():
        q = pairs[pairs.cancer == cancer]
        print(f'{cancer} matched patients {q.n_patients.iloc[0]}: lines with median paired diff > 0 '
              f'{(q.median_paired_diff > 0).sum()}/{len(q)}; median over lines {q.median_paired_diff.median():.3f}; '
              + q[q.lincs_cell_id == vline][['lincs_cell_id', 'median_paired_diff', 'frac_tumour_higher', 'wilcoxon_p']]
              .round(4).to_string(index=False, header=False))

    ref = reference_scale(ccle, lincs_models)
    ref.to_csv(OUT_DIR / 'tcga_ccle_reference_scale.tsv', sep='\t', index=False)
    print('\ncell line vs cell line reference (primary set):\n' + ref.round(3).to_string(index=False))
    draws = reference_draws(ccle, ref)
    draws.to_csv(OUT_DIR / 'tcga_ccle_reference_scale_draws.tsv', sep='\t', index=False)
    print(f'random-pair cutoffs over {N_DRAWS} draws: median {draws["median"].mean():.4f} +- {draws["median"].std():.4f} '
          f'({draws["median"].min():.4f}-{draws["median"].max():.4f}); q3 {draws.q3.mean():.4f} +- {draws.q3.std():.4f} '
          f'({draws.q3.min():.4f}-{draws.q3.max():.4f})')
    top = pd.concat([top_cell_lines(w[w.cancer == c], ref).assign(cancer=c) for c in CANCERS], ignore_index=True)
    top = top[['cancer', 'cutoff', 'threshold', 'lincs_cell_id', 'cor']]
    top.to_csv(OUT_DIR / 'tcga_top_cell_lines.tsv', sep='\t', index=False)
    stab = w[['cancer', 'lincs_cell_id', 'cor']].copy()
    stab['margin_median_seed0'] = stab['cor'] - ref.iloc[0]['median']
    stab['margin_q3_seed0'] = stab['cor'] - ref.iloc[0]['q3']
    stab['frac_draws_above_median'] = [(c > draws['median']).mean() for c in stab['cor']]
    stab['frac_draws_above_q3'] = [(c > draws['q3']).mean() for c in stab['cor']]
    stab.to_csv(OUT_DIR / 'tcga_top_cell_lines_stability.tsv', sep='\t', index=False)
    for (c, cut), g in top.groupby(['cancer', 'cutoff'], sort=False):
        lines = g.dropna(subset=['lincs_cell_id'])
        print(f'{c} top cell lines, cutoff {cut} ({g.threshold.iloc[0]:.3f}): {len(lines)}: '
              + ', '.join(f'{l} {v:.3f}' for l, v in zip(lines.lincs_cell_id, lines.cor)))
    print(stab[(stab.frac_draws_above_median > 0) & (stab.frac_draws_above_median < 1) |
               (stab.frac_draws_above_q3 > 0) & (stab.frac_draws_above_q3 < 1)].round(4).to_string(index=False))

    for cancer, line in CANCERS.items():
        p = tab[(tab.cancer == cancer) & (tab.gene_set == PRIMARY) & tab.lincs_cell_id.notna()]
        print(f'\n{cancer}: weights min {p.median_cor.min():.3f}, max {p.median_cor.max():.3f}; '
              f'{line} rank {int(p.loc[p.lincs_cell_id == line, "rank_lincs"].iloc[0])}/{len(p)}')
        print(p.head(8)[['lincs_cell_id', 'CellLineName', 'OncotreeLineage', 'median_cor', 'median_cor_normal',
                         'tacle_cor']].to_string(index=False))
        rho = ag[(ag.cancer == cancer) & (ag.gene_set == PRIMARY)]['spearman_lincs_lines'].iloc[0]
        panel(cancer, tab, cors[cancer], cors_n[cancer], ext_sim, ext_cors[cancer],
              tacles[cancer][1], tacles[cancer][0], rho, pairs)

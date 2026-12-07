#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Disease signature of TCGA-BRCA Luminal A primary tumours vs TCGA-BRCA normal
breast tissue (DISEASE_LUMA = 'BRCA_LumA'), written as the DEG CS input, the
landmark-restricted DEG CS input and the MITHrIL input; the same pipeline on
every TCGA-BRCA primary tumour (bulk) is compared with the Chen 2017 BRCA
signature as a check of the pipeline.

Design
------
- Expression: GDC STAR gene-level counts of TCGA-BRCA from the UCSC Xena GDC
  hub (log2(count + 1), one column per sample-vial, aliquots of a vial
  averaged by the hub), back-transformed to counts and rounded to integers.
  Rows: versioned Ensembl gene ids; '_PAR_Y' rows dropped; Ensembl id
  (version removed) -> NCBI GeneID through NCBI gene2ensembl (tax_id 9606);
  Ensembl ids with more than one GeneID dropped; counts of the Ensembl ids of
  the same GeneID summed.
- Samples: sample table of tcga_ccle_cell_line_weights.sample_table (sample
  code 01 = primary tumour, 11 = solid tissue normal, FFPE flag from the GDC
  manifest or the clinical table). PAM50 labels: PanCanAtlas
  TCGASubtype.20170308 'Subtype_Selected' (15-character sample barcode),
  'BRCA.LumA' = Luminal A; the legacy PAM50Call_RNAseq of the Xena
  BRCA_clinicalMatrix is cross-tabulated against it, it does not select.
  Groups of each contrast: non-FFPE columns only, one column per patient
  (lowest vial); disease = primary tumours with the PanCanAtlas label
  BRCA.LumA ('BRCA_LumA') or with any PanCanAtlas BRCA label ('bulk'),
  control = every normal breast column.
- Differential expression: the R classes of modules/disease_signature/
  (LogarithmGeneFilter: mean log2(count + 1) > 6; DiseaseSignature with
  filter_by_proteing_coding = FALSE: DGEList(remove.zeros = TRUE),
  calcNormFactors(method = 'upperquartile'), voom, lmFit, eBayes on
  ~sample_type, topTable(coef = 2)); DE_log2_FC = tumour minus normal.
- Signature genes: adj.p.value < ADJP_MAX and |DE_log2_FC| > LFC_MIN, the
  selection rule of the Chen 2017 BRCA signature (BRCA_sig.csv: largest
  padj 0.000996, smallest |log2FoldChange| 1.502). Landmark signature: the
  signature genes among the LINCS landmark genes (lincs_landmark.csv).
- Pipeline check (bulk contrast vs Chen 2017 BRCA, BRCA_sig.csv and the
  full DESeq table of BRCAtcga_deseq_final.RData, Entrez GeneID): genes in
  both signatures, sign agreement of the shared genes, Spearman correlation
  of the log2 fold changes over all genes tested in both. The same Spearman
  correlation is given for the LumA contrast. It checks gene mapping, sign
  and normalisation, not the subtype selection.
- Subtype check (mean log2-CPM per PAM50 subtype over the bulk disease
  columns, and over the control columns): luminal genes (LUMINAL) expected
  higher in LumA than in Basal; basal genes (BASAL) expected lower in LumA
  than in Basal; proliferation genes (PROLIF) expected lower in LumA than in
  each of LumB, Her2 and Basal. The LumA minus bulk log2 fold changes of the
  same genes are reported alongside.
- Rounding of the back-transformed counts: maximum |2^x - 1 - round(2^x - 1)|
  over the whole matrix and the columns where it exceeds 1e-6 (columns that
  average two aliquots carry half counts).

Inputs
------
- conf.DATA_DIR/TCGA_xena_gdc/TCGA-BRCA.star_counts.tsv.gz, its probemap,
  GDC manifest and clinical table (via tcga_ccle_cell_line_weights)
- conf.DATA_DIR/TCGA_pancanatlas_xena/TCGASubtype.20170308.tsv.gz,
  BRCA_clinicalMatrix
- conf.GENE2ENSEMBL, conf.LINCS_BC_DATA/lincs_landmark.csv
- conf.BC_DISEASE_DATA/BRCA/BRCA_sig.csv, BRCAtcga_deseq_final.RData

Outputs
-------
- conf.CS_DIR/input/disease_signature_2025/BRCA_LumA/
    BRCA_LumA_signature_gene_id.txt (tab-separated: gene_id, DE_log2_FC,
    adj.p.value; read with DISEASE_SIGNATURE_SOURCE = "other") and
    BRCA_LumA_signature_gene_id.csv (';'-separated, ',' decimal, columns of
    DiseaseSignature; read with DISEASE_SIGNATURE_SOURCE = "cs_in").
- conf.CS_DIR/input/disease_signature_2025/BRCA_LumA_LM/
    BRCA_LumA_LM_signature_gene_id.txt / .csv: the landmark genes only.
- conf.MITH_IN_DISEASE/BRCA_LumA_signature_gene_id.mi
    MITHrIL input, one 'gene_id<TAB>log2FC' line per signature gene.
- OUT_DIR/tcga_brca_lumA_samples.tsv
    one row per column of the counts matrix: barcode, patient, sample_code,
    vial, ffpe, pam50_pancanatlas, pam50_rnaseq_legacy, group_lumA and
    group_bulk ('disease', 'control' or '').
- OUT_DIR/tcga_brca_lumA_de_full.tsv, OUT_DIR/tcga_brca_bulk_gdc_de_full.tsv
    every tested gene: gene_id, symbol, DE_log2_FC, std.error, t.value,
    p.value, adj.p.value, in_signature, landmark.
- OUT_DIR/tcga_brca_lumA_signature_summary.tsv
    one row per quantity (metric, value): sample counts, genes, signature
    sizes, PAM50 cross-tabulation agreement, pipeline and subtype checks,
    mean log2-CPM of the subtype-check genes per group
    (mean_log2cpm_<gene>_<group>).
- IMG_OUT/tcga_brca_lumA_signature_panel.png
    A: volcano of the LumA contrast; B: LumA vs bulk log2 fold changes with
    the subtype-check genes; C: bulk (GDC) vs Chen 2017 log2 fold changes
    (pipeline check); D: signature sizes and overlaps.

Usage
-----
    cd src && PYTHONPATH=. python validations/chembl/tcga_brca_lumA_signature.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ.setdefault(_v, '4')

import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pyreadr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

import conf
import lfs_style
from validations.chembl.tcga_ccle_cell_line_weights import sample_table, TCGA_DIR

DISEASE_LUMA = 'BRCA_LumA'
SUBTYPE_LABEL = 'BRCA.LumA'
COUNTS = TCGA_DIR / 'TCGA-BRCA.star_counts.tsv.gz'
TPM = TCGA_DIR / 'TCGA-BRCA.star_tpm.tsv.gz'
PANCAN_DIR = conf.DATA_DIR / 'TCGA_pancanatlas_xena'
SUBTYPES = PANCAN_DIR / 'TCGASubtype.20170308.tsv.gz'
LEGACY_CLIN = PANCAN_DIR / 'BRCA_clinicalMatrix'
CHEN_SIG = conf.BC_DISEASE_DATA / 'BRCA' / 'BRCA_sig.csv'
CHEN_FULL = conf.BC_DISEASE_DATA / 'BRCA' / 'BRCAtcga_deseq_final.RData'
OUT_DIR = conf.BINCHEN_VALIDATION_OUT_DIR
IMG_OUT = conf.IMG_DIR / 'validations' / 'chembl'
CS_IN = conf.CS_DIR / 'input' / 'disease_signature_2025'
ADJP_MAX = 1e-3
LFC_MIN = 1.5
LUMINAL = ['ESR1', 'PGR', 'GATA3', 'FOXA1', 'XBP1', 'KRT18']
BASAL = ['KRT5', 'KRT14', 'KRT17', 'FOXC1']
PROLIF = ['MKI67', 'FOXM1', 'CCNB1', 'BIRC5']
BASAL_PROLIF = BASAL + PROLIF

R_CODE = r'''
suppressMessages({library(R6); library(data.table); library(edgeR); library(limma)})
source("modules/disease_signature/SamplesGroups.R")
source("modules/disease_signature/filter/LogarithmGeneFilter.R")
source("modules/disease_signature/DiseaseSignature.R")
a <- commandArgs(trailingOnly=TRUE)
counts_file <- a[1]; samples_groups_map <- readLines(a[2], n=1); out_file <- a[3]; disease_name <- a[4]
x <- as.matrix(data.table::fread(counts_file, header=TRUE), rownames="GeneID")
storage.mode(x) <- "integer"
sg <- SamplesGroups$new()$groups(samples_groups_map, disease_name)
stopifnot(length(sg$sample_groups_idxes) == ncol(x))
x <- x[, sg$sample_groups_idxes]
rownames(x) <- paste0("GeneID_", rownames(x))
n_all <- nrow(x)
x <- LogarithmGeneFilter$new()$filter(x, sg$disease_control_groups)
sig <- DiseaseSignature$new()$compute(
  list(gene_expressions=data.frame(x, check.names=FALSE), disease_control_groups=sg$disease_control_groups), FALSE)
write.table(sig, out_file, sep="\t", quote=FALSE, row.names=FALSE)
cat(disease_name, ": genes in counts:", n_all, " after LogarithmGeneFilter:", nrow(x), " tested:", nrow(sig), "\n")
'''


def load_counts():
    """Integer counts, rows = NCBI GeneID (str), columns = barcode; and the mapping statistics."""
    x = pd.read_csv(COUNTS, sep='\t', index_col=0)
    tpm_cols = pd.read_csv(TPM, sep='\t', nrows=0, index_col=0).columns
    assert list(x.columns) == list(tpm_cols), 'counts and TPM matrices have different columns'
    par = x.index.str.endswith('_PAR_Y')
    x = x.loc[~par]
    raw = np.exp2(x.values) - 1
    cnt = np.rint(raw).clip(min=0)
    rnd = np.abs(raw - np.rint(raw)).max(axis=0)
    del raw
    g2e = pd.read_csv(conf.GENE2ENSEMBL, sep='\t', usecols=['#tax_id', 'GeneID', 'Ensembl_gene_identifier'])
    g2e = g2e[g2e['#tax_id'] == 9606].drop_duplicates(['GeneID', 'Ensembl_gene_identifier'])
    per_ens = g2e.groupby('Ensembl_gene_identifier')['GeneID'].nunique()
    uniq = g2e[g2e['Ensembl_gene_identifier'].isin(per_ens[per_ens == 1].index)]
    e2g = uniq.set_index('Ensembl_gene_identifier')['GeneID']
    ens = x.index.str.split('.').str[0]
    gid = ens.map(e2g)
    keep = pd.notna(gid)
    y = pd.DataFrame(cnt[keep], index=gid[keep].astype(int).astype(str), columns=x.columns)
    y = y.groupby(level=0).sum()
    stats = {'n_ensembl_rows': int(len(par)), 'n_par_y_dropped': int(par.sum()),
             'n_ensembl_multi_geneid_dropped': int(ens.isin(per_ens[per_ens > 1].index).sum()),
             'n_ensembl_mapped': int(keep.sum()), 'n_geneids': int(y.shape[0]),
             'max_abs_rounding': float(rnd.max()),
             'n_columns_rounding_gt_1e-6': int((rnd > 1e-6).sum()),
             'columns_rounding_gt_1e-6': ','.join(x.columns[rnd > 1e-6]),
             'max_abs_rounding_other_columns': float(rnd[rnd <= 1e-6].max())}
    return y.astype(np.int64), stats


def pam50_labels(s):
    pc = pd.read_csv(SUBTYPES, sep='\t')
    pc = pc[pc['Subtype_Selected'].astype(str).str.startswith('BRCA.')].set_index('sampleID')['Subtype_Selected']
    lg = pd.read_csv(LEGACY_CLIN, sep='\t', usecols=['sampleID', 'PAM50Call_RNAseq'], low_memory=False)
    lg = lg.dropna().set_index('sampleID')['PAM50Call_RNAseq']
    s['pam50_pancanatlas'] = s['barcode'].str[:15].map(pc)
    s['pam50_rnaseq_legacy'] = s['barcode'].str[:15].map(lg)
    return s


def groups(s):
    s['ffpe'] = (s['preservation_method'] == 'FFPE') | (s['preservation_method_clinical'] == 'FFPE')
    ok = ~s['ffpe']

    def one_per_patient(mask):
        d = s[mask].sort_values(['patient', 'vial'])
        return s.index.isin(d.drop_duplicates('patient').index)

    tum = (s['use'] == 'tumour') & ok
    ctl = one_per_patient((s['use'] == 'normal') & ok)
    luma = one_per_patient(tum & (s['pam50_pancanatlas'] == SUBTYPE_LABEL))
    bulk = one_per_patient(tum & s['pam50_pancanatlas'].notna())
    s['group_lumA'] = np.where(luma, 'disease', np.where(ctl, 'control', ''))
    s['group_bulk'] = np.where(bulk, 'disease', np.where(ctl, 'control', ''))
    return s


def run_de(y, s, col, name, tmp):
    sel = s[s[col] != '']
    (tmp / f'{name}_map.txt').write_text(''.join(np.where(sel[col] == 'disease', '0', '1')) + '\n')
    cf = tmp / f'{name}_counts.tsv'
    y[sel['barcode']].rename_axis('GeneID').reset_index().to_csv(cf, sep='\t', index=False)
    out = tmp / f'{name}_de.tsv'
    subprocess.run(['Rscript', str(tmp / 'signature.R'), str(cf), str(tmp / f'{name}_map.txt'), str(out), name],
                   check=True, cwd=conf.BASE_DIR)
    de = pd.read_csv(out, sep='\t', dtype={'gene': str})
    de['gene'] = de['gene'].str.removeprefix('GeneID_')
    assert de['gene'].str.fullmatch(r'\d+').all()
    return de.rename(columns={'gene': 'gene_id'})


def annotate(de, sym, lm):
    de['symbol'] = de['gene_id'].map(sym)
    de['in_signature'] = (de['adj.p.value'] < ADJP_MAX) & (de['DE_log2_FC'].abs() > LFC_MIN)
    de['landmark'] = de['gene_id'].isin(lm)
    return de[['gene_id', 'symbol', 'DE_log2_FC', 'std.error', 't.value', 'p.value', 'adj.p.value',
               'in_signature', 'landmark']]


def write_cs_inputs(sig, run_name):
    d = CS_IN / run_name
    d.mkdir(parents=True, exist_ok=True)
    sig[['gene_id', 'DE_log2_FC', 'adj.p.value']].to_csv(d / f'{run_name}_signature_gene_id.txt', sep='\t', index=False)
    sig[['gene_id', 'DE_log2_FC', 'std.error', 't.value', 'p.value', 'adj.p.value']].to_csv(
        d / f'{run_name}_signature_gene_id.csv', sep=';', decimal=',', index=False)


def gene_symbols():
    pm = pd.read_csv(TCGA_DIR / 'gencode.v36.annotation.gtf.gene.probemap', sep='\t', usecols=['id', 'gene'])
    g2e = pd.read_csv(conf.GENE2ENSEMBL, sep='\t', usecols=['#tax_id', 'GeneID', 'Ensembl_gene_identifier'])
    g2e = g2e[g2e['#tax_id'] == 9606]
    pm['ens'] = pm['id'].str.split('.').str[0]
    m = pm.merge(g2e, left_on='ens', right_on='Ensembl_gene_identifier')
    m = m.drop_duplicates('GeneID')
    return pd.Series(m['gene'].values, index=m['GeneID'].astype(str))


def panel(luma, bulk, chen_full, chen_sig, sym2gid, summ):
    lfs_style.apply()
    BLUE, RED = lfs_style.BEFORE, lfs_style.AFTER
    fig, ax = plt.subplots(2, 2, figsize=(14, 12), layout='constrained')
    a = ax[0, 0]
    sig = luma['in_signature']
    a.scatter(luma['DE_log2_FC'], -np.log10(luma['adj.p.value'].clip(lower=1e-300)), s=3, color='0.6',
              label=f'tested genes (n={len(luma)})', rasterized=True)
    a.scatter(luma.loc[sig, 'DE_log2_FC'], -np.log10(luma.loc[sig, 'adj.p.value'].clip(lower=1e-300)), s=3,
              color=RED, label=f'signature genes (n={int(sig.sum())})', rasterized=True)
    a.axhline(-np.log10(ADJP_MAX), color='k', lw=.6, ls='--')
    for v in (-LFC_MIN, LFC_MIN):
        a.axvline(v, color='k', lw=.6, ls='--')
    a.set_xlabel('log2 fold change, Luminal A tumour vs normal breast')
    a.set_ylabel('-log10 adjusted p-value (BH)')
    a.set_title(f'A. TCGA-BRCA Luminal A ({summ["n_lumA_tumours"]} tumours) vs normal '
                f'({summ["n_normals"]} samples)')
    a.legend(loc='upper left', fontsize=8)

    a = ax[0, 1]
    j = luma.set_index('gene_id')[['DE_log2_FC']].join(bulk.set_index('gene_id')['DE_log2_FC'].rename('bulk'),
                                                         how='inner')
    a.scatter(j['bulk'], j['DE_log2_FC'], s=3, color='0.6', rasterized=True)
    lim = [min(j.min()), max(j.max())]
    a.plot(lim, lim, color='k', lw=.6)
    for genes, c in ((LUMINAL, RED), (BASAL_PROLIF, BLUE)):
        for g in genes:
            gid = sym2gid.get(g)
            if gid in j.index:
                a.scatter(j.loc[gid, 'bulk'], j.loc[gid, 'DE_log2_FC'], s=22, color=c)
                a.annotate(g, (j.loc[gid, 'bulk'], j.loc[gid, 'DE_log2_FC']), xytext=(4, 3),
                           textcoords='offset points', fontsize=7.5, color=c)
    a.set_xlabel('log2 fold change, all PAM50-labelled tumours vs normal (bulk)')
    a.set_ylabel('log2 fold change, Luminal A vs normal')
    a.set_title(f'B. Luminal A vs bulk contrast (n={len(j)} genes; red: luminal, blue: basal / proliferation)')

    a = ax[1, 0]
    k = bulk.set_index('gene_id')['DE_log2_FC'].to_frame('gdc').join(chen_full['log2FoldChange'].rename('chen'),
                                                                     how='inner').dropna()
    k = k[np.isfinite(k['chen'])]
    a.scatter(k['chen'], k['gdc'], s=3, color='0.6', rasterized=True)
    shared = k.index.intersection(chen_sig.index)
    a.scatter(k.loc[shared, 'chen'], k.loc[shared, 'gdc'], s=3, color=BLUE, rasterized=True,
              label=f'genes of the Chen 2017 BRCA signature also tested here (n={len(shared)})')
    a.plot([k.min().min(), k.max().max()], [k.min().min(), k.max().max()], color='k', lw=.6)
    a.set_xlabel('Chen 2017 BRCA log2 fold change (DESeq, TCGA legacy counts)')
    a.set_ylabel('log2 fold change, bulk contrast (voom, GDC STAR counts)')
    a.set_title(f'C. Pipeline check: bulk contrast vs Chen 2017 (n={len(k)} genes, '
                f'Spearman {summ["pipeline_check_spearman_lfc_bulk_vs_chen"]:.3f})')
    a.legend(loc='upper left', fontsize=8)

    a = ax[1, 1]
    lab = ['Chen 2017 BRCA', 'bulk (GDC)', 'Luminal A (GDC)', 'Chen ∩ bulk', 'bulk ∩ LumA', 'Chen ∩ LumA']
    val = [summ['n_sig_chen2017'], summ['n_sig_bulk'], summ['n_sig_lumA'], summ['n_sig_chen_and_bulk'],
           summ['n_sig_bulk_and_lumA'], summ['n_sig_chen_and_lumA']]
    a.barh(lab[::-1], val[::-1], color=[BLUE, BLUE, BLUE, RED, RED, RED][::-1], alpha=.7)
    for i, v in enumerate(val[::-1]):
        a.text(v, i, f' {v}', va='center', fontsize=8)
    a.set_xlabel(f'signature genes (adj.p < {ADJP_MAX:g}, |log2 FC| > {LFC_MIN})')
    a.set_title('D. Signature sizes and overlaps (NCBI GeneID)')
    IMG_OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(IMG_OUT / 'tcga_brca_lumA_signature_panel.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    y, mstats = load_counts()
    print(f'counts: {mstats}')
    tpm_like = pd.DataFrame(np.zeros((1, y.shape[1])), columns=y.columns)
    s = sample_table('BRCA', tpm_like).drop(columns=['tpm_sum', 'tumour_one_per_patient'])
    s = groups(pam50_labels(s))
    t01 = s[s['use'] == 'tumour']
    ct = pd.crosstab(t01['pam50_pancanatlas'].fillna('none'), t01['pam50_rnaseq_legacy'].fillna('none'))
    print('primary tumour columns, PanCanAtlas (rows) x legacy PAM50Call_RNAseq (columns):\n' + ct.to_string())
    both = t01.dropna(subset=['pam50_pancanatlas', 'pam50_rnaseq_legacy'])
    agree = (both['pam50_pancanatlas'].str.replace('BRCA.', '', regex=False) == both['pam50_rnaseq_legacy']).mean()
    lumA_both = both[both['pam50_pancanatlas'] == SUBTYPE_LABEL]
    for c in ('group_lumA', 'group_bulk'):
        print(c, s[c].value_counts().to_dict())
    excl = t01[(t01['pam50_pancanatlas'] == SUBTYPE_LABEL) & (s.loc[t01.index, 'group_lumA'] == '')]
    print(f'LumA tumour columns not used: {len(excl)} (FFPE {int(excl.ffpe.sum())}, second column of a patient '
          f'{int((~excl.ffpe).sum())})')
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    s[['barcode', 'patient', 'sample_code', 'vial', 'use', 'ffpe', 'preservation_method',
       'preservation_method_clinical', 'pam50_pancanatlas', 'pam50_rnaseq_legacy', 'group_lumA',
       'group_bulk']].to_csv(OUT_DIR / 'tcga_brca_lumA_samples.tsv', sep='\t', index=False)

    sym = gene_symbols()
    sym2gid = {v: k for k, v in sym.items()}
    lm = set(str(g) for g in pd.read_csv(conf.LINCS_BC_DATA / 'lincs_landmark.csv')['gene_id'])
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        (tmp / 'signature.R').write_text(R_CODE)
        luma = annotate(run_de(y, s, 'group_lumA', DISEASE_LUMA, tmp), sym, lm)
        bulk = annotate(run_de(y, s, 'group_bulk', 'BRCA_bulk', tmp), sym, lm)
    luma.to_csv(OUT_DIR / 'tcga_brca_lumA_de_full.tsv', sep='\t', index=False)
    bulk.to_csv(OUT_DIR / 'tcga_brca_bulk_gdc_de_full.tsv', sep='\t', index=False)

    sig = luma[luma['in_signature']].sort_values('gene_id').reset_index(drop=True)
    write_cs_inputs(sig, DISEASE_LUMA)
    write_cs_inputs(sig[sig['landmark']], DISEASE_LUMA + '_LM')
    conf.MITH_IN_DISEASE.mkdir(parents=True, exist_ok=True)
    sig[['gene_id', 'DE_log2_FC']].to_csv(conf.MITH_IN_DISEASE / f'{DISEASE_LUMA}_signature_gene_id.mi',
                                          sep='\t', header=False, index=False)

    # pipeline check: bulk contrast vs Chen 2017
    chen_sig = pd.read_csv(CHEN_SIG)
    chen_sig['gid'] = chen_sig['GeneID'].astype(str)
    chen_sig = chen_sig.set_index('gid')
    chen_full = list(pyreadr.read_r(str(CHEN_FULL)).values())[0]
    chen_full['gid'] = chen_full['GeneID'].astype(str)
    chen_full = chen_full.drop_duplicates('gid').set_index('gid')
    bsig = set(bulk.loc[bulk['in_signature'], 'gene_id'])
    lsig = set(sig['gene_id'])
    csig = set(chen_sig.index)
    tested = set(bulk['gene_id'])
    sh = sorted(bsig & csig)
    bl = bulk.set_index('gene_id')['DE_log2_FC']
    sign_agree = float((np.sign(bl[sh]) == np.sign(chen_sig.loc[sh, 'log2FoldChange'])).mean())
    kk = bl.to_frame('g').join(chen_full['log2FoldChange'].rename('c'), how='inner')
    kk = kk[np.isfinite(kk['c'])]
    rho_all = spearmanr(kk['g'], kk['c']).statistic
    csig_tested = sorted(csig & tested)
    sign_agree_chen_tested = float((np.sign(bl[csig_tested]) ==
                                    np.sign(chen_sig.loc[csig_tested, 'log2FoldChange'])).mean())
    ll = luma.set_index('gene_id')['DE_log2_FC']
    sub = {}
    for g in LUMINAL + BASAL_PROLIF:
        gid = sym2gid.get(g)
        if gid in ll.index and gid in bl.index:
            sub[g] = float(ll[gid] - bl[gid])
    # subtype check: mean log2-CPM per PAM50 group (bulk disease columns + controls)
    gs = s[s['group_bulk'] != ''].copy()
    gs['grp'] = np.where(gs['group_bulk'] == 'control', 'normal_tissue',
                         gs['pam50_pancanatlas'].astype(str).str.replace('BRCA.', '', regex=False))
    gids = [sym2gid[g] for g in LUMINAL + BASAL_PROLIF if sym2gid.get(g) in y.index]
    yy = y[gs['barcode']]
    lcpm = np.log2((yy.loc[gids] + 0.5).div(yy.sum(axis=0) + 1.0, axis=1) * 1e6)
    means = lcpm.T.groupby(gs.set_index('barcode')['grp']).mean().T
    means.index = [sym[g] for g in means.index]
    print('mean log2-CPM per group:\n' + means.round(2).to_string())
    lum_ok = [g for g in LUMINAL if g in means.index and means.loc[g, 'LumA'] > means.loc[g, 'Basal']]
    bas_ok = [g for g in BASAL if g in means.index and means.loc[g, 'LumA'] < means.loc[g, 'Basal']]
    pro_ok = [g for g in PROLIF if g in means.index
              and (means.loc[g, 'LumA'] < means.loc[g, ['LumB', 'Her2', 'Basal']]).all()]
    rho_luma_chen = spearmanr(*ll.to_frame('g').join(chen_full['log2FoldChange'].rename('c'), how='inner')
                              .replace([np.inf, -np.inf], np.nan).dropna().values.T).statistic
    summ = {
        **mstats,
        'n_brca_columns': len(s), 'n_primary_tumour_columns': int((s['use'] == 'tumour').sum()),
        'n_normal_columns': int((s['use'] == 'normal').sum()),
        'n_lumA_primary_columns_pancanatlas': int((t01['pam50_pancanatlas'] == SUBTYPE_LABEL).sum()),
        'n_lumA_tumours': int((s['group_lumA'] == 'disease').sum()),
        'n_bulk_tumours': int((s['group_bulk'] == 'disease').sum()),
        'n_normals': int((s['group_lumA'] == 'control').sum()),
        'pam50_agreement_pancanatlas_vs_legacy': agree, 'n_pam50_both_labels': len(both),
        'lumA_pancanatlas_also_lumA_legacy': float((lumA_both['pam50_rnaseq_legacy'] == 'LumA').mean()),
        'n_genes_tested_lumA': len(luma), 'n_genes_tested_bulk': len(bulk),
        'n_sig_lumA': len(lsig), 'n_sig_lumA_up': int((sig['DE_log2_FC'] > 0).sum()),
        'n_sig_lumA_down': int((sig['DE_log2_FC'] < 0).sum()), 'n_sig_lumA_landmark': int(sig['landmark'].sum()),
        'n_sig_bulk': len(bsig), 'n_sig_chen2017': len(csig), 'n_sig_chen_and_bulk': len(bsig & csig),
        'n_sig_bulk_and_lumA': len(bsig & lsig), 'n_sig_chen_and_lumA': len(csig & lsig),
        'n_sig_chen2017_tested_here': len(csig_tested),
        'pipeline_check_sign_agreement_shared_sig': sign_agree,
        'pipeline_check_sign_agreement_chen_sig_tested': sign_agree_chen_tested,
        'pipeline_check_spearman_lfc_bulk_vs_chen': rho_all, 'pipeline_check_n_genes_lfc': len(kk),
        'pipeline_check_spearman_lfc_lumA_vs_chen': rho_luma_chen,
        'n_bulk_tumours_per_pam50': '; '.join(f'{k} {v}' for k, v in gs['grp'].value_counts().items()),
        'subtype_check_luminal_LumA_gt_Basal': f'{len(lum_ok)}/{sum(g in means.index for g in LUMINAL)}',
        'subtype_check_basal_LumA_lt_Basal': f'{len(bas_ok)}/{sum(g in means.index for g in BASAL)}',
        'subtype_check_prolif_LumA_lt_LumB_Her2_Basal': f'{len(pro_ok)}/{sum(g in means.index for g in PROLIF)}',
        **{f'lfc_lumA_minus_bulk_{g}': v for g, v in sub.items()},
        **{f'mean_log2cpm_{g}_{c}': float(means.loc[g, c]) for g in means.index for c in means.columns},
    }
    pd.Series(summ, name='value').rename_axis('metric').reset_index().to_csv(
        OUT_DIR / 'tcga_brca_lumA_signature_summary.tsv', sep='\t', index=False)
    print(pd.Series(summ).to_string())
    panel(luma, bulk, chen_full, chen_sig, sym2gid, summ)

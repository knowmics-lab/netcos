"""
Build the model x disease coverage matrix of the NetCoS drug-ranking models.

Each model is a (representation, summarization) pair; each column is a disease
panel. Every cell is resolved from the live tables and registries on disk and
classified into one of five states: evaluated, ranked-only, raw-CS-only,
not-run, or not-applicable. All counts (ranked drugs, evaluated drugs,
positives / IC50 drugs, raw CS runs, cell lines) are read from the data, never
written by hand.

Design
------
Representations are the disease-signature transforms fed to the Connectivity
Score; summarizations are the rules that collapse per-instance CS values into
one score per drug. A model is "evaluated" only when a benchmark metric exists
for it (Spearman correlation against IC50 for the cancer panels, AUROC against
approved drugs for the case studies); per-drug rankings computed without such a
metric are reported as ranked-only, and CS runs not yet collapsed to per-drug
scores as raw-CS-only.

Conventions the code relies on
------------------------------
- Connectivity Score sign: the most negative score is the strongest reversal.
- Only runs computed with the bin_chen CS method are counted.
- Landmark-restricted disease signatures act only through network propagation:
  without MITHrIL, a landmark-filtered disease signature gives bit-identical
  scores to the full signature, because the drug profiles are landmark-only.
  Accordingly, only the MITHrIL landmark-disease representations
  (`mith_LMdisease`, `mith_LM_LMdisease`, `mith_pw_LMdisease`) are included in
  the grid, flagged by `is_lmdis=True`.
- Per-drug tables name the all-line unweighted summary `sRGES_all`; case-study
  per-drug tables use `sRGES_weighted` / `sRGES_unweighted` / `*_top_median` /
  `best`. Both nomenclatures are mapped to the canonical summary names here.

Inputs (paths from conf.py)
---------------------------
- conf.BINCHEN_VALIDATION_OUT_DIR: step7_tcga_ic50_all_models.tsv,
  step7d_ic50_by_cytotoxic_class.tsv, step7e_lmdis_checks.tsv,
  tcga_wsRGES_per_drug_corrected.tsv, brca_lumA_wsRGES_per_drug_corrected.tsv,
  tcga_wsRGES_per_drug_DEG__binchen_r.tsv,
  brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv
- conf.OOUT_DIR / 'validations' / <slug>: step3_unified_all_models_per_disease.tsv,
  step3_unified_all_models_selection.tsv, task3_tcga_ic50_auc_all_models.tsv,
  and companion step3 per-disease metrics / positives-and-pool tables for
  fallback rows (DEG__binchen_r) and universe drug counts.
- conf.case_study_paths(<slug>).oout_dir: <slug>_srges_per_drug.tsv
- conf.CS_DIR / 'output' / <disease_run_id> / <cs_run_id>.tsv (TSR CS outputs)
- conf.BC_DISEASE_DATA / <cancer> / lincs_cancer_sRGES.csv
- conf.LOGS_DIR / 'cs_runs.tsv', conf.OOUT_DIR / 'cs_runs_inventory.tsv'

Outputs
-------
- conf.OOUT_DIR / 'validations' / <slug> / netcos_all_models_coverage_matrix.tsv
  (one row per model x disease, machine readable)
- conf.OOUT_DIR / 'validations' / <slug> / netcos_all_models_coverage_matrix.html
  (interactive matrix, same data object)
- the HTML is mirrored next to the validation dashboard in
  conf.OOUT_DIR / <slug> / when that directory exists.

Usage
-----
    cd src && PYTHONPATH=. python \
        validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/\
build_model_disease_coverage_matrix.py
"""

import json
import re
from datetime import datetime

import pandas as pd

import conf
from case_study import known_drugs as kd
from validations.TCGA_IC50_valid_x_random_negatives_case_studies_test import (
    step3_case_study_random_negatives_benchmark as s3,
)

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'

S7_DIR = conf.BINCHEN_VALIDATION_OUT_DIR
S7_REL = S7_DIR.relative_to(conf.BASE_DIR).as_posix()
S3_DIR = conf.OOUT_DIR / 'validations' / SLUG
OUT_DIR = conf.OOUT_DIR / 'validations' / SLUG
MIRROR_DIR = conf.OOUT_DIR / SLUG
INVENTORY = conf.OOUT_DIR / 'cs_runs_inventory.tsv'

CASE_STUDY_SLUGS = ('asthma_GSE152004', 'ipf', 'als_NYGC')

# Connectivity Score runs are counted only from this date on (earlier runs use
# a superseded score sign) and are rank-convention-current from KS_1BASED_FROM.
CS_VALID_FROM = pd.Timestamp('2026-05-11')
KS_1BASED_FROM = pd.Timestamp('2026-11-18')


# ---------------------------------------------------------------------------
# Model grid
# ---------------------------------------------------------------------------

REPS = [
    # (rep, family, is_lmdis, description, synonyms)
    ('BinChen2017_published', 'REF', False,
     'Bin Chen et al. (2017, Nat. Commun.) drug scores loaded verbatim from '
     'lincs_cancer_sRGES.csv and never recomputed.',
     ['BinChen2017_published', 'Chen 2017 sRGES', 'lincs_cancer_sRGES.csv']),
    ('DEG', 'DEG', False,
     'Differentially expressed genes of the disease (full gene set, log2FC) scored '
     'directly against the drug profiles, without network propagation '
     '(cs_mith=0, cs_on_LM=0).',
     ['DEG', 'DEGs', 'cs_mith=0, cs_on_LM=0']),
    ('DEG_LM', 'DEG', False,
     'Differentially expressed genes restricted to the 978 LINCS landmark genes at '
     'the Connectivity Score stage (cs_mith=0, cs_on_LM=1). Distinct from DEG only '
     'for drug profiles that span more than the landmark genes.',
     ['DEG_LM', 'DEGs_LM', 'cs_mith=0, cs_on_LM=1']),
    ('DEG_sig', 'DEG', False,
     'Significant-DEG disease signature (adj.p.value <= 0.05) scored against LINCS '
     'L1000 landmark drug signatures using 1-based bin_chen RGES; distinct from DEG '
     'on non-cancer case studies whose full DEG tables include non-significant genes, '
     'and structurally identical to DEG on TCGA where inputs are pre-filtered at '
     'padj < 0.001, |log2FC| > 1.5.',
     ['DEG_sig', '<disease>_degsig', 'significant-DEG']),
    ('DEG__binchen_r', 'DEG', False,
     'Full disease DEGs scored with the dose/time offset indexing of the original '
     'Chen 2017 R implementation (srges_diff_mode="binchen_r"), which assigns the '
     'high-dose/6 h offset to low-dose/24 h instances and the high-dose/24 h offset '
     'to high-dose/6 h instances.',
     ['DEG__binchen_r', 'DEG (binchen_r)', 'srges_diff_mode=binchen_r']),
    ('mith', 'MITHrIL', False,
     'MITHrIL network-propagated node perturbations over all pathway genes '
     '(cs_mith=1, cs_on_LM=0, CS_ON_PATHWAYS=0).',
     ['mith', 'MITHrIL', 'mith_nodes', 'cs_mith=1, cs_on_LM=0, CS_ON_PATHWAYS=0']),
    ('mith_LM', 'MITHrIL', False,
     'MITHrIL node perturbations restricted to the 978 LINCS landmark genes at the '
     'Connectivity Score stage (cs_mith=1, cs_on_LM=1, CS_ON_PATHWAYS=0).',
     ['mith_LM', 'MITHrIL_LM', 'cs_mith=1, cs_on_LM=1, CS_ON_PATHWAYS=0']),
    ('mith_pw', 'MITHrIL', False,
     'MITHrIL pathway-level total accumulation over all KEGG/Reactome pathways '
     '(cs_mith=1, CS_ON_PATHWAYS=1).',
     ['mith_pw', 'MITHrIL_pathways', 'cs_mith=1, CS_ON_PATHWAYS=1']),
    ('mith_pw_filt', 'MITHrIL', False,
     'MITHrIL pathway-level perturbations after the structural pathway filter '
     '(global/overview KEGG maps, Reactome top-level pathways and pathways above '
     '300 nodes removed).',
     ['mith_pw_filt', '<disease>_pwfilt', 'filtered mith_pw']),
    ('mith_sig', 'MITHrIL', False,
     'MITHrIL full-network perturbations filtered on both the disease and the drug '
     'side to the significant disease DEGs (adjusted p <= 0.05) before the '
     'Connectivity Score.',
     ['mith_sig', 'mith significant-DEG filtered']),
    ('mith_LMdisease', 'MITHrIL', True,
     'MITHrIL full-network node perturbations propagated from a disease signature '
     'pre-filtered to the 978 LINCS landmark genes (<disease>_LM, '
     'cs_mith=1, cs_on_LM=0, CS_ON_PATHWAYS=0).',
     ['mith_LMdisease', '<disease>_LM', 'mith (LMdisease)',
      'cs_mith=1, cs_on_LM=0, CS_ON_PATHWAYS=0']),
    ('mith_LM_LMdisease', 'MITHrIL', True,
     'MITHrIL landmark-node perturbations propagated from a disease signature '
     'pre-filtered to the 978 LINCS landmark genes (<disease>_LM, '
     'cs_mith=1, cs_on_LM=1, CS_ON_PATHWAYS=0).',
     ['mith_LM_LMdisease', '<disease>_LM', 'mith_LM (LMdisease)',
      'cs_mith=1, cs_on_LM=1, CS_ON_PATHWAYS=0']),
    ('mith_pw_LMdisease', 'MITHrIL', True,
     'MITHrIL pathway-level perturbations propagated from a disease signature '
     'pre-filtered to the 978 LINCS landmark genes (<disease>_LM, '
     'cs_mith=1, CS_ON_PATHWAYS=1).',
     ['mith_pw_LMdisease', '<disease>_LM', 'mith_pw (LMdisease)',
      'cs_mith=1, CS_ON_PATHWAYS=1']),
]

SUMMARIES = [
    ('wsRGES',
     'Disease-similarity-weighted sRGES across all LINCS cell lines, using the '
     'transcriptomic correlation of each line with the disease as weight and the '
     'corrected dose/time offsets.',
     ['wsRGES', 'weighted sRGES', 'sRGES_weighted']),
    ('sRGES',
     'Unweighted sRGES across all LINCS cell lines (equal weight w=1, corrected '
     'dose/time offsets). Named sRGES_all in the TCGA per-drug tables and '
     'sRGES_unweighted in the case-study per-drug tables.',
     ['sRGES', 'sRGES_all', 'sRGES_unweighted', 'unweighted sRGES']),
    ('topline_wsRGES',
     'Similarity-weighted sRGES restricted to the cell lines whose transcriptomic '
     'correlation with the disease exceeds the median random correlation.',
     ['topline_wsRGES', 'sRGES_weighted_top_median']),
    ('topline_sRGES',
     'Unweighted sRGES restricted to the cell lines whose transcriptomic '
     'correlation with the disease exceeds the median random correlation.',
     ['topline_sRGES', 'sRGES_unweighted_top_median']),
    ('TSR',
     'Transcriptomic Signature Reversion: drug perturbations are collapsed via '
     'LMM + meta-analysis into one consensus profile per timepoint (e.g. 6h / '
     '24h / pooled 6h_24h) before the Connectivity Score '
     '(drug_collapsed_before_cs=1).',
     ['TSR', 'drug_collapsed_before_cs=1', 'Koudijs TSR']),
    ('sRGES_MBL',
     'sRGES computed on the single Matched Best Line (MCF7 for BRCA and BRCA_LumA, '
     'HEPG2 for LIHC, HT29 for COAD, NEU for als_NYGC), with dose/time offsets '
     'estimated on that line alone. On a single cell line, cell-line weighting '
     'cancels (cor / max_cor = 1), so single-line wsRGES is identical to sRGES_MBL.',
     ['sRGES_MBL', 'srges', 'matched_line_sRGES']),
    ('sRGES_MBL_71off',
     'sRGES on the single Matched Best Line using dose/time offsets estimated across '
     'all 71 LINCS cell lines instead of the matched line alone.',
     ['sRGES_MBL_71off', 'srges_71off', 'matched_line_sRGES_71line_offsets']),
    ('best_MBL',
     'Most negative single-instance Connectivity Score (RGES) on the Matched Best '
     'Line (no sRGES dose/time offset adjustment).',
     ['best_MBL', 'best', 'best_matched_line']),
    ('best_all',
     'Most negative single perturbation instance across all LINCS cell lines '
     '(sensitive to extreme values for frequently profiled drugs).',
     ['best_all', 'min_all_instances', 'best (case-study per-drug tables)']),
    ('wsRGES_chen2017w',
     'Weighted sRGES using the published Chen 2017 TCGA cell-line weights. Defined '
     'for the TCGA cancer panels only; this is the summarization of the published '
     'Chen 2017 scores.',
     ['wsRGES_chen2017w', 'chen2017_weights', 'sRGES (Chen 2017 naming)']),
]

DISEASES = [
    # (id, short, group, is_cancer, base description, synonyms)
    ('BRCA_LumA', 'BRCA_LumA', 'TCGA cancer', True,
     'TCGA Luminal A breast cancer (LumA tumours vs normal); IC50 validation on MCF7.',
     ['BRCA_LumA', 'BRCA_LumA__MCF7__SD8', 'brca_lumA', 'BRCA_LumA_pwfilt']),
    ('BRCA', 'BRCA (bulk)', 'TCGA cancer', True,
     'TCGA bulk breast cancer (Chen 2017 signature); IC50 validation on MCF7.',
     ['BRCA', 'BRCA__MCF7__SD8', 'BRCA_pwfilt', 'BRCA_LM']),
    ('LIHC', 'LIHC', 'TCGA cancer', True,
     'TCGA liver hepatocellular carcinoma; IC50 validation on HUH7 and HEPG2.',
     ['LIHC', 'LIHC__HUH7__ChEMBL37', 'LIHC__HEPG2__SD8', 'LIHC_pwfilt', 'LIHC_LM']),
    ('COAD', 'COAD', 'TCGA cancer', True,
     'TCGA colorectal adenocarcinoma; IC50 validation on HT29.',
     ['COAD', 'COAD__HT29__SD8', 'COAD_pwfilt', 'COAD_LM']),
    ('asthma_GSE152004', 'Asthma', 'Non-cancer case studies', False,
     'Asthma (GSE152004 nasal airway epithelium); benchmark against approved drugs.',
     ['asthma_GSE152004', 'Asthma', 'asthma_GSE152004_pwfilt']),
    ('ipf', 'IPF', 'Non-cancer case studies', False,
     'Idiopathic pulmonary fibrosis; benchmark against approved drugs.',
     ['ipf', 'IPF', 'ipf_pwfilt']),
    ('als_NYGC', 'ALS (NYGC)', 'Non-cancer case studies', False,
     'Amyotrophic lateral sclerosis (NYGC post-mortem cortex); benchmark against '
     'approved drugs.',
     ['als_NYGC', 'ALS', 'als_NYGC_pwfilt']),
    ('stan_als_tdp43', 'ALS iPSC TDP-43', 'Non-cancer case studies', False,
     'iPSC TDP-43 ALS model, TvY and NvEV contrasts; no drug benchmark defined yet.',
     ['stan_als_tdp43_TvY', 'stan_als_tdp43_NvEV']),
    ('mir29_antagomir', 'miR-29 antagomir', 'Non-cancer case studies', False,
     'miR-29 antagomir case study; mouse-to-human ortholog mapping available.',
     ['mir29_antagomir', 'mir29']),
]

CORE_7_DISEASES = ('BRCA_LumA', 'BRCA', 'LIHC', 'COAD') + CASE_STUDY_SLUGS

# Disk collapse name -> canonical summary, per table family.
TCGA_COLLAPSE = {
    'wsRGES': 'wsRGES',
    'sRGES': 'sRGES_all',
    'topline_wsRGES': 'topline_wsRGES',
    'topline_sRGES': 'topline_sRGES',
    'TSR': 'TSR',
    'sRGES_MBL': 'sRGES_MBL',
    'sRGES_MBL_71off': 'sRGES_MBL_71off',
    'best_MBL': 'best_MBL',
    'best_all': 'best_all',
    'wsRGES_chen2017w': 'wsRGES_chen2017w',
}

CASE_STUDY_COLLAPSE_MAP = {
    'sRGES_weighted': 'wsRGES',
    'sRGES_unweighted': 'sRGES',
    'sRGES_weighted_top_median': 'topline_wsRGES',
    'sRGES_unweighted_top_median': 'topline_sRGES',
    'best': 'best_all',
}
# Computed in the case-study per-drug tables but not part of the model grid.
CASE_STUDY_UNTRACKED_COLLAPSES = {'sRGES_weighted_top_q3', 'sRGES_unweighted_top_q3'}

STATUSES = ('eval', 'run_only', 'raw_cs', 'not_run', 'na')


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------

_RUN_ID_DATE_RE = re.compile(r'^(\d{2})_(\d{2})_(\d{4})_')


def _parse_run_id_date(series):
    """Extract the leading DD_MM_YYYY date from cs_run_id values (NaT if absent)."""
    extracted = series.astype(str).str.extract(_RUN_ID_DATE_RE)
    ymd = extracted[2] + '-' + extracted[1] + '-' + extracted[0]
    return pd.to_datetime(ymd, format='%Y-%m-%d', errors='coerce')


def _parse_ts(series, run_id_series=None):
    """Parse registry timestamps (ISO or DD/MM/YYYY) with cs_run_id date fallback."""
    out = pd.Series(pd.NaT, index=series.index, dtype='datetime64[ns]')
    for fmt in (
        '%Y-%m-%d %H:%M:%S',
        '%Y-%m-%dT%H:%M:%S.%f',
        '%Y-%m-%dT%H:%M:%S',
        '%Y-%m-%d %H:%M:%S.%f',
        '%d/%m/%Y %H:%M:%S',
        '%d/%m/%Y %H:%M',
        '%Y-%m-%d',
        '%d/%m/%Y',
    ):
        missing = out.isna()
        if not missing.any():
            break
        out.loc[missing] = pd.to_datetime(series.loc[missing], format=fmt, errors='coerce')
    if out.isna().any() and run_id_series is not None:
        missing = out.isna()
        out.loc[missing] = _parse_run_id_date(run_id_series.loc[missing])
    if out.isna().any():
        bad = series[out.isna()].unique()[:5]
        raise ValueError(f'unparseable timestamps: {list(bad)}')
    return out


def _is_bin_chen(row):
    """CS method of a registry row, falling back to the method tag in cs_run_id."""
    method = str(row['CS_METHOD'])
    if method and method.lower() != 'nan':
        return method == 'bin_chen'
    rid = str(row['cs_run_id'])
    return rid.endswith('_bin_chen_connectivity_score')


def _optional_table(path):
    """Read a companion step3 TSV if present on disk, else an empty frame."""
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path, sep='\t')


def load_sources():
    s7 = pd.read_csv(S7_DIR / 'step7_tcga_ic50_all_models.tsv', sep='\t')
    s7d = pd.read_csv(S7_DIR / 'step7d_ic50_by_cytotoxic_class.tsv', sep='\t')
    s7d = s7d[s7d['drug_class'] == 'all'].copy()
    lmdis_checks = pd.read_csv(S7_DIR / 'step7e_lmdis_checks.tsv', sep='\t')

    cols = ['cancer', 'config', 'collapse', 'pert_iname']
    per_drug_files = {
        'tcga_wsRGES_per_drug_corrected.tsv': None,
        'brca_lumA_wsRGES_per_drug_corrected.tsv': None,
        'tcga_wsRGES_per_drug_DEG__binchen_r.tsv': 'DEG__binchen_r',
        'brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv': 'DEG__binchen_r',
    }
    frames, counts, source_of = [], {}, {}
    for fname, relabel in per_drug_files.items():
        t = pd.read_csv(S7_DIR / fname, sep='\t', usecols=cols)
        if relabel is not None:
            observed = set(t['config'].unique())
            assert observed == {'DEG'}, f'{fname}: unexpected config values {observed}'
            t['config'] = relabel
        n = t.groupby(['cancer', 'config', 'collapse'])['pert_iname'].nunique()
        for key, value in n.items():
            assert key not in counts, f'duplicate per-drug block {key} in {fname}'
            counts[key] = int(value)
            source_of[key] = f'{S7_REL}/{fname}'
        frames.append(t)
    tcga_counts, tcga_source = counts, source_of

    # Published Chen 2017 scores, read from their own release files.
    published = {}
    for cancer in ('BRCA', 'LIHC', 'COAD'):
        path = conf.BC_DISEASE_DATA / cancer / 'lincs_cancer_sRGES.csv'
        if path.exists():
            published[cancer] = {
                'n': int(pd.read_csv(path, usecols=['pert_iname'])['pert_iname'].nunique()),
                'file': 'DATA_DIR/' + str(path.relative_to(conf.DATA_DIR)),
            }
    # The LumA panel is scored against the bulk BRCA published table.
    if 'BRCA' in published:
        published['BRCA_LumA'] = published['BRCA']

    # Task 3 TCGA IC50 ROC/AUC table (Formulation B1 at 10 uM, primary & secondary panels).
    t3_auc = _optional_table(S3_DIR / 'task3_tcga_ic50_auc_all_models.tsv')

    # Case-study approved-drug benchmark tables: unified table first, fallback to legacy
    # companion tables only for configurations absent from the unified table (DEG__binchen_r).
    s3_unified = _optional_table(S3_DIR / 'step3_unified_all_models_per_disease.tsv')
    if len(s3_unified):
        s3_unified = s3_unified[
            (s3_unified['scheme'] == 'exact')
            & (s3_unified['pfilter'] == 'none')
            & (~s3_unified['is_baseline'].astype(str).str.lower().isin(['true', '1']))
        ].copy()
        s3_unified['_source_file'] = 'step3_unified_all_models_per_disease.tsv'
    s3_unified_sel = _optional_table(S3_DIR / 'step3_unified_all_models_selection.tsv')

    s3_mith_sig = _optional_table(S3_DIR / 'task1_mith_sig_step3_per_disease_metrics.tsv')
    if len(s3_mith_sig):
        s3_mith_sig = s3_mith_sig[s3_mith_sig['representation'] == 'mith_sig'].copy()
        s3_mith_sig['_source_file'] = 'task1_mith_sig_step3_per_disease_metrics.tsv'
    legacy_parts = []
    for fname in ('step3_per_disease_metrics.tsv',
                  'step3_deg_per_disease_metrics.tsv',
                  'task01_backfill_step3_per_disease_metrics.tsv'):
        part = _optional_table(S3_DIR / fname)
        if len(part):
            part['_source_file'] = fname
            legacy_parts.append(part)
    if len(s3_mith_sig):
        legacy_parts.append(s3_mith_sig)
    s3_legacy = pd.concat(legacy_parts, ignore_index=True) if legacy_parts else pd.DataFrame()
    if len(s3_legacy):
        s3_legacy = s3_legacy[(s3_legacy['scheme'] == 'exact') &
                              (s3_legacy['pfilter'] == 'none')].copy()

    key_cols_s3 = ['universe', 'representation', 'summary', 'pfilter', 'scheme', 'disease']
    if len(s3_unified) and len(s3_legacy):
        unified_keys = set(zip(*(s3_unified[c] for c in key_cols_s3)))
        legacy_keep = ~pd.Series(
            [k in unified_keys for k in zip(*(s3_legacy[c] for c in key_cols_s3))],
            index=s3_legacy.index,
        )
        s3_metrics = pd.concat([s3_unified, s3_legacy[legacy_keep]], ignore_index=True)
    elif len(s3_unified):
        s3_metrics = s3_unified
    else:
        s3_metrics = s3_legacy
    assert not s3_metrics.duplicated(
        subset=key_cols_s3
    ).any(), 'duplicate rows across step3 per-disease metric tables'

    s3_mith_sig_pool = _optional_table(S3_DIR / 'task1_mith_sig_step3_positives_and_pool.tsv')
    if len(s3_mith_sig_pool):
        s3_mith_sig_pool = s3_mith_sig_pool[s3_mith_sig_pool['representation'] == 'mith_sig']
    s3_pool = pd.concat([
        pd.read_csv(S3_DIR / 'step3_positives_and_pool.tsv', sep='\t'),
        pd.read_csv(S3_DIR / 'step3_deg_positives_and_pool.tsv', sep='\t'),
        s3_mith_sig_pool,
        _optional_table(S3_DIR / 'task01_backfill_step3_positives_and_pool.tsv'),
    ], ignore_index=True)
    s3_pool = s3_pool[s3_pool['pfilter'] == 'none'].copy()
    assert not s3_pool.duplicated(
        subset=['universe', 'representation', 'summary', 'pfilter', 'disease']
    ).any(), 'duplicate rows across step3 positives_and_pool tables'

    # Case-study per-drug rankings, using the normalized drug_key universe
    # matching the Step 3 benchmark (s3.to_ranking) across every representation.
    cs_counts, cs_key_sets, cs_files = {}, {}, {}
    for slug in CASE_STUDY_SLUGS:
        path = conf.case_study_paths(slug).oout_dir / f'{slug}_srges_per_drug.tsv'
        if not path.exists():
            continue
        t = pd.read_csv(path, sep='\t', usecols=['config', 'collapse', 'pert_iname', 'score'])
        unknown = (set(t['collapse'].unique())
                   - set(CASE_STUDY_COLLAPSE_MAP) - CASE_STUDY_UNTRACKED_COLLAPSES)
        assert not unknown, f'{path.name}: unmapped collapse names {sorted(unknown)}'
        for (cfg, coll), g in t.groupby(['config', 'collapse']):
            summ = CASE_STUDY_COLLAPSE_MAP.get(coll)
            if summ is None:
                continue
            rk = s3.to_ranking(kd.key(g['pert_iname']), g['pert_iname'].values, g['score'].values)
            keys = set(rk['drug_key'])
            cs_counts[(slug, cfg, summ)] = len(keys)
            cs_key_sets[(slug, cfg, summ)] = keys
            cs_files[(slug, cfg, summ)] = f'other_outputs/case_studies/{slug}/{path.name}'

    # Raw CS run registry.
    cs_all = pd.read_csv(conf.LOGS_DIR / 'cs_runs.tsv', sep='\t', dtype=str)
    cs_all['_ts'] = _parse_ts(cs_all['timestamp'], cs_all['cs_run_id'])
    cs_all['_id_dt'] = _parse_run_id_date(cs_all['cs_run_id'])
    ts_by_key = (cs_all.drop_duplicates(['disease_run_id', 'cs_run_id'], keep='last')
                       .set_index(['disease_run_id', 'cs_run_id'])['_ts'])
    cs_log = cs_all[cs_all.apply(_is_bin_chen, axis=1)]
    cs_log = cs_log[
        (cs_log['_ts'] >= CS_VALID_FROM)
        & (cs_log['_id_dt'].isna() | (cs_log['_id_dt'] >= CS_VALID_FROM))
    ].copy()
    cs_log['rep'] = cs_log.apply(_registry_rep, axis=1)
    cs_log['base_dis'] = cs_log['disease_run_id'].str.replace('(_pwfilt|_mithsig|_degsig)$', '', regex=True)
    cs_log['is_tsr'] = cs_log['drug_collapsed_before_cs'].isin(['1', '1.0', 'True'])
    # Latest run per distinct configuration.
    dedup_keys = ['disease_run_id', 'drug_run_id', 'mith', 'cs_on_LM',
                  'CS_ON_PATHWAYS', 'drug_collapsed_before_cs']
    cs_log = (cs_log.sort_values('_ts')
                    .drop_duplicates(subset=dedup_keys, keep='last')
                    .copy())

    inv = pd.read_csv(INVENTORY, sep='\t', dtype=str)
    inv = inv[inv['CS_METHOD'] == 'bin_chen'].copy()
    suffix_map = {
        'mith_pw_filt': '_pwfilt',
        'mith_sig': '_mithsig',
        'DEG_sig': '_degsig',
    }
    suffix = inv['configuration'].map(suffix_map).fillna('')
    inv_dis = inv['panel'] + suffix
    inv['_ts'] = pd.MultiIndex.from_arrays([inv_dis, inv['cs_run_id']]).map(ts_by_key)
    assert inv['_ts'].notna().all(), 'inventory runs missing from the run registry'
    assert (inv['_ts'] >= CS_VALID_FROM).all(), 'inventory holds superseded-sign runs'

    # Read each disease's own TSR CS output file on disk (drug keys + timepoints).
    tsr_info = {}
    cs_out_dir = conf.CS_DIR / 'output'
    tsr_inv = inv[inv['route'] == 'TSR'].sort_values('_ts')
    for _, r in tsr_inv.iterrows():
        panel = str(r['panel'])
        cfg = str(r['configuration'])
        rid = str(r['cs_run_id'])
        dis_dir = panel + suffix_map.get(cfg, '')
        f = cs_out_dir / dis_dir / f'{rid}.tsv'
        if not f.exists():
            f = cs_out_dir / dis_dir / f'{rid}.txt'
        if not f.exists():
            continue
        dt_df = pd.read_csv(f, sep='\t', usecols=['pert_id', 'connectivity_score'])
        dt = dt_df['pert_id'].astype(str).map(kd.split_pert_id)
        tps = sorted(set(dt.str[1].dropna()))
        mask = dt.str[1] == '6h_24h'
        if mask.any():
            sub_drugs = dt[mask].str[0]
            sub_scores = dt_df.loc[mask, 'connectivity_score'].values
        else:
            sub_drugs = dt.str[0]
            sub_scores = dt_df['connectivity_score'].values
        rk = s3.to_ranking(kd.key(sub_drugs), sub_drugs.values, sub_scores)
        keys = set(rk['drug_key'])
        tsr_info[(panel, cfg)] = {
            'n_ranked': len(keys),
            'keys': keys,
            'tps': tps,
            'file': f.relative_to(conf.BASE_DIR).as_posix(),
        }

    # Exact Step 3 shared universe per case study: mith TSR intersect mith sRGES.
    shared_keys = {}
    for slug in CASE_STUDY_SLUGS:
        tsr_k = tsr_info[(slug, 'mith')]['keys']
        srges_k = cs_key_sets[(slug, 'mith', 'sRGES')]
        shared_keys[slug] = tsr_k & srges_k

    als_neu_path = OUT_DIR / 'task2_als_neu_single_line.tsv'
    als_neu = pd.read_csv(als_neu_path, sep='\t') if als_neu_path.exists() else pd.DataFrame()

    huh7_audit = {'sd8_ov': 1, 'ch37_ov': 4}
    audit_path = OUT_DIR / 'task2_l1000_single_line_sparsity_audit.tsv'
    if audit_path.exists():
        adf = pd.read_csv(audit_path, sep='\t')
        h_sd8 = adf[adf['benchmark_panel'] == 'LIHC__HUH7__SD8']
        h_ch37 = adf[adf['benchmark_panel'] == 'LIHC__HUH7__ChEMBL37']
        if len(h_sd8):
            huh7_audit['sd8_ov'] = int(h_sd8.iloc[0]['matched_val_overlap'])
        if len(h_ch37):
            huh7_audit['ch37_ov'] = int(h_ch37.iloc[0]['matched_val_overlap'])

    return dict(s7=s7, s7d=s7d, t3_auc=t3_auc, lmdis_checks=lmdis_checks,
                als_neu=als_neu, huh7_audit=huh7_audit,
                tcga_counts=tcga_counts, tcga_source=tcga_source,
                published=published, s3_metrics=s3_metrics,
                s3_unified_sel=s3_unified_sel, s3_pool=s3_pool,
                cs_counts=cs_counts, cs_key_sets=cs_key_sets, cs_files=cs_files,
                tsr_info=tsr_info, shared_keys=shared_keys,
                cs_log=cs_log, inv=inv)


def _registry_rep(row):
    """Representation of a cs_runs.tsv row, from its flags and disease id."""
    dis_rid = str(row['disease_run_id'])
    if dis_rid.endswith('_pwfilt'):
        return 'mith_pw_filt'
    if dis_rid.endswith('_mithsig'):
        return 'mith_sig'
    if dis_rid.endswith('_degsig'):
        return 'DEG_sig'
    truthy = ('1', '1.0', 'True')
    mith = str(row['mith']) in truthy
    lm = str(row['cs_on_LM']) in truthy
    pw = str(row['CS_ON_PATHWAYS']) in truthy
    if mith and pw:
        return 'mith_pw'
    if mith and lm:
        return 'mith_LM'
    if mith:
        return 'mith'
    return 'DEG_LM' if lm else 'DEG'


# ---------------------------------------------------------------------------
# Applicability
# ---------------------------------------------------------------------------

def not_applicable_reason(rep, summ, is_cancer, dis_id=None):
    """Why a (representation, summarization, disease) cell cannot exist, or None."""
    if rep == 'BinChen2017_published':
        if summ != 'wsRGES_chen2017w':
            return ('The published Chen 2017 scores exist only in their weighted '
                    'all-line form; no other summarization was released.')
        if not is_cancer:
            return ('Published Chen 2017 scores exist only for the TCGA bulk cancer '
                    'signatures (BRCA, LIHC, COAD; the LumA panel is scored against '
                    'the BRCA table).')
        return None
    if not is_cancer and summ == 'wsRGES_chen2017w':
        return ('wsRGES_chen2017w uses the Chen 2017 TCGA cell-line weights, which '
                'are not defined for a non-cancer disease.')
    if not is_cancer and summ in ('sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL'):
        if dis_id == 'als_NYGC':
            if rep in ('DEG', 'mith', 'mith_LM', 'mith_pw', 'mith_pw_filt', 'mith_sig'):
                return None
            return (f'Single-line NEU evaluation in Task 2 covered the 6 core '
                    f'representations (DEG, mith, mith_LM, mith_pw, mith_pw_filt, '
                    f'mith_sig); {rep} was not evaluated on single-line NEU.')
        if dis_id in ('asthma_GSE152004', 'ipf'):
            return ('Single-line validation is structurally blocked by L1000 '
                    'sparsity: the strict #1 correlated line NCIH596 (165 drugs, '
                    '6 h only) has 0 approved positives.')
        return (f'{summ} requires a single matched cell line with a defined '
                'benchmark, which is not defined for this disease.')
    if rep == 'DEG__binchen_r' and summ in ('TSR', 'best_MBL', 'best_all'):
        return ('The binchen_r offset indexing only changes offset-adjusted sRGES '
                'variants; TSR and single-instance minima are unaffected and '
                'identical to DEG.')
    if rep == 'DEG_sig':
        if is_cancer:
            return ('identical to DEG: TCGA inputs pre-filtered at '
                    'padj < 0.001, |log2FC| > 1.5.')
        return None
    if rep == 'DEG_LM' and summ != 'TSR':
        return ('Per-instance drug profiles are landmark-only, so restricting the '
                'disease signature to the landmark genes at the scoring stage leaves '
                'the score identical to DEG. The two differ only for the TSR '
                'consensus profiles, which span the full gene set.')
    return None


# ---------------------------------------------------------------------------
# Cell builders
# ---------------------------------------------------------------------------

def _cell(status, **kw):
    cell = {
        'status': status, 'n_ranked': None, 'n_evaluated': None,
        'n_positives_or_ic50': None, 'metric_name': '', 'metric_value': None,
        'metric_panel': '',
        'n_raw_cs_runs': 0, 'n_cell_lines': None, 'ks_convention': '',
        'sub_label': '', 'details': '', 'panel_lines': [], 'synonyms': [], 'files': [], 'notes': '',
    }
    cell.update(kw)
    return cell


def _fmt(n):
    return f'{n:,}' if n is not None else '?'


class RawIndex:
    """Raw CS runs of the current inventory, keyed by (panel, representation, route)."""

    def __init__(self, inv):
        self.groups = {}
        for (panel, cfg, route), g in inv.groupby(['panel', 'configuration', 'route']):
            lines = sorted(set(g['cell_line']) - {'all'})
            latest = g['_ts'].max()
            self.groups[(panel, cfg, route)] = {
                'n_runs': len(g),
                'n_cell_lines': len(lines) if lines else None,
                'latest': latest,
                'run_id': g.sort_values('_ts').iloc[-1]['cs_run_id'],
                'ks': '1-based' if latest >= KS_1BASED_FROM else '0-based',
            }
        self.used = set()

    def get(self, panels, rep, is_tsr):
        route = 'TSR' if is_tsr else 'per-cell-line'
        hits = []
        for panel in panels:
            key = (panel, rep, route)
            if key in self.groups:
                self.used.add(key)
                hits.append((panel, self.groups[key]))
        if not hits:
            return None
        return {
            'n_runs': sum(h['n_runs'] for _, h in hits),
            'n_cell_lines': max((h['n_cell_lines'] or 0) for _, h in hits) or None,
            'latest': max(h['latest'] for _, h in hits),
            'run_ids': [h['run_id'] for _, h in hits],
            'panels': [p for p, _ in hits],
            'ks': '0-based' if any(h['ks'] == '0-based' for _, h in hits) else '1-based',
        }

    def unaccounted(self):
        return sorted(set(self.groups) - self.used)


def _raw_summary(raw):
    lines = (f'{raw["n_cell_lines"]} cell lines'
             if raw['n_cell_lines'] else f'{raw["n_runs"]} run'
             + ('s' if raw['n_runs'] != 1 else ''))
    return f'{lines}, latest {raw["latest"]:%Y-%m-%d}'


def _tsr_profile_clause(tsr_meta):
    """Describe TSR consensus timepoint profiles dynamically from the run's own file."""
    if tsr_meta and tsr_meta.get('tps'):
        tps = tsr_meta['tps']
        return f'{len(tps)} timepoint profiles ({", ".join(tps)}) per compound, {_fmt(tsr_meta["n_ranked"])} unique drugs'
    if tsr_meta and tsr_meta.get('n_ranked') is not None:
        return f'{_fmt(tsr_meta["n_ranked"])} unique drugs'
    return 'consensus timepoint profiles'


def build_matrix():
    src = load_sources()
    raw_idx = RawIndex(src['inv'])
    cs_log = src['cs_log']

    # Single-line runs of the landmark-disease panels live in the run registry only.
    lm_runs = {}
    for (dis, rep), g in cs_log[cs_log['disease_run_id'].str.endswith('_LM')] \
            .groupby(['disease_run_id', 'rep']):
        latest = g['_ts'].max()
        lm_runs[(dis, rep)] = {
            'n_runs': len(g), 'latest': latest,
            'run_id': g.sort_values('_ts').iloc[-1]['cs_run_id'],
            'drug_runs': sorted(set(g['drug_run_id'])),
            'ks': '1-based' if latest >= KS_1BASED_FROM else '0-based',
        }

    # Any registry run for a disease without its own branch (e.g. mir29_antagomir).
    other_runs = {}
    for (dis, rep, tsr), g in cs_log.groupby(['base_dis', 'rep', 'is_tsr']):
        latest = g['_ts'].max()
        lines = sorted(set(g['drug_run_id'].dropna()) - {'all'})
        other_runs[(dis, rep, bool(tsr))] = {
            'n_runs': len(g),
            'n_cell_lines': len(lines) if (lines and not tsr) else None,
            'latest': latest,
            'run_id': g.sort_values('_ts').iloc[-1]['cs_run_id'],
            'ks': '1-based' if latest >= KS_1BASED_FROM else '0-based',
        }

    rows = []
    for rep, family, is_lmdis, rep_desc, rep_syns in REPS:
        for summ, summ_desc, summ_syns in SUMMARIES:
            cells = {}
            for (dis_id, _short, _grp, is_cancer, _desc, dis_syns) in DISEASES:
                reason = not_applicable_reason(rep, summ, is_cancer, dis_id)
                syns = list(dict.fromkeys(rep_syns + summ_syns + dis_syns))
                if reason:
                    cells[dis_id] = _cell('na', details=reason, sub_label='N/A',
                                          synonyms=syns)
                elif is_lmdis:
                    cells[dis_id] = _lmdis_cell(dis_id, rep, summ, src, lm_runs, syns)
                elif is_cancer:
                    cells[dis_id] = _tcga_cell(dis_id, rep, summ, src, raw_idx, syns)
                elif dis_id in CASE_STUDY_SLUGS:
                    cells[dis_id] = _case_study_cell(dis_id, rep, summ, src, raw_idx, syns)
                elif dis_id == 'stan_als_tdp43':
                    cells[dis_id] = _stan_cell(rep, summ, src, raw_idx, syns)
                else:
                    cells[dis_id] = _registry_only_cell(dis_id, rep, summ, src,
                                                        other_runs, syns)
            rows.append({
                'id': f'{rep}|{summ}',
                'label': f'{rep} | {summ}',
                'rep': rep, 'summary': summ, 'family': family,
                'is_lmdis': is_lmdis,
                'rep_desc': rep_desc, 'summ_desc': summ_desc,
                'synonyms': list(dict.fromkeys(rep_syns + summ_syns)),
                'cells': cells,
            })

    # Every current inventory run must be claimed by at least one cell.
    unaccounted = raw_idx.unaccounted()
    n_inventory_runs = int(len(src['inv']))
    n_claimed = int(sum(raw_idx.groups[k]['n_runs'] for k in raw_idx.used))
    assert not unaccounted, f'unaccounted inventory run groups: {unaccounted}'
    assert n_claimed == n_inventory_runs, (
        f'claimed {n_claimed} of {n_inventory_runs} inventory runs')

    counts = {s: 0 for s in STATUSES}
    for r in rows:
        for c in r['cells'].values():
            counts[c['status']] += 1

    diseases_meta = _disease_meta(src)
    return {
        'generated_at': datetime.now().strftime('%Y-%m-%d %H:%M'),
        'diseases': diseases_meta,
        'rows': rows,
        'counts': counts,
        'reconciliation': {
            'inventory_runs': n_inventory_runs,
            'claimed_runs': n_claimed,
            'unaccounted_run_groups': len(unaccounted),
        },
    }


def _disease_meta(src):
    """Disease columns, with the benchmark sizes read from the positives/pool tables."""
    pool = src['s3_pool']
    meta = []
    for (dis_id, short, grp, is_cancer, desc, syns) in DISEASES:
        extra = ''
        sub = pool[pool['disease'] == dis_id]
        if len(sub):
            full = sub[sub['universe'] == 'full']['n_positives']
            shared = sub[sub['universe'] == 'shared']['n_positives']
            if len(full):
                extra = (f' Approved-drug positives: {int(full.max())} in the full '
                         f'ranking universe')
                if len(shared):
                    extra += f', {int(shared.max())} in the shared universe'
                extra += '.'
        elif is_cancer:
            n_ic50 = src['s7'][src['s7']['cancer'] == dis_id]['n_drugs']
            if len(n_ic50):
                extra = (f' IC50-overlapping drugs per panel: '
                         f'{int(n_ic50.min())}–{int(n_ic50.max())}.')
        meta.append({'id': dis_id, 'short': short, 'group': grp,
                     'is_cancer': is_cancer,
                     'desc': desc + extra, 'synonyms': syns})
    return meta


def _lookup_t3_auc(t3_auc, cancer, config, collapse):
    """Map panel -> (roc_auc_B_10uM, panel_role) from task3_tcga_ic50_auc_all_models.tsv."""
    if not len(t3_auc) or not collapse:
        return {}
    sub = t3_auc[(t3_auc['cancer'] == cancer) & (t3_auc['config'] == config) &
                 (t3_auc['collapse'] == collapse)]
    out = {}
    for _, r in sub.iterrows():
        auc = float(r['roc_auc_B_10uM']) if pd.notna(r['roc_auc_B_10uM']) else None
        out[str(r['panel'])] = (auc, str(r['panel_role']))
    return out


def _sort_tcga_panels(ev):
    """Order TCGA evaluation panels with primary panel first, then largest n_drugs."""
    is_primary = (ev['panel_role'] == 'primary') if 'panel_role' in ev.columns else pd.Series(False, index=ev.index)
    return ev.assign(_is_primary=is_primary).sort_values(
        ['_is_primary', 'n_drugs'], ascending=[False, False]
    )


def _tcga_cell(dis_id, rep, summ, src, raw_idx, syns):
    """BRCA_LumA / BRCA / LIHC / COAD: per-drug tables plus the IC50 evaluation."""
    published = rep == 'BinChen2017_published'
    collapse = 'sRGES_published' if published else TCGA_COLLAPSE.get(summ)
    files, notes = [], ''

    if published:
        info = src['published'].get(dis_id)
        n_ranked = info['n'] if info else None
        if info:
            files.append(info['file'])
    else:
        n_ranked = src['tcga_counts'].get((dis_id, rep, collapse)) if collapse else None
        source = src['tcga_source'].get((dis_id, rep, collapse)) if collapse else None
        if source:
            files.append(source)

    ev = src['s7'][(src['s7']['cancer'] == dis_id) & (src['s7']['config'] == rep) &
                   (src['s7']['collapse'] == collapse)] if collapse else src['s7'].iloc[:0]

    raw_rep = 'DEG' if rep == 'DEG__binchen_r' else rep
    raw = raw_idx.get([dis_id], raw_rep, summ == 'TSR') if not published else None
    if raw:
        files.append(f'logs/cs_runs.tsv ({_raw_summary(raw)})')
        prefix = 'uses DEG raw CS runs; ' if rep == 'DEG__binchen_r' else ''
        notes = f'{prefix}raw CS runs: {raw["n_runs"]} ({raw["ks"]} rank convention)'

    if len(ev):
        auc_map = _lookup_t3_auc(src['t3_auc'], dis_id, rep, collapse)
        parts, best, primary_auc_note = [], None, None
        fallback_auc_note = None
        for _, r in _sort_tcga_panels(ev).iterrows():
            rho = float(r['spearman_r']) if pd.notna(r['spearman_r']) else None
            panel_id = str(r['panel'])
            panel = panel_id.replace(f'{dis_id}__', '').replace('__', ' ')
            auc_val, panel_role = auc_map.get(panel_id, (None, ''))
            seg = f'{panel}: n={int(r["n_drugs"])}'
            if rho is not None:
                seg += f', Spearman ρ={rho:.3f}'
            if auc_val is not None:
                seg += f', IC50 ≤ 10 µM AUC={auc_val:.3f}'
                if panel_role == 'primary' and primary_auc_note is None:
                    primary_auc_note = f'IC50 ≤ 10 µM AUC={auc_val:.3f} ({panel}, primary)'
                elif fallback_auc_note is None:
                    fallback_auc_note = f'IC50 ≤ 10 µM AUC={auc_val:.3f} ({panel})'
            parts.append(seg)
            if best is None and rho is not None:
                best = (rho, int(r['n_drugs']), panel_id)
        if dis_id == 'LIHC' and summ in ('sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL'):
            ha = src.get('huh7_audit', {'sd8_ov': 1, 'ch37_ov': 4})
            parts.append(f'HUH7: not estimable (n = {ha["sd8_ov"]} SD8 / n = {ha["ch37_ov"]} ChEMBL37 in LINCS)')
        files.append(f'{S7_REL}/step7_tcga_ic50_all_models.tsv')
        auc_note = primary_auc_note or fallback_auc_note
        if auc_note:
            files.append(f'other_outputs/validations/{SLUG}/task3_tcga_ic50_auc_all_models.tsv')
            notes = f'{notes}; {auc_note}' if notes else auc_note
        n_eval = best[1] if best else int(ev['n_drugs'].max())
        return _cell(
            'eval', n_ranked=n_ranked, n_evaluated=n_eval,
            n_positives_or_ic50=n_eval, metric_name='spearman_r_vs_IC50',
            metric_value=best[0] if best else None,
            metric_panel=best[2] if best else '',
            n_raw_cs_runs=raw['n_runs'] if raw else 0,
            n_cell_lines=raw['n_cell_lines'] if raw else None,
            ks_convention=raw['ks'] if raw else '',
            sub_label=f'{n_eval} IC50',
            details='IC50 correlation & AUC — ' + ' | '.join(parts),
            panel_lines=parts if dis_id == 'LIHC' else [],
            synonyms=syns + [f'{rep} | {collapse}'], files=files, notes=notes)

    if n_ranked is not None:
        return _cell(
            'run_only', n_ranked=n_ranked,
            n_raw_cs_runs=raw['n_runs'] if raw else 0,
            n_cell_lines=raw['n_cell_lines'] if raw else None,
            ks_convention=raw['ks'] if raw else '',
            sub_label='ranked only',
            details=(f'Per-drug scores computed for {_fmt(n_ranked)} drugs; no IC50 '
                     f'correlation computed for this model on {dis_id}.'),
            synonyms=syns, files=files, notes=notes)

    if summ == 'TSR' and raw:
        tsr_meta = src['tsr_info'].get((dis_id, raw_rep))
        tsr_n = tsr_meta['n_ranked'] if tsr_meta else None
        if tsr_meta and tsr_meta['file'] not in files:
            files.append(tsr_meta['file'])
        return _cell('run_only', n_ranked=tsr_n, n_raw_cs_runs=raw['n_runs'],
                     ks_convention=raw['ks'], sub_label='ranked only',
                     details=(f'Consensus-profile CS computed ({_tsr_profile_clause(tsr_meta)}); '
                              f'not evaluated against IC50 for {dis_id}.'),
                     synonyms=syns, files=files, notes=notes)

    if raw:
        return _cell('raw_cs', n_raw_cs_runs=raw['n_runs'],
                     n_cell_lines=raw['n_cell_lines'], ks_convention=raw['ks'],
                     sub_label=f'{raw["n_cell_lines"] or raw["n_runs"]} lines',
                     details=(f'Raw Connectivity Score runs exist ({_raw_summary(raw)}); '
                              f'they are not yet collapsed into per-drug "{summ}" scores.'),
                     synonyms=syns, files=files, notes=notes)

    return _cell('not_run', sub_label='', details=f'Not run for {dis_id}.',
                 synonyms=syns)


def _lmdis_cell(dis_id, rep, summ, src, lm_runs, syns):
    """Landmark-disease MITHrIL representation (*_LMdisease) on a biological disease."""
    assert rep.endswith('_LMdisease'), f'unexpected LMdisease rep: {rep}'
    base_rep = rep[:-len('_LMdisease')]
    config = rep
    lm_dis_id = f'{dis_id}_LM'
    collapse = TCGA_COLLAPSE.get(summ)
    n_ranked = src['tcga_counts'].get((dis_id, config, collapse)) if collapse else None
    syns_out = list(dict.fromkeys(syns + ([f'{config} | {collapse}'] if collapse else [])))

    files = []
    if n_ranked is not None:
        files.append(src['tcga_source'][(dis_id, config, collapse)])

    s7 = src['s7']
    s7d = src['s7d']
    ev_s7 = s7[(s7['cancer'] == dis_id) & (s7['config'] == config) &
               (s7['collapse'] == collapse)] if collapse else s7.iloc[:0]
    ev_s7d = s7d[(s7d['cancer'] == dis_id) & (s7d['config'] == config) &
                 (s7d['collapse'] == collapse)] if collapse else s7d.iloc[:0]
    if len(ev_s7) and len(ev_s7d):
        ev = pd.concat([ev_s7, ev_s7d], ignore_index=True).drop_duplicates(
            subset=['cancer', 'panel', 'config', 'collapse'], keep='first')
        ev_files = [f'{S7_REL}/step7_tcga_ic50_all_models.tsv',
                    f'{S7_REL}/step7d_ic50_by_cytotoxic_class.tsv']
    elif len(ev_s7):
        ev = ev_s7
        ev_files = [f'{S7_REL}/step7_tcga_ic50_all_models.tsv']
    else:
        ev = ev_s7d
        ev_files = [f'{S7_REL}/step7d_ic50_by_cytotoxic_class.tsv']

    # Check whether per-drug scores were recomputed under the 1-based rank convention.
    chk = src['lmdis_checks']
    recomputed_1based = bool(len(chk[(chk['cancer'] == dis_id) &
                                     (chk['config'] == config) &
                                     (chk['written'] == True)]))

    # The landmark-disease runs on disk (<dis_id>_LM) are single matched-cell-line runs,
    # so they can only support the matched-line summarizations.
    raw = lm_runs.get((lm_dis_id, base_rep)) if summ in ('sRGES_MBL', 'best_MBL') else None
    n_lines = len(raw['drug_runs']) if raw else None
    eff_ks = '1-based' if (recomputed_1based and n_ranked is not None) else (
        raw['ks'] if raw else '')
    notes = ''
    if raw:
        run_word = 'run' if raw['n_runs'] == 1 else 'runs'
        notes = (f'raw CS on disk ({lm_dis_id}): {raw["n_runs"]} {run_word} on '
                 f'{", ".join(raw["drug_runs"])} ({raw["ks"]} rank convention)')
        if recomputed_1based and n_ranked is not None:
            notes += '; per-drug scores and evaluation recomputed under 1-based rank convention'
        files.append(f'logs/cs_runs.tsv ({raw["n_runs"]} {run_word}, '
                     f'latest {raw["latest"]:%Y-%m-%d}, {raw["run_id"]})')

    if len(ev):
        auc_map = _lookup_t3_auc(src['t3_auc'], dis_id, config, collapse)
        parts, best, primary_auc_note, fallback_auc_note = [], None, None, None
        for _, r in _sort_tcga_panels(ev).iterrows():
            rho = float(r['spearman_r']) if pd.notna(r['spearman_r']) else None
            panel_id = str(r['panel'])
            panel = panel_id.replace(f'{dis_id}__', '').replace('__', ' ')
            auc_val, panel_role = auc_map.get(panel_id, (None, ''))
            seg = f'{panel}: n={int(r["n_drugs"])}'
            if rho is not None:
                seg += f', Spearman ρ={rho:.3f}'
            if auc_val is not None:
                seg += f', IC50 ≤ 10 µM AUC={auc_val:.3f}'
                if panel_role == 'primary' and primary_auc_note is None:
                    primary_auc_note = f'IC50 ≤ 10 µM AUC={auc_val:.3f} ({panel}, primary)'
                elif fallback_auc_note is None:
                    fallback_auc_note = f'IC50 ≤ 10 µM AUC={auc_val:.3f} ({panel})'
            parts.append(seg)
            if best is None and rho is not None:
                best = (rho, int(r['n_drugs']), panel_id)
        if dis_id == 'LIHC' and summ in ('sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL'):
            ha = src.get('huh7_audit', {'sd8_ov': 1, 'ch37_ov': 4})
            parts.append(f'HUH7: not estimable (n = {ha["sd8_ov"]} SD8 / n = {ha["ch37_ov"]} ChEMBL37 in LINCS)')
        files.extend(ev_files)
        files.append(f'{S7_REL}/step7e_lmdis_checks.tsv')
        auc_note = primary_auc_note or fallback_auc_note
        if auc_note:
            files.append(f'other_outputs/validations/{SLUG}/task3_tcga_ic50_auc_all_models.tsv')
            notes = f'{notes}; {auc_note}' if notes else auc_note
        n_eval = best[1] if best else int(ev['n_drugs'].max())
        return _cell('eval', n_ranked=n_ranked, n_evaluated=n_eval,
                     n_positives_or_ic50=n_eval, metric_name='spearman_r_vs_IC50',
                     metric_value=best[0] if best else None,
                     metric_panel=best[2] if best else '',
                     n_raw_cs_runs=raw['n_runs'] if raw else 0,
                     n_cell_lines=n_lines, ks_convention=eff_ks,
                     sub_label=f'{n_eval} IC50',
                     details='IC50 correlation & AUC — ' + ' | '.join(parts),
                     panel_lines=parts if dis_id == 'LIHC' else [],
                     synonyms=syns_out, files=files, notes=notes)

    if n_ranked is not None:
        return _cell('run_only', n_ranked=n_ranked,
                     n_raw_cs_runs=raw['n_runs'] if raw else 0,
                     n_cell_lines=n_lines, ks_convention=eff_ks,
                     sub_label='ranked only',
                     details=(f'Per-drug scores computed for {_fmt(n_ranked)} drugs; '
                              f'no IC50 correlation computed for this model.'),
                     synonyms=syns_out, files=files, notes=notes)

    if raw:
        return _cell('raw_cs', n_raw_cs_runs=raw['n_runs'], n_cell_lines=n_lines,
                     ks_convention=raw['ks'],
                     sub_label=f'{n_lines or raw["n_runs"]} line'
                               + ('s' if (n_lines or raw['n_runs']) != 1 else ''),
                     details=(f'Raw Connectivity Score runs exist ({raw["n_runs"]} runs, '
                              f'latest {raw["latest"]:%Y-%m-%d}); not collapsed into '
                              f'per-drug "{summ}" scores.'),
                     synonyms=syns_out, files=files, notes=notes)

    return _cell('not_run', details=f'Not run for {dis_id}.', synonyms=syns_out)


def _case_study_cell(dis_id, rep, summ, src, raw_idx, syns):
    """asthma_GSE152004 / ipf / als_NYGC: approved-drug benchmark."""
    if dis_id == 'als_NYGC' and summ in ('sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL'):
        an = src.get('als_neu')
        hit = an[(an['representation'] == rep) & (an['collapse'] == summ)] if (an is not None and len(an)) else pd.DataFrame()
        raw = raw_idx.get([dis_id], rep, False)
        notes = f'raw CS runs: {raw["n_runs"]} ({raw["ks"]} rank convention)' if raw else ''
        if len(hit):
            r = hit.iloc[0]
            n_rk = int(r['n_drugs_ranked'])
            n_pos = int(r['n_positives_present'])
            n_pos_tot = int(r['n_positives_total'])
            n_neg = int(r['n_clean_negatives'])
            auroc = float(r['single_pos_auroc'])
            rk_pos = int(r['riluzole_rank'])
            pct_pos = float(r['riluzole_percentile'])
            pos_name = str(r['positive_drug'])
            miss_name = str(r['missing_positive'])
            cell_name = str(r['cell_line'])
            det = (f'Single-line {cell_name} (cor=0.605): {n_rk:,} ranked, '
                   f'{n_pos}/{n_pos_tot} approved ({pos_name} rank {rk_pos} [{pct_pos:.1f}%]; '
                   f'{miss_name} absent on {cell_name}), {n_neg:,} clean negatives, '
                   f'single-positive AUROC={auroc:.3f} (descriptive, n=1 positive)')
            return _cell('eval', n_ranked=n_rk, n_evaluated=n_pos + n_neg,
                         n_positives_or_ic50=n_pos,
                         metric_name='auroc_vs_approved_drugs', metric_value=auroc,
                         metric_panel=f'als_NYGC -> {cell_name} (single-line)',
                         n_raw_cs_runs=raw['n_runs'] if raw else 0,
                         n_cell_lines=1,
                         ks_convention=raw['ks'] if raw else '1-based',
                         sub_label=f'{n_pos} pos ({cell_name})',
                         details=det, synonyms=syns,
                         files=[f'{OUT_DIR.relative_to(conf.BASE_DIR).as_posix()}/task2_als_neu_single_line.tsv'],
                         notes=notes)
        return _cell('not_run', details=f'Not run for {dis_id} {rep} | {summ}.', synonyms=syns)

    m = src['s3_metrics']
    ev = m[(m['disease'] == dis_id) & (m['representation'] == rep) &
           (m['summary'] == summ)]
    pool = src['s3_pool']
    pl = pool[(pool['disease'] == dis_id) & (pool['representation'] == rep) &
              (pool['summary'] == summ)]

    tsr_meta = src['tsr_info'].get((dis_id, rep)) if summ == 'TSR' else None
    variant_keys = (tsr_meta['keys'] if tsr_meta is not None
                    else src['cs_key_sets'].get((dis_id, rep, summ)))

    files = []
    if summ == 'TSR' and tsr_meta is not None:
        n_ranked = tsr_meta['n_ranked']
        files.append(tsr_meta['file'])
    elif (dis_id, rep, summ) in src['cs_counts']:
        n_ranked = src['cs_counts'][(dis_id, rep, summ)]
        files.append(src['cs_files'][(dis_id, rep, summ)])
    elif len(pl):
        full = pl[pl['universe'] == 'full']
        n_ranked = int(full['n_drugs_ranked'].max()) if len(full) else None
    else:
        n_ranked = None

    raw_rep = 'DEG' if rep == 'DEG__binchen_r' else rep
    raw = raw_idx.get([dis_id], raw_rep, summ == 'TSR')
    prefix = 'uses DEG raw CS runs; ' if rep == 'DEG__binchen_r' else ''
    notes = f'{prefix}raw CS runs: {raw["n_runs"]} ({raw["ks"]} rank convention)' if raw else ''
    if raw:
        files.append(f'logs/cs_runs.tsv ({_raw_summary(raw)})')

    if len(ev):
        src_files = sorted(set(ev['_source_file'].dropna().astype(str)))
        if 'step3_unified_all_models_per_disease.tsv' in src_files:
            files.append(f'other_outputs/validations/{SLUG}/step3_unified_all_models_per_disease.tsv')
            if len(src['s3_unified_sel']):
                files.append(f'other_outputs/validations/{SLUG}/step3_unified_all_models_selection.tsv')
        else:
            for sf in src_files:
                files.append(f'other_outputs/validations/{SLUG}/{sf}')
                files.append(f'other_outputs/validations/{SLUG}/'
                             + sf.replace('per_disease_metrics', 'positives_and_pool'))
        shared_univ = src['shared_keys'].get(dis_id)
        parts, metric, n_pos_full, n_eval = [], None, None, None
        univ_counts = {}
        for universe in ('full', 'shared'):
            e = ev[ev['universe'] == universe]
            if not len(e):
                continue
            e0 = e.iloc[0]
            p = pl[pl['universe'] == universe]
            if variant_keys is not None and (universe == 'full' or shared_univ is not None):
                n_u = (len(variant_keys) if universe == 'full'
                       else len(variant_keys & shared_univ))
            elif len(p):
                n_u = int(p['n_drugs_ranked'].max())
            elif universe == 'full' and n_ranked is not None:
                n_u = n_ranked
            else:
                n_u = int(e0['n_positives']) + int(e0['n_negatives'])
            univ_counts[universe] = n_u
            seg = (f'{universe} universe: {n_u:,} ranked, '
                   f'{int(e0["n_positives"])} approved, '
                   f'{int(e0["n_negatives"]):,} clean negatives, '
                   f'AUROC={float(e0["auroc"]):.3f}')
            if 'pauroc_fpr10' in e0.index and pd.notna(e0['pauroc_fpr10']):
                seg += f', pAUROC@10%={float(e0["pauroc_fpr10"]):.3f}'
            if 'auprc' in e0.index and pd.notna(e0['auprc']):
                seg += f', AUPRC={float(e0["auprc"]):.4f}'
            parts.append(seg)
            if universe == 'full' or metric is None:
                metric = float(e0['auroc'])
                n_pos_full = int(e0['n_positives'])
                n_eval = int(e0['n_positives']) + int(e0['n_negatives'])
        if 'full' in univ_counts and 'shared' in univ_counts:
            assert univ_counts['shared'] <= univ_counts['full'], (
                f'{dis_id} {rep}|{summ}: shared_n ({univ_counts["shared"]}) > '
                f'full_n ({univ_counts["full"]})'
            )
        return _cell('eval', n_ranked=n_ranked, n_evaluated=n_eval,
                     n_positives_or_ic50=n_pos_full,
                     metric_name='auroc_vs_approved_drugs', metric_value=metric,
                     metric_panel=f'{dis_id} (full universe)',
                     n_raw_cs_runs=raw['n_runs'] if raw else 0,
                     n_cell_lines=raw['n_cell_lines'] if raw else None,
                     ks_convention=raw['ks'] if raw else '',
                     sub_label=f'{n_pos_full} approved' if n_pos_full else 'evaluated',
                     details=' | '.join(parts), synonyms=syns, files=files, notes=notes)

    if n_ranked is not None and summ != 'TSR':
        return _cell('run_only', n_ranked=n_ranked,
                     n_raw_cs_runs=raw['n_runs'] if raw else 0,
                     n_cell_lines=raw['n_cell_lines'] if raw else None,
                     ks_convention=raw['ks'] if raw else '',
                     sub_label='ranked only',
                     details=(f'Per-drug scores computed for {_fmt(n_ranked)} drugs; '
                              f'not evaluated against the approved-drug benchmark.'),
                     synonyms=syns, files=files, notes=notes)

    if summ == 'TSR' and raw:
        return _cell('run_only', n_ranked=n_ranked, n_raw_cs_runs=raw['n_runs'],
                     ks_convention=raw['ks'], sub_label='ranked only',
                     details=(f'Consensus-profile Connectivity Score computed '
                              f'({_tsr_profile_clause(tsr_meta)}); '
                              f'not evaluated against the approved-drug benchmark.'),
                     synonyms=syns, files=files, notes=notes)

    if raw:
        return _cell('raw_cs', n_raw_cs_runs=raw['n_runs'],
                     n_cell_lines=raw['n_cell_lines'], ks_convention=raw['ks'],
                     sub_label=f'{raw["n_cell_lines"] or raw["n_runs"]} lines',
                     details=(f'Raw Connectivity Score runs exist ({_raw_summary(raw)}); '
                              f'they are not yet collapsed into per-drug "{summ}" scores.'),
                     synonyms=syns, files=files, notes=notes)

    return _cell('not_run', details=f'Not run for {dis_id}.', synonyms=syns)


def _stan_cell(rep, summ, src, raw_idx, syns):
    """iPSC TDP-43 ALS: consensus-profile runs on two contrasts, no benchmark yet."""
    panels = ['stan_als_tdp43_TvY', 'stan_als_tdp43_NvEV']
    raw_rep = 'DEG' if rep == 'DEG__binchen_r' else rep
    raw = raw_idx.get(panels, raw_rep, summ == 'TSR')
    if raw is None:
        return _cell('not_run', details='Not run for stan_als_tdp43.', synonyms=syns)
    contrasts = [p.replace('stan_als_tdp43_', '') for p in raw['panels']]
    notes = f'raw CS runs: {raw["n_runs"]} ({raw["ks"]} rank convention)'
    if raw['ks'] != '1-based':
        notes += '; computed before the current rank convention, pending recompute'
    if summ == 'TSR':
        tsr_entries = [src['tsr_info'][(p, raw_rep)]
                       for p in raw['panels'] if (p, raw_rep) in src['tsr_info']]
        sizes = {e['n_ranked'] for e in tsr_entries}
        assert len(sizes) <= 1, f'inconsistent stan_als_tdp43 TSR sizes for {rep}: {sizes}'
        tsr_meta = tsr_entries[0] if tsr_entries else None
        stan_n = tsr_meta['n_ranked'] if tsr_meta else None
        extra_files = [e['file'] for e in tsr_entries]
        return _cell('run_only', n_ranked=stan_n, n_raw_cs_runs=raw['n_runs'],
                     ks_convention=raw['ks'],
                     sub_label='+'.join(contrasts),
                     details=(f'Consensus-profile Connectivity Score computed '
                              f'({_tsr_profile_clause(tsr_meta)}) '
                              f'on contrasts {", ".join(contrasts)} (latest '
                              f'{raw["latest"]:%Y-%m-%d}, {raw["ks"]} rank convention); '
                              f'no drug benchmark defined for this case study yet.'),
                     synonyms=syns, notes=notes,
                     files=['logs/cs_runs.tsv', 'other_outputs/cs_runs_inventory.tsv']
                           + extra_files
                           + [f'cs_run_id: {r}' for r in raw['run_ids']])
    return _cell('raw_cs', n_raw_cs_runs=raw['n_runs'],
                 n_cell_lines=raw['n_cell_lines'], ks_convention=raw['ks'],
                 sub_label=f'{raw["n_cell_lines"] or raw["n_runs"]} runs',
                 details=(f'Raw Connectivity Score runs exist on contrasts '
                          f'{", ".join(contrasts)}; not collapsed into per-drug '
                          f'"{summ}" scores.'),
                 synonyms=syns, notes=notes, files=['logs/cs_runs.tsv'])


def _registry_only_cell(dis_id, rep, summ, src, other_runs, syns):
    """A disease with no per-drug or benchmark table yet: resolved from the registry."""
    raw_rep = 'DEG' if rep == 'DEG__binchen_r' else rep
    hit = other_runs.get((dis_id, raw_rep, summ == 'TSR'))
    if hit is None:
        return _cell('not_run',
                     details=f'No Connectivity Score runs recorded for {dis_id}.',
                     synonyms=syns)
    prefix = 'uses DEG raw CS runs; ' if rep == 'DEG__binchen_r' else ''
    notes = f'{prefix}raw CS runs: {hit["n_runs"]} ({hit["ks"]} rank convention)'
    if summ == 'TSR':
        tsr_meta = src['tsr_info'].get((dis_id, raw_rep))
        n_tsr = tsr_meta['n_ranked'] if tsr_meta else None
        return _cell('run_only', n_ranked=n_tsr, n_raw_cs_runs=hit['n_runs'],
                     ks_convention=hit['ks'], sub_label='ranked only',
                     details=(f'Consensus-profile Connectivity Score recorded for {dis_id} '
                              f'({_tsr_profile_clause(tsr_meta)}, latest '
                              f'{hit["latest"]:%Y-%m-%d}); not evaluated yet.'),
                     synonyms=syns, notes=notes,
                     files=['logs/cs_runs.tsv', f'cs_run_id: {hit["run_id"]}'])
    n_lines = hit['n_cell_lines']
    return _cell('raw_cs', n_raw_cs_runs=hit['n_runs'], n_cell_lines=n_lines,
                 ks_convention=hit['ks'],
                 sub_label=f'{n_lines} lines' if n_lines else f'{hit["n_runs"]} runs',
                 details=(f'Raw Connectivity Score runs recorded for {dis_id} '
                          f'({hit["n_runs"]} runs, latest {hit["latest"]:%Y-%m-%d}); '
                          f'not collapsed into per-drug "{summ}" scores.'),
                 synonyms=syns, notes=notes,
                 files=['logs/cs_runs.tsv', f'cs_run_id: {hit["run_id"]}'])


# ---------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------

TSV_COLUMNS = ['model_id', 'representation', 'summarization', 'is_lmdis',
               'disease', 'status', 'is_run', 'is_evaluated', 'n_drugs_ranked',
               'n_drugs_evaluated', 'n_positives_or_ic50', 'metric_name',
               'metric_value', 'metric_panel', 'n_raw_cs_runs', 'n_cell_lines',
               'ks_convention', 'synonyms', 'source_files', 'notes']


def to_table(data):
    records = []
    for r in data['rows']:
        for d in data['diseases']:
            c = r['cells'][d['id']]
            records.append({
                'model_id': r['id'], 'representation': r['rep'],
                'summarization': r['summary'],
                'is_lmdis': bool(r['is_lmdis']),
                'disease': d['id'],
                'status': c['status'],
                'is_run': c['status'] in ('eval', 'run_only'),
                'is_evaluated': c['status'] == 'eval',
                'n_drugs_ranked': c['n_ranked'],
                'n_drugs_evaluated': c['n_evaluated'],
                'n_positives_or_ic50': c['n_positives_or_ic50'],
                'metric_name': c['metric_name'],
                'metric_value': c['metric_value'],
                'metric_panel': c['metric_panel'],
                'n_raw_cs_runs': c['n_raw_cs_runs'],
                'n_cell_lines': c['n_cell_lines'],
                'ks_convention': c['ks_convention'],
                'synonyms': ';'.join(c['synonyms']),
                'source_files': ';'.join(c['files']),
                'notes': c['notes'],
            })
    return pd.DataFrame(records, columns=TSV_COLUMNS)


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>NetCoS — model x disease coverage matrix</title>
<style>
  :root {
    --navy: #142238; --blue: #1f4e9c; --bg: #f6f8fb; --card: #ffffff;
    --border: #d8e0eb; --text: #1b2430; --muted: #5a677a;
    --ev-bg: #e7f6ee; --ev-fg: #126b46; --ev-bd: #b7e4cc;
    --ro-bg: #e8f0fd; --ro-fg: #1f4e9c; --ro-bd: #bcd3f6;
    --raw-bg: #fef5e1; --raw-fg: #9a5b00; --raw-bd: #f5d896;
    --no-bg: #fdeeee; --no-fg: #b42318; --no-bd: #f6c8c6;
    --na-bg: #f2f4f7; --na-fg: #8c96a6;
  }
  * { box-sizing: border-box; }
  body { margin: 0; padding: 18px 22px 44px; background: var(--bg); color: var(--text);
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; }
  header { background: var(--navy); color: #fff; padding: 16px 22px; border-radius: 10px;
    margin-bottom: 14px; display: flex; justify-content: space-between; align-items: center;
    flex-wrap: wrap; gap: 12px; }
  header h1 { margin: 0; font-size: 20px; font-weight: 700; }
  header p { margin: 4px 0 0; font-size: 12.5px; color: #c7d6ec; }
  .stats { display: flex; gap: 8px; flex-wrap: wrap; }
  .pill { padding: 5px 10px; border-radius: 999px; font-size: 12px; font-weight: 600;
    background: rgba(255,255,255,0.12); color: #fff; border: 1px solid rgba(255,255,255,0.2); }
  .pill.ev { background: #166534; } .pill.ro { background: #1e3a8a; }
  .pill.raw { background: #92400e; } .pill.no { background: #991b1b; }
  .controls { background: var(--card); border: 1px solid var(--border); border-radius: 9px;
    padding: 11px 14px; margin-bottom: 14px; display: flex; flex-wrap: wrap; gap: 12px; align-items: center; }
  .controls label { font-size: 12px; font-weight: 600; color: var(--muted);
    display: flex; align-items: center; gap: 6px; }
  select, input[type="text"] { padding: 5px 8px; border: 1px solid var(--border);
    border-radius: 6px; font-size: 12.5px; color: var(--text); background: #fff; }
  .legend { margin-left: auto; display: flex; gap: 12px; flex-wrap: wrap; font-size: 12px; align-items: center; }
  .lg-item { display: inline-flex; align-items: center; gap: 5px; }
  .lg-dot { width: 18px; height: 18px; border-radius: 4px; display: inline-flex;
    align-items: center; justify-content: center; font-weight: 700; font-size: 11px; }
  .table-wrap { background: var(--card); border: 1px solid var(--border); border-radius: 9px;
    overflow: auto; max-height: calc(100vh - 200px); box-shadow: 0 2px 8px rgba(20,34,56,0.05); }
  table { border-collapse: separate; border-spacing: 0; width: 100%; font-size: 12px; }
  thead th { position: sticky; top: 0; z-index: 5; background: #eef3fa; color: var(--navy);
    font-weight: 700; border-bottom: 1px solid var(--border); border-right: 1px solid #e3e8f0;
    padding: 7px 6px; text-align: center; white-space: nowrap; }
  thead tr.grp-row th { top: 0; background: var(--navy); color: #fff; font-size: 11px;
    letter-spacing: 0.3px; padding: 5px 6px; border-right: 1px solid #2c4166; }
  thead tr.col-row th { top: 26px; cursor: pointer; }
  thead tr.col-row th:hover { background: #dce7f7; }
  th.sticky-col, td.sticky-col { position: sticky; left: 0; z-index: 4; text-align: left;
    min-width: 255px; max-width: 290px; background: #fff; border-right: 2px solid #cbd5e1; }
  thead tr.grp-row th.sticky-col { z-index: 7; background: var(--navy); }
  thead tr.col-row th.sticky-col { z-index: 7; background: #eef3fa; }
  tbody tr:hover td.sticky-col { background: #f1f6fd; }
  td.sticky-col { padding: 6px 10px; font-weight: 600; cursor: help; }
  .fam-badge { display: inline-block; font-size: 9.5px; font-weight: 700; padding: 1px 5px;
    border-radius: 4px; margin-right: 6px; vertical-align: middle; }
  .fam-MITHrIL { background: #e6effc; color: #1f4e9c; }
  .fam-DEG { background: #fdecec; color: #b03a2e; }
  .fam-REF { background: #e8f5e9; color: #1b5e20; }
  td.cell { text-align: center; padding: 5px 5px; border-bottom: 1px solid #edf1f7;
    border-right: 1px solid #edf1f7; min-width: 88px; cursor: pointer; transition: filter 0.1s; }
  td.cell:hover { filter: brightness(0.95); outline: 2px solid var(--blue); outline-offset: -2px; }
  td.st-eval { background: var(--ev-bg); color: var(--ev-fg); }
  td.st-run_only { background: var(--ro-bg); color: var(--ro-fg); }
  td.st-raw_cs { background: var(--raw-bg); color: var(--raw-fg); }
  td.st-not_run { background: var(--no-bg); color: var(--no-fg); }
  td.st-na { background: var(--na-bg); color: var(--na-fg); }
  .c-main { font-weight: 700; font-size: 12px; line-height: 1.15; }
  .c-sub { font-size: 10px; opacity: 0.88; margin-top: 2px; white-space: nowrap; }
  tr.rep-sep td { border-top: 2px solid #cbd5e1; }
  #tooltip { position: fixed; display: none; z-index: 9999; pointer-events: none;
    max-width: 460px; background: #142238; color: #f8fafc; border: 1px solid #334e78;
    border-radius: 8px; padding: 10px 13px; box-shadow: 0 10px 28px rgba(10,20,38,0.35);
    font-size: 12px; line-height: 1.45; }
  #tooltip .tt-title { font-weight: 700; font-size: 13px; color: #93c5fd; margin-bottom: 5px; }
  #tooltip .tt-sec { margin-top: 6px; padding-top: 5px; border-top: 1px solid rgba(255,255,255,0.14); }
  #tooltip .tt-lbl { font-weight: 700; color: #cbd5e1; font-size: 11px;
    text-transform: uppercase; letter-spacing: 0.3px; }
  #tooltip code { background: rgba(255,255,255,0.12); padding: 1px 4px; border-radius: 3px;
    font-size: 11px; color: #fef08a; word-break: break-all; }
</style>
</head>
<body>
<header>
  <div>
    <h1>NetCoS — model x disease coverage matrix</h1>
    <p id="subtitle"></p>
  </div>
  <div class="stats" id="stats"></div>
</header>

<div class="controls">
  <label>Family: <select id="f-family"><option value="ALL"></option></select></label>
  <label>Representation: <select id="f-rep"><option value="ALL">All</option></select></label>
  <label>Summarization: <select id="f-summ"><option value="ALL">All</option></select></label>
  <label>Row filter:
    <select id="f-mode">
      <option value="ALL"></option>
      <option value="HAS_EVAL">At least one evaluated</option>
      <option value="HAS_GAP">Has gaps (not run or raw CS only)</option>
      <option value="ONLY_UNRUN">Never run anywhere</option>
    </select>
  </label>
  <label>Search: <input type="text" id="f-search" placeholder="e.g. mith_pw_filt, TSR, best" /></label>
  <label><input type="checkbox" id="chk-lmdis"> Include LMdisease</label>
  <div class="legend">
    <span class="lg-item"><span class="lg-dot" style="background:var(--ev-bg);color:var(--ev-fg);border:1px solid var(--ev-bd)">&#10003;</span> Evaluated</span>
    <span class="lg-item"><span class="lg-dot" style="background:var(--ro-bg);color:var(--ro-fg);border:1px solid var(--ro-bd)">&#9679;</span> Ranked only</span>
    <span class="lg-item"><span class="lg-dot" style="background:var(--raw-bg);color:var(--raw-fg);border:1px solid var(--raw-bd)">&#9680;</span> Raw CS only</span>
    <span class="lg-item"><span class="lg-dot" style="background:var(--no-bg);color:var(--no-fg);border:1px solid var(--no-bd)">&#10007;</span> Not run</span>
    <span class="lg-item"><span class="lg-dot" style="background:var(--na-bg);color:var(--na-fg)">&mdash;</span> Not applicable</span>
  </div>
</div>

<div class="table-wrap"><table id="matrix"></table></div>
<div id="tooltip"></div>

<script>
const DATA = __DATA_JSON__;

const summs = [...new Set(DATA.rows.map(r => r.summary))];
summs.forEach(v => { const o = document.createElement('option'); o.value = v; o.textContent = v;
  document.getElementById('f-summ').appendChild(o); });

function activeRows() {
  const incLmdis = document.getElementById('chk-lmdis').checked;
  return DATA.rows.filter(r => incLmdis || !r.is_lmdis);
}

function syncFilterOptions() {
  const base = activeRows();
  const famSel = document.getElementById('f-family');
  const prevFam = famSel.value;
  const families = [...new Set(base.map(r => r.family))];
  famSel.innerHTML = '';
  const allFam = document.createElement('option');
  allFam.value = 'ALL';
  allFam.textContent = `All (${base.length} models)`;
  famSel.appendChild(allFam);
  families.forEach(v => {
    const o = document.createElement('option');
    o.value = v;
    o.textContent = `${v} (${base.filter(r => r.family === v).length})`;
    famSel.appendChild(o);
  });
  famSel.value = families.includes(prevFam) ? prevFam : 'ALL';

  const repSel = document.getElementById('f-rep');
  const prevRep = repSel.value;
  const reps = [...new Set(base.map(r => r.rep))];
  repSel.innerHTML = '';
  const allRep = document.createElement('option');
  allRep.value = 'ALL';
  allRep.textContent = 'All';
  repSel.appendChild(allRep);
  reps.forEach(v => {
    const o = document.createElement('option');
    o.value = v;
    o.textContent = v;
    repSel.appendChild(o);
  });
  repSel.value = reps.includes(prevRep) ? prevRep : 'ALL';

  document.querySelector('#f-mode option[value="ALL"]').textContent = `Show all ${base.length} models`;
}

let sortCol = null, sortDir = -1;
const tt = document.getElementById('tooltip');
function showTT(html, ev) { tt.innerHTML = html; tt.style.display = 'block'; moveTT(ev); }
function moveTT(ev) {
  const pad = 14; let x = ev.clientX + pad, y = ev.clientY + pad;
  const r = tt.getBoundingClientRect();
  if (x + r.width > window.innerWidth - 10) x = ev.clientX - r.width - pad;
  if (y + r.height > window.innerHeight - 10) y = ev.clientY - r.height - pad;
  tt.style.left = Math.max(8, x) + 'px'; tt.style.top = Math.max(8, y) + 'px';
}
function hideTT() { tt.style.display = 'none'; }
function escHtml(s) {
  return String(s ?? '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;')
    .replace(/'/g, '&#39;');
}
function escAttr(s) { return escHtml(s); }
function safeCls(s) { return String(s ?? '').replace(/[^A-Za-z0-9_-]/g, ''); }
function fmtNum(n) { return n == null ? '' : Number(n).toLocaleString('en-US'); }

const statusRank = { eval: 4, run_only: 3, raw_cs: 2, not_run: 1, na: 0 };
const glyph = { eval: '✓', run_only: '●', raw_cs: '◐', not_run: '✗', na: '—' };
const stLabel = { eval: '✓ Rankings and benchmark metric computed',
  run_only: '● Per-drug rankings computed, not yet evaluated',
  raw_cs: '◐ Raw CS runs only, not collapsed to per-drug scores',
  not_run: '✗ Not run', na: '— Not applicable' };

function render() {
  const incLmdis = document.getElementById('chk-lmdis').checked;
  const baseRows = activeRows();
  const fam = document.getElementById('f-family').value;
  const rep = document.getElementById('f-rep').value;
  const summ = document.getElementById('f-summ').value;
  const mode = document.getElementById('f-mode').value;
  const q = document.getElementById('f-search').value.trim().toLowerCase();

  let rows = baseRows.filter(r => {
    if (fam !== 'ALL' && r.family !== fam) return false;
    if (rep !== 'ALL' && r.rep !== rep) return false;
    if (summ !== 'ALL' && r.summary !== summ) return false;
    const sts = Object.values(r.cells).map(c => c.status);
    if (mode === 'HAS_EVAL' && !sts.includes('eval')) return false;
    if (mode === 'HAS_GAP' && !(sts.includes('not_run') || sts.includes('raw_cs'))) return false;
    if (mode === 'ONLY_UNRUN' && (sts.includes('eval') || sts.includes('run_only') || sts.includes('raw_cs') || !sts.includes('not_run'))) return false;
    if (q) {
      const hay = (r.label + ' ' + r.rep_desc + ' ' + r.summ_desc + ' ' + r.synonyms.join(' ')).toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });

  const visCounts = { eval: 0, run_only: 0, raw_cs: 0, not_run: 0, na: 0 };
  rows.forEach(r => {
    DATA.diseases.forEach(d => { visCounts[r.cells[d.id].status]++; });
  });
  const totalCells = rows.length * DATA.diseases.length;
  document.getElementById('subtitle').textContent =
    `Generated ${DATA.generated_at} from the live tables and registries • ${rows.length} models × ${DATA.diseases.length} diseases (${fmtNum(totalCells)} cells${incLmdis ? ', incl. LMdisease' : ''}) • hover a row or cell for definitions, counts and file paths`;
  document.getElementById('stats').innerHTML = `
    <span class="pill">${rows.length} models · ${fmtNum(totalCells)} cells</span>
    <span class="pill ev">&#10003; Evaluated: ${visCounts.eval}</span>
    <span class="pill ro">&#9679; Ranked only: ${visCounts.run_only}</span>
    <span class="pill raw">&#9680; Raw CS only: ${visCounts.raw_cs}</span>
    <span class="pill no">&#10007; Not run: ${visCounts.not_run}</span>
    <span class="pill">&mdash; Not applicable: ${visCounts.na}</span>
  `;

  if (sortCol) {
    rows = [...rows].sort((a, b) => {
      const ca = a.cells[sortCol], cb = b.cells[sortCol];
      const da = statusRank[ca.status] - statusRank[cb.status];
      if (da !== 0) return da * sortDir;
      return ((ca.n_ranked || 0) - (cb.n_ranked || 0)) * sortDir;
    });
  }

  const groups = [];
  DATA.diseases.forEach(d => {
    if (!groups.length || groups[groups.length - 1].name !== d.group) groups.push({ name: d.group, count: 1 });
    else groups[groups.length - 1].count++;
  });

  const tbl = document.getElementById('matrix');
  let html = '<thead><tr class="grp-row"><th class="sticky-col">Model (representation | summarization)</th>';
  groups.forEach(g => { html += `<th colspan="${g.count}">${escHtml(g.name)}</th>`; });
  html += '</tr><tr class="col-row"><th class="sticky-col" data-sort="__RESET__">Showing ' + rows.length + ' / ' + baseRows.length + ' models (click to reset sort)</th>';
  DATA.diseases.forEach(d => {
    const arrow = sortCol === d.id ? (sortDir < 0 ? ' ▼' : ' ▲') : '';
    html += `<th data-sort="${escAttr(d.id)}" data-dis="${escAttr(d.id)}">${escHtml(d.short)}${arrow}</th>`;
  });
  html += '</tr></thead><tbody>';

  let prevRep = null;
  rows.forEach((r, idx) => {
    const sep = (!sortCol && prevRep && prevRep !== r.rep) ? ' rep-sep' : '';
    prevRep = r.rep;
    html += `<tr class="${sep}" data-row="${idx}">`;
    html += `<td class="sticky-col" data-row-idx="${idx}"><span class="fam-badge fam-${safeCls(r.family)}">${escHtml(r.family)}</span>${escHtml(r.label)}</td>`;
    DATA.diseases.forEach(d => {
      const c = r.cells[d.id];
      const mainTxt = glyph[c.status] + (c.n_ranked != null && c.status !== 'na' ? ' ' + fmtNum(c.n_ranked) : '');
      const subTxt = c.sub_label || '';
      html += `<td class="cell st-${safeCls(c.status)}" data-row-idx="${idx}" data-dis="${escAttr(d.id)}"><div class="c-main">${escHtml(mainTxt)}</div>${subTxt ? `<div class="c-sub">${escHtml(subTxt)}</div>` : ''}</td>`;
    });
    html += '</tr>';
  });
  html += '</tbody>';
  tbl.innerHTML = html;

  tbl.querySelectorAll('thead tr.col-row th').forEach(th => {
    th.onclick = () => {
      const col = th.dataset.sort;
      if (col === '__RESET__') sortCol = null;
      else if (sortCol === col) sortDir *= -1;
      else { sortCol = col; sortDir = -1; }
      render();
    };
    if (th.dataset.dis) {
      const d = DATA.diseases.find(x => x.id === th.dataset.dis);
      th.onmouseenter = ev => showTT(`
        <div class="tt-title">${escHtml(d.short)} (${escHtml(d.id)})</div>
        <div>${escHtml(d.desc)}</div>
        <div class="tt-sec"><span class="tt-lbl">Synonyms:</span> ${d.synonyms.map(s => `<code>${escHtml(s)}</code>`).join(' ')}</div>`, ev);
      th.onmousemove = moveTT; th.onmouseleave = hideTT;
    }
  });

  tbl.querySelectorAll('td.sticky-col').forEach(td => {
    const r = rows[Number(td.dataset.rowIdx)];
    td.onmouseenter = ev => showTT(`
      <div class="tt-title">${escHtml(r.label)}</div>
      <div><span class="tt-lbl">Representation (${escHtml(r.rep)}):</span> ${escHtml(r.rep_desc)}</div>
      <div class="tt-sec"><span class="tt-lbl">Summarization (${escHtml(r.summary)}):</span> ${escHtml(r.summ_desc)}</div>
      <div class="tt-sec"><span class="tt-lbl">Synonyms in the data:</span> ${r.synonyms.map(s => `<code>${escHtml(s)}</code>`).join(' ')}</div>`, ev);
    td.onmousemove = moveTT; td.onmouseleave = hideTT;
  });

  tbl.querySelectorAll('td.cell').forEach(td => {
    const r = rows[Number(td.dataset.rowIdx)];
    const d = DATA.diseases.find(x => x.id === td.dataset.dis);
    const c = r.cells[d.id];
    const panelSuffix = c.metric_panel ? ` [${escHtml(c.metric_panel)}]` : '';
    const metric = c.metric_value == null ? '' :
      `<div><span class="tt-lbl">${escHtml(c.metric_name)}:</span> ${Number(c.metric_value).toFixed(3)}` +
      (c.n_evaluated != null ? ` on ${fmtNum(c.n_evaluated)} drugs` : '') + `${panelSuffix}</div>`;
    const detailsHtml = (c.panel_lines && c.panel_lines.length)
      ? `<div class="tt-sec"><span class="tt-lbl">All evaluated ${escHtml(d.short)} IC50 panels:</span><br/>${c.panel_lines.map(l => `&bull; ${escHtml(l)}`).join('<br/>')}</div>`
      : `<div class="tt-sec">${escHtml(c.details)}</div>`;
    td.onmouseenter = ev => showTT(`
      <div class="tt-title">${escHtml(r.label)} &nbsp;×&nbsp; ${escHtml(d.short)}</div>
      <div><strong>Status:</strong> ${escHtml(stLabel[c.status])}${c.n_ranked != null && c.status !== 'na' ? ` &nbsp;|&nbsp; <strong>Ranked drugs:</strong> ${fmtNum(c.n_ranked)}` : ''}</div>
      ${metric}
      ${detailsHtml}
      ${c.notes ? `<div class="tt-sec"><span class="tt-lbl">Runs:</span> ${escHtml(c.notes)}</div>` : ''}
      <div class="tt-sec"><span class="tt-lbl">Synonyms in the data:</span><br/>${c.synonyms.map(s => `<code>${escHtml(s)}</code>`).join(' ')}</div>
      ${c.files.length ? `<div class="tt-sec"><span class="tt-lbl">Where to find it:</span><br/>${c.files.map(f => `<code>${escHtml(f)}</code>`).join('<br/>')}</div>` : ''}`, ev);
    td.onmousemove = moveTT; td.onmouseleave = hideTT;
  });
}

document.getElementById('chk-lmdis').onchange = () => { syncFilterOptions(); render(); };
['f-family', 'f-rep', 'f-summ', 'f-mode'].forEach(id => document.getElementById(id).onchange = render);
document.getElementById('f-search').oninput = render;
syncFilterOptions();
render();
</script>
</body>
</html>
"""


def main():
    data = build_matrix()
    table = to_table(data)

    n_cells = len(data['rows']) * len(data['diseases'])
    assert len(table) == n_cells, f'{len(table)} TSV rows for {n_cells} cells'
    assert table['status'].isin(STATUSES).all(), 'unknown status in the table'
    assert int(table['status'].value_counts().reindex(STATUSES).fillna(0).sum()) == n_cells
    for status, n in data['counts'].items():
        assert int((table['status'] == status).sum()) == n, f'count mismatch for {status}'
    assert table[table['is_evaluated']]['metric_value'].notna().all(), \
        'an evaluated cell has no metric value'
    assert (table[table['is_evaluated']]['metric_panel'].astype(str).str.len() > 0).all(), \
        'an evaluated cell has no metric_panel'
    # LIHC all-line / TSR / published cells must use primary panel LIHC__HUH7__ChEMBL37.
    lihc_primary_rows = table[
        (table['disease'] == 'LIHC') & (table['is_evaluated'])
        & (~table['summarization'].isin(['sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL']))
    ]
    assert (lihc_primary_rows['metric_panel'] == 'LIHC__HUH7__ChEMBL37').all(), \
        'LIHC non-single-line evaluated cells must use primary panel LIHC__HUH7__ChEMBL37'
    assert table[table['is_run']]['n_drugs_ranked'].notna().all(), \
        'a run cell has no ranked-drug count'
    assert table[table['status'] == 'na']['n_drugs_ranked'].isna().all(), \
        'a not-applicable cell carries a ranked-drug count'
    assert table[table['status'] == 'raw_cs']['n_drugs_ranked'].isna().all(), \
        'a raw_cs cell carries a ranked-drug count'

    # Verify TSV matches HTML JSON payload cell-by-cell across the entire matrix.
    tsv_idx = table.set_index(['model_id', 'disease'])
    n_mismatches = 0
    for r in data['rows']:
        for d in data['diseases']:
            c = r['cells'][d['id']]
            row = tsv_idx.loc[(r['id'], d['id'])]
            mv_ok = (pd.isna(row['metric_value']) and c['metric_value'] is None) or (
                pd.notna(row['metric_value']) and c['metric_value'] is not None
                and abs(float(row['metric_value']) - float(c['metric_value'])) <= 1e-12
            )
            nr_ok = (pd.isna(row['n_drugs_ranked']) and c['n_ranked'] is None) or (
                pd.notna(row['n_drugs_ranked']) and c['n_ranked'] is not None
                and int(row['n_drugs_ranked']) == int(c['n_ranked'])
            )
            ne_ok = (pd.isna(row['n_drugs_evaluated']) and c['n_evaluated'] is None) or (
                pd.notna(row['n_drugs_evaluated']) and c['n_evaluated'] is not None
                and int(row['n_drugs_evaluated']) == int(c['n_evaluated'])
            )
            if not (bool(row['is_lmdis']) == bool(r['is_lmdis'])
                    and str(row['status']) == c['status']
                    and str(row['metric_panel']) == c['metric_panel']
                    and mv_ok and nr_ok and ne_ok):
                n_mismatches += 1
    assert n_mismatches == 0, f'{n_mismatches} TSV-vs-HTML cell mismatches'

    # Verify shared_n <= full_n on every evaluated multi-line/TSR case-study cell, plus DEG_sig vs DEG parity.
    for r in data['rows']:
        for slug in CASE_STUDY_SLUGS:
            c = r['cells'][slug]
            if c['status'] != 'eval':
                continue
            if r['id'].split('|', 1)[1] in ('sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL'):
                assert slug == 'als_NYGC', f'unexpected single-line eval on {slug} {r["id"]}'
                assert c['n_ranked'] == 676 and c['n_positives_or_ic50'] == 1, (
                    f'unexpected als_NYGC single-line counts for {r["id"]}'
                )
                continue
            m_f = re.search(r'full universe: ([\d,]+) ranked', c['details'])
            m_s = re.search(r'shared universe: ([\d,]+) ranked', c['details'])
            assert m_f and m_s, f'missing universe counts in {slug} {r["id"]}'
            fn = int(m_f.group(1).replace(',', ''))
            sn = int(m_s.group(1).replace(',', ''))
            assert sn <= fn, f'{slug} {r["id"]}: shared_n ({sn}) > full_n ({fn})'

    # All 18 als_NYGC single-line NEU cells (6 core reps x 3 MBL collapses) must be eval.
    als_mbl = table[(table['disease'] == 'als_NYGC')
                    & (table['representation'].isin(['DEG', 'mith', 'mith_LM', 'mith_pw', 'mith_pw_filt', 'mith_sig']))
                    & (table['summarization'].isin(['sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL']))]
    assert len(als_mbl) == 18 and (als_mbl['status'] == 'eval').all(), \
        'all 18 als_NYGC single-line NEU cells must be eval'

    by_id = {r['id']: r for r in data['rows']}
    for summ in ('wsRGES', 'sRGES', 'topline_wsRGES', 'topline_sRGES', 'best_all', 'TSR'):
        for slug in CASE_STUDY_SLUGS:
            c_sig = by_id[f'DEG_sig|{summ}']['cells'][slug]
            c_deg = by_id[f'DEG|{summ}']['cells'][slug]
            assert c_sig['n_ranked'] == c_deg['n_ranked'], (
                f'{slug} {summ}: DEG_sig n_ranked={c_sig["n_ranked"]} != DEG {c_deg["n_ranked"]}'
            )
            m_sig_s = re.search(r'shared universe: ([\d,]+) ranked', c_sig['details'])
            m_deg_s = re.search(r'shared universe: ([\d,]+) ranked', c_deg['details'])
            assert m_sig_s and m_deg_s, f'missing shared counts in {slug} {summ}'
            sn = int(m_sig_s.group(1).replace(',', ''))
            deg_sn = int(m_deg_s.group(1).replace(',', ''))
            assert sn == deg_sn, f'{slug} {summ}: DEG_sig shared_n ({sn}) != DEG ({deg_sn})'

    # Structural and domain invariants.
    assert not table['disease'].str.endswith('_LM').any(), \
        'diseases must be biological diseases/subtypes, never *_LM columns'
    assert not (table['is_lmdis'] & table['representation'].str.startswith('DEG')).any(), \
        'DEG landmark-disease variants must not appear as distinct representations'
    pub_active = table[(table['representation'] == 'BinChen2017_published')
                       & (table['status'] != 'na')]
    assert set(pub_active['summarization']) == {'wsRGES_chen2017w'}, \
        'BinChen2017_published must map exclusively to wsRGES_chen2017w'
    assert pub_active['source_files'].str.contains('lincs_cancer_sRGES.csv').all(), \
        'BinChen2017_published must cite lincs_cancer_sRGES.csv'
    cancer_ids = [d[0] for d in DISEASES if d[3]]
    assert (table[(table['representation'] == 'DEG_sig')
                  & (table['disease'].isin(cancer_ids))]
            ['status'] == 'na').all(), \
        'DEG_sig on TCGA cancer panels must be na (identical to pre-filtered DEG)'
    deg_sig_cs = table[(table['representation'] == 'DEG_sig')
                       & (table['disease'].isin(CASE_STUDY_SLUGS))
                       & (table['summarization'].isin(['wsRGES', 'sRGES',
                                                       'topline_wsRGES', 'topline_sRGES',
                                                       'best_all', 'TSR']))]
    assert len(deg_sig_cs) == len(CASE_STUDY_SLUGS) * 6 and (deg_sig_cs['status'] == 'eval').all(), \
        'all DEG_sig core case-study cells across the 6 collapses must be eval'
    assert (table[(table['representation'] == 'DEG_LM')
                  & (table['summarization'] != 'TSR')]['status'] == 'na').all(), \
        'DEG_LM on per-instance summarizations must be na'
    stan_tsr = table[(table['disease'] == 'stan_als_tdp43')
                     & (table['summarization'] == 'TSR')
                     & (table['status'] != 'not_run') & (table['status'] != 'na')]
    assert (stan_tsr['status'] == 'run_only').all(), \
        'stan_als_tdp43 TSR cells must be run_only (un-evaluated)'
    assert (stan_tsr['ks_convention'] == '0-based').all(), \
        'stan_als_tdp43 TSR cells must retain the 0-based rank-convention flag'

    # Core 7 diseases on standard (non-LMdisease) models must have zero remaining gaps.
    core7_std = table[(~table['is_lmdis']) & (table['disease'].isin(CORE_7_DISEASES))]
    for gap_status in ('run_only', 'raw_cs', 'not_run'):
        n_gap = int((core7_std['status'] == gap_status).sum())
        assert n_gap == 0, f'core 7 standard models have {n_gap} {gap_status} cells'

    # All *_LMdisease matched-line (sRGES_MBL, best_MBL) cells on BRCA, LIHC, COAD must be eval (1-based).
    lmdis_reps = [r[0] for r in REPS if r[2]]
    lmdis_cancers = ('BRCA', 'LIHC', 'COAD')
    lmdis_summs = ('sRGES_MBL', 'best_MBL')
    lmdis_target = table[(table['representation'].isin(lmdis_reps))
                         & (table['disease'].isin(lmdis_cancers))
                         & (table['summarization'].isin(lmdis_summs))]
    n_expected_lmdis = len(lmdis_reps) * len(lmdis_cancers) * len(lmdis_summs)
    assert len(lmdis_target) == n_expected_lmdis, \
        f'expected {n_expected_lmdis} LMdisease target cells, got {len(lmdis_target)}'
    assert (lmdis_target['status'] == 'eval').all(), \
        'all *_LMdisease (BRCA, LIHC, COAD) x (sRGES_MBL, best_MBL) cells must be eval'
    assert (lmdis_target['ks_convention'] == '1-based').all(), \
        'recomputed landmark-disease evaluated cells must report 1-based rank convention'

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_tsv = OUT_DIR / 'netcos_all_models_coverage_matrix.tsv'
    out_html = OUT_DIR / 'netcos_all_models_coverage_matrix.html'
    table.to_csv(out_tsv, sep='\t', index=False)
    safe_json = json.dumps(data, ensure_ascii=False).replace('</', r'<\/')
    html = HTML_TEMPLATE.replace('__DATA_JSON__', safe_json)
    out_html.write_text(html, encoding='utf-8')
    written = [out_tsv, out_html]
    if MIRROR_DIR.exists():
        mirror = MIRROR_DIR / out_html.name
        mirror.write_text(html, encoding='utf-8')
        written.append(mirror)

    rec = data['reconciliation']
    std_table = table[~table['is_lmdis']]
    n_std_models = int(sum(1 for r in data['rows'] if not r['is_lmdis']))
    n_lmdis_models = int(sum(1 for r in data['rows'] if r['is_lmdis']))
    print(f'Models: {len(data["rows"])} ({n_std_models} standard + {n_lmdis_models} LMdisease) | '
          f'Diseases: {len(data["diseases"])} | Cells: {n_cells}')
    print('All-models counts: ' + ', '.join(f'{s}={data["counts"][s]}' for s in STATUSES))
    print('Default view (non-LMdisease, '
          f'{len(std_table)} cells): '
          + ', '.join(f'{s}={int((std_table["status"] == s).sum())}' for s in STATUSES))
    print(f'Core {len(CORE_7_DISEASES)} diseases (non-LMdisease, {len(core7_std)} cells): '
          + ', '.join(f'{s}={int((core7_std["status"] == s).sum())}' for s in STATUSES))
    print(f'LMdisease evaluated target cells: {int((lmdis_target["status"] == "eval").sum())}'
          f'/{n_expected_lmdis}')
    print(f'Run registry reconciliation: {rec["claimed_runs"]}/{rec["inventory_runs"]} '
          f'current runs accounted for, {rec["unaccounted_run_groups"]} unaccounted groups')
    for p in written:
        print(f'Wrote {p} ({p.stat().st_size:,} bytes)')


if __name__ == '__main__':
    main()

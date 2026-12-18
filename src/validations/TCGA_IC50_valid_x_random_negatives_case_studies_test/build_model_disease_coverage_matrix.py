"""
Build an updateable, self-contained HTML snapshot of ALL NetCoS models (rows)
across ALL diseases (columns):
  other_outputs/TCGA_IC50_valid_x_random_negatives_case_studies_test/netcos_all_models_coverage_matrix.html

Scans live repo tables and logs so re-running this script refreshes every
status (green check / amber raw-CS-only / red X / N/A), drug count, labelled
drug count, synonym list, and file location.

Usage:
    python src/validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/build_model_disease_coverage_matrix.py
"""

import json
import math
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
OOUT = REPO_ROOT / 'other_outputs'
LOGS_DIR = REPO_ROOT / 'logs'
S7_DIR = OOUT / 'binchen2017_validation'
S3_DIR = OOUT / 'validations' / 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
CS_DIR = OOUT / 'case_studies'
OUT_HTML = OOUT / 'TCGA_IC50_valid_x_random_negatives_case_studies_test' / 'netcos_all_models_coverage_matrix.html'


# ---------------------------------------------------------------------------
# Metadata: representations, summaries, diseases, descriptions & synonyms
# ---------------------------------------------------------------------------

REPS = [
    ('BinChen2017_published', 'REF',
     'Published Bin Chen et al. (2017, Nat. Comms.) sRGES scores loaded verbatim from lincs_cancer_sRGES.csv (never recomputed).',
     ['BinChen2017_published', 'Chen 2017 sRGES', 'lincs_cancer_sRGES.csv']),
    ('DEG', 'DEG',
     'Differential Expression Genes (full gene set, log2FC) scored directly without MITHrIL network propagation. Uses corrected dose/time offsets.',
     ['DEG', 'DEGs', 'cs_mith=0, cs_on_LM=0']),
    ('DEG_LM', 'DEG',
     'Differential Expression Genes restricted to the 978 LINCS Landmark genes at the Connectivity Score stage (cs_on_LM=1).',
     ['DEG_LM', 'DEGs_LM', 'cs_mith=0, cs_on_LM=1']),
    ('DEG__binchen_r', 'DEG',
     'Full DEG with Chen 2017 original R offset-indexing bug (srges_diff_mode="binchen_r", which swaps low/24h and high/6h offsets).',
     ['DEG__binchen_r', 'DEG (binchen_r)', 'srges_diff_mode=binchen_r']),
    ('mith', 'MITHrIL',
     'MITHrIL network-propagated gene/node perturbations across all pathway genes (full MITHrIL node output, cs_mith=1, cs_on_LM=0).',
     ['mith', 'MITHrIL', 'mith_nodes', 'cs_mith=1, cs_on_LM=0, CS_ON_PATHWAYS=0']),
    ('mith_LM', 'MITHrIL',
     'MITHrIL network-propagated gene/node perturbations restricted to the 978 LINCS Landmark genes at the CS stage (cs_mith=1, cs_on_LM=1).',
     ['mith_LM', 'MITHrIL_LM', 'cs_mith=1, cs_on_LM=1, CS_ON_PATHWAYS=0']),
    ('mith_pw', 'MITHrIL',
     'MITHrIL pathway-level total accumulation perturbations across all 2,159 KEGG/Reactome pathways (CS_ON_PATHWAYS=1).',
     ['mith_pw', 'MITHrIL_pathways', 'cs_mith=1, CS_ON_PATHWAYS=1']),
    ('mith_pw_filt', 'MITHrIL',
     'MITHrIL pathway-level perturbations after Step 4 structural filtering: 2,073 pathways kept (86 KEGG global/overview, Reactome top-level, and >300-node pathways excluded).',
     ['mith_pw_filt', '<disease>_pwfilt', 'mith_pw (2,073 filtered)']),
]

SUMMARIES = [
    ('wsRGES',
     '64-line disease-similarity-weighted sRGES across all 71 LINCS cell lines (CCLE/HPA/GEO expression correlation weights, corrected dose/time offsets).',
     ['wsRGES', 'weighted sRGES', 'wsRGES_64lines']),
    ('sRGES',
     'Unweighted sRGES across all 71 LINCS cell lines (equal weight w=1, corrected dose/time offsets). Called "sRGES_all" in TCGA Step 7 tables and "sRGES" in Step 3 case studies.',
     ['sRGES', 'sRGES_all', 'unweighted sRGES']),
    ('topline_wsRGES',
     'Similarity-weighted sRGES restricted to cell lines whose transcriptomic correlation with the disease exceeds the median random correlation.',
     ['topline_wsRGES', 'wsRGES_median_best']),
    ('topline_sRGES',
     'Unweighted sRGES restricted to cell lines whose transcriptomic correlation with the disease exceeds the median random correlation.',
     ['topline_sRGES', 'sRGES_median_best']),
    ('TSR',
     'Koudijs-style Transcriptomic Signature Reversion: drug perturbations are collapsed across cell lines/doses/times into one consensus profile BEFORE computing Connectivity Score (3,221 drugs).',
     ['TSR', 'drug_collapsed_before_cs=1', 'Koudijs TSR']),
    ('srges',
     'Single matched cancer cell-line sRGES (MCF7 for BRCA/BRCA_LumA, HEPG2 for LIHC, HT29 for COAD; matches Bin Chen 2017 Fig. 3 recipe). Cancer-only.',
     ['srges', 'matched_line_sRGES', 'Fig. 3 recipe']),
    ('best',
     'Most-negative single perturbation instance in the matched cancer cell line (MCF7 / HEPG2 / HT29). Cancer-only.',
     ['best', 'best_matched_line']),
    ('best_all',
     'Most-negative single perturbation instance across all 71 LINCS cell lines (prone to extreme-value bias for frequently profiled drugs).',
     ['best_all', 'min_all_instances']),
    ('wsRGES_chen2017w',
     'Weighted sRGES using Bin Chen 2017 original published TCGA cell-line weights (cancer-only; not defined for non-cancer diseases).',
     ['wsRGES_chen2017w', 'chen2017_weights']),
]

DISEASES = [
    # (id, short_label, group, is_cancer, is_lmdis, description, synonyms)
    ('BRCA_LumA', 'BRCA_LumA', 'TCGA Cancer (Full DEGs)', True, False,
     'TCGA Luminal A breast cancer (564 LumA vs 113 normal); ChEMBL IC50 validated on MCF7 (SD8).',
     ['BRCA_LumA', 'BRCA_LumA__MCF7__SD8', 'brca_lumA', 'BRCA_LumA_pwfilt']),
    ('BRCA', 'BRCA (bulk)', 'TCGA Cancer (Full DEGs)', True, False,
     'TCGA bulk breast cancer (Bin Chen 2017 signature); ChEMBL IC50 validated on MCF7 (SD8).',
     ['BRCA', 'BRCA__MCF7__SD8', 'BRCA_pwfilt']),
    ('LIHC', 'LIHC', 'TCGA Cancer (Full DEGs)', True, False,
     'TCGA liver hepatocellular carcinoma; ChEMBL IC50 validated on HUH7 (ChEMBL 37 & SD8) and HEPG2 (SD8 & ChEMBL 37).',
     ['LIHC', 'LIHC__HUH7__ChEMBL37', 'LIHC__HEPG2__SD8', 'LIHC_pwfilt']),
    ('COAD', 'COAD', 'TCGA Cancer (Full DEGs)', True, False,
     'TCGA colorectal adenocarcinoma; ChEMBL IC50 validated on HT29 (SD8).',
     ['COAD', 'COAD__HT29__SD8', 'COAD_pwfilt']),
    ('BRCA_LM', 'BRCA_LM', 'TCGA Grid Search (LMdis)', True, True,
     'TCGA BRCA restricted to 978 landmark genes BEFORE MITHrIL/CS (Fig. 3 hyperparameter grid search; MCF7 IC50).',
     ['BRCA_LM', 'BRCA (LMdis)']),
    ('LIHC_LM', 'LIHC_LM', 'TCGA Grid Search (LMdis)', True, True,
     'TCGA LIHC restricted to 978 landmark genes BEFORE MITHrIL/CS (Fig. 3 hyperparameter grid search; HEPG2 IC50).',
     ['LIHC_LM', 'LIHC (LMdis)']),
    ('COAD_LM', 'COAD_LM', 'TCGA Grid Search (LMdis)', True, True,
     'TCGA COAD restricted to 978 landmark genes BEFORE MITHrIL/CS (Fig. 3 hyperparameter grid search; HT29 IC50).',
     ['COAD_LM', 'COAD (LMdis)']),
    ('asthma_GSE152004', 'Asthma', 'Non-Cancer Case Studies', False, False,
     'Asthma (GSE152004 airway epithelium); RepoDB approved drugs (18 full / 9 shared positives).',
     ['asthma_GSE152004', 'Asthma', 'asthma_GSE152004_pwfilt']),
    ('ipf', 'IPF', 'Non-Cancer Case Studies', False, False,
     'Idiopathic Pulmonary Fibrosis; 2 approved drugs (pirfenidone, nintedanib).',
     ['ipf', 'IPF', 'ipf_pwfilt']),
    ('als_NYGC', 'ALS (NYGC)', 'Non-Cancer Case Studies', False, False,
     'Amyotrophic Lateral Sclerosis (NYGC post-mortem); 2 full (riluzole, edaravone) / 1 shared (riluzole) approved drugs.',
     ['als_NYGC', 'ALS', 'als_NYGC_pwfilt']),
    ('stan_als_tdp43', 'ALS iPSC TDP-43', 'Non-Cancer Case Studies', False, False,
     'Van Vactor collaboration (iPSC TDP-43 ALS: TvY & NvEV contrasts); TSR CS runs logged in cs_runs.tsv.',
     ['stan_als_tdp43_TvY', 'stan_als_tdp43_NvEV', 'iPSC_TDP43_VanVactor']),
    ('mir29_antagomir', 'miR-29 Antagomir', 'Non-Cancer Case Studies', False, False,
     'Pizzorusso miR-29 antagomir case study; mouse-to-human gene mapping complete, awaiting CS runs.',
     ['mir29_antagomir', 'mir29']),
]


# ---------------------------------------------------------------------------
# Live data loaders
# ---------------------------------------------------------------------------

def load_all_sources():
    s7 = pd.read_csv(S7_DIR / 'step7_tcga_ic50_all_models.tsv', sep='\t')
    t_tcga = pd.read_csv(S7_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', sep='\t',
                         usecols=['cancer', 'config', 'collapse', 'pert_iname'])
    t_luma = pd.read_csv(S7_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', sep='\t',
                         usecols=['cancer', 'config', 'collapse', 'pert_iname'])
    t_tcga_bc = pd.read_csv(S7_DIR / 'tcga_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t',
                            usecols=['cancer', 'config', 'collapse', 'pert_iname'])
    t_luma_bc = pd.read_csv(S7_DIR / 'brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t',
                            usecols=['cancer', 'config', 'collapse', 'pert_iname'])
    tcga_per_drug = pd.concat([t_tcga, t_luma, t_tcga_bc, t_luma_bc], ignore_index=True)

    # Step 3 per-disease metrics (MITHrIL + DEG)
    pd_m = pd.read_csv(S3_DIR / 'step3_per_disease_metrics.tsv', sep='\t')
    pd_d = pd.read_csv(S3_DIR / 'step3_deg_per_disease_metrics.tsv', sep='\t')
    s3_pd = pd.concat([pd_m, pd_d], ignore_index=True)
    s3_pd = s3_pd[(s3_pd['scheme'] == 'exact') & (s3_pd['pfilter'] == 'none')].copy()

    # Case-study per-drug tables
    cs_per_drug = {}
    for slug in ('asthma_GSE152004', 'ipf', 'als_NYGC'):
        p = CS_DIR / slug / f'{slug}_srges_per_drug.tsv'
        if p.exists():
            cs_per_drug[slug] = pd.read_csv(p, sep='\t', usecols=['config', 'collapse', 'pert_iname'])

    # Raw CS runs registry (post-11/05/2026 bin_chen only)
    cs_log = pd.read_csv(LOGS_DIR / 'cs_runs.tsv', sep='\t', dtype=str)
    cs_log = cs_log[(cs_log['CS_METHOD'] == 'bin_chen') & (cs_log['timestamp'] >= '2026-05-11')].copy()

    def cs_rep(r):
        dis = str(r['disease_run_id'])
        if dis.endswith('_pwfilt'):
            return 'mith_pw_filt'
        m = str(r['mith']) in ('1', '1.0', 'True')
        lm = str(r['cs_on_LM']) in ('1', '1.0', 'True')
        pw = str(r['CS_ON_PATHWAYS']) in ('1', '1.0', 'True')
        if m and pw:
            return 'mith_pw'
        if m and lm:
            return 'mith_LM'
        if m:
            return 'mith'
        return 'DEG_LM' if lm else 'DEG'

    cs_log['rep'] = cs_log.apply(cs_rep, axis=1)
    cs_log['base_dis'] = cs_log['disease_run_id'].str.replace('_pwfilt$', '', regex=True)
    cs_log['is_tsr'] = cs_log['drug_collapsed_before_cs'].isin(['1', '1.0', 'True'])

    # Grid search log (post-11/05/2026 bin_chen)
    gs = pd.read_csv(LOGS_DIR / 'BinChen2017_chembl_validation_IC50_correlation_runs.tsv', sep='\t', dtype=str)
    gs = gs[(gs['CS_METHOD'] == 'bin_chen') & (gs['datetime'] >= '2026-05-11')].copy()

    def post_cutoff(rid):
        parts = str(rid).split('_')
        if len(parts) >= 3 and parts[2].isdigit() and len(parts[2]) == 4:
            return (int(parts[2]), int(parts[1]), int(parts[0])) >= (2026, 5, 11)
        return True

    gs = gs[gs['cs_run_id'].map(post_cutoff)].copy()

    def gs_rep(r):
        m = str(r['cs_mith']) in ('1', '1.0', 'True')
        lm = str(r['cs_on_LM']) in ('1', '1.0', 'True')
        pw = str(r['CS_ON_PATHWAYS']) in ('1', '1.0', 'True')
        if m and pw:
            return 'mith_pw'
        if m and lm:
            return 'mith_LM'
        if m:
            return 'mith'
        return 'DEG_LM' if lm else 'DEG'

    gs['rep'] = gs.apply(gs_rep, axis=1)
    gs['n_f'] = pd.to_numeric(gs['n_unique_drugs'], errors='coerce')
    gs['r_f'] = pd.to_numeric(gs['spearman_r'], errors='coerce')

    return s7, tcga_per_drug, s3_pd, cs_per_drug, cs_log, gs


def tcga_panel_prefix(dis_id):
    return f'{dis_id}__'


def is_not_applicable(rep, summ, dis_id, is_cancer, is_lmdis):
    if rep == 'BinChen2017_published':
        if summ != 'sRGES':
            return 'Bin Chen 2017 only published all-line sRGES (and matched-line srges in Fig. 3).'
        if not is_cancer or is_lmdis:
            return 'Bin Chen 2017 published sRGES exists only for TCGA bulk cancers (BRCA, LIHC, COAD; also evaluated against BRCA_LumA).'
        return None
    if rep == 'DEG__binchen_r' and summ in ('TSR', 'best', 'best_all'):
        return 'Chen 2017 R offset-indexing bug only affects offset-adjusted sRGES/wsRGES/topline/srges, not TSR or best.'
    if not is_cancer and summ in ('srges', 'best', 'wsRGES_chen2017w'):
        return f'{summ} requires a single matched cancer cell line or Bin Chen 2017 TCGA cancer weights — not applicable to non-cancer diseases.'
    if is_lmdis and summ in ('wsRGES', 'sRGES', 'topline_wsRGES', 'topline_sRGES', 'TSR', 'best_all', 'wsRGES_chen2017w'):
        return None  # could theoretically be run, just not run -> X
    if is_lmdis and rep in ('DEG__binchen_r', 'mith_pw_filt'):
        return None
    return None


def build_matrix():
    s7, tcga_pd, s3_pd, cs_pd, cs_log, gs = load_all_sources()

    # Pre-index TCGA per-drug counts: (cancer, config, collapse) -> n_unique_drugs
    tcga_counts = tcga_pd.groupby(['cancer', 'config', 'collapse'])['pert_iname'].nunique().to_dict()

    # Pre-index cs_per_drug counts: (slug, config, collapse) -> n_unique_drugs
    cs_counts = {}
    for slug, df_c in cs_pd.items():
        for (cfg, coll), n in df_c.groupby(['config', 'collapse'])['pert_iname'].nunique().items():
            cs_counts[(slug, cfg, coll)] = int(n)

    # Pre-index raw CS log: (base_dis, rep, is_tsr) -> (n_runs, max_drugs, latest_ts, sample_run_id)
    raw_cs_idx = {}
    for (bdis, rep, is_tsr), g in cs_log.groupby(['base_dis', 'rep', 'is_tsr']):
        n_runs = len(g)
        max_d = int(pd.to_numeric(g['n_drugs_total'], errors='coerce').max() or 0)
        latest = str(g['timestamp'].max())
        rid = str(g.sort_values('timestamp').iloc[-1]['cs_run_id'])
        raw_cs_idx[(bdis, rep, bool(is_tsr))] = (n_runs, max_d, latest, rid)

    rows = []
    for rep, family, rep_desc, rep_syns in REPS:
        summ_list = [SUMMARIES[1]] if rep == 'BinChen2017_published' else SUMMARIES
        for summ, summ_desc, summ_syns in summ_list:
            row_id = f'{rep}|{summ}'
            label = 'BinChen2017 published | sRGES' if rep == 'BinChen2017_published' else f'{rep} | {summ}'
            cells = {}

            for dis_id, dis_short, dis_grp, is_cancer, is_lmdis, dis_desc, dis_syns in DISEASES:
                na_reason = is_not_applicable(rep, summ, dis_id, is_cancer, is_lmdis)
                if na_reason:
                    cells[dis_id] = {
                        'status': 'na',
                        'n_ranked': None,
                        'sub_label': '',
                        'details': na_reason,
                        'synonyms': list(dict.fromkeys(rep_syns + summ_syns + dis_syns)),
                        'files': [],
                    }
                    continue

                # ---- Case 1: TCGA Cancer (Full DEGs) ----
                if is_cancer and not is_lmdis:
                    s7_coll = 'sRGES_published' if rep == 'BinChen2017_published' else ('sRGES_all' if summ == 'sRGES' else summ)
                    s7_sub = s7[(s7['panel'].str.startswith(tcga_panel_prefix(dis_id))) &
                                (s7['config'] == rep) & (s7['collapse'] == s7_coll)]
                    n_ranked = tcga_counts.get((dis_id, rep, s7_coll))

                    # Also check TSR/mith_pw_filt/topline counts from step7 or raw CS
                    raw_hit = raw_cs_idx.get((dis_id, rep, summ == 'TSR'))

                    if len(s7_sub) > 0 or n_ranked is not None:
                        ic50_parts = []
                        for _, r7 in s7_sub.iterrows():
                            p_short = r7['panel'].replace(f'{dis_id}__', '').replace('__', ' ')
                            n_d = int(r7['n_drugs']) if pd.notna(r7['n_drugs']) else 0
                            rho = float(r7['spearman_r']) if pd.notna(r7['spearman_r']) else None
                            rho_s = f'ρ={rho:.2f}' if rho is not None else ''
                            ic50_parts.append(f'{p_short}: {n_d} IC50 ({rho_s})')

                        # Estimate total ranked drugs when not in tcga_wsRGES_per_drug_corrected
                        if n_ranked is None:
                            if rep == 'BinChen2017_published':
                                n_ranked = 12442
                            elif summ == 'TSR':
                                n_ranked = 3221
                            elif raw_hit and raw_hit[1] > 0:
                                n_ranked = raw_hit[1]

                        files = ['other_outputs/binchen2017_validation/step7_tcga_ic50_all_models.tsv']
                        if dis_id == 'BRCA_LumA':
                            files.append('other_outputs/binchen2017_validation/brca_lumA_wsRGES_per_drug_corrected.tsv')
                        elif rep == 'DEG__binchen_r':
                            files.append('other_outputs/binchen2017_validation/tcga_wsRGES_per_drug_DEG__binchen_r.tsv')
                        elif rep != 'BinChen2017_published':
                            files.append('other_outputs/binchen2017_validation/tcga_wsRGES_per_drug_corrected.tsv')
                        if raw_hit:
                            files.append(f'logs/cs_runs.tsv ({raw_hit[0]} runs, latest {raw_hit[2][:10]}, {raw_hit[3]})')

                        # Compact sub-label
                        if len(s7_sub) > 0:
                            max_ic50 = int(s7_sub['n_drugs'].max())
                            sub_lbl = f'{max_ic50} IC50' if len(s7_sub) == 1 else f'{int(s7_sub["n_drugs"].min())}–{max_ic50} IC50'
                        else:
                            sub_lbl = 'per-drug only'

                        cells[dis_id] = {
                            'status': 'done',
                            'n_ranked': int(n_ranked) if n_ranked is not None else None,
                            'sub_label': sub_lbl,
                            'details': ' | '.join(ic50_parts) if ic50_parts else 'Per-drug scores computed; not in Step 7 IC50 table.',
                            'synonyms': list(dict.fromkeys([f'{rep} | {s7_coll}', f'{dis_id} ({rep})'] + rep_syns + summ_syns)),
                            'files': files,
                        }
                    elif raw_hit is not None:
                        cells[dis_id] = {
                            'status': 'raw',
                            'n_ranked': raw_hit[1] if raw_hit[1] > 0 else None,
                            'sub_label': f'raw CS ({raw_hit[0]} runs)',
                            'details': f'Raw CS exists in logs/cs_runs.tsv ({raw_hit[0]} runs, latest {raw_hit[2][:10]}), but not collapsed/evaluated under "{summ}".',
                            'synonyms': list(dict.fromkeys(rep_syns + summ_syns + dis_syns)),
                            'files': [f'logs/cs_runs.tsv (latest: {raw_hit[3]})'],
                        }
                    else:
                        cells[dis_id] = {
                            'status': 'missing',
                            'n_ranked': None,
                            'sub_label': '',
                            'details': f'Not run for {dis_id}.',
                            'synonyms': list(dict.fromkeys(rep_syns + summ_syns + dis_syns)),
                            'files': [],
                        }
                    continue

                # ---- Case 2: TCGA Grid Search (LMdis: BRCA_LM, LIHC_LM, COAD_LM) ----
                if is_lmdis:
                    gs_sub = gs[(gs['disease_run_id'] == dis_id) & (gs['rep'] == rep) &
                                (gs['LINCS_drug_collapse_method'] == summ)]
                    if len(gs_sub) > 0:
                        best_row = gs_sub.sort_values('r_f', ascending=False).iloc[0]
                        n_ic50 = int(best_row['n_f']) if pd.notna(best_row['n_f']) else None
                        best_r = float(best_row['r_f']) if pd.notna(best_row['r_f']) else None
                        ic_modes = sorted(set(
                            f"{r['IC50_drug_collapse_method']}/{'matched' if pd.notna(r['cell_line_IC50']) and str(r['cell_line_IC50']).strip() else 'all_lines'}"
                            for _, r in gs_sub.iterrows()
                        ))
                        cells[dis_id] = {
                            'status': 'done',
                            'n_ranked': n_ic50,
                            'sub_label': f'best ρ={best_r:.2f}' if best_r is not None else f'{len(gs_sub)} runs',
                            'details': f'Grid-search IC50 correlation ({len(gs_sub)} logged runs; IC50 modes: {", ".join(ic_modes)}; best ρ={best_r:.3f}, n={n_ic50} IC50 drugs).',
                            'synonyms': list(dict.fromkeys([f'{rep} (LMdis) | {summ}', dis_id] + rep_syns + summ_syns)),
                            'files': [
                                'logs/BinChen2017_chembl_validation_IC50_correlation_runs.tsv',
                                f'cs_run_id: {best_row["cs_run_id"]}',
                            ],
                        }
                    else:
                        cells[dis_id] = {
                            'status': 'missing',
                            'n_ranked': None,
                            'sub_label': '',
                            'details': f'Not run in the post-11/05 LMdis grid search for {dis_id}.',
                            'synonyms': list(dict.fromkeys(rep_syns + summ_syns + dis_syns)),
                            'files': [],
                        }
                    continue

                # ---- Case 3: Core Non-Cancer Case Studies (asthma_GSE152004, ipf, als_NYGC) ----
                if dis_id in ('asthma_GSE152004', 'ipf', 'als_NYGC'):
                    s3_sub = s3_pd[(s3_pd['disease'] == dis_id) &
                                   (s3_pd['representation'] == rep) & (s3_pd['summary'] == summ)]
                    raw_hit = raw_cs_idx.get((dis_id, rep, summ == 'TSR'))
                    pd_n = cs_counts.get((dis_id, rep, summ))

                    if len(s3_sub) > 0:
                        fu = s3_sub[s3_sub['universe'] == 'full']
                        sh = s3_sub[s3_sub['universe'] == 'shared']
                        use = fu.iloc[0] if len(fu) else sh.iloc[0]
                        n_pos = int(use['n_positives'])
                        n_neg = int(use['n_negatives'])
                        n_tot = pd_n if pd_n is not None else (n_pos + n_neg)
                        au_fu = float(fu.iloc[0]['auroc']) if len(fu) else None
                        au_sh = float(sh.iloc[0]['auroc']) if len(sh) else None
                        n_pos_sh = int(sh.iloc[0]['n_positives']) if len(sh) else None
                        det_parts = []
                        if au_fu is not None:
                            det_parts.append(f'Full universe: {n_tot:,} ranked ({n_pos} approved, {n_neg:,} clean neg), AUROC={au_fu:.3f}')
                        if au_sh is not None:
                            det_parts.append(f'Shared universe: 3,077 ranked ({n_pos_sh} approved), AUROC={au_sh:.3f}')

                        files = [
                            'other_outputs/validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/'
                            + ('step3_deg_per_disease_metrics.tsv' if rep.startswith('DEG') else 'step3_per_disease_metrics.tsv'),
                        ]
                        if pd_n is not None:
                            files.append(f'other_outputs/case_studies/{dis_id}/{dis_id}_srges_per_drug.tsv')
                        if raw_hit:
                            files.append(f'logs/cs_runs.tsv ({raw_hit[0]} runs, latest {raw_hit[2][:10]})')

                        cells[dis_id] = {
                            'status': 'done',
                            'n_ranked': int(n_tot),
                            'sub_label': f'{n_pos} approved',
                            'details': ' | '.join(det_parts),
                            'synonyms': list(dict.fromkeys([f'{rep}|{summ}|none', dis_id] + rep_syns + summ_syns)),
                            'files': files,
                        }
                    elif raw_hit is not None:
                        cells[dis_id] = {
                            'status': 'raw',
                            'n_ranked': raw_hit[1] if raw_hit[1] > 0 else None,
                            'sub_label': f'raw CS ({raw_hit[0]} runs)',
                            'details': (f'Raw CS is already computed in logs/cs_runs.tsv ({raw_hit[0]} runs, latest {raw_hit[2][:10]}), '
                                        f'but not yet collapsed/evaluated into "{summ}" for Step 3.'),
                            'synonyms': list(dict.fromkeys([f'{dis_id}_pwfilt' if rep == 'mith_pw_filt' else dis_id] + rep_syns + summ_syns)),
                            'files': [f'logs/cs_runs.tsv (latest: {raw_hit[3]})'],
                        }
                    else:
                        cells[dis_id] = {
                            'status': 'missing',
                            'n_ranked': None,
                            'sub_label': '',
                            'details': f'Not run for {dis_id}.',
                            'synonyms': list(dict.fromkeys(rep_syns + summ_syns + dis_syns)),
                            'files': [],
                        }
                    continue

                # ---- Case 4: stan_als_tdp43 (TvY & NvEV) ----
                if dis_id == 'stan_als_tdp43':
                    h_tvy = raw_cs_idx.get(('stan_als_tdp43_TvY', rep, summ == 'TSR'))
                    h_nvev = raw_cs_idx.get(('stan_als_tdp43_NvEV', rep, summ == 'TSR'))
                    if (h_tvy or h_nvev) and summ == 'TSR':
                        n_d = max(h_tvy[1] if h_tvy else 0, h_nvev[1] if h_nvev else 0)
                        contrasts = [c for c, h in (('TvY', h_tvy), ('NvEV', h_nvev)) if h]
                        rids = [h[3] for h in (h_tvy, h_nvev) if h]
                        cells[dis_id] = {
                            'status': 'done',
                            'n_ranked': n_d if n_d > 0 else None,
                            'sub_label': '+'.join(contrasts),
                            'details': f'Collapsed drug-level TSR CS logged for contrasts: {", ".join(contrasts)} ({n_d:,} drugs).',
                            'synonyms': list(dict.fromkeys(['stan_als_tdp43_TvY', 'stan_als_tdp43_NvEV'] + rep_syns + summ_syns)),
                            'files': ['logs/cs_runs.tsv'] + [f'cs_run_id: {r}' for r in rids],
                        }
                    else:
                        cells[dis_id] = {
                            'status': 'missing',
                            'n_ranked': None,
                            'sub_label': '',
                            'details': 'Not run for stan_als_tdp43 (only drug-collapsed TSR runs exist so far).',
                            'synonyms': list(dict.fromkeys(rep_syns + summ_syns + dis_syns)),
                            'files': [],
                        }
                    continue

                # ---- Case 5: mir29_antagomir ----
                cells[dis_id] = {
                    'status': 'missing',
                    'n_ranked': None,
                    'sub_label': '',
                    'details': 'No post-11/05 CS runs yet (mouse-to-human ortholog mapping completed in other_outputs/case_studies/mir29_antagomir/).',
                    'synonyms': list(dict.fromkeys(rep_syns + summ_syns + dis_syns)),
                    'files': ['other_outputs/case_studies/mir29_antagomir/mir29_antagomir_mouse_to_human_mapping.tsv'],
                }

            rows.append({
                'id': row_id,
                'label': label,
                'rep': rep,
                'summary': summ,
                'family': family,
                'rep_desc': rep_desc,
                'summ_desc': summ_desc,
                'synonyms': list(dict.fromkeys(rep_syns + summ_syns)),
                'cells': cells,
            })

    diseases_meta = [
        {'id': d[0], 'short': d[1], 'group': d[2], 'is_cancer': d[3], 'is_lmdis': d[4],
         'desc': d[5], 'synonyms': d[6]}
        for d in DISEASES
    ]

    # Compute summary counters
    counts = {'done': 0, 'raw': 0, 'missing': 0, 'na': 0}
    for r in rows:
        for c in r['cells'].values():
            counts[c['status']] += 1

    return {
        'generated_at': datetime.now().strftime('%Y-%m-%d %H:%M'),
        'diseases': diseases_meta,
        'rows': rows,
        'counts': counts,
    }


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>NetCoS — Master Model × Disease Coverage Matrix</title>
<style>
  :root {
    --navy: #142238;
    --blue: #1f4e9c;
    --bg: #f6f8fb;
    --card: #ffffff;
    --border: #d8e0eb;
    --text: #1b2430;
    --muted: #5a677a;
    --ok-bg: #e7f6ee;
    --ok-fg: #126b46;
    --ok-bd: #b7e4cc;
    --raw-bg: #fef5e1;
    --raw-fg: #9a5b00;
    --raw-bd: #f5d896;
    --no-bg: #fdeeee;
    --no-fg: #b42318;
    --no-bd: #f6c8c6;
    --na-bg: #f2f4f7;
    --na-fg: #8c96a6;
  }
  * { box-sizing: border-box; }
  body {
    margin: 0; padding: 18px 22px 44px;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    background: var(--bg); color: var(--text);
  }
  header {
    background: var(--navy); color: #fff;
    padding: 16px 22px; border-radius: 10px;
    margin-bottom: 14px;
    display: flex; justify-content: space-between; align-items: center; flex-wrap: wrap; gap: 12px;
  }
  header h1 { margin: 0; font-size: 20px; font-weight: 700; }
  header p { margin: 4px 0 0; font-size: 12.5px; color: #c7d6ec; }
  .stats { display: flex; gap: 8px; flex-wrap: wrap; }
  .pill {
    padding: 5px 10px; border-radius: 999px; font-size: 12px; font-weight: 600;
    background: rgba(255,255,255,0.12); color: #fff; border: 1px solid rgba(255,255,255,0.2);
  }
  .pill.ok { background: #166534; }
  .pill.raw { background: #92400e; }
  .pill.no { background: #991b1b; }

  .controls {
    background: var(--card); border: 1px solid var(--border); border-radius: 9px;
    padding: 11px 14px; margin-bottom: 14px;
    display: flex; flex-wrap: wrap; gap: 12px; align-items: center;
  }
  .controls label { font-size: 12px; font-weight: 600; color: var(--muted); display: flex; align-items: center; gap: 6px; }
  select, input[type="text"] {
    padding: 5px 8px; border: 1px solid var(--border); border-radius: 6px;
    font-size: 12.5px; color: var(--text); background: #fff;
  }
  .legend {
    margin-left: auto; display: flex; gap: 12px; flex-wrap: wrap; font-size: 12px; align-items: center;
  }
  .lg-item { display: inline-flex; align-items: center; gap: 5px; }
  .lg-dot {
    width: 18px; height: 18px; border-radius: 4px; display: inline-flex;
    align-items: center; justify-content: center; font-weight: 700; font-size: 11px;
  }

  .table-wrap {
    background: var(--card); border: 1px solid var(--border); border-radius: 9px;
    overflow: auto; max-height: calc(100vh - 200px);
    box-shadow: 0 2px 8px rgba(20,34,56,0.05);
  }
  table { border-collapse: separate; border-spacing: 0; width: 100%; font-size: 12px; }
  thead th {
    position: sticky; top: 0; z-index: 5;
    background: #eef3fa; color: var(--navy); font-weight: 700;
    border-bottom: 1px solid var(--border); border-right: 1px solid #e3e8f0;
    padding: 7px 6px; text-align: center; white-space: nowrap;
  }
  thead tr.grp-row th {
    top: 0; background: var(--navy); color: #fff; font-size: 11px;
    letter-spacing: 0.3px; padding: 5px 6px; border-right: 1px solid #2c4166;
  }
  thead tr.col-row th { top: 26px; cursor: pointer; }
  thead tr.col-row th:hover { background: #dce7f7; }
  th.sticky-col, td.sticky-col {
    position: sticky; left: 0; z-index: 4;
    text-align: left; min-width: 245px; max-width: 280px;
    background: #fff; border-right: 2px solid #cbd5e1;
  }
  thead tr.grp-row th.sticky-col { z-index: 7; background: var(--navy); }
  thead tr.col-row th.sticky-col { z-index: 7; background: #eef3fa; }

  tbody tr:hover td.sticky-col { background: #f1f6fd; }
  td.sticky-col { padding: 6px 10px; font-weight: 600; cursor: help; }
  .fam-badge {
    display: inline-block; font-size: 9.5px; font-weight: 700; padding: 1px 5px;
    border-radius: 4px; margin-right: 6px; vertical-align: middle;
  }
  .fam-MITHrIL { background: #e6effc; color: #1f4e9c; }
  .fam-DEG { background: #fdecec; color: #b03a2e; }
  .fam-REF { background: #e8f5e9; color: #1b5e20; }

  td.cell {
    text-align: center; padding: 5px 5px; border-bottom: 1px solid #edf1f7;
    border-right: 1px solid #edf1f7; min-width: 88px; cursor: pointer;
    transition: filter 0.1s;
  }
  td.cell:hover { filter: brightness(0.95); outline: 2px solid var(--blue); outline-offset: -2px; }
  td.st-done { background: var(--ok-bg); color: var(--ok-fg); }
  td.st-raw  { background: var(--raw-bg); color: var(--raw-fg); }
  td.st-missing { background: var(--no-bg); color: var(--no-fg); }
  td.st-na   { background: var(--na-bg); color: var(--na-fg); }

  .c-main { font-weight: 700; font-size: 12px; line-height: 1.15; }
  .c-sub  { font-size: 10px; opacity: 0.88; margin-top: 2px; white-space: nowrap; }
  tr.rep-sep td { border-top: 2px solid #cbd5e1; }

  /* Floating rich tooltip */
  #tooltip {
    position: fixed; display: none; z-index: 9999; pointer-events: none;
    max-width: 440px; background: #142238; color: #f8fafc;
    border: 1px solid #334e78; border-radius: 8px; padding: 10px 13px;
    box-shadow: 0 10px 28px rgba(10,20,38,0.35);
    font-size: 12px; line-height: 1.45;
  }
  #tooltip .tt-title { font-weight: 700; font-size: 13px; color: #93c5fd; margin-bottom: 5px; }
  #tooltip .tt-sec { margin-top: 6px; padding-top: 5px; border-top: 1px solid rgba(255,255,255,0.14); }
  #tooltip .tt-lbl { font-weight: 700; color: #cbd5e1; font-size: 11px; text-transform: uppercase; letter-spacing: 0.3px; }
  #tooltip code { background: rgba(255,255,255,0.12); padding: 1px 4px; border-radius: 3px; font-size: 11px; color: #fef08a; word-break: break-all; }
</style>
</head>
<body>
<header>
  <div>
    <h1>NetCoS — Master Model × Disease Coverage Matrix</h1>
    <p id="subtitle"></p>
  </div>
  <div class="stats" id="stats"></div>
</header>

<div class="controls">
  <label>Family:
    <select id="f-family">
      <option value="ALL">All (64 models)</option>
      <option value="MITHrIL">MITHrIL only</option>
      <option value="DEG">DEG only</option>
      <option value="REF">Reference (Bin Chen)</option>
    </select>
  </label>
  <label>Representation:
    <select id="f-rep"><option value="ALL">All</option></select>
  </label>
  <label>Summary:
    <select id="f-summ"><option value="ALL">All</option></select>
  </label>
  <label>Row filter:
    <select id="f-mode">
      <option value="ALL">Show all 64 combinations</option>
      <option value="HAS_DONE">At least 1 green ✓</option>
      <option value="HAS_GAP">Has gaps (✗ or ◐)</option>
      <option value="ONLY_UNRUN">Never run anywhere</option>
    </select>
  </label>
  <label>Search:
    <input type="text" id="f-search" placeholder="e.g. mith_pw_filt, TSR, best..." />
  </label>
  <div class="legend">
    <span class="lg-item"><span class="lg-dot" style="background:var(--ok-bg);color:var(--ok-fg);border:1px solid var(--ok-bd)">✓</span> Run &amp; evaluated</span>
    <span class="lg-item"><span class="lg-dot" style="background:var(--raw-bg);color:var(--raw-fg);border:1px solid var(--raw-bd)">◐</span> Raw CS only</span>
    <span class="lg-item"><span class="lg-dot" style="background:var(--no-bg);color:var(--no-fg);border:1px solid var(--no-bd)">✗</span> Not run</span>
    <span class="lg-item"><span class="lg-dot" style="background:var(--na-bg);color:var(--na-fg)">—</span> N/A</span>
  </div>
</div>

<div class="table-wrap">
  <table id="matrix"></table>
</div>
<div id="tooltip"></div>

<script>
const DATA = __DATA_JSON__;

document.getElementById('subtitle').textContent =
  `Auto-generated ${DATA.generated_at} from live NetCoS tables & logs • Hover any row or cell for full description, synonyms & file paths • Click a disease header to sort run-first`;

const statsEl = document.getElementById('stats');
statsEl.innerHTML = `
  <span class="pill ok">✓ Run: ${DATA.counts.done}</span>
  <span class="pill raw">◐ Raw CS only: ${DATA.counts.raw}</span>
  <span class="pill no">✗ Not run: ${DATA.counts.missing}</span>
  <span class="pill">— N/A: ${DATA.counts.na}</span>
`;

// Populate dropdowns
const reps = [...new Set(DATA.rows.map(r => r.rep))];
const summs = [...new Set(DATA.rows.map(r => r.summary))];
reps.forEach(v => { const o = document.createElement('option'); o.value = v; o.textContent = v; document.getElementById('f-rep').appendChild(o); });
summs.forEach(v => { const o = document.createElement('option'); o.value = v; o.textContent = v; document.getElementById('f-summ').appendChild(o); });

let sortCol = null;
let sortDir = -1;

const tt = document.getElementById('tooltip');
function showTT(html, ev) {
  tt.innerHTML = html;
  tt.style.display = 'block';
  moveTT(ev);
}
function moveTT(ev) {
  const pad = 14;
  let x = ev.clientX + pad, y = ev.clientY + pad;
  const r = tt.getBoundingClientRect();
  if (x + r.width > window.innerWidth - 10) x = ev.clientX - r.width - pad;
  if (y + r.height > window.innerHeight - 10) y = ev.clientY - r.height - pad;
  tt.style.left = Math.max(8, x) + 'px';
  tt.style.top = Math.max(8, y) + 'px';
}
function hideTT() { tt.style.display = 'none'; }

function esc(s) {
  return String(s ?? '').replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;');
}

function fmtNum(n) {
  return n == null ? '' : Number(n).toLocaleString('en-US');
}

const statusRank = { done: 3, raw: 2, missing: 1, na: 0 };

function render() {
  const fam = document.getElementById('f-family').value;
  const rep = document.getElementById('f-rep').value;
  const summ = document.getElementById('f-summ').value;
  const mode = document.getElementById('f-mode').value;
  const q = document.getElementById('f-search').value.trim().toLowerCase();

  let rows = DATA.rows.filter(r => {
    if (fam !== 'ALL' && r.family !== fam) return false;
    if (rep !== 'ALL' && r.rep !== rep) return false;
    if (summ !== 'ALL' && r.summary !== summ) return false;
    const sts = Object.values(r.cells).map(c => c.status);
    if (mode === 'HAS_DONE' && !sts.includes('done')) return false;
    if (mode === 'HAS_GAP' && !(sts.includes('missing') || sts.includes('raw'))) return false;
    if (mode === 'ONLY_UNRUN' && sts.includes('done')) return false;
    if (q) {
      const hay = (r.label + ' ' + r.rep_desc + ' ' + r.summ_desc + ' ' + r.synonyms.join(' ')).toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });

  if (sortCol) {
    rows = [...rows].sort((a, b) => {
      const ca = a.cells[sortCol], cb = b.cells[sortCol];
      const da = statusRank[ca.status] - statusRank[cb.status];
      if (da !== 0) return da * sortDir;
      return ((ca.n_ranked || 0) - (cb.n_ranked || 0)) * sortDir;
    });
  }

  // Group headers
  const groups = [];
  DATA.diseases.forEach(d => {
    if (!groups.length || groups[groups.length - 1].name !== d.group) {
      groups.push({ name: d.group, count: 1 });
    } else {
      groups[groups.length - 1].count++;
    }
  });

  const tbl = document.getElementById('matrix');
  let html = '<thead><tr class="grp-row"><th class="sticky-col">Model (Representation | Summary)</th>';
  groups.forEach(g => { html += `<th colspan="${g.count}">${esc(g.name)}</th>`; });
  html += '</tr><tr class="col-row"><th class="sticky-col" data-sort="__RESET__">Showing ' + rows.length + ' / ' + DATA.rows.length + ' models (click to reset sort)</th>';
  DATA.diseases.forEach(d => {
    const arrow = sortCol === d.id ? (sortDir < 0 ? ' ▼' : ' ▲') : '';
    html += `<th data-sort="${esc(d.id)}" data-dis="${esc(d.id)}">${esc(d.short)}${arrow}</th>`;
  });
  html += '</tr></thead><tbody>';

  let prevRep = null;
  rows.forEach((r, idx) => {
    const sep = (!sortCol && prevRep && prevRep !== r.rep) ? ' rep-sep' : '';
    prevRep = r.rep;
    html += `<tr class="${sep}" data-row="${idx}">`;
    html += `<td class="sticky-col" data-row-idx="${idx}"><span class="fam-badge fam-${r.family}">${r.family}</span>${esc(r.label)}</td>`;
    DATA.diseases.forEach(d => {
      const c = r.cells[d.id];
      let mainTxt = '', subTxt = '';
      if (c.status === 'done') {
        mainTxt = '✓' + (c.n_ranked != null ? ' ' + fmtNum(c.n_ranked) : '');
        subTxt = c.sub_label || '';
      } else if (c.status === 'raw') {
        mainTxt = '◐' + (c.n_ranked != null ? ' ' + fmtNum(c.n_ranked) : '');
        subTxt = c.sub_label || 'raw CS';
      } else if (c.status === 'missing') {
        mainTxt = '✗';
        subTxt = '';
      } else {
        mainTxt = '—';
        subTxt = 'N/A';
      }
      html += `<td class="cell st-${c.status}" data-row-idx="${idx}" data-dis="${esc(d.id)}"><div class="c-main">${esc(mainTxt)}</div>${subTxt ? `<div class="c-sub">${esc(subTxt)}</div>` : ''}</td>`;
    });
    html += '</tr>';
  });
  html += '</tbody>';
  tbl.innerHTML = html;

  // Bind column header clicks + hover
  tbl.querySelectorAll('thead tr.col-row th').forEach(th => {
    th.onclick = () => {
      const col = th.dataset.sort;
      if (col === '__RESET__') { sortCol = null; }
      else if (sortCol === col) { sortDir *= -1; }
      else { sortCol = col; sortDir = -1; }
      render();
    };
    if (th.dataset.dis) {
      const d = DATA.diseases.find(x => x.id === th.dataset.dis);
      th.onmouseenter = ev => showTT(`
        <div class="tt-title">${esc(d.short)} (${esc(d.id)})</div>
        <div>${esc(d.desc)}</div>
        <div class="tt-sec"><span class="tt-lbl">Synonyms:</span> ${d.synonyms.map(s => `<code>${esc(s)}</code>`).join(' ')}</div>
      `, ev);
      th.onmousemove = moveTT;
      th.onmouseleave = hideTT;
    }
  });

  // Bind row label hover
  tbl.querySelectorAll('td.sticky-col').forEach(td => {
    const r = rows[Number(td.dataset.rowIdx)];
    td.onmouseenter = ev => showTT(`
      <div class="tt-title">${esc(r.label)}</div>
      <div><span class="tt-lbl">Representation (${esc(r.rep)}):</span> ${esc(r.rep_desc)}</div>
      <div class="tt-sec"><span class="tt-lbl">Summary (${esc(r.summary)}):</span> ${esc(r.summ_desc)}</div>
      <div class="tt-sec"><span class="tt-lbl">Synonyms in data:</span> ${r.synonyms.map(s => `<code>${esc(s)}</code>`).join(' ')}</div>
    `, ev);
    td.onmousemove = moveTT;
    td.onmouseleave = hideTT;
  });

  // Bind cell hover
  tbl.querySelectorAll('td.cell').forEach(td => {
    const r = rows[Number(td.dataset.rowIdx)];
    const d = DATA.diseases.find(x => x.id === td.dataset.dis);
    const c = r.cells[d.id];
    const stLabel = { done: '✓ Run & evaluated', raw: '◐ Raw CS exists (not collapsed)', missing: '✗ Not run', na: '— Not applicable' }[c.status];
    td.onmouseenter = ev => showTT(`
      <div class="tt-title">${esc(r.label)}  ×  ${esc(d.short)}</div>
      <div><strong>Status:</strong> ${stLabel}${c.n_ranked != null ? ` &nbsp;|&nbsp; <strong>Ranked drugs:</strong> ${fmtNum(c.n_ranked)}` : ''}</div>
      <div class="tt-sec">${esc(c.details)}</div>
      <div class="tt-sec"><span class="tt-lbl">Synonyms in data:</span><br/>${c.synonyms.map(s => `<code>${esc(s)}</code>`).join(' ')}</div>
      ${c.files.length ? `<div class="tt-sec"><span class="tt-lbl">Where to find it:</span><br/>${c.files.map(f => `<code>${esc(f)}</code>`).join('<br/>')}</div>` : ''}
    `, ev);
    td.onmousemove = moveTT;
    td.onmouseleave = hideTT;
  });
}

['f-family', 'f-rep', 'f-summ', 'f-mode'].forEach(id => document.getElementById(id).onchange = render);
document.getElementById('f-search').oninput = render;
render();
</script>
</body>
</html>
"""


def main():
    data = build_matrix()
    OUT_HTML.parent.mkdir(parents=True, exist_ok=True)
    html = HTML_TEMPLATE.replace('__DATA_JSON__', json.dumps(data, ensure_ascii=False))
    OUT_HTML.write_text(html, encoding='utf-8')
    print(f'Wrote {OUT_HTML} ({OUT_HTML.stat().st_size:,} bytes)')
    print(f'Models: {len(data["rows"])} | Diseases: {len(data["diseases"])} | Counts: {data["counts"]}')


if __name__ == '__main__':
    main()

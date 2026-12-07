"""
Generic-pathway filter of the MITHrIL pathway representation (mith_pw -> mith_pw_filt) and the
bin_chen connectivity scores of every disease on the filtered pathways.

Design
------
- The criterion uses only the pathway databases and the LINCS signatures; no drug response
  (IC50) data are read.
- Catalogue: the 2,159 pathways of the MITHrIL pathway outputs (Reactome + KEGG, CS inputs
  '<run>_mith3_pathways.tsv' written by step2b_7b_drug_and_disease_mith_out_to_cs_in.py), with
  database, number of nodes (distinct endpoints of the pathway edges in the local MITHrIL
  repositories, ~/.mithril/pathway-repository-{hsa,reactome-hsa}.txt.gz), KEGG BRITE class,
  Reactome hierarchy (root, depth, number of descendant pathways; conf.DATA_DIR/Reactome) and
  LINCS promiscuity (fraction of LINCS instances in which the pathway is in the top 5% of
  |Corrected Accumulator|, and in the top / bottom 5% of the signed value).
- Primary exclusion set (mith_pw_filt), fixed before any score is computed:
  (a) KEGG 'Global and overview maps' (hsa011xx-013xx, no BRITE class in the repository) and
      KEGG 'Cancer: overview' maps (hsa052xx);
  (b) Reactome top-level pathways (no parent in the Reactome hierarchy) and every pathway with
      more than MAX_NODES nodes.
  The promiscuity and other node thresholds are reported as sensitivity columns only.
- Connectivity score: bin_chen RGES (Chen 2017 KS statistics, connectivity_score.rank_genes /
  compute_KS / calculate_RGES) with both the disease and the drug pathway signatures restricted
  to the kept pathways (r = number of kept pathways). Same preprocessing as cs_batch.py for the
  mith_pw configuration (mith = 1, cs_on_LM = 0, CS_ON_PATHWAYS = 1), on the same rows as the
  reference mith_pw runs (71 per-instance cell lines for every disease, TSR drug run 'all' for
  the case studies).
- p-value: the seeded Monte Carlo null of step 1 (step1_mc_null_saturation.null_draws, N_DRAWS =
  100,000, seed 42, one null per (s_up, s_down, r) triplet); cs_p_value = #{|null| > |RGES|} /
  N_DRAWS; BH over the rows of each run on p' = (k + 1) / (N_DRAWS + 1).
- Checks run before anything is written:
  * known answer 1: the same code on the unfiltered pathways reproduces the stored mith_pw
    connectivity_score of every row of every reference run (|diff| < CHECK_TOL), with KS
    positions 1..r or, for reference runs computed with positions 0..r-1, 0..r-1 (the
    convention that reproduces each run is reported per run); the filtered runs and the null
    use positions 1..r;
  * known answer 2: the null of the unfiltered BRCA triplet reproduces the quantiles of
    step1_null_by_triplet.tsv;
  * known answer 3: a drug signature equal to the negated (identical) disease signature gets
    RGES < 0 (> 0): most-negative CS = strongest reversal;
  * timing probe on one cell line, projection printed; the run stops if the compute part is
    projected above MAX_COMPUTE_MIN minutes.

Inputs
------
- conf.CS_DIR/input/disease_signature_2025/<disease>/<disease>_mith3_pathways.tsv
- conf.CS_DIR/input/drug_signature_2025/<cell>_LM/<LINCS id>_pathways.tsv and .../all/
- reference mith_pw runs: conf.BINCHEN_VALIDATION_OUT_DIR/tcga_wsRGES_cs_runs_used.tsv,
  brca_lumA_wsRGES_cs_runs_used.tsv (per-instance lines) and
  conf.case_study_paths(slug).oout_dir/<slug>_srges_cs_runs_used.tsv (per instance), TSR run via
  loader.load_cs_run(drug_run_id='all')
- ~/.mithril pathway repositories; conf.DATA_DIR/Reactome/ReactomePathwaysRelation.txt and
  ReactomePathways.txt
- other_outputs/validations/<slug>/step1_null_by_triplet.tsv

Outputs
-------
- other_outputs/validations/<slug>/mithril_pathway_filter_audit.tsv: one row per pathway.
- other_outputs/validations/<slug>/step4_mith_pw_filt_runs.tsv: one row per filtered run
  (reference run, triplets, reproduction check, filtered vs unfiltered agreement, p / BH).
- other_outputs/validations/<slug>/step4_mith_pw_filt_null_summary.tsv: per disease and mode,
  frac p = 0 and BH <= 0.05 retention of the filtered runs, of the unfiltered scores recomputed
  with positions 1..r on the same null, and the step 1 unfiltered baseline (stored scores).
- other_outputs/validations/<slug>/step4_disease_retention.tsv: up / down pathways per disease.
- imgs/validations/<slug>/step4_pathway_nodes_promiscuity.png
- conf.CS_DIR/input/disease_signature_2025/<disease>_pwfilt/<disease>_pwfilt_mith3_pathways.tsv
  (filtered disease signature)
- conf.CS_DIR/output/<disease>_pwfilt/<ts>_mith_pw_filt_bin_chen_connectivity_score.tsv, one per
  (disease, drug input), one row each in conf.cs_log_filename (disease_run_id = <disease>_pwfilt,
  mith = 1, cs_on_LM = 0, CS_ON_PATHWAYS = 1, CS_METHOD = bin_chen). The runs of one disease
  folder are written in different minutes, so the minute-stamped run ids never collide.

Usage
-----
    cd src && PYTHONPATH=. python validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/step4_filter_mithril_pathways.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '1'

import gzip
import socket
import sys
import time
from collections import defaultdict, deque
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from joblib import Parallel, delayed
from scipy import stats

import conf
from loader import load_cs_run, load_disease_signature, load_single_signature_cs_input
from connectivity_score import get_common_genes, rank_genes, compute_KS, calculate_RGES
from cs_batch import add_pert_id_to_cs
from logger import append_run_metadata

sys.path.insert(0, str(Path(__file__).resolve().parent))
from step1_mc_null_saturation import null_draws, bh  # noqa: E402

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
OUT_DIR = conf.OOUT_DIR / 'validations' / SLUG
IMG_DIR = conf.IMG_DIR / 'validations' / SLUG
MITH_REPO = Path.home() / '.mithril'
REACTOME_DIR = conf.DATA_DIR / 'Reactome'

DISEASES = ['BRCA', 'LIHC', 'COAD', 'BRCA_LumA', 'asthma_GSE152004', 'ipf', 'als_NYGC']
TCGA = ['BRCA', 'LIHC', 'COAD', 'BRCA_LumA']
CASE_SLUGS = ['asthma_GSE152004', 'ipf', 'als_NYGC']
FILT_TAG = '_pwfilt'            # disease_run_id suffix of the filtered runs
CONFIG_LABEL = 'mith_pw_filt'   # configuration label in the run ids
CS_METHOD = 'bin_chen'

MAX_NODES = 300
SENSITIVITY_NODES = (200, 500)
TOP_FRAC = 0.05
PROMISCUITY_FLAG = 0.25         # sensitivity flag: top 5% |CA| in > 25% of instances (5x chance)

N_DRAWS = 100_000
SEED = 42
ALPHA = 0.05
N_WORKERS = 12                  # wave 1 cap: <= 14 cores in total
CHECK_TOL = 1e-9
MAX_COMPUTE_MIN = 45
WRITE_RUNS = True

UOM, ID_COL, PCOL = 'Corrected Accumulator', 'ID', 'Adjusted pValue'
COLS = [ID_COL, UOM, PCOL]


# ------------------------------------------------------------ catalogue

def kegg_repository():
    """KEGG pathways of the MITHrIL repository: BRITE class and node set (edge endpoints)."""
    cls, nodes, sec = {}, defaultdict(set), None
    with gzip.open(MITH_REPO / 'pathway-repository-hsa.txt.gz', 'rt') as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('# '):
                sec = line[2:].split('\t')[0]
                continue
            p = line.split('\t')
            if sec == 'Pathways':
                cls[p[0]] = p[4] if len(p) > 4 else ''
            elif sec == 'Edges':
                nodes[p[4]].update((p[0], p[1]))
    return cls, nodes


def reactome_repository():
    nodes = defaultdict(set)
    with gzip.open(MITH_REPO / 'pathway-repository-reactome-hsa.txt.gz', 'rt') as f:
        next(f)
        for line in f:
            p = line.split('\t')
            nodes[p[0]].update((p[2], p[4]))
    return nodes


def reactome_hierarchy():
    """Human pathways of the Reactome release, roots, minimum depth and number of descendants."""
    names = pd.read_csv(REACTOME_DIR / 'ReactomePathways.txt', sep='\t', header=None, names=['id', 'name', 'sp'])
    hsa = set(names.loc[names['sp'] == 'Homo sapiens', 'id'])
    rel = pd.read_csv(REACTOME_DIR / 'ReactomePathwaysRelation.txt', sep='\t', header=None, names=['parent', 'child'])
    rel = rel[rel['parent'].isin(hsa) & rel['child'].isin(hsa)]
    kids = defaultdict(set)
    for p, c in zip(rel['parent'], rel['child']):
        kids[p].add(c)
    roots = hsa - set(rel['child'])
    depth = {r: 0 for r in roots}
    q = deque(roots)
    while q:
        p = q.popleft()
        for c in kids[p]:
            if c not in depth:
                depth[c] = depth[p] + 1
                q.append(c)
    n_desc = {}

    def desc(p, seen):
        for c in kids[p]:
            if c not in seen:
                seen.add(c)
                desc(c, seen)
        return seen

    for p in hsa:
        n_desc[p] = len(desc(p, set()))
    return hsa, roots, depth, n_desc


def build_catalogue():
    dis = pd.read_csv(conf.CS_DIR / 'input' / 'disease_signature_2025' / 'BRCA' / 'BRCA_mith3_pathways.tsv', sep='\t')
    for d in DISEASES[1:]:
        other = pd.read_csv(conf.CS_DIR / 'input' / 'disease_signature_2025' / d / f'{d}_mith3_pathways.tsv', sep='\t')
        if list(other[ID_COL]) != list(dis[ID_COL]):
            raise ValueError(f'pathway ids of {d} differ from BRCA')
    kcls, knodes = kegg_repository()
    rnodes = reactome_repository()
    hsa, roots, depth, n_desc = reactome_hierarchy()
    rows = []
    for pid, name in zip(dis[ID_COL], dis['Pathway Name']):
        is_r = pid.startswith('R-HSA-')
        n_nodes = len(rnodes[pid]) if is_r else len(knodes[pid])
        kc = None if is_r else kcls.get(pid)
        rows.append({
            'pathway_id': pid, 'pathway_name': name, 'database': 'Reactome' if is_r else 'KEGG',
            'n_nodes': n_nodes,
            'kegg_class': (kc if kc else 'Global and overview maps') if not is_r else '',
            'reactome_in_release': (pid in hsa) if is_r else np.nan,
            'reactome_is_root': (pid in roots) if is_r else np.nan,
            'reactome_depth': depth.get(pid, np.nan) if is_r else np.nan,
            'reactome_n_descendants': n_desc.get(pid, np.nan) if is_r else np.nan,
        })
    cat = pd.DataFrame(rows)
    if (cat['n_nodes'] == 0).any():
        raise ValueError('pathways without nodes in the MITHrIL repository: '
                         + ', '.join(cat.loc[cat['n_nodes'] == 0, 'pathway_id']))
    cat['crit_a_kegg_global_overview'] = cat['kegg_class'] == 'Global and overview maps'
    cat['crit_a_kegg_cancer_overview'] = cat['kegg_class'] == 'Human Diseases;Cancer: overview'
    cat['crit_b_reactome_root'] = cat['reactome_is_root'].eq(True)
    cat[f'crit_b_nodes_gt{MAX_NODES}'] = cat['n_nodes'] > MAX_NODES
    crit = ['crit_a_kegg_global_overview', 'crit_a_kegg_cancer_overview', 'crit_b_reactome_root',
            f'crit_b_nodes_gt{MAX_NODES}']
    cat['excluded'] = cat[crit].any(axis=1)
    cat['exclusion_reason'] = cat[crit].apply(lambda r: ';'.join(c for c in crit if r[c]), axis=1)
    for t in SENSITIVITY_NODES:
        cat[f'sens_nodes_gt{t}'] = cat['n_nodes'] > t
    return cat


# ------------------------------------------------------------- scoring

def rges(dis, drug, zero_based=False):
    """bin_chen RGES of one drug signature, the body of connectivity_score.bin_chen_connectivity
    without its 1,000-draw Monte Carlo p-value. KS positions are 1..r; zero_based = True shifts
    them to 0..r-1 (used only to reproduce reference runs computed with that convention)."""
    up, dn = dis[dis[UOM] > 0], dis[dis[UOM] < 0]
    v_up = rank_genes(drug, up, UOM, UOM, id_col=ID_COL) - int(zero_based)
    v_dn = rank_genes(drug, dn, UOM, UOM, id_col=ID_COL) - int(zero_based)
    au, bu, _, _ = compute_KS(up[ID_COL], v_up, drug[ID_COL])
    ad, bd, _, _ = compute_KS(dn[ID_COL], v_dn, drug[ID_COL])
    return calculate_RGES(au, ad, bu, bd)


def prepare(dis_full, drug0, keep):
    """Common-item disease signature and drug common index, as in cs_batch, on the kept ids
    (keep = None: every pathway)."""
    dis = dis_full[COLS]
    d0 = drug0
    if keep is not None:
        dis = dis[dis[ID_COL].isin(keep)].reset_index(drop=True)
        d0 = d0[d0[ID_COL].isin(keep)].reset_index(drop=True)
    dci, drug_ci = get_common_genes(dis, d0, id_col=ID_COL)
    dis = dis.iloc[dci].reset_index(drop=True)
    v = dis[UOM]
    return {'dis': dis, 'drug_ci': drug_ci, 's_up': int((v > 0).sum()), 's_down': int((v < 0).sum()),
            'r': int(len(d0)), 'keep': keep}


def score_one(prep, drug):
    if prep['keep'] is not None:
        drug = drug[drug[ID_COL].isin(prep['keep'])].reset_index(drop=True)
    drug = drug[COLS]
    cs = rges(prep['dis'], drug)
    x = prep['dis'][UOM].to_numpy(float)
    y = drug[UOM].loc[prep['drug_ci']].to_numpy(float)
    pe = stats.pearsonr(x, y)
    sp = stats.spearmanr(x, y)
    cos = float(np.dot(x, y) / (np.linalg.norm(x) * np.linalg.norm(y)))
    return cs, pe[0], pe[1], sp[0], sp[1], cos


def process_drug_input(job, keep_ids, canon_ids, dis_full, filt_dis, do_promiscuity):
    """Score every row of one drug input against the diseases that use it, filtered and
    unfiltered, and count the promiscuity tails over its instances."""
    t0 = time.time()
    folder = conf.CS_DIR / 'input' / 'drug_signature_2025' / job['drug_run']
    ids = job['ids']
    keep = set(keep_ids)
    P = len(canon_ids)
    k = int(np.ceil(TOP_FRAC * P))
    cnt = {'abs': np.zeros(P, int), 'pos': np.zeros(P, int), 'neg': np.zeros(P, int), 'zero': np.zeros(P, int)}
    drug0 = load_single_signature_cs_input(ids[0], folder, mith=True, pathway=True)
    preps = {}
    for d in job['diseases']:
        preps[d] = (prepare(dis_full[d], drug0, None), prepare(filt_dis[d], drug0, keep))
    out = {d: [] for d in job['diseases']}
    n_order_mismatch = 0
    for sid in ids:
        drug = load_single_signature_cs_input(sid, folder, mith=True, pathway=True)
        if not np.array_equal(drug[ID_COL].to_numpy(), canon_ids):
            n_order_mismatch += 1
            if set(drug[ID_COL]) != set(canon_ids):
                raise ValueError(f'{job["drug_run"]}/{sid}: pathway id set differs from the disease set')
        if do_promiscuity:
            a = drug.set_index(ID_COL)[UOM].reindex(canon_ids).to_numpy(float)
            cnt['abs'][np.argsort(-np.abs(a), kind='stable')[:k]] += 1
            cnt['pos'][np.argsort(-a, kind='stable')[:k]] += 1
            cnt['neg'][np.argsort(a, kind='stable')[:k]] += 1
            cnt['zero'][a == 0] += 1
        for d in job['diseases']:
            p_full, p_filt = preps[d]
            cs_full = rges(p_full['dis'], drug[COLS])
            cs_full0 = rges(p_full['dis'], drug[COLS], zero_based=True)
            out[d].append((sid, cs_full, cs_full0) + score_one(p_filt, drug))
    res = {}
    for d in job['diseases']:
        df = pd.DataFrame(out[d], columns=['sid', 'cs_unfiltered', 'cs_unfiltered_0based', 'connectivity_score', 'pearson', 'pearson_p_value',
                                           'spearman', 'spearman_p_value', 'cos_sim'])
        p_full, p_filt = preps[d]
        res[d] = {'df': df, 'trip_full': (p_full['s_up'], p_full['s_down'], p_full['r']),
                  'trip_filt': (p_filt['s_up'], p_filt['s_down'], p_filt['r']),
                  'n_dis_filt': len(p_filt['dis'])}
    return {'job': job, 'res': res, 'cnt': cnt if do_promiscuity else None, 'n_inst': len(ids),
            'n_order_mismatch': n_order_mismatch, 'elapsed': time.time() - t0}


# ---------------------------------------------------------------- jobs

def reference_runs():
    """Reference mith_pw runs: (disease, drug_run, cs_run_id, mode) with their rows."""
    refs = []
    used = pd.read_csv(conf.BINCHEN_VALIDATION_OUT_DIR / 'tcga_wsRGES_cs_runs_used.tsv', sep='\t', dtype=str)
    used = used[used['config'] == 'mith_pw']
    refs += [(r['cancer'], r['cell_line'] + '_LM', r['cs_run_id'], 'per_instance') for _, r in used.iterrows()]
    used = pd.read_csv(conf.BINCHEN_VALIDATION_OUT_DIR / 'brca_lumA_wsRGES_cs_runs_used.tsv', sep='\t', dtype=str)
    used = used[(used['config'] == 'mith_pw') & (used['cell_line'] != 'all')]
    refs += [(r['cancer'], r['cell_line'] + '_LM', r['cs_run_id'], 'per_instance') for _, r in used.iterrows()]
    for s in CASE_SLUGS:
        used = pd.read_csv(conf.case_study_paths(s).oout_dir / f'{s}_srges_cs_runs_used.tsv', sep='\t', dtype=str)
        used = used[used['config'] == 'mith_pw']
        refs += [(s, r['cell_line'] + '_LM', r['cs_run_id'], 'per_instance') for _, r in used.iterrows()]
        _, _, rid = load_cs_run(disease=s, landmark_disease=False, drug_run_id='all', mith=1, cs_on_LM=0,
                                CS_ON_PATHWAYS=1, CS_METHOD=CS_METHOD, verbose=False)
        refs.append((s, 'all', rid, 'tsr'))
    out = []
    for d, drug_run, rid, mode in refs:
        df, path, _ = load_cs_run(disease=d, landmark_disease=False, selected_cs_run_id=rid, verbose=False)
        id_col = 'pert_id' if mode == 'tsr' else 'LINCS_id'
        out.append({'disease': d, 'drug_run': drug_run, 'ref_cs_run_id': rid, 'mode': mode, 'id_col': id_col,
                    'ids': df[id_col].astype(str).tolist(),
                    'stored': df['connectivity_score'].to_numpy(float)})
    return out


def make_jobs(refs):
    by_drug = defaultdict(list)
    for r in refs:
        by_drug[r['drug_run']].append(r)
    jobs = []
    for drug_run, rs in by_drug.items():
        ids = rs[0]['ids']
        for r in rs[1:]:
            if r['ids'] != ids:
                raise ValueError(f'reference runs on {drug_run} have different rows')
        jobs.append({'drug_run': drug_run, 'ids': ids, 'diseases': [r['disease'] for r in rs],
                     'mode': rs[0]['mode']})
    return sorted(jobs, key=lambda j: -len(j['ids']))


# ------------------------------------------------------------- checks

def check_null_reproduces_step1():
    t = pd.read_csv(OUT_DIR / 'step1_null_by_triplet.tsv', sep='\t')
    row = t[(t['s_up'] == 978) & (t['s_down'] == 1181) & (t['r'] == 2159)].iloc[0]
    x = np.abs(null_draws(978, 1181, 2159, N_DRAWS, SEED))
    diffs = {q: abs(float(np.quantile(x, v)) - float(row[q]))
             for q, v in [('null_abs_q500', .5), ('null_abs_q950', .95), ('null_abs_q990', .99),
                          ('null_abs_q999', .999), ('null_abs_qmax', 1.0)]}
    return max(diffs.values()), diffs


def check_sign(filt_dis):
    """Negated (identical) disease signature as drug: RGES must be negative (positive)."""
    out = {}
    for d, dis in filt_dis.items():
        dis = dis[COLS].reset_index(drop=True)
        rev = dis.copy()
        rev[UOM] = -rev[UOM]
        out[d] = (rges(dis, rev), rges(dis, dis.copy()))
    return out


# ---------------------------------------------------------------- main

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(IMG_DIR, exist_ok=True)

    print('[1/7] pathway catalogue and exclusion set', flush=True)
    cat = build_catalogue()
    keep_ids = cat.loc[~cat['excluded'], 'pathway_id'].tolist()
    canon_ids = cat['pathway_id'].to_numpy()
    print(f'      pathways {len(cat)}; excluded {int(cat["excluded"].sum())}; kept {len(keep_ids)}', flush=True)

    dis_full, filt_dis, retention = {}, {}, []
    for d in DISEASES:
        full = load_disease_signature(d, cs_input_dir=conf.CS_DIR / 'input' / 'disease_signature_2025' / d,
                                      mith=True, pathway=True)
        dis_full[d] = full
        f = full[full[ID_COL].isin(set(keep_ids))].reset_index(drop=True)
        fdir = conf.CS_DIR / 'input' / 'disease_signature_2025' / (d + FILT_TAG)
        fdir.mkdir(parents=True, exist_ok=True)
        f.to_csv(fdir / f'{d}{FILT_TAG}_mith3_pathways.tsv', sep='\t', index=False)
        filt_dis[d] = load_disease_signature(d + FILT_TAG, cs_input_dir=fdir, mith=True, pathway=True)
        retention.append({'disease': d, 'n_up_all': int((full[UOM] > 0).sum()), 'n_down_all': int((full[UOM] < 0).sum()),
                          'n_up_kept': int((f[UOM] > 0).sum()), 'n_down_kept': int((f[UOM] < 0).sum()),
                          'n_up_removed': int(((full[UOM] > 0) & ~full[ID_COL].isin(set(keep_ids))).sum()),
                          'n_down_removed': int(((full[UOM] < 0) & ~full[ID_COL].isin(set(keep_ids))).sum())})
    retention = pd.DataFrame(retention)
    retention.to_csv(OUT_DIR / 'step4_disease_retention.tsv', sep='\t', index=False)
    print(retention.to_string(index=False), flush=True)

    print('[2/7] known-answer checks: step 1 null, sign convention', flush=True)
    worst_null, _ = check_null_reproduces_step1()
    print(f'      unfiltered BRCA null vs step1_null_by_triplet.tsv: max |quantile diff| = {worst_null:.3g}', flush=True)
    if worst_null > 1e-6:
        raise SystemExit('step 1 null not reproduced')
    sign = check_sign(filt_dis)
    for d, (r_rev, r_same) in sign.items():
        print(f'      {d}: RGES(negated disease) = {r_rev:+.4f}, RGES(disease itself) = {r_same:+.4f}', flush=True)
        if not (r_rev < 0 < r_same):
            raise SystemExit('sign convention check failed')

    print('[3/7] reference mith_pw runs', flush=True)
    refs = reference_runs()
    jobs = make_jobs(refs)
    n_inst = sum(len(j['ids']) for j in jobs if j['mode'] == 'per_instance')
    print(f'      reference runs {len(refs)}; drug inputs {len(jobs)}; LINCS instances {n_inst}', flush=True)

    print('[4/7] timing probe', flush=True)
    probe = min((j for j in jobs if j['mode'] == 'per_instance'), key=lambda j: abs(len(j['ids']) - 300))
    pr = process_drug_input(probe, keep_ids, canon_ids, dis_full, filt_dis, True)
    per_pair = pr['elapsed'] / (len(probe['ids']) * len(probe['diseases']))
    n_pairs = sum(len(j['ids']) * len(j['diseases']) for j in jobs)
    proj_min = per_pair * n_pairs / N_WORKERS / 60
    n_lines_wait = len({j['drug_run'] for j in jobs})
    print(f'      {probe["drug_run"]}: {len(probe["ids"])} rows x {len(probe["diseases"])} diseases in '
          f'{pr["elapsed"]:.1f} s ({per_pair * 1e3:.1f} ms per pair); {n_pairs} pairs -> projected compute '
          f'{proj_min:.1f} min on {N_WORKERS} workers, then about {n_lines_wait} min of minute-staggered writes',
          flush=True)
    if proj_min > MAX_COMPUTE_MIN:
        raise SystemExit(f'projected compute {proj_min:.0f} min > {MAX_COMPUTE_MIN} min: stop and ask')

    print('[5/7] scoring all drug inputs', flush=True)
    rest = [j for j in jobs if j is not probe]
    results = [pr] + Parallel(n_jobs=N_WORKERS, verbose=5)(
        delayed(process_drug_input)(j, keep_ids, canon_ids, dis_full, filt_dis, j['mode'] == 'per_instance')
        for j in rest)
    print(f'      drug files with a different row order: {sum(r["n_order_mismatch"] for r in results)}', flush=True)

    # promiscuity over the LINCS instances (each instance counted once)
    tot = {k: np.zeros(len(canon_ids), int) for k in ('abs', 'pos', 'neg', 'zero')}
    n_lincs = 0
    for r in results:
        if r['cnt'] is not None:
            n_lincs += r['n_inst']
            for k in tot:
                tot[k] += r['cnt'][k]
    cat['lincs_n_instances'] = n_lincs
    cat['lincs_frac_top5_abs'] = tot['abs'] / n_lincs
    cat['lincs_frac_top5_pos'] = tot['pos'] / n_lincs
    cat['lincs_frac_bottom5_neg'] = tot['neg'] / n_lincs
    cat['lincs_frac_zero'] = tot['zero'] / n_lincs
    cat['sens_promiscuous'] = cat['lincs_frac_top5_abs'] > PROMISCUITY_FLAG
    cat.to_csv(OUT_DIR / 'mithril_pathway_filter_audit.tsv', sep='\t', index=False, float_format='%.6g')

    print('[6/7] reproduction check, null p-values and BH', flush=True)
    ref_by = {(r['disease'], r['drug_run']): r for r in refs}
    trips = sorted({res[t] for r in results for res in r['res'].values() for t in ('trip_filt', 'trip_full')})
    nulls = Parallel(n_jobs=min(N_WORKERS, len(trips)))(
        delayed(null_draws)(t[0], t[1], t[2], N_DRAWS, SEED) for t in trips)
    null_sorted = {t: np.sort(np.abs(x)) for t, x in zip(trips, nulls)}
    runs, outputs = [], []
    for r in results:
        job = r['job']
        for d, res in r['res'].items():
            ref = ref_by[(d, job['drug_run'])]
            df = res['df']
            diff1 = float(np.abs(df['cs_unfiltered'].to_numpy() - ref['stored']).max())
            diff0 = float(np.abs(df['cs_unfiltered_0based'].to_numpy() - ref['stored']).max())
            conv = '1-based' if diff1 <= CHECK_TOL else ('0-based' if diff0 <= CHECK_TOL else 'none')
            srt_full = null_sorted[res['trip_full']]
            k_full = len(srt_full) - np.searchsorted(srt_full, np.abs(df['cs_unfiltered'].to_numpy()), side='right')
            srt = null_sorted[res['trip_filt']]
            obs = np.abs(df['connectivity_score'].to_numpy())
            kk = len(srt) - np.searchsorted(srt, obs, side='right')
            df['cs_p_value'] = kk / N_DRAWS
            df['cs_p_k_N100k'] = kk
            df['cs_p_adj_bh_N100k'] = bh((kk + 1) / (N_DRAWS + 1))
            df['n_null_draws'] = N_DRAWS
            rho = stats.spearmanr(df['cs_unfiltered'], df['connectivity_score'])[0]
            runs.append({
                'mode': job['mode'], 'disease': d, 'drug_run_id': job['drug_run'],
                'ref_cs_run_id': ref['ref_cs_run_id'], 'n_rows': len(df),
                's_up_all': res['trip_full'][0], 's_down_all': res['trip_full'][1], 'r_all': res['trip_full'][2],
                's_up_filt': res['trip_filt'][0], 's_down_filt': res['trip_filt'][1], 'r_filt': res['trip_filt'][2],
                'max_abs_diff_unfiltered_vs_stored_1based': diff1,
                'max_abs_diff_unfiltered_vs_stored_0based': diff0,
                'ref_reproduced_with': conv,
                'frac_p0_N100k_unfilt_1based': float((k_full == 0).mean()),
                'n_bh05_N100k_unfilt_1based': int((bh((k_full + 1) / (N_DRAWS + 1)) <= ALPHA).sum()),
                'spearman_filt_vs_unfilt': float(rho),
                'frac_sign_agree': float((np.sign(df['cs_unfiltered']) == np.sign(df['connectivity_score'])).mean()),
                'frac_p0_N100k': float((kk == 0).mean()),
                'frac_bh05_N100k': float((df['cs_p_adj_bh_N100k'] <= ALPHA).mean()),
                'n_kept_bh05_N100k': int((df['cs_p_adj_bh_N100k'] <= ALPHA).sum()),
                'elapsed_sec': r['elapsed']})
            outputs.append((job, d, ref, df, res, r))
    runs = pd.DataFrame(runs)
    print('      stored mith_pw runs reproduced (unfiltered, same code) with KS positions:',
          runs['ref_reproduced_with'].value_counts().to_dict(), flush=True)
    if (runs['ref_reproduced_with'] == 'none').any():
        runs.to_csv(OUT_DIR / 'step4_mith_pw_filt_runs.tsv', sep='\t', index=False, float_format='%.6g')
        raise SystemExit('stored mith_pw scores not reproduced: nothing written')

    base = pd.read_csv(OUT_DIR / 'step1_mc_null_saturation_100k.tsv', sep='\t')
    base = base[base['config'] == 'mith_pw'].set_index(['mode', 'disease'])
    nan_base = pd.Series({'frac_p0_N100k': np.nan, 'frac_bh05_N100k': np.nan, 'n_kept_bh05_N100k': -1})
    summ = []
    for (mode, d), g in runs.groupby(['mode', 'disease'], sort=False):
        b = base.loc[(mode, d)] if (mode, d) in base.index else nan_base
        n = g['n_rows'].sum()
        summ.append({'mode': mode, 'disease': d, 'n_runs': len(g), 'n_rows': int(n),
                     'triplet_filt': ';'.join(sorted({f'{a}|{b_}|{c}' for a, b_, c in
                                                      zip(g['s_up_filt'], g['s_down_filt'], g['r_filt'])})),
                     'frac_p0_N100k_unfilt_step1': float(b['frac_p0_N100k']),
                     'frac_p0_N100k_filt': float((g['frac_p0_N100k'] * g['n_rows']).sum() / n),
                     'frac_bh05_N100k_unfilt_step1': float(b['frac_bh05_N100k']),
                     'frac_bh05_N100k_filt': float(g['n_kept_bh05_N100k'].sum() / n),
                     'n_kept_bh05_N100k_unfilt_step1': int(b['n_kept_bh05_N100k']),
                     'n_kept_bh05_N100k_filt': int(g['n_kept_bh05_N100k'].sum()),
                     'frac_p0_N100k_unfilt_1based': float((g['frac_p0_N100k_unfilt_1based'] * g['n_rows']).sum() / n),
                     'frac_bh05_N100k_unfilt_1based': float(g['n_bh05_N100k_unfilt_1based'].sum() / n),
                     'ref_reproduced_with': ';'.join(sorted(set(g['ref_reproduced_with']))),
                     'median_spearman_filt_vs_unfilt': float(g['spearman_filt_vs_unfilt'].median()),
                     'min_spearman_filt_vs_unfilt': float(g['spearman_filt_vs_unfilt'].min())})
    pd.DataFrame(summ).to_csv(OUT_DIR / 'step4_mith_pw_filt_null_summary.tsv', sep='\t', index=False,
                              float_format='%.6g')
    plot_audit(cat)

    if not WRITE_RUNS:
        runs.to_csv(OUT_DIR / 'step4_mith_pw_filt_runs.tsv', sep='\t', index=False, float_format='%.6g')
        print('WRITE_RUNS = False: no CS run written', flush=True)
        return

    print('[7/7] writing CS runs (one minute per drug input)', flush=True)
    log = pd.read_csv(conf.cs_log_filename, sep='\t')
    done = set(zip(log['disease_run_id'], log['drug_run_id'].astype(str), log['CS_METHOD'].astype(str)))
    by_drug = defaultdict(list)
    for o in outputs:
        by_drug[o[0]['drug_run']].append(o)
    run_ids = {}
    last_minute = None
    for drug_run, outs in by_drug.items():
        todo = [o for o in outs if (o[1] + FILT_TAG, drug_run, CS_METHOD) not in done]
        if not todo:
            continue
        while datetime.now().strftime('%d%m%Y%H%M') == last_minute:
            time.sleep(5)
        now = datetime.now()
        last_minute = now.strftime('%d%m%Y%H%M')
        for job, d, ref, df, res, r in todo:
            drun = d + FILT_TAG
            cs_out = conf.CS_DIR / 'output' / drun
            cs_out.mkdir(parents=True, exist_ok=True)
            rid = f'{now:%d_%m_%Y_%H_%M}_{CONFIG_LABEL}_{CS_METHOD}_connectivity_score'
            path = cs_out / f'{rid}.tsv'
            if path.exists():
                raise SystemExit(f'{path} exists')
            id_col = ref['id_col']
            o = pd.DataFrame({'disease': drun, id_col: df['sid']})
            for c in ['connectivity_score', 'cs_p_value', 'pearson', 'pearson_p_value', 'spearman',
                      'spearman_p_value', 'cos_sim']:
                o[c] = df[c].to_numpy()
            if id_col == 'LINCS_id':
                o = add_pert_id_to_cs(conf.lincs_metadata_path, o)
            for c in ['cs_p_k_N100k', 'cs_p_adj_bh_N100k', 'n_null_draws']:
                o[c] = df[c].to_numpy()
            o.to_csv(path, sep='\t', index=False)
            append_run_metadata(conf.cs_log_filename, {
                'cs_run_id': rid, 'timestamp': now.strftime('%Y-%m-%d %H:%M:%S'), 'hostname': socket.gethostname(),
                'disease_run_id': drun, 'drug_run_id': drug_run, 'mith': 1, 'cs_on_LM': 0, 'CS_ON_PATHWAYS': 1,
                'drug_collapsed_before_cs': int(job['mode'] == 'tsr'), 'rank_on': 'magnitude',
                'drug_id_col': ID_COL, 'disease_id_col': ID_COL, 'drug_value_col': UOM, 'drug_pval_col': PCOL,
                'disease_value_col': UOM, 'disease_pval_col': PCOL, 'n_drugs_total': len(df), 'n_results_rows': len(o),
                'n_disease_genes_before_common': res['n_dis_filt'], 'n_drug_genes_before_common': len(canon_ids),
                'n_disease_genes_after_second_lm': None, 'n_drug_genes_after_second_lm': None,
                'n_disease_genes_after_common': res['n_dis_filt'], 'n_drug_genes_after_common': res['trip_filt'][2],
                'n_jobs': N_WORKERS, 'elapsed_sec_total': r['elapsed'],
                'drug_input_dir': str(conf.CS_DIR / 'input' / 'drug_signature_2025' / drug_run),
                'disease_input_dir': str(conf.CS_DIR / 'input' / 'disease_signature_2025' / drun),
                'output_file': str(path), 'CS_METHOD': CS_METHOD})
            run_ids[(d, drug_run)] = rid
            print(f'      {drun} {drug_run}: {rid} ({len(o)} rows)', flush=True)
    runs['cs_run_id'] = [run_ids.get((d, dr), '') for d, dr in zip(runs['disease'], runs['drug_run_id'])]
    runs['disease_run_id'] = runs['disease'] + FILT_TAG
    runs.to_csv(OUT_DIR / 'step4_mith_pw_filt_runs.tsv', sep='\t', index=False, float_format='%.6g')
    print('done:', OUT_DIR, flush=True)


def plot_audit(cat):
    """Node-count distribution with the threshold, and LINCS promiscuity against node count."""
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    ax = axes[0]
    ax.grid(True, linestyle='--', color='0.8')
    edges = np.logspace(np.log10(2), np.log10(cat['n_nodes'].max() + 1), 50)
    for db, col in [('Reactome', 'tab:blue'), ('KEGG', 'tab:orange')]:
        ax.hist(cat.loc[cat['database'] == db, 'n_nodes'], bins=edges, color=col, alpha=0.6, label=db)
    ax.axvline(MAX_NODES, color='k', ls='--', lw=1, label=f'{MAX_NODES} nodes')
    ax.set_xscale('log')
    ax.set_xlabel('nodes per pathway (MITHrIL repository)')
    ax.set_ylabel('pathways')
    ax.legend(fontsize=8)
    ax = axes[1]
    ax.grid(True, linestyle='--', color='0.8')
    k = cat[~cat['excluded']]
    x = cat[cat['excluded']]
    ax.scatter(k['n_nodes'], k['lincs_frac_top5_abs'], s=6, color='0.5', alpha=0.6, label='kept')
    ax.scatter(x['n_nodes'], x['lincs_frac_top5_abs'], s=12, color='tab:red', label='excluded')
    ax.axhline(TOP_FRAC, color='k', ls=':', lw=1, label='chance (0.05)')
    ax.set_xscale('log')
    ax.set_xlabel('nodes per pathway')
    ax.set_ylabel('fraction of LINCS instances in top 5% |CA|')
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(IMG_DIR / 'step4_pathway_nodes_promiscuity.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    sys.exit(main())

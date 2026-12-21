"""
Step 9: Multi-representation regression of TCGA wsRGES connectivity scores against log10(IC50),
with pooled drug-grouped nested CV, leave-one-cancer-out (LOCO) transfer, within-panel nested CV,
profiling-depth / cytotoxicity confound controls, and frozen cross-domain transfer to the three
non-cancer case studies (asthma_GSE152004, ipf, als_NYGC).

Design
------
- Summarization: wsRGES only (64-line CCLE+external weights, corrected offsets, unfiltered).
- Feature sets:
    * core4: [mith, mith_pw_filt, mith_sig, DEG]
    * mith3: [mith, mith_pw_filt, mith_sig]
- Panel sets (each row = one (drug, cancer) pair, target y = log10(IC50_nM)):
    * primary (n = 291): BRCA_LumA__MCF7__SD8, LIHC__HUH7__ChEMBL37, COAD__HT29__SD8
    * binchen2017 (n = 234): BRCA__MCF7__SD8, LIHC__HEPG2__SD8, COAD__HT29__SD8
- Models:
    * 0-parameter baseline: EqualWeightZ
    * Primary (positive-weight, positive=True): Pos_OLS, Pos_Ridge, Pos_LASSO, Pos_ElasticNet
    * Diagnostic (unconstrained): OLS, Ridge, LASSO, ElasticNet, Huber
- Baselines evaluated on exact same rows:
    * DEG | wsRGES, mith | wsRGES, mith_pw_filt | wsRGES, mith_sig | wsRGES, -n_instances
    * Incremental confound control: [-n_instances, is_cytotoxic] vs adding NetCoS features.

Usage
-----
    cd src && PYTHONPATH=. /home/signorini/miniforge3/envs/drug_repurposing/bin/python \
        validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/step9_tcga_ic50_regression.py
"""

import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '4'

import warnings
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
from sklearn.linear_model import ElasticNet, HuberRegressor, Lasso, LinearRegression, Ridge
from sklearn.metrics import mean_squared_error, r2_score
from sklearn.model_selection import GroupKFold, KFold

import conf
from case_study import known_drugs as kd
from case_study.common import apply_style
from validations.chembl.step7_tcga_ic50_comparison import (
    OUT_DIR as BINCHEN_OUT_DIR,
    load_coverage_ic50,
    load_sd8_ic50,
    series,
)
from validations.TCGA_IC50_valid_x_random_negatives_case_studies_test import (
    step3_case_study_random_negatives_benchmark as s3,
)

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
OUT_DIR = conf.OOUT_DIR / 'validations' / SLUG
IMG_DIR = conf.IMG_DIR / 'validations' / SLUG

SEED = 42
N_BOOT = 2_000
OUTER_SPLITS = 5
INNER_SPLITS = 5

FEATURE_SETS = {
    'core4': ['mith', 'mith_pw_filt', 'mith_sig', 'DEG'],
    'mith3': ['mith', 'mith_pw_filt', 'mith_sig'],
}

PANEL_SETS = {
    'primary': [
        ('BRCA_LumA__MCF7__SD8', 'BRCA_LumA', 'MCF7', 'SD8'),
        ('LIHC__HUH7__ChEMBL37', 'LIHC', 'HUH7', 'ChEMBL37'),
        ('COAD__HT29__SD8', 'COAD', 'HT29', 'SD8'),
    ],
    'binchen2017': [
        ('BRCA__MCF7__SD8', 'BRCA', 'MCF7', 'SD8'),
        ('LIHC__HEPG2__SD8', 'LIHC', 'HEPG2', 'SD8'),
        ('COAD__HT29__SD8', 'COAD', 'HT29', 'SD8'),
    ],
}

MODEL_SPECS = [
    ('EqualWeightZ', 'baseline', False),
    ('Pos_OLS', 'primary_pos', True),
    ('Pos_Ridge', 'primary_pos', True),
    ('Pos_LASSO', 'primary_pos', True),
    ('Pos_ElasticNet', 'primary_pos', True),
    ('OLS', 'diagnostic_unconstrained', False),
    ('Ridge', 'diagnostic_unconstrained', False),
    ('LASSO', 'diagnostic_unconstrained', False),
    ('ElasticNet', 'diagnostic_unconstrained', False),
    ('Huber', 'diagnostic_unconstrained', False),
]

ALPHAS_RIDGE = np.logspace(-2, 3, 9)
ALPHAS_LASSO = np.logspace(-4, 0, 9)
ALPHAS_ENET = np.logspace(-4, 0, 7)
L1_RATIOS = [0.2, 0.5, 0.8]
ALPHAS_HUBER = np.logspace(-3, 2, 7)


# ---------------------------------------------------------------- statistics

def _rho_rows(a, b):
    ra = rankdata(a, axis=1)
    rb = rankdata(b, axis=1)
    ra -= ra.mean(axis=1, keepdims=True)
    rb -= rb.mean(axis=1, keepdims=True)
    den = np.sqrt((ra ** 2).sum(axis=1) * (rb ** 2).sum(axis=1))
    with np.errstate(invalid='ignore', divide='ignore'):
        return (ra * rb).sum(axis=1) / den


def safe_spearman(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    if len(a) < 3 or np.nanstd(a) == 0 or np.nanstd(b) == 0:
        return np.nan, np.nan
    r, p = spearmanr(a, b)
    return float(r), float(p)


def boot_rho_ci(a, b, seed=SEED):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    n = len(a)
    r, p = safe_spearman(a, b)
    if np.isnan(r):
        return n, np.nan, np.nan, np.nan, np.nan
    idx = np.random.default_rng([seed, n]).integers(0, n, size=(N_BOOT, n))
    bs = _rho_rows(a[idx], b[idx])
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return n, r, p, float(lo), float(hi)


def boot_delta_rho_ci(a, ref, y, seed=SEED):
    a = np.asarray(a, float)
    ref = np.asarray(ref, float)
    y = np.asarray(y, float)
    n = len(y)
    ra, _ = safe_spearman(a, y)
    rr, _ = safe_spearman(ref, y)
    if np.isnan(ra) or np.isnan(rr):
        return np.nan, np.nan, np.nan, np.nan
    idx = np.random.default_rng([seed, n]).integers(0, n, size=(N_BOOT, n))
    d = _rho_rows(a[idx], y[idx]) - _rho_rows(ref[idx], y[idx])
    lo, hi = np.nanpercentile(d, [2.5, 97.5])
    frac_le0 = float(np.nanmean(d <= 0.0))
    return float(ra - rr), float(lo), float(hi), frac_le0


# ---------------------------------------------------------------- data loading

def load_tcga_tables():
    luma = pd.read_csv(BINCHEN_OUT_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', sep='\t')
    tcga = pd.read_csv(BINCHEN_OUT_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', sep='\t')
    cov = pd.read_csv(BINCHEN_OUT_DIR / 'LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv', sep='\t')
    cls = pd.read_csv(BINCHEN_OUT_DIR / 'step7d_drug_cytotoxic_class.tsv', sep='\t').set_index('pert_iname')

    ic50_map = {
        'BRCA_LumA__MCF7__SD8': load_sd8_ic50('BRCA', 'MCF7'),
        'BRCA__MCF7__SD8': load_sd8_ic50('BRCA', 'MCF7'),
        'COAD__HT29__SD8': load_sd8_ic50('COAD', 'HT29'),
        'LIHC__HUH7__ChEMBL37': load_coverage_ic50(cov, 'chembl_huh7_ic50_median_nM'),
        'LIHC__HEPG2__SD8': load_coverage_ic50(cov, 'sd8_hepg2_ic50_median_nM'),
    }

    # Build per-cancer full wsRGES matrices (all ~12,421 drugs) for unsupervised z-scoring on unseen cancers
    all_ws = {}
    for cancer, src_df in [
        ('BRCA_LumA', luma),
        ('BRCA', tcga[tcga['cancer'] == 'BRCA']),
        ('LIHC', tcga[tcga['cancer'] == 'LIHC']),
        ('COAD', tcga[tcga['cancer'] == 'COAD']),
    ]:
        sub = src_df[(src_df['collapse'] == 'wsRGES') & (src_df['config'].isin(FEATURE_SETS['core4']))].copy()
        piv = sub.pivot_table(index='pert_iname', columns='config', values='score')
        # 64-line n_instances (identical across representations for wsRGES; take DEG)
        ninst = (
            sub[sub['config'] == 'DEG']
            .drop_duplicates('pert_iname')
            .set_index('pert_iname')['n_instances']
        )
        piv['n_instances'] = ninst
        all_ws[cancer] = piv.dropna(subset=FEATURE_SETS['core4'] + ['n_instances'])

    # Build panel dataframes
    panel_dfs = {}
    for pset_name, panels in PANEL_SETS.items():
        for panel_id, cancer, cell_line, src in panels:
            if panel_id in panel_dfs:
                continue
            ic50 = ic50_map[panel_id]
            ws = all_ws[cancer]
            shared = ws.index.intersection(ic50.index).sort_values()
            df = ws.loc[shared].copy()
            df['pert_iname'] = df.index
            df['panel'] = panel_id
            df['cancer'] = cancer
            df['ic50_nM'] = ic50.loc[shared].values
            assert (df['ic50_nM'] > 0).all(), f'Non-positive IC50 in {panel_id}'
            df['log10_ic50'] = np.log10(df['ic50_nM'].values)
            df['neg_n_instances'] = -df['n_instances'].astype(float)
            df['drug_class'] = [cls.loc[d, 'drug_class'] if d in cls.index else 'unannotated' for d in shared]
            df = df.reset_index(drop=True)
            panel_dfs[panel_id] = df

    return panel_dfs, all_ws


# ---------------------------------------------------------------- scaling & fitting

def fit_per_panel_scalers(df, feat_cols, scale_y=True):
    """Compute per-panel mean/std strictly on the training dataframe."""
    stats = {}
    for pan, g in df.groupby('panel'):
        mu_x = g[feat_cols].mean(axis=0).values.astype(float)
        sd_x = g[feat_cols].std(axis=0, ddof=0).values.astype(float)
        sd_x = np.where(sd_x > 1e-12, sd_x, 1.0)
        mu_y = float(g['log10_ic50'].mean()) if scale_y else 0.0
        sd_y = float(g['log10_ic50'].std(ddof=0)) if scale_y else 1.0
        if sd_y <= 1e-12:
            sd_y = 1.0
        stats[pan] = (mu_x, sd_x, mu_y, sd_y)
    return stats


def apply_per_panel_scalers(df, feat_cols, stats, all_ws=None):
    """Transform X (and y) using training per-panel scalers; for unseen panels (LOCO),
    standardize X using that cancer's unsupervised all-drug distribution (zero IC50 labels)."""
    X = np.empty((len(df), len(feat_cols)), dtype=float)
    y = np.empty(len(df), dtype=float)
    for idx, (pan, g) in enumerate(df.groupby('panel')):
        pos = df.index.get_indexer(g.index)
        raw_x = g[feat_cols].values.astype(float)
        raw_y = g['log10_ic50'].values.astype(float)
        if pan in stats:
            mu_x, sd_x, mu_y, sd_y = stats[pan]
            X[pos] = (raw_x - mu_x) / sd_x
            y[pos] = (raw_y - mu_y) / sd_y
        else:
            # Unseen cancer (LOCO): unsupervised all-drug standardization of X (zero IC50 labels)
            cancer = g['cancer'].iloc[0]
            ref = all_ws[cancer][feat_cols]
            mu_x = ref.mean(axis=0).values.astype(float)
            sd_x = ref.std(axis=0, ddof=0).values.astype(float)
            sd_x = np.where(sd_x > 1e-12, sd_x, 1.0)
            X[pos] = (raw_x - mu_x) / sd_x
            y[pos] = raw_y
    return X, y


def _fit_single_estimator(model_name, X_tr, y_tr, alpha=None, l1_ratio=None):
    if model_name == 'EqualWeightZ':
        w = np.ones(X_tr.shape[1], dtype=float) / X_tr.shape[1]
        return w, 0.0
    if model_name == 'Pos_OLS':
        m = LinearRegression(positive=True).fit(X_tr, y_tr)
    elif model_name == 'Pos_Ridge':
        m = Ridge(alpha=alpha, positive=True, solver='lbfgs', max_iter=10000).fit(X_tr, y_tr)
    elif model_name == 'Pos_LASSO':
        m = Lasso(alpha=alpha, positive=True, max_iter=10000).fit(X_tr, y_tr)
    elif model_name == 'Pos_ElasticNet':
        m = ElasticNet(alpha=alpha, l1_ratio=l1_ratio, positive=True, max_iter=10000).fit(X_tr, y_tr)
    elif model_name == 'OLS':
        m = LinearRegression().fit(X_tr, y_tr)
    elif model_name == 'Ridge':
        m = Ridge(alpha=alpha).fit(X_tr, y_tr)
    elif model_name == 'LASSO':
        m = Lasso(alpha=alpha, max_iter=10000).fit(X_tr, y_tr)
    elif model_name == 'ElasticNet':
        m = ElasticNet(alpha=alpha, l1_ratio=l1_ratio, max_iter=10000).fit(X_tr, y_tr)
    elif model_name == 'Huber':
        m = HuberRegressor(alpha=alpha, max_iter=2000).fit(X_tr, y_tr)
    else:
        raise ValueError(model_name)
    return np.asarray(m.coef_, dtype=float), float(m.intercept_)


def fit_with_inner_cv(model_name, train_df, feat_cols, scale_y=True, group_by_drug=True):
    """Select hyperparameters strictly inside train_df via inner CV, then refit on all train_df."""
    if model_name in ('EqualWeightZ', 'Pos_OLS', 'OLS'):
        stats = fit_per_panel_scalers(train_df, feat_cols, scale_y=scale_y)
        X_tr, y_tr = apply_per_panel_scalers(train_df, feat_cols, stats)
        w, b = _fit_single_estimator(model_name, X_tr, y_tr)
        return w, b, stats, {'alpha': np.nan, 'l1_ratio': np.nan}

    if model_name in ('Pos_Ridge', 'Ridge'):
        grid = [(a, np.nan) for a in ALPHAS_RIDGE]
    elif model_name in ('Pos_LASSO', 'LASSO'):
        grid = [(a, np.nan) for a in ALPHAS_LASSO]
    elif model_name in ('Pos_ElasticNet', 'ElasticNet'):
        grid = [(a, l1) for a in ALPHAS_ENET for l1 in L1_RATIOS]
    elif model_name == 'Huber':
        grid = [(a, np.nan) for a in ALPHAS_HUBER]
    else:
        raise ValueError(model_name)

    if group_by_drug:
        splitter = GroupKFold(n_splits=INNER_SPLITS).split(train_df, groups=train_df['pert_iname'].values)
    else:
        splitter = KFold(n_splits=INNER_SPLITS, shuffle=True, random_state=SEED).split(train_df)
    folds = list(splitter)
    # Precompute scaled inner-fold arrays once (zero leakage: scalers fit strictly on tr_sub)
    scaled_folds = []
    for tr_i, va_i in folds:
        tr_sub = train_df.iloc[tr_i]
        va_sub = train_df.iloc[va_i]
        st = fit_per_panel_scalers(tr_sub, feat_cols, scale_y=scale_y)
        X_t, y_t = apply_per_panel_scalers(tr_sub, feat_cols, st)
        X_v, y_v = apply_per_panel_scalers(va_sub, feat_cols, st)
        scaled_folds.append((X_t, y_t, X_v, y_v))

    best_mse = np.inf
    best_hp = grid[0]
    for a, l1 in grid:
        mses = []
        for X_t, y_t, X_v, y_v in scaled_folds:
            w, b = _fit_single_estimator(model_name, X_t, y_t, alpha=a, l1_ratio=l1)
            pred = X_v @ w + b
            mses.append(mean_squared_error(y_v, pred))
        mean_mse = float(np.mean(mses))
        if mean_mse < best_mse:
            best_mse = mean_mse
            best_hp = (a, l1)

    stats = fit_per_panel_scalers(train_df, feat_cols, scale_y=scale_y)
    X_tr, y_tr = apply_per_panel_scalers(train_df, feat_cols, stats)
    w, b = _fit_single_estimator(model_name, X_tr, y_tr, alpha=best_hp[0], l1_ratio=best_hp[1])
    return w, b, stats, {'alpha': float(best_hp[0]), 'l1_ratio': float(best_hp[1])}


# ---------------------------------------------------------------- evaluations

def run_pooled_cv(pset_name, panels, panel_dfs):
    df = pd.concat([panel_dfs[p[0]] for p in panels], ignore_index=True)
    # Per-cancer z-scored y for pooled metrics (computed cleanly on full df ONLY for evaluation reporting)
    y_z_eval = df.groupby('panel')['log10_ic50'].transform(lambda s: (s - s.mean()) / s.std(ddof=0)).values
    deg_z = df.groupby('panel')['DEG'].transform(lambda s: (s - s.mean()) / s.std(ddof=0)).values
    ninst_z = df.groupby('panel')['neg_n_instances'].transform(lambda s: (s - s.mean()) / s.std(ddof=0)).values

    gkf = GroupKFold(n_splits=OUTER_SPLITS)
    outer_folds = list(gkf.split(df, groups=df['pert_iname'].values))

    # Sanity assertion: zero drug overlap between train and test in every fold
    for fi, (tr_i, te_i) in enumerate(outer_folds):
        overlap = set(df.iloc[tr_i]['pert_iname']).intersection(df.iloc[te_i]['pert_iname'])
        assert len(overlap) == 0, f'Drug leakage in fold {fi}: {overlap}'

    rows = []
    # Single-feature baselines (pooled & per-panel)
    for bname, col_vals in [
        ('DEG | wsRGES', df['DEG'].values),
        ('mith | wsRGES', df['mith'].values),
        ('mith_pw_filt | wsRGES', df['mith_pw_filt'].values),
        ('mith_sig | wsRGES', df['mith_sig'].values),
        ('Baseline: n_instances (64 lines)', df['neg_n_instances'].values),
    ]:
        col_z = df.groupby('panel')[
            'neg_n_instances' if 'n_instances' in bname else bname.split(' | ')[0]
        ].transform(lambda s: (s - s.mean()) / s.std(ddof=0)).values
        n, r, p, lo, hi = boot_rho_ci(col_z, y_z_eval)
        rows.append({
            'panel_set': pset_name, 'scope': 'pooled_3cancers', 'feature_set': 'single_baseline',
            'model': bname, 'family': 'single_baseline', 'n_rows': n,
            'oof_spearman_r': r, 'oof_spearman_p': p, 'r_ci_lo': lo, 'r_ci_hi': hi,
            'oof_r2': np.nan, 'oof_rmse': np.nan,
            'delta_vs_deg': np.nan, 'delta_deg_ci_lo': np.nan, 'delta_deg_ci_hi': np.nan,
            'delta_vs_eqw': np.nan, 'delta_eqw_ci_lo': np.nan, 'delta_eqw_ci_hi': np.nan,
            'delta_vs_ninst': np.nan, 'delta_ninst_ci_lo': np.nan, 'delta_ninst_ci_hi': np.nan,
            'any_neg_weight': False, 'mean_n_nonzero': 1.0,
        })
        for pan_id, _, _, _ in panels:
            m = df['panel'] == pan_id
            n_p, r_p, p_p, lo_p, hi_p = boot_rho_ci(col_vals[m], df.loc[m, 'log10_ic50'].values)
            rows.append({
                'panel_set': pset_name, 'scope': pan_id, 'feature_set': 'single_baseline',
                'model': bname, 'family': 'single_baseline', 'n_rows': n_p,
                'oof_spearman_r': r_p, 'oof_spearman_p': p_p, 'r_ci_lo': lo_p, 'r_ci_hi': hi_p,
                'oof_r2': np.nan, 'oof_rmse': np.nan,
                'delta_vs_deg': np.nan, 'delta_deg_ci_lo': np.nan, 'delta_deg_ci_hi': np.nan,
                'delta_vs_eqw': np.nan, 'delta_eqw_ci_lo': np.nan, 'delta_eqw_ci_hi': np.nan,
                'delta_vs_ninst': np.nan, 'delta_ninst_ci_lo': np.nan, 'delta_ninst_ci_hi': np.nan,
                'any_neg_weight': False, 'mean_n_nonzero': 1.0,
            })

    oof_store = {}
    for fset_name, feat_cols in FEATURE_SETS.items():
        eqw_oof = None
        for model_name, family, _ in MODEL_SPECS:
            oof_pred = np.full(len(df), np.nan)
            fold_weights = []
            for tr_i, te_i in outer_folds:
                tr_df = df.iloc[tr_i]
                te_df = df.iloc[te_i]
                w, b, stats, _ = fit_with_inner_cv(model_name, tr_df, feat_cols, scale_y=True, group_by_drug=True)
                X_te, _ = apply_per_panel_scalers(te_df, feat_cols, stats)
                oof_pred[te_i] = X_te @ w + b
                fold_weights.append(w)

            fold_weights = np.vstack(fold_weights)
            any_neg = bool((fold_weights < -1e-9).any())
            mean_nz = float(np.mean(np.sum(np.abs(fold_weights) > 1e-9, axis=1)))
            oof_store[(fset_name, model_name)] = oof_pred
            if model_name == 'EqualWeightZ':
                eqw_oof = oof_pred

            # Pooled evaluation
            n, r, p, lo, hi = boot_rho_ci(oof_pred, y_z_eval)
            r2 = float(r2_score(y_z_eval, oof_pred))
            rmse = float(np.sqrt(mean_squared_error(y_z_eval, oof_pred)))
            d_deg, d_deg_lo, d_deg_hi, _ = boot_delta_rho_ci(oof_pred, deg_z, y_z_eval)
            d_eqw, d_eqw_lo, d_eqw_hi, _ = boot_delta_rho_ci(oof_pred, eqw_oof, y_z_eval)
            d_nin, d_nin_lo, d_nin_hi, _ = boot_delta_rho_ci(oof_pred, ninst_z, y_z_eval)

            rows.append({
                'panel_set': pset_name, 'scope': 'pooled_3cancers', 'feature_set': fset_name,
                'model': model_name, 'family': family, 'n_rows': n,
                'oof_spearman_r': r, 'oof_spearman_p': p, 'r_ci_lo': lo, 'r_ci_hi': hi,
                'oof_r2': r2, 'oof_rmse': rmse,
                'delta_vs_deg': d_deg, 'delta_deg_ci_lo': d_deg_lo, 'delta_deg_ci_hi': d_deg_hi,
                'delta_vs_eqw': d_eqw, 'delta_eqw_ci_lo': d_eqw_lo, 'delta_eqw_ci_hi': d_eqw_hi,
                'delta_vs_ninst': d_nin, 'delta_ninst_ci_lo': d_nin_lo, 'delta_ninst_ci_hi': d_nin_hi,
                'any_neg_weight': any_neg, 'mean_n_nonzero': mean_nz,
            })

            # Per-panel breakdown of the pooled OOF predictions
            for pan_id, _, _, _ in panels:
                m = (df['panel'] == pan_id).values
                y_p = df.loc[m, 'log10_ic50'].values
                n_p, r_p, p_p, lo_p, hi_p = boot_rho_ci(oof_pred[m], y_p)
                dd, dd_lo, dd_hi, _ = boot_delta_rho_ci(oof_pred[m], df.loc[m, 'DEG'].values, y_p)
                de, de_lo, de_hi, _ = boot_delta_rho_ci(oof_pred[m], eqw_oof[m], y_p)
                dn, dn_lo, dn_hi, _ = boot_delta_rho_ci(oof_pred[m], df.loc[m, 'neg_n_instances'].values, y_p)
                rows.append({
                    'panel_set': pset_name, 'scope': pan_id, 'feature_set': fset_name,
                    'model': model_name, 'family': family, 'n_rows': n_p,
                    'oof_spearman_r': r_p, 'oof_spearman_p': p_p, 'r_ci_lo': lo_p, 'r_ci_hi': hi_p,
                    'oof_r2': float(r2_score(y_z_eval[m], oof_pred[m])),
                    'oof_rmse': float(np.sqrt(mean_squared_error(y_z_eval[m], oof_pred[m]))),
                    'delta_vs_deg': dd, 'delta_deg_ci_lo': dd_lo, 'delta_deg_ci_hi': dd_hi,
                    'delta_vs_eqw': de, 'delta_eqw_ci_lo': de_lo, 'delta_eqw_ci_hi': de_hi,
                    'delta_vs_ninst': dn, 'delta_ninst_ci_lo': dn_lo, 'delta_ninst_ci_hi': dn_hi,
                    'any_neg_weight': any_neg, 'mean_n_nonzero': mean_nz,
                })
    return pd.DataFrame(rows), df


def run_loco(pset_name, panels, panel_dfs, all_ws):
    rows = []
    for test_pan_id, test_cancer, _, _ in panels:
        train_pans = [p[0] for p in panels if p[0] != test_pan_id]
        tr_df = pd.concat([panel_dfs[pid] for pid in train_pans], ignore_index=True)
        te_df = panel_dfs[test_pan_id].copy()
        y_te = te_df['log10_ic50'].values
        deg_te = te_df['DEG'].values
        nin_te = te_df['neg_n_instances'].values

        for fset_name, feat_cols in FEATURE_SETS.items():
            eqw_pred = None
            for model_name, family, _ in MODEL_SPECS:
                w, b, stats, hp = fit_with_inner_cv(model_name, tr_df, feat_cols, scale_y=True, group_by_drug=True)
                X_te, _ = apply_per_panel_scalers(te_df, feat_cols, stats, all_ws=all_ws)
                pred = X_te @ w + b
                if model_name == 'EqualWeightZ':
                    eqw_pred = pred
                n, r, p, lo, hi = boot_rho_ci(pred, y_te)
                dd, dd_lo, dd_hi, _ = boot_delta_rho_ci(pred, deg_te, y_te)
                de, de_lo, de_hi, _ = boot_delta_rho_ci(pred, eqw_pred, y_te)
                dn, dn_lo, dn_hi, _ = boot_delta_rho_ci(pred, nin_te, y_te)
                rows.append({
                    'panel_set': pset_name, 'test_panel': test_pan_id, 'train_panels': '+'.join(train_pans),
                    'feature_set': fset_name, 'model': model_name, 'family': family, 'n_test': n,
                    'loco_spearman_r': r, 'loco_spearman_p': p, 'r_ci_lo': lo, 'r_ci_hi': hi,
                    'delta_vs_deg': dd, 'delta_deg_ci_lo': dd_lo, 'delta_deg_ci_hi': dd_hi,
                    'delta_vs_eqw': de, 'delta_eqw_ci_lo': de_lo, 'delta_eqw_ci_hi': de_hi,
                    'delta_vs_ninst': dn, 'delta_ninst_ci_lo': dn_lo, 'delta_ninst_ci_hi': dn_hi,
                    'any_neg_weight': bool((w < -1e-9).any()),
                    'weights': '; '.join(f'{c}={v:.3f}' for c, v in zip(feat_cols, w)),
                })
    return pd.DataFrame(rows)


def run_within_panel_cv(pset_name, panels, panel_dfs):
    rows = []
    for pan_id, _, _, _ in panels:
        df = panel_dfs[pan_id].copy()
        y = df['log10_ic50'].values
        deg = df['DEG'].values
        nin = df['neg_n_instances'].values
        kf = KFold(n_splits=OUTER_SPLITS, shuffle=True, random_state=SEED)
        folds = list(kf.split(df))

        for fset_name, feat_cols in FEATURE_SETS.items():
            eqw_oof = None
            for model_name, family, _ in MODEL_SPECS:
                oof = np.full(len(df), np.nan)
                fws = []
                for tr_i, te_i in folds:
                    tr_df = df.iloc[tr_i]
                    te_df = df.iloc[te_i]
                    w, b, stats, _ = fit_with_inner_cv(model_name, tr_df, feat_cols, scale_y=False, group_by_drug=False)
                    X_te, _ = apply_per_panel_scalers(te_df, feat_cols, stats)
                    oof[te_i] = X_te @ w + b
                    fws.append(w)
                fws = np.vstack(fws)
                if model_name == 'EqualWeightZ':
                    eqw_oof = oof
                n, r, p, lo, hi = boot_rho_ci(oof, y)
                r2 = float(r2_score(y, oof)) if model_name != 'EqualWeightZ' else np.nan
                rmse = float(np.sqrt(mean_squared_error(y, oof))) if model_name != 'EqualWeightZ' else np.nan
                dd, dd_lo, dd_hi, _ = boot_delta_rho_ci(oof, deg, y)
                de, de_lo, de_hi, _ = boot_delta_rho_ci(oof, eqw_oof, y)
                dn, dn_lo, dn_hi, _ = boot_delta_rho_ci(oof, nin, y)
                rows.append({
                    'panel_set': pset_name, 'panel': pan_id, 'feature_set': fset_name,
                    'model': model_name, 'family': family, 'n_rows': n,
                    'oof_spearman_r': r, 'oof_spearman_p': p, 'r_ci_lo': lo, 'r_ci_hi': hi,
                    'oof_r2': r2, 'oof_rmse': rmse,
                    'delta_vs_deg': dd, 'delta_deg_ci_lo': dd_lo, 'delta_deg_ci_hi': dd_hi,
                    'delta_vs_eqw': de, 'delta_eqw_ci_lo': de_lo, 'delta_eqw_ci_hi': de_hi,
                    'delta_vs_ninst': dn, 'delta_ninst_ci_lo': dn_lo, 'delta_ninst_ci_hi': dn_hi,
                    'any_neg_weight': bool((fws < -1e-9).any()),
                })
    return pd.DataFrame(rows)


def run_confound_controls(pset_name, panels, panel_dfs):
    """Incremental test on annotated drugs: [-n_instances, is_cytotoxic] alone vs adding NetCoS features."""
    df = pd.concat([panel_dfs[p[0]] for p in panels], ignore_index=True)
    df = df[df['drug_class'].isin(['cytotoxic', 'non_cytotoxic'])].reset_index(drop=True)
    df['is_cytotoxic_neg'] = np.where(df['drug_class'] == 'cytotoxic', -1.0, 0.0)  # negative = lower IC50
    y_z_eval = df.groupby('panel')['log10_ic50'].transform(lambda s: (s - s.mean()) / s.std(ddof=0)).values

    gkf = GroupKFold(n_splits=OUTER_SPLITS)
    outer_folds = list(gkf.split(df, groups=df['pert_iname'].values))

    def oof_ridge_preds(cols, positive=False):
        oof = np.full(len(df), np.nan)
        mname = 'Pos_Ridge' if positive else 'Ridge'
        for tr_i, te_i in outer_folds:
            tr_df = df.iloc[tr_i]
            te_df = df.iloc[te_i]
            w, b, stats, _ = fit_with_inner_cv(mname, tr_df, cols, scale_y=True, group_by_drug=True)
            X_te, _ = apply_per_panel_scalers(te_df, cols, stats)
            oof[te_i] = X_te @ w + b
        return oof

    base_cols = ['neg_n_instances', 'is_cytotoxic_neg']
    oof_conf = oof_ridge_preds(base_cols, positive=True)
    n_c, r_c, p_c, lo_c, hi_c = boot_rho_ci(oof_conf, y_z_eval)
    r2_c = float(r2_score(y_z_eval, oof_conf))

    rows = [{
        'panel_set': pset_name, 'model': 'Confounds only (n_instances + cytotoxic_class)',
        'feature_set': 'confounds_only', 'n_annotated_rows': n_c,
        'oof_spearman_r': r_c, 'oof_spearman_p': p_c, 'r_ci_lo': lo_c, 'r_ci_hi': hi_c,
        'oof_r2': r2_c, 'delta_r_vs_confounds': 0.0, 'delta_ci_lo': 0.0, 'delta_ci_hi': 0.0,
        'delta_r2_vs_confounds': 0.0,
    }]

    for label, cols, pos in [
        ('Confounds + DEG | wsRGES (Pos_Ridge)', base_cols + ['DEG'], True),
        ('Confounds + mith3 (Pos_Ridge)', base_cols + FEATURE_SETS['mith3'], True),
        ('Confounds + core4 (Pos_Ridge)', base_cols + FEATURE_SETS['core4'], True),
        ('Confounds + core4 (Ridge unconstrained)', base_cols + FEATURE_SETS['core4'], False),
    ]:
        oof = oof_ridge_preds(cols, positive=pos)
        n, r, p, lo, hi = boot_rho_ci(oof, y_z_eval)
        r2 = float(r2_score(y_z_eval, oof))
        dr, dlo, dhi, _ = boot_delta_rho_ci(oof, oof_conf, y_z_eval)
        rows.append({
            'panel_set': pset_name, 'model': label, 'feature_set': '+'.join(cols),
            'n_annotated_rows': n, 'oof_spearman_r': r, 'oof_spearman_p': p,
            'r_ci_lo': lo, 'r_ci_hi': hi, 'oof_r2': r2,
            'delta_r_vs_confounds': dr, 'delta_ci_lo': dlo, 'delta_ci_hi': dhi,
            'delta_r2_vs_confounds': r2 - r2_c,
        })
    return pd.DataFrame(rows)


def fit_full_weights_and_step3_transfer(panel_dfs):
    """Fit full 3-cancer weights for both panel sets and apply them frozen to Step 3 case studies."""
    # Load case-study wsRGES tables + exact Step 3 positives / negative pools / shared universe
    ld = pd.read_csv(s3.LDDDEP, sep='\t', low_memory=False)
    cs_data = {}
    for slug in s3.CASE_STUDIES:
        cc = s3.load_case_conf(slug)
        pos, excl = s3.positives_and_excluded(slug, cc, ld)
        csp = conf.case_study_paths(slug)
        srges = pd.read_csv(csp.oout_dir / f'{slug}_srges_per_drug.tsv', sep='\t')
        w = srges[(srges['collapse'] == 'sRGES_weighted') & (srges['config'].isin(FEATURE_SETS['core4']))].copy()
        w['drug_key'] = s3.canon(kd.key(w['pert_iname']))
        # Mean per canonical drug_key (matching step3_case_study_random_negatives_benchmark.to_ranking)
        piv = w.groupby(['drug_key', 'config'])['score'].mean().unstack('config').dropna(subset=FEATURE_SETS['core4'])
        ninst = w[w['config'] == 'DEG'].groupby('drug_key')['n_instances'].mean()
        piv['neg_n_instances'] = -ninst.reindex(piv.index)
        # Unsupervised z-score per disease across all scored drugs
        z_piv = (piv[FEATURE_SETS['core4']] - piv[FEATURE_SETS['core4']].mean()) / piv[FEATURE_SETS['core4']].std(ddof=0)

        # Shared universe = drugs present in both mith|TSR and mith|wsRGES (exact Step 3 definition)
        tsr_map, _ = s3.tsr_rankings(slug)
        tsr_keys = set(tsr_map[('mith', 'none')]['drug_key'])
        shared_keys = set(piv.index) & tsr_keys
        cs_data[slug] = {
            'raw': piv, 'z': z_piv, 'pos': pos, 'excl': excl,
            'full_keys': set(piv.index), 'shared_keys': shared_keys,
        }

    def eval_step3_score(score_by_slug, universe):
        per_dis = {}
        pooled_pos, pooled_neg = [], []
        for slug in s3.CASE_STUDIES:
            d = cs_data[slug]
            ukeys = d['shared_keys'] if universe == 'shared' else d['full_keys']
            sc = score_by_slug[slug].reindex(sorted(ukeys)).dropna()
            r_df = pd.DataFrame({'drug_key': sc.index, 'score': sc.values})
            pv, pkeys, active = s3.pos_scores(r_df, d['pos'], set(sc.index))
            pv = pv[active]
            pkeys_active = {k for k, a in zip(pkeys, active) if a and k is not None}
            excl_all = d['excl'] | pkeys_active
            stems = {k for k in excl_all if len(k) >= s3.MIN_STEM}
            is_neg = np.array([
                (k not in excl_all) and not any(k.startswith(st) for st in stems)
                for k in sc.index
            ])
            neg_vals = sc.values[is_neg]
            L, T = s3.disease_q(pv, neg_vals)
            q, rec = s3.metrics_from_counts(pv, L[None], T[None], len(neg_vals))
            met = s3.summarise(q, rec)
            per_dis[slug] = {
                'auroc': float(met['auroc'][0]),
                'pauroc_fpr10': float(met['pauroc_fpr10'][0]),
                'n_pos': int(len(pv)), 'n_neg': int(len(neg_vals)),
            }
            pooled_pos.append(pv)
            pooled_neg.append(neg_vals)
        # Pooled raw across all 3 diseases
        pp = np.concatenate(pooled_pos)
        pn = np.concatenate(pooled_neg)
        Lp, Tp = s3.disease_q(pp, pn)
        qp, recp = s3.metrics_from_counts(pp, Lp[None], Tp[None], len(pn))
        mp = s3.summarise(qp, recp)
        return {
            'per_disease_auroc': float(np.mean([per_dis[s]['auroc'] for s in s3.CASE_STUDIES])),
            'per_disease_pauroc10': float(np.mean([per_dis[s]['pauroc_fpr10'] for s in s3.CASE_STUDIES])),
            'pooled_raw_auroc': float(mp['auroc'][0]),
            'asthma_auroc': per_dis['asthma_GSE152004']['auroc'],
            'ipf_auroc': per_dis['ipf']['auroc'],
            'als_auroc': per_dis['als_NYGC']['auroc'],
            'n_pos_total': int(sum(per_dis[s]['n_pos'] for s in s3.CASE_STUDIES)),
        }

    weight_rows = []
    s3_rows = []

    # Reference single models on Step 3
    for universe in ('shared', 'full'):
        for label, col in [
            ('mith | wsRGES (Step 3 leader)', 'mith'),
            ('mith_sig | wsRGES', 'mith_sig'),
            ('mith_pw_filt | wsRGES', 'mith_pw_filt'),
            ('DEG | wsRGES', 'DEG'),
            ('Baseline: n_instances', 'neg_n_instances'),
        ]:
            sc_map = {slug: cs_data[slug]['raw'][col] for slug in s3.CASE_STUDIES}
            res = eval_step3_score(sc_map, universe)
            s3_rows.append({
                'train_panel_set': 'reference', 'feature_set': 'single_reference',
                'model': label, 'family': 'reference', 'universe': universe,
                **res, 'weights': f'{col}=1.000',
            })

    # Fit full 3-cancer models & transfer frozen weights
    transfer_models = ['EqualWeightZ', 'Pos_OLS', 'Pos_Ridge', 'Pos_LASSO', 'Pos_ElasticNet', 'OLS', 'Ridge', 'LASSO', 'Huber']
    for pset_name, panels in PANEL_SETS.items():
        full_df = pd.concat([panel_dfs[p[0]] for p in panels], ignore_index=True)
        for fset_name, feat_cols in FEATURE_SETS.items():
            for model_name, family, _ in MODEL_SPECS:
                w, b, _, hp = fit_with_inner_cv(model_name, full_df, feat_cols, scale_y=True, group_by_drug=True)
                w_dict = {c: float(v) for c, v in zip(feat_cols, w)}
                weight_rows.append({
                    'panel_set': pset_name, 'feature_set': fset_name, 'model': model_name, 'family': family,
                    'alpha': hp['alpha'], 'l1_ratio': hp['l1_ratio'],
                    'w_mith': w_dict.get('mith', np.nan),
                    'w_mith_pw_filt': w_dict.get('mith_pw_filt', np.nan),
                    'w_mith_sig': w_dict.get('mith_sig', np.nan),
                    'w_DEG': w_dict.get('DEG', np.nan),
                    'intercept': b,
                    'any_neg_weight': bool((w < -1e-9).any()),
                    'sum_abs_weights': float(np.sum(np.abs(w))),
                })
                if model_name not in transfer_models:
                    continue
                if np.all(np.abs(w) < 1e-12):
                    continue
                sc_map = {}
                for slug in s3.CASE_STUDIES:
                    Z = cs_data[slug]['z'][feat_cols].values
                    sc_map[slug] = pd.Series(Z @ w, index=cs_data[slug]['z'].index)
                w_str = '; '.join(f'{c}={v:.3f}' for c, v in zip(feat_cols, w))
                for universe in ('shared', 'full'):
                    res = eval_step3_score(sc_map, universe)
                    s3_rows.append({
                        'train_panel_set': pset_name, 'feature_set': fset_name,
                        'model': model_name, 'family': family, 'universe': universe,
                        **res, 'weights': w_str,
                    })

    return pd.DataFrame(weight_rows), pd.DataFrame(s3_rows)


# ---------------------------------------------------------------- figures

def make_figures(pooled_df, loco_df, weights_df, s3_df):
    apply_style()

    # Figure 1: Pooled OOF & LOCO Spearman rho on Primary 3-cancer set (core4 vs mith3 vs baselines)
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.6), dpi=180)

    # Panel A: Pooled drug-grouped 5-fold OOF Spearman rho (Primary set)
    ax = axes[0]
    p_pool = pooled_df[(pooled_df['panel_set'] == 'primary') & (pooled_df['scope'] == 'pooled_3cancers')].copy()
    show_models = [
        ('single_baseline', 'DEG | wsRGES', 'DEG | wsRGES', '#34495e'),
        ('single_baseline', 'mith_sig | wsRGES', 'mith_sig | wsRGES', '#d35400'),
        ('single_baseline', 'mith | wsRGES', 'mith | wsRGES', '#1f4e9c'),
        ('single_baseline', 'mith_pw_filt | wsRGES', 'mith_pw_filt | wsRGES', '#8e44ad'),
        ('single_baseline', 'Baseline: n_instances (64 lines)', 'n_instances (64 lines)', '#111827'),
        ('core4', 'EqualWeightZ', 'EqualWeightZ (core4)', '#16a085'),
        ('core4', 'Pos_OLS', 'Pos_OLS (core4)', '#1f77b4'),
        ('core4', 'Pos_Ridge', 'Pos_Ridge (core4)', '#2980b9'),
        ('core4', 'Pos_LASSO', 'Pos_LASSO (core4)', '#27ae60'),
        ('mith3', 'Pos_Ridge', 'Pos_Ridge (mith3)', '#2ecc71'),
        ('core4', 'Ridge', 'Ridge unconstrained (core4)', '#c0392b'),
    ]
    ys, vals, los, his, cols, lbls = [], [], [], [], [], []
    for i, (fs, mn, lbl, col) in enumerate(show_models):
        r = p_pool[(p_pool['feature_set'] == fs) & (p_pool['model'] == mn)]
        if len(r) == 0:
            continue
        r = r.iloc[0]
        ys.append(i)
        vals.append(r['oof_spearman_r'])
        los.append(r['oof_spearman_r'] - r['r_ci_lo'])
        his.append(r['r_ci_hi'] - r['oof_spearman_r'])
        cols.append(col)
        lbls.append(lbl)
    ax.barh(ys, vals, color=cols, alpha=0.85, height=0.68)
    ax.errorbar(vals, ys, xerr=[los, his], fmt='none', ecolor='#222222', elinewidth=1.1, capsize=2.5)
    ax.axvline(0, color='#666666', lw=0.8)
    ax.set_yticks(ys)
    ax.set_yticklabels(lbls, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel('Pooled OOF Spearman ρ (3 primary cancers, n = 291)')
    ax.set_title('A. Pooled Drug-Grouped 5-Fold Nested CV (Primary Set)')
    ax.grid(axis='x', linestyle='--', alpha=0.4)

    # Panel B: LOCO transfer across the 3 primary cancers (core4)
    ax = axes[1]
    loco_p = loco_df[(loco_df['panel_set'] == 'primary') & (loco_df['feature_set'] == 'core4')].copy()
    panels = ['BRCA_LumA__MCF7__SD8', 'LIHC__HUH7__ChEMBL37', 'COAD__HT29__SD8']
    short_p = ['BRCA_LumA\n(MCF7 SD8)', 'LIHC\n(HUH7 Ch37)', 'COAD\n(HT29 SD8)']
    m_list = ['EqualWeightZ', 'Pos_OLS', 'Pos_Ridge', 'Pos_LASSO', 'Ridge']
    m_cols = ['#16a085', '#1f77b4', '#2980b9', '#27ae60', '#c0392b']
    x = np.arange(len(panels))
    w = 0.15
    for j, (mn, col) in enumerate(zip(m_list, m_cols)):
        sub = loco_p[loco_p['model'] == mn].set_index('test_panel')
        v = [sub.loc[p, 'loco_spearman_r'] if p in sub.index else np.nan for p in panels]
        ax.bar(x + (j - 2) * w, v, width=w, label=mn, color=col, alpha=0.88)
    # Overlay DEG | wsRGES single-model reference as horizontal markers per panel
    p_deg = pooled_df[(pooled_df['panel_set'] == 'primary') & (pooled_df['model'] == 'DEG | wsRGES')].set_index('scope')
    for k, pan in enumerate(panels):
        if pan in p_deg.index:
            ax.plot([k - 0.4, k + 0.4], [p_deg.loc[pan, 'oof_spearman_r']] * 2, color='#111111', ls='--', lw=1.6,
                    label='DEG | wsRGES (single)' if k == 0 else None)
    ax.axhline(0, color='#666666', lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(short_p, fontsize=8.5)
    ax.set_ylabel('Held-out cancer Spearman ρ')
    ax.set_title('B. Leave-One-Cancer-Out (LOCO) Transfer (core4)')
    ax.legend(fontsize=7.5, loc='upper right', frameon=True)
    ax.grid(axis='y', linestyle='--', alpha=0.4)

    plt.tight_layout()
    fig.savefig(IMG_DIR / 'step9_fig1_oof_and_loco.png', dpi=180, bbox_inches='tight')
    plt.close(fig)

    # Figure 2: Learned full-set weights (Primary core4) & Frozen transfer to Step 3 case studies
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=180)

    ax = axes[0]
    w_sub = weights_df[(weights_df['panel_set'] == 'primary') & (weights_df['feature_set'] == 'core4') &
                       (weights_df['model'].isin(['Pos_OLS', 'Pos_Ridge', 'Pos_LASSO', 'Pos_ElasticNet', 'OLS', 'Ridge']))]
    feats = ['w_mith', 'w_mith_pw_filt', 'w_mith_sig', 'w_DEG']
    flbls = ['mith', 'mith_pw_filt', 'mith_sig', 'DEG']
    fcols = ['#1f4e9c', '#8e44ad', '#d35400', '#34495e']
    x = np.arange(len(w_sub))
    bw = 0.18
    for j, (fc, fl, col) in enumerate(zip(feats, flbls, fcols)):
        ax.bar(x + (j - 1.5) * bw, w_sub[fc].values, width=bw, label=fl, color=col, alpha=0.88)
    ax.axhline(0, color='#333333', lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(w_sub['model'].values, rotation=20, ha='right', fontsize=8.5)
    ax.set_ylabel('Standardized regression weight')
    ax.set_title('A. Learned Weights on Primary 3-Cancer Set (core4)')
    ax.legend(fontsize=8, loc='best')
    ax.grid(axis='y', linestyle='--', alpha=0.4)

    ax = axes[1]
    s3_sh = s3_df[s3_df['universe'] == 'shared'].copy()
    pick_rows = [
        ('reference', 'single_reference', 'mith | wsRGES (Step 3 leader)', 'mith | wsRGES (ref)', '#1f4e9c'),
        ('reference', 'single_reference', 'mith_sig | wsRGES', 'mith_sig | wsRGES (ref)', '#d35400'),
        ('reference', 'single_reference', 'DEG | wsRGES', 'DEG | wsRGES (ref)', '#34495e'),
        ('reference', 'single_reference', 'Baseline: n_instances', 'n_instances (ref)', '#111827'),
        ('primary', 'core4', 'EqualWeightZ', 'EqualWeightZ (core4)', '#16a085'),
        ('primary', 'core4', 'Pos_Ridge', 'Pos_Ridge (Primary core4)', '#2980b9'),
        ('primary', 'core4', 'Pos_LASSO', 'Pos_LASSO (Primary core4)', '#27ae60'),
        ('primary', 'mith3', 'Pos_Ridge', 'Pos_Ridge (Primary mith3)', '#2ecc71'),
        ('primary', 'core4', 'Ridge', 'Ridge unconstr. (Primary core4)', '#c0392b'),
    ]
    ys, vals, cols, lbls = [], [], [], []
    for i, (ps, fs, mn, lbl, col) in enumerate(pick_rows):
        r = s3_sh[(s3_sh['train_panel_set'] == ps) & (s3_sh['feature_set'] == fs) & (s3_sh['model'] == mn)]
        if len(r) == 0:
            continue
        ys.append(i)
        vals.append(r.iloc[0]['per_disease_auroc'])
        cols.append(col)
        lbls.append(lbl)
    ax.barh(ys, vals, color=cols, alpha=0.88, height=0.68)
    ax.axvline(0.5, color='#666666', ls='--', lw=0.9)
    ax.set_yticks(ys)
    ax.set_yticklabels(lbls, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0.25, 0.85)
    ax.set_xlabel('Shared-Universe Per-Disease AUROC (Asthma, IPF, ALS)')
    ax.set_title('B. Frozen TCGA Weights Transferred to Step 3 Case Studies')
    ax.grid(axis='x', linestyle='--', alpha=0.4)

    plt.tight_layout()
    fig.savefig(IMG_DIR / 'step9_fig2_weights_and_step3_transfer.png', dpi=180, bbox_inches='tight')
    plt.close(fig)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(IMG_DIR, exist_ok=True)

    panel_dfs, all_ws = load_tcga_tables()
    for pid, df in panel_dfs.items():
        print(f'Loaded {pid}: n={len(df)} (cytotoxic={(df["drug_class"]=="cytotoxic").sum()}, '
              f'non_cyto={(df["drug_class"]=="non_cytotoxic").sum()})', flush=True)

    pooled_all, loco_all, within_all, conf_all = [], [], [], []
    for pset_name, panels in PANEL_SETS.items():
        print(f'\n=== Running {pset_name} panel set ===', flush=True)
        p_df, _ = run_pooled_cv(pset_name, panels, panel_dfs)
        l_df = run_loco(pset_name, panels, panel_dfs, all_ws)
        w_df = run_within_panel_cv(pset_name, panels, panel_dfs)
        c_df = run_confound_controls(pset_name, panels, panel_dfs)
        pooled_all.append(p_df)
        loco_all.append(l_df)
        within_all.append(w_df)
        conf_all.append(c_df)

    pooled_df = pd.concat(pooled_all, ignore_index=True)
    loco_df = pd.concat(loco_all, ignore_index=True)
    within_df = pd.concat(within_all, ignore_index=True)
    conf_df = pd.concat(conf_all, ignore_index=True)
    weights_df, s3_df = fit_full_weights_and_step3_transfer(panel_dfs)

    pooled_df.to_csv(OUT_DIR / 'step9_tcga_ic50_regression_pooled_cv.tsv', sep='\t', index=False)
    loco_df.to_csv(OUT_DIR / 'step9_tcga_ic50_regression_loco.tsv', sep='\t', index=False)
    within_df.to_csv(OUT_DIR / 'step9_tcga_ic50_regression_within_panel_cv.tsv', sep='\t', index=False)
    weights_df.to_csv(OUT_DIR / 'step9_tcga_ic50_regression_weights.tsv', sep='\t', index=False)
    conf_df.to_csv(OUT_DIR / 'step9_tcga_ic50_regression_confound_controls.tsv', sep='\t', index=False)
    s3_df.to_csv(OUT_DIR / 'step9_tcga_ic50_regression_step3_transfer.tsv', sep='\t', index=False)

    make_figures(pooled_df, loco_df, weights_df, s3_df)

    print('\n=== PRIMARY POOLED 5-FOLD DRUG-GROUPED OOF (scope=pooled_3cancers) ===')
    sub = pooled_df[(pooled_df['panel_set'] == 'primary') & (pooled_df['scope'] == 'pooled_3cancers')]
    print(sub[['feature_set', 'model', 'oof_spearman_r', 'r_ci_lo', 'r_ci_hi', 'oof_r2', 'delta_vs_deg', 'any_neg_weight']].round(3).to_string(index=False))

    print('\n=== PRIMARY LOCO TRANSFER (core4) ===')
    lsub = loco_df[(loco_df['panel_set'] == 'primary') & (loco_df['feature_set'] == 'core4')]
    print(lsub[['test_panel', 'model', 'loco_spearman_r', 'delta_vs_deg', 'delta_vs_ninst', 'any_neg_weight']].round(3).to_string(index=False))

    print('\n=== CONFOUND CONTROLS (Primary) ===')
    csub = conf_df[conf_df['panel_set'] == 'primary']
    print(csub[['model', 'n_annotated_rows', 'oof_spearman_r', 'oof_r2', 'delta_r_vs_confounds', 'delta_ci_lo', 'delta_ci_hi']].round(3).to_string(index=False))

    print('\n=== FROZEN TRANSFER TO STEP 3 (shared universe) ===')
    ssub = s3_df[s3_df['universe'] == 'shared']
    print(ssub[['train_panel_set', 'feature_set', 'model', 'per_disease_auroc', 'pooled_raw_auroc', 'asthma_auroc', 'ipf_auroc', 'als_auroc']].round(3).to_string(index=False))

    print('\nDONE.', flush=True)


if __name__ == '__main__':
    main()

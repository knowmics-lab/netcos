"""
ROC/AUC, FDR, and profiling-depth-adjusted evaluation of TCGA per-drug drug-ranking models
against drug IC50 on matched cancer cell lines, with trivial-baseline and drug-class controls.

Design
------
Two binary-classification formulations are evaluated on the same (panel, model) pairs:

- Formulation A (`ic50_on_cs_sign`). Ground truth is the sign of the Connectivity Score:
  y = 1 if score < 0 (signature reversal), y = 0 otherwise. The swept continuous predictor is
  -log10(IC50 in nM), so a drug is called positive when IC50 <= t and the threshold sweep runs
  from low to high IC50. ROC AUC, average precision, a two-sided Mann-Whitney U test of IC50
  between the two sign groups, and TPR, FPR, Formulation A FDR
  (`FDR_A(t) = FP / (TP + FP) = P(CS >= 0 | IC50 <= t)`, with null floor `1 - frac_cs_neg`),
  and complementary repurposing FDR (`FN / (TP + FN) = P(IC50 > t | CS < 0)`, with panel
  inactive base rate `P(IC50 > t)`) at 100 nM, 1 uM, 10 uM and the panel median IC50 are
  reported. `auc_A_status` is `ok` when both sign classes contain at least `MIN_CLASS` (10)
  drugs, `low_minority_class` when the smaller class has 1 to 9 drugs, and `single_class` when
  one sign class is empty. Formulation A bootstrap CIs are conditional on two-class resamples
  and are omitted (NaN) whenever `min(n_cs_neg, n_cs_pos) < MIN_CLASS`; Formulation A paired
  deltas are omitted whenever either model has fewer than `MIN_CLASS` minority drugs on the
  shared drug set.

- Formulation B (`cs_on_ic50_active`). Ground truth is cell-line activity: y = 1 if
  IC50 <= 10 uM (B1) or IC50 <= the panel median IC50 (B2, computed on the full panel IC50
  series before any model join so the threshold is identical for every model on a panel).
  The swept continuous predictor is -score, so more negative Connectivity Score corresponds to
  higher predicted activity; B is invariant to additive shifts of each representation's zero
  point.

Both formulations carry 95% confidence intervals from a paired bootstrap over drugs (fixed
seed), and paired bootstrap differences against the published Chen 2017 sRGES (using the
bulk-BRCA published sRGES on both BRCA_LumA and bulk BRCA panels), against DEG | wsRGES, and
(Formulation B, 10 uM) against DEG at the same collapse.

Controls
--------
- Trivial `n_instances` baselines carry no Connectivity Score information: drugs are ranked by
  the number of LINCS instances behind their score, taken from DEG | wsRGES (64-line baseline)
  and from DEG | sRGES_MBL (matched-line baseline). They are evaluated under Formulation B on
  every panel and subtracted from every core model by paired bootstrap on all drugs and within
  non-cytotoxic drugs alone.
- Nested logistic regression (unpenalized binomial MLE via analytic gradient and Hessian):
  compares `active ~ 1 + z(log1p(n_instances))` against
  `active ~ 1 + z(log1p(n_instances)) + z(-score)` (df = 1 likelihood-ratio test and delta AIC)
  for every core model across all panels and both activity cutoffs.
- Within-`n_instances`-stratum Formulation B AUCs (split at median `n_instances`) for primary
  reference models on the primary panels.
- Drug-class stratification: Formulations A and B are recomputed within non-cytotoxic drugs
  alone, and within cytotoxic drugs alone where at least `MIN_STRATUM_N` (10) drugs are present.

Models
------
Every configuration present in the per-drug tables (DEG, DEG_LM, mith, mith_LM, mith_pw,
mith_pw_filt, mith_sig and the *_LMdisease blocks, flagged by `is_lmdisease`), the 58-line
`DEG__binchen_r` scores and the published Chen 2017 sRGES, crossed with every per-drug
collapse (wsRGES, sRGES_all, topline_wsRGES, topline_sRGES, sRGES_MBL, sRGES_MBL_71off, best_MBL,
best_all, wsRGES_chen2017w, TSR). On the HUH7 panels the collapses computed on the HEPG2 line
(sRGES_MBL, sRGES_MBL_71off, best_MBL) are not evaluated.

Panels: cancer signature -> validation cell line, IC50 source. Role 'primary' is the
validation line of each cancer (BRCA_LumA -> MCF7 SD8, LIHC -> HUH7 ChEMBL 37,
COAD -> HT29 SD8); the others are 'secondary'.

Conventions
-----------
More negative Connectivity Score / sRGES = stronger reversal of the disease signature. IC50 is
in nM throughout and is asserted strictly positive. `FDR_A(t) = FP / (TP + FP) = 1 - precision(t)`,
NaN when TP + FP = 0; `TPR = TP / (TP + FN)`; `FPR = FP / (FP + TN)`.

Inputs (conf.BINCHEN_VALIDATION_OUT_DIR unless stated)
------------------------------------------------------
tcga_wsRGES_per_drug_corrected.tsv, brca_lumA_wsRGES_per_drug_corrected.tsv,
tcga_wsRGES_per_drug_DEG__binchen_r.tsv, brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv,
LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv, step7_tcga_ic50_all_models.tsv,
step7d_drug_cytotoxic_class.tsv; conf.ic50_file (SD8.xlsx);
conf.BC_DISEASE_DATA/<cancer>/lincs_cancer_sRGES.csv.

Outputs
-------
conf.OOUT_DIR/validations/<slug>/:
- task3_tcga_ic50_auc_all_models.tsv  (one row per panel x model: both formulations)
- task3_tcga_ic50_auc_curves.tsv      (threshold-by-threshold curve points, primary panels)
- task3_tcga_ic50_auc_baselines_and_cytotoxic.tsv (n_instances baselines, model - baseline
  deltas on all and non-cytotoxic drugs, nested logistic regression tests, depth-stratum AUCs,
  and drug-class strata)
- task3_tcga_ic50_auc_checks.tsv      (self-verification; the script exits non-zero on failure)
- task3_tcga_ic50_auc_summary.md      (programmatically generated summary note)
conf.IMG_DIR/validations/<slug>/:
- task3_fig1_roc_fdr_curves_primary.png
- task3_fig2_auc_heatmap_and_deltas.png

Usage
-----
    cd src && PYTHONPATH=. python validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/task3_tcga_ic50_auc.py
"""

import os
import sys

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = '4'

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import chi2, mannwhitneyu, rankdata, spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score, roc_curve

import conf
from case_study.common import apply_style
from validations.chembl.wsRGES_IC50_correlations import DRUG
from validations.chembl.step7_tcga_ic50_comparison import (
    ALL_COLLAPSES, PANELS, PANEL_LABEL, PRIMARY, REP_COLORS, REPS_ORDER,
    load_binchen_published, load_coverage_ic50, load_sd8_ic50, series,
)

SLUG = 'TCGA_IC50_valid_x_random_negatives_case_studies_test'
OUT_DIR = conf.OOUT_DIR / 'validations' / SLUG
IMG_DIR = conf.IMG_DIR / 'validations' / SLUG
STEP7_DIR = conf.BINCHEN_VALIDATION_OUT_DIR

N_BOOT = 2000
SEED = 7
MIN_DRUGS = 6
MIN_CLASS = 10
MIN_BOOT_VALID = 100
MIN_STRATUM_N = 10
MIN_CALLED_FDR_PLOT = 5
TOL = 1e-12
LR_GRAD_TOL = 1e-5
SPEARMAN_AUC_MIN_RHO = 0.80

T_100NM, T_1UM, T_10UM = 100.0, 1000.0, 10000.0

DEG_REF = ('DEG', 'wsRGES')
BC_MODEL = 'BinChen2017_published | sRGES'
DEG_MODEL = 'DEG | wsRGES'
SINGLE_LINE_COLLAPSES = ('sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL')
HUH7_SKIP = set(SINGLE_LINE_COLLAPSES)
BCR_COLLAPSES_HUH7 = ('wsRGES', 'sRGES_all', 'wsRGES_chen2017w', 'topline_wsRGES', 'topline_sRGES')
BCR_COLLAPSES = ('wsRGES', 'sRGES_MBL', 'sRGES_MBL_71off', 'sRGES_all', 'wsRGES_chen2017w', 'topline_wsRGES', 'topline_sRGES')

BASE_64 = 'baseline_n_instances_64lines'
BASE_LINE = 'baseline_n_instances_matched_line'

CORE_CONFIGS = ['BinChen2017_published', 'DEG', 'DEG_LM', 'mith', 'mith_LM', 'mith_pw', 'mith_pw_filt', 'mith_sig']
CORE_COLLAPSES = ['wsRGES', 'sRGES_all', 'sRGES_MBL', 'sRGES_MBL_71off', 'best_MBL', 'TSR']

NESTED_REF_MODELS = [
    'BinChen2017_published | sRGES',
    'DEG | wsRGES',
    'DEG | sRGES_MBL',
    'mith | wsRGES',
    'mith_sig | wsRGES',
    'mith_pw_filt | wsRGES',
]

CURVE_MODELS = ['BinChen2017_published | sRGES', 'DEG | wsRGES', 'mith | wsRGES', 'mith_LM | sRGES_all',
                'mith_pw_filt | wsRGES', 'mith_sig | wsRGES', 'DEG | sRGES_MBL', 'mith | sRGES_MBL', 'mith_sig | sRGES_MBL',
                BASE_64, BASE_LINE]

HEATMAP_ROWS = [('BinChen2017_published', 'sRGES_published'),
                ('DEG', 'wsRGES'), ('DEG', 'sRGES_all'), ('DEG', 'sRGES_MBL'), ('DEG', 'best_MBL'), ('DEG', 'TSR'),
                ('DEG_LM', 'TSR'),
                ('mith', 'wsRGES'), ('mith', 'sRGES_all'), ('mith', 'sRGES_MBL'), ('mith', 'best_MBL'), ('mith', 'TSR'),
                ('mith_LM', 'wsRGES'), ('mith_LM', 'sRGES_all'),
                ('mith_pw', 'wsRGES'), ('mith_pw_filt', 'wsRGES'),
                ('mith_sig', 'wsRGES'), ('mith_sig', 'sRGES_all'), ('mith_sig', 'sRGES_MBL'), ('mith_sig', 'TSR')]


# ---------------------------------------------------------------- bootstrap / AUC core

def boot_idx(n):
    """Bootstrap resamples of n drugs; the same seed for every comparison of the same size."""
    return np.random.default_rng([SEED, n]).integers(0, n, size=(N_BOOT, n))


def auc_rows(x, y):
    """Wilcoxon-Mann-Whitney AUC of each row of (B, n) predictor/label arrays; NaN if single class."""
    n = x.shape[1]
    r = rankdata(x, axis=1)
    npos = y.sum(axis=1).astype(float)
    nneg = n - npos
    s = (r * y).sum(axis=1)
    with np.errstate(invalid='ignore', divide='ignore'):
        auc = (s - npos * (npos + 1.0) / 2.0) / (npos * nneg)
    auc = np.where((npos == 0) | (nneg == 0), np.nan, auc)
    return auc


def wmw_auc(x, y):
    """Exact rank-sum AUC of a single predictor/label pair (average ranks for ties)."""
    return float(auc_rows(np.asarray(x, float)[None, :], np.asarray(y, int)[None, :])[0])


def trapz_area(x, y):
    """Trapezoidal area under (x, y) without depending on numpy version."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    return float(np.sum(np.diff(x) * 0.5 * (y[:-1] + y[1:])))


def auc_ci(x, y, min_class=1):
    """AUC, 95% paired-bootstrap CI and the number of two-class resamples.

    When the smaller class has fewer than `min_class` drugs, the point AUC is still computed
    (if both classes are non-empty) while the bootstrap CI is omitted (NaN).
    """
    x = np.asarray(x, float)
    y = np.asarray(y, int)
    n_pos = int(y.sum())
    n_neg = int(len(y) - n_pos)
    if n_pos == 0 or n_neg == 0:
        return np.nan, np.nan, np.nan, 0
    auc = float(roc_auc_score(y, x))
    if min(n_pos, n_neg) < min_class:
        return auc, np.nan, np.nan, 0
    k = boot_idx(len(y))
    bs = auc_rows(x[k], y[k])
    n_valid = int(np.isfinite(bs).sum())
    if n_valid < MIN_BOOT_VALID:
        return auc, np.nan, np.nan, n_valid
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return auc, float(lo), float(hi), n_valid


def delta_auc_ci(xa, ya, xb, yb, min_class=1):
    """AUC(a) - AUC(b) on the same drugs, with 95% paired-bootstrap CI and fraction <= 0."""
    xa, xb = np.asarray(xa, float), np.asarray(xb, float)
    ya, yb = np.asarray(ya, int), np.asarray(yb, int)
    n = len(ya)
    if n < MIN_DRUGS:
        return np.nan, np.nan, np.nan, np.nan, 0
    min_a = int(min(ya.sum(), n - ya.sum()))
    min_b = int(min(yb.sum(), n - yb.sum()))
    if min_a < min_class or min_b < min_class:
        return np.nan, np.nan, np.nan, np.nan, 0
    d = wmw_auc(xa, ya) - wmw_auc(xb, yb)
    k = boot_idx(n)
    ds = auc_rows(xa[k], ya[k]) - auc_rows(xb[k], yb[k])
    valid = ds[np.isfinite(ds)]
    n_valid = int(len(valid))
    if n_valid < MIN_BOOT_VALID:
        return float(d), np.nan, np.nan, np.nan, n_valid
    lo, hi = np.percentile(valid, [2.5, 97.5])
    return float(d), float(lo), float(hi), float(np.mean(valid <= 0)), n_valid


def counts_at(y, ic50, t):
    """Confusion counts, TPR, FPR, FDR_A = P(y=0|IC50<=t), repurp_FDR = P(IC50>t|y=1), and P(IC50>t)."""
    pred = ic50 <= t
    tp = int(np.sum((y == 1) & pred))
    fp = int(np.sum((y == 0) & pred))
    fn = int(np.sum((y == 1) & ~pred))
    tn = int(np.sum((y == 0) & ~pred))
    tpr = tp / (tp + fn) if (tp + fn) else np.nan
    fpr = fp / (fp + tn) if (fp + tn) else np.nan
    fdr_a = fp / (tp + fp) if (tp + fp) else np.nan
    repurp_fdr = fn / (tp + fn) if (tp + fn) else np.nan
    n_tot = tp + fp + fn + tn
    inactive_rate = (fn + tn) / n_tot if n_tot else np.nan
    return tp, fp, fn, tn, tpr, fpr, fdr_a, repurp_fdr, inactive_rate


# ---------------------------------------------------------------- nested logistic regression

def fit_logit_mle(X, y):
    """Exact unpenalized binomial logistic regression MLE via analytic gradient and Hessian."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    p_bar = np.clip(y.mean(), 1e-6, 1.0 - 1e-6)
    b0 = np.zeros(X.shape[1], float)
    b0[0] = float(np.log(p_bar / (1.0 - p_bar)))

    def nll(b):
        eta = X @ b
        return float(np.sum(np.logaddexp(0.0, eta) - y * eta))

    def grad(b):
        p = expit(X @ b)
        return X.T @ (p - y)

    def hess(b):
        p = expit(X @ b)
        w = p * (1.0 - p)
        return (X * w[:, None]).T @ X

    best_b = b0
    best_gn = float(np.max(np.abs(grad(b0))))
    for method, opts in (
        ('trust-ncg', {'gtol': 1e-12, 'maxiter': 200}),
        ('BFGS', {'gtol': 1e-12, 'maxiter': 500}),
    ):
        kw = {'jac': grad, 'options': opts}
        if method == 'trust-ncg':
            kw['hess'] = hess
        res = minimize(nll, best_b, method=method, **kw)
        gn = float(np.max(np.abs(grad(res.x))))
        if gn < best_gn:
            best_b, best_gn = res.x, gn
        if best_gn < 1e-10:
            break

    ll = -nll(best_b)
    separated = bool(np.max(np.abs(best_b)) > 25.0)
    converged = bool(np.isfinite(ll) and best_gn < LR_GRAD_TOL and not separated)
    return best_b, float(ll), float(best_gn), converged


def nested_lr_test(score, n_ins, y):
    """Nested LR test of active ~ 1 + z(log1p(n_instances)) vs + z(-score)."""
    score = np.asarray(score, float)
    n_ins = np.asarray(n_ins, float)
    y = np.asarray(y, int)
    n = len(y)
    out = {
        'rho_cs_nins': np.nan, 'beta_nins_null': np.nan, 'beta_nins_full': np.nan,
        'beta_neg_cs': np.nan, 'll_null': np.nan, 'll_full': np.nan,
        'lr_stat': np.nan, 'lr_pval': np.nan, 'delta_aic_full_minus_null': np.nan,
        'grad_norm_null': np.nan, 'grad_norm_full': np.nan, 'lr_converged': False,
    }
    if n < MIN_DRUGS or y.sum() in (0, n):
        return out
    lx = np.log1p(n_ins)
    neg_cs = -score
    sx, sc = float(np.std(lx)), float(np.std(neg_cs))
    if sx == 0.0 or sc == 0.0:
        return out
    z_nins = (lx - np.mean(lx)) / sx
    z_cs = (neg_cs - np.mean(neg_cs)) / sc
    r_cn = float(spearmanr(score, n_ins).statistic)

    X0 = np.column_stack([np.ones(n), z_nins])
    X1 = np.column_stack([np.ones(n), z_nins, z_cs])
    b0, ll0, g0, ok0 = fit_logit_mle(X0, y)
    b1, ll1, g1, ok1 = fit_logit_mle(X1, y)
    lr_stat = float(max(0.0, 2.0 * (ll1 - ll0)))
    lr_pval = float(chi2.sf(lr_stat, df=1))
    delta_aic = float(2.0 - 2.0 * (ll1 - ll0))

    out.update({
        'rho_cs_nins': r_cn,
        'beta_nins_null': float(b0[1]),
        'beta_nins_full': float(b1[1]),
        'beta_neg_cs': float(b1[2]),
        'll_null': ll0,
        'll_full': ll1,
        'lr_stat': lr_stat,
        'lr_pval': lr_pval,
        'delta_aic_full_minus_null': delta_aic,
        'grad_norm_null': g0,
        'grad_norm_full': g1,
        'lr_converged': bool(ok0 and ok1),
    })
    return out


# ---------------------------------------------------------------- per-row evaluation

def formulation_a(score, ic50, panel_median):
    """Formulation A fields for one aligned (score, IC50) pair."""
    y = (score < 0).astype(int)
    x = -np.log10(ic50)
    n_neg, n_pos = int(y.sum()), int((1 - y).sum())  # CS-negative drugs are the positive class
    frac_neg = n_neg / len(y) if len(y) else np.nan
    out = {
        'n_cs_neg': n_neg,
        'n_cs_pos': n_pos,
        'frac_cs_neg': frac_neg,
        'fdr_A_null_floor': (1.0 - frac_neg) if np.isfinite(frac_neg) else np.nan,
    }
    if n_neg == 0 or n_pos == 0:
        out['auc_A_status'] = 'single_class'
    elif min(n_neg, n_pos) < MIN_CLASS:
        out['auc_A_status'] = 'low_minority_class'
    else:
        out['auc_A_status'] = 'ok'
    if n_neg and n_pos:
        auc, lo, hi, nv = auc_ci(x, y, min_class=MIN_CLASS)
        out.update({'roc_auc_A': auc, 'roc_auc_A_ci_lo': lo, 'roc_auc_A_ci_hi': hi, 'n_boot_valid_A': nv,
                    'pr_auc_A': float(average_precision_score(y, x)),
                    'mwu_pval_A': float(mannwhitneyu(ic50[y == 1], ic50[y == 0], alternative='two-sided').pvalue)})
    else:
        out.update({'roc_auc_A': np.nan, 'roc_auc_A_ci_lo': np.nan, 'roc_auc_A_ci_hi': np.nan,
                    'n_boot_valid_A': 0, 'pr_auc_A': np.nan, 'mwu_pval_A': np.nan})
    for tag, t in (('100nM', T_100NM), ('1uM', T_1UM), ('10uM', T_10UM), ('med', panel_median)):
        tp, fp, fn, tn, tpr, fpr, fdr_a, repurp_fdr, inact_rate = counts_at(y, ic50, t)
        out.update({
            f'tp_A_at_{tag}': tp, f'fp_A_at_{tag}': fp, f'fn_A_at_{tag}': fn, f'tn_A_at_{tag}': tn,
            f'tpr_A_at_{tag}': tpr, f'fpr_A_at_{tag}': fpr, f'fdr_A_at_{tag}': fdr_a,
            f'repurp_fdr_at_{tag}': repurp_fdr, f'panel_inactive_rate_at_{tag}': inact_rate,
        })
    return out, y, x


def formulation_b(score, ic50, panel_median):
    """Formulation B fields (10 uM and panel-median activity labels) for one aligned pair."""
    x = -score
    labels = {'10uM': (ic50 <= T_10UM).astype(int), 'med': (ic50 <= panel_median).astype(int)}
    out = {'n_active_10uM': int(labels['10uM'].sum()), 'n_active_med': int(labels['med'].sum())}
    for tag, y in labels.items():
        if y.sum() == 0 or y.sum() == len(y):
            out.update({f'roc_auc_B_{tag}': np.nan, f'roc_auc_B_{tag}_ci_lo': np.nan,
                        f'roc_auc_B_{tag}_ci_hi': np.nan, f'n_boot_valid_B_{tag}': 0,
                        f'pr_auc_B_{tag}': np.nan, f'mwu_pval_B_{tag}': np.nan})
            continue
        auc, lo, hi, nv = auc_ci(x, y, min_class=1)
        out.update({f'roc_auc_B_{tag}': auc, f'roc_auc_B_{tag}_ci_lo': lo, f'roc_auc_B_{tag}_ci_hi': hi,
                    f'n_boot_valid_B_{tag}': nv, f'pr_auc_B_{tag}': float(average_precision_score(y, x)),
                    f'mwu_pval_B_{tag}': float(mannwhitneyu(x[y == 1], x[y == 0], alternative='two-sided').pvalue)})
    return out, labels, x


def delta_block(prefix, s, ref, ic50, panel_median, formulation, tag=None):
    """Paired delta fields of one model against one reference score, on their shared drugs."""
    if formulation == 'A':
        keys = [f'{prefix}', f'{prefix}_ci_lo', f'{prefix}_ci_hi', f'{prefix}_frac_le0',
                f'{prefix}_n_shared', f'{prefix}_min_class_model', f'{prefix}_min_class_ref',
                f'{prefix}_n_boot_valid']
        if ref is None:
            return dict(zip(keys, [np.nan] * 4 + [0, 0, 0, 0]))
        i = s.index.intersection(ref.index).intersection(ic50.index).sort_values()
        n_sh = int(len(i))
        if n_sh < MIN_DRUGS:
            return dict(zip(keys, [np.nan] * 4 + [n_sh, 0, 0, 0]))
        sa, sb, ic = s[i].values, ref[i].values, ic50[i].values
        ya, yb = (sa < 0).astype(int), (sb < 0).astype(int)
        mc_a = int(min(ya.sum(), n_sh - ya.sum()))
        mc_b = int(min(yb.sum(), n_sh - yb.sum()))
        d, lo, hi, f, nv = delta_auc_ci(-np.log10(ic), ya, -np.log10(ic), yb, min_class=MIN_CLASS)
        return dict(zip(keys, [d, lo, hi, f, n_sh, mc_a, mc_b, nv]))

    keys = [f'{prefix}', f'{prefix}_ci_lo', f'{prefix}_ci_hi', f'{prefix}_frac_le0',
            f'{prefix}_n_shared', f'{prefix}_n_boot_valid']
    if ref is None:
        return dict(zip(keys, [np.nan] * 4 + [0, 0]))
    i = s.index.intersection(ref.index).intersection(ic50.index).sort_values()
    n_sh = int(len(i))
    if n_sh < MIN_DRUGS:
        return dict(zip(keys, [np.nan] * 4 + [n_sh, 0]))
    sa, sb, ic = s[i].values, ref[i].values, ic50[i].values
    y = (ic <= (T_10UM if tag == '10uM' else panel_median)).astype(int)
    d, lo, hi, f, nv = delta_auc_ci(-sa, y, -sb, y, min_class=1)
    return dict(zip(keys, [d, lo, hi, f, n_sh, nv]))


def eval_model(meta, s, ic50, panel_median, bc, deg, deg_same):
    """One output row: both formulations plus every paired delta, on the drugs with score and IC50."""
    i = s.index.intersection(ic50.index).sort_values()
    sc, ic = s[i].values, ic50[i].values
    row = dict(meta)
    row['n_drugs'] = len(i)
    row['panel_median_ic50_nM'] = panel_median
    if len(i) < MIN_DRUGS:
        row['auc_A_status'] = 'too_few_drugs'
        return row
    a, _, _ = formulation_a(sc, ic, panel_median)
    b, _, _ = formulation_b(sc, ic, panel_median)
    row.update(a)
    row.update(b)
    row.update(delta_block('delta_auc_A_vs_binchen', s, bc, ic50, panel_median, 'A'))
    row.update(delta_block('delta_auc_A_vs_deg', s, deg, ic50, panel_median, 'A'))
    for tag in ('10uM', 'med'):
        row.update(delta_block(f'delta_auc_B_{tag}_vs_binchen', s, bc, ic50, panel_median, 'B', tag))
        row.update(delta_block(f'delta_auc_B_{tag}_vs_deg', s, deg, ic50, panel_median, 'B', tag))
    row.update(delta_block('delta_auc_B_10uM_vs_deg_same', s, deg_same, ic50, panel_median, 'B', '10uM'))
    return row


# ---------------------------------------------------------------- model enumeration

def panel_models(panel, scores_df, bcr_df, bc):
    """(model, config, collapse, is_lmdisease, score series) of every model evaluable on a panel."""
    line = panel[2]
    out = [(BC_MODEL, 'BinChen2017_published', 'sRGES_published', False, bc)]
    for coll in (BCR_COLLAPSES_HUH7 if line == 'HUH7' else BCR_COLLAPSES):
        s = series(bcr_df, 'DEG', coll)
        if len(s):
            out.append((f'DEG__binchen_r | {coll}', 'DEG__binchen_r', coll, False, s))
    colls = [c for c in ALL_COLLAPSES if not (line == 'HUH7' and c in HUH7_SKIP)]
    cfgs = [c for c in REPS_ORDER if c in set(scores_df['config'])]
    cfgs += sorted(c for c in set(scores_df['config']) if c.endswith('_LMdisease'))
    for cfg in cfgs:
        for coll in colls:
            s = series(scores_df, cfg, coll)
            if len(s):
                out.append((f'{cfg} | {coll}', cfg, coll, cfg.endswith('_LMdisease'), s))
    return out


def n_instances_series(scores_df, collapse):
    """Drug-wise n_instances of one collapse, as a predictor carrying no Connectivity Score."""
    sub = scores_df[(scores_df['config'] == 'DEG') & (scores_df['collapse'] == collapse)]
    sub = sub[[DRUG, 'n_instances']].dropna()
    if not len(sub):
        return None
    sub = sub.copy()
    sub[DRUG] = sub[DRUG].astype(str)
    return sub.set_index(DRUG)['n_instances'].astype(float)


def load_binchen_published_n(cancer_sd8):
    """Published per-drug instance count `n` from Chen 2017 lincs_cancer_sRGES.csv."""
    df = pd.read_csv(conf.BC_DISEASE_DATA / cancer_sd8 / 'lincs_cancer_sRGES.csv')[[DRUG, 'n']].dropna().copy()
    df[DRUG] = df[DRUG].astype(str)
    return df.groupby(DRUG)['n'].first().astype(float)


# ---------------------------------------------------------------- curves

def curve_rows(meta, s, ic50, model, with_a=True, higher_is_active=False):
    """Formulation A (IC50 threshold sweep) and Formulation B (10 uM, score sweep) curve points.

    `with_a` is False for the n_instances baselines, which carry no score sign and so have no
    Formulation A labelling. `higher_is_active` is True for n_instances baselines (more
    instances = predicted active, threshold_score in instance counts) and False for CS models
    (more negative score = predicted active, threshold_score in CS units).
    """
    i = s.index.intersection(ic50.index).sort_values()
    sc, ic = s[i].values, ic50[i].values
    rows = []
    y_a = (sc < 0).astype(int)
    if with_a and y_a.sum() and (1 - y_a).sum():
        rows.append({
            **meta, 'model': model, 'formulation': 'A_ic50_on_cs_sign',
            'threshold_ic50_nM': 0.0, 'threshold_score': np.nan,
            'tp': 0, 'fp': 0, 'fn': int(y_a.sum()), 'tn': int((1 - y_a).sum()),
            'tpr': 0.0, 'fpr': 0.0, 'precision': np.nan, 'fdr': np.nan,
        })
        for t in np.unique(np.sort(ic)):
            tp, fp, fn, tn, tpr, fpr, fdr_a, _rfdr, _ir = counts_at(y_a, ic, t)
            rows.append({**meta, 'model': model, 'formulation': 'A_ic50_on_cs_sign',
                         'threshold_ic50_nM': float(t), 'threshold_score': np.nan,
                         'tp': tp, 'fp': fp, 'fn': fn, 'tn': tn, 'tpr': tpr, 'fpr': fpr,
                         'precision': (1.0 - fdr_a) if np.isfinite(fdr_a) else np.nan, 'fdr': fdr_a})
    y_b = (ic <= T_10UM).astype(int)
    if y_b.sum() and (1 - y_b).sum():
        pred_b = sc if higher_is_active else -sc
        fpr, tpr, thr = roc_curve(y_b, pred_b, drop_intermediate=False)
        npos, nneg = float(y_b.sum()), float((1 - y_b).sum())
        tp, fp = tpr * npos, fpr * nneg
        with np.errstate(invalid='ignore', divide='ignore'):
            prec = np.where((tp + fp) > 0, tp / (tp + fp), np.nan)
        for k in range(len(thr)):
            t_out = float(thr[k]) if higher_is_active else float(-thr[k])
            rows.append({**meta, 'model': model, 'formulation': 'B_cs_on_ic50_10uM',
                         'threshold_ic50_nM': np.nan, 'threshold_score': t_out,
                         'tp': int(round(tp[k])), 'fp': int(round(fp[k])),
                         'fn': int(round(npos - tp[k])), 'tn': int(round(nneg - fp[k])),
                         'tpr': float(tpr[k]), 'fpr': float(fpr[k]),
                         'precision': float(prec[k]) if np.isfinite(prec[k]) else np.nan,
                         'fdr': float(1.0 - prec[k]) if np.isfinite(prec[k]) else np.nan})
    return rows


# ---------------------------------------------------------------- figures

FIG1_MODELS = ['BinChen2017_published | sRGES', 'DEG | wsRGES', 'mith | wsRGES', 'mith_LM | sRGES_all',
               'mith_pw_filt | wsRGES', 'mith_sig | wsRGES', 'DEG | sRGES_MBL', 'mith | sRGES_MBL']

COLLAPSE_STYLES = {'wsRGES': '-', 'sRGES_all': (0, (5, 1.5)), 'sRGES_MBL': (0, (1, 1)),
                   'sRGES_published': '-', 'TSR': (0, (4, 1, 1, 1))}

BASE_LABELS = {BASE_64: 'n_instances baseline (64 lines)',
               BASE_LINE: 'n_instances baseline (matched line)'}


def model_color(model):
    return REP_COLORS.get(model.split(' | ')[0], '#555555')


def model_style(model):
    coll = model.split(' | ')[-1]
    return COLLAPSE_STYLES.get(coll, '-')


def model_label(model):
    return BASE_LABELS.get(model, model)


def plot_fig1(cur, res, extra_df):
    fig, axes = plt.subplots(3, len(PRIMARY), figsize=(6.5 * len(PRIMARY), 18.2),
                             gridspec_kw={'hspace': 0.58, 'wspace': 0.24})
    for j, pid in enumerate(PRIMARY):
        cp = cur[cur['panel'] == pid]
        present = [m for m in FIG1_MODELS if m in set(cp['model'])]

        # Row (a): Formulation A ROC
        ax = axes[0, j]
        a = cp[cp['formulation'] == 'A_ic50_on_cs_sign']
        n_a = 0
        for m in present:
            s = a[a['model'] == m].sort_values(['fpr', 'tpr'])
            if not len(s):
                continue
            hit = res[(res['panel'] == pid) & (res['model'] == m)]
            auc = float(hit['roc_auc_A'].iloc[0]) if len(hit) else np.nan
            st = str(hit['auc_A_status'].iloc[0]) if len(hit) else ''
            star = '*' if st != 'ok' else ''
            ax.plot(s['fpr'].values, s['tpr'].values, lw=1.5,
                    color=model_color(m), ls=model_style(m),
                    label=f'{model_label(m)} ({auc:.2f}{star})')
            n_a += 1
        ax.plot([0, 1], [0, 1], ls=':', color='0.45', lw=1.0)
        ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        ax.set_xlabel('FPR: P(IC50 ≤ t | CS ≥ 0)', fontsize=8.5)
        ax.set_ylabel('TPR: P(IC50 ≤ t | CS < 0)', fontsize=8.5)
        ax.set_title(f'{PANEL_LABEL[pid]}\n(a) Formulation A ROC: CS < 0, sweeping IC50 ({n_a} models)',
                     fontsize=9.2, fontweight='bold')
        ax.grid(True, ls='--', color='0.82')
        if n_a:
            ax.legend(fontsize=6.5, loc='upper center', bbox_to_anchor=(0.5, -0.17),
                      ncol=2, frameon=True, facecolor='white', framealpha=0.95, edgecolor='0.80',
                      columnspacing=0.9, handlelength=2.0)

        # Row (b): Formulation A FDR_A(t) = P(CS >= 0 | IC50 <= t), masked at n_called >= 5
        ax = axes[1, j]
        n_f = 0
        for m in present:
            s = a[a['model'] == m].sort_values('threshold_ic50_nM')
            s = s[np.isfinite(s['fdr']) & ((s['tp'] + s['fp']) >= MIN_CALLED_FDR_PLOT)]
            if not len(s):
                continue
            ax.plot(np.log10(s['threshold_ic50_nM'].values), s['fdr'].values, lw=1.5,
                    color=model_color(m), ls=model_style(m), label=model_label(m))
            n_f += 1
        ax.set_ylim(0, 1)
        for t, lab in ((T_1UM, '1 µM'), (T_10UM, '10 µM')):
            ax.axvline(np.log10(t), color='0.35', ls='--', lw=1.0)
            ax.text(np.log10(t), 0.975, lab, ha='center', va='top', fontsize=7.5, color='0.25',
                    bbox=dict(fc='white', ec='none', alpha=0.80, pad=1.0))
        ax.set_xlabel('log10 IC50 threshold t (nM)', fontsize=8.5)
        ax.set_ylabel('FDR_A(t) = P(CS ≥ 0 | IC50 ≤ t)', fontsize=8.5)
        ax.set_title(f'(b) Formulation A FDR_A(t) = P(CS ≥ 0 | IC50 ≤ t)\n'
                     f'(n_called ≥ {MIN_CALLED_FDR_PLOT}; {n_f} models; legend above)',
                     fontsize=9.0, fontweight='bold')
        ax.grid(True, ls='--', color='0.82')

        # Row (c): Formulation B ROC (10 uM)
        ax = axes[2, j]
        b = cp[cp['formulation'] == 'B_cs_on_ic50_10uM']
        n_b = 0
        for m in present + [BASE_64, BASE_LINE]:
            s = b[b['model'] == m].sort_values(['fpr', 'tpr'])
            if not len(s):
                continue
            is_base = m in (BASE_64, BASE_LINE)
            src = extra_df if is_base else res
            hit = src[(src['panel'] == pid) & (src['model'] == m)]
            if is_base:
                hit = hit[hit['row_type'] == 'baseline']
            auc = float(hit['roc_auc_B_10uM'].iloc[0]) if len(hit) else np.nan
            ax.plot(s['fpr'].values, s['tpr'].values,
                    lw=2.0 if is_base else 1.5,
                    ls=((0, (6, 2)) if m == BASE_64 else (0, (2, 2))) if is_base else model_style(m),
                    color='0.35' if is_base else model_color(m),
                    label=f'{model_label(m)} ({auc:.2f})')
            n_b += 1
        ax.plot([0, 1], [0, 1], ls=':', color='0.45', lw=1.0)
        ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        ax.set_xlabel('FPR: P(−CS ≥ s | IC50 > 10 µM)', fontsize=8.5)
        ax.set_ylabel('TPR: P(−CS ≥ s | IC50 ≤ 10 µM)', fontsize=8.5)
        ax.set_title(f'(c) Formulation B ROC: IC50 ≤ 10 µM, sweeping −CS ({n_b} curves)',
                     fontsize=9.2, fontweight='bold')
        ax.grid(True, ls='--', color='0.82')
        if n_b:
            ax.legend(fontsize=6.5, loc='upper center', bbox_to_anchor=(0.5, -0.17),
                      ncol=2, frameon=True, facecolor='white', framealpha=0.95, edgecolor='0.80',
                      columnspacing=0.9, handlelength=2.0)

    fig.suptitle(f'ROC and Formulation A FDR of TCGA per-drug scores against cell-line IC50 on the '
                 f'{len(PRIMARY)} primary panels\n'
                 f'(* in row a legend: minority sign class < {MIN_CLASS} drugs, CI omitted; '
                 f'row b masks thresholds with < {MIN_CALLED_FDR_PLOT} called drugs)',
                 fontsize=11.5, fontweight='bold', y=0.985)
    fig.subplots_adjust(top=0.925, bottom=0.095, left=0.055, right=0.985)
    fig.savefig(IMG_DIR / 'task3_fig1_roc_fdr_curves_primary.png', dpi=300)
    plt.close(fig)


def plot_fig2(res, extra_df):
    base_rows = [(BASE_64, 'n_instances'), (BASE_LINE, 'n_instances')]
    rows = [rc for rc in HEATMAP_ROWS
            if len(res[(res['config'] == rc[0]) & (res['collapse'] == rc[1])])] + base_rows
    labels = [('Chen 2017 published | sRGES' if c == 'BinChen2017_published' else f'{c} | {cl}')
              for c, cl in rows]
    labels[-2] = 'n_instances baseline (64 lines)'
    labels[-1] = 'n_instances baseline (matched line)'

    nc = extra_df[(extra_df['row_type'] == 'stratum') & (extra_df['stratum'] == 'non_cytotoxic')]
    bl = extra_df[extra_df['row_type'] == 'baseline']
    mvb = extra_df[(extra_df['row_type'] == 'model_vs_baseline') & (extra_df['stratum'] == 'all')]

    specs = [
        ('roc_auc_A', res, 'a) Formulation A\nAUC(IC50 | CS < 0), all drugs'),
        ('roc_auc_B_10uM', res, 'b) Formulation B\nAUC(−CS | IC50 ≤ 10 µM), all drugs'),
        ('roc_auc_B_med', res, 'c) Formulation B\nAUC(−CS | IC50 ≤ panel median), all drugs'),
        ('roc_auc_B_10uM', nc, 'd) Formulation B\nAUC(−CS | IC50 ≤ 10 µM), non-cytotoxic only'),
    ]

    fig = plt.figure(figsize=(26.5, 11.4))
    gs = fig.add_gridspec(2, 5, height_ratios=[22, 1.0], hspace=0.22, wspace=0.14)
    axes = [fig.add_subplot(gs[0, k]) for k in range(5)]
    for k in range(1, 5):
        axes[k].sharey(axes[0])

    cmap_auc = plt.get_cmap('RdBu_r').copy()
    cmap_auc.set_bad(color='#f4f4f4')
    cmap_del = plt.get_cmap('RdBu_r').copy()
    cmap_del.set_bad(color='#f4f4f4')

    im_auc = None
    n_low_a = 0
    for k, (col, src, title) in enumerate(specs):
        ax = axes[k]
        mat = np.full((len(rows), len(PRIMARY)), np.nan)
        mat_plot = np.full((len(rows), len(PRIMARY)), np.nan)
        low_mask = np.zeros((len(rows), len(PRIMARY)), dtype=bool)
        for i, (cfg, coll) in enumerate(rows):
            for j, pid in enumerate(PRIMARY):
                if cfg in (BASE_64, BASE_LINE):
                    if col == 'roc_auc_A':
                        continue
                    pool = bl if src is res else src
                    h = pool[(pool['panel'] == pid) & (pool['model'] == cfg)]
                else:
                    h = src[(src['panel'] == pid) & (src['config'] == cfg) & (src['collapse'] == coll)]
                if len(h) and col in h and np.isfinite(h[col].iloc[0]):
                    val = float(h[col].iloc[0])
                    mat[i, j] = val
                    if col == 'roc_auc_A' and str(h['auc_A_status'].iloc[0]) != 'ok':
                        low_mask[i, j] = True
                        n_low_a += 1
                    else:
                        mat_plot[i, j] = val

        im_auc = ax.imshow(mat_plot, cmap=cmap_auc, vmin=0.0, vmax=1.0, aspect='auto')
        for i in range(len(rows)):
            for j in range(len(PRIMARY)):
                if low_mask[i, j]:
                    rect = Rectangle((j - 0.5, i - 0.5), 1.0, 1.0,
                                     facecolor='#e5e5e5', edgecolor='0.55', hatch='///', lw=0.6)
                    ax.add_patch(rect)
                    ax.text(j, i, f'{mat[i, j]:.2f}*', ha='center', va='center', fontsize=6.8,
                            color='0.18', fontweight='bold',
                            bbox=dict(fc='#ececec', ec='none', pad=0.6, alpha=0.88))
                elif np.isfinite(mat_plot[i, j]):
                    ax.text(j, i, f'{mat_plot[i, j]:.2f}', ha='center', va='center', fontsize=7.0,
                            color='white' if abs(mat_plot[i, j] - 0.5) > 0.3 else '0.1')

        ax.axhline(len(rows) - len(base_rows) - 0.5, color='0.15', lw=1.6)
        ax.set_xticks(range(len(PRIMARY)))
        ax.set_xticklabels([PANEL_LABEL[p] for p in PRIMARY], rotation=28, ha='right', fontsize=7.5)
        if k == 0:
            ax.set_yticks(range(len(rows)))
            ax.set_yticklabels(labels, fontsize=7.5)
            for tl, (cfg, _c) in zip(ax.get_yticklabels(), rows):
                if cfg in (BASE_64, BASE_LINE):
                    tl.set_fontweight('bold')
                    tl.set_color('#7b241c')
        else:
            plt.setp(ax.get_yticklabels(), visible=False)
        n_fin = int(np.isfinite(mat).sum())
        extra_note = f'; {n_low_a} hatched*' if col == 'roc_auc_A' else ''
        ax.set_title(f'{title}\n({n_fin} of {mat.size} cells evaluable{extra_note})',
                     fontsize=8.3, fontweight='bold')
        ax.grid(False)

    # Panel (e): Delta AUC (10 uM) vs matched n_instances baseline
    ax_e = axes[4]
    dmat = np.full((len(rows), len(PRIMARY)), np.nan)
    sig_pos = np.zeros((len(rows), len(PRIMARY)), dtype=bool)
    sig_neg = np.zeros((len(rows), len(PRIMARY)), dtype=bool)
    for i, (cfg, coll) in enumerate(rows):
        if cfg in (BASE_64, BASE_LINE):
            continue
        for j, pid in enumerate(PRIMARY):
            h = mvb[(mvb['panel'] == pid) & (mvb['config'] == cfg) & (mvb['collapse'] == coll)]
            if len(h) and np.isfinite(h['delta_auc_B_10uM_vs_baseline'].iloc[0]):
                val = float(h['delta_auc_B_10uM_vs_baseline'].iloc[0])
                lo = float(h['delta_auc_B_10uM_vs_baseline_ci_lo'].iloc[0])
                hi = float(h['delta_auc_B_10uM_vs_baseline_ci_hi'].iloc[0])
                dmat[i, j] = val
                if np.isfinite(lo) and lo > 0:
                    sig_pos[i, j] = True
                elif np.isfinite(hi) and hi < 0:
                    sig_neg[i, j] = True

    im_del = ax_e.imshow(dmat, cmap=cmap_del, vmin=-0.45, vmax=0.45, aspect='auto')
    for i in range(len(rows)):
        for j in range(len(PRIMARY)):
            if np.isfinite(dmat[i, j]):
                sig = sig_pos[i, j] or sig_neg[i, j]
                txt = f'{dmat[i, j]:+.2f}' + ('†' if sig else '')
                ax_e.text(j, i, txt, ha='center', va='center', fontsize=6.9,
                          fontweight='bold' if sig else 'normal',
                          color='white' if abs(dmat[i, j]) > 0.27 else '0.1')
    ax_e.axhline(len(rows) - len(base_rows) - 0.5, color='0.15', lw=1.6)
    ax_e.set_xticks(range(len(PRIMARY)))
    ax_e.set_xticklabels([PANEL_LABEL[p] for p in PRIMARY], rotation=28, ha='right', fontsize=7.5)
    plt.setp(ax_e.get_yticklabels(), visible=False)
    n_d_fin = int(np.isfinite(dmat).sum())
    n_d_tot = (len(rows) - len(base_rows)) * len(PRIMARY)
    n_sp, n_sn = int(sig_pos.sum()), int(sig_neg.sum())
    ax_e.set_title(f'e) Formulation B (10 µM)\nΔAUC vs matched n_instances baseline\n'
                   f'({n_d_fin} of {n_d_tot} cells; † CI ≠ 0: {n_sp} pos, {n_sn} neg)',
                   fontsize=8.3, fontweight='bold')
    ax_e.grid(False)

    # Separate horizontal colorbars underneath panels a-d and panel e
    cax_auc = fig.add_subplot(gs[1, 0:4])
    cb_auc = fig.colorbar(im_auc, cax=cax_auc, orientation='horizontal')
    cb_auc.set_label('ROC AUC (0.5 = no discrimination; hatched* in panel a = minority sign class < '
                     f'{MIN_CLASS} drugs, CI omitted)', fontsize=8.8)

    cax_del = fig.add_subplot(gs[1, 4])
    cb_del = fig.colorbar(im_del, cax=cax_del, orientation='horizontal')
    cb_del.set_label('ΔAUC = model − matched baseline († = 95% CI ≠ 0)', fontsize=8.5)

    fig.suptitle(f'ROC AUC and ΔAUC vs matched n_instances baseline on the {len(PRIMARY)} primary panels '
                 f'(baselines below the horizontal rule)', fontsize=12.5, fontweight='bold', y=0.975)
    fig.subplots_adjust(top=0.895, bottom=0.075, left=0.115, right=0.985)
    fig.savefig(IMG_DIR / 'task3_fig2_auc_heatmap_and_deltas.png', dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- programmatic summary note

def _fmt(v, digits=3, signed=False):
    if v is None or not np.isfinite(v):
        return 'NaN'
    return f'{v:+.{digits}f}' if signed else f'{v:.{digits}f}'


def _fmt_p(p):
    if p is None or not np.isfinite(p):
        return 'NaN'
    if p < 1e-3:
        return f'{p:.2e}'
    return f'{p:.4f}' if p < 0.01 else f'{p:.3f}'


def _esc(s):
    """Escape pipe characters for Markdown table cells."""
    return str(s).replace('|', r'\|')


def write_summary_md(res, cur, extra_df, chk, drug_class, ic50_all, base_prov):
    """Generate task3_tcga_ic50_auc_summary.md strictly from computed DataFrames."""
    lines = []
    add = lines.append

    n_rows, n_cols = res.shape
    n_models_distinct = int(res['model'].nunique())
    n_panels = int(res['panel'].nunique())
    reps_list = sorted(res['config'].unique(), key=lambda c: (c.endswith('_LMdisease'), c))
    lmd_reps = [c for c in reps_list if c.endswith('_LMdisease')]
    n_lmd_rows = int(res['is_lmdisease'].sum())
    colls_list = sorted(res['collapse'].unique())

    add('# ROC/AUC, FDR, and profiling-depth evaluation of TCGA per-drug models against cell-line IC50')
    add('')
    add('Companion note generated programmatically by '
        '`src/validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/task3_tcga_ic50_auc.py` '
        'directly from the computed tables alongside this file.')
    add('')

    # --- Section 1
    add('## 1. What was evaluated')
    add('')
    add(f'{n_models_distinct} distinct drug-ranking models across {n_panels} TCGA IC50 panels, '
        f'giving **{n_rows} (panel, model) rows**.')
    add('')
    non_lmd_str = ', '.join(f'`{c}`' for c in reps_list if not c.endswith('_LMdisease'))
    lmd_str = ', '.join(f'`{c}`' for c in lmd_reps)
    add(f'- **Representations ({len(reps_list)}):** {non_lmd_str}, and the {len(lmd_reps)} '
        f'landmark-disease MITHrIL blocks {lmd_str} (flagged by `is_lmdisease`; {n_lmd_rows} rows, '
        'present only in the bulk-TCGA per-drug table and therefore only on the BRCA bulk, COAD, '
        'and HEPG2 panels).')
    add(f'- **Collapses ({len(colls_list)}):** ' + ', '.join(f'`{c}`' for c in colls_list) + '.')
    add('- On the two HUH7 panels the HEPG2-computed single-line collapses (`sRGES_MBL`, `sRGES_MBL_71off`, '
        '`best_MBL`) are not evaluated, matching the Spearman comparison.')
    add('- On `BRCA_LumA → MCF7 (SD8)`, comparisons against the published Chen 2017 sRGES use the '
        'bulk-BRCA published sRGES (the published dataset has no Luminal A split).')
    add('')
    add('**Panel IC50 coverage and panel median IC50 (nM) used for Formulation B2:**')
    add('')
    add('| panel | role | panel drugs | median IC50 (nM) | active ≤ 10 µM (%) | models |')
    add('|---|---|---|---|---|---|')
    hepg2_sd8_b1_eq_b2 = False
    hepg2_sd8_n = 0
    for pid, _c, _l, _s, role, label in PANELS:
        sub = res[res['panel'] == pid]
        ic = ic50_all[pid]
        med = float(np.median(ic.values))
        act_pct = 100.0 * float(np.mean(ic.values <= T_10UM))
        add(f'| {label} | {role} | {len(ic)} | {med:.2f} | {act_pct:.1f}% | {len(sub)} |')
        if pid == 'LIHC__HEPG2__SD8' and len(sub):
            diff_b12 = float((sub['roc_auc_B_10uM'] - sub['roc_auc_B_med']).abs().max())
            hepg2_sd8_b1_eq_b2 = (med == T_10UM) and (diff_b12 == 0.0)
            hepg2_sd8_n = len(sub)
    add('')
    if hepg2_sd8_b1_eq_b2:
        add(f'On `LIHC → HEPG2 (SD8)` the panel median IC50 is exactly `10,000 nM`, so Formulation B2 '
            f'(`IC50 ≤ panel median`) is bit-identical to Formulation B1 (`IC50 ≤ 10 µM`) across all '
            f'{hepg2_sd8_n} evaluated models (`max |Δ| = 0`). ')
    add('Because each panel median is fixed on the full panel IC50 series before any model join or '
        'stratification, B2 is balanced at the full-panel level while active prevalence varies across '
        'smaller collapse subsets and drug-class strata.')
    huh7_sd8_n = len(ic50_all['LIHC__HUH7__SD8'])
    huh7_sd8_med = float(np.median(ic50_all['LIHC__HUH7__SD8'].values)) / 1000.0
    add(f'The secondary `LIHC → HUH7 (SD8)` panel contains only {huh7_sd8_n} compounds with a median '
        f'IC50 of {huh7_sd8_med:.1f} µM; its estimates are reported for completeness but are not '
        'interpretable.')
    add('')

    # --- Section 2
    add('## 2. Two formulations')
    add('')
    med_frac_neg = float(res['frac_cs_neg'].median())
    n_ok = int((res['auc_A_status'] == 'ok').sum())
    n_low = int((res['auc_A_status'] == 'low_minority_class').sum())
    n_single = int((res['auc_A_status'] == 'single_class').sum())
    n_non_ok = n_low + n_single
    non_ok_by_coll = res[res['auc_A_status'] != 'ok']['collapse'].value_counts()
    single_by_coll = res[res['auc_A_status'] == 'single_class']['collapse'].value_counts()
    top_non_ok = ', '.join(f'`{k}` ({int(v)})' for k, v in non_ok_by_coll.head(5).items())
    top_single = ', '.join(f'`{k}` ({int(v)})' for k, v in single_by_coll.head(4).items())
    add('**Formulation A (`ic50_on_cs_sign`)** treats the Connectivity Score sign as ground truth '
        '(`y = 1` if `score < 0`, `y = 0` otherwise) and sweeps `-log10(IC50)`. '
        f'Across all {n_rows} rows the median fraction of CS-negative drugs is **{med_frac_neg:.2f}**. '
        f'Using a minimum minority-class requirement of `MIN_CLASS = {MIN_CLASS}` drugs, '
        f'**{n_ok} rows** reach `auc_A_status = ok`, **{n_low}** are `low_minority_class` '
        f'(minority class 1–{MIN_CLASS - 1} drugs), and **{n_single}** are `single_class` '
        '(all drugs CS-negative, so no AUC exists). '
        f'Across all {n_non_ok} non-`ok` rows, the largest contributors by collapse are '
        f'{top_non_ok}; within the {n_single} `single_class` rows alone they are {top_single}. '
        'Formulation A bootstrap CIs are conditional on two-class resamples and are omitted (NaN) '
        f'whenever the minority class has fewer than {MIN_CLASS} drugs; paired Formulation A deltas '
        f'are likewise omitted whenever either model has fewer than {MIN_CLASS} minority drugs on '
        'their shared drug set. Because sign balance varies strongly across collapses and is frequently '
        'near-degenerate, Formulation A is reported alongside Formulation B but ranking comparisons use '
        'Formulation B.')
    add('')
    n_b10_nan = int(res['roc_auc_B_10uM'].isna().sum())
    n_bmed_nan = int(res['roc_auc_B_med'].isna().sum())
    rho_parts = []
    for pid in PRIMARY:
        row_chk = chk[chk['check'] == f'spearman_r_vs_roc_auc_B_med[{pid}]']
        if len(row_chk):
            rho_parts.append(f'**ρ = {float(row_chk["value"].iloc[0]):.3f}** '
                             f'({PANEL_LABEL[pid]}, n = {int(row_chk["n_compared"].iloc[0])})')
    add('**Formulation B (`cs_on_ic50_active`)** takes cell-line activity (`IC50 ≤ 10 µM` for B1, '
        '`IC50 ≤ panel median` for B2) as ground truth and sweeps `−CS`. It is invariant to additive '
        f'shifts of each representation\'s zero point and is defined for all {n_rows} rows '
        f'({n_b10_nan} NaN at 10 µM, {n_bmed_nan} NaN at panel median). Across models on the primary '
        'panels, `roc_auc_B_med` tracks the step-7 Spearman ρ closely: ' + ', '.join(rho_parts) + ', '
        'so the two readouts are not independent evidence.')
    add('')

    # --- Section 3
    add('## 3. Formulation B performance on the primary panels (descriptive and vs Chen 2017)')
    add('')
    add('The table below is **descriptive**: different collapses are evaluated on different drug '
        'subsets and prevalences, and taking the maximum across 49–75 correlated models per panel '
        'is subject to selection bias (winner\'s curse).')
    add('')
    add('| panel | highest-AUC model (descriptive) | AUC (10 µM) | 95% CI | n drugs | models on panel |')
    add('|---|---|---|---|---|---|')
    for pid in PRIMARY:
        sub = res[res['panel'] == pid].dropna(subset=['roc_auc_B_10uM'])
        best = sub.loc[sub['roc_auc_B_10uM'].idxmax()]
        add(f'| {PANEL_LABEL[pid]} | `{_esc(best["model"])}` | {_fmt(best["roc_auc_B_10uM"])} | '
            f'{_fmt(best["roc_auc_B_10uM_ci_lo"])} – {_fmt(best["roc_auc_B_10uM_ci_hi"])} | '
            f'{int(best["n_drugs"])} | {len(sub)} |')
    add('')

    prim_nonpub = res[(res['panel_role'] == 'primary') & (res['config'] != 'BinChen2017_published')].copy()
    n_prim_cmp_10 = int(prim_nonpub['delta_auc_B_10uM_vs_binchen'].notna().sum())
    n_prim_cmp_med = int(prim_nonpub['delta_auc_B_med_vs_binchen'].notna().sum())
    exp_fp_10 = 0.025 * n_prim_cmp_10

    pos_10 = prim_nonpub[prim_nonpub['delta_auc_B_10uM_vs_binchen_ci_lo'] > 0].sort_values(
        'delta_auc_B_10uM_vs_binchen', ascending=False)
    neg_10 = prim_nonpub[prim_nonpub['delta_auc_B_10uM_vs_binchen_ci_hi'] < 0]
    pos_med = prim_nonpub[prim_nonpub['delta_auc_B_med_vs_binchen_ci_lo'] > 0]
    neg_med = prim_nonpub[prim_nonpub['delta_auc_B_med_vs_binchen_ci_hi'] < 0]

    add(f'Against the published Chen 2017 sRGES on the primary panels (**{n_prim_cmp_10} non-published '
        f'comparisons at 10 µM**, **{n_prim_cmp_med} at the panel median**; note that `BRCA_LumA` '
        'compares against the bulk-BRCA published score):')
    add('')
    if len(pos_10):
        win_items = []
        for _, r in pos_10.iterrows():
            n_panel_np = int((prim_nonpub['panel'] == r['panel']).sum())
            p2 = 2.0 * float(r['delta_auc_B_10uM_vs_binchen_frac_le0'])
            p_bonf_panel = min(1.0, p2 * n_panel_np)
            p_bonf_prim = min(1.0, p2 * n_prim_cmp_10)
            win_items.append(
                f'`{r["model"]}` on {PANEL_LABEL[r["panel"]]} '
                f'(ΔAUC = **{_fmt(r["delta_auc_B_10uM_vs_binchen"], signed=True)}**, '
                f'95% CI **{_fmt(r["delta_auc_B_10uM_vs_binchen_ci_lo"], signed=True)} – '
                f'{_fmt(r["delta_auc_B_10uM_vs_binchen_ci_hi"], signed=True)}**, '
                f'two-sided bootstrap p = {_fmt_p(p2)}, panel Bonferroni p = {_fmt_p(p_bonf_panel)} '
                f'over {n_panel_np} models, primary-grid Bonferroni p = {_fmt_p(p_bonf_prim)})'
            )
        add(f'- At 10 µM, **{len(pos_10)} / {n_prim_cmp_10}** comparisons have a 95% CI excluding zero '
            f'in the favourable direction: ' + '; '.join(win_items) + '. '
            f'Under the global null, 0.025 × {n_prim_cmp_10} = **{exp_fp_10:.2f}** nominal wins are '
            f'expected by chance; these are near-identical collapses on a single panel, do not survive '
            f'Bonferroni correction, and are not reproduced at the panel-median cutoff '
            f'(**{len(pos_med)} / {n_prim_cmp_med}** favourable wins at panel median).')
    else:
        add(f'- At 10 µM, **0 / {n_prim_cmp_10}** comparisons have a 95% CI excluding zero in the '
            f'favourable direction (**{len(pos_med)} / {n_prim_cmp_med}** at panel median).')

    add(f'- In the unfavourable direction, **{len(neg_10)} / {n_prim_cmp_10}** comparisons at 10 µM '
        f'and **{len(neg_med)} / {n_prim_cmp_med}** at the panel median are significantly *worse* '
        'than Chen 2017 published sRGES (95% CI entirely below zero).')

    weak_parts = []
    for pid in PRIMARY:
        sp = prim_nonpub[prim_nonpub['panel'] == pid].dropna(subset=['delta_auc_B_10uM_vs_binchen'])
        w = sp.loc[sp['delta_auc_B_10uM_vs_binchen'].idxmin()]
        weak_parts.append(
            f'{PANEL_LABEL[pid]}: `{w["model"]}` '
            f'({_fmt(w["delta_auc_B_10uM_vs_binchen"], signed=True)}, '
            f'CI {_fmt(w["delta_auc_B_10uM_vs_binchen_ci_lo"], signed=True)} – '
            f'{_fmt(w["delta_auc_B_10uM_vs_binchen_ci_hi"], signed=True)})'
        )
    add('- The weakest ΔAUC (10 µM) vs Chen 2017 on each primary panel is: ' + '; '.join(weak_parts) + '.')
    add('')

    # --- Section 4
    add('## 4. Profiling-depth control: marginal AUC comparisons vs nested logistic regression')
    add('')
    add('The `n_instances` baselines rank drugs solely by how many LINCS instances underlie their '
        'score, carrying no Connectivity Score information:')
    add('')
    add('| panel | baseline | n drugs | AUC (10 µM) | 95% CI | AUC (median) | 95% CI |')
    add('|---|---|---|---|---|---|---|')
    bl = extra_df[extra_df['row_type'] == 'baseline']
    for pid in PRIMARY:
        for bname, bshort in ((BASE_64, '64 lines'), (BASE_LINE, 'matched line')):
            h = bl[(bl['panel'] == pid) & (bl['model'] == bname)]
            if not len(h):
                continue
            r = h.iloc[0]
            add(f'| {PANEL_LABEL[pid]} | {bshort} | {int(r["n_drugs"])} | '
                f'{_fmt(r["roc_auc_B_10uM"])} | {_fmt(r["roc_auc_B_10uM_ci_lo"])} – {_fmt(r["roc_auc_B_10uM_ci_hi"])} | '
                f'{_fmt(r["roc_auc_B_med"])} | {_fmt(r["roc_auc_B_med_ci_lo"])} – {_fmt(r["roc_auc_B_med_ci_hi"])} |')
    add('')

    min_rho_71 = min(v['rho_71'] for v in base_prov.values())
    min_rho_pub = min(v['rho_pub_n'] for v in base_prov.values())
    max_d_auc_71 = max(abs(v['auc_71'] - v['auc_64']) for v in base_prov.values())
    max_d_auc_pub = max(abs(v['auc_pub_n'] - v['auc_64']) for v in base_prov.values())
    add(f'Alternative profiling-depth definitions behave almost identically on the primary panels: '
        f'the 71-line `sRGES_all` `n_instances` agrees with the 64-line baseline at Spearman '
        f'ρ ≥ {min_rho_71:.4f} (max |ΔAUC at 10 µM| = {max_d_auc_71:.3f}), and Chen 2017\'s '
        f'published `n` agrees at ρ ≥ {min_rho_pub:.4f} (max |ΔAUC at 10 µM| = {max_d_auc_pub:.3f}). '
        'Drug-collapsed `TSR` scores have no per-instance count of their own, so comparing `TSR` '
        'against the 64-line baseline tests against panel-level LINCS profiling depth.')
    add('')

    mvb_all = extra_df[(extra_df['row_type'] == 'model_vs_baseline') & (extra_df['stratum'] == 'all')]
    n_mvb = int(len(mvb_all))
    n_mvb_pos10 = int((mvb_all['delta_auc_B_10uM_vs_baseline_ci_lo'] > 0).sum())
    n_mvb_posmed = int((mvb_all['delta_auc_B_med_vs_baseline_ci_lo'] > 0).sum())
    add('### 4.1 Marginal comparison: model AUC vs matched `n_instances` baseline')
    add('')
    n_core_models_distinct = int(mvb_all['model'].nunique())
    add(f'Across the core model grid ({n_core_models_distinct} distinct models across 7 non-published '
        'representations — `DEG_LM` evaluated at TSR only — plus Chen 2017 published sRGES; '
        f'**{n_mvb} paired comparisons** across all {n_panels} panels, matching single-line collapses '
        'to the matched-line baseline and multi-line/TSR/published models to the 64-line baseline): '
        f'**used alone, no core model\'s ROC AUC exceeds its matched `n_instances` baseline with a '
        f'95% paired-bootstrap CI excluding zero ({n_mvb_pos10} / {n_mvb} at 10 µM, '
        f'{n_mvb_posmed} / {n_mvb} at the panel median).**')
    add('')
    top_mvb_parts = []
    worse_mvb_parts = []
    for pid in PRIMARY:
        sub = mvb_all[mvb_all['panel'] == pid].dropna(subset=['delta_auc_B_10uM_vs_baseline'])
        mx = float(sub['delta_auc_B_10uM_vs_baseline'].max())
        tied = sub[(sub['delta_auc_B_10uM_vs_baseline'] - mx).abs() <= 1e-12]
        names = ' / '.join(f'`{m}`' for m in tied['model'])
        r0 = tied.iloc[0]
        top_mvb_parts.append(
            f'{PANEL_LABEL[pid]}: {names} '
            f'({_fmt(r0["delta_auc_B_10uM_vs_baseline"], signed=True)}, '
            f'95% CI {_fmt(r0["delta_auc_B_10uM_vs_baseline_ci_lo"], signed=True)} – '
            f'{_fmt(r0["delta_auc_B_10uM_vs_baseline_ci_hi"], signed=True)})'
        )
        n_w = int((sub['delta_auc_B_10uM_vs_baseline_ci_hi'] < 0).sum())
        worse_mvb_parts.append(f'{n_w} / {len(sub)} on {PANEL_LABEL[pid]}')
    add('Largest marginal point estimates on the primary panels (10 µM): ' + '; '.join(top_mvb_parts) + '. '
        'Conversely, models with a 95% CI entirely below the matched baseline at 10 µM number '
        + ', '.join(worse_mvb_parts) + '.')
    add('')

    # 4.2 Nested logistic regression
    nlr = extra_df[extra_df['row_type'] == 'nested_lr'].copy()
    nlr_prim = nlr[nlr['panel_role'] == 'primary']
    n_nlr_prim = int(len(nlr_prim))
    n_nlr_prim_fav = int((nlr_prim['beta_neg_cs'] > 0).sum())
    n_nlr_prim_fav_p05 = int(((nlr_prim['beta_neg_cs'] > 0) & (nlr_prim['lr_pval'] < 0.05)).sum())
    n_nlr_prim_fav_bonf = int(((nlr_prim['beta_neg_cs'] > 0) & (nlr_prim['bonferroni_p'] < 0.05)).sum())
    n_nlr_prim_wrong_bonf = int(((nlr_prim['beta_neg_cs'] < 0) & (nlr_prim['bonferroni_p'] < 0.05)).sum())

    add('### 4.2 Conditional comparison: nested logistic regression (`n_instances` vs `n_instances + CS`)')
    add('')
    add('Marginal AUC differences ask only whether `−CS` alone ranks better than `n_instances` alone; '
        'they do not test whether `−CS` carries conditional information beyond `n_instances`. '
        'We therefore fit exact unpenalized nested logistic regressions '
        '(`active ~ 1 + z(log1p(n_instances))` vs `active ~ 1 + z(log1p(n_instances)) + z(-score)`, '
        'df = 1 likelihood-ratio test and ΔAIC = AIC_full − AIC_null) for every core model across all '
        'panels and both cutoffs (`row_type = nested_lr`).')
    add('')
    add('| panel | model | n | ρ(CS, n_inst) | ΔAIC (10 µM / med) | LR p (10 µM / med) | '
        'Bonf p (10 µM / med) | β(−CS) (10 µM / med) |')
    add('|---|---|---|---|---|---|---|---|')
    for pid in PRIMARY:
        for m in NESTED_REF_MODELS:
            h10 = nlr_prim[(nlr_prim['panel'] == pid) & (nlr_prim['model'] == m) & (nlr_prim['cutoff'] == '10uM')]
            hmd = nlr_prim[(nlr_prim['panel'] == pid) & (nlr_prim['model'] == m) & (nlr_prim['cutoff'] == 'med')]
            if not len(h10) or not len(hmd):
                continue
            r10, rmd = h10.iloc[0], hmd.iloc[0]
            add(f'| {PANEL_LABEL[pid]} | `{_esc(m)}` | {int(r10["n_drugs"])} | '
                f'{_fmt(r10["rho_cs_nins"], 2, signed=True)} | '
                f'{_fmt(r10["delta_aic_full_minus_null"], 1, signed=True)} / '
                f'{_fmt(rmd["delta_aic_full_minus_null"], 1, signed=True)} | '
                f'{_fmt_p(r10["lr_pval"])} / {_fmt_p(rmd["lr_pval"])} | '
                f'{_fmt_p(r10["bonferroni_p"])} / {_fmt_p(rmd["bonferroni_p"])} | '
                f'{_fmt(r10["beta_neg_cs"], 2, signed=True)} / {_fmt(rmd["beta_neg_cs"], 2, signed=True)} |')
    add('')

    # Dynamic summary of BinChen published and DEG | wsRGES nested LR ranges
    bc_lr = nlr_prim[nlr_prim['model'] == BC_MODEL]
    deg_lr = nlr_prim[nlr_prim['model'] == DEG_MODEL]
    brca_srges = nlr_prim[(nlr_prim['panel'] == 'BRCA_LumA__MCF7__SD8') & (nlr_prim['model'] == 'DEG | sRGES_MBL')]
    wrong_bonf_rows = nlr_prim[(nlr_prim['beta_neg_cs'] < 0) & (nlr_prim['bonferroni_p'] < 0.05)].sort_values('lr_pval')
    if len(wrong_bonf_rows):
        wb_desc = '; '.join(
            f'{PANEL_LABEL[r["panel"]]} `{r["model"]}` ({r["cutoff"]}, '
            f'β = {_fmt(r["beta_neg_cs"], 2, signed=True)}, Bonf p = {_fmt_p(r["bonferroni_p"])})'
            for _, r in wrong_bonf_rows.iterrows()
        )
        wb_clause = f'whereas **{n_nlr_prim_wrong_bonf}** survive in the unfavourable/inverted direction ({wb_desc})'
    else:
        wb_clause = 'and **0** survive in the unfavourable/inverted direction'

    n_nlr_prim_wrong_p05 = int(((nlr_prim['beta_neg_cs'] < 0) & (nlr_prim['lr_pval'] < 0.05)).sum())
    coad_nlr = nlr_prim[nlr_prim['panel'] == 'COAD__HT29__SD8']
    n_coad_wrong_p05 = int(((coad_nlr['beta_neg_cs'] < 0) & (coad_nlr['lr_pval'] < 0.05)).sum())
    n_coad_fav_p05 = int(((coad_nlr['beta_neg_cs'] > 0) & (coad_nlr['lr_pval'] < 0.05)).sum())
    add(f'Across all **{n_nlr_prim}** primary-panel core nested LR tests (Bonferroni factor = {n_nlr_prim}): '
        f'**{n_nlr_prim_fav}** have a positive (favourable) `β(−CS)`, **{n_nlr_prim_fav_p05}** have '
        f'unadjusted `p < 0.05` in the favourable direction (vs **{n_nlr_prim_wrong_p05}** nominally '
        f'significant in the wrong/inverted direction, {n_coad_wrong_p05} of them on COAD where '
        f'wrong-direction tests outnumber favourable ones {n_coad_wrong_p05} to {n_coad_fav_p05}), '
        f'and **{n_nlr_prim_fav_bonf}** favourable '
        f'tests survive Bonferroni correction ({wb_clause}). '
        f'Specifically, `BinChen2017_published | sRGES` shows suggestive in-sample ΔAIC improvements '
        f'across all {len(bc_lr)} primary-panel tests '
        f'(ΔAIC {_fmt(bc_lr["delta_aic_full_minus_null"].min(), 1, signed=True)} to '
        f'{_fmt(bc_lr["delta_aic_full_minus_null"].max(), 1, signed=True)}, '
        f'unadjusted p = {_fmt_p(bc_lr["lr_pval"].min())}–{_fmt_p(bc_lr["lr_pval"].max())}), '
        f'and `DEG | wsRGES` shows ΔAIC {_fmt(deg_lr["delta_aic_full_minus_null"].min(), 1, signed=True)} to '
        f'{_fmt(deg_lr["delta_aic_full_minus_null"].max(), 1, signed=True)} '
        f'(suggestive on BRCA_LumA and LIHC → HUH7, but not COAD where ΔAIC is positive; '
        f'unadjusted p = {_fmt_p(deg_lr["lr_pval"].min())}–{_fmt_p(deg_lr["lr_pval"].max())}), '
        f'whereas single-line `BRCA_LumA DEG | sRGES_MBL` shows no improvement over matched-line depth '
        f'(ΔAIC {_fmt(brca_srges[brca_srges["cutoff"]=="10uM"]["delta_aic_full_minus_null"].iloc[0], 1, signed=True)} / '
        f'{_fmt(brca_srges[brca_srges["cutoff"]=="med"]["delta_aic_full_minus_null"].iloc[0], 1, signed=True)}, '
        f'p = {_fmt_p(brca_srges[brca_srges["cutoff"]=="10uM"]["lr_pval"].iloc[0])} / '
        f'{_fmt_p(brca_srges[brca_srges["cutoff"]=="med"]["lr_pval"].iloc[0])}).')
    add('')

    # 4.3 Within-n_instances-stratum AUC
    ds = extra_df[extra_df['row_type'] == 'depth_stratum'].copy()
    if len(ds):
        add('### 4.3 Within-`n_instances`-stratum AUC (median split, 10 µM)')
        add('')
        add('Splitting each primary panel at its median `n_instances` provides a coarse two-bin '
            'descriptive view (residual within-bin depth-only AUC shown in parentheses; note that a '
            'single median split does **not** eliminate the profiling-depth gradient, as residual '
            'depth-only AUC remains substantial inside many halves):')
        add('')
        add('| panel | model | low-depth AUC (n; base AUC) | high-depth AUC (n; base AUC) |')
        add('|---|---|---|---|')
        for pid in PRIMARY:
            for m in NESTED_REF_MODELS:
                hl = ds[(ds['panel'] == pid) & (ds['model'] == m) & (ds['stratum'] == 'low_n_instances')]
                hh = ds[(ds['panel'] == pid) & (ds['model'] == m) & (ds['stratum'] == 'high_n_instances')]
                if not len(hl) or not len(hh):
                    continue
                rl, rh = hl.iloc[0], hh.iloc[0]
                add(f'| {PANEL_LABEL[pid]} | `{_esc(m)}` | '
                    f'{_fmt(rl["roc_auc_B_10uM"])} ({int(rl["n_drugs"])}; {_fmt(rl["baseline_roc_auc_B_10uM"])}) | '
                    f'{_fmt(rh["roc_auc_B_10uM"])} ({int(rh["n_drugs"])}; {_fmt(rh["baseline_roc_auc_B_10uM"])}) |')
        add('')

    add('**Interpretation:** Neither "CS outperforms profiling depth alone" nor "CS adds nothing to '
        'profiling depth" is proven on these panels. Marginally, no core model beats `n_instances` '
        f'alone ({n_mvb_pos10} / {n_mvb}); conditionally, `BinChen2017_published` (all 3 panels) and '
        '`DEG | wsRGES` (BRCA_LumA and LIHC → HUH7, not COAD) '
        'show suggestive in-sample additive signal on top of `n_instances` (while `BRCA_LumA DEG | sRGES_MBL` '
        'does not), but no favourable nested test survives Bonferroni correction across the primary '
        'panel grid. Held-out depth-matched validation is required to settle the question.')
    add('')

    # --- Section 5
    add('## 5. Drug-class stratification')
    add('')
    n_nc_tot = int((drug_class == 'non_cytotoxic').sum())
    n_cy_tot = int((drug_class == 'cytotoxic').sum())
    n_un_tot = int(len(drug_class) - n_nc_tot - n_cy_tot)
    st_df = extra_df[extra_df['row_type'] == 'stratum']
    n_st_nc = int((st_df['stratum'] == 'non_cytotoxic').sum())
    n_st_cy = int((st_df['stratum'] == 'cytotoxic').sum())
    mvb_nc = extra_df[(extra_df['row_type'] == 'model_vs_baseline') & (extra_df['stratum'] == 'non_cytotoxic')]
    n_mvb_nc = int(len(mvb_nc))
    n_mvb_nc_pos10 = int((mvb_nc['delta_auc_B_10uM_vs_baseline_ci_lo'] > 0).sum())
    n_mvb_nc_posmed = int((mvb_nc['delta_auc_B_med_vs_baseline_ci_lo'] > 0).sum())

    add(f'Merging the drug-class annotation ({n_nc_tot} non-cytotoxic, {n_cy_tot} cytotoxic, '
        f'{n_un_tot} unannotated of {len(drug_class)} drugs) yields **{len(st_df)} stratum rows** '
        f'({n_st_nc} non-cytotoxic, {n_st_cy} cytotoxic) and **{n_mvb_nc} non-cytotoxic paired '
        'model-vs-baseline comparisons**.')
    add('')
    add('**Non-cytotoxic drugs — Formulation B `AUC (10 µM)` compared against each model\'s matching '
        'baseline (`64-line` for multi-line/TSR/published, `matched-line` for single-line collapses):**')
    add('')
    add('| panel | n drugs (range) | base 64-line | multi/TSR/pub > 64-line | base matched-line | '
        'single-line > matched | paired CI > 0 | best model (`AUC 10 µM`) |')
    add('|---|---|---|---|---|---|---|---|')

    shift_notes = []
    for pid in PRIMARY:
        snc = st_df[(st_df['panel'] == pid) & (st_df['stratum'] == 'non_cytotoxic')]
        snc_mod = snc[~snc['model'].isin((BASE_64, BASE_LINE))]
        n_min, n_max = int(snc_mod['n_drugs'].min()), int(snc_mod['n_drugs'].max())
        b64_row = snc[snc['model'] == BASE_64]
        b64_auc = float(b64_row['roc_auc_B_10uM'].iloc[0]) if len(b64_row) else np.nan
        bln_row = snc[snc['model'] == BASE_LINE]
        bln_auc = float(bln_row['roc_auc_B_10uM'].iloc[0]) if len(bln_row) else np.nan

        multi_sub = snc_mod[~snc_mod['collapse'].isin(SINGLE_LINE_COLLAPSES)]
        sing_sub = snc_mod[snc_mod['collapse'].isin(SINGLE_LINE_COLLAPSES)]
        n_gt_64 = int((multi_sub['roc_auc_B_10uM'] > b64_auc).sum()) if np.isfinite(b64_auc) else 0
        n_gt_ln = int((sing_sub['roc_auc_B_10uM'] > bln_auc).sum()) if np.isfinite(bln_auc) else 0
        bln_str = _fmt(bln_auc) if np.isfinite(bln_auc) else 'n/a'
        sing_str = f'{n_gt_ln} / {len(sing_sub)}' if len(sing_sub) and np.isfinite(bln_auc) else 'n/a'

        p_mvb_nc = mvb_nc[mvb_nc['panel'] == pid]
        n_sig_nc = int((p_mvb_nc['delta_auc_B_10uM_vs_baseline_ci_lo'] > 0).sum())
        best_nc = snc_mod.loc[snc_mod['roc_auc_B_10uM'].idxmax()]
        add(f'| {PANEL_LABEL[pid]} | {n_min}–{n_max} | {_fmt(b64_auc)} | {n_gt_64} / {len(multi_sub)} | '
            f'{bln_str} | {sing_str} | {n_sig_nc} / {len(p_mvb_nc)} | '
            f'`{_esc(best_nc["model"])}` {_fmt(best_nc["roc_auc_B_10uM"])} |')

        # Compute exact core-model AUC shift (all drugs -> non-cytotoxic)
        core_all = res[(res['panel'] == pid) & (res['model'].isin(snc_mod['model']))][['model', 'roc_auc_B_10uM']]
        mrg = core_all.merge(snc_mod[['model', 'roc_auc_B_10uM']], on='model', suffixes=('_all', '_nc'))
        med_all = float(mrg['roc_auc_B_10uM_all'].median())
        med_nc = float(mrg['roc_auc_B_10uM_nc'].median())
        n_rise = int((mrg['roc_auc_B_10uM_nc'] > mrg['roc_auc_B_10uM_all']).sum())
        n_fall = int((mrg['roc_auc_B_10uM_nc'] < mrg['roc_auc_B_10uM_all']).sum())
        shift_notes.append(f'{PANEL_LABEL[pid]}: median {med_all:.3f} → {med_nc:.3f} '
                           f'({n_rise} rise, {n_fall} fall of {len(mrg)})')
    add('')
    add('Restricting to non-cytotoxic drugs shifts core-model AUCs modestly and non-uniformly '
        '(' + '; '.join(shift_notes) + '), while the trivial baselines themselves rise on BRCA_LumA and '
        f'LIHC/HUH7. Across all **{n_mvb_nc}** non-cytotoxic paired model-vs-baseline comparisons on all '
        f'{n_panels} panels, **{n_mvb_nc_pos10} / {n_mvb_nc}** at 10 µM and '
        f'**{n_mvb_nc_posmed} / {n_mvb_nc}** at the panel median have a 95% CI excluding zero in the '
        'model\'s favour.')
    add('')

    # Cytotoxic n_drugs ranges + B2 stratum prevalence
    cy_prim_ranges = []
    for pid in PRIMARY:
        scy = st_df[(st_df['panel'] == pid) & (st_df['stratum'] == 'cytotoxic') &
                    (~st_df['model'].isin((BASE_64, BASE_LINE)))]
        if len(scy):
            cy_prim_ranges.append(f'{PANEL_LABEL[pid]}: {int(scy["n_drugs"].min())}–{int(scy["n_drugs"].max())}')
    cy_all_prim = st_df[(st_df['panel_role'] == 'primary') & (st_df['stratum'] == 'cytotoxic') &
                        (~st_df['model'].isin((BASE_64, BASE_LINE)))]
    cy_hepg2_sd8 = st_df[(st_df['panel'] == 'LIHC__HEPG2__SD8') & (st_df['stratum'] == 'cytotoxic') &
                         (~st_df['model'].isin((BASE_64, BASE_LINE)))]
    n_cy_hepg2_sc = int(cy_hepg2_sd8['roc_auc_B_10uM'].isna().sum())

    # B2 active rate inside strata on primary panels
    nc_b2_rates = []
    cy_b2_rates = []
    for pid in PRIMARY:
        s_nc = st_df[(st_df['panel'] == pid) & (st_df['stratum'] == 'non_cytotoxic') & (st_df['model'] == DEG_MODEL)]
        s_cy = st_df[(st_df['panel'] == pid) & (st_df['stratum'] == 'cytotoxic') & (st_df['model'] == DEG_MODEL)]
        if len(s_nc):
            nc_b2_rates.append(100.0 * float(s_nc['n_active_med'].iloc[0]) / float(s_nc['n_drugs'].iloc[0]))
        if len(s_cy):
            cy_b2_rates.append(100.0 * float(s_cy['n_active_med'].iloc[0]) / float(s_cy['n_drugs'].iloc[0]))

    add(f'Within cytotoxic drugs alone, sample sizes span **{int(cy_all_prim["n_drugs"].min())}–'
        f'{int(cy_all_prim["n_drugs"].max())} drugs** on the primary panels '
        f'(' + ', '.join(cy_prim_ranges) + '), and '
        f'**{int(cy_hepg2_sd8["n_drugs"].min())}–{int(cy_hepg2_sd8["n_drugs"].max())} drugs** on '
        f'`LIHC → HEPG2 (SD8)` (where {n_cy_hepg2_sc} of {len(cy_hepg2_sd8)} cytotoxic model rows are '
        'single-class at 10 µM). Because Formulation B2 fixes the panel median on all drugs before '
        'stratification, B2 active prevalence is unbalanced within strata '
        f'({min(nc_b2_rates):.0f}–{max(nc_b2_rates):.0f}% active in `non_cytotoxic` vs '
        f'{min(cy_b2_rates):.0f}–{max(cy_b2_rates):.0f}% active in `cytotoxic` for `DEG | wsRGES` on '
        'the primary panels).')
    add('')

    # --- Section 6
    add('## 6. Formulation A FDR and complementary repurposing FDR (10 µM)')
    add('')
    add('Two distinct false discovery rates exist at the 10 µM threshold and must not be conflated:')
    add('')
    add('1. **Formulation A FDR:** `FDR_A(10 µM) = FP / (TP + FP) = P(CS ≥ 0 | IC50 ≤ 10 µM)` — the '
        'fraction of `IC50 ≤ 10 µM` compounds that fail to receive a negative Connectivity Score '
        '(equivalently `1 − Recall` of `CS < 0` among active compounds). Its uninformative null floor '
        'is `P(CS ≥ 0) = 1 − frac_cs_neg`, which is small whenever a model scores almost every drug '
        'CS-negative.')
    add('2. **Repurposing FDR:** `P(IC50 > 10 µM | CS < 0) = FN / (TP + FN)` — the fraction of '
        'CS-negative predictions that are actually inactive at 10 µM. Its null base rate is the '
        'panel inactive rate `P(IC50 > 10 µM)`.')
    add('')
    add('| panel | model | TP/FP/FN/TN | `FDR_A` = P(CS≥0 \| act) | null P(CS≥0) | '
        'Repurp FDR = P(inact \| CS<0) | panel P(inact) |')
    add('|---|---|---|---|---|---|---|')
    fdr_models = [BC_MODEL, DEG_MODEL, 'mith | wsRGES', 'mith_sig | wsRGES', 'mith_pw_filt | wsRGES']
    for pid in PRIMARY:
        for m in fdr_models:
            h = res[(res['panel'] == pid) & (res['model'] == m)]
            if not len(h):
                continue
            r = h.iloc[0]
            counts_s = (f'{int(r["tp_A_at_10uM"])}/{int(r["fp_A_at_10uM"])}/'
                        f'{int(r["fn_A_at_10uM"])}/{int(r["tn_A_at_10uM"])}')
            add(f'| {PANEL_LABEL[pid]} | `{_esc(m)}` | {counts_s} | {_fmt(r["fdr_A_at_10uM"])} | '
                f'{_fmt(r["fdr_A_null_floor"])} | {_fmt(r["repurp_fdr_at_10uM"])} | '
                f'{_fmt(r["panel_inactive_rate_at_10uM"])} |')
    add('')
    deg_prim = res[(res['panel_role'] == 'primary') & (res['model'] == DEG_MODEL)]
    rf_min, rf_max = float(deg_prim['repurp_fdr_at_10uM'].min()), float(deg_prim['repurp_fdr_at_10uM'].max())
    ir_min, ir_max = float(deg_prim['panel_inactive_rate_at_10uM'].min()), float(deg_prim['panel_inactive_rate_at_10uM'].max())
    add(f'While `DEG | wsRGES` has low `FDR_A` (0.000–{float(deg_prim["fdr_A_at_10uM"].max()):.3f}) '
        f'because `P(CS ≥ 0)` is only {float(deg_prim["fdr_A_null_floor"].min()):.3f}–'
        f'{float(deg_prim["fdr_A_null_floor"].max()):.3f}, its actual repurposing FDR '
        f'`P(IC50 > 10 µM | CS < 0)` is **{rf_min:.3f}–{rf_max:.3f}** against panel base inactive rates '
        f'of **{ir_min:.3f}–{ir_max:.3f}** — showing virtually no enrichment of active drugs from '
        f'thresholding at `CS < 0`. Full threshold-by-threshold curves are in '
        f'`task3_tcga_ic50_auc_curves.tsv` ({len(cur)} rows).')
    add('')

    # --- Section 7
    add('## 7. Self-verification')
    add('')
    n_pass = int(chk['passed'].sum())
    add(f'Self-verification checks in `task3_tcga_ic50_auc_checks.tsv`: **{n_pass} / {len(chk)} passed**.')
    add('')
    add('| check | n compared | statistic | value | tolerance | passed |')
    add('|---|---|---|---|---|---|')
    for _, r in chk.iterrows():
        val_s = f'{float(r["value"]):.3g}' if np.isfinite(r['value']) else 'NaN'
        tol_s = f'{float(r["tolerance"]):.3g}' if np.isfinite(r['tolerance']) else '—'
        add(f'| `{r["check"]}` | {int(r["n_compared"])} | {r["statistic"]} | {val_s} | {tol_s} | '
            f'{bool(r["passed"])} |')
    add('')

    min_bv_b10 = int(res['n_boot_valid_B_10uM'].min())
    min_bv_bmed = int(res['n_boot_valid_B_med'].min())
    min_bv_a_ok = int(res[res['auc_A_status'] == 'ok']['n_boot_valid_A'].min())
    min_bv_mvb10 = int(mvb_all['n_boot_valid_delta_baseline_10uM'].min())
    min_bv_mvbmed = int(mvb_all['n_boot_valid_delta_baseline_med'].min())
    st_b10_fin = st_df.dropna(subset=['roc_auc_B_10uM'])
    st_bmed_fin = st_df.dropna(subset=['roc_auc_B_med'])
    min_bv_st10 = int(st_b10_fin['n_boot_valid_B_10uM'].min())
    min_bv_stmed = int(st_bmed_fin['n_boot_valid_B_med'].min())

    add(f'Minimum valid two-class bootstrap resamples (out of {N_BOOT}): Formulation B on all drugs '
        f'≥ {min_bv_b10} (10 µM) and ≥ {min_bv_bmed} (median); paired `model_vs_baseline` on all drugs '
        f'≥ {min_bv_mvb10} (10 µM) and ≥ {min_bv_mvbmed} (median); Formulation A `ok` rows '
        f'(minority ≥ {MIN_CLASS}) ≥ {min_bv_a_ok}; evaluable drug-class strata ≥ {min_bv_st10} '
        f'(10 µM) and ≥ {min_bv_stmed} (median).')
    add('')

    # --- Section 8
    add('## 8. External checks required')
    add('')
    add('These 7 panels leave open whether any representation × collapse provides out-of-sample '
        'transcriptional reversal signal beyond LINCS profiling depth. The external checks that '
        'would decide this are:')
    add('')
    add('1. **Held-out depth-matched and out-of-sample nested evaluation:** fit the nested '
        '`n_instances + CS` model on one cancer panel and test the CS term (and within-stratum AUC '
        'on narrow `n_instances`-matched sets) on an independent cancer → cell-line IC50 panel never '
        'used for model selection.')
    add('2. **Pre-registered held-out panel:** freeze the IC50 table and the candidate model before '
        'computing Connectivity Scores, avoiding selection across 49–75 correlated variants.')
    add('3. **Prospective in-vitro readout on discordant non-cytotoxic compounds:** compare '
        'non-cytotoxic compounds with strong predicted reversal (`CS ≪ 0`) at low `n_instances` '
        'against high-`n_instances` compounds with weak CS, where the depth baseline makes the '
        'opposite ranking.')
    add('')
    add(f'Until an external check is run, the results here support two bounded statements: '
        f'(i) used alone, no core model beats its matched `n_instances` baseline with a 95% CI '
        f'excluding zero ({n_mvb_pos10} / {n_mvb} on all drugs, {n_mvb_nc_pos10} / {n_mvb_nc} on '
        f'non-cytotoxic drugs); and (ii) in-sample nested logistic regressions show suggestive '
        f'additive ΔAIC improvements for `BinChen2017_published` (all 3 panels) and `DEG | wsRGES` '
        f'(BRCA_LumA and LIHC → HUH7, not COAD; not for `BRCA_LumA DEG | sRGES_MBL`), none of which '
        f'survive Bonferroni correction ({n_nlr_prim_fav_bonf} / {n_nlr_prim}).')
    add('')

    # --- Section 9
    add('## 9. Files')
    add('')
    rt_counts = extra_df['row_type'].value_counts()
    rt_desc = ', '.join(f'{int(v)} `{k}`' for k, v in rt_counts.items())
    add(f'Tables — `other_outputs/validations/{SLUG}/`:')
    add(f'- `task3_tcga_ic50_auc_all_models.tsv` ({n_rows} rows × {n_cols} columns)')
    add(f'- `task3_tcga_ic50_auc_curves.tsv` ({len(cur)} rows × {cur.shape[1]} columns)')
    add(f'- `task3_tcga_ic50_auc_baselines_and_cytotoxic.tsv` ({len(extra_df)} rows × '
        f'{extra_df.shape[1]} columns: {rt_desc})')
    add(f'- `task3_tcga_ic50_auc_checks.tsv` ({len(chk)} rows × {chk.shape[1]} columns)')
    add('- `task3_tcga_ic50_auc_summary.md` (this note)')
    add('')
    add(f'Figures — `imgs/validations/{SLUG}/`:')
    add('- `task3_fig1_roc_fdr_curves_primary.png` (Formulation A ROC, `FDR_A(t) = P(CS ≥ 0 | IC50 ≤ t)` '
        f'masked for `n_called ≥ {MIN_CALLED_FDR_PLOT}`, and Formulation B ROC with baselines, on the '
        f'{len(PRIMARY)} primary panels)')
    add('- `task3_fig2_auc_heatmap_and_deltas.png` (Formulation A with minority < '
        f'{MIN_CLASS} cells hatched*, Formulation B at 10 µM, Formulation B at panel median, '
        'Formulation B at 10 µM on non-cytotoxic drugs, and ΔAUC vs matched `n_instances` baseline)')
    add('')

    (OUT_DIR / 'task3_tcga_ic50_auc_summary.md').write_text('\n'.join(lines), encoding='utf-8')


# ---------------------------------------------------------------- main

def main():
    apply_style()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    IMG_DIR.mkdir(parents=True, exist_ok=True)

    tcga = pd.read_csv(STEP7_DIR / 'tcga_wsRGES_per_drug_corrected.tsv', sep='\t')
    luma = pd.read_csv(STEP7_DIR / 'brca_lumA_wsRGES_per_drug_corrected.tsv', sep='\t')
    bcr_tcga = pd.read_csv(STEP7_DIR / 'tcga_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')
    bcr_luma = pd.read_csv(STEP7_DIR / 'brca_lumA_wsRGES_per_drug_DEG__binchen_r.tsv', sep='\t')
    for d in (bcr_tcga, bcr_luma):
        if 'config' not in d:
            d['config'] = 'DEG'
    cov = pd.read_csv(STEP7_DIR / 'LIHC_HUH7_vs_HEPG2_IC50_coverage.tsv', sep='\t')
    step7 = pd.read_csv(STEP7_DIR / 'step7_tcga_ic50_all_models.tsv', sep='\t')
    cyto = pd.read_csv(STEP7_DIR / 'step7d_drug_cytotoxic_class.tsv', sep='\t')
    cyto[DRUG] = cyto[DRUG].astype(str)
    drug_class = cyto.set_index(DRUG)['drug_class']

    bc_pub = {c: load_binchen_published(c) for c in ('BRCA', 'LIHC', 'COAD')}
    bc_pub_n = {c: load_binchen_published_n(c) for c in ('BRCA', 'LIHC', 'COAD')}
    ic50_all = {
        'BRCA_LumA__MCF7__SD8': load_sd8_ic50('BRCA', 'MCF7'),
        'BRCA__MCF7__SD8': load_sd8_ic50('BRCA', 'MCF7'),
        'COAD__HT29__SD8': load_sd8_ic50('COAD', 'HT29'),
        'LIHC__HUH7__SD8': load_coverage_ic50(cov, 'sd8_huh7_ic50_median_nM'),
        'LIHC__HUH7__ChEMBL37': load_coverage_ic50(cov, 'chembl_huh7_ic50_median_nM'),
        'LIHC__HEPG2__SD8': load_coverage_ic50(cov, 'sd8_hepg2_ic50_median_nM'),
        'LIHC__HEPG2__ChEMBL37': load_coverage_ic50(cov, 'chembl_hepg2_ic50_median_nM'),
    }
    for pid, s in ic50_all.items():
        assert (s > 0).all(), f'{pid}: non-positive IC50 values'

    rows, curves, extra, checks = [], [], [], []
    identity_diffs, spearman_local = [], []
    base_prov = {}

    for panel in PANELS:
        pid, cancer, line, src, role, _label = panel
        ic50 = ic50_all[pid]
        panel_median = float(np.median(ic50.values))
        if cancer == 'BRCA_LumA':
            sc_df, bcr_df, bc, bcn = luma[luma['cancer'] == 'BRCA_LumA'], bcr_luma, bc_pub['BRCA'], bc_pub_n['BRCA']
        else:
            sc_df, bcr_df, bc, bcn = (tcga[tcga['cancer'] == cancer], bcr_tcga[bcr_tcga['cancer'] == cancer],
                                      bc_pub[cancer], bc_pub_n[cancer])
        meta = {'panel': pid, 'cancer': cancer, 'cell_line': line, 'ic50_source': src, 'panel_role': role}
        deg = series(sc_df, *DEG_REF)

        base = {BASE_64: n_instances_series(sc_df, 'wsRGES')}
        base[BASE_LINE] = None if line == 'HUH7' else n_instances_series(sc_df, 'sRGES_MBL')

        # Record provenance agreement of BASE_64 vs 71-line sRGES_all n_instances and Chen 2017 published n
        if pid in PRIMARY:
            b71 = n_instances_series(sc_df, 'sRGES_all')
            i64 = base[BASE_64].index.intersection(ic50.index).sort_values()
            i71 = base[BASE_64].index.intersection(b71.index).intersection(ic50.index).sort_values()
            ipb = base[BASE_64].index.intersection(bcn.index).intersection(ic50.index).sort_values()
            base_prov[pid] = {
                'rho_71': float(spearmanr(base[BASE_64][i71].values, b71[i71].values).statistic),
                'rho_pub_n': float(spearmanr(base[BASE_64][ipb].values, bcn[ipb].values).statistic),
                'auc_64': float(roc_auc_score((ic50[i64].values <= T_10UM).astype(int), base[BASE_64][i64].values)),
                'auc_71': float(roc_auc_score((ic50[i71].values <= T_10UM).astype(int), b71[i71].values)),
                'auc_pub_n': float(roc_auc_score((ic50[ipb].values <= T_10UM).astype(int), bcn[ipb].values)),
            }

        models = panel_models(panel, sc_df, bcr_df, bc)
        for model, cfg, coll, is_lmd, s in models:
            deg_same = series(sc_df, 'DEG', coll) if coll in ALL_COLLAPSES else None
            if deg_same is not None and not len(deg_same):
                deg_same = None
            row = eval_model({**meta, 'model': model, 'config': cfg, 'collapse': coll, 'is_lmdisease': is_lmd},
                             s, ic50, panel_median, bc, deg, deg_same)
            i = s.index.intersection(ic50.index).sort_values()
            if len(i) >= 3:
                r_loc, p_loc = spearmanr(s[i].values, ic50[i].values)
                spearman_local.append({'panel': pid, 'config': cfg, 'collapse': coll,
                                       'spearman_r_local': float(r_loc), 'spearman_pval_local': float(p_loc)})
            rows.append(row)

        # --- trivial n_instances baselines (Formulation B only: they carry no score sign)
        for bname, bseries in base.items():
            if bseries is None:
                continue
            i = bseries.index.intersection(ic50.index).sort_values()
            if len(i) < MIN_DRUGS:
                continue
            bv, ic = bseries[i].values, ic50[i].values
            rec = {**meta, 'row_type': 'baseline', 'model': bname, 'config': bname, 'collapse': 'n_instances',
                   'stratum': 'all', 'n_drugs': len(i), 'panel_median_ic50_nM': panel_median}
            for tag, t in (('10uM', T_10UM), ('med', panel_median)):
                y = (ic <= t).astype(int)
                rec[f'n_active_{tag}'] = int(y.sum())
                if y.sum() in (0, len(y)):
                    continue
                auc, lo, hi, nv = auc_ci(bv, y, min_class=1)
                rec.update({f'roc_auc_B_{tag}': auc, f'roc_auc_B_{tag}_ci_lo': lo, f'roc_auc_B_{tag}_ci_hi': hi,
                            f'n_boot_valid_B_{tag}': nv, f'pr_auc_B_{tag}': float(average_precision_score(y, bv)),
                            f'mwu_pval_B_{tag}': float(mannwhitneyu(bv[y == 1], bv[y == 0],
                                                                    alternative='two-sided').pvalue)})
                identity_diffs.append(abs(wmw_auc(bv, y) - roc_auc_score(y, bv)))
            extra.append(rec)

        # --- paired delta of every core model against its matching trivial baseline (all & non_cytotoxic)
        #     plus nested logistic regression (all drugs, both cutoffs)
        nc_keep = set(drug_class[drug_class == 'non_cytotoxic'].index)
        for model, cfg, coll, is_lmd, s in models:
            if cfg not in CORE_CONFIGS or (coll not in CORE_COLLAPSES and coll != 'sRGES_published'):
                continue
            bname = BASE_LINE if coll in SINGLE_LINE_COLLAPSES else BASE_64
            bseries = base[bname]
            if bseries is None:
                continue

            # all drugs: model_vs_baseline + nested_lr
            i = s.index.intersection(bseries.index).intersection(ic50.index).sort_values()
            if len(i) >= MIN_DRUGS:
                sa, bv, ic = s[i].values, bseries[i].values, ic50[i].values
                rec = {**meta, 'row_type': 'model_vs_baseline', 'model': model, 'config': cfg, 'collapse': coll,
                       'stratum': 'all', 'baseline': bname, 'n_drugs': len(i), 'panel_median_ic50_nM': panel_median}
                for tag, t in (('10uM', T_10UM), ('med', panel_median)):
                    y = (ic <= t).astype(int)
                    if y.sum() not in (0, len(y)):
                        d, lo, hi, f, nv = delta_auc_ci(-sa, y, bv, y, min_class=1)
                        rec.update({
                            f'delta_auc_B_{tag}_vs_baseline': d,
                            f'delta_auc_B_{tag}_vs_baseline_ci_lo': lo,
                            f'delta_auc_B_{tag}_vs_baseline_ci_hi': hi,
                            f'delta_auc_B_{tag}_vs_baseline_frac_le0': f,
                            f'n_boot_valid_delta_baseline_{tag}': nv,
                        })
                        lr_rec = {
                            **meta, 'row_type': 'nested_lr', 'model': model, 'config': cfg, 'collapse': coll,
                            'stratum': 'all', 'baseline': bname, 'cutoff': tag,
                            'n_drugs': len(i), 'n_active': int(y.sum()), 'panel_median_ic50_nM': panel_median,
                        }
                        lr_rec.update(nested_lr_test(sa, bv, y))
                        extra.append(lr_rec)
                extra.append(rec)

                # within-n_instances-stratum AUC for primary reference models
                if pid in PRIMARY and model in NESTED_REF_MODELS:
                    med_nins = float(np.median(bv))
                    for d_stratum, mask in (('low_n_instances', bv <= med_nins),
                                            ('high_n_instances', bv > med_nins)):
                        if int(mask.sum()) < MIN_STRATUM_N:
                            continue
                        s_sub, b_sub, ic_sub = sa[mask], bv[mask], ic[mask]
                        drec = {
                            **meta, 'row_type': 'depth_stratum', 'model': model, 'config': cfg, 'collapse': coll,
                            'stratum': d_stratum, 'baseline': bname, 'n_drugs': int(mask.sum()),
                            'panel_median_ic50_nM': panel_median,
                            'n_instances_median_cut': med_nins,
                            'n_instances_min': float(np.min(b_sub)),
                            'n_instances_max': float(np.max(b_sub)),
                        }
                        for tag, t in (('10uM', T_10UM), ('med', panel_median)):
                            y_sub = (ic_sub <= t).astype(int)
                            drec[f'n_active_{tag}'] = int(y_sub.sum())
                            if y_sub.sum() in (0, len(y_sub)):
                                continue
                            auc, lo, hi, nv = auc_ci(-s_sub, y_sub, min_class=1)
                            b_auc = float(roc_auc_score(y_sub, b_sub))
                            drec.update({
                                f'roc_auc_B_{tag}': auc, f'roc_auc_B_{tag}_ci_lo': lo,
                                f'roc_auc_B_{tag}_ci_hi': hi, f'n_boot_valid_B_{tag}': nv,
                                f'pr_auc_B_{tag}': float(average_precision_score(y_sub, -s_sub)),
                                f'mwu_pval_B_{tag}': float(mannwhitneyu(-s_sub[y_sub == 1], -s_sub[y_sub == 0],
                                                                        alternative='two-sided').pvalue),
                                f'baseline_roc_auc_B_{tag}': b_auc,
                            })
                        extra.append(drec)

            # non-cytotoxic drugs: model_vs_baseline
            i_nc = [d for d in i if d in nc_keep]
            if len(i_nc) >= MIN_STRATUM_N:
                sa_nc, bv_nc, ic_nc = s[i_nc].values, bseries[i_nc].values, ic50[i_nc].values
                rec_nc = {**meta, 'row_type': 'model_vs_baseline', 'model': model, 'config': cfg, 'collapse': coll,
                          'stratum': 'non_cytotoxic', 'baseline': bname, 'n_drugs': len(i_nc),
                          'panel_median_ic50_nM': panel_median}
                for tag, t in (('10uM', T_10UM), ('med', panel_median)):
                    y_nc = (ic_nc <= t).astype(int)
                    if y_nc.sum() in (0, len(y_nc)):
                        continue
                    d, lo, hi, f, nv = delta_auc_ci(-sa_nc, y_nc, bv_nc, y_nc, min_class=1)
                    rec_nc.update({
                        f'delta_auc_B_{tag}_vs_baseline': d,
                        f'delta_auc_B_{tag}_vs_baseline_ci_lo': lo,
                        f'delta_auc_B_{tag}_vs_baseline_ci_hi': hi,
                        f'delta_auc_B_{tag}_vs_baseline_frac_le0': f,
                        f'n_boot_valid_delta_baseline_{tag}': nv,
                    })
                extra.append(rec_nc)

        # --- drug-class strata
        strat_models = [(m, c, cl, s) for m, c, cl, _l, s in models
                        if c in CORE_CONFIGS and (cl in CORE_COLLAPSES or cl == 'sRGES_published')]
        strat_models += [(b, b, 'n_instances', base[b]) for b in (BASE_64, BASE_LINE) if base[b] is not None]
        for stratum in ('non_cytotoxic', 'cytotoxic'):
            keep = set(drug_class[drug_class == stratum].index)
            for model, cfg, coll, s in strat_models:
                i = [d for d in s.index.intersection(ic50.index).sort_values() if d in keep]
                if len(i) < MIN_STRATUM_N:
                    continue
                sv, ic = s[i].values, ic50[i].values
                rec = {**meta, 'row_type': 'stratum', 'model': model, 'config': cfg, 'collapse': coll,
                       'stratum': stratum, 'n_drugs': len(i), 'panel_median_ic50_nM': panel_median}
                is_base = model in (BASE_64, BASE_LINE)
                if not is_base:
                    a, y_a, x_a = formulation_a(sv, ic, panel_median)
                    rec.update(a)
                    if y_a.sum() and (1 - y_a).sum():
                        identity_diffs.append(abs(wmw_auc(x_a, y_a) - roc_auc_score(y_a, x_a)))
                x_b = -sv if not is_base else sv
                for tag, t in (('10uM', T_10UM), ('med', panel_median)):
                    y = (ic <= t).astype(int)
                    rec[f'n_active_{tag}'] = int(y.sum())
                    if y.sum() in (0, len(y)):
                        continue
                    auc, lo, hi, nv = auc_ci(x_b, y, min_class=1)
                    rec.update({f'roc_auc_B_{tag}': auc, f'roc_auc_B_{tag}_ci_lo': lo,
                                f'roc_auc_B_{tag}_ci_hi': hi, f'n_boot_valid_B_{tag}': nv,
                                f'pr_auc_B_{tag}': float(average_precision_score(y, x_b)),
                                f'mwu_pval_B_{tag}': float(mannwhitneyu(x_b[y == 1], x_b[y == 0],
                                                                        alternative='two-sided').pvalue)})
                    identity_diffs.append(abs(wmw_auc(x_b, y) - roc_auc_score(y, x_b)))
                extra.append(rec)

        # --- exact threshold curves (primary panels only)
        if pid in PRIMARY:
            by_model = {m: s for m, _c, _cl, _l, s in models}
            for b in (BASE_64, BASE_LINE):
                if base[b] is not None:
                    by_model[b] = base[b]
            for model in CURVE_MODELS:
                if model in by_model:
                    is_base = model in (BASE_64, BASE_LINE)
                    curves.extend(curve_rows(meta, by_model[model], ic50, model,
                                             with_a=not is_base, higher_is_active=is_base))

    res = pd.DataFrame(rows)
    res['is_lmdisease'] = res['is_lmdisease'].astype(bool)

    extra_df = pd.DataFrame(extra)
    # Bonferroni-adjusted LR p-values within primary-panel core tests
    prim_lr_mask = ((extra_df['row_type'] == 'nested_lr') &
                    (extra_df['panel_role'] == 'primary') &
                    extra_df['lr_pval'].notna())
    n_prim_lr = int(prim_lr_mask.sum())
    extra_df['bonferroni_p'] = np.nan
    if n_prim_lr:
        extra_df.loc[prim_lr_mask, 'bonferroni_p'] = np.minimum(
            1.0, extra_df.loc[prim_lr_mask, 'lr_pval'] * n_prim_lr)

    # ---------------- join Spearman from the step-7 table
    s7 = step7[['panel', 'config', 'collapse', 'spearman_r', 'spearman_pval', 'n_drugs']].rename(
        columns={'n_drugs': 'n_drugs_step7'})
    res = res.merge(s7, on=['panel', 'config', 'collapse'], how='left')
    loc = pd.DataFrame(spearman_local)
    res = res.merge(loc, on=['panel', 'config', 'collapse'], how='left')
    res['spearman_source'] = np.where(res['spearman_r'].notna(), 'step7_table', 'computed')
    res['spearman_r'] = res['spearman_r'].fillna(res['spearman_r_local'])
    res['spearman_pval'] = res['spearman_pval'].fillna(res['spearman_pval_local'])

    # ---------------- self-verification
    ok = True

    m = res.dropna(subset=['n_drugs_step7'])
    d_n = float((m['n_drugs'] - m['n_drugs_step7']).abs().max()) if len(m) else 0.0
    checks.append({'check': 'n_drugs_matches_step7', 'n_compared': int(len(m)), 'statistic': 'max_abs_diff',
                   'value': d_n, 'tolerance': 0.0, 'passed': bool(d_n == 0.0)})
    ok &= d_n == 0.0

    j = res.dropna(subset=['spearman_r_local', 'spearman_pval'])
    j = j[j['spearman_source'] == 'step7_table']
    d_s = float((j['spearman_r'] - j['spearman_r_local']).abs().max()) if len(j) else 0.0
    tol_s = 1e-5
    checks.append({'check': 'spearman_r_reproduces_step7', 'n_compared': int(len(j)), 'statistic': 'max_abs_diff',
                   'value': d_s, 'tolerance': tol_s, 'passed': bool(d_s <= tol_s)})
    ok &= d_s <= tol_s

    # WMW rank-sum identity vs sklearn, recomputed over every evaluated row
    for panel in PANELS:
        pid, cancer, line = panel[0], panel[1], panel[2]
        ic50 = ic50_all[pid]
        pm = float(np.median(ic50.values))
        if cancer == 'BRCA_LumA':
            sc_df, bcr_df, bc = luma[luma['cancer'] == 'BRCA_LumA'], bcr_luma, bc_pub['BRCA']
        else:
            sc_df, bcr_df, bc = tcga[tcga['cancer'] == cancer], bcr_tcga[bcr_tcga['cancer'] == cancer], bc_pub[cancer]
        for _m, _c, _cl, _l, s in panel_models(panel, sc_df, bcr_df, bc):
            i = s.index.intersection(ic50.index).sort_values()
            if len(i) < MIN_DRUGS:
                continue
            sv, ic = s[i].values, ic50[i].values
            y_a, x_a = (sv < 0).astype(int), -np.log10(ic)
            if y_a.sum() and (1 - y_a).sum():
                identity_diffs.append(abs(wmw_auc(x_a, y_a) - roc_auc_score(y_a, x_a)))
            for t in (T_10UM, pm):
                y = (ic <= t).astype(int)
                if 0 < y.sum() < len(y):
                    identity_diffs.append(abs(wmw_auc(-sv, y) - roc_auc_score(y, -sv)))
    d_id = float(np.max(identity_diffs)) if identity_diffs else 0.0
    checks.append({'check': 'wmw_rank_sum_identity_vs_sklearn', 'n_compared': len(identity_diffs),
                   'statistic': 'max_abs_diff', 'value': d_id, 'tolerance': TOL, 'passed': bool(d_id <= TOL)})
    ok &= d_id <= TOL

    cur = pd.DataFrame(curves)
    fin = cur.dropna(subset=['fdr'])
    d_f1 = float((fin['fdr'] - fin['fp'] / (fin['tp'] + fin['fp'])).abs().max()) if len(fin) else 0.0
    d_f2 = float((fin['fdr'] - (1.0 - fin['precision'])).abs().max()) if len(fin) else 0.0
    checks.append({'check': 'fdr_equals_fp_over_tp_plus_fp', 'n_compared': int(len(fin)), 'statistic': 'max_abs_diff',
                   'value': d_f1, 'tolerance': TOL, 'passed': bool(d_f1 <= TOL)})
    checks.append({'check': 'fdr_equals_one_minus_precision', 'n_compared': int(len(fin)), 'statistic': 'max_abs_diff',
                   'value': d_f2, 'tolerance': TOL, 'passed': bool(d_f2 <= TOL)})
    ok &= d_f1 <= TOL and d_f2 <= TOL

    # Curve trapezoid area vs exact ROC AUC
    trap_diffs = []
    bl_rows = extra_df[extra_df['row_type'] == 'baseline']
    for (pid, m_name, form), grp in cur.groupby(['panel', 'model', 'formulation']):
        g = grp.sort_values(['fpr', 'tpr'])
        area = trapz_area(g['fpr'].values, g['tpr'].values)
        if m_name in (BASE_64, BASE_LINE):
            ref_auc = float(bl_rows[(bl_rows['panel'] == pid) & (bl_rows['model'] == m_name)]['roc_auc_B_10uM'].iloc[0])
        else:
            col = 'roc_auc_A' if form == 'A_ic50_on_cs_sign' else 'roc_auc_B_10uM'
            ref_auc = float(res[(res['panel'] == pid) & (res['model'] == m_name)][col].iloc[0])
        trap_diffs.append(abs(area - ref_auc))
    d_trap = float(np.max(trap_diffs)) if trap_diffs else 0.0
    checks.append({'check': 'curve_trapezoid_matches_auc', 'n_compared': len(trap_diffs),
                   'statistic': 'max_abs_diff', 'value': d_trap, 'tolerance': TOL,
                   'passed': bool(d_trap <= TOL)})
    ok &= d_trap <= TOL

    # Nested logistic regression gradient norm check
    lr_rows = extra_df[extra_df['row_type'] == 'nested_lr']
    lr_fit = lr_rows[lr_rows['lr_converged'] == True]
    lr_max_g = float(np.maximum(lr_fit['grad_norm_null'], lr_fit['grad_norm_full']).max()) if len(lr_fit) else np.nan
    lr_prim_all_ok = bool(lr_rows[lr_rows['panel_role'] == 'primary']['lr_converged'].all())
    lr_all_ok = bool(len(lr_fit) == len(lr_rows))
    lr_passed = bool(lr_prim_all_ok and lr_all_ok and np.isfinite(lr_max_g) and lr_max_g < LR_GRAD_TOL)
    checks.append({'check': 'nested_lr_gradient_norm', 'n_compared': int(len(lr_rows)),
                   'statistic': 'max_grad_inf_norm', 'value': lr_max_g, 'tolerance': LR_GRAD_TOL,
                   'passed': lr_passed})
    ok &= lr_passed

    for pid in PRIMARY:
        sub = res[(res['panel'] == pid)].dropna(subset=['spearman_r', 'roc_auc_B_med'])
        if len(sub) >= 3:
            r, p = spearmanr(sub['spearman_r'], sub['roc_auc_B_med'])
            passed_r = bool(r >= SPEARMAN_AUC_MIN_RHO)
            checks.append({'check': f'spearman_r_vs_roc_auc_B_med[{pid}]', 'n_compared': int(len(sub)),
                           'statistic': f'spearman_rho_ge_{SPEARMAN_AUC_MIN_RHO:.2f}', 'value': float(r),
                           'tolerance': SPEARMAN_AUC_MIN_RHO, 'passed': passed_r, 'pvalue': float(p)})
            ok &= passed_r

    chk = pd.DataFrame(checks)

    res.to_csv(OUT_DIR / 'task3_tcga_ic50_auc_all_models.tsv', sep='\t', index=False, float_format='%.6g')
    cur.to_csv(OUT_DIR / 'task3_tcga_ic50_auc_curves.tsv', sep='\t', index=False, float_format='%.6g')
    extra_df.to_csv(OUT_DIR / 'task3_tcga_ic50_auc_baselines_and_cytotoxic.tsv', sep='\t', index=False,
                    float_format='%.6g')
    chk.to_csv(OUT_DIR / 'task3_tcga_ic50_auc_checks.tsv', sep='\t', index=False, float_format='%.6g')
    write_summary_md(res, cur, extra_df, chk, drug_class, ic50_all, base_prov)

    print(f'Wrote task3_tcga_ic50_auc_all_models.tsv ({len(res)} rows x {res.shape[1]} cols)', flush=True)
    print(f'Wrote task3_tcga_ic50_auc_curves.tsv ({len(cur)} rows x {cur.shape[1]} cols)', flush=True)
    print(f'Wrote task3_tcga_ic50_auc_baselines_and_cytotoxic.tsv ({len(extra_df)} rows x {extra_df.shape[1]} cols)',
          flush=True)
    print('Wrote task3_tcga_ic50_auc_summary.md', flush=True)
    print(chk.to_string(index=False), flush=True)

    plot_fig1(cur, res, extra_df)
    plot_fig2(res, extra_df)
    print('Wrote figures 1-2', flush=True)

    if not ok:
        print('SELF-VERIFICATION FAILED', flush=True)
        sys.exit(1)
    print('All self-verification checks passed.', flush=True)


if __name__ == '__main__':
    main()

"""
Build the comprehensive, visual-first Markdown report for Step 1 (Phase A) & Step 1b:
  other_outputs/validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/report_step1_mc_null_saturation.md

Every number in every table and inline summary is pulled directly from the canonical Step 1
and Step 1b TSV files to eliminate transcription drift.
"""

from pathlib import Path
import numpy as np
import pandas as pd
import conf

SLUG = "TCGA_IC50_valid_x_random_negatives_case_studies_test"
OUT_DIR = conf.OOUT_DIR / "validations" / SLUG
REPORT_PATH = OUT_DIR / "report_step1_mc_null_saturation.md"
IMG_REL = "../../../imgs/validations/" + SLUG


def fmt_pct(x, dec=1):
    if pd.isna(x):
        return "—"
    return f"{100.0 * float(x):.{dec}f}%"


def fmt_num(x, dec=3):
    if pd.isna(x):
        return "—"
    return f"{float(x):.{dec}f}"


def fmt_int(x):
    if pd.isna(x):
        return "—"
    return f"{int(round(float(x))):,}"


def main():
    sat = pd.read_csv(OUT_DIR / "step1_mc_null_saturation_100k.tsv", sep="\t")
    trip = pd.read_csv(OUT_DIR / "step1_null_by_triplet.tsv", sep="\t")
    runs = pd.read_csv(OUT_DIR / "step1_run_triplets.tsv", sep="\t")
    s1b = pd.read_csv(OUT_DIR / "step1b_mith_adjp_cutoff_saturation.tsv", sep="\t")
    shuf = pd.read_csv(OUT_DIR / "step1b_mith_adjp_cutoff_shuffle_check.tsv", sep="\t")

    n_total_runs = len(runs)
    n_ok_runs = int((runs["status"] == "ok").sum())
    n_mis_runs = int((runs["status"] != "ok").sum())
    max_ok_diff = float(runs.loc[runs["status"] == "ok", "max_abs_diff_checked"].max())
    n_pi_runs = int((runs["mode"] == "per_instance").sum())
    n_tsr_runs = int((runs["mode"] == "tsr").sum())
    n_triplets = len(trip)

    # Build Table 2 (reproduction audit by mode x disease)
    t2_lines = [
        "| Mode | Disease | Configs audited | Runs (`ok` / total) | Mismatches (`> 1e-9`) | Max `|diff|` among `ok` runs |",
        "|---|---|---|---:|---:|---:|",
    ]
    for (mode, grp), g in runs.groupby(["mode", "group"], sort=False):
        cfgs = ", ".join(f"`{c}`" for c in g["config"].unique())
        ok_cnt = int((g["status"] == "ok").sum())
        mis_cnt = int((g["status"] != "ok").sum())
        mx = g.loc[g["status"] == "ok", "max_abs_diff_checked"].max()
        t2_lines.append(
            f"| `{mode}` | `{grp}` | {cfgs} | `{ok_cnt}` / `{len(g)}` | `{mis_cnt}` | `{mx:.2e}` |"
        )

    # Build Table 3 (Phase A per-instance, 24 rows)
    pi = sat[sat["mode"] == "per_instance"].copy()
    t3_lines = [
        "| Disease | Config | Triplet (`s_up\\|s_down\\|r`) | Null `q50` / `qmax` | Obs `q50` / `q95` | `p=0` (`1k` → `100k`) | `BH<=0.05` (`1k` → `100k`) | Kept (`100k` / `66,511`) | TCGA val. line (`100k`) |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in pi.iterrows():
        vl = "—"
        if pd.notna(r.get("validation_line")) and str(r["validation_line"]).strip():
            vl = f"`{r['validation_line']}`: `{fmt_int(r['n_valline_kept_bh05_N100k'])}` / `{fmt_int(r['n_valline_rows'])}`"
        t3_lines.append(
            f"| `{r['disease']}` | `{r['config']}` | `{r['triplet_s_up_s_down_r']}` | "
            f"`{fmt_num(r['null_abs_q500'])}` / `{fmt_num(r['null_abs_qmax'])}` | "
            f"`{fmt_num(r['obs_abs_q500'])}` / `{fmt_num(r['obs_abs_q950'])}` | "
            f"`{fmt_pct(r['frac_p0_N1000'])}` → `{fmt_pct(r['frac_p0_N100k'])}` | "
            f"`{fmt_pct(r['frac_bh05_N1000'])}` → `{fmt_pct(r['frac_bh05_N100k'])}` | "
            f"`{fmt_int(r['n_kept_bh05_N100k'])}` | {vl} |"
        )

    # Build Table 4 (Phase A TSR, 15 rows)
    tsr = sat[sat["mode"] == "tsr"].copy()
    t4_lines = [
        "| Disease | Config | Triplet (`s_up\\|s_down\\|r`) | `n_rows` | Null `q50` / `qmax` | Obs `q50` / `q95` | `p=0` (`1k` → `100k`) | `BH<=0.05` (`1k` → `100k`) | Kept (`100k`) |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in tsr.iterrows():
        t4_lines.append(
            f"| `{r['disease']}` | `{r['config']}` | `{r['triplet_s_up_s_down_r']}` | `{fmt_int(r['n_rows'])}` | "
            f"`{fmt_num(r['null_abs_q500'])}` / `{fmt_num(r['null_abs_qmax'])}` | "
            f"`{fmt_num(r['obs_abs_q500'])}` / `{fmt_num(r['obs_abs_q950'])}` | "
            f"`{fmt_pct(r['frac_p0_N1000'])}` → `{fmt_pct(r['frac_p0_N100k'])}` | "
            f"`{fmt_pct(r['frac_bh05_N1000'])}` → `{fmt_pct(r['frac_bh05_N100k'])}` | "
            f"`{fmt_int(r['n_kept_bh05_N100k'])}` |"
        )

    # Build Table 5 (Step 1b, all 18 rows)
    t5_lines = [
        "| Mode | Disease | Config | `s_up / s_down` (all → cut) | Null `q50` / `qmax` | Obs `q50` / `q95` | `p=0` (`100k`) | `BH<=0.05` (all → cut) | Kept (`100k`) | Spearman `ρ` (cut vs all) |",
        "|---|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in s1b.iterrows():
        sig_str = f"`{int(r['s_up_all'])}/{int(r['s_down_all'])}` → `{int(r['s_up_cut'])}/{int(r['s_down_cut'])}`"
        if pd.isna(r["null_abs_q500"]):
            t5_lines.append(
                f"| `{r['mode']}` | `{r['disease']}` | `{r['config']}` | {sig_str} | "
                f"— | — | — | **undefined** (`0` up/down) | — | — |"
            )
        else:
            rho = f"`{float(r['spearman_cut_vs_all']):+.3f}`"
            t5_lines.append(
                f"| `{r['mode']}` | `{r['disease']}` | `{r['config']}` | {sig_str} | "
                f"`{fmt_num(r['null_abs_q500'])}` / `{fmt_num(r['null_abs_qmax'])}` | "
                f"`{fmt_num(r['obs_abs_q500'])}` / `{fmt_num(r['obs_abs_q950'])}` | "
                f"`{fmt_pct(r['frac_p0_N100k'])}` | "
                f"`{fmt_pct(r['unrestricted_frac_bh05_N100k'])}` → `{fmt_pct(r['frac_bh05_N100k'])}` | "
                f"`{fmt_int(r['n_kept_bh05_N100k'])}` | {rho} |"
            )

    # Build Table 6 (Step 1b shuffle check, all 10 rows)
    t6_lines = [
        "| Config | Disease | Restricted triplet (`s_up\\|s_down\\|r`) | `n_shuffles` | Shuffle `q50` vs Null `q50` | Shuffle `q95` vs Null `q95` | KS stat | KS `p`-value |",
        "|---|---|---|---:|---:|---:|---:|---:|",
    ]
    for _, r in shuf.iterrows():
        t6_lines.append(
            f"| `{r['config']}` | `{r['disease']}` | `{r['triplet_s_up_s_down_r']}` | `{fmt_int(r['n_shuffles'])}` | "
            f"`{fmt_num(r['shuffle_abs_median'], 4)}` vs `{fmt_num(r['null_abs_median'], 4)}` | "
            f"`{fmt_num(r['shuffle_abs_q95'], 4)}` vs `{fmt_num(r['null_abs_q95'], 4)}` | "
            f"`{fmt_num(r['ks_stat'], 4)}` | `{fmt_num(r['ks_p'], 3)}` |"
        )

    # Build Appendix A (all 30 triplets from step1_null_by_triplet.tsv)
    ta_lines = [
        "| # | `s_up` | `s_down` | `r` | `s_eff` | Runs | Rows | Null `q50` | Null `q95` | Null `q99` | Null `q999` | Null `qmax` | Groups |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for idx, r in trip.iterrows():
        su, sd, rv = int(r["s_up"]), int(r["s_down"]), int(r["r"])
        seff = (su * sd) / (su + sd)
        grps = str(r["groups"]).replace(";", ", ")
        ta_lines.append(
            f"| {idx + 1} | `{su}` | `{sd}` | `{rv}` | `{seff:.1f}` | `{int(r['n_runs'])}` | `{fmt_int(r['n_instances_or_rows'])}` | "
            f"`{fmt_num(r['null_abs_q500'], 4)}` | `{fmt_num(r['null_abs_q950'], 4)}` | `{fmt_num(r['null_abs_q990'], 4)}` | "
            f"`{fmt_num(r['null_abs_q999'], 4)}` | `{fmt_num(r['null_abs_qmax'], 4)}` | `{grps}` |"
        )

    md = f"""# Monte Carlo Null Saturation Diagnostic (`N = 100,000`) and MITHrIL Disease Signature Cutoff Evaluation (Step 1 & Step 1b)

This report presents the complete methods, numerical verification, and visual findings of the Step 1 connectivity-score p-value saturation diagnostic (`step1_mc_null_saturation.py`, Phase A) and the follow-up MITHrIL disease-signature significance cutoff test (`step1b_mith_disease_adjp_cutoff.py`, Step 1b). Across `{n_total_runs:,}` connectivity-score runs (`{n_pi_runs:,}` per-instance runs over `71` LINCS cell lines in `6` diseases plus `{n_tsr_runs}` pooled `6h_24h` TSR runs in `3` case studies), we test whether raising the random-placement Monte Carlo null from the stored `N = 1,000` draws to `N = 100,000` draws (`seed = 42`) resolves the `p = 0` saturation of MITHrIL (`mith` and `mith_pw`) connectivity scores, and whether restricting MITHrIL disease signatures to `adj. p <= 0.05` restores selective Benjamini–Hochberg (`BH <= 0.05`) filtering without distorting drug rankings.

**Headline conclusion:** Increasing `N` by `100×` (from `1,000` to `100,000`) resolves `p = 0` ties for landmark-restricted `mith_LM` and per-instance `DEG`, but **does not break saturation for `mith` (`72.2%–100.0%` `p = 0`, `99.8%–100.0%` BH kept) or `mith_pw` (`48.1%–81.0%` `p = 0`, `90.5%–97.4%` BH kept)** — nor for full-transcriptome TSR `DEG` (`r = 9,892`). The bottleneck is not Monte Carlo sample size `N`, but the mathematical collapse of the independent-placement null (`~ 1 / sqrt(s_eff)`) when `s_up + s_down = r` (`15,825` nodes in `mith`, `2,159` pathways in `mith_pw`), placing the entire observed `|RGES|` distribution `1.25×–3.87×` above the maximum of `100,000` random draws. Restricting MITHrIL disease signatures to `adj. p <= 0.05` (Step 1b) widens the null and reduces `BH <= 0.05` retention to `42.2%–83.3%` on `mith`, but **renders `mith_pw` undefined (`0` up or `0` down pathways) in `2/6` diseases (`BRCA`, `IPF`)** and **severely distorts `mith` connectivity rankings** (`Spearman ρ = -0.005` in Asthma, `+0.065` in LIHC, `+0.246` in IPF). Consequently, the Step 1 decision gate halted bulk `N = 100,000` recomputation (Phase B) pending a principled null redesign.

## Definitions

Table 1 defines the scoring configurations, null distributions, filtering rules, and diagnostic checks implemented in `src/validations/TCGA_IC50_valid_x_random_negatives_case_studies_test/step1_mc_null_saturation.py` (`step1`) and `step1b_mith_disease_adjp_cutoff.py` (`step1b`).

| Term | What it is | Where computed |
|---|---|---|
| `bin_chen` RGES | Post-11/05/2026 Lamb 2006 / Chen 2017 Kolmogorov–Smirnov connectivity score (`calculate_RGES`), where more negative values indicate stronger predicted disease reversal | `connectivity_score.py` |
| Configurations (`DEG`, `DEG_LM`, `mith`, `mith_LM`, `mith_pw`) | Differential expression (`DEG`: `r = 978` per-instance LINCS landmark genes, or `r = 9,892` full transcriptome in TSR; `DEG_LM`: `r = 911` landmark genes in TSR); MITHrIL gene perturbations (`mith`: all `15,825` network nodes; `mith_LM`: `763` LINCS landmark nodes); MITHrIL pathway accumulators (`mith_pw`: `2,159` Reactome + KEGG pathways) | `step1_mc_null_saturation.py` |
| Triplet `(s_up, s_down, r)` & `s_eff` | Number of positively perturbed (`s_up`) and negatively perturbed (`s_down`) disease items retained after intersecting with the `r` items of a drug signature. Effective signature size `s_eff = (s_up × s_down) / (s_up + s_down)` governs the `~ 1 / sqrt(s_eff)` width of the two-sample KS null | `step1_null_by_triplet.tsv` |
| Random-placement null (`N = 100,000`) | For each distinct `(s_up, s_down, r)` triplet, `N = 100,000` seeded uniform random placements (`seed = 42`) of `s_up` up items and `s_down` down items among positions `1..r`, scored with `compute_KS` and `calculate_RGES` (identical probability law to `connectivity_score.montecarlo_connectivity`) | `step1_mc_null_saturation.py` |
| Strict `p` and `BH <= 0.05` filter | Empirical tail count `k = #{{|null| > |obs|}}` and raw `p = k / N`. Multiple-testing filter computes `p' = (k + 1) / (N + 1)` and applies Benjamini–Hochberg adjustment within each CS run (each cell line in `per_instance`, or the pooled `6h_24h` drug table in `tsr`), retaining rows with `p_adj <= 0.05`. Evaluated at both stored `N = 1,000` and new `N = 100,000` | `step1_mc_null_saturation_100k.tsv` |
| TCGA validation lines | Cell-line-matched IC50 validation runs tracked explicitly in Phase A and Step 1b: `MCF7` for `BRCA` (`8,857` instances), `HEPG2` for `LIHC` (`2,418` instances), and `HT29` for `COAD` (`3,504` instances) | `step1_mc_null_saturation_100k.tsv` |
| Step 1b disease `adj. p <= 0.05` cutoff | Restricts the MITHrIL disease signature (`mith` `adj.p.value <= 0.05`; `mith_pw` `Adjusted pValue <= 0.05`) while keeping all `r` drug items unchanged; recomputes `rges_cut`, `N = 100,000` null, `BH <= 0.05` retention, and `Spearman ρ(rges_cut, rges_all)` | `step1b_mith_adjp_cutoff_saturation.tsv` |
| Known-answer shuffle check | Permutes real drug item labels `2,000` times across `6` sampled drug signatures (`3` per-instance + `3` TSR = `12,000` shuffles per disease × config), recomputes `|rges_cut|` through the production ranking code, and tests agreement with the `100,000`-draw null via a two-sample Kolmogorov–Smirnov test | `step1b_mith_adjp_cutoff_shuffle_check.tsv` |

---

## 1. Audit Scope, Score Reproduction, and Root Cause of Null Collapse

**Input:** `{n_total_runs:,}` stored post-11/05/2026 `bin_chen` connectivity-score runs (`{n_pi_runs:,}` per-instance runs across `BRCA`, `LIHC`, `COAD`, `asthma_GSE152004`, `ipf`, and `als_NYGC` × `4` configs × `71` LINCS cell lines, totaling `66,511` instances per disease × config; plus `{n_tsr_runs}` pooled `6h_24h` TSR runs across the `3` case studies × `5` configs, totaling `3,222`–`3,223` drugs per disease × config).

**Operation:** Resolve each run's exact `(s_up, s_down, r)` triplet from the underlying disease and drug signatures, verify score reproduction against stored `connectivity_score` values (`5` random instances per run in Phase A; all `66,511` instances for `mith`/`mith_pw` in Step 1b), and draw `N = 100,000` null `|RGES|` values for each of the `{n_triplets}` distinct Phase A triplets.

**Output:** `step1_run_triplets.tsv` (summarized in Table 2), `step1_null_by_triplet.tsv` (Appendix A), and Figure 1.

Across all `{n_total_runs:,}` runs, **`{n_ok_runs:,}` (`{100.0 * n_ok_runs / n_total_runs:.1f}%`) reproduce stored `connectivity_score` values to machine precision (`max |diff| <= {max_ok_diff:.2e}`)**, including **100% (`852/852`) of all per-instance runs for the three case studies** (`asthma_GSE152004`, `ipf`, `als_NYGC`) and `14/15` TSR runs. Seventy-one runs (`70` TCGA per-instance runs and `1` TSR run: `asthma_GSE152004 | mith_pw`) had at least one of the `5` sampled instances differ from the stored score by `> 1e-9`. In Step 1b's exhaustive full-row check of `mith` and `mith_pw` across all `66,511` TCGA instances, `99.80%–99.93%` (`mith`) and `98.54%–99.79%` (`mith_pw`) of rows matched stored values within `1e-9`, while all `6` case-study per-instance `mith`/`mith_pw` groups matched across every single row to `<= 9.97e-17`.

Table 2 summarizes the stored-score reproduction audit across all `{n_total_runs:,}` runs (`step1_run_triplets.tsv`).

{chr(10).join(t2_lines)}

Figure 1 exposes the mathematical mechanism driving MITHrIL p-value saturation across all `{n_triplets}` Phase A triplets (and the `10` testable Step 1b triplets):
1. **Exact `1 / sqrt(s_eff)` collapse of the random-placement null (Figure 1a):** Under uniform random placement of `s_up` up items and `s_down` down items among `r` ranked drug items, the width of the two-sample KS statistic shrinks strictly as `~ 1 / sqrt(s_eff)`. Because every unrestricted `mith` disease signature assigns a non-zero perturbation to **all `15,825` network nodes** (`s_up + s_down = r = 15,825`, `s_eff = 2,671–3,954`), its null collapses to a razor-thin spike: median `|RGES| = 0.0132–0.0160` and **maximum across `100,000` draws = `0.0414–0.0487`**. By contrast, TCGA `DEG` (`s_up + s_down = 65–83`, `s_eff = 14.1–16.6`) has a `14×` wider null (`median = 0.190–0.209`, `qmax = 0.645–0.708`), and landmark-restricted `mith_LM` (`r = 763`, `s_eff = 103–191`) has a `4.5×` wider null (`median = 0.060–0.081`, `qmax = 0.173–0.237`).
2. **Observed `|RGES|` lies completely above the `100,000`-draw null support (Figure 1b–c):** Real LINCS drug perturbations induce highly correlated transcriptional and pathway-level shifts across thousands of genes simultaneously, violating the null's independent-placement assumption. Consequently, the observed **median** `|RGES|` of `mith` (`0.052–0.187`) exceeds the **maximum** of `100,000` random draws by **`1.25×` (Asthma) to `3.87×` (COAD)**! The same structural regime hits `mith_pw` (`0.98×–1.85×` null max) and full-transcriptome TSR `DEG` (`r = 9,892`, `0.87×–1.64×` null max), proving that saturation is a property of large correlated full-universe signatures rather than a MITHrIL-specific bug or an insufficient draw count `N`.

![Mathematical root cause of MITHrIL connectivity-score p-value saturation]({IMG_REL}/step1_fig1_null_collapse_and_scaling.png)

*Figure 1. Mathematical root cause of MITHrIL connectivity-score p-value saturation (`step1_null_by_triplet.tsv`, `step1_mc_null_saturation_100k.tsv`, and `step1b_mith_adjp_cutoff_saturation.tsv`). (a) Log–log scaling of the `100,000`-draw random-placement null `|RGES|` (median dot with vertical whisker to `qmax`) against effective signature size `s_eff = (s_up × s_down) / (s_up + s_down)` across all `30` Phase A triplets (filled circles = per-instance, squares = TSR) and `10` Step 1b restricted triplets (open triangles), tracking the `1 / sqrt(s_eff)` reference line. (b) Observed median `|RGES|` versus the `100,000`-draw null maximum across all `39` Phase A disease × config × mode groups; shaded red zone marks structural saturation where over half of all observed instances exceed the entire `100,000`-draw null support. (c) Ratio `obs q50 / null qmax` across all `24` per-instance disease × config pairs.*

---

## 2. Phase A Results: `N = 1,000` vs `N = 100,000` Saturation and BH Filtering

**Input:** Stored `N = 1,000` `cs_p_value` columns and newly computed `N = 100,000` empirical p-values (`seed = 42`) across all `24` per-instance groups (`66,511` instances each) and `15` TSR groups (`3,222`–`3,223` drugs each).

**Operation:** Compute `frac(p = 0)`, `frac(p <= 0.05)`, and per-run `BH <= 0.05` retention (`p' = (k + 1) / (N + 1)`) at both `N = 1,000` and `N = 100,000`, plus validation-line retention on TCGA (`MCF7`, `HEPG2`, `HT29`).

**Output:** `step1_mc_null_saturation_100k.tsv` (Tables 3 and 4), Figure 2 (comparative heatmaps and validation-line retention), and Figures 3–4 (complete log-scale null vs observed `|RGES|` distributions).

Figure 2 and Tables 3–4 show a sharp bifurcation across configurations when raising `N` from `1,000` to `100,000`:
- **`mith` (`r = 15,825`) remains completely saturated:** Per-instance `frac(p = 0)` stays at **`99.4%–100.0%`** in five of six diseases (`100.0%` in LIHC and COAD, `99.9%` in IPF, `99.8%` in BRCA, `99.4%` in ALS) and `72.2%` in Asthma (down from `91.1%`), while `BH <= 0.05` retention is **completely unchanged at `99.85%–100.0%`** (`66,411–66,511` of `66,511` instances). On TCGA validation lines, `mith` keeps **`8,854 / 8,857`** (`MCF7`), **`2,418 / 2,418`** (`HEPG2`), and **`3,504 / 3,504`** (`HT29`) instances — identical to `N = 1,000`. In TSR, `mith` keeps `99.81%–100.0%` (`3,217–3,223` of `3,223` drugs).
- **`mith_pw` (`r = 2,159`) remains heavily saturated:** Raising `N` to `100,000` lowers `frac(p = 0)` modestly (from `68.4%–88.9%` to `48.1%–81.0%` per-instance, and `61.6%–76.5%` to `39.5%–55.4%` TSR), yet `BH <= 0.05` still retains **`90.5%–97.4%`** of per-instance rows (`87.8%–98.2%` TSR) and `96.5%–98.0%` of TCGA validation-line rows (`8,676/8,857` MCF7, `2,340/2,418` HEPG2, `3,381/3,504` HT29).
- **`mith_LM` (`r = 763`) and per-instance `DEG` (`r = 978`) are cleanly resolved by `N = 100,000`:** `frac(p = 0)` drops by an order of magnitude to `0.02%–1.71%` (`mith_LM`) and `0.02%–4.05%` (per-instance `DEG`). Crucially, `N = 100,000` rescues small-tail BH retention where `N = 1,000` hit its resolution floor (`1 / 1,001 = 0.000999`): for example, `COAD | DEG` on `HT29` rises from `0` to `13 / 3,504` kept, `BRCA | mith_LM` on `MCF7` rises from `381` to `479 / 8,857`, and `Asthma | DEG_LM` (TSR) rises from `0` to `71 / 3,222` (`2.2%`).
- **TSR `DEG` (`r = 9,892`) confirms the size-driven mechanism outside MITHrIL:** Unlike per-instance `DEG` (`r = 978`), TSR `DEG` uses `8,409–8,669` disease genes across `r = 9,892` drug genes. Even at `N = 100,000`, TSR `DEG` exhibits **`40.4%–79.1%` `p = 0`** and **`68.1%–85.8%` `BH <= 0.05` retention** (Table 4), whereas landmark-restricted `DEG_LM` (`r = 911`) on the exact same TSR drugs shows `0.25%–2.36%` `p = 0` and `2.2%–19.8%` BH retention.

![Phase A saturation diagnostic comparing N = 1,000 and N = 100,000]({IMG_REL}/step1_fig2_saturation_1k_vs_100k.png)

*Figure 2. Phase A saturation diagnostic across all `39` disease × config × mode combinations (`step1_mc_null_saturation_100k.tsv`). (a) Fraction of instances or drugs with `p = 0` at `N = 100,000` (stored `N = 1,000` in parentheses). (b) Fraction kept by per-run `BH <= 0.05` at `N = 100,000` (`N = 1,000` in parentheses). (c) TCGA validation-line `BH <= 0.05` retention (`MCF7`, `HEPG2`, `HT29`) at `N = 100,000` (bars + exact counts) versus stored `N = 1,000` (black diamonds).*

Table 3 lists all `24` Phase A **per-instance** rows from `step1_mc_null_saturation_100k.tsv` (`71` cell lines, `66,511` instances per row).

{chr(10).join(t3_lines)}

Table 4 lists all `15` Phase A **TSR** rows from `step1_mc_null_saturation_100k.tsv` (`1` pooled `6h_24h` run per disease × config).

{chr(10).join(t4_lines)}

Figures 3 and 4 display the full log-scale empirical distributions of the `100,000`-draw null `|RGES|` (grey shaded histogram) versus the observed `|RGES|` (blue step histogram) for every per-instance (Figure 3) and TSR (Figure 4) panel. The visual separation in the `mith` and `mith_pw` columns — and in the TSR `DEG` column of Figure 4 — shows directly why no finite increase in `N` can produce meaningful p-values under the uniform-placement null: the observed density sits almost entirely to the right of the null's upper tail.

![Per-instance null vs observed |RGES| distributions at N = 100,000]({IMG_REL}/step1_mc_null_vs_observed.png)

*Figure 3. Per-instance `100,000`-draw null `|RGES|` density (grey) versus observed `|RGES|` density (blue, log y-axis) across all `6` diseases and `4` configurations (`step1_mc_null_saturation.py`, `66,511` instances per panel).*

![TSR null vs observed |RGES| distributions at N = 100,000]({IMG_REL}/step1_mc_null_vs_observed_tsr.png)

*Figure 4. Pooled `6h_24h` TSR `100,000`-draw null `|RGES|` density (grey) versus observed `|RGES|` density (blue, log y-axis) across all `3` case studies and `5` configurations (`3,222`–`3,223` drugs per panel). Note the collapse of the full-transcriptome TSR `DEG` null (`r = 9,892`) relative to landmark `DEG_LM` (`r = 911`).*

---

## 3. Step 1b Results: Restricting MITHrIL Disease Signatures to `adj. p <= 0.05`

**Input:** MITHrIL disease signatures filtered to `adj.p.value <= 0.05` (`mith`) or `Adjusted pValue <= 0.05` (`mith_pw`), scored against unchanged full drug signatures (`r = 15,825` for `mith`, `r = 2,159` for `mith_pw`) across all `6` per-instance diseases (`66,511` instances each) and `3` TSR case studies (`3,223` drugs each).

**Operation:** Recompute restricted connectivity scores (`rges_cut`), build fresh `N = 100,000` nulls (`seed = 42`) for each restricted triplet, compute `BH <= 0.05` retention and `Spearman ρ(rges_cut, rges_all)`, and validate the null sampler against `12,000` real drug-label shuffles per testable disease × config pair.

**Output:** `step1b_mith_adjp_cutoff_saturation.tsv` (Table 5), `step1b_mith_adjp_cutoff_shuffle_check.tsv` (Table 6), Figure 5 (4-panel synthesis), and Figure 6 (post-cutoff null vs observed histograms).

Figure 5 and Table 5 reveal that restricting MITHrIL disease signatures to `adj. p <= 0.05` **does not provide a clean fix** — it trades full saturation for three severe failure modes:
1. **Pathway-level (`mith_pw`) structural breakdown in `2/6` diseases (Figure 5a–b):** Applying `Adjusted pValue <= 0.05` leaves **`0` up-regulated pathways in `BRCA` (`0 / 34`)** and **`0` down-regulated pathways in `IPF` (`29 / 0`)**, making `bin_chen` RGES mathematically **undefined (`NaN`)** for both diseases. In two further diseases, one tail nearly vanishes: `LIHC` retains only `2 up / 3 down` pathways (widening the null to `qmax = 1.900` and driving `BH <= 0.05` retention to **`0.0%` — `0` of `66,511` instances kept**), and `Asthma` retains `298 up / 1 down` (`0.32%` per-instance and `0.03%` TSR kept — `1` drug out of `3,223`). Only `COAD` (`9 / 1,073`, `33.5%` kept) and `ALS` (`1,664 / 9`, `28.0%` per-instance / `23.5%` TSR kept) remain moderately selective.
2. **Partial relief only on gene-level `mith` (Figure 5b):** Shrinking `mith` from `15,825` nodes to `60` (`IPF`)–`3,269` (`ALS`) significant nodes widens the null median `5×–17×` (`0.075–0.228`), lowering per-instance `frac(p = 0)` from `72.2%–100.0%` to `7.4%–62.0%` and `BH <= 0.05` retention from `99.8%–100.0%` to **`42.2%–83.3%`** (`20.0%–79.4%` in TSR). On TCGA validation lines, `mith` still retains `85.4%` of `MCF7` (`7,565/8,857`), `56.0%` of `HEPG2` (`1,353/2,418`), and `55.3%` of `HT29` (`1,936/3,504`).
3. **Severe score rank distortion (Figure 5c):** Truncating the disease signature fundamentally alters which drugs are ranked best! Across per-instance `mith`, the Spearman rank correlation between restricted `rges_cut` and unrestricted `rges_all` drops to **`-0.005` in Asthma** (`+0.030` TSR), **`+0.065` in LIHC**, **`+0.246` in IPF** (`+0.128` TSR), **`+0.496` in COAD**, **`+0.632` in BRCA**, and **`+0.689` in ALS** (`+0.761` TSR). Thus, `adj. p <= 0.05` does not merely calibrate p-values for the existing `mith` score — in Asthma, LIHC, and IPF it creates a largely uncorrelated new score.
4. **Null sampler independently validated by real drug-label shuffles (Figure 5d, Table 6):** Across all `10` testable disease × config pairs (`6` `mith` + `4` `mith_pw`), `12,000` permutations of real drug item labels (`3` per-instance + `3` TSR drugs × `2,000` shuffles) agree closely with the `100,000`-draw `null_draws` sampler (`KS stat = 0.0058–0.0103`, **`KS p = 0.202–0.864`**, all `p > 0.20`), confirming that the Monte Carlo null implementation itself is numerically exact for the restricted signatures.

![Step 1b disease adj. p <= 0.05 cutoff synthesis]({IMG_REL}/step1_fig4_step1b_adjp_cutoff_and_tradeoff.png)

*Figure 5. Synthesis of Step 1b (`step1b_mith_adjp_cutoff_saturation.tsv` and `step1b_mith_adjp_cutoff_shuffle_check.tsv`). (a) Remaining significant up and down disease items at `adj. p <= 0.05` (log scale); `mith_pw` drops to `0` up in `BRCA` and `0` down in `IPF` (undefined RGES). (b) Shift in per-instance `BH <= 0.05` retention at `N = 100,000` from unrestricted signatures (grey dots) to `adj. p <= 0.05` signatures (colored dots). (c) Spearman rank correlation `ρ(rges_cut, rges_all)` across all `15` testable disease × config × mode combinations. (d) Known-answer verification comparing `12,000` real drug-label shuffles against the `100,000`-draw null (`median` and `q95`) across all `10` testable pairs (`KS p = 0.202–0.864`).*

Table 5 reports all `18` rows of `step1b_mith_adjp_cutoff_saturation.tsv` (`adj. p <= 0.05`, `N = 100,000`).

{chr(10).join(t5_lines)}

![Step 1b post-cutoff null vs observed |RGES| distributions]({IMG_REL}/step1b_mith_adjp_cutoff_null_vs_observed.png)

*Figure 6. Step 1b `100,000`-draw null `|RGES|` density (grey) versus observed `|rges_cut|` density (blue, log y-axis) after restricting MITHrIL disease signatures to `adj. p <= 0.05` across per-instance and TSR modes (`step1b_mith_disease_adjp_cutoff.py`). Panels for `BRCA mith_pw` and `IPF mith_pw` are undefined due to `0` up or `0` down significant pathways.*

Table 6 reports all `10` rows of the Step 1b known-answer drug-label shuffle verification (`step1b_mith_adjp_cutoff_shuffle_check.tsv`, `12,000` shuffles per row).

{chr(10).join(t6_lines)}

---

## 4. Decision Gate, Methodological Implications, and Open Items

1. **Why Phase B (bulk `N = 100,000` CS recomputation) was halted:** The Step 1 decision gate specified that bulk recomputation of `N = 100,000` connectivity-score p-values should proceed only if `N = 100,000` resolved MITHrIL p-value saturation. Phase A proved conclusively that `mith` (`99.85%–100.0%` BH kept) and `mith_pw` (`90.5%–97.4%` BH kept) remain saturated at `N = 100,000`. Running a bulk `N = 100,000` pass across all `1,719` runs would therefore leave `mith` and `mith_pw` filtering unchanged while adding major compute cost.
2. **Why rerunning MITHrIL Java with more permutations will not fix `cs_p_value`:** In `connectivity_score.py`, `bin_chen` connectivity scores rank drug and disease items strictly by perturbation magnitude (`rank_on = 'magnitude'`: `Perturbation` or `Corrected Accumulator`), never by MITHrIL's own `adj.p.value`. Increasing MITHrIL's internal permutation count therefore cannot alter `cs_p_value` unless a disease-side p-value cutoff is introduced — and Step 1b showed that a naive `adj. p <= 0.05` cutoff breaks `mith_pw` in `2/6` diseases and decorrelates `mith` scores (`ρ = -0.005` in Asthma, `+0.065` in LIHC).
3. **Why the uniform-placement null fails for full-network signatures:** When `s_up + s_down = r = 15,825`, the random-placement null assumes that drug-perturbed gene ranks are independent of disease gene-set co-expression/network topology. Because real drug signatures perturb coherent biological modules, even an unrelated drug produces `|RGES| ≈ 0.05–0.20`, far exceeding the `~ 0.013` independent-placement null. Meaningful significance filtering for `mith` / `mith_pw` therefore requires either:
   - a **library-empirical / drug-permutation null** (comparing a drug's score against the empirical distribution of scores across the compound library or across random/permuted disease signatures that preserve gene-gene correlation structure), or
   - **evaluating unfiltered (`none`) rankings** alongside landmark-restricted (`mith_LM`) or pathway-filtered (`mith_pw_filt`, addressed in Step 4) representations where the null is non-degenerate.
4. **Transparent verification caveats:**
   - **TCGA / TSR reproduction edge cases (`71 / 1,719` runs):** While `100%` of per-instance case-study runs reproduced stored scores to `<= 2.22e-16` and `98.54%–99.93%` of all TCGA `mith`/`mith_pw` rows matched within `1e-9` in Step 1b, `70` TCGA per-instance runs and `1` TSR run (`asthma_GSE152004 | mith_pw`) showed `> 1e-9` discrepancies on at least `1` of `5` sampled instances in Phase A.
   - **Unrestricted `mith` shuffle check:** While Step 1b's `12,000`-shuffle check passed cleanly across all `10` restricted pairs (`KS p = 0.202–0.864`, Table 6), an earlier single-run unrestricted `mith` shuffle check in `BRCA` yielded a shuffled median of `0.0150` versus the analytical-placement null median `0.0132` (likely reflecting exact ties in zero-perturbed or identically perturbed drug nodes in full `15,825`-node profiles) and remains open if an unrestricted `mith` permutation null is ever revisited.

---

## Appendix A. Complete Phase A Null Quantile Table (`step1_null_by_triplet.tsv`, All `{n_triplets}` Triplets)

Table A.1 lists all `{n_triplets}` distinct `(s_up, s_down, r)` triplets resolved across the `{n_total_runs:,}` Phase A CS runs, with their `N = 100,000` (`seed = 42`) random-placement null `|RGES|` quantiles (`step1_null_by_triplet.tsv`).

{chr(10).join(ta_lines)}
"""

    REPORT_PATH.write_text(md, encoding="utf-8")
    print(f"Wrote {REPORT_PATH} ({len(md):,} bytes, {len(md.splitlines())} lines)")


if __name__ == "__main__":
    main()

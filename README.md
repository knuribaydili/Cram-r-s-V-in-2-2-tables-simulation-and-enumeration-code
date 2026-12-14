# Cramér's V in 2×2 tables: simulation and enumeration code

Code for the paper
*Point and interval estimation of Cramér's V in 2×2 contingency tables: a Monte Carlo
examination of the apparent advantage of the sufficient bootstrap*, under review at
BMC Medical Research Methodology.

The paper asks whether the sufficient bootstrap, which keeps only the distinct units of
each resample, estimates Cramér's V better than the conventional bootstrap. It does not.
The apparent advantage arises under a composite performance measure that adds the
within-replication resampling variance to the squared error of the bootstrap mean, and
that term rewards any scheme producing a narrower resampling distribution whether or not
the point estimator is more accurate. The code evaluates eight point estimators and
seventeen interval constructions, and computes coverage both by simulation and by
complete enumeration of the sample space.

This repository holds that script. Everything is in one file, and no part of the analysis is
hidden in a helper. Running it regenerates every number, table and figure in the paper.

## What the script runs

Five blocks, switched at the top of the file:

| Switch | What it does |
|---|---|
| `RUN_SIMULATION` | 200 scenarios × 10,000 replications, plus 54 sensitivity scenarios for the degenerate-table rule |
| `RUN_REALDATA` | the seventeen constructions on five real 2×2 tables, each repeated five times |
| `RUN_HPD` | stability of the boundary-aware HPD rule across posterior sizes and kernel bandwidths |
| `RUN_SUBMISSION_FIGS` | the figures prepared for submission, scaled to 170 mm width if Ghostscript is on the path |
| `RUN_ICP` | exact coverage by complete enumeration, and the search for the grid minimum over parameter space |

`RUN_SUBMISSION_FIGS` reads files written by the first three blocks and skips itself with
a message if they are missing.

## Running it

R 4.3.2 was used. Required packages: `foreach`, `doParallel`, `parallel`, `ggplot2`.
Optional: `MASS` (needed for the real-data block, which stops without it), `writexl`
(writes the tables as one workbook), `gridExtra` (lays out Figure 3).

```r
source("cramerV_TEK_DOSYA_v6_2_3_8cekirdek.R")
```

Output goes to the working directory unless `CFG$OUT_DIR` is set to a path. Five folders
are created: `tablolar/` for the CSV tables, `grafikler/` for development figures,
`figures_submission/` for the figures prepared for submission, `ham_veri/` for the run log
and the scenario-level results, `kontrol_noktalari/` for checkpoints.

Set `CFG$N_CORES` to the number of cores to use. The reported run used eight of twelve
logical cores and took 1 h 45 min 23 s in total. Per-block times are written to
`tablolar/cramerV_X6_runtime.csv`. The main-simulation timer encloses the sensitivity
analysis, so the 48.4 min and 9.7 min entries should not be added; the TOTAL row is the
figure to quote.

A scenario is checkpointed as soon as it finishes, and a rerun skips the scenarios already
on disk. A checkpoint is reused only if its fingerprint matches the current code and
configuration, so changing a setting invalidates the affected checkpoints rather than
silently mixing runs. `CFG$FRESH_START = TRUE` discards them and starts over.
`CFG$SMOKE_TEST = TRUE` runs a small version in a few minutes.

Random numbers use L'Ecuyer-CMRG with `normal.kind = "Inversion"` and
`sample.kind = "Rejection"`, with one integer seed drawn per scenario from `CFG$MASTER_SEED` (20260810 in the reported
run), so
results do not depend on how work is split across cores. Every bias correction, interval
type, confidence level, continuity correction and degenerate-table rule is set explicitly
in the configuration block. None is left to a package default, because those defaults have
changed between versions of the packages that report this statistic.

## What the script writes

| Path | Contents |
|---|---|
| `tablolar/` | 36 result tables as CSV, plus `cramerV_tables_all.xlsx` |
| `figures_submission/` | `Fig1` to `Fig6`, the figures of the article, and `FigS1` to `FigS6`, six further figures that are not part of the article, PDF |
| `grafikler/` | development versions of the figures, drawn with a different selection of procedures, PDF and PNG |
| `ham_veri/` | run log, scenario-level point and interval results, and the full `.rds` |
| `kontrol_noktalari/` | checkpoints, so that an interrupted run resumes where it stopped |

`ham_veri/cramerV_log.txt` records `sessionInfo()`, the core count, the per-block times
and the three self-checks. The processor model is logged as unknown where the operating
system does not report it. The log is written in Turkish; that line reads `CPU: bilinmiyor`.

## Where each table in the paper comes from

| In the paper | File written to `tablolar/` |
|---|---|
| Table 1, simulation design | `cramerV_design_grid.csv` |
| Table 2, the constants r(n) and c(n) | `cramerV_T7_sufficient_bootstrap_constants.csv` |
| Table 3, the two error metrics | `cramerV_P2_legacy_vs_correct_MSE.csv` |
| Table 3b, decomposition of the legacy quantity | same file, columns `within_var_*` and `bias2_legacy_*`; the latter holds the mean squared error of the bootstrap-mean estimator and is identical to `mse_correct_*` (the column name is historical, and the quantity is not a squared bias) |
| Table 4, point estimators | `cramerV_P1_estimator_summary.csv`, `cramerV_P4_scenario_win_counts.csv` |
| Tables 5 and 5b, unconditional coverage | `cramerV_T1_method_summary.csv`, columns `covu_*` |
| Tables 6 and 6b, the boundary case V = 0 | `cramerV_T6_boundary_V0.csv`, averaged over scenarios (first three columns unconditional); the conditional summary is `cramerV_T6b_boundary_V0_summary.csv` |
| Table 7, real data | `cramerV_R2_between_method_spread.csv`, `cramerV_R1_intervals_by_method.csv` |
| Table 8, grid minimum over parameter space | `cramerV_X1_gridmin_summary.csv`, rows with `setting == "reference"` |
| Sensitivity to the degenerate-table rule | `cramerV_S3_haldane_rule_differences.csv` |
| Boundary paths | `cramerV_X3_boundary_convergence.csv` |
| Grid-density sensitivity | `cramerV_X4_grid_sensitivity.csv` |
| Random-stream sensitivity | `cramerV_X5_stream_stability.csv`, `cramerV_X8_stream_mcse_at_minima.csv` |
| Multinomial enumeration | `cramerV_X7_gridmin_multinomial.csv` |
| Running time | `cramerV_X6_runtime.csv` |

## Where each figure in the paper comes from

Read off the figure-generating block of the script rather than inferred from file names.
The plots in `grafikler/` show the same quantities but are development versions with a
different selection of procedures; the figures of the article are `Fig1` to `Fig6` in
`figures_submission/`. `FigS1` to `FigS6` are written by the script but are not part of the
article.

| In `figures_submission/` | Development counterpart in `grafikler/` | Shows |
|---|---|---|
| Fig1 | `cramerV_FP1_legacy_vs_correct_gain` | reduction in mean squared error under the two performance measures |
| Fig2 | `cramerV_FP2_point_mse` | Monte Carlo mean squared error of five point estimators |
| Fig3 | `cramerV_F1_coverage_productbinomial`, `cramerV_F1_coverage_multinomial` | unconditional coverage of six constructions for V > 0, by sampling scheme |
| Fig4 | `cramerV_F3_coverage_width_tradeoff` | coverage against mean interval width |
| Fig5 | `cramerV_F7_boundary_V0` | non-exclusion of independence at V = 0, seven procedures |
| Fig6 | `cramerV_G1_forest_all_datasets` | intervals for the five real tables, six constructions |
| FigS1 | `cramerV_F2_width_productbinomial`, `cramerV_F2_width_multinomial` | mean interval width against sample size |
| FigS2 | `cramerV_F4_miss_direction` | direction of interval misses |
| FigS3 | `cramerV_F5_method_ranking` | procedures ranked by mean absolute deviation from nominal coverage |
| FigS4 | `cramerV_FP3_estimator_ranking` | estimators ranked by mean squared error |
| FigS5 | `cramerV_G2_width_comparison` | interval width on the real tables |
| FigS6 | written only by the submission block | stability of the boundary-aware HPD rule, from `cramerV_S7_hpd_robustness.csv` |
| no counterpart | `cramerV_F7_exact_coverage`, `cramerV_G3_monte_carlo_variability` | analysis-only figures |

## Two computation settings

`cramerV_X1_gridmin_summary.csv` holds results under two settings, and they should not be
mixed. Rows with `setting == "reference"` use 20,000 bootstrap resamples and 20,000
posterior draws; these are the source of Table 8 and of the product-binomial grid minima
quoted in the text. Rows with `setting == "primary"` use 600 and 2,000, matching the main
simulation, and are the setting under which the grid-density and random-stream sensitivity
analyses, the multinomial enumeration and the boundary-path figures quoted in the text are
computed (`X3`, `X4`, `X5`, `X7`, `X8`).

For the balanced product-binomial design at n = 40 the largest absolute difference between
the two settings is 0.000000 for the full-space grid minima, 0.016507 for the interior
minima and 0.046616 for the non-null minima. These are differences between computational
settings, not Monte Carlo standard errors. The random-stream standard errors are in
`cramerV_X8_stream_mcse_at_minima.csv`, where the largest is 0.004641.

## Self-checks

The script stops if any of these fails.

| Check | Result in the run reported in the paper |
|---|---|
| Hypergeometric shortcut against literal index resampling | passed, moments and point probabilities within Monte Carlo tolerance |
| Multinomial weights sum to one at zero-cell points | passed |
| Exact interval reaches at least nominal coverage by complete enumeration | passed at every design tested |

Minimum coverage of `Exact-CP-Projection` over the enumerated designs, from that run:

| Design | Minimum coverage |
|---|---|
| Product-binomial (8, 8) | 0.9881 |
| Product-binomial (10, 10) | 0.9877 |
| Product-binomial (6, 18) | 0.9882 |
| Multinomial n = 8 | 0.9996 |
| Multinomial n = 10 | 0.9994 |

The guarantee follows from the Bonferroni inequality and the analytic projection. These
enumerations check that the implementation realises it, and they are not a proof for all n.

## Citation

Baydili KN, Ocakoglu G. Point and interval estimation of Cramer's V in 2x2 contingency
tables: a Monte Carlo examination of the apparent advantage of the sufficient bootstrap.
BMC Med Res Methodol. [YEAR];[VOLUME]:[ARTICLE NUMBER]. doi:[DOI]

```bibtex
@article{baydili_cramersv,
  author  = {Baydili, K{\"u}r{\c{s}}ad Nuri and Ocako{\u{g}}lu, G{\"o}khan},
  title   = {Point and interval estimation of {C}ram{\'e}r's {V} in 2x2 contingency
             tables: a {M}onte {C}arlo examination of the apparent advantage of the
             sufficient bootstrap},
  journal = {BMC Medical Research Methodology},
  year    = {[YEAR]},
  volume  = {[VOLUME]},
  pages   = {[ARTICLE NUMBER]},
  doi     = {[DOI]}
}
```

The paper is under review. The fields in brackets are filled in once it appears.

If you use the code, please also cite Singh and Sedory (2011) for the sufficient bootstrap
and Bergsma (2013) for the bias correction, both of which are implemented here.

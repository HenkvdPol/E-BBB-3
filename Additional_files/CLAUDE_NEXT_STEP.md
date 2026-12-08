# CURRENT: run the platform study (2026-12-07)

The platform update is described in `docs/platform-definition.md` and `docs/method-computation-2026-12-07.md`
(PROJECT_HISTORY entry of 2026-12-07). The study now has 8 e-value methods and 4 comparators (264 cells per horizon),
analyses every time unit, futility in the fixed design and therapy 3 added at `t_add = 20`.

Next:
1. Researcher's decisions: the μ prior of EXNEX (`bayes_exnex$mu_sd` with the [-8, 4] grid), per-therapy
   `Bayesian: EXNEX`, keep or drop the conjugate `EX/NEX`.
2. Run the study on the cluster. Estimated on 8 cores per horizon: fixed 3.1 h (R = 1000) or 5.9 h (R = 2000); open
   3.8 h or 7.3 h. `sim.slurm` runs both horizons at once (`docs/method-computation-2026-12-07.md`).
3. After the run: `Rscript create_plots.R fixed`; `fig_main_<recruitment>` and `table_<recruitment>.tex` are the
   main results (type I, type II, power, n per cohort). The FWER stays in `statistics_<recruitment>.csv`.

---

# Earlier: verify isolated runs and corrected reporting (2026-11-30)

Work from the current checkout of `HenkvdPol/E-BBB-3`. The sections below this CURRENT
section are historical records, including old branch names, paths, scope and approval
notes. Use the researcher's current instructions and the current code for new work.

## Current change

The study has seven e-value methods, two Bayesian comparators and one frequentist
comparator (220 cells per horizon). The researcher already ran the earlier seven-method
open-ended study at R = 2000, seed 2026; that run predates the comparators.

Each new simulation now uses `Result/<horizon>/<run_id>/`: one compressed `results.Rdata`
plus `run.rds`, which stores the evaluated settings, calibrated thresholds, R, seed and
code SHA/hashes once. Per-cell files are checkpoints; `keep_cell_files = FALSE` removes
them only after successful consolidation. Set it to TRUE to retain them. Existing run
IDs are refused rather than overwritten. A failed or partial run cannot become latest.

Commands:

```
Rscript simulate.R <horizon> <R> <seed> <use_cluster> [run_id]
Rscript create_plots.R <horizon> [run_id]
Rscript create_plots.R <horizon> legacy
Rscript create_plots.R <horizon> <R> <seed>
```

An omitted simulation ID is generated uniquely. Plotting without an ID selects the
latest completed run and restores its saved settings. `legacy` explicitly selects the
old combined-results layout; the numeric R/seed form explicitly selects old cells.
The old result files remain intact. Legacy files lack a settings snapshot and need
their matching historical settings for interpretation.

Reporting corrections: the exact binomial and Bayesian no-borrowing comparators decide
at each basket's own `n_fixed`; EXNEX waits for all baskets. Open-design captions must
describe efficacy, e-value futility and `n_cap`. The oracle is a truth-informed reference,
not a finite-sample power upper bound. Comparator priors and thresholds are unchanged:
EXNEX calibration remains empirical under the global null, and mixed-scenario error
inflation is still an open statistical issue. The storage change does not solve it.

## Focused verification checklist

1. Run two tiny simulations with identical R and seed. Verify separate folders, unchanged
   first-run data and rejection of a reused explicit ID, including a partial-run ID.
2. Plot a completed run after changing current settings (p0, Models and thresholds in a
   disposable copy). Verify the plots still use the selected run's saved values and methods.
3. Interrupt or deliberately fail a tiny run. Verify the previous completed run remains
   the default, checkpoints remain available, and an incomplete run cannot be plotted as
   completed. Successful consolidation should remove checkpoints by default.
4. Check equal per-basket decision times and rejection decisions for the exact binomial
   and calibrated Bayesian no-borrowing comparators on the unbalanced design. EXNEX's
   common analysis time should remain the final basket-completion time.
5. Inspect both horizons' rendered captions and tables, including open-at-cap reporting.
   Exercise `create_plots.R` in CI with tiny completed results so ggplot2 failures are caught.
6. Verify explicit legacy selection reads the requested old results without overwriting
   them or changing latest-run selection. Distinguish checks actually run from proposed checks.

Keep this change small. Do not alter comparator calibration or hyperpriors, launch a new
production simulation, or regenerate the historical setup/deck as part of storage validation.
## Verification done (Claude, 2026-11-30)

All checks ran on disposable copies with tiny settings: 2–3 trials per cell, 2 scenarios, 5 methods, and 400
calibration trials. No production simulation was run.

| # | Check | Result |
|---|---|---|
| 1 | Two runs with the same R and seed | Separate folders; the first run's `results.Rdata` unchanged (md5); identical rejections. Reusing an explicit ID, including a partial run's ID, stops with "Run already exists". |
| 2 | Plotting after changing `p0`, `Models`, `bayes_threshold` and `n_fixed` in `setting.R` | The table keeps the run's 5 methods. The captions show the saved γ (0.9694 exact, 0.8894 empirical) and n = 30. |
| 3 | A deliberately failed run (unknown method) | Exit 1. `run.rds` has `complete = FALSE` and the checkpoints remain. `latest.txt` still names the previous run. Plotting the failed run stops with "Run is incomplete". After a successful run, `cells/` is empty (`keep_cell_files = FALSE`). |
| 4 | Comparators on the unbalanced design | Binomial test and Bayesian no borrowing: identical decisions and per-basket decision times (4 distinct times). EXNEX: one time, 120 = the last basket's 30th patient. |
| 5 | Open-ended tiny run | The caption names efficacy E ≥ 20, futility E^f ≥ 5 (p1 = 0.3) and `n_cap = 150`. `platform.csv` has `open_any`. The table renders. |
| 6 | Legacy selection, using the researcher's open run (154 cells, R = 2000, seed 2026) | `create_plots.R open 2000 2026` reads the exact cells, warns about missing saved settings and writes no `results.Rdata`. `create_plots.R open legacy` leaves the old `results.Rdata` unchanged (md5) and does not move `latest.txt`. |

**Tests.** The full suite gives 199 PASS, 0 FAIL, 0 SKIP with `--slow` (JAGS available locally); 46 R files parse.

**One fix.** In `sim.slurm`, `set -u` now comes after `module load`, because Lmod module scripts can read unset
variables. `bash -n` passes. The SLURM script itself was not run here.

`Additional_files/setup.tex`, `setup.pdf` and the existing presentation need a later refresh.

---

# Historical next-step notes: validate the corrected framework study

Work in `HenkvdPol/E-BBB-3`, continuing PR #6 on
`feature/lean-framework-twoway-exnex`. Read the current branch before making changes.

## Read first

1. `framework.tex` and the revised three-page `setup.tex`.
2. `docs/review-2026-11-26.md`.
3. `README.md`, `docs/known-limitations.md` and the latest appended `PROJECT_HISTORY.md` entry.
4. `run_framework_study.R`, `R/simulate.R`, `R/eprocess.R`, `R/borrow_twoway.R`.
5. `tests/test_simulate.R`, `docs/two-way-validation.md` and `docs/validation-plan.md`.

The two-way engine is already implemented. The independent review corrected initial-prior row replication
across simulated trials and single-worker chunking. Do not undo those fixes. At correction commit `d0b8d5b`,
CI reported 69 passes, zero failures and one skipped slow-reference group.

## Objective

Complete a focused validation pass before an approved operating-characteristic pilot.
Keep the existing framework study fixed: the same e-process, three borrowing engines, scaled-Beta benchmark,
10 response patterns and two recruitment designs. Improve only the remaining reproducibility and numerical
validation needed to interpret that study.

## Work

1. **Separate simulation RNG streams.** The current data seed is base + chunk; posterior-fitting seeds add
   the analysis index. This can reuse streams across worker chunks and analyses. Use a small, explicit
   independent-stream scheme for outcomes and fitting. Preserve common potential patient outcomes across
   methods. Document whether reproducibility is defined for a fixed core count or across core counts.
   Add focused tests for the actual invariants; do not require independent MCMC runs to be numerically identical.

2. **Preserve the simulator safeguards.** Check normalized support weights after initial row replication.
   Keep the new batch-versus-single-trial regression and the predictability tests. Include a one-worker
   smoke configuration so more than one trial is processed within a worker.

3. **Check numerical sensitivity on fixed states.** Reuse selected sparse, early, heterogeneous and
   interaction states from `validation/twoway_validation.R`. Compare production defaults with more retained
   MCMC draws and a finer theta/EX-mean reconstruction grid. Report restricted moments, log block-factor
   differences and convergence diagnostics. Keep this a bounded fixed-state check, not a full trial study.
   Do not equate finite-MCMC agreement with unbiasedness or exact continuous-posterior computation.

4. **Prepare the pilot specification.** State which scenarios/engines, replication count, independent
   RNG handling, target Monte Carlo precision and anticipated compute cost will be used. Treat the old
   three-CPU-hour figure as a provisional throughput estimate that excludes fixed overhead.
   Prepare the command/configuration so any approval concerns a concrete run.

5. **Run allowed focused checks.** Syntax parsing and the fast test suite are allowed.
   Only smoke simulations with N_SIM <= 2 are authorized by the existing D9 agreement; pilot and production
   runs require the researcher's explicit approval. Never launch the default N_SIM=1000 study.

## Constraints

- Priors used by the e-process must be normalized probability measures on (p0,1], selected from past
  platform information and frozen throughout the next block.
- Keep the conditional-null and per-basket error guarantee unchanged; no platform-wide FWER/FDR claim.
- Keep `legacy/` unchanged. Do not add design-optimal, Simon or Bayesian decision comparators.
- Do not add partial exchangeability, arbitrary-entry refits, drift, delayed outcomes or adaptive allocation.
- Keep the legacy `redesign = "entry"` guard.
- Keep `setup.tex` and `setup.pdf` synchronized and at most three pages.
- Use clear names and small functions. Avoid making the code shorter by compressing multiple scientific
  operations into hard-to-read array expressions.

## Deliver

A small commit on the existing branch, actual test outputs and a concise validation note. Distinguish
tests executed from checks only proposed, numerical approximation from validity, and measured runtime
from extrapolation. Update the latest status without rewriting historical entries. Present the pilot
specification for approval only after the authorized validation work is complete.

---

**Status update 2026-11-26 (afternoon).** At the researcher's request, the optional **open-ended design** was added:
no maximum sample size, anytime-valid e-value futility, `docs/open-ended-design.md`, framework.tex Proposition 2.
* The fixed 80-cell study is unchanged.
* The validation items above (RNG streams, numerical sensitivity, pilot specification) are still open. They now
  apply to the open-ended variant (`OPEN_ENDED=1`) as well.

---

**Layout change 2026-11-26.**
* The code is now `setting.R`, `simulate.R` and `additional_functions.R` at the top level.
* All other files are in `Additional_files/`; see the mapping in `PROJECT_HISTORY.md`.
* Paths above that name `R/*.R`, `run_framework_study.R`, `tests/`, `validation/`, `docs/` or `legacy/` refer to the
  old layout.
* Follow the researcher's code design: banners per function, argument comments, plain settings in `setting.R`.
* The RNG item is resolved: disjoint outcome and fitting seeds per cell.

---

**eBBB alignment 2026-11-26.**
* The study now uses:
  * the priors of eBBB (T. Jacobs) and our two-way EX/NEX with eBBB's hyperparameters;
  * the 4 x 3 grid;
  * stopping at efficacy or `n_max`;
  * 11 scenarios, including eBBB's four;
  * 154 cells.
* See `docs/ebbb-alignment.md`.
* Do not copy eBBB code into this repository. Compare with `validation/ebbb_compare.R <path to lr_evalue.R>`.
* Still open:
  * approval of the full run;
  * a timing pilot. The unbalanced design has a basket at rate 0.25, so trials last up to 120 time units and the
    two-way cells are the slowest;
  * hyperprior sensitivity.

---

**Timing pilot done 2026-11-26** (`docs/timing-pilot.md`).
* Prediction for the full study at R = 1000: under 1 h wall time per horizon on 8 cores (4.4 and 5.8 CPU hours).
* Next: the researcher chooses R (1000 or 2000) and approves the cluster run (`sbatch
  Additional_files/slurm/sim.slurm`).

---

**2026-11-30.**
* Results are one data frame (`Result/<horizon>/results.Rdata`), and `create_plots.R` makes the figures.
* The researcher ran the open-ended design (R = 2000, seed 2026). The fixed design is not yet reported.
* Open:
  * the fixed-design run;
  * why borrowing slows futility stops (option: borrow only for the efficacy bet);
  * a Bayesian decision-rule comparator;
  * hyperprior sensitivity.
* The storage and the figures already scale with more models and scenarios.

---

**2026-11-30 (evening).**
* Three comparators were added; they are not e-values: an exact binomial test, Bayesian no borrowing and Bayesian
  EXNEX. Each analyses every basket once at 30 patients, and the Bayesian γ is calibrated in the global null. See
  `docs/borrowing-methods.md`, section B.
* The study now has 220 cells; rerun both horizons on the cluster.
* The deck still shows the earlier open-ended results without the comparators.

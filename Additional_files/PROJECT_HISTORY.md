# Project history: anytime-valid e-values with Bayesian borrowing for basket and platform trials

A self-contained record of the work done with Claude (11–25 November 2026), so it can be resumed later without the
conversation. The current method and results are in `README.md`; this file records how we got there, what was decided
and what is still open.

## How to resume

* **Code:** `basket_multi.zip`. It holds everything: `Setting.R`, `additional_functions.R`, your library
  `design_optimal_evalues.R`, the design cache `design_banks/`, `checks/`, `README.md` / `README.txt` and this file.
* **Project docs** (claude.ai project 'E-value n-of-1 cohorts', folder `claude/evalue-step3-grid/`): `Setting.R`,
  `additional_functions.R`, `README.md`, `PROJECT_HISTORY.md`.
  * The library and the design cache are only in the zip.
  * Without the cache, missing designs are rebuilt automatically (about 1.5 h on 2 cores, much less on 8).
* **In a new chat in the project:** ask Claude to read `PROJECT_HISTORY.md` and `README.md` first. Claude can also
  search the earlier chats of the project (this conversation included) for details.
* **Working agreements** (from the conversation):
  * `Setting.R` is the only file to run (slurm job); all output goes to `Result/`; the README also as `.txt`.
  * **Do not run simulations without asking.** Claude gives run-time estimates and does individual or exact checks;
    the user runs the full simulations (500–1,000 trials) on the cluster.
  * **`framework.tex` is primary:** it motivates and plans the work; other designs are alternatives or comparators.
  * Files are saved to the project folder; earlier steps are kept in `claude/mexnex-step1/` and `claude/evalue-step2/`.

## Timeline

1. **mEXNEX (11 Nov), `claude/mexnex-step1/`.**
   * Reimplemented Daniells et al. (github.com/LibbyDaniells/mEXNEX): settings, model and simulation files.
   * Overview of π-rules; basket and umbrella set-up; type I error, power and sample size; Figure 1 of the e-value
     paper.
   * The repository's JAGS models use an undefined `sigmae`, so τ was taken as the EX standard deviation with prior
     HN(1).
   * A deterministic quadrature engine over (μ, τ) replaced JAGS; it was checked against JAGS and importance sampling.
2. **Design-optimal e-values (24 Nov), `claude/evalue-step2/`.**
   * Integrated your library (P-max, e-based, GROW).
   * Borrowing via θ1: the point alternative comes from the other cohorts (leave-one-out EX predictive and mEXNEX π).
   * Comparators: Bayesian designs with Δ calibrated under the global null; Simon and the binomial test.
   * Simplified to three files; slurm-ready `Setting.R` with `Result/`.
3. **Grid of settings (24 Nov).**
   * K ∈ {3, 5, 10} × n_max ∈ {20, 30, 40}, with borrowing variants.
   * Design cache with one file per bank: peak memory 3.5 → 1.8 GB.
   * Measured: K = 5, n_max = 30, 1,000 trials = 10.7 min on 2 cores.
4. **Simon's hypotheses (24 Nov).**
   * The 8 hypotheses of Simon's Table 1, with n_max = Simon's optimal n. The Simon search reproduces all 48
     published designs.
   * New measures: sample size to reject and early rejection.
   * Review fixes: θ1 = p1 while the other cohorts have no data; cache keyed by hypotheses; GROW bank with
     borrowing; 'e-Pmax + mEXNEX' removed.
   * 1-trial run of all 17 runs checked (67 min, mostly building 186 designs).
5. **Flexible inclusion (24 Nov).**
   * Acceleration for cohorts that do well, and extension beyond n_max.
   * Finding: for design-optimal e-values an extension decided at n_max is useless, because their bets are
     all-or-nothing near the horizon.
   * Fix: decide at ≤ 3/4 n_max with exact conditional powers, and continue with a re-optimised P-max design.
   * A naive extension of the binomial test inflates the type I error.
6. **framework.tex (25 Nov).**
   * Point-by-point accordance analysis.
   * The framework e-value ('e-mixture') implemented with exact restricted-posterior moments and a closed-form block
     factor.
   * Exact checks of the framework's claims; suggested additions to framework.tex (README section 7).
7. **Framework primary (25 Nov).**
   * Code and README restructured around framework.tex.
   * Flexible framework e-value: extension at n_max by predictive probability.
   * Statistics that cost no computing time (FDR, decisions per trial, bias, evidence), a design-effects table, and the
     trade-off and decision figures.
   * Check scripts kept in `checks/`.

## Main findings so far (exact unless stated)

* **Validity:** every e-value design keeps type I error ≤ α per basket. This holds with borrowing, extension,
  acceleration, adversarial other baskets and drifting null rates (enumeration of all response sequences).
* **The motivation holds:** Bayesian mEXNEX calibrated under the global null reaches type I error 0.15 for null baskets
  next to active ones (10,000 trials, K = 5, n_max = 30).
* **Fixed inclusion, single cohort:** e-based matches Simon's power with Simon's n. Analysed after every patient it
  needs fewer patients under H0 and rejects at about half of Simon's n.
* **Borrowing through θ1** has bought little so far (10,000 trials, K = 5, n_max = 30).
* **Design-optimal e-values:**
  * Extension: power 0.80 → 0.82–0.85 for 1–5 more patients per cohort.
  * Acceleration: time to rejection 14–21% shorter.
* **The framework e-value is conservative at small n:** at n = 10 its type I error is 0.003–0.017 and its power about
  half that of e-based + mEXNEX. Flexible inclusion helps (blocked: 0.17 → 0.25).
* **framework.tex claims:**
  * The restriction to (p0, 1] is essential: unrestricted, P(E ≥ 20 by n = 150) = 0.745 at p = 0.02.
  * Freezing is essential: 0.058 if not frozen.
  * Monte Carlo is valid with frozen draws but needs a rule for H' = 0, which happens in 8–18% of analyses with
    1,000 draws.

## Open items

1. **Full run** on the cluster (`N_SIM=1000`, about 4–4.5 h on 8 cores); then read fig4, fig5 and
   `*_design_effects.csv`.
2. **Two-way grid model** (tumour type × biomarker group) for the framework prior: needs a 2-D basket layout and an
   MCMC, INLA or approximate engine.
3. **DRUP example** in framework.tex.
4. **Edits to framework.tex** suggested in README section 7:
   * a general betting remark;
   * Monte Carlo rules (frozen draws, H' = 0);
   * ties;
   * why (p0, 1];
   * optional continuation;
   * the orange 'True?'.
5. **Possible:**
   * the framework e-value with mEXNEX weights;
   * tuning `cp_min`, `ext_frac` and `m_speed`;
   * Simon's Table 2 (commented in `Setting.R`).

## Files delivered along the way (superseded by `basket_multi.zip`)

* `basket_exnex` (step 1);
* `basket_evalue` and `basket_simple` (step 2);
* `basket_slurm` (single-setting slurm version);
* earlier versions of `basket_multi.zip`.


---

## 2026-11-26 — Research review and repository integration

- Added an explicit supermartingale proof and clarified the conditional-null,
  per-basket multiplicity, allocation and outcome-observation assumptions in
  `framework.tex`.
- Documented that the current framework e-mixture uses a moment-matched
  scaled-Beta prior on `(p0, 1]`, not the exact restricted EXNEX posterior or
  a retained Monte Carlo mixture.
- Added ESS-min to the design-optimal wrapper, active simulation settings and
  exact sequence checks.
- Disabled the experimental `redesign = "entry"` design in active set-ups.
  The current calendar-time simulator does not represent cohort entry as an
  independent event; selecting this option now stops with an explanatory error.
- Added known-limitations, two-way EXNEX specification and validation-plan
  documents, plus a scoped Claude task prompt.
- Added GitHub Actions focused validation (R parsing and `fw_engine.R`) and a
  manually dispatched full check suite. No R checks or full simulations were
  executed as part of this review because R is unavailable in the authoring
  environment.

---

## 2026-11-26 — Lean framework code, framework-only study and two-way EXNEX (branch `feature/lean-framework-twoway-exnex`)

**Decisions** (confirmed by the researcher: D1–D4; documented defaults: D5–D9; see `docs/implementation-plan.md`):
- **D1.** New, short framework code in `R/`. The earlier code base moved unchanged to `legacy/`: same output of
  `legacy/checks/fw_engine.R` before and after the move.
- **D2.** Two-way hyperpriors match the one-way benchmark: sigma_a, sigma_b, sigma_e ~ HN(1/sqrt 3), so the total EX
  variance has the same expectation as tau² with tau ~ HN(1). Same mu prior, w = 0.5, same NEX.
- **D3.** Binary EX/NEX per basket (framework.tex eq. 9). Row-only and column-only partial exchangeability later,
  once the component weights are agreed.
- **D4.** The e-process gets the restricted posterior itself on a theta grid aligned at logit(p0) (framework.tex
  eq. 8 up to quadrature). The scaled Beta stays as a benchmark design.
- **D5–D9.**
  - Random effects without a sum-to-zero constraint.
  - No external data D0.
  - Two-way production computation by MCMC, validated against deterministic quadrature and JAGS.
  - Only smoke runs until approval.

**Code.**
- `R/eprocess.R`: validity layer.
- `R/borrow_oneway.R`: none and one-way EXNEX.
- `R/borrow_twoway.R`: two-way EXNEX.
- `R/reference_twoway.R`: references.
- `R/simulate.R`, `R/summarise.R`, `R/plots.R`.
- `run_framework_study.R`: single entry point; 3 x 3 grid, 10 scenarios, balanced and unbalanced recruitment, four
  priors.
- `tests/`: base-R runner.
- `validation/twoway_validation.R`.

**Verified** (executed on R 4.3.3):
- One-way port = legacy `posterior_exnex()`: restricted mean, second moment and P(p > p0) to < 1e-15. New 0.05 grid
  vs legacy: 3e-5.
- Exact type I error of a null basket, with all 6^6 block paths and adversarial other baskets, at alpha = 0.05:

  | Prior | Exact type I error |
  |---|---|
  | none | 0.0073 |
  | one-way EXNEX | 0.0060 / 0.0067 |
  | one-way EXNEX, scaled Beta | 0.0059 |
  | two-way EXNEX | 0.0059 / 0.0067 |

  All are ≤ alpha. The framework e-value remains conservative at n ≤ 30.
- Predictability, checked directly: outcomes that differ only inside a block leave that block's prior unchanged.
- Two-way posterior accuracy (`docs/two-way-validation.md`): the quadrature and the equivalent one-way model agree
  to 2e-4.
  - Production sampler vs references: typically 0.0004–0.0007 in the restricted mean and 1–2% in the 5/5 block
    factor for baskets with n ≥ 15.
  - Up to 0.009 and 12–15% for empty or 5-patient baskets (Monte Carlo error, no bias).
- Smoke run of the study (`N_SIM=2`): all 80 cells run (9 min on 2 cores).

**Findings.**
- Borrowing from strongly responding baskets *lowers* the exact type I error of a null basket: the prior moves away
  from p0. The hardest platform is one with response rates just above p0.
- A quadrature window around the data underestimates the all-NEX configurations under the wide mu prior, and so
  overstates P(EX). References must cover the whole prior range.

**Open.**
- Full study run (estimate: 3 CPU-hours upper bound, 25–35 min on 8 cores): **needs approval**.
- Partial exchangeability; hyperprior sensitivity.
- Entry-time events (proposal: `docs/entry-time-redesign.md`; the guard stays).
- Drift, delays and allocation scenarios.
- Moving the design-optimal comparators and flexible inclusion onto the new code.

---

## 2026-11-26 — Independent review of the simplified framework study

The entries above are preserved as the historical record. This entry qualifies the current implementation and
evidence after reviewing PR #6 at `a8a915f`.

- Confirmed that the active study is limited to the framework e-process with no borrowing, one-way EX/NEX,
  two-way EX/NEX and the scaled-Beta representation benchmark. Earlier executable code is unchanged in `legacy/`.
- Found and corrected a first-prior batching defect in `R/simulate.R`: reshaping before row replication moved
  weights between support points and could break normalization when multiple trials were simulated per worker.
  The corrected code repeats prior rows directly and checks the assembled matrix.
- Added three meaningful regressions: direct initial-factor agreement, correct initial prior means, and
  fixed-outcome agreement between batched and separate one-trial execution.
- Fixed one-trial/one-worker study chunking with `parallel::splitIndices()`.
- The correction commit `d0b8d5bb4a085bd7e84dfa7b727029ca1a604af6` passed GitHub Actions
  [run 45805989231](https://github.com/HenkvdPol/E-BBB-3/actions/runs/45805989231):
  39 R files parsed; 69 PASS, 0 FAIL, 1 skipped slow-reference group. The original reviewed-head CI had
  66 PASS, 0 FAIL, 1 SKIP. The previously reported 70/70 slow-suite was a separate author-run result.
- Renamed the platform `abs_bias` output to `mean_abs_error` to describe its calculation accurately;
  per-basket signed `post_bias` is unchanged.
- Rewrote `setup.tex` and `setup.pdf` as a maximum-three-page description of the current study. Synchronized
  the computational remark in `framework.tex`, README files and numerical/validation descriptions.
- Clarified that finite grid-factor summation is direct, while posterior fitting is approximate; the two-way
  hyperpriors match expected EX variance before discretization, not the full one-way prior law.
- Removed unsupported claims of unbiased finite MCMC and of a guaranteed three-CPU-hour upper bound.
- Independently recomputed the saved validation summaries from 1,216 rows/22 data states. The reported
  comparison maxima and Monte Carlo spreads were reproduced to rounding. These fixed-state checks are
  distinct from an end-to-end simulation study.
- R was unavailable in the local review environment. Executed R evidence was read from actual CI logs;
  the batching reproduction and saved-summary calculations used Python.
- Before production, separate outcome/fitting RNG streams and check sparse-state numerical sensitivity.
  Keep the study scope fixed; no new comparator families or event-time extensions are needed for that step.
- No pilot or full operating-characteristic simulation was run. Approval for larger runs remains required
  under the existing D9 agreement.

Full review: `docs/review-2026-11-26.md`. The next scoped task is in `CLAUDE_NEXT_STEP.md`.

---

## 2026-11-26 (afternoon) — Open-ended baskets: no maximum sample size

**Request.** Check whether a trial that potentially never stops (an infinite sample size) is still part of the
design, and add it if not.

**Finding.**
* framework.tex already allows it: Proposition 1 bounds the probability of rejecting at *any* analysis over an
  unbounded patient sequence.
* The new code did not: the simulator stopped baskets at a finite `n_max`, and the engines' tables were built only
  up to `n_max`.

**Added** (the fixed 80-cell study is unchanged; ChatGPT's fixes `d0b8d5b` and `075b954` are kept):
* `n_max = Inf` in the simulator, with a simulation horizon `n_cap` that only ends the computation. Baskets still
  open there are reported as `open`.
* Engine tables that grow on demand (`state_table()`).
* Optional anytime-valid futility.
  * E^f tests p >= p1 with the posterior restricted to [0, p1).
  * Stop at E^f >= 1/beta; P(futility | p >= p1) <= beta (framework.tex, new Proposition 2).
* The remarks 'No maximum sample size' and 'Open-ended design' in framework.tex. Proposition 1 and its proof are
  unchanged.
* `R/open_ended.R`: the exact dynamic programme, based on the telescoping of the factors for a fixed starting
  prior.
* `validation/open_ended_feasibility.R` and its results.
* `OPEN_ENDED=1` option in `run_framework_study.R`.
* `docs/open-ended-design.md`.
* A paragraph in `setup.tex`, which stays at 3 pages.

**Verified** (exact, p0 = 0.10, p1 = 0.30, alpha = 0.05, beta = 0.20, up to 3000 patients; 7 starting priors
including one-way and two-way borrowing from completed baskets):
* largest P(reject | p <= p0) = 0.023;
* largest P(futility | p >= p1) = 0.160;
* with e-value futility every basket stops, by n = 125 at the latest.

**Compared with the fixed design (n_max = 30), open-ended with e-value futility:**

| Measure | Fixed n_max = 30 | Open-ended, e-value futility |
|---|---|---|
| E[N] at p0 | 30 | 20–26 |
| Power at p1 | 0.49–0.62 | 0.90–0.95 |
| E[N] at p1 | about 23 | 27–30 |

Without futility, null baskets never stop with probability about 0.98.

**Tests.** `tests/run_tests.R --slow`: 94 PASS, 0 FAIL.

**Open.** Open-ended operating characteristics with borrowing from still-recruiting baskets need a simulation
pilot, which requires approval. ChatGPT's validation items from `CLAUDE_NEXT_STEP.md` also remain open (RNG
streams, grid and MCMC sensitivity, pilot specification).

---

## 2026-11-26 — Restructure in the researcher's code design

**Request.** One file with the functions, one with the simulation, one with the settings; everything else in a
single folder. Follow the code design of HenkvdPol/Class_Imbalance_Prediction (`Setting/setting.R`, `simulate.R`,
`additional_functions.R`).

**New layout.** At the top level only `setting.R`, `simulate.R`, `additional_functions.R`, `README.txt`, `setup.pdf`
and `Additional_files/`. The `.github/` and `.gitignore` files stay at the top level, as GitHub requires.

| Old path | New path |
|---|---|
| `R/eprocess.R`, `R/borrow_oneway.R`, `R/borrow_twoway.R`, `R/simulate.R`, `R/summarise.R`, `R/plots.R` | `additional_functions.R` (Parts 1–4) |
| `run_framework_study.R` | `setting.R` (plain settings) + `simulate.R` (`genSim()` per cell, `foreach`/`doParallel`, command-line arguments, as in Class_Imbalance_Prediction) |
| `R/reference_twoway.R`, `R/open_ended.R` | `Additional_files/validation/reference_functions.R`, `open_ended_functions.R` |
| `framework.tex/.pdf`, `setup.tex`, `docs/`, `tests/`, `validation/`, `legacy/`, `scripts/parse_all.R`, `PROJECT_HISTORY.md`, `CLAUDE_NEXT_STEP.md` | `Additional_files/…` |
| `README.md` | `README.txt` |
| — | new `Additional_files/slurm/sim.slurm` and `parameters.txt` (job array: fixed and open-ended design) |

**Code style.** Every function has a `####` banner with a title and argument comments, and one step per line.

**Unchanged computations.** All 20 outputs of a regression battery are bit-identical to the old code, including the
two-way sampler with a fixed seed: posteriors of all engines, simulated trials (fixed, open-ended, futility
variants), the exact dynamic programme, the quadrature and the summaries.

**Changed: seeds.** `simulate.R` runs every cell's trials in one process, with outcome seeds and fitting seeds from
disjoint ranges. This resolves the RNG item of the review, and results no longer depend on the number of cores.

**Tests.** `Additional_files/tests/run_tests.R --slow`: all pass (see the commit message for counts). Smoke run of
`simulate.R`, both horizons, with 2 trials per cell.

---

## 2026-11-26 — Aligned with eBBB (T. Jacobs): priors, stopping rule, hyperparameters, grid

**Reference.** The eBBB code (`tijn-jacobs/eBBB`, `code/`), received as a zip file. It was read only and run
locally for comparison; it is not copied into this repository, and the eBBB repository was not changed.

**Researcher's decisions.**

| Item | Decision |
|---|---|
| Priors | Adopt eBBB's set (no borrowing, power equal and column, conjugate EX/NEX, similarity, oracle); our two-way EX/NEX replaces its Stan fit |
| Stopping rule, fixed design | Efficacy or `n_max`, as in eBBB; no futility stop |
| Open-ended design | Kept as an option (e-value futility) |
| Two-way hyperparameters | As in eBBB: `mu ~ N(logit p0, 2^2)`, `sigma_a, sigma_b ~ HN(1)`, `sigma_eps ~ HN(0.5)`, NEX `N(logit p0, 2^2)`, `p_ex = 0.5` |
| Grid | 4 tumour types x 3 biomarker groups |
| Kept from E-BBB-3 | Calendar-time recruitment, global analyses every 5 time units, `p0 = 0.10`, `p1 = 0.30`, `n_max = 30`, our scenarios (rebuilt for 4 x 3, with eBBB's four added) |

**Code.**
* `additional_functions.R`, new functions:
  * `beta_cells()`: a Beta prior on the theta grid, with the tail mass in the end cells;
  * `jsd_beta()`;
  * `add_points()`: exact oracle points;
  * `engine_ebbb()`: the five eBBB priors.
* `additional_functions.R`, changed functions:
  * `twoway_prior()`: separate SD scales and a general NEX prior. The defaults give bit-identical posteriors.
  * `hn_grid()`: reaches 4 x the scale.
  * `make_design()`: the fixed horizon has `futility = "none"`.
  * `make_engine(model, layout, p_true)`: the seven study models; the earlier models remain available.
  * Basket names are `T<j>-B<l>`.
* `setting.R`: J = 4, L = 3, `Models`, the eBBB prior settings, `twoway_hyper`, recruitment designs and 11 scenarios
  on 4 x 3. The study has 154 cells.
* `simulate.R`: passes the true rates to `make_engine()` for the oracle.

**Validation.**
* **eBBB priors.** Block factors match eBBB's closed forms within 2.3e-4 (relative); the EX weights and the oracle
  are exact (`validation/ebbb_compare.R`).
* **Two-way with the eBBB hyperparameters.** On 4 x 3 it agrees with JAGS within the Monte Carlo error of the
  production sampler (`validation/twoway_ebbb_hyper.R`).
* Details: `docs/ebbb-alignment.md` and the addendum to `docs/two-way-validation.md`.
* **New tests.** `tests/test_ebbb.R` has 40 tests, including the exact type I error of every eBBB prior.

**Docs.** Updated: `setup.tex`/`setup.pdf` (sections 3–4, still three pages), `README.txt`,
`docs/known-limitations.md` (item 12: differences that remain), `docs/open-ended-design.md`.

---

## 2026-11-26 — Timing pilot (approved: 20 trials per cell)

* **Run.** `validation/timing_pilot.R` covered 84 cells: all models, both recruitment designs, 3 scenarios and both
  horizons, with R = 20. It also calibrated the two-way fit time.
* **Two-way fit cost.** About 0.042 s per data state plus 0.5–1.2 s per fit.
* **Prediction at R = 1000.** 4.4 CPU hours for the fixed design and 5.8 for the open design. The two-way cells take
  almost all of this, and the slowest cell is about 0.3 h. On 8 cores (`sim.slurm`) this is about 0.6–0.7 h of wall
  time per horizon; 2 x is a safe upper bound.
* **Precision.** At R = 1000 the Monte Carlo SE is 0.0069 at r = 0.05 and at most 0.016.
* **Not interpreted.** The pilot's rejection rates are not used. Details: `docs/timing-pilot.md`.

---

## 2026-11-30 — Results stored as one data frame, create_plots.R, figures per scenario, first deck

**Researcher's run.** The open-ended design, R = 2000, start seed 2026, on the cluster: 154 cells and about 20 CPU
hours. The slowest cell took 72 min. This is within 2 x the pilot prediction.

**Storage.**
* `simulate.R` saves every cell in `Result/<horizon>/cells/`.
* At the end it combines all cells into one data frame `Results`, saved as `Result/<horizon>/results.Rdata`: one row
  per trial and basket, text columns as factors. For R = 2000 this is 3.5 million rows, about 90 MB on disk.
* New in `setting.R`: `keep_cell_files` (TRUE keeps the separate cell files).
* New functions: `combine_results()` and `summarise_trials()`, one row per trial.

**Figures.**
* `create_plots.R` is new and holds the figures that used to be in Part 4 of `additional_functions.R`. Run it as
  `Rscript create_plots.R <horizon>`. It also reads older runs whose cell files are directly in `Result/<horizon>/`.
* Output folder: `Result/<horizon>/Figures/`.
* Per scenario and recruitment design there are two figures:
  * a **type I error figure** for the null baskets;
  * a **power figure** for the active baskets.
* Each of these has two parts:
  * box plots of the final e-value per basket and method, with the threshold E = 20 and the % rejected per box;
  * a table of the number of false rejections (or missed active baskets) per trial: 0, 1, 2, 3+, at least 1
    (FWER) and the mean.
* Per recruitment design there is one **trade-off figure**: power against total sample size, with the spread over
  trials.
* That gives 42 figures (.png and .pdf) per design. There is no power figure for the global null and no type I
  figure for "all active".
* The figures show the methods by what they borrow from ("Power prior: biomarker group" and so on);
  `docs/borrowing-methods.md` explains them.
* `sim.slurm` now makes the figures after the run.

**Bug fixed.**
* **Cause.** In "additive tumour + biomarker", basket (1,1) has p = p0, but plogis(qlogis(p0)) = p0 + 1.4e-17, so
  the basket was marked active.
* **Effect on the researcher's run.**
  * The basket counted towards power instead of type I error. The summaries in the run's `platform.csv` and
    `baskets.csv` are wrong for that scenario.
  * The trials themselves are unaffected: the e-value does not use the label.
  * Exception: the oracle bet on p0 for that basket instead of on p1, so it could not reject it.
* **Fix.**
  * The scenario is rounded, and the null flag and the oracle use a 1e-12 tolerance.
  * `create_plots.R` recomputes the null flag, so the figures of the existing run are right.

**Results of the open-ended run** (corrected; details in the deck):
* Per-basket type I error is at most 3.7% (all methods).
* FWER in the global null is 10–23%.
* Borrowing gains +0.7 to +2.7 points of power over no borrowing, at +2% to +15% in total sample size.
* The oracle needs 4% (balanced) and 13% (unbalanced) fewer patients.
* Two-way EX/NEX has the highest power of the six methods in 8 of 10 scenarios (balanced) and the lowest FWER in
  the balanced design.

**Other.**
* `Additional_files/presentation/E-BBB-3_simulation_results_2026-11-30.pptx`: a short deck with background, the
  methods, scenarios, set-up and results.
* Tests: `tests/test_results.R` (8 tests). The full suite is 142 PASS.

---

## 2026-11-30 (later) — Back to the previous figures, plus a table of means and SE intervals

**Researcher's verdict.** The per-scenario figures with box plots and tables were too cumbersome.

**What `create_plots.R` makes now**, per recruitment design:
* **The previous figures:**
  * `Figures/fig_baskets_<recruitment>`: rejection rate per basket, mean ± 2 SE, every scenario, with null
    baskets as open symbols;
  * `Figures/fig_tradeoff_<recruitment>`: mean power against expected total sample size.
  * Both now use the clearer method names and the corrected null flag of the additive scenario.
* **New table:** `Tables/table_<recruitment>.csv` and `.tex` (a booktabs longtable). Per scenario and model it gives
  the type I error per null basket, FWER, power and total sample size, each as mean [mean − 2 SE, mean + 2 SE]
  over the trials. `z_se` in `create_plots.R` sets the width of the interval.

**Removed:** the box-plot figures. The combined `results.Rdata`, `summarise_trials()` and the `Figures/` folder stay.

**Tests:** `test_results.R` has 10 tests.

---

## 2026-11-30 (evening) — Frequentist and Bayesian comparators

**Researcher's request.** Compare the e-value methods with:
* a frequentist method that looks at each cohort at exactly 30 patients;
* the Bayesian no-borrowing and EXNEX methods, as compared in Zhou and Ji (2021, RoBoT, *Biostatistics* 22:897–912,
  PMID 32061093).

Also: state the type of every method clearly, and make it easy to remove methods.

**Added methods** (`Models` in `setting.R`, section B). None of them is an e-value method. Each basket is analysed
once at `n_fixed = 30` patients, using the same patients as the e-value methods (the first 30 from the same seed):
* `frequentist: binomial test`: one-sided exact binomial test at α. It rejects from 7 of 30 responses; the exact
  size is 2.6%.
* `Bayesian: no borrowing`: Beta(1, 1) prior; reject when P(p > p0 | data) > γ.
* `Bayesian: EXNEX`: one-way EXNEX (Neuenschwander et al. 2016), computed exactly by `engine_oneway()`:
  * μ ~ N(logit p0, 10²), τ ~ HN(1);
  * NEX N(logit 0.2, 1/0.2 + 1/0.8), P(EX) = 0.5;
  * reject when P(p > p0 | data) > γ.

**Threshold γ** (`bayes_threshold = 'calibrate'`).
* Calibrated under the global null to a type I error per basket of at most α, per recruitment design, before the
  simulation. It is written to `thresholds.csv`.
* No borrowing is calibrated exactly: γ = 0.9694, the same decisions as the binomial test.
* EXNEX uses 10,000 simulated trials: γ ≈ 0.886 (12 baskets) and 0.887 (11 baskets) in the smoke run.
* Alternative: a fixed number, e.g. 0.95.

**Code.**
* `additional_functions.R`: `comparator_type()`, `binomial_critical()`, `bayes_summaries()`,
  `calibrate_threshold()`, `calibrate_beta()`, `simulate_comparator()`, `make_comparator()`.
* `simulate.R`: calibrates the thresholds and runs the comparator cells.
* `create_plots.R`:
  * every label starts with "E-value |", "Frequentist |" or "Bayesian |";
  * the symbol shape shows the type;
  * the figure subtitle states how the comparators decide and their γ;
  * the table has a `type` column;
  * `models_to_plot` selects methods.
* The study now has 220 cells (2 × 11 × 10). The comparators appear in both the fixed and the open-ended run.

**Docs.** `docs/borrowing-methods.md` has a new section B and a section on leaving methods out. README and
`setup.tex`/`setup.pdf` are updated; the set-up is still 3 pages.

**Tests.** `tests/test_comparators.R` has 15 tests:
* the critical value;
* calibrated no-borrowing Bayes equals the binomial test;
* the comparators see the same patients as the e-value methods;
* the EXNEX posterior and decisions;
* the calibration;
* every comparator runs on the unbalanced layout.

---

## 2026-11-30 (review follow-up) - Isolated runs, compact storage and reporting corrections

* New runs use `Result/<horizon>/<run_id>/`. An automatically generated ID is unique;
  an explicit ID must not already exist. Existing outputs, including failed-run folders,
  are never overwritten. Only a completed run becomes the default for plotting.
* One compressed `results.Rdata` holds the trial/basket rows. `run.rds` stores evaluated
  settings, thresholds, R, seed and code SHA/hashes once. Cell files are checkpoints and
  are removed after successful consolidation by default (`keep_cell_files = FALSE`);
  TRUE retains them. Summary CSVs and figures remain available per run.
* CLI: `simulate.R horizon R seed use_cluster [run_id]`; `create_plots.R horizon [run_id]`
  selects a named or the latest completed run using its saved settings. Literal `legacy`
  selects the old combined layout; `create_plots.R horizon R seed` selects old cells.
  Legacy result data remain untouched and require their matching historical settings.
* Corrected reporting covers Bayesian no-borrowing decision times, open-design captions
  and the oracle's role as a truth-informed benchmark rather than a power upper bound.
  Comparator priors and thresholds are unchanged. EXNEX is empirically calibrated under
  the global null; this does not resolve possible type I error inflation in mixed scenarios.
* README and the CURRENT section of `CLAUDE_NEXT_STEP.md` describe the new workflow and
  verification checklist. Earlier entries are retained as history. The historical setup
  and presentation are not regenerated in this small change and need a later refresh.
* This entry records the implementation scope; executed checks are reported with the
  change, not inferred from the checklist. No new full simulation is claimed here.

---

## 2026-11-30 — Run storage (PR #14) verified and merged

* **Verification.** Claude ran the six-point checklist in `CLAUDE_NEXT_STEP.md` on tiny disposable runs:
  * separate run folders, with no overwriting;
  * plotting uses the run's saved settings;
  * a failed run leaves the latest completed run as the default;
  * equal decisions and times for the binomial test and Bayesian no borrowing, and the joint time for EXNEX;
  * open-ended captions;
  * legacy selection without side effects.
* **Tests.** 199 PASS with `--slow`.
* **Fix.** `sim.slurm` now turns on `set -u` only after the modules are loaded.
* **Not changed.** The production results, the deck and `setup.pdf` are not regenerated; the set-up's storage
  section still needs a refresh.

---

## 2026-12-01 — LaTeX (Beamer) version of the presentation

**`Additional_files/presentation/presentation.tex`** (and `presentation.pdf`): the 11 slides of the 30 November
deck, with the same text and numbers.
* The charts are pgfplots and the tables are LaTeX tables, with their numbers in the `.tex` file, so they can be
  edited directly.
* The speaker notes are `\note{}`.

**Figures** (in `figures/`), sized for the slides and made by scripts:
* `make_scenarios.R` makes the scenario grids.
* `make_tradeoff_slide.R <results.Rdata> [recruitment]` makes power against sample size, using the corrected null
  classification.

**One change to the content.** The next-steps slide now says the comparators are in the code and the 220-cell study
still has to run. The deck said they were still to be added.

**Checks.** The file compiles with pdflatex without errors, and every page was checked visually.

**Earlier finding the same day.** The run-time check found no regression (see the conversation):
* the current code gives the same results in the same time as the 27 November version;
* the calibration takes about 3 min, each EXNEX comparator cell about 18 s, and the summaries about 1 min;
* the cluster runs each cell 3–4 times slower than the test machine.

---

## 2026-12-01 — Cluster runs hung at "id = 8": fork and OpenMP BLAS deadlock

**Symptom.** Both array tasks (R = 1000) ran for more than 5 times the expected time. The last log line was
`id = 8`: the 8 workers had started cells 1–8, the fast "no borrowing" cells (20–40 s each in the 27 November
run), and none of them finished.

**Cause.** Since the comparators were added (PR #13), `simulate.R` calibrates the EXNEX threshold in the main
process before it forks the workers.
* The calibration does large matrix products. With the OpenBLAS of the cluster's EasyBuild R module, which uses
  OpenMP threads, these start a team of OpenMP threads in the main process.
* GNU OpenMP is not fork-safe. A forked worker that does its own large matrix product (every cell does, e.g.
  `pr %*% grid$p`) waits for threads that do not exist in the child. It waits for ever, spinning at about 100%
  CPU, so it looks like an infinite loop.
* The 27 November run had no calibration before the fork, so it did not hang. Smoke runs (R = 2) do not hang
  either, because their matrices are too small for BLAS threads.

**Reproduced** in the sandbox with Ubuntu's OpenMP OpenBLAS:
* the current order (calibration, then forked cells 1–2 at R = 1000) hung and was stopped after 300 s;
* the old order finished in 5.7 s;
* the current order with `OMP_NUM_THREADS=1` finished in 5.2 s, with the same results.

**Fix.**
* `sim.slurm` exports `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` before R starts. This gives
  one BLAS thread per worker. It probably also explains part of the 3–4 times slower cells on the cluster: up to
  8 BLAS threads per worker on 8 cores.
* `simulate.R` calibrates through the new `make_comparators(..., separate_process = use_cluster)`, which runs
  in a forked child. The main process never uses BLAS before forking, so it is safe even without the export.
* The thresholds and posteriors are identical either way (unit test in `test_comparators.R`). The full
  220-cell grid at R = 2 with `use_cluster = TRUE` gives identical results with the old and new code.
* `simulate.R` logs the BLAS and `OMP_NUM_THREADS`, and notes when the latter is not 1.

**Test.** `Additional_files/tests/fork_safety.R` runs `simulate.R` with forked workers under an OpenMP OpenBLAS
(`LD_PRELOAD`), without `OMP_NUM_THREADS`, and includes a positive control that must hang.
* It failed on the old code: the log stopped at `id = 1`, `id = 2`, and the run was stopped after 300 s.
* It passes on the new code in 36 s.
* It now runs in CI.

---

## 2026-12-01 — Audit of the framework, code and results

The researcher asked whether we are still doing what we want to do. The audit uses examples that can be checked by
hand, exact calculations, extreme cases and negative controls. Report: `Additional_files/docs/audit-2026-12-01.md`;
checks: `Additional_files/validation/audit_checks.R`.

**Main results.**
* **Validity holds.** Every e-value prior keeps type I ≤ α exactly, also next to neighbours that always or never
  respond, and for an adversarial plug-in bet. The largest value was 0.017.
* **Negative controls fail as they should:**
  * a prior chosen after its block: 11%;
  * a prior not restricted to p > p0: 74% at p = 0.02;
  * a posterior rule at every look: 18–29%.
* **The pipeline is correct.** The exact values agree with the researcher's R = 2000 open run in 48 comparisons
  (largest |z| 2.3), and the FWER computed by hand matches the deck.

**Bug fixed.** With the oracle at a true rate of exactly 1 or 0, 0 · log 0 gave NaN and the basket was silently
"open". No study scenario is affected.
* Fix: `log_factor()` uses 0 log 0 = 0.
* `simulate_trials()` now stops on NaN e-values.
* There are three new tests in `test_ebbb.R`.

**For decision:**
* proposed text for `framework.tex` (not edited);
* the fixed design's low power against the binomial test (64% against 84% at p1);
* two-way against no borrowing also differs in its base prior;
* the EXNEX comparator reaches 18% type I in a mixed scenario;
* fixed-weight power priors can leave active baskets unresolved in the open design.

**Docs.** `known-limitations.md` and `open-ended-design.md` are updated. The full audit runs in the manual CI job.

---

## 2026-12-07 — Platform definition, method computation, Simon comparator, futility, reporting

The researcher asked for nine changes. Reports: `docs/platform-definition.md` and
`docs/method-computation-2026-12-07.md`. Checks: `validation/platform_definition_checks.R` (48 PASS, 0 FAIL,
3 INFO) and `validation/method_computation_checks.R`; tests `tests/test_platform.R` (26 PASS).

**Platform definition.** The researcher's definition (basket, umbrella, platform) is Definition 1 in
`framework.tex`, with a remark that adding, expanding and closing cohorts leaves the per-cohort guarantee intact.
The test is still one hypothesis per basket.
* **Mapping:** rows = cancer types; columns = biomarker groups, each with its own targeted therapy. So a column is a
  basket trial, a row an umbrella trial.
* **In `setting.R`:**
  * therapy 3 opens at `t_add = 20` in both recruitment designs;
  * analyses every time unit (`look_every = 1`);
  * e-value futility in the fixed design (`futility_rule = 'evalue'`; `'none'` is eBBB's rule).
* The definition was checked part by part, including exact type I ≤ α for an added null arm next to extreme
  neighbours for every borrowing model (0.003–0.018).

**Is EX/NEX simplified? Yes.** `EX/NEX` is eBBB's conjugate EX/NEX: a closed-form mixture of two Betas, with no
hierarchical model. Against the hierarchical EXNEX, P(p > p0 | data) differs by up to 0.47. Added `EXNEX`: the
hierarchical EXNEX of Neuenschwander et al. (2016) per therapy, by quadrature over (μ, τ) at every analysis.
* It agrees with JAGS, and with JAGS refitted at every analysis (24/24 same decisions).
* Two-way EX/NEX does run MCMC at every analysis for every distinct data state: 8.0 M iterations per balanced cell
  at R = 60. It is fast because the sampler is vectorised and Rao–Blackwellised. Against JAGS at every analysis:
  23/24 same decisions (one at the threshold).
* Nothing is skipped: fits = analyses for all methods.

**Simon two-stage comparator.** `frequentist: Simon two-stage`: the optimal design 1/10, 5/29 (equal to Simon 1989)
in every cohort, decided only at the analyses at which the cohort has 10 and 29 patients.

**Reporting.** The main results are the type I error, the type II error and power, and the sample size per cohort.
* New: `fig_main` (type I | power | n per null and active cohort) and `fig_samplesize` (per basket).
* The table now has type I, type II, power and n per null and active cohort.
* The FWER is computed (`statistics_<rec>.csv`, `platform.csv`) but not shown.

**Exact one-cohort results** (no borrowing, an analysis after every patient):
* futility halves E[n | p0] from 29.5 to 15.2 (Simon: 15.0), and power falls from 66.1% to 64.7%;
* Simon has 80.5% power;
* the open-ended e-value has 87.4% power with E[n | p1] 21.6 (Simon: 26.2).

**Run time.** At `look_every = 1` (264 cells per horizon, R = 2000), estimated on 8 cores: the fixed design about
40 CPU hours, 5.9 h (two-way 33 h); the open design about 51 CPU hours, 7.3 h. At R = 1000 about half.

**Open:**
* the μ prior of EXNEX (the grid truncation changes P(p > p0) by up to 0.05);
* whether `Bayesian: EXNEX` should borrow per therapy;
* run the study.

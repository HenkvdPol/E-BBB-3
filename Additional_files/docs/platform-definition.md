# Platform calendar, primary decisions and expansion

This document describes the implemented simulation policy. The mathematical guarantee remains the per-cohort guarantee in `Additional_files/framework.tex`. The calendar and expansion checks are implementation checks; they do not establish clinical suitability or new operating-characteristic estimates.

## Terminology and scope

A **cohort** is one cancer type × biomarker × matched therapy combination, a grid cell `(row, col)`. It has its own efficacy hypothesis and its own primary stopping decision. A **basket group** is a whole therapy/biomarker column, containing that therapy's cohorts across cancer types. A row is the corresponding umbrella structure across therapies for one cancer type. “Arm” is avoided as an event identifier because it can refer to either scope.

The legacy results column `basket`, for example `T2-B3`, identifies an individual cohort. In the scheduling helper `platform_event(time, action, basket, cohort)`, `basket` instead takes the integer **therapy column**, and optional `cohort` takes its cancer-type row. The stored event columns are `time`, `action`, `col`, and `row`, with `row = NA` denoting the whole group. These scopes must not be interchanged.

The roster is declared before simulation, including future cohorts and their row/column model levels. Calendar additions activate those existing entries. Creating previously unknown levels at runtime, reopening a closed cohort, and choosing a new therapy in response to results are not implemented. Shared biological targeting motivates the borrowing models; the simulation itself does not establish that therapies or cancer populations are clinically exchangeable.

## All four calendar operations

The active example in `setting.R` includes every supported operation:

| Operation | Event | Meaning |
|---|---|---|
| Open a basket group | `platform_event(20, "open", basket = 3)` | Therapy 3 becomes available to its included cancer cohorts. |
| Open an individual cohort | `platform_event(25, "open", basket = 3, cohort = 2)` | Cohort `(2,3)` starts later than the other cohorts of therapy 3. |
| Close a basket group | `platform_event(60, "close", basket = 2)` | Recruitment in every included cohort of therapy 2 ends by time 60. |
| Close an individual cohort | `platform_event(40, "close", basket = 1, cohort = 4)` | Recruitment in `(4,1)` ends by time 40; the other therapy-1 cohorts retain their own windows. |

Events are options in the simulation design, not mandatory features of the mathematical framework. The baseline `Recruitment$entry` and all applicable opening events combine by their **maximum**. Baseline `close_time` and all applicable closing events combine by their **minimum**. Thus a group opening cannot undo a later individual opening, and an individual event cannot extend its group's closure. Every effective close must be strictly after entry. Duplicate actions for one target and attempts to reopen a cohort are rejected.

Recruitment is deterministic within a window. With entry `e` and rate `r`, testing patients arrive at `e + i/r`, for positive patient indices `i`, up to the testing quota. A patient arriving exactly at the closing boundary is included; later patients are excluded. Accrued outcomes are analysed at the next scheduled analysis, which can occur after physical recruitment closure. `time` and `time_close` therefore need not coincide. No patient is backfilled because an analysis occurred later than a physical arrival or a scheduled closure.

A cohort pauses when its required stage or fixed sample quota is already accrued and the next analysis has not yet occurred. In Simon's design, stage 2 starts its recruitment clock at the stage-1 decision; it does not accrue retrospectively while stage 1 is awaiting analysis. If a scheduled closure prevents a comparator's full required sample from being obtained, its administrative nonrejection is recorded separately from futility.

## Expansion means recruitment after rejection

The user-defined expansion event is **continuing recruitment after that cohort first rejects its efficacy null**. Merely recruiting beyond Simon's first-stage size, or updating a borrowing prior, is not expansion.

The current study setting is:

```r
Platform$expansion <- list(
  enabled = TRUE,
  additional_n = 20L,
  rate_multiplier = 2,
  borrow = TRUE
)
```

Twenty additional patients and twice the baseline recruitment rate are explicit, editable simulation choices. They are not a clinical recommendation or a power calculation. Direct design objects passed to `complete_design()` default to `enabled = FALSE`; the study opts in through `setting.R`. Set `enabled = FALSE` to remove expansion, or change the quota, multiplier and borrowing switch before running the simulation.

At the first efficacy analysis the original hypothesis rejection is retained. The simulator freezes its primary decision time, primary sample and response counts, efficacy and futility e-processes, and decision-time posterior summaries. An enabled expansion phase starts a fresh recruitment clock **at that analysis time**. It accrues up to `additional_n` extra patients at `rate_multiplier × baseline rate`. Recruitment ends when the extra quota is reached or at the earlier scheduled closing boundary. The exact quota-arrival time is recorded even if it falls between analyses. Expansion continues when every original hypothesis has already concluded; primary-test completion alone does not end recruitment.

The original futility process is frozen after efficacy and cannot reverse rejection or stop the expansion phase. During the undecided primary phase it still tests the separate hypothesis `p >= p1` and stops for futility at `Ef >= 1/beta`. The current expansion stopping rule is quota or scheduled closure. A new conditional-power rule, a new hypothesis after rejection, or an expansion-specific futility analysis would require an additional design choice; none is silently introduced here.

A scheduled deadline can coincide with, or precede the scheduled analysis that detects, efficacy. In that case the primary rejection can be retained while no expansion patient is actually recruited. Accordingly `expansion_triggered` can be true while `expanded` is false.

## Borrowing after expansion and before new cohorts' first blocks

For every undecided cohort, a block's betting weights are nonnegative, normalized and restricted to the appropriate side of the testing threshold. They are frozen before the block outcomes are observed. Outcomes accrued in the current interval update the factors using the previously frozen weights; posterior fits then prepare weights for later intervals.

With `borrow = TRUE`, already observed expansion outcomes can enter those subsequent fits for other undecided cohorts. They cannot change another cohort's prior for the interval in which the expansion outcomes themselves arrive. With `borrow = FALSE`, each efficacy-rejected donor's fitting counts stay fixed at its primary decision; its expansion data remain in its total recruitment/response outputs but are excluded from later borrowing fits.

A delayed cohort's first factor uses the prior from the preceding scheduled analysis, or the initial prior if no analysis has yet occurred. No outcome from its first block may enter that block's prior. The initial prior for an unopened cohort can depend on previously observed platform information and independent fitting randomness; it may not depend on future simulated outcomes.

The per-cohort efficacy bound remains `P(ever reject H0) <= alpha` under the conditional null in `framework.tex`, and the erroneous-futility bound remains `P(futility | conditional p >= p1) <= beta`. Retaining a prior efficacy decision does not consume another alpha allocation. Expansion can change other cohorts' subsequent borrowing, power and sample sizes, so their operating characteristics require simulation of the complete policy. These bounds are not a platform-wide FWER or FDR guarantee, and beta does not bound total nonrejection at a finite testing or administrative cap.

## Methods and comparators

The eight e-value methods differ in their predictable betting priors: no borrowing, equal and column power priors, conjugate EX/NEX, one-way hierarchical EXNEX, similarity, two-way EX/NEX and the truth-informed oracle. The oracle is a benchmark, not a finite-sample upper bound on power. Conjugate EX/NEX and hierarchical EXNEX are different models.

The exact binomial and Bayesian no-borrowing comparators require their full fixed testing quota. Simon's comparator requires its own first and second stage quotas, and pauses between stages when needed. The pooled Bayesian EXNEX comparator retains a common final look for quota-eligible cohorts; administratively incomplete cohorts receive nonrejection at their own closing look using the data available then. The same enabled expansion policy applies after any comparator's efficacy rejection.

For Bayesian EXNEX, calibration uses the actual predecision counts implied by the windows. Where scheduled windows create unequal final counts, its common threshold is the maximum of the per-eligible-cohort empirical global-null thresholds. This is a finite calibration-sample construction, not a theorem guaranteeing population type I control or control in mixed scenarios. Expansion starts after this comparator's common efficacy analysis and is not included in its predecision calibration.

## Output fields and estimands

| Quantity | Field | Interpretation |
|---|---|---|
| Original decision | `reject`, `stopped`, `open`, `decision_reason` | Efficacy rejection; primary futility; unresolved computational cap; explicit primary reason. Scheduled administrative closure is not futility. |
| Primary analysis | `time`, `n_decision`, `y_decision` | First primary decision's analysis time and the data used then. |
| Recruitment closure | `time_close`, `closed_scheduled`, `closure_reason` | Exact scheduled or expansion-quota closure, otherwise the primary decision look. |
| Expansion | `expansion_triggered`, `n_expansion`, `expanded` | Policy triggered; number actually recruited after efficacy; `expanded = (n_expansion > 0)`. |
| Total recruitment | `n`, `y` | All accrued patients and responses, including expansion. `n = n_decision + n_expansion`. |
| Original inference | `logE`, `logEf`, posterior summaries | Frozen at the primary decision, not recomputed to describe the larger final total. |

Report error and power from the first primary decision, and report primary, expansion and total sample size separately. Also report the probability of actual expansion, the probability of a triggered but unfilled expansion, futility, scheduled closure and unresolved computational caps. Cohort decisions and final closure times answer different questions. A pooled average over null cohorts and the largest cohort-specific error are distinct estimands; neither is a platform multiplicity guarantee.

Within a platform, borrowing couples cohort outcomes. Monte Carlo summaries should therefore aggregate within each trial before estimating uncertainty across independently generated trials. Shared stochastic fits at identical data states can also couple trial replicates; variability across independently seeded fitting batches remains a separate numerical-policy uncertainty question.

## Checks against the platform definition

| Part | Operational content | Relevant check |
|---|---|---|
| D1–D2 | Basket columns, umbrella rows, unique testing cohorts | Roster validation and grid checks. These establish model structure, not biological exchangeability. |
| D3–D4 | Scheduled analyses and concurrent therapies | Trace timing and recruitment-window checks. |
| D5 | Add a group or one predeclared cohort | Literal arrival-time enumeration for both opening scopes; first-block predictability test. |
| D6 | Modify recruitment after observed efficacy | Deterministic accelerated expansion with a fresh clock and an exact additional quota. A changing prior alone is not this modification. |
| D7 | Stop recruitment locally or by a group deadline | Both closing scopes, boundary arrivals, no postclosure recruitment, and separate primary/closure reasons. |
| D8 | Expand successful cohorts and stop primary futility | Adverse expansion outcomes retain rejection; expansion continues after all primary decisions; no `n > 10` proxy. |
| D9 | Preserve one primary hypothesis per cohort | Frozen-factor checks and the unchanged supermartingale argument. Small numerical checks do not replace the proof. |
| S | Comparators respect their sampling plan | Exact stage sizes, recruitment pauses, incomplete-sample nonrejection, and shared outcome prefixes. |

Run the focused calendar regressions and the standalone sanity script from the repository root:

```sh
Rscript Additional_files/tests/run_tests.R calendar_platform
Rscript Additional_files/tests/run_tests.R
Rscript Additional_files/validation/platform_schedule_checks.R --quick
Rscript Additional_files/validation/platform_schedule_checks.R
Rscript Additional_files/validation/platform_definition_checks.R --quick
```

`platform_schedule_checks.R` repeats the independent deterministic fixtures and runs the active calendar with each method in both recruitment designs, using common generated outcome streams. Its Bayesian EXNEX sanity path uses a stated fixed threshold to avoid conflating operational checking with calibration. `--quick` omits the two-way MCMC method. The complete script is a small integration check, not the full production simulation. `validate_simulation_design()` checks the complete requested design before calibration/sampling and reports intentional closures before required quotas as diagnostics.

### Observed execution evidence

The first implementation commit, [`85306636fa9d9dbf4952a343508e6b553ce973dc`](https://github.com/HenkvdPol/E-BBB-3/commit/85306636fa9d9dbf4952a343508e6b553ce973dc), passed the focused workflow in [GitHub Actions run 48035923431](https://github.com/HenkvdPol/E-BBB-3/actions/runs/48035923431), using R 4.4.2 on Ubuntu. The observed log records:

- **59 R files parsed** successfully.
- **Unit/regression suite: 342 PASS, 0 FAIL, 1 SKIP.** The sole skip was the slow 3 × 1 equivalent one-way/JAGS comparison in `test_twoway.R`, enabled by `--slow`.
- **Integrated schedule checks: 248 PASS, 0 FAIL, 0 SKIP, 27 INFO.** This exercised all 12 methods in both recruitment patterns, including the production two-way MCMC path. The calendar-platform file itself contributed 44 passing deterministic checks to the unit suite.
- **Legacy framework engine and fork-safety steps passed.** The fork checks included a positive control reproducing the threaded-BLAS hang and successful simulation using the protected implementation.

Both-horizon preflight completed. Of the 276 method/cohort rows in each horizon, the fixed-horizon report had 264 ordinary `PASS`, 11 `ADMIN_BEFORE_INITIAL_QUOTA`, and 1 `ADMIN_BEFORE_FINAL_QUOTA`; the open-horizon report had 192, 83 and 1 respectively. The administrative labels describe intentional closing windows that prevent a required quota; they are diagnostics, not failed design checks.

These observations are pinned to that commit and run. The separate `platform_definition_checks.R --quick` workflow gate and downloadable run-specific evidence were added afterward, so that first run does **not** establish execution of the new definition gate. The updated workflow removes historical outputs before testing and uploads its newly generated result CSVs and R environment under `r-validation-<checkout SHA>`; use the matching later run when reviewing subsequent changes. The optional slow/full workflow and full production simulation have not been established by the evidence above.

Historical CSVs in `validation/results/` retain their original scope unless regenerated by an observed run of the updated code. In particular, the old D6 prior-change check and D8 `n > Simon$n1` check did not establish post-rejection expansion and have been replaced.

## Numerical and validation limitations carried forward

The previous no-borrowing exact operating-characteristic table describes a simpler policy with expansion disabled and without these administrative windows. It remains a useful mathematical benchmark; its sample sizes are primary-test sample sizes and are not new expanded-policy totals.

The historical JAGS replay had terminal efficacy-label agreement in 24/24 EXNEX cohorts and 23/24 two-way cohorts, but first efficacy/futility action **and time** agreement in only 22/24 and 21/24. Production-stopped histories cannot reveal a counterfactual JAGS policy's later action. These discrepancies remain relevant; the calendar update does not resolve them. See `method-computation-2026-12-07.md` for the corrected scope.

One-way quadrature approximates a model with finite mu, tau and response grids. It is not the untruncated continuous EXNEX posterior; matching JAGS requires matching those priors and bounds, and grid/truncation sensitivity can change decisions. Two-way fits add Monte Carlo approximation. Normalized predictable finite mixtures retain their e-value validity under the stated conditional null; that fact does not prove numerical equivalence or power equivalence. The extended-count Beta grid-cell calculation now uses log probabilities to reduce tail underflow, with a dedicated numerical regression.

Data-dependent opening, new model levels, reopening, response-adaptive patient allocation, delayed-outcome mechanisms, shared recruitment-resource constraints, and additional platform multiplicity rules remain separate extensions. They are not inferred from the current calendar options.

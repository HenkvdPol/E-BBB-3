# Independent validation prompt for Claude

Copy the prompt below into an independent review session with [HenkvdPol/E-BBB-3](https://github.com/HenkvdPol/E-BBB-3), [PR 18](https://github.com/HenkvdPol/E-BBB-3/pull/18), branch `platform/2026-12-07`. This file prepares the request; it does not send anything to an external service. Record the actual checkout SHA and R/package environment used. Compare the implementation with the previously reviewed commit `de5021ec8a74d0950597e50e2f8a1a3c668ab54d`; do not assume that a branch name identifies an immutable revision.

The reviewer should obtain the matching GitHub Actions run and its `r-validation-<checkout SHA>` artifact. The artifact records both the checked-out SHA and the pull-request head SHA, because a pull-request job can test a synthetic merge commit. Read `r-validation-session.txt`, `test_results.csv`, `platform_schedule_checks.csv`, and, when its step ran, `platform_definition_checks.csv`. A missing output means that step did not produce evidence; a historical CSV committed in the repository is not a substitute. The optional slow/full workflow and production simulation have separate execution statuses.

---

Review repository **https://github.com/HenkvdPol/E-BBB-3**, **PR 18**, branch **`platform/2026-12-07`**, as an independent statistical and software reviewer. Record the exact SHA you check out and compare it with prior reviewed head **`de5021ec8a74d0950597e50e2f8a1a3c668ab54d`**. Focus on the implemented calendar and post-rejection expansion policy, its tests, and whether the short paper describes the code accurately. Do not rely on comments or historical PASS counts as evidence. Do not change the e-value hypotheses or silently choose additional clinical rules. Report concrete bugs with file/function/line anchors, minimal counterexamples, severity, and a clear separation between executed evidence and code inspection.

## Required policy

A testing cohort is one grid cell `(row, col)` and retains the legacy results identifier `basket`. A scheduled basket group is a whole therapy column. The helper is `platform_event(time, action = "open"/"close", basket = integer column, cohort = integer row or NA)`, stored as `time/action/col/row`.

All four schedules must work: group opening, individual opening, group closure, individual closure. Effective entry is the maximum of applicable opening constraints and baseline entry; closure is the minimum of applicable closing constraints and baseline closure. The roster includes future cohorts before simulation; new row/column levels and reopening are unsupported. An arrival exactly at closure is included; later patients are excluded. Off-grid closure stops accrual at its actual time, and accrued data are analysed at the next scheduled look.

The active example opens therapy 3 at 20, opens `(2,3)` at 25, closes therapy 2 at 60 and closes `(4,1)` at 40. These are configurable simulation options, not mathematical requirements. Design preflight should reject malformed dimensions/rates/windows/events/probabilities while reporting intentional administrative closures before quotas as diagnostics.

Expansion means recruitment **after the cohort's first efficacy rejection**. The study enables up to 20 extra patients at twice baseline rate; direct designs default to disabled. These quantities are explicit simulation choices. Freeze the original reject decision, both E/Ef processes, primary counts, decision time and decision-time posterior summaries. Start the new accrual clock at the efficacy look, with no catch-up. End at the additional quota or scheduled closure, whichever is earlier. Expansion continues after all original hypotheses conclude. Original futility cannot reverse rejection and is not an expansion stopping test. No conditional-power rule or second hypothesis has been chosen.

With expansion borrowing enabled, an undecided cohort's later fits may use already observed expansion data. The current block's prior must stay frozen before those outcomes. With borrowing disabled, an efficacy-rejected donor's fitting counts stay at its primary decision. A delayed cohort's first factor uses the preceding scheduled analysis's prior (or the initial prior), never its first-block outcomes.

The guarantee remains per cohort under the conditional null in `Additional_files/framework.tex`, with alpha .05, efficacy E >= 20, reference p1 .3, beta .2 and primary futility Ef >= 5. There is no platform FWER claim, and beta does not bound total nonrejection at finite or administrative caps.

## Files to examine

- `additional_functions.R`: `platform_event`, `complete_design`, `validate_simulation_design`, `planned_n`, `simulate_trials`, fit deduplication, numerical Beta/grid routines, comparator and summary helpers.
- `setting.R` and `simulate.R`: active events, expansion defaults, preflight, outcome/fitting seeds, provenance and production invocation.
- `Additional_files/tests/test_calendar_platform.R`, calendar numerical tests, Simon/comparator tests, and the complete base-R harness.
- `Additional_files/validation/platform_schedule_checks.R`, updated `platform_definition_checks.R`, and fitting/replay accounting in `method_computation_checks.R`.
- `Additional_files/setup.tex`, `Additional_files/framework.tex`, `Additional_files/docs/platform-definition.md`, and the annotated historical computation note.

## Independently check

1. Enumerate physical patient arrival times, not by calling the production recruitment helper. Cover fractional entry/rates/closure, overlapping group/individual restrictions, and closure exactly on an arrival. Verify no preentry or postclosure data.
2. Force early efficacy followed by adverse outcomes. Show the original decision and factors remain frozen, extra recruitment has the correct accelerated clock/quota, and scheduled closure overrides expansion without reversing rejection.
3. Test zero extra quota, expansion disabled, a trigger with zero realized expansion, and continuation after every primary test has finished. Check no expansion follows primary futility or unrejected caps.
4. Change unseen first-block outcomes and same-interval expansion outcomes. They must not change the relevant already-frozen prior. Changing previously observed expansion donors may change the next prior only when borrowing is enabled.
5. Simon must use exactly its stage quotas and pause until the stage analysis; stage 2 restarts then. Fixed comparators require their full quota to reject. Pooled Bayesian EXNEX must not use future data for early administrative summaries. Expansion must apply coherently after comparator rejection.
6. Compare the same `(trial, cohort, patient index)` outcome prefixes across methods, including different maximum potential stream lengths. Check total and primary response counts independently.
7. Verify `n = n_decision + n_expansion`, `expanded = (n_expansion > 0)`, expansion implies a retained primary rejection, and `time_close` records exact physical closure. Distinguish `decision_reason`, `closure_reason`, `stopped`, `closed_scheduled` and unresolved computational caps. Primary posterior summaries must not be presented as expanded-sample estimates.
8. Check error/power summaries use original decisions; sample-size summaries distinguish primary, expansion and total; per-trial aggregation handles within-platform dependence. Discuss whether shared stochastic fits add uncertainty across replicates.
9. Inspect grid normalization, support and log-domain tail handling at extended counts. Distinguish a valid predictable finite mixture from an accurate continuous-posterior approximation. Verify fit accounting includes the initial fit plus required primary looks and excludes unnecessary expansion-only fits.
10. Verify the paper's operational description against the code. A variable prior or `n > Simon$n1` is not evidence of post-rejection expansion. Coherent Bayes updates can telescope; fixed neighbour counts alone do not ensure telescoping for similarity or repeated approximate fits.

Use the CI reference environment, **R 4.4.2** with **Matrix, foreach, doParallel and ggplot2**, and report every SKIP with its reason; JAGS/rjags are needed only for the optional slow JAGS reference checks, whose execution status must be stated separately.

Run at least:

```sh
Rscript Additional_files/tests/run_tests.R
Rscript Additional_files/validation/platform_schedule_checks.R --quick
Rscript Additional_files/validation/platform_schedule_checks.R
Rscript Additional_files/validation/platform_definition_checks.R --quick
```

The standalone schedule sanity check uses four trials per method/design and a stated fixed Bayesian EXNEX threshold. It checks operations, not calibrated error or production operating characteristics. Run slow reference checks only if needed for a specific remaining claim, and label their scope. Save actual logs and CSVs with the commit/environment. Do not infer completion of the production simulation from small test runs.

## Known limitations to reassess without erasing them

The historical JAGS replay had terminal efficacy agreement 24/24 for EXNEX and 23/24 for two-way EX/NEX, but first efficacy/futility action and time agreement only 22/24 and 21/24. Production-stopped histories cannot determine JAGS's later counterfactual decisions. No claim of full policy equivalence follows. One-way quadrature has finite mu/tau/theta grids, with substantial truncation under the configured diffuse mu prior; it targets a truncated implementation, not the untruncated continuous model. Two-way fits add sampling error. Global-null Bayesian calibration is empirical and supplies no mixed-scenario guarantee. No new production run or clinical recommendation is established by this change.

Return an executive conclusion, prioritized concrete findings, tests actually executed and their results, remaining unresolved questions, and a short assessment of whether the updated specification is faithful to the implementation. Avoid declaring all stochastic paths must be exactly identical; explain material decision sensitivity when it occurs.

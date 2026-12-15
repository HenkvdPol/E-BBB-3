E-BBB-3: anytime-valid e-values with Bayesian borrowing for basket trials
=========================================================================

The method is described in Additional_files/framework.pdf (the lead document) and
summarised in setup.pdf (source: Additional_files/setup.tex). For the eight e-value
methods, the borrowing engine supplies priors initially and at each analysis that needs
an undecided cohort's next prior or a newly decided cohort's summary. Priors are
restricted to (p0, 1], normalized, and frozen before the next block of patients.
Expansion-only looks after all primary decisions need no further fit. The type I error is at
most alpha per basket, whether or not the borrowing model is right, at any time, and
also without a maximum sample size. This assumes the conditional Bernoulli null
described in the framework. Four comparators use separate decision rules.

The platform (2026-12-07; Additional_files/docs/platform-definition.md). Basket trials
evaluate a single targeted therapy across multiple cancer types that share the same
molecular alteration, whereas umbrella trials test different targeted therapies within a
single cancer type by assigning patients to treatment arms based on distinct molecular
subtypes. Platform trials extend these concepts through an adaptive framework that can
simultaneously evaluate multiple therapies administered on different biomarkers and
dynamically add, modify, or discontinue treatment arms as evidence emerges, and typically
also introduces a statistical model that allows expanding cohorts with response whereas
cohorts without effect can be closed early. In the simulation: rows = cancer types,
columns = biomarker groups each with its own targeted therapy (a column is a basket trial,
a row an umbrella trial). A cell is the individual cancer/biomarker cohort tested; result
files retain the historical column name "basket" for this cell.

The current calendar and expansion settings are in Platform (setting.R). Calendar events
can open/close an entire therapy/biomarker basket group or one cancer cohort within it.
The active example opens group 3 at t_add = 20, delays its cancer-type-2 cohort to 25,
closes group 2 at 60, and closes cohort (4,1) at 40. Interim analyses are every time unit
(look_every = 1). The primary e-value test decides at efficacy (E >= 20), futility
(E^f >= 5), the primary cap or scheduled closure. Scheduled closure is recorded separately
from statistical futility. The hypothesis test remains per individual cohort.

Expansion now means recruitment AFTER an efficacy rejection. The first rejection,
its time and its sample size are retained. The default allows up to 20 extra patients
at twice the cohort's original recruitment rate, subject to scheduled closure. Observed
expansion outcomes can inform later borrowing (Platform$expansion$borrow = TRUE); setting
borrow = FALSE freezes that cohort's borrowing contribution at the primary decision.
Neither expansion nor a later calendar closure reverses an earlier rejection.
Checks: Additional_files/tests/test_calendar_platform.R and
Additional_files/validation/platform_schedule_checks.R; the definition-level checks are in
Additional_files/validation/platform_definition_checks.R.


Files
-----
setting.R               All settings: p0, p1, alpha, beta, futility_rule, n_max, look_every
                        (time between analyses: 1 time unit), the 4 x 3 grid of cohorts,
                        t_add, Platform (group/cohort calendar and expansion), recruitment designs,
                        scenarios, the methods (Models), the borrowing models and their
                        parameters, simon_type, R, seeds.
simulate.R              Runs the simulation. Every simulation cell (recruitment design x
                        scenario x method) is one call of genSim(). Each run has its own
                        Result/<horizon>/<run_id>/ folder. It contains one compressed
                        results.Rdata (Results: one row per trial and basket), run.rds
                        (evaluated settings, thresholds, R, seed and code SHA/hashes),
                        design_validation.csv, summary CSVs and session.txt. The study is
                        validated before calibration or worker launch. Calendar windows,
                        sampling quotas and expansion are saved in run.rds and the
                        validation CSV. Cell files are temporary checkpoints:
                        keep_cell_files = FALSE removes them after successful consolidation;
                        TRUE retains them. Run metadata is stored once, not in every row.
create_plots.R          Figures and tables from a selected completed run, using its saved
                        settings even if setting.R has since changed. The main results are
                        the type I error, the type II error and power, and the sample size
                        per cohort; the FWER is still computed but not shown. Per
                        recruitment design: Figures/fig_main_<recruitment> (type I error,
                        power and sample size per null and active cohort, all scenarios),
                        fig_baskets (rejection rate per basket), fig_samplesize (mean
                        primary/expansion/total sample size per cohort side by side),
                        fig_tradeoff (power against mean total sample size, including
                        expansion); Tables/table_<recruitment>.csv/.tex (type I
                        error, type II error, power and all three sample-size phases
                        per null and per active cohort, each
                        as mean [mean - 2 SE, mean + 2 SE]), samplesize_<recruitment>.csv
                        (per basket) and statistics_<recruitment>.csv (all, FWER included).
additional_functions.R  All functions used by simulate.R and create_plots.R:
                          Part 1  the e-value (priors on (p0, 1], block factor, futility);
                          Part 2  borrowing models: the priors of eBBB (no borrowing,
                                  power, EX/NEX, similarity, oracle) and the two-way
                                  EX/NEX, plus the hierarchical one-way EXNEX per therapy;
                          Part 3  the simulation of a trial in calendar time;
                          Part 4  combining the cells and summaries.
setup.pdf               Three-page current platform specification: calendar, expansion,
                        primary inference, comparators and validation scope.
Additional_files/       Everything else:
  framework.tex/.pdf      the method and its proofs (lead document);
  setup.tex               source of setup.pdf;
  docs/                   design notes: the borrowing methods explained, alignment
                          with eBBB, timing pilot, open-ended design,
                          two-way model and its validation, known limitations,
                          validation plan, review, entry-time proposal,
                          implementation plan, audit of 2026-12-01
                          (audit-2026-12-01.md; checks in
                          validation/audit_checks.R);
  tests/                  tests of additional_functions.R (run_tests.R, parse_all.R)
                          and fork_safety.R (forked workers with an OpenMP BLAS);
  validation/             reference calculations (quadrature, JAGS) and the exact
                          open-ended feasibility analysis, with their results;
  slurm/                  sim.slurm and parameters.txt for the cluster;
  presentation/           short slide deck on the set-up and results: PowerPoint and
                          LaTeX (presentation.tex, Beamer; figures/ with the scripts
                          that make its figures from a results.Rdata);
  legacy/                 the earlier code (design-optimal e-values, Simon, Bayesian
                          comparators), unchanged;
  PROJECT_HISTORY.md      decisions and results over time;
  CLAUDE_NEXT_STEP.md     instructions for the next development step.


How to run (from this folder)
-----------------------------
Rscript simulate.R                            test setting: 2 trials per cell (fixed design)
Rscript simulate.R open 2 20261126 TRUE       test setting of the open-ended design
Rscript simulate.R fixed 1000 20261126 TRUE   study with an automatically generated run ID
Rscript simulate.R open 2000 2026 TRUE study-open-20261130   study with an explicit run ID
Rscript create_plots.R open                   latest completed open-ended run
Rscript create_plots.R open study-open-20261130            one named completed run

Simulation arguments: horizon R seed use_cluster [run_id]. An omitted run_id is unique;
an explicit ID must be new. Existing run folders are never overwritten, including failed
or partial runs. Only a successfully completed run becomes the latest run for its horizon.
Figures and tables are written inside the selected run's Figures/ and Tables/ folders.
If no latest-run pointer exists, plotting falls back to the old layout with a warning
that saved settings are unavailable.

Older outputs remain in place and are selected explicitly:
Rscript create_plots.R open legacy           old Result/open/results.Rdata layout
Rscript create_plots.R open 2000 2026         old cell files for this exact R and seed
Legacy result data are read without replacing or consolidating the original files.
They have no saved run settings; use the matching historical setting.R when plotting them.
Their captions explicitly identify unknown original stopping/calendar rules. Missing
historical expansion counts are NA; continuing beyond Simon's stage-1 quota is a separate
diagnostic and is never relabeled as post-rejection expansion.

horizon 'fixed': the primary test decides at efficacy (E >= 1/alpha), futility
                 (futility_rule = 'evalue') or n_max = 30 patients. Scheduled closure can
                 end the primary test earlier without rejection. To recover the earlier
                 eBBB recruitment policy, also disable expansion and calendar closures.
horizon 'open' : the primary test has no scientific maximum; n_cap = 150 ends its
                 computation, and undecided cohorts there are reported as 'open'.
                 Futility is always enabled. Calendar closure can end recruitment earlier.
Both horizons : successful cohorts can recruit the configured expansion patients.
                 n_max/n_cap concern the primary test; n includes expansion as well.

Calendar and expansion options
------------------------------
Platform$events is a data frame with time, action ("open"/"close"), col, and row.
col is the biomarker/therapy group. row = NA applies to that whole group's included
cohorts; row = j applies only to cohort (j,col). Missing cells in Recruitment remain
outside the platform. Every applicable opening time is a constraint: the latest
baseline/group/cohort opening wins. The earliest applicable closing time wins.
Events are known in advance; this interface does not claim data-triggered arm entry.

After sourcing additional_functions.R, equivalent event examples can be constructed with:
  platform_event(20, "open",  basket = 3)              # whole group
  platform_event(25, "open",  basket = 3, cohort = 2)  # cohort (2,3)
  platform_event(60, "close", basket = 2)              # whole group
  platform_event(40, "close", basket = 1, cohort = 4)  # cohort (4,1)
setting.R uses a plain data frame because it is loaded before these helper functions.

Platform$expansion options:
  enabled         TRUE enables recruitment after the first efficacy rejection.
  additional_n    Maximum additional patients per successful cohort (default 20).
  rate_multiplier Recruitment rate during expansion / original rate (default 2).
  borrow          Use already observed expansion data in subsequent borrowing fits.
Set enabled = FALSE to stop recruitment at the primary decision. Disable the active
calendar with an empty data frame of the same four columns when comparing an older plan.
Direct function calls without a Platform/expansion specification retain the older
no-expansion defaults; make_design() explicitly uses the study's saved Platform settings.

Result columns and estimands
----------------------------
  reject/stopped       Original primary efficacy/futility decision, never overwritten.
  n_decision/y_decision Patients/responses available at the primary decision.
  time                 Primary decision or administrative end of the primary test.
  n_expansion          Additional patients recruited after efficacy rejection.
  expanded             TRUE only if n_expansion > 0.
  expansion_triggered  Expansion was selected, even if an immediate closure prevented accrual.
  n/y                  TOTAL recruited patients/responses, including expansion.
  time_close           Final end of recruitment, including a scheduled deadline.
  closed_scheduled     Calendar closure ended recruitment.
  decision_reason      Why the primary test ended.
  closure_reason       Why recruitment finally ended.

The existing n_null/n_active columns in plotted tables remain TOTAL mean N per cohort;
n_decision_null/active and n_expansion_null/active are the corresponding phase means.
The main TeX output displays primary error rates and a separate table of all three
sample-size phases. Counts include every predeclared included cohort in each trial,
including cohorts closed before a primary efficacy/futility decision; a scheduled
non-rejection therefore contributes to type II error when its true rate is active.
FWER remains in platform.csv/statistics exports and is excluded from the main table.
Intervals are +/- 2 Monte Carlo SE across platform-trial averages, not independent
cohort observations. Shared MCMC fitting uncertainty requires independent-batch checks.

On the cluster: mkdir -p logs; sbatch Additional_files/slurm/sim.slurm
(two array tasks: the fixed and the open-ended design, 1000 trials per cell, 8 cores;
each task makes its figures afterwards). sim.slurm sets OMP_NUM_THREADS=1: one BLAS thread
per worker. When starting simulate.R with use_cluster = TRUE elsewhere, set it too
(OMP_NUM_THREADS=1 Rscript simulate.R ...). An OpenMP-threaded BLAS (as in the cluster's
R module) can hang forked workers, which then run at 100% CPU without progress. The main
process therefore calibrates the comparators in a separate process (test:
Additional_files/tests/fork_safety.R).

Methods (Models in setting.R; delete a line to leave a method out):
  A. eight e-value methods: sequential, reject when E >= 1/alpha; they only differ in the
     prior the e-value bets with (no borrowing, power priors, the conjugate EX/NEX of eBBB,
     the hierarchical EXNEX per therapy, similarity, two-way EX/NEX, oracle). Type I error
     per basket <= alpha in every scenario. The oracle is a truth-informed benchmark, not an
     upper bound on finite-sample power. How each is computed (closed form, quadrature or
     MCMC at required primary analyses): Additional_files/docs/method-computation-2026-12-07.md.
  B. four comparators, NOT e-values:
     'frequentist: binomial test' (exact one-sided binomial test at alpha, n_fixed = 30),
     'frequentist: Simon two-stage' (Simon's optimal design, 1/10 then 5/29, the same in
     every cohort, checked only when the cohort reaches 10 and 29 patients),
     'Bayesian: no borrowing' and 'Bayesian: EXNEX' (Zhou and Ji 2021, RoBoT): one analysis
     at n_fixed = 30, reject when P(p > p0 | data) > gamma, gamma calibrated in the global
     null (thresholds.csv) or set by hand (bayes_threshold).
The calibrated no-borrowing Bayesian and exact binomial tests make the same decisions
and decide at each basket's own 30th patient. EXNEX uses all baskets together at the last
basket's 30th patient. Its threshold is empirically calibrated under the global null;
this does not guarantee error control in mixed scenarios. Run storage changes neither
the comparator priors nor their thresholds and do not address that mixed-scenario risk.
In the figures and tables every name starts with its type ("E-value |", "Frequentist |",
"Bayesian |"). See Additional_files/docs/borrowing-methods.md.
The researcher completed the earlier open-ended run (R = 2000, seed 2026, seven e-value
methods; about 20 CPU hours). The platform study (2026-12-07: 2 x 11 x 12 = 264 cells,
look_every = 1, futility, therapy 3 added at t_add) still needs completed runs; its run
time is estimated in Additional_files/docs/method-computation-2026-12-07.md. The earlier timing pilot excludes the later comparator work;
see Additional_files/docs/timing-pilot.md. The existing deck shows the earlier run only.

Tests and validation:
Rscript Additional_files/tests/run_tests.R          all tests (about 2 min)
Rscript Additional_files/tests/run_tests.R --slow   plus the slow reference comparisons
Rscript Additional_files/validation/open_ended_feasibility.R   exact open-ended results (1 min)
Rscript Additional_files/validation/twoway_validation.R        two-way engine vs references (30 min)
Rscript Additional_files/validation/twoway_ebbb_hyper.R        two-way, eBBB hyperparameters, vs JAGS
Rscript Additional_files/validation/timing_pilot.R             run time of the study (20 trials per cell)
Rscript Additional_files/validation/method_computation_checks.R  how every method is computed; vs JAGS (25 min)
Rscript Additional_files/validation/platform_schedule_checks.R   all four schedules and expansion, all methods
Rscript Additional_files/validation/platform_definition_checks.R --quick  definition/exact checks without two-way MCMC
Rscript Additional_files/validation/platform_definition_checks.R the platform definition, part by part (20 min)

Packages: Matrix, foreach, doParallel, ggplot2; rjags (with JAGS) only for the JAGS reference.


Results and validation so far
-----------------------------
- Per-basket type I error control follows from the framework's conditional-null proof;
  exact enumeration checks selected configurations.
- The priors of eBBB give the same block factors as eBBB's closed forms within 3e-4
  (relative); the EX/NEX weights and the oracle are exact
  (Additional_files/docs/ebbb-alignment.md).
- The exact open-ended reference analyses report E[N] 20-26 under p0 and power 0.90-0.95
  at p1, against power 0.49-0.62 for the fixed design with n_max = 30
  (Additional_files/docs/open-ended-design.md). These are reference configurations, not
  a statement that every simulated basket must stop by a particular sample size.
- In an open-ended run, report the fraction still open at n_cap. Sample sizes are capped;
  the futility guarantee P(futility | p >= p1) <= beta alone does not imply power of at
  least 1 - beta by n_cap when some baskets remain open.
- Selected two-way posterior states have been compared with quadrature and JAGS
  (Additional_files/docs/two-way-validation.md). Historical replay agreement in terminal
  efficacy labels was 23/24; first efficacy/futility action and time agreement was 21/24.
  This does not establish complete policy equivalence; see the corrected scope in
  Additional_files/docs/method-computation-2026-12-07.md.
- Open points: Additional_files/docs/known-limitations.md.
- The earlier open-ended results and their limitations are recorded in
  Additional_files/PROJECT_HISTORY.md. The current policy is described in setup.pdf,
  its source Additional_files/setup.tex, and Additional_files/docs/platform-definition.md.
  The presentation remains historical. An independent review prompt is available at
  Additional_files/docs/claude-validation-prompt.md.

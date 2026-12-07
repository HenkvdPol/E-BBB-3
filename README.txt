E-BBB-3: anytime-valid e-values with Bayesian borrowing for basket trials
=========================================================================

The method is described in Additional_files/framework.pdf (the lead document) and
summarised in setup.pdf. For the eight e-value methods, at each analysis a
Bayesian borrowing model is fitted to all baskets, its posterior is restricted to
(p0, 1] and frozen as the prior of the next block of patients. The type I error is at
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
a row an umbrella trial); therapy 3 is added at t_add = 20; interim analyses every time
unit (look_every = 1); every e-value cohort stops at efficacy (E >= 20), futility
(E^f >= 5) or n_max = 30. The test is still one hypothesis per basket (framework.tex).
Checks: Additional_files/validation/platform_definition_checks.R.


Files
-----
setting.R               All settings: p0, p1, alpha, beta, futility_rule, n_max, look_every
                        (time between analyses: 1 time unit), the 4 x 3 grid of cohorts,
                        t_add (time at which therapy 3 is added), recruitment designs,
                        scenarios, the methods (Models), the borrowing models and their
                        parameters, simon_type, R, seeds.
simulate.R              Runs the simulation. Every simulation cell (recruitment design x
                        scenario x method) is one call of genSim(). Each run has its own
                        Result/<horizon>/<run_id>/ folder. It contains one compressed
                        results.Rdata (Results: one row per trial and basket), run.rds
                        (evaluated settings, thresholds, R, seed and code SHA/hashes),
                        summary CSVs and session.txt. Cell files are temporary checkpoints:
                        keep_cell_files = FALSE removes them after successful consolidation;
                        TRUE retains them. Run metadata is stored once, not in every row.
create_plots.R          Figures and tables from a selected completed run, using its saved
                        settings even if setting.R has since changed. The main results are
                        the type I error, the type II error and power, and the sample size
                        per cohort; the FWER is still computed but not shown. Per
                        recruitment design: Figures/fig_main_<recruitment> (type I error,
                        power and sample size per null and active cohort, all scenarios),
                        fig_baskets (rejection rate per basket), fig_samplesize (mean
                        sample size per basket), fig_tradeoff (power against mean sample
                        size per cohort); Tables/table_<recruitment>.csv/.tex (type I
                        error, type II error, power, n per null and per active cohort, each
                        as mean [mean - 2 SE, mean + 2 SE]), samplesize_<recruitment>.csv
                        (per basket) and statistics_<recruitment>.csv (all, FWER included).
additional_functions.R  All functions used by simulate.R and create_plots.R:
                          Part 1  the e-value (priors on (p0, 1], block factor, futility);
                          Part 2  borrowing models: the priors of eBBB (no borrowing,
                                  power, EX/NEX, similarity, oracle) and the two-way
                                  EX/NEX; the earlier one-way EXNEX as an option;
                          Part 3  the simulation of a trial in calendar time;
                          Part 4  combining the cells and summaries.
setup.pdf               Three-page set-up; its storage instructions need a later refresh.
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

horizon 'fixed': a basket stops when it is rejected (E >= 1/alpha), when its futility
                 e-value reaches 1/beta (futility_rule = 'evalue') or at n_max = 30
                 patients. futility_rule = 'none' gives the rule of eBBB.
horizon 'open' : no maximum sample size; a basket stops when it is rejected or when the
                 futility e-value (testing p >= p1) reaches 1/beta. n_cap = 150 only ends
                 the computation; baskets still recruiting there are reported as 'open'.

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
     MCMC at every analysis): Additional_files/docs/method-computation-2026-12-07.md.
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
- The two-way EXNEX posterior agrees with deterministic quadrature and JAGS within Monte
  Carlo error (Additional_files/docs/two-way-validation.md).
- Open points: Additional_files/docs/known-limitations.md.
- The earlier open-ended results and their limitations are recorded in
  Additional_files/PROJECT_HISTORY.md. setup.pdf and the presentation need a later refresh
  for the isolated-run layout and the corrected interpretation of the comparators.

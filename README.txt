E-BBB-3: anytime-valid e-values with Bayesian borrowing for basket trials
=========================================================================

The method is described in Additional_files/framework.pdf (the lead document) and
summarised in setup.pdf. Every basket is tested with an e-value: at each analysis a
Bayesian borrowing model is fitted to all baskets, its posterior is restricted to
(p0, 1] and frozen as the prior of the next block of patients. The type I error is at
most alpha per basket, whether or not the borrowing model is right, at any time, and
also without a maximum sample size.


Files
-----
setting.R               All settings: p0, p1, alpha, beta, n_max, the 4 x 3 grid of
                        baskets, recruitment designs, scenarios, borrowing models (priors
                        of eBBB and the two-way EX/NEX) and their parameters, R, seeds.
simulate.R              Runs the simulation. Every simulation cell (recruitment design x
                        scenario x borrowing model) is one call of genSim(), saved as
                        Result/<horizon>/cells/sim-<R>-<seed>-<id>.Rdata. When all cells
                        are there, it combines them into one data frame, Results (one row
                        per trial and basket), saved as Result/<horizon>/results.Rdata,
                        and writes baskets.csv, platform.csv, timing.csv, thresholds.csv
                        (of the Bayesian comparators) and session.txt.
                        keep_cell_files in setting.R: keep the separate cell files or not.
create_plots.R          Figures and tables, from Result/<horizon>/results.Rdata. Per
                        recruitment design: Figures/fig_baskets_<recruitment> (rejection
                        rate per basket, mean +/- 2 SE, all scenarios),
                        Figures/fig_tradeoff_<recruitment> (mean power against expected
                        total sample size) and Tables/table_<recruitment>.csv/.tex (per
                        scenario and model: type I error per null basket, FWER, power and
                        total sample size, each as mean [mean - 2 SE, mean + 2 SE]).
additional_functions.R  All functions used by simulate.R and create_plots.R:
                          Part 1  the e-value (priors on (p0, 1], block factor, futility);
                          Part 2  borrowing models: the priors of eBBB (no borrowing,
                                  power, EX/NEX, similarity, oracle) and the two-way
                                  EX/NEX; the earlier one-way EXNEX as an option;
                          Part 3  the simulation of a trial in calendar time;
                          Part 4  combining the cells and summaries.
setup.pdf               Three-page set-up of the study.
Additional_files/       Everything else:
  framework.tex/.pdf      the method and its proofs (lead document);
  setup.tex               source of setup.pdf;
  docs/                   design notes: the borrowing methods explained, alignment
                          with eBBB, timing pilot, open-ended design,
                          two-way model and its validation, known limitations,
                          validation plan, review, entry-time proposal,
                          implementation plan;
  tests/                  tests of additional_functions.R (run_tests.R, parse_all.R);
  validation/             reference calculations (quadrature, JAGS) and the exact
                          open-ended feasibility analysis, with their results;
  slurm/                  sim.slurm and parameters.txt for the cluster;
  presentation/           short slide deck on the set-up and results;
  legacy/                 the earlier code (design-optimal e-values, Simon, Bayesian
                          comparators), unchanged;
  PROJECT_HISTORY.md      decisions and results over time;
  CLAUDE_NEXT_STEP.md     instructions for the next development step.


How to run (from this folder)
-----------------------------
Rscript simulate.R                            test setting: 2 trials per cell (fixed design)
Rscript simulate.R open 2 20261126 TRUE       test setting of the open-ended design
Rscript simulate.R fixed 1000 20261126 TRUE   the study (arguments: horizon, R, seed, use_cluster)
Rscript create_plots.R fixed                  the figures of a run (horizon 'fixed' or 'open')

horizon 'fixed': a basket stops when it is rejected (E >= 1/alpha) or at n_max = 30
                 patients, as in eBBB.
horizon 'open' : no maximum sample size; a basket stops when it is rejected or when the
                 futility e-value (testing p >= p1) reaches 1/beta. n_cap = 150 only ends
                 the computation; baskets still recruiting there are reported as 'open'.

On the cluster: mkdir -p logs; sbatch Additional_files/slurm/sim.slurm
(two array tasks: the fixed and the open-ended design, 1000 trials per cell, 8 cores;
each task makes its figures afterwards).

Methods (Models in setting.R; delete a line to leave a method out):
  A. seven e-value methods: sequential, reject when E >= 1/alpha; they only differ in the
     prior the e-value bets with (no borrowing, power priors, EX/NEX, similarity, two-way
     EX/NEX, oracle). Type I error per basket <= alpha in every scenario.
  B. three comparators, NOT e-values: one analysis per basket at n_fixed = 30 patients:
     'frequentist: binomial test' (exact one-sided binomial test at alpha),
     'Bayesian: no borrowing' and 'Bayesian: EXNEX' (Zhou and Ji 2021, RoBoT): reject when
     P(p > p0 | data) > gamma, gamma calibrated in the global null (thresholds.csv) or set
     by hand (bayes_threshold).
In the figures and tables every name starts with its type ("E-value |", "Frequentist |",
"Bayesian |"). See Additional_files/docs/borrowing-methods.md.
The full study has not been run yet: approve the compute first. Timing pilot: about 4.4 (fixed)
and 5.8 (open) CPU hours at R = 1000, i.e. under 1 h per horizon on 8 cores
(Additional_files/docs/timing-pilot.md).

Tests and validation:
Rscript Additional_files/tests/run_tests.R          all tests (about 2 min)
Rscript Additional_files/tests/run_tests.R --slow   plus the slow reference comparisons
Rscript Additional_files/validation/open_ended_feasibility.R   exact open-ended results (1 min)
Rscript Additional_files/validation/twoway_validation.R        two-way engine vs references (30 min)
Rscript Additional_files/validation/twoway_ebbb_hyper.R        two-way, eBBB hyperparameters, vs JAGS
Rscript Additional_files/validation/timing_pilot.R             run time of the study (20 trials per cell)

Packages: Matrix, foreach, doParallel, ggplot2; rjags (with JAGS) only for the JAGS reference.


Results so far (exact calculations and tests; no full simulation)
------------------------------------------------------------------
- The type I error is at most alpha for every borrowing model (exact enumeration).
- The priors of eBBB give the same block factors as eBBB's closed forms within 3e-4
  (relative); the EX/NEX weights and the oracle are exact
  (Additional_files/docs/ebbb-alignment.md).
- The open-ended design with e-value futility stops every basket (by 125 patients in the
  exact analysis), with E[N] 20-26 under p0 and power 0.90-0.95 at p1, against power
  0.49-0.62 for the fixed design with n_max = 30 (Additional_files/docs/open-ended-design.md).
- The two-way EXNEX posterior agrees with deterministic quadrature and JAGS within Monte
  Carlo error (Additional_files/docs/two-way-validation.md).
- Open points: Additional_files/docs/known-limitations.md.

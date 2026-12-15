################################################################################
# Simulation settings
################################################################################

# Hypotheses per basket: H0: p <= p0. The reference alternative p1 is the response
# rate of an active basket in the scenarios, the oracle's bet for inactive baskets
# and, in the open-ended design, the futility hypothesis p >= p1.
p0 <- 0.10
p1 <- 0.30

# Type I error per basket: a basket is rejected when its e-value reaches 1/alpha = 20.
alpha <- 0.05

# Erroneous-futility bound: a cohort stops for futility when its
# futility e-value (testing p >= p1) reaches 1/beta = 5. Then P(futility stop) <= beta for
# every cohort with p >= p1. This is not a bound on total type II error at n_max.
# beta is also the type II error target used to construct Simon's two-stage design.
beta <- 0.20

# Futility stopping of the e-value methods in the fixed design: 'evalue' (stop a cohort when
# its futility e-value reaches 1/beta: cohorts without effect are closed early) or 'none'
# (efficacy or n_max only, the rule of eBBB). The open-ended design always uses 'evalue'.
futility_rule <- 'evalue'

# Maximum number of patients for the primary test per cohort in the fixed design.
# A primary decision is recorded at efficacy, futility or n_max. After efficacy,
# Platform$expansion can recruit additional patients without changing that decision.
n_max <- 30

# Open-ended design (no maximum): the simulation stops a basket at n_cap patients
# only to end the computation; it is then reported as 'open'.
n_cap <- 150

# Time between two interim analyses, in time units. The final simulation uses one time unit:
# an analysis at t = 1, 2, 3, ... One time unit = one new patient per cohort at rate 1, so at
# rate 1 every still-undecided cohort is analysed after every patient. All times (recruitment rates, opening
# times, t_add) are in the same time unit.
look_every <- 1

# The platform (Additional_files/docs/platform-definition.md). Baskets are arranged in a grid,
# as in eBBB: J cancer (tumour) types (rows) x L biomarker groups (columns). Every biomarker
# group l is treated with its own matched targeted therapy l:
#   column l = a basket trial: one targeted therapy across the cancer types with alteration l;
#   row j    = an umbrella trial: one cancer type, a different therapy per molecular subtype;
#   cohort (j, l) = cancer type j with biomarker l on therapy l.
# Results retain the historical column name 'basket' for this individual cohort.
# Platform calendar events use col for an entire biomarker/therapy basket group,
# and row + col for one cohort; these are different scopes.
J <- 4
L <- 3

# Treatment arms added during the trial: the cohorts of therapy (biomarker group) 3 open at
# t_add time units (see entry in Recruitment), after the platform started with therapies 1
# and 2. To start every cohort together, set t_add and all applicable opening
# event times to 0; a later cohort-specific event still delays that cohort.
t_add <- 20

# Platform calendar and expansion after the first efficacy rejection.
# All events are prespecified, in the same time units as look_every and recruitment.
# col identifies a biomarker/therapy basket group. row = NA applies to all its
# included cancer cohorts; a numeric row applies to that one cancer cohort.
# Opening constraints combine by taking the latest applicable opening time;
# closing constraints use the earliest applicable closing time. Thus the group
# opening at 20 and the cohort opening at 25 below deliberately delay T2-B3 to 25.
# A close event stops recruitment, including expansion, without reversing a
# previous efficacy rejection. An untested scheduled closure is not futility.
#
# The active example exercises all four event scopes:
#   open basket group 3 at 20; open its cancer-type-2 cohort at 25;
#   close basket group 2 at 60; close cohort (4,1) at 40.
# Delete/edit event rows to choose a different study schedule. Set events to an
# empty data frame with these columns to use Recruitment$entry alone.
Platform <- list(
  events = data.frame(time = c(t_add, t_add + 5, 60, 40),
                      action = c('open', 'open', 'close', 'close'),
                      col = c(3L, 3L, 2L, 1L), row = c(NA_integer_, 2L, NA_integer_, 4L),
                      stringsAsFactors = FALSE),
  # n_max/n_cap still govern the primary test. A first efficacy rejection can
  # trigger up to additional_n more patients at rate_multiplier times the
  # original rate, subject to scheduled closure. The first rejection is retained.
  # borrow = TRUE makes already observed expansion data available to later bets
  # in other cohorts. FALSE freezes each rejected cohort's borrowing contribution
  # at its primary decision. No unseen or same-block outcomes are borrowed.
  expansion = list(enabled = TRUE, additional_n = 20L, rate_multiplier = 2, borrow = TRUE)
)

# Simon's two-stage design of the comparator 'frequentist: Simon two-stage': 'optimal'
# (smallest expected sample size under p0) or 'minimax'; computed from p0, p1, alpha, beta.
# For p0 = 0.1, p1 = 0.3: stop after 10 patients with <= 1 response, otherwise reject H0
# with > 5 responses out of 29 (Simon 1989).
simon_type <- 'optimal'

# Methods that are compared. To leave a method out, delete (or comment out) its line;
# nothing else needs to change. Adding methods at the end keeps the seeds of the others.
#
# A. E-value methods (framework.tex): sequential; a basket is rejected when its e-value
#    reaches 1/alpha, so the type I error per basket is at most alpha in EVERY scenario.
#    They only differ in the prior the e-value bets with, fitted initially and at scheduled
#    looks that need a future primary-test prior or a newly decided cohort's summaries.
#    Bets use the data so far and are restricted to p > p0. Expansion-only looks after
#    every primary decision do not require another fit:
#   'no borrowing'   Beta(a0, b0) updated with the basket's own data only.
#   'power, equal'   power prior: own data + the data of the baskets with the same tumour
#                    type (weight 0.5) and the same biomarker group (weight 0.5).
#   'power, column'  power prior: own data + the data of the same biomarker group (weight 1).
#   'EX/NEX'         the conjugate EX/NEX of eBBB, a simplification of EXNEX: a mixture of
#                    'power, column' (EX: the therapy's other cohorts pooled at weight 1) and
#                    'no borrowing' (NEX), prior probability p_ex, updated by how well each
#                    explains the basket's own data. Closed form; no hierarchical model.
#   'EXNEX'          the hierarchical EXNEX of Neuenschwander et al. (2016) per therapy
#                    (column): logit p ~ N(mu, tau^2) (EX) or a separate prior (NEX), with
#                    the hyperparameters bayes_exnex; integrated over (mu, tau) numerically.
#   'similarity'     own data + the data of every other basket, weighted by how similar its
#                    response rate looks: (1 - Jensen-Shannon divergence)^epsilon, 0 below tau.
#   'two-way EX/NEX' hierarchical model: logit p = mu + tumour effect + biomarker effect +
#                    noise (EX), or a separate basket (NEX); MCMC at the required fits above.
#   'oracle'         bets on the true response rate (p1 for a null basket): a
#                    truth-informed benchmark, not a finite-sample power upper bound.
#   The first four, 'similarity' and the oracle are the priors of eBBB (LR_evalue_multiple);
#   the two-way EX/NEX replaces its Stan fit. How each is computed:
#   Additional_files/docs/method-computation-2026-12-07.md.
#
# B. Comparators (NOT e-values), without borrowing between analyses:
#   'frequentist: binomial test'  one analysis per basket at exactly n_fixed patients:
#                                 one-sided exact binomial test of H0: p <= p0 at level alpha.
#   'frequentist: Simon two-stage' Simon's (1989) two-stage design (simon_type), the same in
#                                 every cohort, checked only when the cohort reaches n1 and n
#                                 patients: futility stop after stage 1, no early efficacy.
#   'Bayesian: no borrowing'      reject when P(p > p0 | data) > gamma at n_fixed patients,
#                                 Beta(bayes_a0, bayes_b0) prior per basket.
#   'Bayesian: EXNEX'             reject when P(p > p0 | data) > gamma at n_fixed patients
#                                 under the EXNEX model (Neuenschwander et al. 2016) of all
#                                 baskets, as compared in Zhou and Ji (2021, RoBoT).
#   gamma: see bayes_threshold below.
# Details: Additional_files/docs/borrowing-methods.md.
Models <- c(
  # A. E-value methods
  'no borrowing',
  'power, equal',
  'power, column',
  'EX/NEX',
  'EXNEX',
  'similarity',
  'two-way EX/NEX',
  'oracle',
  # B. Comparators
  'frequentist: binomial test',
  'frequentist: Simon two-stage',
  'Bayesian: no borrowing',
  'Bayesian: EXNEX')

# Settings of the comparators.
# Patients per basket at the single analysis.
n_fixed <- 30
# Threshold gamma: 'calibrate' = exact binomial-equivalent calibration for no borrowing;
# EXNEX targets alpha empirically under the global null (per recruitment design), with
# no mixed-scenario guarantee. A number, e.g. 0.95, is used as given. Keep 'calibrate'
# to preserve full precision: typing the rounded Beta threshold 0.9694 changes its test.
bayes_threshold <- 'calibrate'
# Simulated global-null trials for the calibration of 'Bayesian: EXNEX' ('Bayesian: no
# borrowing' is calibrated exactly).
n_calibration <- 10000
# Prior of 'Bayesian: no borrowing'.
bayes_a0 <- 1
bayes_b0 <- 1
# EXNEX of 'Bayesian: EXNEX' (one-way: all baskets exchangeable or not) and of the e-value
# method 'EXNEX' (one-way within each therapy, i.e. per column):
# EX: logit p ~ N(mu, tau^2), mu ~ N(logit p0, mu_sd^2), tau ~ HN(tau_scale);
# NEX: logit p ~ N(logit nex_p, 1/nex_p + 1/(1 - nex_p)); P(EX) = p_ex.
bayes_exnex <- list(p_ex = 0.5, mu_sd = 10, tau_scale = 1, nex_p = (p0 + p1) / 2)

# Settings of the eBBB priors.
# Initial Beta prior (before restriction to (p0, 1]).
a0 <- 1
b0 <- 1
# Power prior weights of the baskets in the same row (tumour type) and column (biomarker).
w_equal <- c(row = 0.5, col = 0.5)   # 'power, equal'
w_col   <- c(row = 0,   col = 1)     # 'power, column' and the EX component of 'EX/NEX'
# Prior probability that a basket is exchangeable ('EX/NEX' and 'two-way EX/NEX').
p_ex <- 0.5
# Similarity prior: weight (1 - JSD)^epsilon, set to 0 below tau.
epsilon <- 2
tau <- 0.3

# Two-way EX/NEX hyperparameters, as in eBBB (exnex.stan):
# mu ~ N(logit p0, mu_sd^2); sigma_a ~ HN(scale_a); sigma_b ~ HN(scale_b);
# sigma_eps ~ HN(scale_e); NEX: theta ~ N(logit p0, nex_sd^2).
twoway_hyper <- list(mu_sd = 2, scale_a = 1, scale_b = 1, scale_e = 0.5, nex_sd = 2)

# Recruitment designs. Per cohort in the order (1,1), (1,2), (1,3), (2,1), ..., (4,3)
# (row = cancer type, column = biomarker group and its therapy):
# rate = patients per time unit; entry = opening time; NA = cell not in the trial.
# Baseline entry times; Platform$events can delay individual cohorts further.
# In both designs therapy 3 opens at t_add, with T2-B3 delayed by the active event.
# 'unbalanced': accrual falls with the tumour type and the biomarker group, as in eBBB, and
# cell (3,3) is not in the trial.
Recruitment <- list(
  'balanced'   = list(rate  = c(1, 1, 1,         1, 1, 1,         1, 1, 1,         1, 1, 1),
                      entry = c(0, 0, t_add,     0, 0, t_add,     0, 0, t_add,     0, 0, t_add)),
  'unbalanced' = list(rate  = c(1, 1, 0.5,       1, 1, 0.5,       0.5, 0.5, NA,    0.5, 0.5, 0.25),
                      entry = c(0, 0, t_add,     0, 0, t_add,     0, 0, NA,        0, 0, t_add)))

# Scenarios: true response rate per basket, in the same order (4 rows of 3).
# The first four are the scenarios of eBBB.
Scenario <- list(
  'global null'          = c(p0, p0, p0,     p0, p0, p0,     p0, p0, p0,     p0, p0, p0),
  'biomarker 1 active'   = c(p1, p0, p0,     p1, p0, p0,     p1, p0, p0,     p1, p0, p0),
  'interaction'          = c(p1, p0, p0,     p1, p0, p0,     p1, p0, p0,     p0, p0, p0),  # biomarker 1, not tumour type 4
  'all active'           = c(p1, p1, p1,     p1, p1, p1,     p1, p1, p1,     p1, p1, p1),
  'tumour type 1 active' = c(p1, p1, p1,     p0, p0, p0,     p0, p0, p0,     p0, p0, p0),
  'one active basket'    = c(p1, p0, p0,     p0, p0, p0,     p0, p0, p0,     p0, p0, p0),
  'tumour type 1 and biomarker 1 active'
                         = c(p1, p1, p1,     p1, p0, p0,     p1, p0, p0,     p1, p0, p0),
  # logit p = logit p0 + tumour effect (0, 1/3, 2/3, 1) + biomarker effect (0, 0.5, 1);
  # rounded, so that basket (1,1) is exactly p0 (a null basket)
  'additive tumour + biomarker'
                         = round(as.vector(t(plogis(qlogis(p0) + outer(c(0, 1, 2, 3) / 3, c(0, 0.5, 1), '+')))), 6),
  'diagonal interaction' = c(p1, p0, p0,     p0, p1, p0,     p0, p0, p1,     p0, p0, p0),
  'mixed active and null'= c(p1, p1, p0,     p1, p0, p0,     p0, p0, p1,     p0, p1, p0),
  'strong heterogeneity' = c(0.05, p0, 0.45, p0, p1, p0,     0.60, p0, 0.05, p1, 0.05, p0))

# Two-way EX/NEX sampler per data state: burn-in, kept draws, chains, and the number of
# data states sampled together (accuracy: Additional_files/docs/two-way-validation.md).
mcmc <- list(burn = 500, keep = 1000, chains = 2, chunk = 150)

# Number of Monte Carlo repeats (trials per simulation cell).
R <- 1000

# Use parallel computing or not.
use_cluster <- TRUE

# Saving: one compressed Results data frame in Result/<horizon>/<run_id>/results.Rdata,
# and one small run.rds with all settings, thresholds and provenance. Cell files are
# checkpoints during the run; FALSE removes these duplicates after successful completion.
# TRUE also retains them in the run's cells/ folder.
keep_cell_files <- FALSE

# Starting seed for reproducibility.
startSeed0 <- 20261126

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

# Type II error bound of the futility e-value (open-ended design only):
# a basket stops for futility when its futility e-value reaches 1/beta = 5.
beta <- 0.20

# Maximum number of patients per basket in the fixed design. The fixed design stops
# a basket at efficacy (E >= 1/alpha) or at n_max, as in eBBB.
n_max <- 30

# Open-ended design (no maximum): the simulation stops a basket at n_cap patients
# only to end the computation; it is then reported as 'open'.
n_cap <- 150

# Time between two analyses. One time unit = one new patient per basket at rate 1.
look_every <- 5

# Grid of baskets, as in eBBB: J tumour types (rows) x L biomarker groups (columns).
J <- 4
L <- 3

# Methods that are compared. To leave a method out, delete (or comment out) its line;
# nothing else needs to change. Adding methods at the end keeps the seeds of the others.
#
# A. E-value methods (framework.tex): sequential; a basket is rejected when its e-value
#    reaches 1/alpha, so the type I error per basket is at most alpha in EVERY scenario.
#    They only differ in the prior the e-value bets with, fitted at every analysis to the
#    data so far and restricted to p > p0:
#   'no borrowing'   Beta(a0, b0) updated with the basket's own data only.
#   'power, equal'   power prior: own data + the data of the baskets with the same tumour
#                    type (weight 0.5) and the same biomarker group (weight 0.5).
#   'power, column'  power prior: own data + the data of the same biomarker group (weight 1).
#   'EX/NEX'         mixture: exchangeable with the same biomarker group (as 'power, column')
#                    or not exchangeable (as 'no borrowing'); prior probability p_ex,
#                    updated by how well each explains the basket's own data.
#   'similarity'     own data + the data of every other basket, weighted by how similar its
#                    response rate looks: (1 - Jensen-Shannon divergence)^epsilon, 0 below tau.
#   'two-way EX/NEX' hierarchical model: logit p = mu + tumour effect + biomarker effect +
#                    noise (EX), or a separate basket (NEX); fitted by MCMC on a grid.
#   'oracle'         bets on the true response rate (p1 for a null basket): a
#                    truth-informed benchmark, not a finite-sample power upper bound.
#   The first five and the oracle are the priors of eBBB (LR_evalue_multiple); the two-way
#   EX/NEX replaces its Stan fit.
#
# B. Comparators (NOT e-values): one analysis per basket at exactly n_fixed patients, no
#    early stopping, in both the fixed and the open-ended run:
#   'frequentist: binomial test'  one-sided exact binomial test of H0: p <= p0 at level
#                                 alpha, per basket.
#   'Bayesian: no borrowing'      reject when P(p > p0 | data) > gamma, Beta(bayes_a0,
#                                 bayes_b0) prior per basket.
#   'Bayesian: EXNEX'             reject when P(p > p0 | data) > gamma under the EXNEX model
#                                 (Neuenschwander et al. 2016) of all baskets, as compared
#                                 in Zhou and Ji (2021, RoBoT; PMID 32061093).
#   gamma: see bayes_threshold below.
# Details: Additional_files/docs/borrowing-methods.md.
Models <- c(
  # A. E-value methods
  'no borrowing',
  'power, equal',
  'power, column',
  'EX/NEX',
  'similarity',
  'two-way EX/NEX',
  'oracle',
  # B. Comparators
  'frequentist: binomial test',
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
# EXNEX of 'Bayesian: EXNEX' (one-way: all baskets exchangeable or not):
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

# Recruitment designs. Per basket in the order (1,1), (1,2), (1,3), (2,1), ..., (4,3)
# (row = tumour type, column = biomarker group):
# rate = patients per time unit; entry = opening time; NA = cell not in the trial.
# 'unbalanced': accrual falls with the tumour type and the biomarker group, as in eBBB,
# cell (3,3) is not in the trial and basket (2,3) opens at time 20.
Recruitment <- list(
  'balanced'   = list(rate  = c(1, 1, 1,      1, 1, 1,      1, 1, 1,      1, 1, 1),
                      entry = c(0, 0, 0,      0, 0, 0,      0, 0, 0,      0, 0, 0)),
  'unbalanced' = list(rate  = c(1, 1, 0.5,    1, 1, 0.5,    0.5, 0.5, NA, 0.5, 0.5, 0.25),
                      entry = c(0, 0, 0,      0, 0, 20,     0, 0, NA,     0, 0, 0)))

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

# The methods, explained (2026-11-30; platform update 2026-12-07)

**Update 2026-12-07.** The grid is now read as a platform (`docs/platform-definition.md`): rows are cancer types,
columns are biomarker groups each with its own targeted therapy, so a column is a basket trial and a row an umbrella
trial. Two methods were added: the hierarchical **EXNEX** e-value method (per therapy) and the **Simon two-stage**
comparator. The fixed design now also stops e-value cohorts for futility, and analyses take place every time unit.
How every method is computed, and the checks against MCMC: `docs/method-computation-2026-12-07.md`.

## Overview

The study compares two kinds of methods.

* **A. Eight e-value methods.** They are sequential, with default analyses every time unit. The primary test ends
  at efficacy, e-value futility (the default in both horizons), or an administrative limit: `n_max` in the fixed
  design, `n_cap` in the open design, or a scheduled closure. They differ only in the bet.
  Their type I error per basket is at most 5% under the conditional null assumptions below.
* **B. Four comparators.** These comprise the exact binomial test, Simon's two-stage design, and two Bayesian tests.
  The binomial and Bayesian tests require the full `n_fixed = 30` quota to reject; Simon uses stages of 10 and 29.
  Scheduled closures and sample caps can end a cohort before its required quota, yielding administrative nonrejection.

After the first efficacy rejection, the configured expansion can recruit additional patients at an increased
rate. The original decision stays fixed; reports separate primary, expansion and total sample size. The current
calendar and expansion settings are described in `platform-definition.md`.

In the figures and tables every method name starts with its type: "E-value |", "Frequentist |" or "Bayesian |".
The shape of the symbols shows the type too: circle, triangle or square.

## A. The e-value methods

The eight methods in this section are e-value tests. None rejects because a posterior probability is high.

**How every basket is tested:**
1. Per basket, the null hypothesis is H0: p ≤ p0 (p0 = 0.10).
2. At each analysis while its primary test is undecided, the e-value of a basket is multiplied by a *betting factor* for the patients of the new block.
   The factor compares the likelihood of these patients under a prior for p (restricted to p > p0) with the
   likelihood under p0.
3. The prior is fixed before the block's patients are seen. It is the *bet*: it says which response rates above p0
   we expect.
4. A basket is rejected when its e-value reaches 1/alpha = 20.

**Why the type I error holds for every method.** It is at most alpha = 0.05 per null basket, at any time and with any
stopping rule, provided its response probability conditional on the available past is at most p0. Each bet must be
a normalized nonnegative prior supported on p > p0, fixed before its block is seen. The simulation's independent
Bernoulli outcomes satisfy the conditional assumption. How the prior was built otherwise affects efficiency.

**What the methods differ in: only the bet.** Bayesian modelling enters only there. Each method fits a Bayesian
model to the data so far, its own basket and (except "no borrowing") the other baskets. Its posterior for the
basket is used as the next prior. Fits occur initially and at scheduled looks that need a future primary-test
prior or summaries for a newly decided cohort. Expansion-only looks after every primary decision need no fit.
* **A good bet** (close to the true rate when the basket is active) makes the e-value grow faster: higher power,
  fewer patients.
* **A bad bet** (e.g. borrowing from baskets that differ) only costs power or patients. It never costs type I error
  control.

None of the eight e-value methods rejects on a posterior probability. The posterior-probability rules in section B
need fixed-sample calibration (exact for no borrowing, simulated for EXNEX) and have no anytime guarantee.

Both horizons use a second e-value per basket for futility by default; the fixed design also permits `futility_rule = 'none'`.
It tests H: p ≥ p1 (p1 = 0.30), using
the same posterior restricted to p < p1. A basket stops for futility when that e-value reaches 1/beta = 5.
For a basket whose conditional response probability is at least p1, the probability of such a futility stop is at
most beta. This does not guarantee 80% rejection by the simulation cap; baskets still open at `n_cap` are unresolved.

## The priors (bets)

The grid has 4 tumour types (rows, T1–T4) and 3 biomarker groups (columns, B1–B3). "Data" means the responses y and
patients n so far. All Beta priors start from Beta(1, 1), i.e. uniform.

| Name in the code | Name in the figures | What it borrows from | How |
|---|---|---|---|
| `no borrowing` | No borrowing | nothing | Beta(1 + y, 1 + n − y): the basket's own data only. This is the reference. |
| `power, equal` | Power prior: tumour type + biomarker | same tumour type **and** same biomarker group | The neighbours' responses and non-responses are added to the basket's own, at half weight (0.5). |
| `power, column` | Power prior: biomarker group | same biomarker group only | The data of the same biomarker group are added at full weight (1). This assumes the biomarker drives the response. |
| `EX/NEX` | EX/NEX, conjugate (eBBB): therapy | same biomarker group (therapy), if the basket fits | A mixture of two bets: EX (as "power, column") and NEX (as "no borrowing"), each with prior probability 0.5. The weights are updated by how well each explains the basket's own data, so a basket that looks different stops borrowing. **A simplification of EXNEX:** there is no hierarchical model (no μ, τ); EX pools the other cohorts' raw data at weight 1. Closed form, so no MCMC is needed. |
| `EXNEX` | EXNEX (hierarchical): therapy | the other cancer types of the same therapy | The EXNEX model of Neuenschwander et al. (2016), fitted separately per therapy (column): EX logit p ~ N(μ, τ²) with μ ~ N(logit p0, 10²), τ ~ HN(1); NEX logit p ~ N(logit 0.2, 2.5²); P(EX) = 0.5 (`bayes_exnex`). Numerical integration over a (μ, τ) grid at the required fits described above. Historical JAGS checks used matched prior truncations; their scope is stated below. |
| `similarity` | Similarity weights (JSD) | every other basket, by similarity | Each other basket's data are added with weight (1 − JSD)². JSD is the Jensen–Shannon divergence between the two baskets' own Beta posteriors: 0 if they look identical, 1 if completely different. Weights below 0.3 are set to 0. Baskets that *look* alike are pooled, whatever their row or column. |
| `two-way EX/NEX` | Two-way EX/NEX | tumour type **and** biomarker, as a model | A hierarchical model on the logit scale (details below). Fitted by MCMC on a grid. This is our own model; it replaces the Stan fit of eBBB. |
| `oracle` | Oracle (true rate) | the truth | Bets exactly on the true rate of an active basket, and on p1 for a null basket. This truth-informed benchmark is unavailable in practice and is not an upper bound on finite-horizon power. |

**Scope of the JAGS comparison.** The historical replay used production-generated histories and matched
truncated prior targets. EXNEX terminal efficacy labels agreed in 24 of 24 cohorts, while first efficacy/futility
actions and their times agreed in 22 of 24. The corresponding two-way counts were 23 of 24 and 21 of 24. These
are limited numerical checks of the earlier policy, which ended recruitment at the primary decision; they do
not establish full policy equivalence or validate the current expansion policy. See
`method-computation-2026-12-07.md`, section E, for the discrepancies and incomplete replay paths.

**Two-way EX/NEX model.**
* **EX (exchangeable):** logit p = μ + a(tumour type) + b(biomarker group) + ε.
* **NEX (not exchangeable):** logit p is a separate draw.
* **Hyperparameters, as in eBBB:**
  * μ ~ N(logit p0, 2²);
  * sd(a) and sd(b) ~ half-normal(1);
  * sd(ε) ~ half-normal(0.5);
  * NEX: N(logit p0, 2²);
  * P(EX) = 0.5.

**Origin.**
* No borrowing, the two power priors, EX/NEX, similarity and the oracle are the priors of eBBB (T. Jacobs, code
  `LR_evalue_multiple`).
* EX/NEX is the conjugate version in eBBB's code; it borrows from the biomarker group only.
* Code: `engine_ebbb()` and `engine_twoway()` in `additional_functions.R`. Agreement with eBBB:
  `docs/ebbb-alignment.md`.

## B. The comparators (not e-values)

They use the same enrolled-patient prefixes as the e-value methods, from the same seed. Binomial and Bayesian
tests have a primary quota of 30; Simon pauses at 10 for its first analysis and, if it continues, recruits to 29.
An incomplete required quota gives an administrative nonrejection. The exact operating characteristics below
describe the full planned design without administrative truncation; optional expansion preserves its decision.

| Name in the code | Name in the figures | Primary decision with the full planned quota |
|---|---|---|
| `frequentist: binomial test` | Frequentist \| Exact binomial test | One-sided exact binomial test of H0: p ≤ p0 at α = 0.05, per basket. It rejects from 7 of 30 responses; the exact type I error is 2.6%. |
| `frequentist: Simon two-stage` | Frequentist \| Simon two-stage (1/10, 5/29) | Simon's (1989) optimal design for p0 = 0.1, p1 = 0.3, α = 0.05, β = 0.2, the same in every cohort. Pause after 10 patients for the next analysis: stop for futility with ≤ 1 response; otherwise resume recruitment to 29 and reject with > 5 responses at the next analysis. Exact type I 4.7%, power 80.5%, E[n \| p0] = 15.0. |
| `Bayesian: no borrowing` | Bayesian \| No borrowing, Beta(1, 1) | Posterior Beta(1 + y, 1 + 30 − y) per basket. It rejects when P(p > p0 \| data) > γ. |
| `Bayesian: EXNEX` | Bayesian \| EXNEX | EXNEX model (Neuenschwander et al., 2016) of all baskets at once, as compared in Zhou and Ji (2021, RoBoT, *Biostatistics* 22:897–912, PMID 32061093). It rejects when P(p > p0 \| data) > γ. |

**EXNEX model** (`bayes_exnex` in `setting.R`).
* One-way: all baskets may be exchangeable, ignoring tumour type and biomarker.
* EX: logit p ~ N(μ, τ²), with μ ~ N(logit p0, 10²) and τ ~ half-normal(1).
* NEX: logit p ~ N(logit 0.2, 1/0.2 + 1/0.8).
* P(EX) = 0.5.
* `engine_oneway()` uses deterministic quadrature, not MCMC. The implemented grid truncates μ to [-8, 4]
  (step 0.15), τ to 0.05, 0.15, ..., 3.95, and logit p to approximately [-10, 6] (step 0.05), normalizing the
  normal cell probabilities on that support. It is an approximation to the continuous-prior model; the broad
  μ prior has substantial mass outside the grid. Earlier JAGS comparisons and support/spacing sensitivity
  checks concern numerical accuracy, not exact equality to an untruncated model.

**Threshold γ** (`bayes_threshold` in `setting.R`).
* The default is `'calibrate'`: γ is chosen to target per-basket type I error α = 0.05. This is done once per
  recruitment design, before the simulation, and written to
  `Result/<horizon>/<run_id>/thresholds.csv`.
  * `Bayesian: no borrowing` is calibrated exactly. With the full-precision γ ≈ 0.9694368793642931 and strict `>`,
    it makes the **same decisions as the exact binomial test** (reject from 7 of 30). Its per-basket type I error
    is therefore at most α in every configuration of the other baskets. Keep automatic calibration: manually
    entering the rounded γ = 0.9694 would include 6 of 30 and raise the type I error to 7.3%.
  * `Bayesian: EXNEX` is calibrated by simulating 10,000 global-null trials (`n_calibration`) with the actual
    primary counts allowed by the calendar and caps. The historical 12-basket full-quota calibration gave
    γ ≈ 0.89 and controlled the pooled empirical rejection fraction. With unequal scheduled counts, the common
    threshold is the maximum of the per-eligible-cohort cutoffs, so each eligible cohort's empirical rejection
    fraction is at most α in those calibration trials. This is not an
    exact population guarantee: assess error in independent trials, with Monte Carlo uncertainty that accounts
    for dependence among baskets within each trial.
* **EXNEX targets the global null only.** In mixed scenarios a null basket next to active ones can exceed α.
  Global-null calibration also does not provide strong FWER control across mixed configurations.
* **A fixed threshold instead.** Set `bayes_threshold <- 0.95`. Without calibration, `Bayesian: no borrowing` then
  rejects from 6 of 30, with a type I error of 7.3%.

**Decision time.**
* The binomial test and Bayesian no borrowing decide at the next global analysis after their own quota or
  administrative end. Recruitment pauses once the quota is reached.
* Simon pauses at its first quota until the stage-1 analysis; if it continues, stage-2 recruitment starts then.
* Eligible Bayesian EXNEX cohorts decide at a common final analysis after every cohort has reached its quota or
  administrative end. Incomplete cohorts receive an administrative nonrejection at their own next analysis.
* Both horizons include the comparators. Their results coincide when the calendar, seeds, thresholds and usable
  primary quotas coincide; a smaller testing or simulation cap can change eligibility and calibration.

## Leaving methods out

* **Before a run:** delete (or comment out) a method's line in `Models` (`setting.R`). Methods added at the end keep
  the seeds of the other methods.
* **After a run:** set `models_to_plot` in `create_plots.R` to show only some methods in the figures and tables.

## How to read the comparisons

* **Type I error per basket** is at most 0.05 for all eight e-value methods under the stated conditional null.
  Simulated rejection fractions fluctuate around their population values; report their Monte Carlo uncertainty.
* **FWER** (at least one false rejection in the trial) is not controlled at 5%. Multiple null baskets create
  additional opportunities for a false rejection.
  The oracle's ranking is an empirical result, not a universal ordering of FWER or power.
* **Power and sample size.** The futility bound is P(futility stop) ≤ beta for p ≥ p1. Without scheduled closures,
  at a finite simulation cap, P(reject by cap) ≥ 1 − beta − P(still open at cap); an 80% eventual-power statement
  additionally requires almost-sure resolution. Scheduled closures without a boundary crossing add another
  source of nonrejection. Compare power, primary/expansion/total patient counts and administrative endings together.
  In the fixed design (primary cap 30 per cohort), a better bet may improve power. The exact binomial/Bayesian no-borrowing tests
  have attained error 2.58% at p0, while EXNEX targets 5%; power differences also reflect that error-rate difference.
* **Futility.** When e-value futility is enabled, borrowing also changes the futility bet. If neighbours pull the estimate
  towards p1, the futility e-value grows more slowly. Baskets then run longer, which costs patients but finds more
  active baskets.

## Possible extensions

These are not implemented. The storage (`results.Rdata`) and `create_plots.R` work for any number of methods and
scenarios.
* Calibrating the Bayesian comparators to the FWER instead of the per-basket type I error.
* A two-way EXNEX Bayesian comparator.
* Sensitivity to the two-way hyperparameters, and two-way variants (row only, column only).

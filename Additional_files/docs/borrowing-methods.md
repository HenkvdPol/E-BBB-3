# The methods, explained (2026-11-30)

## Overview

The study compares two kinds of methods.

* **A. Seven e-value methods.** They are sequential: analyses every 5 time units, and a basket stops at E ≥ 20 or at
  `n_max`. They differ only in the bet. Their type I error per basket is at most 5% in every scenario, by
  construction.
* **B. Three comparators.** They are **not** e-values. Each basket is analysed once, at exactly `n_fixed = 30`
  patients, with no interim analyses and no early stopping:
  * a frequentist test;
  * two Bayesian tests.

In the figures and tables every method name starts with its type: "E-value |", "Frequentist |" or "Bayesian |".
The shape of the symbols shows the type too: circle, triangle or square.

## A. The e-value methods

Every method in the study is an e-value test. None of them rejects because a posterior probability is high.

**How every basket is tested:**
1. Per basket, the null hypothesis is H0: p ≤ p0 (p0 = 0.10).
2. At each analysis, the e-value of a basket is multiplied by a *betting factor* for the patients of the new block.
   The factor compares the likelihood of these patients under a prior for p (restricted to p > p0) with the
   likelihood under p0.
3. The prior is fixed before the block's patients are seen. It is the *bet*: it says which response rates above p0
   we expect.
4. A basket is rejected when its e-value reaches 1/alpha = 20.

**Why the type I error holds for every method.** It is at most alpha = 0.05 per basket, at any time and with any
stopping rule. The only condition is that the prior is fixed before the block is seen. How the prior was built does
not matter.

**What the methods differ in: only the bet.** Bayesian modelling enters only there. Each method fits a Bayesian
model to the data so far, its own basket and (except "no borrowing") the other baskets. Its posterior for the
basket is used as the next prior.
* **A good bet** (close to the true rate when the basket is active) makes the e-value grow faster: higher power,
  fewer patients.
* **A bad bet** (e.g. borrowing from baskets that differ) only costs power or patients. It never costs type I error
  control.

None of the seven e-value methods rejects on a posterior probability. Such a rule needs calibration by simulation
and has no anytime guarantee; the Bayesian comparators of section B are of this kind.

The open-ended design also uses a second e-value per basket, for futility. It tests H: p ≥ p1 (p1 = 0.30), using
the same posterior restricted to p < p1. A basket stops for futility when that e-value reaches 1/beta = 5.

## The seven priors (bets)

The grid has 4 tumour types (rows, T1–T4) and 3 biomarker groups (columns, B1–B3). "Data" means the responses y and
patients n so far. All Beta priors start from Beta(1, 1), i.e. uniform.

| Name in the code | Name in the figures | What it borrows from | How |
|---|---|---|---|
| `no borrowing` | No borrowing | nothing | Beta(1 + y, 1 + n − y): the basket's own data only. This is the reference. |
| `power, equal` | Power prior: tumour type + biomarker | same tumour type **and** same biomarker group | The neighbours' responses and non-responses are added to the basket's own, at half weight (0.5). |
| `power, column` | Power prior: biomarker group | same biomarker group only | The data of the same biomarker group are added at full weight (1). This assumes the biomarker drives the response. |
| `EX/NEX` | EX/NEX: biomarker group | same biomarker group, if the basket fits | A mixture of two bets: EX (as "power, column") and NEX (as "no borrowing"), each with prior probability 0.5. The weights are updated by how well each explains the basket's own data, so a basket that looks different stops borrowing. |
| `similarity` | Similarity weights (JSD) | every other basket, by similarity | Each other basket's data are added with weight (1 − JSD)². JSD is the Jensen–Shannon divergence between the two baskets' own Beta posteriors: 0 if they look identical, 1 if completely different. Weights below 0.3 are set to 0. Baskets that *look* alike are pooled, whatever their row or column. |
| `two-way EX/NEX` | Two-way EX/NEX | tumour type **and** biomarker, as a model | A hierarchical model on the logit scale (details below). Fitted by MCMC on a grid. This is our own model; it replaces the Stan fit of eBBB. |
| `oracle` | Oracle (true rate) | the truth | Bets exactly on the true rate of an active basket, and on p1 for a null basket. This is the best possible bet, but unattainable: a benchmark, not a method. |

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

They use the same patients as the e-value methods: the first 30 of every basket, from the same seed.

| Name in the code | Name in the figures | Decision at 30 patients per basket |
|---|---|---|
| `frequentist: binomial test` | Frequentist \| Exact binomial test | One-sided exact binomial test of H0: p ≤ p0 at α = 0.05, per basket. It rejects from 7 of 30 responses; the exact type I error is 2.6%. |
| `Bayesian: no borrowing` | Bayesian \| No borrowing, Beta(1, 1) | Posterior Beta(1 + y, 1 + 30 − y) per basket. It rejects when P(p > p0 \| data) > γ. |
| `Bayesian: EXNEX` | Bayesian \| EXNEX | EXNEX model (Neuenschwander et al., 2016) of all baskets at once, as compared in Zhou and Ji (2021, RoBoT, *Biostatistics* 22:897–912, PMID 32061093). It rejects when P(p > p0 \| data) > γ. |

**EXNEX model** (`bayes_exnex` in `setting.R`).
* One-way: all baskets may be exchangeable, ignoring tumour type and biomarker.
* EX: logit p ~ N(μ, τ²), with μ ~ N(logit p0, 10²) and τ ~ half-normal(1).
* NEX: logit p ~ N(logit 0.2, 1/0.2 + 1/0.8).
* P(EX) = 0.5.
* It is computed exactly on a grid by `engine_oneway()`, which was validated against JAGS earlier.

**Threshold γ** (`bayes_threshold` in `setting.R`).
* The default is `'calibrate'`: γ is chosen under the global null (every p = p0) so that the type I error per basket
  is at most α = 0.05 there. This is done once per recruitment design, before the simulation, and written to
  `Result/<horizon>/thresholds.csv`.
  * `Bayesian: no borrowing` is calibrated exactly. γ = 0.9694, which makes the **same decisions as the exact
    binomial test** (reject from 7 of 30). With a flat prior, a calibrated Bayesian test is the exact test.
  * `Bayesian: EXNEX` is calibrated by simulating 10,000 global-null trials (`n_calibration`). With 12 baskets,
    γ ≈ 0.89.
* **The guarantee holds in the global null only.** In other scenarios a borrowing Bayesian test can exceed α for a
  null basket next to active ones. This is the main contrast with the e-value methods.
* **A fixed threshold instead.** Set `bayes_threshold <- 0.95`. Without calibration, `Bayesian: no borrowing` then
  rejects from 6 of 30, with a type I error of 7.3%.

**Decision time.**
* The frequentist test decides for each basket at its own 30th patient.
* The Bayesian tests decide for all baskets together, when the last basket reaches 30 patients.
* The comparators run in both the fixed and the open-ended run with the same results, so both figure sets show them.

## Leaving methods out

* **Before a run:** delete (or comment out) a method's line in `Models` (`setting.R`). Methods added at the end keep
  the seeds of the other methods.
* **After a run:** set `models_to_plot` in `create_plots.R` to show only some methods in the figures and tables.

## How to read the comparisons

* **Type I error per basket** is at most 0.05 for all seven by construction. Differences are below 0.05 and say how
  conservative each bet is for null baskets.
* **FWER** (at least one false rejection in the trial) is not controlled. It grows with the number of null baskets.
  The oracle has the highest FWER: it bets on p1 for every null basket, which is the most powerful bet against p0.
* **Power and sample size.** In the open-ended design the two stopping rules keep the power at p1 at 1 − beta = 0.8
  or more (about 0.9 in the study) for every method. A better bet shows mainly as *fewer patients*. In the fixed design (at most 30 per basket) it shows as *more power*.
* **Futility.** In the open-ended design, borrowing also changes the futility bet. If neighbours pull the estimate
  towards p1, the futility e-value grows more slowly. Baskets then run longer, which costs patients but finds more
  active baskets.

## Possible extensions

These are not implemented. The storage (`results.Rdata`) and `create_plots.R` work for any number of methods and
scenarios.
* Calibrating the Bayesian comparators to the FWER instead of the per-basket type I error.
* A two-way EXNEX Bayesian comparator.
* Sensitivity to the two-way hyperparameters, and two-way variants (row only, column only).

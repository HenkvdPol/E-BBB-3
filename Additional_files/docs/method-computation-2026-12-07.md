# How every method is computed, and is EX/NEX simplified? (2026-12-07)

> **Scope after the calendar/expansion update.** The measurements below describe the earlier policy, which stopped recruitment at the primary decision. They do not validate or time the new post-rejection expansion and calendar policy. The saved JAGS replay compares factors on production-generated histories; it is not a complete simulation of a separate JAGS decision policy. The corrected decision accounting is stated below. New-policy checks and their execution status are documented in `platform-definition.md`.

**Question (researcher).** The simulation is quite fast. Is EX/NEX simplified? It should use MCMC at every iteration,
which should take long with 2000 resamples. Check how every method is computed and validate it.

**Script.** `Rscript Additional_files/validation/method_computation_checks.R` (about 25 min on 2 cores; `--quick`
leaves out D and E; `--skip-A` reuses the saved section A). Results in `Additional_files/validation/results/`:
`method_computation_checks.csv` (every check), `method_computation_fits.csv` (section A),
`method_computation_states.csv` (B–D) and `method_computation_paths.csv` (E). Run time estimate:
`validation/timing_platform.R` (`timing_platform_*.csv`).

## Short answer

1. **Yes, the e-value method `EX/NEX` is a simplification.** It is the *conjugate* EX/NEX of eBBB: a mixture of two Beta
   priors per basket. EX pools the raw data of the other cohorts of the same therapy (column) at weight 1; NEX is the
   basket's own data. There is no hierarchical model, so no μ or τ. Its posterior is exact in closed form, which is why
   it needs no MCMC and takes seconds.
   * It differs clearly from the hierarchical EXNEX of Neuenschwander et al. (2016). For the same data, P(p > p0 | data)
     differed by up to 0.39 (one active cohort among three null ones) and 0.47 (early data) (section B).
2. **The hierarchical model is now in the study as the new e-value method `EXNEX`.** It is Neuenschwander's one-way
   EXNEX, fitted separately per therapy (a basket trial in the platform), with the hyperparameters of `bayes_exnex`.
   * In the historical refit schedule studied below, it was refitted at every analysis by numerical integration over a (μ, τ) grid instead of MCMC. The expanded policy's conditional fitting schedule is described in item 4.
   * Quadrature approximates the posterior of the implemented, truncated model without Monte Carlo sampling error; finite grids still introduce approximation error. A JAGS comparison targets the same model only when its truncations and priors are matched (section C).
   * With a new JAGS fit at every analysis on the saved histories, median |Δ log factor| was 0.003 per block and the largest terminal |Δ log E| was 0.09. Terminal efficacy labels agreed in 24 of 24 cohorts; first efficacy/futility actions **and their times** agreed in 22 of 24 (section E).
3. **The historical two-way EX/NEX refit schedule ran MCMC at every analysis**, for every distinct platform data state of every trial
   (section A). The expanded policy's conditional fitting schedule is described in item 4. The sampler is vectorised and Rao–Blackwellised:
   * all data states and chains of an analysis are sampled together (150 states per batch) in one loop of
     2 × (500 + 1000) iterations;
   * the cohort-level θ and the EX indicator are summed out on the grid.
   At R = 60 and analyses every time unit, one balanced cell ran 51 fits and **2,680 MCMC runs of 3,000 iterations
   (8.0 million iterations)**. At R = 2000 that is about 90,000 MCMC runs per cell. Against JAGS at every analysis it
   gives the same terminal efficacy labels in 23 of 24 cohorts; first efficacy/futility actions and their times agree in 21 of 24. The terminal efficacy difference is a cohort ending at log E = 3.11 (production)
   against 2.99 (JAGS), with log 20 = 3.00 (section E).
4. **Historical fitting accounting:** the earlier run recorded a posterior-engine call at each analysis (section A). One call can fit many distinct trial states; trials with identical data share a fit. At R = 60, 89–97% of the states per call were distinct. The expanded simulator refits when an undecided test needs a future prior or a new decision needs its summaries; an expansion-only look after all primary decisions does not need another fit. Shared stochastic fits are part of the randomized policy and can couple simulation replicates; uncertainty across independently seeded fitting batches remains a separate validation question.
5. **The run time grows ~5× with one time unit between analyses.** For the fixed design at R = 2000: about
   **40 CPU hours**, two-way EX/NEX 33 h, EXNEX 4 h. That is about 6 hours of wall time on 8 cores, and the longest cell
   takes about 2.2 h (two-way, unbalanced, all active). The open-ended design: about 51 CPU hours, 7.3 h on 8 cores.
   See "Run time" below.

## Every method: model, computation, refit and check

| Method | Model | Computation | Historical refit schedule | MCMC | Checked against |
|---|---|---|---|---|---|
| E-value \| no borrowing | Beta(1, 1) and own data | closed form (Beta on the grid) | yes | no (not needed) | closed forms (`test_ebbb.R`, audit A) |
| E-value \| power, equal / power, column | Beta with the neighbours' data at fixed weights | closed form | yes | no | closed forms |
| E-value \| EX/NEX (conjugate, eBBB) | mixture of EX = Beta(1 + column data) and NEX = Beta(1, 1), both updated with own data | closed form: exact mixture weights from beta-binomial likelihoods | yes | no | JAGS of the same model (B); eBBB's closed forms (2e-4, `ebbb-alignment.md`) |
| E-value \| EXNEX (hierarchical, **new**) | Neuenschwander et al. (2016) per therapy: EX logit p ~ N(μ, τ²), μ ~ N(logit p0, 10²), τ ~ HN(1); NEX N(logit 0.2, 2.5²); P(EX) = 0.5 | quadrature over 81 × 40 (μ, τ) points; θ and δ summed out on the grid | yes | no (equivalent, exact up to the grid) | JAGS (C), JAGS at every analysis (E) |
| E-value \| similarity | Beta with JSD-weighted data | closed form (JSD by a 200-point rule) | yes | no | eBBB's closed forms |
| E-value \| two-way EX/NEX | logit p = μ + a(type) + b(therapy) + ε (EX), or NEX; eBBB's hyperparameters | Metropolis-within-Gibbs for (μ, a, b, σ's), 2 chains × (500 + 1000), θ Rao–Blackwellised on the grid | yes | **yes**, every distinct data state | JAGS (D, `two-way-validation.md`), JAGS at every analysis (E) |
| E-value \| oracle | point mass at the true rate (p1 for a null cohort) | exact | yes (constant) | no | closed forms |
| Frequentist \| binomial test | exact binomial at n = 30 | exact | one analysis | no | hand (audit B) |
| Frequentist \| Simon two-stage (**new**) | Simon's optimal 1/10, 5/29 per cohort | exact | at n1 and n | no | Simon (1989) table (`test_platform.R`, `legacy/checks/simon_check.R`), exact OC |
| Bayesian \| no borrowing | Beta(1, 1) at n = 30 | closed form | one analysis | no | equal to the binomial test |
| Bayesian \| EXNEX (all cohorts) | one-way EXNEX of all 11–12 cohorts at n = 30 | quadrature over (μ, τ) | one analysis | no | JAGS (C) |

## What the checks found

**A. Accounting** (balanced, mixed active and null, R = 20 and 60, `method_computation_fits.csv`).

| | analyses every 5 time units | every time unit |
|---|---|---|
| fits per cell (all 8 e-value methods) | 11 | 51 |
| two-way MCMC runs at R = 60 (iterations) | 582 (1.7 M) | 2,680 (8.0 M) |
| distinct data states per fit / trials | 0.97 | 0.89 |
| two-way minutes per cell at R = 2000 (here, 2 cores) | 12.7 | 64.5 |
| EXNEX minutes per cell at R = 2000 | 2.0 | 8.4 |

**B. Conjugate EX/NEX (eBBB).** Six data states of one therapy with 4 cancer types, including an empty new cohort.
* **Production against JAGS of the same conjugate model:** every summary is within 4 Monte Carlo SE of JAGS plus a grid
  tolerance. The largest differences: P(EX) 0.009, restricted mean 0.007.
* **Against the hierarchical EXNEX, the largest difference of P(p > p0 | data) per state:**
  * null 0.12; one active 0.39; all active 0.00; heterogeneous 0.33; early 0.47; a new arm 0.19.
  * In other words, the conjugate EX/NEX is a different (simpler) model, not an approximation of EXNEX.

**C. Hierarchical EXNEX by quadrature against JAGS** (4 chains × 25,000).
* Within 4 Monte Carlo SE plus grid tolerance for every summary, every basket and every state. The largest
  differences: restricted mean 0.003; P(EX) 0.010; log factor 2/5 0.017.
* The 12-cohort comparator `Bayesian: EXNEX`: P(p > p0) within 0.002 of JAGS.
* **Prior truncation (a specification point, not a computation error).** The quadrature grid truncates μ to [-8, 4]
  and τ to [0, 4]. With μ ~ N(logit 0.1, 10²) about half of the prior mass of μ lies outside [-8, 4]. Against JAGS
  with untruncated priors, the restricted mean differs by up to 0.034 and P(p > p0) by up to 0.054, in the early and
  heterogeneous states. This affects both the e-value EXNEX and the `Bayesian: EXNEX` comparator. Decision needed:
  see "Open points".

**D. Two-way EX/NEX against JAGS, current code** (4 chains × 25,000), two states including an empty new therapy.
* The largest differences: restricted mean 0.010; P(p > p0) 0.026; log factor 2/5 0.020.
* This is consistent with the earlier validation (`two-way-validation.md`), whose differences were explained by the
  production sampler's Monte Carlo error.

**E. MCMC at every analysis.** Two simulated platforms; at every analysis a new JAGS fit (2 × 5,000) to the same data,
restricted to (p0, 1] (framework eq. mc). For each block, the factor of the same block is recomputed.

| | blocks | median \|Δ log factor\| | 95th percentile | terminal \|Δ log E\| (largest) | same terminal efficacy label | same first action and time |
|---|---|---|---|---|---|---|
| EXNEX | 399 | 0.003 | 0.020 | 0.09 | 24 of 24 | 22 of 24 |
| two-way EX/NEX | 383 | 0.005 | 0.034 | 0.16 | 23 of 24 | 21 of 24 |

The five first-action/time discrepancies comprise two EXNEX and three two-way cohorts, including four discrepancies involving futility. If production stopped before the JAGS replay crossed either boundary, the saved path cannot establish JAGS's later action or time. Consequently these data support a limited numerical comparison, not full policy equivalence. A paired simulation that follows each method after its own first disagreement is still needed for a policy-level comparison.

## Run time of the platform study (look_every = 1)

`Rscript Additional_files/validation/timing_platform.R <fixed|open> 8`. The cost of a model is a + b × (data states)
per fit (section A). The number of fits and of distinct states per cell is counted for every recruitment design and
scenario with no borrowing (R = 200). The wall time follows the order in which `simulate.R` hands out the 264 cells
to 8 workers, plus about 5 minutes of comparator calibration. Measured on this 2-core computer
(`timing_platform_total_<horizon>.csv`, per cell `timing_platform_cells_<horizon>.csv`).

| | fixed, R = 1000 | fixed, R = 2000 | open, R = 1000 | open, R = 2000 |
|---|---|---|---|---|
| two-way EX/NEX (CPU h) | 17.0 | 33.3 | 21.8 | 42.3 |
| EXNEX | 2.1 | 4.2 | 2.7 | 5.3 |
| similarity | 0.9 | 1.7 | 1.1 | 2.1 |
| the other five e-value methods | 0.4 | 0.9 | 0.5 | 0.9 |
| **total CPU hours** | **20** | **40** | **26** | **51** |
| longest cell | 1.1 h | 2.2 h | 1.6 h | 3.1 h |
| **wall time on 8 cores** | **3.1 h** | **5.9 h** | **3.8 h** | **7.3 h** |

* **The unbalanced design** has 141 analyses per cell in the fixed design (51 balanced), because cohort T4-B3
  (rate 0.25) opens at t_add = 20 and can run to t = 140; in the open design up to about 270.
* `sim.slurm` runs both horizons as two array tasks of 8 cores at the same time, so the whole study takes about the
  longer of the two: **about 4 h at R = 1000 and about 7–8 h at R = 2000**. The 2-day limit of `sim.slurm` is ample.
* **Accuracy.** The earlier R = 2000 run (look_every = 5) was predicted at 65–90 minutes from this computer's timings
  and took 75 minutes on the cluster, so the per-core speed is similar. Section A ran while another job used the
  second core, which makes these estimates a little pessimistic. The open-ended estimate is the least certain: its
  lookup tables grow beyond n = 30, which the cost per fit does not include. A range of ±30% is reasonable.

## The papers, re-read

* **Neuenschwander et al. (2016).** EXNEX is hierarchical: EX logit p ~ N(μ, τ²) with priors on μ and τ, NEX a
  weakly informative prior per stratum. In their simulation study, NEX is N(logit 0.2, 2.5²), which is exactly our
  unit-information NEX at p̄ = 0.2. They use two EX components (μ ~ N(logit 0.1, 3.18²) and N(logit 0.3, 1.94²)) with
  weights 0.25, 0.25, 0.5. We use one EX component with μ ~ N(logit p0, 10²) and weight 0.5. Computation in their paper
  and in `bhmbasket` is MCMC. For a specified one-way EXNEX model, sufficiently accurate quadrature over (μ, τ) can replace MCMC; the present finite grids and prior truncations must be included in that specification and checked for sensitivity.
* **eBBB (T. Jacobs).** Its `exnex_prior` is the conjugate simplification described above; its two-way model is
  fitted with Stan every 5 platform outcomes. Our two-way grid sampler replaces that Stan fit; our conjugate EX/NEX
  equals eBBB's within 2e-4 (`ebbb-alignment.md`).
* **Zhou and Ji (2021, RoBoT).** Their EXNEX comparison uses μ0 ~ N(0, 5), σ0² ~ TrN(0, 100) on (0.001, ∞), NEX
  N(logit q0, 1/0.15), a two-stage design with an interim futility rule, and rjags (10,000 iterations after 5,000
  burn-in). Our `Bayesian: EXNEX` has other hyperparameters, one analysis at n = 30 and no interim analysis. It is
  "an EXNEX comparator as in the comparisons of Zhou and Ji", not their exact specification.
* **Daniells et al. (2025, adding baskets to an EXNEX trial).** With posterior-probability decisions, the type I
  error of new baskets can be badly inflated (up to about 30% under global-null calibration in one of their
  scenarios). The e-value guarantee holds for added cohorts by construction; the exact checks for an added arm next
  to extreme neighbours are in `platform_definition_checks.R` (D9).

## Open points (for decision)

1. **The μ prior of EXNEX.** μ ~ N(logit p0, 10²) on a grid truncated to [-8, 4] is effectively a flat prior on
   [-8, 4]. Options:
   * keep it as is, and describe it as such;
   * use Neuenschwander's μ ~ N(logit 0.1, 3.18²), which is barely truncated;
   * widen the grid.
   The comparator `Bayesian: EXNEX` and its calibrated γ change with this choice.
2. **`Bayesian: EXNEX` pools all therapies.** In the platform reading, EXNEX belongs within a therapy (a basket trial),
   like the new e-value `EXNEX`. The `engine_by_group()` function would allow a per-therapy comparator.
3. **Keep or drop the conjugate EX/NEX.** It is eBBB's method (kept for the comparison with eBBB), now labelled
   "conjugate (eBBB)" in the figures.

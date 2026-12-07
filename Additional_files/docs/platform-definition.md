# The platform-trial definition in the simulation (2026-12-07)

## The definition (researcher, 2026-12-07)

> Basket trials evaluate a single targeted therapy across multiple cancer types that share the same molecular
> alteration, whereas umbrella trials test different targeted therapies within a single cancer type by assigning
> patients to treatment arms based on distinct molecular subtypes. Platform trials extend these concepts through an
> adaptive framework that can simultaneously evaluate multiple therapies administered on different biomarkers and
> dynamically add, modify, or discontinue treatment arms as evidence emerges and typically also introduces a
> statistical model that allows expanding cohorts with response whereas cohorts without effect can be closed early.

`framework.tex` keeps one hypothesis test per basket (cohort). The definition is now Definition 1 there, with a
remark that adding, expanding and closing cohorts leaves the per-cohort guarantee intact.

## How each part is implemented and checked

Script: `Rscript Additional_files/validation/platform_definition_checks.R` (about 20 min; `--quick` without the
two-way model). Result: **48 PASS, 0 FAIL, 3 INFO** (`validation/results/platform_definition_checks.csv`). Tests:
`Additional_files/tests/test_platform.R` (26 checks).

| Part | Wording | In the simulation | Check (result) |
|---|---|---|---|
| D1 | basket trial: one targeted therapy across multiple cancer types with the same alteration | a **column** of the grid: biomarker group l, treated with its matched therapy l, in J = 4 cancer types | every column has ≥ 2 cancer types (balanced 4, 4, 4; unbalanced 4, 4, 3) |
| D2 | umbrella trial: different therapies within one cancer type, by molecular subtype | a **row**: one cancer type, a different therapy per biomarker group; a patient's arm is fixed by (cancer type, biomarker) before the outcome | every row has ≥ 2 therapies; cohorts are unique (row, column) pairs |
| D3 | adaptive framework | interim analyses every `look_every` = 1 time unit; at each the borrowing model is refitted and every cohort can stop | spacing 1; stops at 34 distinct analysis times in 40 trials |
| D4 | simultaneously evaluate multiple therapies on different biomarkers | all therapies recruit at the same time | 3 therapies recruit in the same interval after t_add |
| D5 | dynamically **add** treatment arms | therapy 3 (column 3) is added at `t_add` = 20 in both recruitment designs (`entry` in `Recruitment`); its first prior is fitted to the platform data at that time | no patients before t_add, patients after; at t_add the two-way prior of the new cohorts varies over trials (SD 0.046): it borrows from the cancer types' data. EXNEX borrows within the new therapy only (SD 0, INFO) |
| D6 | **modify** treatment arms | the bet (prior) of every recruiting cohort is updated at every analysis; a cohort that is neither rejected nor futile continues (is expanded) to n_max | 77–85% of the priors change between consecutive early analyses |
| D7 | **discontinue** treatment arms as evidence emerges | e-value futility (E^f ≥ 1/β = 5, testing p ≥ p1) and efficacy (E ≥ 20) close a cohort; a closed cohort recruits no more | n constant after a stop; 54% of cohorts closed for futility before n_max; in 80% of (trial, therapy) pairs all null cohorts of the therapy were closed (INFO) |
| D8 | a statistical model that expands cohorts with response and closes cohorts without effect early | the borrowing model sets the bets of both e-values; futility closes null cohorts, active cohorts continue or are rejected | P(futility stop): null 0.87–0.91, active 0.08–0.11; P(n > n1 = 10): active 0.61–0.65, null 0.43–0.55; mean n: null 13–15, active 16–17 |
| D9 | one hypothesis test per basket (framework.tex) | unchanged: reject when E ≥ 1/α per cohort | exact type I ≤ α for all designs (below); an **added** null arm next to a neighbour that always or never responds: exact type I 0.003–0.018 for all six borrowing models (2^10 or 2^8 outcome sequences) |
| S | Simon two-stage, the same optimal design in every cohort, checked only when the sample size is sufficient | `frequentist: Simon two-stage`: 1/10, 5/29; decisions at the first analysis with 10 (29) patients, using exactly the first 10 (29) patients | equals Simon (1989); simulated rejection rates = exact (z ≤ 3.0 with 20,000 trials); decisions only at 10 or 29; same patients as the other methods |

**On "expanded".** An active cohort that is rejected early (for example 3 of 5 responses: E = 22.8) also has
n ≤ n1. P(n > n1) therefore mixes expansion with early success. The clean counterpart is the futility rate:
cohorts without effect are closed (87–91%), cohorts with effect are rarely closed (8–11%).

## Exact operating characteristics of one cohort (no borrowing, an analysis after every patient)

Dynamic programme, `validation/results/platform_exact_oc.csv`. p0 = 0.1, p1 = 0.3, α = 0.05, β = 0.2.

| Design | Type I (p0) | Power (p1) | Type II (p1) | E[n \| p0] | E[n \| p1] | Futility stop at p0 / p1 |
|---|---|---|---|---|---|---|
| e-value, n_max = 30, **e-value futility (new main design)** | 2.29% | 64.7% | 35.3% | 15.2 | 17.3 | 87% / 11% |
| e-value, n_max = 30, no futility (eBBB rule) | 2.30% | 66.1% | 33.9% | 29.5 | 19.1 | – |
| e-value, open-ended (n_cap = 150), e-value futility | 2.46% | 87.4% | 12.6% | 16.8 | 21.6 | 98% / 13% |
| Simon optimal 1/10, 5/29 | 4.71% | 80.5% | 19.5% | 15.0 | 26.2 | 74% / 15% |
| exact binomial test, n = 30 | 2.58% | 84.0% | 16.0% | 30 | 30 | – |

**Findings.**
* **Futility stopping halves the sample size of null cohorts** (29.5 → 15.2, the same as Simon's 15.0) at a cost of
  1.4 points of power. Futility is optional stopping, so it cannot raise the type I error: 2.29% against 2.30%.
* **With at most 30 patients per cohort, the e-value has less power than Simon** (64.7% against 80.5%). This is the
  price of anytime validity: the e-value must reach 20 at whichever analysis it stops, while Simon spends α = 0.05
  at one final look (and uses 4.7% of it). Active cohorts are, however, much smaller: 17.3 against 26.2 patients.
* **Without a maximum (open-ended), the e-value beats Simon** on power (87.4% against 80.5%) and on E[n | p1] (21.6
  against 26.2), with half the type I error (2.5% against 4.7%). It needs slightly more null patients (16.8 against
  15.0).
* With borrowing, these numbers change: the simulation study shows by how much.

## Design choices that can be changed in `setting.R`

| Setting | Value | Meaning |
|---|---|---|
| `look_every` | 1 | time between interim analyses ("one time unit"); 1 time unit = 1 patient per cohort at rate 1 |
| `t_add` | 20 | time at which therapy 3 opens; `t_add <- 0` starts all arms together |
| `futility_rule` | `'evalue'` | `'none'` gives eBBB's rule (efficacy or n_max) |
| `simon_type` | `'optimal'` | or `'minimax'` (1/15, 5/25) |
| `n_max`, `beta`, `p1` | 30, 0.2, 0.3 | also define the futility e-value |

## Not implemented (outside the definition or for later)

* Arms added **because of** evidence (for example opening a therapy in a new cancer type after a success). Arms are
  now added at a fixed time; any data-dependent addition is also covered by the guarantee.
* Randomised control arms, response-adaptive allocation, and a platform-wide (FWER) error claim.
* A cap on the number of concurrently open arms or on the total sample size.

# Prompt for ChatGPT: independent check of the platform-trial review

Copy everything below the line into ChatGPT (a model with web browsing). Updated 15 December 2026 for the corrected review; a stricter revised version of this prompt was also written with ChatGPT. The review it checks is in this folder of the public repository HenkvdPol/E-BBB-3:
`https://github.com/HenkvdPol/E-BBB-3/tree/docs/platform-trial-literature/Additional_files/docs/platform-trial-literature`
(after merging, replace `docs/platform-trial-literature` by `main`).

---

You are an independent methodological reviewer with expertise in clinical trial design, biostatistics, drug regulation (FDA, EMA, ICH) and health technology assessment. Check a two-page literature review on the definition of a platform trial and its companion evidence table. Work only from sources you can open now. Never invent a reference, DOI, quotation or number. If you cannot open a source, say "could not access" and do not guess.

**Inputs.** Open and read:
1. `platform_trials_review.md` (the two-page review) and `evidence_table.md` in the folder linked above.
2. The primary sources they cite, prioritising: FDA, *Master Protocols for Drug and Biological Product Development*, revised draft guidance, June 2026 (https://www.fda.gov/media/174976/download); EMA, *Reflection paper on methodological aspects in confirmatory platform trials*, draft EMA/217509/2026 (https://www.ema.europa.eu/en/documents/scientific-guideline/reflection-paper-methodological-aspects-confirmatory-platform-trials_en.pdf); ICH E20 draft (June 2025); Griessbach et al. 2024 (doi:10.1001/jamanetworkopen.2024.3109); Massonnaud et al. 2025 (doi:10.1016/j.jclinepi.2025.111827); Park et al. 2022 (doi:10.1001/jamanetworkopen.2022.21140); McLennan et al. 2026 (doi:10.1001/jamanetworkopen.2026.3758); Koenig et al. 2024 (doi:10.1016/j.eclinm.2023.102384); Verkerk et al. 2026 (doi:10.1038/s41586-026-10405-x); Haj Mohammad et al. 2024 (doi:10.2340/1651-226X.2024.34885); the joint EMA–HTA bodies paper EMA/115125/2025.

**Task 1: verify these claims.** For each, give a verdict (Supported / Partly supported / Not supported / Could not access), the exact location in the source (section, page or line), and a one-sentence correction if needed.

- C1. Of 127 randomised platform trials, 34% were Bayesian-only and 40% (51/127) used Bayesian methods at all, 19% used response-adaptive randomisation, 50% at least one further adaptive element, 73% a common control; 21% had not added or dropped an arm by data extraction (Dec 2022); 48% of closed arms had full results; 71% were not industry-sponsored (Griessbach 2024).
- C2. Griessbach 2024 and Massonnaud 2025 included only randomised trials that can add or drop arms; Massonnaud also required a single population.
- C3. Massonnaud 2025: 189 platforms to August 2024; simulations used by 39 of 42 Bayesian platforms with information; only two shared simulation code.
- C4. FDA 2026 defines a platform trial as evaluating multiple drugs for one or more diseases, conditions or disease subtypes in an ongoing manner, with drugs entering and leaving; it does not generally recommend familywise error control across different drugs compared with a shared control; it derives a √k:1 control-to-drug allocation for an umbrella trial with equal effects and variances; it prefers concurrent controls for the primary comparison and accepts non-concurrent controls only rarely and if agreed before the trial.
- C5. EMA's 2026 draft reflection paper defines a platform trial as a multi-arm trial executed as a single clinical trial, investigating several treatments in one target population with randomisation and a common or separate control; arms may be added or ended at different times, and a fixed multi-arm trial also counts; basket/umbrella trials and Bayesian methods are not mentioned; states that response-adaptive randomisation is not supported; says non-concurrent controls are usually not acceptable for the primary analysis; requires strong FWER control within a family of hypotheses tied to one regulatory decision; prefers simpler designs.
- C6. The ICH E20 draft does not define platform or master-protocol trials, but covers treatment selection and response-adaptive randomisation and warns about RAR bias under time trends.
- C7. Park 2022: ten two-arm trials would cost 57.5% more and add 311.9% more cumulative trial duration than one platform; platform set-up 1.31 vs 0.65 years; expert inputs from 16 respondents (11% response).
- C8. McLennan 2026: 40 respondents; no consensus that adding an arm is cheaper than a new trial; 53% reported regulatory and 40% funding challenges; some authorities treat a new arm as a new trial.
- C9. Koenig 2024 (EU-PEARL): no multiplicity adjustment across independent sub-studies; platform-level false positives addressed by online multiple testing; time-trend models need all arms' data; a business plan is required.
- C10. DRUP: 1,610 patients, 37 drugs; Simon-like design with stage 1 of 8 patients (at least 1 with clinical benefit to continue) and success at 5 or more of 24; stage-3 expansion with pay-for-benefit reimbursement; nivolumab for dMMR/MSI tumours has been reimbursed in the Netherlands since July 2022 after the Health Care Institute assessed a completed DRUP cohort (23 June 2022 position); in 2023 218 cohorts were open with a median of 2 patients each; DRUP is described as "nonrandomized, prospective, umbrella, and basket" in 2024 and as a "platform trial" in 2026.
- C11. The joint EMA–HTA bodies paper states a strong preference for randomised evidence and names multi-arm platform trials as an example of novel randomised designs, which it presents as a promising alternative to single-arm trials.
- C12. Every citation and DOI in both files resolves to the paper named (title, first author, year).
- C13. Appendix A of the review gives each source's definition and compares it with our working definition; check each row's definition against its source and each comparison code.
- C14. Appendix B: of 406 ClinicalTrials.gov records describing themselves as platform trials, 73.2% are randomised and 4.7% mention both biomarker terms and cohort expansion; 96 PubMed trial reports (2024–2026) and 43 arXiv papers were coded as stated. Re-run the searches described there and report differences.

**Task 2: test the argument.** Assess whether these conclusions follow from the evidence, and give the strongest counter-argument from the literature for each:
- A1. The defining features of a platform trial are a master protocol with shared infrastructure, several interventions, and entry and exit of interventions over time under pre-specified rules; randomisation with a shared concurrent control is the norm for comparative claims but not part of every definition.
- A2. Biomarker-defined cohorts, Bayesian models, response-adaptive allocation and cohort expansion are optional features, so a definition that calls such a model "typical" overstates practice.
- A3. "Platform versus single-arm trial" is a false dichotomy, because a platform can host single-arm cohorts (DRUP).
- A4. A nonrandomised basket-umbrella platform with per-cohort type I error control is consistent with FDA's multiplicity position, while EMA's family-wise logic would bind only cohorts pooled for one claim (such as a tumour-agnostic indication).
- A5. The proposed definition in Section 5 of the review: is it accurate, complete and consistent with FDA, EMA and the meta-research? Suggest concrete wording changes.

**Task 3: find what is missing.** Search for 2024–2026 work the review may have missed, in particular: any consensus or Delphi definition of platform trials; CONSORT or SPIRIT extensions or reporting guidance for platform or master-protocol trials; HTA-body or EUnetHTA/EU HTA Regulation (joint clinical assessment) methods guidance that discusses platform trials or non-concurrent controls; the final status of the FDA and EMA documents; regulatory or HTA decisions based on platform trials; e-values, e-processes or anytime-valid inference in platform or basket trials; perspectives of patients, ethics committees, funders, payers and low- and middle-income countries. List each find with full reference and DOI or URL, and say in one sentence how it would change the review.

**Output format.**
1. A table for Task 1 (claim, verdict, location, correction).
2. Short paragraphs for Task 2 (A1–A5).
3. A list for Task 3.
4. A final paragraph: the three most important corrections, in order of importance.
State plainly whenever you could not open a source.

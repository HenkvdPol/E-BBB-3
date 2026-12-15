# Validation prompt for ChatGPT: platform-trial review (version of 15 December 2026)

Use a ChatGPT model with web browsing. Run it in two parts in the same chat: paste Part 1, wait for the full answer, then paste Part 2. One run with everything tends to cut corners or invent ledger entries.

---

## Part 1: audit of the review

### Role

Act as an independent methodological reviewer with expertise in trial design, biostatistics, drug regulation (FDA, EMA, ICH), health technology assessment, research ethics and trial operations. Audit the claims and the reasoning; do not defend the review or assume a statement is correct. Give a clear overall judgment and concrete corrections.

### Fixed inputs

Repository `HenkvdPol/E-BBB-3`, commit `04071f3d07e31513d84368e811fa90d8a44e8d45`, folder `Additional_files/docs/platform-trial-literature/`. Read these files at that commit before judging them:

1. [platform_trials_review.md](https://github.com/HenkvdPol/E-BBB-3/blob/04071f3d07e31513d84368e811fa90d8a44e8d45/Additional_files/docs/platform-trial-literature/platform_trials_review.md): two-page review, Table 1, Section 5 (proposed definition), Appendix A (definition of each source compared with our working definition), Appendix B (registry, PubMed and arXiv check), Appendix C (corrections since 10 December).
2. [evidence_table.md](https://github.com/HenkvdPol/E-BBB-3/blob/04071f3d07e31513d84368e811fa90d8a44e8d45/Additional_files/docs/platform-trial-literature/evidence_table.md)
3. The coded data behind Appendix B: [ctgov_platform_trials_coded.csv](https://github.com/HenkvdPol/E-BBB-3/blob/04071f3d07e31513d84368e811fa90d8a44e8d45/Additional_files/docs/platform-trial-literature/ctgov_platform_trials_coded.csv), [pubmed_platform_trial_reports_coded.csv](https://github.com/HenkvdPol/E-BBB-3/blob/04071f3d07e31513d84368e811fa90d8a44e8d45/Additional_files/docs/platform-trial-literature/pubmed_platform_trial_reports_coded.csv), [arxiv_platform_trial_papers.csv](https://github.com/HenkvdPol/E-BBB-3/blob/04071f3d07e31513d84368e811fa90d8a44e8d45/Additional_files/docs/platform-trial-literature/arxiv_platform_trial_papers.csv), [ctgov_landmark_platforms.json](https://github.com/HenkvdPol/E-BBB-3/blob/04071f3d07e31513d84368e811fa90d8a44e8d45/Additional_files/docs/platform-trial-literature/ctgov_landmark_platforms.json).

If a file cannot be opened, say so and stop; do not reconstruct its content from this prompt.

Cutoff: **15 December 2026**. Report anything you find that is dated later separately.

Our working definition, which the review compares against: *"Basket trials evaluate a single targeted therapy across multiple cancer types that share the same molecular alteration, whereas umbrella trials test different targeted therapies within a single cancer type by assigning patients to treatment arms based on distinct molecular subtypes. Platform trials extend these concepts through an adaptive framework that can simultaneously evaluate multiple therapies administered on different biomarkers and dynamically add, modify, or discontinue treatment arms as evidence emerges and typically also introduces a statistical model that allows expanding cohorts with response whereas cohorts without effect can be closed early."*

### Evidence rules

- Use only sources you can actually open now. Never invent a reference, DOI, quotation, location or number.
- For each source, record the access level: full text, abstract, publisher-indexed passage or metadata only. If you could not open the full text, write **"could not access full text"**. An inaccessible source does not make a claim false, and a working DOI does not make it true.
- Keep separate: draft vs final guidance, concept papers, preprints, protocols, registry records, surveys, simulations, scientific advice, reimbursement decisions and marketing authorisations. Check dates on the document itself.
- Keep exact numerators, denominators and observation dates. Do not swap an analysis population for all enrolled, a reporting subset for all trials, cumulative duration for calendar time, or Bayesian-only for any Bayesian use.
- For agency text, distinguish **not mentioned**, **outside explicit scope**, **not supported/recommended** and **prohibited**; do not read exclusion into silence.
- Quote briefly and give section, page, line or table. Label your own inferences.

### Task 1: verify the claims

Split compound claims into subclaims. For each: verdict (**Supported / Partly supported / Not supported / Could not access**), source and version, exact location, access level, and a one-sentence correction where needed.

- **C1 Griessbach 2024** (doi:10.1001/jamanetworkopen.2024.3109): 127 randomised platforms; Bayesian-only 43 (34%), both 8, frequentist-only 39, not reported 37 (29%), so any Bayesian use 51/127 (40%); RAR 19%; any further adaptive element 50%; common control 73%; 71% not industry-sponsored; 21% had not added or dropped an arm by data extraction (Dec 2022); 48% of closed arms (169/353) had full results.
- **C2 Inclusion criteria**: Griessbach and Massonnaud 2025 included only randomised trials able to add or drop arms; Massonnaud also required one population. Keep inclusion criteria separate from each paper's own definition.
- **C3 Massonnaud 2025** (doi:10.1016/j.jclinepi.2025.111827): 189 platforms to August 2024; simulations in 39 of 42 Bayesian platforms with information; two shared code.
- **C4 FDA, revised draft guidance June 2026** (https://www.fda.gov/media/174976/download): status; definition (lines 41–43); focus on randomised trials; concurrent controls for the primary comparison and non-concurrent controls only rarely, agreed upfront; no general FWER control across different drugs vs a shared control, and its exceptions; the √k:1 allocation and the assumptions behind it (umbrella trial, equal effects and variances). Do not present √k:1 as a general optimum for platforms.
- **C5 EMA draft reflection paper EMA/217509/2026**: status and consultation dates; definition (lines 50–61), including fixed multi-arm trials and separate controls; whether basket, umbrella or Bayesian methods are mentioned at all; the RAR, non-concurrent-control and hypothesis-family statements; when simpler designs are preferred.
- **C6 EC/EMA/HMA Q&A on complex clinical trials (2022)**: glossary definition of platform trial (several medicines, continuous, possibly different diseases, pre-specified decision rules) and its position on randomised concurrent controls.
- **C7 FDA 2022 final oncology master-protocol guidance**: defines master protocol, basket and umbrella trials but not platform trials; basket substudies usually single-arm.
- **C8 ICH E20**: no platform definition; status at the cutoff (still Step 2 draft?).
- **C9 Park 2022** (doi:10.1001/jamanetworkopen.2022.21140): 57.5% more cost and 311.9% more cumulative trial duration for ten two-arm trials; set-up 1.31 vs 0.65 years; 16 experts, 11% response; what was surveyed vs simulated.
- **C10 McLennan 2026** (doi:10.1001/jamanetworkopen.2026.3758): 40 respondents; no consensus that adding an arm is cheaper; 53% regulatory and 40% funding challenges; a new arm sometimes treated as a new trial; limits on generalisation.
- **C11 Koenig 2024 / EU-PEARL** (doi:10.1016/j.eclinm.2023.102384): no multiplicity adjustment across independent sub-studies; time-trend models need data from all *active* arms; EU-PEARL is a public–private consortium, not an official EFPIA position.
- **C12 DRUP**: 1,610 patients and 37 drugs; stage rules (≥1/8 to continue, ≥5/24 for success) and the clinical-benefit endpoint; called a "nonrandomized platform trial" (Verkerk 2026, doi:10.1038/s41586-026-10405-x) and a "nonrandomized, prospective, umbrella, and basket trial" (Haj Mohammad 2024, doi:10.2340/1651-226X.2024.34885); nivolumab for dMMR/MSI tumours reimbursed in the Netherlands since July 2022 after assessment of a completed DRUP cohort ([Zorginstituut position, 23 June 2022](https://english.zorginstituutnederland.nl/documents/2022/06/23/position-on-nivolumab-for-dmmr-msi)). Distinguish reimbursement from marketing authorisation, and the 2022 decision population from the later 130-patient stage-3 cohort.
- **C13 Joint EMA–HTA bodies paper EMA/115125/2025**: exact wording on randomised evidence and multi-arm platform trials as an alternative to single-arm trials; do not extend it to uncontrolled platforms.
- **C14 Appendix A, row by row**: for each of the 34 rows, check that the definition attributed to the source matches the source, and that the comparison codes (B, M, Bio, A, S and P, R, C, O, Pre, defined above the table) are applied correctly. Check the "Reading the table" summary.
- **C15 Appendix B**: check the counts against the CSV files, and if you can, re-run the searches:
  - ClinicalTrials.gov API v2: union of `query.titles=platform` and `query.term="platform trial" OR "platform study" OR "adaptive platform" OR "platform protocol"`; keep interventional records whose title, official title, brief summary or detailed description matches `platform (trial|study|protocol)` or `adaptive platform`, excluding hits preceded by words such as digital, online, mobile, stent, technology. Claimed: 1,716 retrieved, 406 kept; 297 (73.2%) randomised; 158 oncology (44.9% randomised); 19 (4.7%) with biomarker terms and cohort-expansion terms together.
  - PubMed: `("platform trial"[tiab] OR "platform trials"[tiab] OR "adaptive platform"[tiab] OR "platform study"[tiab]) AND (randomized controlled trial[pt] OR clinical trial[pt] OR clinical trial, phase ii[pt] OR clinical trial, phase iii[pt]) AND 2024:2026[dp]`. Claimed: 96 records; 72 mention randomisation; 7 explicitly nonrandomised or single-arm.
  - arXiv: `abs:"platform trial" OR abs:"platform trials" OR ti:"platform trial" OR ti:"platform trials"`. Claimed: 43 papers, 33 in stat.ME; one abstract mentions biomarkers, basket or umbrella designs.
  - Registry wording: DRUP (NCT02925234), RECOVERY (NCT04381936) and I-SPY 2 (NCT01042379) do not use "platform" in their entries; REMAP-CAP, HEALEY ALS and GBM AGILE do.
  - Say whether keyword coding of this kind supports the percentages as stated, and how far record counts differ from unique trials.
- **C16 Appendix C**: check that each listed correction is now right in both the review and `evidence_table.md`, and that no older wrong version remains anywhere.
- **C17 Bibliographic ledger**: deduplicate every DOI and arXiv ID in both files. For each give cited label, identifier, verified title, first author, journal or server, online and issue dates, retraction or correction status where found, and access level. Report how many you checked and any you could not resolve.

### Task 2: test the argument

For each conclusion give a verdict, the strongest supporting evidence, the strongest counter-argument and replacement wording if needed.

- **A1** Most definitions share a core of organisation (one master protocol or shared framework; several interventions; usually entry and exit over time under pre-specified rules) and differ on randomisation, entry/exit, number of populations and evidentiary aim. Is "most" accurate given EMA's broader definition and the EU Q&A?
- **A2** Biomarkers, Bayesian models, RAR and cohort expansion are optional, and the data show a response-driven expansion model is not "typical". Keep optionality separate from prevalence, and do not equate every statistical model with a Bayesian one.
- **A3** "Platform versus single-arm" is a false choice, because platform describes how the trial is organised over time and single-arm describes the comparator. Weigh this against narrower definitions that require randomisation, and the evidentiary limits of uncontrolled cohorts.
- **A4** E-BBB-3 is a nonrandomised basket-umbrella platform; per-cohort error control fits FDA's position, borrowing needs justification, and EMA's family-wise logic depends on the intended claims. Distinguish anytime-valid (time-uniform) error control, multiplicity control and causal validity. Do not certify E-BBB-3 without its protocol and analysis plan.
- **A5** The proposed definition in Section 5. Is it accurate, complete and consistent with FDA, EMA, the EU Q&A and Appendix A? Propose a short replacement that separates the core organisation, the usual adaptive convention, optional methods and context-specific evidence requirements.

### Output for Part 1

1. Overall judgment and the three most consequential issues.
2. C1–C17 table, one row per subclaim.
3. A1–A5 assessment with proposed wording.
4. The ledger (C17).
5. A list of what you could not access.

---

## Part 2: omissions and a corrected brief

Using your Part 1 findings:

1. **Search for missing 2024–2026 work** (keep a search log: database, date, exact query, filters). Cover: consensus or Delphi definitions and reporting or SAP guidance (APT-SAP and any CONSORT/SPIRIT extension for platform or master-protocol trials; say whether each is completed or ongoing); EU joint clinical assessment and HTA methods relevant to platforms, comparators and non-concurrent controls, and actual reimbursement or authorisation decisions based on platform trials; statistical work on adding arms, error families, online FWER/FDR, borrowing, time trends, allocation, estimation after adaptation, delayed outcomes and simulation transparency; e-values, e-processes and anytime-valid methods in platform or basket trials (mark preprints, and separate prospective designs from retrospective reanalyses); perspectives of patients, ethics committees, funders, hospitals, payers, diagnostics, data governance and low- and middle-income countries; non-drug and other-science uses (education, behavioural science, implementation, economics, preclinical research), compared on actual design properties. Check the existing evidence table before calling a source missing. For each addition give the full reference, DOI or URL, publication type, access level and one sentence on how it changes the review.
2. **Write a corrected two-page brief** (excluding references) that fixes every issue you rated Not supported or Partly supported, and list each change against the original text.
3. **End with the three priority corrections, in order.**

Do not claim a systematic review unless you carried one out.

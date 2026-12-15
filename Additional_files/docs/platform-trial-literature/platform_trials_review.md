---
title: "What is a platform trial? Definitions, perspectives and design choices"
subtitle: "Literature review for E-BBB-3 · 10 December 2026, updated 15 December 2026 (corrections and Appendices A–C)"
---

**Bottom line.** Most regulators, reviews and trialists define a platform trial by how it is organised rather than by its statistics: one master protocol or shared framework under which several interventions are evaluated, usually with interventions entering and leaving over time under pre-specified rules. Beyond that core they differ (Appendix A): EMA's 2026 draft also counts fixed multi-arm trials and requires randomisation, FDA and the EU's 2022 Q&A allow several diseases, and DRUP-type oncology platforms run single-arm cohorts. Biomarker cohorts, Bayesian models, adaptive allocation and cohort expansion are optional. Of 127 randomised platforms, 34% were Bayesian-only, 40% used Bayesian methods at all and 19% response-adaptive randomisation (RAR) ([Griessbach 2024](https://doi.org/10.1001/jamanetworkopen.2024.3109)). Of 406 ClinicalTrials.gov records calling themselves platform trials, 73% were randomised and under 5% described both biomarker selection and cohort expansion (Appendix B). Our definition therefore describes one subtype, the nonrandomised precision-oncology platform, and overstates how "typical" a model for expansion and closure is.

## 1. Agreement and divergence in definitions

In Woodcock and LaVange's taxonomy, basket and umbrella trials describe *who* is studied, while the platform's mark is time: therapies enter and leave a running trial ([Koenig 2024](https://doi.org/10.1016/j.eclinm.2023.102384)) by "a predefined decision algorithm" ([APTC 2019](https://doi.org/10.1038/s41573-019-0034-3) (not read in full)). The three can be nested. Definitions split on four axes (Table 1): whether randomisation and a control are required, whether arms must enter and leave, whether several populations may share one platform, and whether confirmatory or exploratory evidence is targeted. The two largest reviews count only randomised trials able to add or drop arms ([Griessbach 2024](https://doi.org/10.1001/jamanetworkopen.2024.3109); [Massonnaud 2025](https://doi.org/10.1016/j.jclinepi.2025.111827) (not read in full)). The label is used loosely: DRUP called itself a basket and umbrella trial in 2024 and a platform trial in 2026, and the registry entries of DRUP, RECOVERY and I-SPY 2 do not use the word at all (Appendix B).

**Table 1. Positions by perspective (one row per source in Appendix A; further sources in `evidence_table.md`).**

| Perspective · source | What makes it a platform | Control and populations | Key positions |
|----------------|--------------------------|--------------------------|----------------------------------------|
| FDA · revised draft guidance, Jun 2026 | Several drugs for one or more diseases or subtypes, evaluated in an ongoing manner | Randomised trials are the focus; concurrent control for the primary comparison; basket components covered | No FWER control across different drugs vs a shared control; √k:1 allocation derived for equal effects and variances; NCC rarely, agreed upfront |
| EMA · draft reflection paper, Oct 2026 | Multi-arm trial run as one trial, several treatments in one target population; arms may be added or ended, but a fixed multi-arm trial also counts | Randomisation and a common or separate control are in the definition; basket, umbrella and Bayesian methods not mentioned | Strong FWER within a family serving one regulatory decision; RAR "not supported"; NCC "usually not acceptable" for the primary analysis |
| EU · EC/EMA/HMA complex-trials Q&A, 2022 | Shared framework testing several medicines continuously, possibly in different diseases, entering and leaving on pre-specified rules | Randomised concurrent control is the standard where feasible; non-random allocation possible | Platforms as the typical complex clinical trial under the EU Clinical Trials Regulation |
| Pharma · EU-PEARL, an IMI public–private consortium ([Koenig 2024](https://doi.org/10.1016/j.eclinm.2023.102384)); [Wu 2025](https://doi.org/10.1007/s43441-025-00792-0) (not read in full) | Perpetual master protocol inside an "integrated research platform" (sites, federated data, regulatory route) | Shared control typical | No multiplicity adjustment across independent sub-studies; time-trend models need data from all active arms; single-company platforms screen internal assets |
| HTA · EMA–HTA bodies 2025; IQWiG 2023 | Multi-arm platforms in fields with evolving options | Strong preference for randomised comparison with the relevant comparator | Platforms among the randomised alternatives to single-arm trials |
| Meta-research · [Griessbach 2024](https://doi.org/10.1001/jamanetworkopen.2024.3109); [Park 2019](https://doi.org/10.1186/s13063-019-3664-1) | Arms can be added and dropped | Randomised by inclusion criterion; common control in 73% | 21% had not added or dropped an arm by late 2022 |
| Academic precision oncology · DRUP ([Verkerk 2026](https://doi.org/10.1038/s41586-026-10405-x); [Haj Mohammad 2024](https://doi.org/10.2340/1651-226X.2024.34885)) | Open-ended cohorts by target × drug × tumour type | Single-arm cohorts; basket and umbrella in one protocol; no model-based borrowing | Simon-like 8+16 per cohort; optional stage-3 expansion with pay-for-benefit reimbursement |

## 2. Goal; platform versus single-arm

The goal is to answer a stream of questions about one disease faster and with less overhead per question, by reusing screening, sites, data systems and often the control arm. Modelling of STAMPEDE estimated that ten separate two-arm trials would cost 57.5% more and add up to 311.9% more cumulative trial duration than one platform, despite the platform's longer set-up (1.31 vs 0.65 years); inputs came from 16 experts at an 11% response rate ([Park 2022](https://doi.org/10.1001/jamanetworkopen.2022.21140)). In practice, 40 platform-team members reached no consensus that adding an arm is cheaper than a new trial ([McLennan 2026](https://doi.org/10.1001/jamanetworkopen.2026.3758)), and only 48% of closed arms had full results available ([Griessbach 2024](https://doi.org/10.1001/jamanetworkopen.2024.3109)).

"Platform or single-arm" is a false choice: *platform* describes the protocol over time, *single-arm* the comparator. DRUP hosts single-arm cohorts: 1,610 patients received 37 off-label drugs in cohorts that continue with at least 1 of 8 patients benefiting and succeed with at least 5 of 24 ([Verkerk 2026](https://doi.org/10.1038/s41586-026-10405-x)). Such cohorts test a clinical-benefit rate against a benchmark, which suits refractory disease where withholding treatment is hard to justify ([Haj Mohammad 2024](https://doi.org/10.2340/1651-226X.2024.34885)). The platform adds shared molecular screening, new cohorts without new protocols, pooled data and a route to reimbursement: nivolumab for dMMR/MSI tumours has been reimbursed in the Netherlands since July 2022, after the Health Care Institute assessed a completed DRUP cohort ([Zorginstituut 2022](https://english.zorginstituutnederland.nl/documents/2022/06/23/position-on-nivolumab-for-dmmr-msi)). The price is sparse cohorts (median two patients each across 218 open cohorts in 2023) and weaker evidence than randomised comparison.

## 3. Why a specific design

Design follows the decision. Screening platforms optimise futility rules and arm sizes ([Stallard 2026](https://doi.org/10.1177/09622802261510570) (not read in full)); precision-oncology platforms borrow across cohorts with hierarchical or EXNEX models ([Neuenschwander 2015](https://doi.org/10.1002/pst.1730) (not read in full)). For confirmatory platforms, methods research centres on non-concurrent controls and time trends ([Bofill Roig 2023](https://doi.org/10.1186/s13063-023-07398-7) (not read in full)), error control as hypotheses arrive ([Zehetmayer 2022](https://doi.org/10.1177/09622802221129051) (not read in full)), RAR ([Robertson 2023](https://doi.org/10.1214/22-STS865) (not read in full)) and adding arms ([Burnett 2024](https://doi.org/10.1002/sim.10090) (not read in full)). Both agencies expect operating characteristics, in practice simulated; 39 of 42 Bayesian platforms with information simulated, but two shared code ([Massonnaud 2025](https://doi.org/10.1016/j.jclinepi.2025.111827) (not read in full)). Designs in use range from frequentist MAMS (STAMPEDE) and Bayesian adaptive (I-SPY 2, REMAP-CAP) to open-label (RECOVERY), shared-placebo (HEALEY ALS) and nonrandomised (DRUP, Pediatric MATCH) platforms.

## 4. Further perspectives

Non-industry sponsors run 71% of platforms ([Griessbach 2024](https://doi.org/10.1001/jamanetworkopen.2024.3109)); 53% of surveyed teams reported regulatory and 40% funding problems, and some authorities treat a new arm as a new trial ([McLennan 2026](https://doi.org/10.1001/jamanetworkopen.2026.3758)). *Patients* have a lower chance of control allocation ([Koenig 2024](https://doi.org/10.1016/j.eclinm.2023.102384)) but face longer, multi-part consent. *Registries* cannot yet track arms that open and close. *Competing sponsors* must share data from all active arms if time-trend models are used. *Low- and middle-income countries* host few master protocols ([Ouma 2025](https://doi.org/10.1136/bmjgh-2024-018561) (not read in full)). Other sciences use multi-arm designs without open-ended entry: behavioural megastudies ([Milkman 2021](https://doi.org/10.1038/s41586-021-04128-4) (not read in full)) and preclinical MAMS trials ([Lyden 2023](https://doi.org/10.1126/scitranslmed.adg8656) (not read in full)).

## 5. Implications for our definition

Our basket and umbrella sentences are narrower than FDA's definitions, which need neither targeted drugs nor cancer. The platform sentence should drop three claims, that platforms extend basket and umbrella trials (STAMPEDE began in 2005 as a MAMS trial), that therapies sit "on different biomarkers" (RECOVERY and REMAP-CAP are not biomarker-driven) and that a model to expand or close cohorts is "typical", and add the master protocol, pre-specified rules and the control. Proposed wording:

> *A platform trial is a clinical trial conducted under one master protocol and shared infrastructure that evaluates several interventions, in one or more disease- or biomarker-defined populations, usually with interventions or cohorts entering and leaving over time according to pre-specified decision rules. Basket and umbrella structures can be nested within it. Comparative claims rest on randomisation against a concurrent control; nonrandomised cohorts, as in DRUP-like platforms, test each cohort's response rate against a pre-specified benchmark. Rules to stop, expand or borrow across cohorts (frequentist, Bayesian or e-value based) are design choices justified by simulated operating characteristics.*

E-BBB-3 is a nonrandomised basket-umbrella platform (Appendix A, rows 20–24): per-cohort error control fits FDA's position, but borrowing needs justification and EMA's family-wise logic depends on our claims.

<div class="appendix">

## Appendices

### A. Definitions by source

Our working definition: *"Basket trials evaluate a single targeted therapy across multiple cancer types that share the same molecular alteration, whereas umbrella trials test different targeted therapies within a single cancer type by assigning patients to treatment arms based on distinct molecular subtypes. Platform trials extend these concepts through an adaptive framework that can simultaneously evaluate multiple therapies administered on different biomarkers and dynamically add, modify, or discontinue treatment arms as evidence emerges and typically also introduces a statistical model that allows expanding cohorts with response whereas cohorts without effect can be closed early."*

The last column codes its platform elements: **B** extends basket/umbrella (several tumour types or molecular subtypes); **M** several therapies at once; **Bio** assignment by biomarker; **A** arms added, modified or stopped as evidence emerges; **S** (typically) a statistical model that expands responding cohorts and closes others. Elements a source has that ours lacks: **P** master protocol or single trial; **R** randomisation; **C** control arm; **O** open-ended or perpetual; **Pre** pre-specified decision rules. Definitions are paraphrased unless in quotation marks.

| # | Source | Definition of a platform trial given in the source | Compared with our definition |
|--|----------|----------------------|--------------|
| | **Regulators and HTA** | | |
| 1 | FDA, revised draft guidance, Jun 2026 (lines 41–43) | A trial evaluating several drugs for one or more diseases, conditions or disease subtypes in an ongoing manner; the guidance focuses on randomised trials | Shares M, A, B (several diseases allowed). No Bio, no S. Adds P; R as focus |
| 2 | FDA, final oncology master-protocol guidance, Mar 2022 | No platform definition; master protocol = one protocol with several substudies; basket substudies usually single-arm | Our basket and umbrella sentences fit its definitions; nothing to compare for platform |
| 3 | EMA, draft reflection paper EMA/217509/2026 (lines 50–61) | Generic term for a multi-arm trial run as one trial: several treatments in separate arms in one target population, randomised, compared with a common or separate control; arms may be added or ended, and a fixed multi-arm trial also counts | Shares M. Conflicts with B and Bio (one population). A optional. No S. Adds P, R, C |
| 4 | EC/EMA/HMA, Q&A on complex clinical trials, May 2022 (glossary) | "Broad term" for designs with a shared framework that study several medicines continuously, possibly in different diseases, entering and leaving on pre-specified decision rules | Closest regulatory match: shares M, A, B. No Bio, no S. Adds P, O, Pre; randomised control is the standard but not required |
| 5 | ICH E20, draft, Jun 2025 | No definition of platform or master protocol | — |
| 6 | EMA and HTA bodies, EMA/115125/2025 | No definition; names multi-arm platform trials among novel randomised designs offered as an alternative to single-arm trials | Implies R, C; no B, Bio, S |
| | **Industry and public–private** | | |
| 7 | Woodcock & LaVange 2017, as summarised by [Koenig 2024](https://doi.org/10.1016/j.eclinm.2023.102384) | Several therapies studied in a perpetual way; therapies enter and leave a running trial | Shares M, A. No B, Bio, S. Adds O |
| 8 | EU-PEARL, [Koenig 2024](https://doi.org/10.1016/j.eclinm.2023.102384) | Adaptive design testing several interventions at once and adding new ones as they become available, as sub-trials (intervention-specific appendices) added or stopped on results; a type of master protocol | Shares M, A. No B, Bio, S. Adds P, O |
| 9 | EU-PEARL, [Meyer 2025](https://doi.org/10.1186/s12874-024-02453-6) (not read in full) | Trials governed by a master protocol, with several treatments entering and leaving over time | Shares M, A. Adds P |
| 10 | EFPIA–Patvocates workshop on complex trials, Oct 2021 | Open-ended design that adds arms and drops ineffective drugs; the report's Q&A calls it "a perpetual umbrella trial" | Shares M, A; partly B (umbrella). No Bio, S |
| | **Methodology and meta-research** | | |
| 11 | [Saville 2016](https://doi.org/10.1177/1740774515626362) (not read in full) | A trial with a single master protocol in which several treatments are evaluated at once; adaptive versions may drop, declare superiority or add | Shares M; A optional. Adds P. No B, Bio; S only as futility stopping |
| 12 | [APTC 2019](https://doi.org/10.1038/s41573-019-0034-3) (not read in full) | Randomised design studying several interventions for one disease perpetually, entering and leaving by a predefined decision algorithm | Shares M, A. No B, Bio, S. Adds R, O, Pre |
| 13 | [Park 2019](https://doi.org/10.1186/s13063-019-3664-1) | Any trial allowing arms to be dropped and new interventions added; MAMS without adding arms is not a true platform | Shares A (as the core). No B, Bio, S; randomisation not required |
| 14 | [Park 2022](https://doi.org/10.1001/jamanetworkopen.2022.21140) | Randomised trials comparing several interventions at once, with new ones added after the start | Shares M, A. Adds R |
| 15 | [Bofill Roig 2022](https://doi.org/10.1186/s12874-022-01683-w) (not read in full) | Several experimental treatments compared with a control; the number of arms is not fixed and control groups are shared | Shares M, A. Adds C |
| 16 | [Stallard 2026](https://doi.org/10.1177/09622802261510570) (not read in full) | Several experimental treatments in one trial, poor performers dropped and new ones added at interim analyses; phase II versions may have no control | Shares M, A; S as futility stopping. No B, Bio |
| 17 | [Griessbach 2024](https://doi.org/10.1001/jamanetworkopen.2024.3109) | Definitions are inconsistent; common traits are simultaneous assessment and dropping or adding arms; review included only randomised trials | Shares M, A. Adds R (by inclusion) |
| 18 | [Massonnaud 2025](https://doi.org/10.1016/j.jclinepi.2025.111827) (not read in full) | Randomised trials of several interventions in a single population, able to add or drop arms | Shares M, A. Conflicts with B. Adds R |
| 19 | [McLennan 2026](https://doi.org/10.1001/jamanetworkopen.2026.3758) | Randomised trials evaluating several interventions at once and adding new ones, in one infrastructure, against a control sometimes shared | Shares M, A. Adds R, P, C |
| | **Trials in practice** | | |
| 20 | DRUP, [Verkerk 2026](https://doi.org/10.1038/s41586-026-10405-x) | A "nonrandomized platform trial" with unlimited parallel cohorts, each defined by molecular target, drug and tumour type (or tumour-agnostic) | Closest match: shares B, M, Bio, A and S (Simon-like stages with expansion). No R |
| 21 | DRUP, [Haj Mohammad 2024](https://doi.org/10.2340/1651-226X.2024.34885); registry NCT02925234 | Same trial described as a nonrandomised umbrella and basket trial; the registry entry does not use "platform" | Shares B, M, Bio; shows that our subtype is not always called a platform |
| 22 | NCI-COG Pediatric MATCH, [Franson 2026](https://doi.org/10.1093/oncolo/oyag382) (not read in full) | A "precision oncology platform trial" with phase II subprotocols per molecular alteration | Shares B, M, Bio. A and S not stated in the abstract. No R |
| 23 | ORCHARD, [Goldman 2026](https://doi.org/10.1016/j.cllc.2026.09.001) (not read in full) | A "biomarker-directed, phase II, platform study" with treatment modules after osimertinib resistance | Shares M, Bio; umbrella-like B. S not stated |
| 24 | PLATFORM study, [Zhou 2024](https://doi.org/10.1016/j.canlet.2024.217021) (not read in full) | Phase II, open-label, nonrandomised, multi-arm trial matching therapy to alterations in rare tumours | Shares B, M, Bio. A, S not stated |
| 25 | REMAP-CAP, registry NCT02735707 | A randomised, embedded, multifactorial, adaptive platform trial | Shares M, A. No B, Bio. Adds R, embedding in care |
| 26 | HEALEY ALS, registry NCT04297683 | A perpetual, multicentre, multi-regimen trial | Shares M, A. No B, Bio. Adds O; shared placebo |
| 27 | GBM AGILE, registry NCT03970447 | A seamless phase II/III response-adaptive randomisation platform trial | Shares M, A; S as adaptive allocation. Adds R. No Bio |
| | **Statistics preprints on arXiv** | | |
| 28 | [Qian 2026](https://arxiv.org/abs/2605.14222) (not read in full) | Simultaneous and continuous evaluation of several treatments within a single master protocol | Shares M, A. Adds P |
| 29 | [D'Alessandro 2026](https://arxiv.org/abs/2603.10989) (not read in full) | Arms enter and exit over time while a shared control arm is kept | Shares A. Adds C |
| 30 | [Santacatterina 2024](https://arxiv.org/abs/2404.19118) (not read in full) | Multi-arm designs evaluating several treatments for a single disease within one trial structure | Shares M. Conflicts with B |
| 31 | [Bofill Roig 2024](https://arxiv.org/abs/2304.03035) (not read in full) | Randomised trials comparing several interventions at once, usually against a common control | Shares M. Adds R, C |
| 32 | [Yao 2026](https://arxiv.org/abs/2611.06530) (not read in full) | Arms can enter or leave at any time | Shares A |
| | **Other sciences** | | |
| 33 | [Gold 2022](https://doi.org/10.1038/s44159-021-00012-0) (not read in full), psychology | Platform trials testing several behavioural interventions against a shared control | Shares M. Adds C. No B, Bio |
| 34 | [Milkman 2021](https://doi.org/10.1038/s41586-021-04128-4) (not read in full), behavioural science | "Megastudy": many interventions tested at once in one sample against a common control; not called a platform, no entry or exit | Shares M only |

**Reading the table.** Every source that gives a definition shares M or A. FDA and the EU Q&A share B only in the sense of several diseases; only the precision-oncology trials (rows 20–24) share Bio, and only DRUP shares S as we describe it. Elements most often present elsewhere but missing from ours are a master protocol (P), randomisation (R) and a control (C).

### B. Registry, trial-report and arXiv check

Searched 15 December 2026; the coded records are in the four CSV files in this folder (see README). Features were coded by keyword patterns in registry fields and abstracts, not by reading each record, so the percentages are indicative.

**ClinicalTrials.gov.** Through the registry's API we retrieved 1,716 records with "platform" in their titles or with "platform trial", "platform study", "adaptive platform" or "platform protocol" anywhere in the record. Of these, 406 interventional records describe themselves as a platform trial, study or protocol. These are records, not unique trials: some platforms register each arm separately, and a few hits are false positives (for example stent "platforms").

| Feature (406 records) | n (%) |
|------------------|----------|
| Randomised / nonrandomised / allocation not applicable | 297 (73.2) / 73 (18.0) / 36 (8.9) |
| Control or placebo arm listed | 224 (55.2) |
| Oncology (randomised within oncology: 44.9%; outside oncology: 91.1%) | 158 (38.9) |
| Biomarker or genomic terms in description or eligibility | 173 (42.6) |
| Bayesian / response-adaptive randomisation mentioned | 33 (8.1) / 26 (6.4) |
| Adding arms described / cohort expansion or Simon stages described | 34 (8.4) / 31 (7.6) |
| Biomarker terms and cohort expansion together | 19 (4.7) |
| Industry lead sponsor / start in 2024 or later | 138 (34.0) / 231 (56.9) |

The registry entries of DRUP, RECOVERY, I-SPY 2 and Lung-MAP do not use the word "platform"; those of REMAP-CAP, HEALEY ALS, GBM AGILE, STAMPEDE and NCI-MATCH do. Keyword counts therefore miss trials, and descriptions rarely state how arms enter or leave.

**Trial reports in PubMed.** 96 reports of trials (2024–2026) mention platform trials in their title or abstract: 72 (75.0%) mention randomisation, 7 (7.3%) are explicitly nonrandomised or single-arm (NCI-MATCH subprotocols, the Chinese PLATFORM study), 28 (29.2%) mention Bayesian methods, 33 (34.4%) biomarker or molecular selection, 5 (5.2%) a shared control and 3 (3.1%) adding arms or a perpetual design; 42 (43.8%) are in oncology and 32 (33.3%) in COVID-19.

**arXiv.** 43 papers (2019–2026, 12 in 2026) have "platform trial(s)" in title or abstract; 33 are in methodology statistics (stat.ME) and 8 in applied statistics. Topics: multiplicity and error control (31), simulation and software (24), non-concurrent controls and time trends (14), estimands and bias (12), adding arms (11). Of 29 abstracts with a defining sentence, the definitions rest on several treatments, a shared control, one master protocol or entry and exit over time; only one abstract of 43 mentions biomarkers, basket or umbrella designs. One preprint develops e-value monitoring with platform-level multiplicity control ([Sokolova 2026](https://arxiv.org/abs/2602.06379) (not read in full)), the closest methods work to E-BBB-3.

### C. Corrections since 10 December

Prompted by an independent check with ChatGPT and verified against the sources: EMA's definition includes fixed multi-arm trials and separate controls, and its draft does not mention basket, umbrella or Bayesian methods (earlier: "out of scope"); Griessbach's 34% is Bayesian-only (51/127, 40.2%, used Bayesian methods at all; 29.1% reported no framework); "21% never added or dropped an arm" was a late-2022 snapshot; Park 2022's 311.9% is cumulative trial duration; Massonnaud's 93% is 39 of 42 Bayesian trials with information; Koenig refers to all *active* arms, and EU-PEARL is a public–private consortium, not an EFPIA position; FDA's √k:1 rests on equal effects and variances; the Dutch reimbursement of nivolumab (July 2022) followed assessment of a completed DRUP cohort, not the later 130-patient stage 3; the E-BBB-3 statement is now conditional on our intended claims.

</div>

<div class="refs">

## References

Regulatory, HTA and registry sources

- FDA. *Master Protocols for Drug and Biological Product Development*. Revised draft guidance, June 2026 (replaces December 2023 draft). <https://www.fda.gov/media/174976/download>
- FDA. *Master Protocols: Efficient Clinical Trial Design Strategies to Expedite Development of Oncology Drugs and Biologics*. Final guidance, March 2022. <https://www.fda.gov/media/120721/download>
- EMA/CHMP. *Reflection paper on methodological aspects in confirmatory platform trials*. Draft, EMA/217509/2026; consultation 19 Oct 2026–31 Jan 2027. <https://www.ema.europa.eu/en/documents/scientific-guideline/reflection-paper-methodological-aspects-confirmatory-platform-trials_en.pdf>
- European Commission, EMA and HMA. *Complex clinical trials – Questions and answers*. Version 23 May 2022, published 2 June 2022. <https://health.ec.europa.eu/document/download/644db849-052e-42f6-8619-8bba9c7b974e_en?filename=medicinal_qa_complex_clinical-trials_en.pdf>
- ICH. *E20 Adaptive designs for clinical trials*. Step 2 draft, June 2025; still a draft at 15 Dec 2026. <https://www.fda.gov/media/188961/download>
- EMA and Heads of HTA Agencies Group. *Joint HTAb-regulatory perspectives on understanding evidence challenges*. EMA/115125/2025, April 2025. <https://iqwig.de/printprodukte/joint-htab-regulatory-perspectives-on-understanding-evidence-challenges-final.pdf>
- Wieseler B (IQWiG). *Complex clinical trials, platform trials – a HTA perspective*. ACT EU workshop, 23 Nov 2023. <https://www.ema.europa.eu/en/documents/presentation/presentation-complex-clinical-trials-hta-perspective-breakout-session-h_en.pdf>
- EFPIA and Patvocates. Workshop report on accelerating complex clinical trials, 5–6 October 2021. <https://www.efpia.eu/media/636599/workshop-report-_accelerating-ccts_final.pdf>
- Zorginstituut Nederland. *Position on nivolumab for dMMR/MSI*. 23 June 2022. <https://english.zorginstituutnederland.nl/documents/2022/06/23/position-on-nivolumab-for-dmmr-msi>
- ClinicalTrials.gov API v2, queried 15 Dec 2026; registry records NCT02925234 (DRUP), NCT02735707 (REMAP-CAP), NCT04297683 (HEALEY ALS), NCT03970447 (GBM AGILE). <https://clinicaltrials.gov/data-api/api>

Articles (DOI links; "not read in full" marks abstract-level reading)

- Adaptive Platform Trials Coalition (2019). Adaptive platform trials: definition, design, conduct and reporting considerations. *Nat Rev Drug Discov*. [doi:10.1038/s41573-019-0034-3](https://doi.org/10.1038/s41573-019-0034-3) (not read in full)
- Bofill Roig M, et al. (2022). On model-based time trend adjustments in platform trials with non-concurrent controls. *BMC Med Res Methodol*. [doi:10.1186/s12874-022-01683-w](https://doi.org/10.1186/s12874-022-01683-w) (not read in full)
- Bofill Roig M, et al. (2023). On the use of non-concurrent controls in platform trials: a scoping review. *Trials*. [doi:10.1186/s13063-023-07398-7](https://doi.org/10.1186/s13063-023-07398-7) (not read in full)
- Burnett T, et al. (2024). Adding experimental treatment arms to multi-arm multi-stage platform trials in progress. *Stat Med*. [doi:10.1002/sim.10090](https://doi.org/10.1002/sim.10090) (not read in full)
- Franson AT, et al. (2026). Phase II study of selpercatinib in children and young adults with RET-altered tumors: arm N of the NCI-COG Pediatric MATCH trial. *Oncologist*. [doi:10.1093/oncolo/oyag382](https://doi.org/10.1093/oncolo/oyag382) (not read in full)
- Gold SM, et al. (2022). Platform trials and the future of evaluating therapeutic behavioural interventions. *Nat Rev Psychol*. [doi:10.1038/s44159-021-00012-0](https://doi.org/10.1038/s44159-021-00012-0) (not read in full)
- Goldman JW, et al. (2026). Osimertinib plus platinum-based chemotherapy in patients with EGFR-mutated advanced NSCLC post-progression on first-line osimertinib: ORCHARD. *Clin Lung Cancer*. [doi:10.1016/j.cllc.2026.09.001](https://doi.org/10.1016/j.cllc.2026.09.001) (not read in full)
- Griessbach A, et al. (2024). Characteristics, progression, and output of randomized platform trials: a systematic review. *JAMA Netw Open*. [doi:10.1001/jamanetworkopen.2024.3109](https://doi.org/10.1001/jamanetworkopen.2024.3109)
- Haj Mohammad SF, et al. (2024). The evolution of precision oncology: the ongoing impact of the Drug Rediscovery Protocol (DRUP). *Acta Oncol*. [doi:10.2340/1651-226X.2024.34885](https://doi.org/10.2340/1651-226X.2024.34885)
- Koenig F, et al. (2024). Current state-of-the-art and gaps in platform trials: 10 things you should know, insights from EU-PEARL. *eClinicalMedicine*. [doi:10.1016/j.eclinm.2023.102384](https://doi.org/10.1016/j.eclinm.2023.102384)
- Lyden PD, et al. (2023). A multi-laboratory preclinical trial in rodents to assess treatment candidates for acute ischemic stroke. *Sci Transl Med*. [doi:10.1126/scitranslmed.adg8656](https://doi.org/10.1126/scitranslmed.adg8656) (not read in full)
- Massonnaud CR, et al. (2025). Characteristics, design, and statistical methods in platform trials: a systematic review. *J Clin Epidemiol*. [doi:10.1016/j.jclinepi.2025.111827](https://doi.org/10.1016/j.jclinepi.2025.111827) (not read in full)
- McLennan S, et al. (2026). Barriers and facilitators of platform trials. *JAMA Netw Open*. [doi:10.1001/jamanetworkopen.2026.3758](https://doi.org/10.1001/jamanetworkopen.2026.3758)
- Meyer EL, et al. (2025). Why and how should we simulate platform trials? Learnings from EU-PEARL. *BMC Med Res Methodol*. [doi:10.1186/s12874-024-02453-6](https://doi.org/10.1186/s12874-024-02453-6) (not read in full)
- Milkman KL, et al. (2021). Megastudies improve the impact of applied behavioural science. *Nature*. [doi:10.1038/s41586-021-04128-4](https://doi.org/10.1038/s41586-021-04128-4) (not read in full)
- Neuenschwander B, et al. (2015). Robust exchangeability designs for early phase clinical trials with multiple strata. *Pharm Stat*. [doi:10.1002/pst.1730](https://doi.org/10.1002/pst.1730) (not read in full)
- Ouma LO, et al. (2025). Master protocols in low- and middle-income countries. *BMJ Glob Health*. [doi:10.1136/bmjgh-2024-018561](https://doi.org/10.1136/bmjgh-2024-018561) (not read in full)
- Park JJH, et al. (2019). Systematic review of basket trials, umbrella trials, and platform trials: a landscape analysis of master protocols. *Trials*. [doi:10.1186/s13063-019-3664-1](https://doi.org/10.1186/s13063-019-3664-1)
- Park JJH, et al. (2022). Economic evaluation of cost and time required for a platform trial vs conventional trials. *JAMA Netw Open*. [doi:10.1001/jamanetworkopen.2022.21140](https://doi.org/10.1001/jamanetworkopen.2022.21140)
- Robertson DS, et al. (2023). Response-adaptive randomization in clinical trials: from myths to practical considerations. *Stat Sci*. [doi:10.1214/22-STS865](https://doi.org/10.1214/22-STS865) (not read in full)
- Saville BR, Berry SM (2016). Efficiencies of platform clinical trials: a vision of the future. *Clin Trials*. [doi:10.1177/1740774515626362](https://doi.org/10.1177/1740774515626362) (not read in full)
- Stallard N, et al. (2026). Optimal designs for phase II adaptive platform trials with independent treatment comparisons. *Stat Methods Med Res*. [doi:10.1177/09622802261510570](https://doi.org/10.1177/09622802261510570) (not read in full)
- Verkerk K, et al. (2026). Prospective evaluation of genomics-guided off-label treatment. *Nature*. [doi:10.1038/s41586-026-10405-x](https://doi.org/10.1038/s41586-026-10405-x)
- Wu Y, et al. (2025). Company sponsored platform trials: recommendations and lessons learned from cross-industry interviews. *Ther Innov Regul Sci*. [doi:10.1007/s43441-025-00792-0](https://doi.org/10.1007/s43441-025-00792-0) (not read in full)
- Zehetmayer S, Posch M, Koenig F (2022). Online control of the false discovery rate in group-sequential platform trials. *Stat Methods Med Res*. [doi:10.1177/09622802221129051](https://doi.org/10.1177/09622802221129051) (not read in full)
- Zhou J, et al. (2024). First report: PLATFORM study for precision treatment of rare tumors in China. *Cancer Lett*. [doi:10.1016/j.canlet.2024.217021](https://doi.org/10.1016/j.canlet.2024.217021) (not read in full)

Preprints on arXiv (not peer reviewed)

- Bofill Roig M, Glimm E, Mielke T, et al. (2023). Optimal allocation strategies in platform trials. arXiv:2304.03035; published in *Stat Methods Med Res* 2024, [doi:10.1177/09622802241239008](https://doi.org/10.1177/09622802241239008) (not read in full)
- D'Alessandro A, Adhikari S, Santacatterina M (2026). Causal survival analysis in platform trials with non-concurrent controls. [arXiv:2603.10989](https://arxiv.org/abs/2603.10989) (not read in full)
- Qian Y, Du Y, Zhang J, et al. (2026). Robust and data-adaptive integration of nonconcurrent data in platform trials via Gaussian processes. [arXiv:2605.14222](https://arxiv.org/abs/2605.14222) (not read in full)
- Santacatterina M, Macchiavelli Giron F, Zhang X, et al. (2024). Identification and estimation of causal effects using non-concurrent controls in platform trials. [arXiv:2404.19118](https://arxiv.org/abs/2404.19118) (not read in full)
- Sokolova A, Sokolov V (2026). E-values for adaptive clinical trials: anytime-valid monitoring in practice. [arXiv:2602.06379](https://arxiv.org/abs/2602.06379) (not read in full)
- Yao J, Robertson DS, Jaki T (2026). Online control of the family-wise error rate (FWER) for multi-stage platform trials. [arXiv:2611.06530](https://arxiv.org/abs/2611.06530) (not read in full)

</div>

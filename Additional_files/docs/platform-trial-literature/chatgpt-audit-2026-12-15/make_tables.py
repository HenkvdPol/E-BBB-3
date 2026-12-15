"""Build supplementary tables S1 (findings) and S2 (row-level verification) as LaTeX."""
import csv

def esc(s):
    rep = {'\\': r'\textbackslash{}', '&': r'\&', '%': r'\%', '$': r'\$', '#': r'\#',
           '_': r'\_', '{': r'\{', '}': r'\}', '~': r'\textasciitilde{}', '^': r'\textasciicircum{}'}
    return ''.join(rep.get(c, c) for c in s)

# ---------------------------------------------------------------- S1
# (id, location, finding, verdict, source and access, correction); strings are LaTeX already.
S1 = [
 ('T', 'Task 1. Definition table (185 rows)'),
 ('F1', 'R App.~A; H ``Definitions by source\'\'',
  'No field records whether a row is a definition, a design description, a review eligibility rule or an analogy. Provisional classification: 105 general definitions, 3 quoted definitions (rows 19, 96, 97), 53 design descriptions, 10 mixed, 7 eligibility or classification rules (13, 17, 18, 48, 70, 82, 109), 4 analogies (33, 34, 178, 179), 3 without definition (2, 5, 6).',
  'Structural weakness', 'Row texts; source texts for 75 rows (FT)',
  'Add an entry-type column; keep existing codes. Do not count 185 rows as definitions.'),
 ('F2', 'All rows',
  'Paraphrase and codes compared with the source for 75 rows: 54 accurate, 21 partly supported. 110 rows not content-checked (Table S2).',
  'Partly verified', 'PMC full texts (65), publisher PDFs via fetch (4), full texts read earlier in the project (6)',
  'Treat unchecked rows as unverified until read.'),
 ('F3', 'Row 61 (R l.~162)',
  'Ferreyro defines a platform as a randomised trial on a master protocol in one disease or syndrome; R is coded only ``in the illustration\'\'. Source adds that not every platform is adaptive.',
  'Code incomplete', 'Ferreyro 2026, PMC13754190 (FT)', 'Add R to definitional codes; note the source\'s adaptive caveat.'),
 ('F4', 'Row 103 (R l.~204)', 'Aisen: ``simultaneous and perpetual assessment\'\'; M coded only as possible.',
  'Code incomplete', 'Aisen 2021, PMC8136263 (FT)', 'Treat M and O as explicit.'),
 ('F5', 'Row 83 (R l.~184)', 'P and C are not in Roustit\'s defining sentence (randomised, adaptive, open end date, arms added or stopped by pre-established rules).',
  'Partly supported', 'Roustit 2023, PMC9756081 (FT)', 'Mark P and C as context.'),
 ('F6', 'Row 96 (R l.~197)', 'Li 2024 quotes the APTC definition; the ``adaptive umbrella\'\' framing behind code B is not in it.',
  'Partly supported', 'Li 2024, PMC11169036 (FT)', 'Mark B as authors\' framing.'),
 ('F7', 'Row 9 (R l.~103)', 'Meyer et al.\\ state that platform trials are ``adaptive by nature\'\'; the row does not record this, and it contradicts the proposed split into adaptive and non-adaptive platforms.',
  'Partly supported', 'Meyer 2025, PMC11740366 (FT)', 'Record the statement; use it in the definition (F34).'),
 ('F8', 'Rows 163--168, 170--171, 173--174 (R l.~266--277)', 'Marked ``abstract, could not access full text\'\' although arXiv full texts are open; codes rest on abstracts. Published versions exist for rows 166, 170, 173.',
  'Access claim implausible', 'arXiv API (Abs)', 'Read full texts; cite journal versions (Stat Biopharm Res 2025; SoftwareX 2023; Pharm Stat).'),
 ('F9', 'Row 128 (R l.~229)', 'Marked abstract only; an author manuscript is open in PMC7614610.',
  'Access understated', 'Robertson 2023, PMC7614610 (FT)', 'Update access.'),
 ('F10', 'Rows 180--185 (R l.~284--289)', 'Filed under ``Other sciences\'\' but are clinical or health-services trials (CBT, eye care, clinical AI, Niger programme).',
  'Misgrouped', 'Row texts; PMC (FT) for 181--184', 'Move to ``Trials in practice\'\'.'),
 ('F11', 'Rows 20/21; 7/8', 'DRUP appears twice (acknowledged); rows 7 and 8 share one PMC link (Koenig 2024).',
  'Duplication', 'Identifier check', 'Count DRUP once in tallies.'),
 ('F12', 'Rows 72, 78, 99, 130, 156', 'Claimed ``full text\'\' via PMC, but the PMC records hold only front matter or abstract; the cited passages could not be checked.',
  'Not verifiable here', 'PMC records', 'Obtain publisher full text.'),
 ('T', 'Task 2. References'),
 ('F13', 'All rows; brief refs.~1--25', 'No fabricated reference: 130 DOIs (Crossref), 66 PMC, 48 PubMed, 21 arXiv and 4 NCT records resolve to works matching the labels, except F14--F15.',
  'Verified', 'Crossref, NCBI, arXiv, ClinicalTrials.gov', '---'),
 ('F14', 'Row 116 (R l.~217); H', 'DOI 10.1016/j.conct.2025.101450 returns 404.',
  'Incorrect identifier', 'Crossref; Shimizu 2025, PMC11889599 (FT)', 'Use 10.1016/j.conctc.2025.101450.'),
 ('F15', 'Row 150 (R l.~252)', 'Labelled ``Kopil 2026\'\'; first author is Schneider RB (Kopil third). DOI and PMC copy are a medRxiv preprint.',
  'Misattributed', 'Crossref; PubMed 43060735 (FT)', 'Relabel ``Schneider 2026 (preprint)\'\'.'),
 ('F16', 'Rows 7, 80 (R l.~101, 181); E l.~11, 13', '``Full text\'\' for Woodcock \\& LaVange and Berry 2015 rests on unofficial copies (aub.edu.lb, jvsmedicscorner.com) of paywalled articles.',
  'Access overstated', 'Crossref; host names', 'Cite publisher DOIs; state access honestly.'),
 ('F17', 'Rows 110, 152', 'Crossref lists an erratum for Butler 2025 (10.1016/S2214-109X(25)00239-6) and a Department of Error for RECOVERY 2022 (10.1016/S0140-6736(22)01866-9); neither row discloses it (E l.~110 mentions an appendix correction).',
  'Missing notice', 'Crossref', 'Link both notices.'),
 ('F18', 'E l.~14, 94, 124, 139', 'Notices exist for APTC, Kuznetsova and Cripps; Santacatterina journal version exists. What each notice changed was not verified.',
  'Partly verified', 'Crossref', '---'),
 ('T', 'Task 3. Numbers, regulatory readings, statistics, E-BBB-3'),
 ('F19', 'B p.~1; R l.~29--33; E l.~23', 'Griessbach: 110/13/4 duration; 43/8/39/37 framework; 51/127 Bayesian; 24/127 RAR; 93 common control; 90 non-industry; 57 oncology, 45 COVID-19; 74 added arms; 27 without changes incl.\\ 4 planned; 169/353.',
  'Verified', 'Griessbach 2024, Tables 1--3 (FT)', '---'),
 ('F20', 'B p.~1; R App.~B l.~297--316', 'Registry 1,643 + 440 $-$ 367 = 1,716; 406 kept (297/73/36 by allocation); 224, 158, 173, 33, 26, 34, 31, 19, 138, 231; 71/158 and 226/248; 9 HEALEY records. PubMed: 96 records, 95 DOIs (PMIDs 43075557, 43069460), flags 72/7/4 and 28, 33, 5, 3, 42, 32. arXiv: 43 records, 12 from 2026, 33 stat.ME; only Chen et al.\\ mention basket or umbrella.',
  'Verified', 'Project files at commit 04071f3 and search caches', 'The literal-filter count of 404 was not reproduced.'),
 ('F21', 'B p.~2; R l.~37--41; E l.~114--115', 'DRUP: 1,621 starters; 1,610 analysed after excluding 11 who started after 1 June 2024; 1,363 evaluable; 37 drugs; cut-off 1 November 2024; 209 cohorts; 14 of 15 stage-2 cohorts successful. Haj Mohammad: 218 open cohorts, median 2 patients; $\\alpha$ 7.8\\%, power 85\\%, 10\\% vs 30\\%.',
  'Verified', 'Verkerk 2026 (FT); Haj Mohammad 2024, PMC11332463 (FT)', '---'),
 ('F22', 'B p.~2; R l.~43--45; E l.~42; H C12', 'The 2022 Dutch assessment used stage-3 data: 137 started nivolumab (ITT), 50 confirmed responses (6 CR, 44 PR), ORR 36.5\\%, cut-off 8 March 2022; plot of 130 treated $\\ge$1 week.',
  'Verified', 'Zorginstituut report pp.~21--24 (Fetch)', 'Keep. This reverses our Appendix C sentence.'),
 ('F23', 'B p.~2; R l.~43; E l.~115', '``DRUP later reported 130 evaluable patients\'\': Verkerk says 130 MSI-H patients were included in or treated in stage 3; only a figure legend concerns evaluable patients.',
  'Partly supported', 'Verkerk 2026 (FT)', 'Write ``130 stage-3 patients\'\'.'),
 ('F24', 'B p.~2; E l.~42', 'Coverage ``from 1 July 2022\'\': month confirmed; exact date not seen in the primary text read.',
  'Partly verified', 'Zorginstituut summary page (Fetch)', 'Cite the page that states the date.'),
 ('F25', 'E l.~15, 22, 24--27, 71, 116, 135; R l.~33, 55, 63', 'Park 2019 (83; 49/18/16; 15/16 randomised), Pitre (98; 16 from 2019 review; 2015--2022), Massonnaud (189; 58/56/20/55; 25/111; 16 perpetual; 39/42; 26/39; two shared code), Gilbert (12: 4/3/5), Ouma (102; 54 LMICs; 36 platforms; 60/102; China 53 vs 52; 5/102), Park 2022, Mitchell (10 groups; 18/15/53), Task\\\'en (19 countries; 11), Milkman (61,293; 53 + control), Sasaki, Koenig (no extrapolation).',
  'Verified', 'PMC full texts; PubMed abstracts (Massonnaud, APTC, Sasaki)', 'Gilbert\'s own Table 2 lists 4 umbrella trials (13 in total); note the source inconsistency.'),
 ('F26', 'E l.~29; H C10', 'McLennan response rate given as ``below 30\\%\'\'; source: ``no higher than 30\\%\'\'.',
  'Imprecise', 'McLennan 2026, PMC13047460 (FT)', 'Use the source wording.'),
 ('F27', 'B p.~2; R l.~49--53; E l.~37', 'FDA June 2026 draft: definition (l.~41--43), randomised focus (l.~81--82), concurrently eligible controls, rare exceptions agreed with FDA before the trial (l.~280--282), no multiplicity adjustment across distinct drugs but control for doses, formulations and endpoints (l.~541--561), $\\sqrt{k}$:1 from a z-test with fixed $N$, equal effects and variances (l.~902--929).',
  'Verified', 'FDA 2026 draft (Fetch)', '---'),
 ('F28', 'B p.~1--2; R l.~20, 49--53; E l.~38', 'EMA draft: one target population, common or separate controls, arms added or terminated (l.~50--61); RAR not supported (l.~181--183); non-concurrent controls usually not acceptable, unique exceptions (l.~257--264); simpler designs preferred (l.~503--504); basket, umbrella, Bayesian and single-arm designs not mentioned. Strong FWER control is required for hypotheses ``related to the same overall question\'\' (l.~384--386), broader than ``one regulatory decision\'\'.',
  'Verified; one paraphrase narrows', 'EMA/217509/2026 (Fetch)', 'Quote ``same overall question\'\'.'),
 ('F29', 'B p.~1; R l.~21, 27; E l.~39', 'EU Q\\&A: shared framework, entry and exit by pre-specified rules; randomised concurrent control standard ``where appropriate and feasible\'\' (p.~16); acceptability of no control not addressed (p.~18).',
  'Verified', 'EC/EMA/HMA Q\\&A 2022 (Fetch)', '---'),
 ('F30', 'B p.~1; R l.~11, 27; E l.~43, 55', 'EU-PEARL: ``by definition an extension of an Umbrella Trial\'\'; FDA--NIH glossary definition; ICH E20 work plan projects Step 3 and 4 sign-off for February 2027; ACTA 2025 defines an adaptive platform on p.~6.',
  'Verified', 'EU-PEARL D2.1; MoRE glossary; ICH work plan; ACTA 2025 (Fetch)', 'ACTA reverses our earlier note.'),
 ('F31', 'R l.~291; H Part 1, X169', 'Mahar et al.\\ ``even allow only one intervention against control at a time\'\': the source requires ``at least one intervention\'\' and describes multi-arm platforms.',
  'Overstated', 'Mahar 2025, MJA (Fetch)', 'Delete or rephrase as an inference.'),
 ('F32', 'B p.~2; R l.~75; H A4, protocol review', 'Statements on e-processes (Ville), fixed-look e-values, FDR, $1-0.95^{10}\\approx40.1\\%$ and $\\sqrt{k}$:1 assumptions.',
  'Verified', 'Standard theory; recomputed', '---'),
 ('F33', 'H A4; B p.~2; R l.~75--77', '``Not supported\'\' was assigned without any E-BBB-3 protocol. The project framework tests each basket at one-sided $\\alpha=0.05$ without multiplicity correction, with an EXNEX-informed e-value. For 5 or 10 independent null baskets, $P(\\ge1$ false rejection$)$ = 22.6\\% or 40.1\\%. FDA\'s position on separate drug objectives concerns randomised comparisons.',
  'Mislabelled; caution correct', 'framework.tex l.~104, 179--181 (one $\\alpha$ per basket, no multiplicity correction; platform-wide claims need a separate strategy); evalue-step3-grid README; FDA, EMA drafts', 'Use ``not assessable from the files\'\'; withdraw our ``fits FDA\'\'; define claim families (FWER or e-BH).'),
 ('T', 'Task 4. Proposed definition and missing literature'),
 ('F34', 'B p.~1; R l.~5, 69--71; H A5', 'Entry and exit are moved out of the core into an ``adaptive platform\'\'. FDA, MoRE, EU Q\\&A, EU-PEARL, Woodcock \\& LaVange, APTC, Meyer and the Park, Griessbach and Pitre eligibility rules put them in the core; only EMA (fixed arms) and Ferreyro support the split.',
  'Too broad', 'Sources in F7, F27--F30; rows 1, 4, 7, 12, 13, 17, 46, 70', 'Core: one master protocol, several interventions, entry and exit under pre-specified rules; EMA fixed arms as exception.'),
 ('F35', 'Same', '``Usually organised around a master protocol\'\' weakens the feature almost all sources share; ``in sequence\'\' admits a series of separate trials.',
  'Too broad', 'As F34', 'Require one master protocol (single trial).'),
 ('F36', 'Same', 'The subtype relevant to E-BBB-3 is not named: nonrandomised, biomarker-stratified cohorts with staged rules (DRUP, FOCU.SE, POP, DRUP-like trials in 11 countries).',
  'Omission', 'Verkerk; FOCU.SE PMC13081547; POP PMC11332531; Task\\\'en (FT)', 'Name the subtype explicitly.'),
 ('F37', 'All documents', 'Missing: basket borrowing (Thall 2003; Cunanan 2017; Kaizer 2018; Hobbs \\& Landin 2018; Psioda 2021; Zheng \\& Wason 2022), anytime-valid foundations and e-value multiplicity (Shafer 2021; Vovk \\& Wang 2021; Howard 2021; Wang \\& Ramdas 2022; Ramdas 2023; Gr\\"unwald 2024; Turner 2024), taxonomy reviews (Redig \\& J\\"anne 2015; Renfro \\& Sargent 2017; Siden 2019; Collignon 2020; Meyer 2020), precision-oncology comparators (NCI-MATCH, TAPUR, Hyman 2015, SHIVA).',
  'Gap', 'DOIs verified via Crossref; not read in full', 'Add, prioritising borrowing and e-BH.'),
 ('T', 'Task 5. Consistency across the four documents'),
 ('F38', 'R App.~A vs H', 'All 185 rows identical in text and codes; review links are a subset of the HTML links.',
  'Consistent', 'Text comparison', '---'),
 ('F39', 'B vs R \\S\\S1--5; E', 'The brief condenses the review; all numbers agree across documents.',
  'Consistent', 'Text comparison', '---'),
 ('F40', 'R l.~343--375 vs B', 'The review says its 29 references ``correspond to the brief\'\', but the brief cites 1--25 only.',
  'Inconsistent', 'Text comparison', 'Mark 26--29 as review-only.'),
 ('F41', 'H A4 vs B p.~2, R l.~75', 'A4 is ``Not supported\'\'; the brief and review call the classification ``provisional\'\'.',
  'Inconsistent', 'Text comparison', 'Align on ``not assessable\'\'.'),
 ('F42', 'R l.~291 vs row 108', '``Reading the table\'\' overstates Mahar (F31) while row 108 codes M as possible, not required.',
  'Inconsistent', 'Text comparison', 'Align with row 108.'),
 ('F44', '\\texttt{framework.tex} Definition~1 (on \\texttt{main} since PR~\\#18)', 'The framework now states our original working definition verbatim (platforms ``extend\'\' basket and umbrella trials; ``typically\'\' a response-based expansion model). The literature review (\\S5) and this audit (F34--F36) both recommend revising it.', 'Inconsistent (project)', 'framework.tex l.~65--68; review \\S5', 'Decide which definition E-BBB-3 uses and align framework.tex, the review and the brief.'),
 ('T', 'Not verified in this audit'),
 ('F43', 'Various', 'Content of 110 rows (Table S2); 27 web-page-only rows except MoRE, EU-PEARL, ACTA and Mahar; what the Kuznetsova and Cripps notices changed; the literal registry filter (404); ChatGPT\'s topic re-screen of arXiv abstracts; ``respondents disagreed\'\' on the cost of adding an arm.',
  'Unverified', '---', 'Check before relying on them.'),
]

out = [r'\begin{longtable}{@{}>{\raggedright\arraybackslash}p{0.6cm}>{\raggedright\arraybackslash}p{2.6cm}>{\raggedright\arraybackslash}p{8.0cm}>{\raggedright\arraybackslash}p{2.1cm}>{\raggedright\arraybackslash}p{3.6cm}>{\raggedright\arraybackslash}p{4.6cm}@{}}',
       r'\caption{All findings. Locations: B brief (page), R revised review (line), E evidence table (line), H validation report (section), row = definition-table row. Access: FT full text, Abs abstract, Fetch publisher page or PDF read through a fetch tool.}\label{tab:S1}\\',
       r'\toprule ID & Location & Finding & Verdict & Source (access) & Proposed correction\\ \midrule \endfirsthead',
       r'\toprule ID & Location & Finding & Verdict & Source (access) & Proposed correction\\ \midrule \endhead',
       r'\bottomrule \endfoot']
for e in S1:
    if e[0] == 'T':
        out.append(r'\multicolumn{6}{@{}l}{\textbf{' + e[1] + r'}}\\[2pt]')
    else:
        out.append(' & '.join(e) + r'\\[3pt]')
out.append(r'\end{longtable}')
open('S1.tex', 'w').write('\n'.join(out))

# ---------------------------------------------------------------- S2
R = list(csv.DictReader(open('definition_table_verification_log.csv')))
tmap = {'explicit definition (general)': 'Def', 'explicit definition quoted from another source': 'Def-q',
        'design description (specific trial, proposal or model setting)': 'Des',
        'mixed: general definition plus design description': 'Mix',
        'inclusion or classification criteria (review)': 'Elig', 'analogy (outside clinical treatment trials)': 'Ana',
        'no definition': 'None'}
def idshort(s):
    if 'URL only' in s: return 'URL'
    bad = [x for x in s.split('; ') if 'ok' not in x]
    return 'ok' if not bad else 'ok; ' + '; '.join(bad)
def cshort(s):
    if s.startswith('verified'): return 'V'
    if s.startswith('partly'): return 'P'
    return '--'
rows = [r'\begin{longtable}{@{}r>{\raggedright\arraybackslash}p{6.6cm}l>{\raggedright\arraybackslash}p{3.6cm}c>{\raggedright\arraybackslash}p{10.0cm}@{}}',
        r'\caption{Row-level verification of the 185 definition-table entries (full notes in \texttt{definition\_table\_verification\_log.csv}). Type: Def general definition, Def-q quoted, Des design description, Mix mixed, Elig eligibility rule, Ana analogy, None no definition (provisional, firm only where content was checked). Identity: identifiers resolved to the named work (URL: web link only, not resolved). Content: V verified, P partly verified, -- not checked. Codes were left unchanged.}\label{tab:S2}\\',
        r'\toprule Row & Source (as labelled) & Type & Identity & Content & Issue\\ \midrule \endfirsthead',
        r'\toprule Row & Source (as labelled) & Type & Identity & Content & Issue\\ \midrule \endhead',
        r'\bottomrule \endfoot']
import json, re
RV = {}
for l in open('chatgpt_documents/platform_trials_review.md', encoding='utf-8'):
    mm = re.match(r'^\|\s*(\d{1,3})\s*\|([^|]*)\|', l)
    if mm: RV[mm.group(1)] = (mm.group(2).strip(),)
def label(n):
    s = RV[str(n)][0]
    t = re.sub(r'\[([^\]]+)\]\([^)]+\)', r'\1', s)
    t = re.sub(r'\s*\((abstract|publisher)[^)]*\)', '', t)
    return t.strip()
for r in R:
    iss = r['issue']
    first = re.split(r'(?<=[a-z0-9)])\. (?=[A-Z])', iss)[0] if iss else ''
    short = re.sub(r'"([^"]*)"', r"``\1''", esc(first[:170])) + (r'\ldots{}' if len(first) > 170 else '')
    rows.append(' & '.join([r['row'], esc(label(int(r['row']))[:70]), tmap[r['entry_type_by_auditor']],
                            esc(idshort(r['identity_check'])), cshort(r['content_check']), short]) + r'\\')
rows.append(r'\end{longtable}')
open('S2.tex', 'w').write('\n'.join(rows))
print(len(S1), len(R))

# Platform-trial literature review (10 December 2026, updated 15 December 2026)

Background research for the platform definition used in E-BBB-3 (see `Additional_files/docs/platform-definition.md` and Definition 1 in `Additional_files/framework.tex`, both on `main` since PR #18).

| File | Content |
|---|---|
| `platform_trials_review.md` | Two-page review (body) with Table 1 by perspective and a proposed definition; Appendix A (definition of each source compared with our working definition), Appendix B (ClinicalTrials.gov, PubMed and arXiv check), Appendix C (corrections), references |
| `platform_trials_review.pdf` | Rendered A4 version: pages 1–2 are the review; appendices and references follow |
| `evidence_table.md` | About 70 sources by perspective (definitions, meta-research, regulators and HTA, industry, hospitals and ethics, statistics, designs in use, other sciences), each with its reading depth |
| `ctgov_platform_trials_coded.csv` | 406 ClinicalTrials.gov records describing themselves as platform trials, with keyword-coded design features (API v2, 15 Dec 2026) |
| `ctgov_landmark_platforms.json` | How nine landmark trials describe themselves in the registry |
| `pubmed_platform_trial_reports_coded.csv` | 96 PubMed trial reports (2024–2026) mentioning platform trials, keyword-coded |
| `arxiv_platform_trial_papers.csv`, `arxiv_platform_trial_definitions.csv` | 43 arXiv papers on platform trials and their defining sentences |
| `chatgpt_validation_prompt.md` | Two-part validation prompt for ChatGPT (audit of the 15 December version at commit `04071f3`, then omissions and a corrected brief); replaces the earlier check prompt |
| `style.css` | Stylesheet used to render the PDF |
| `chatgpt-audit-2026-12-15/` | Independent audit of ChatGPT's 15 December revision: a two-page LaTeX audit with supplementary tables (findings F1–F44; row-level checks of all 185 definition-table entries), the verification log and ChatGPT's four documents as received |

Rebuild the PDF with:

```bash
pandoc platform_trials_review.md -s --css style.css --metadata pagetitle="Platform trials review" -o platform_trials_review.html
google-chrome --headless --no-pdf-header-footer --print-to-pdf=platform_trials_review.pdf platform_trials_review.html
```

Sources marked "(not read in full)" were read at abstract or snippet level only; check them before reusing a number. Regulatory documents were read through a web-fetch summary of their full text; the quoted positions should be checked against the PDFs.

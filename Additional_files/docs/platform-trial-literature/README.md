# Platform-trial literature review (10 December 2026)

Background research for the platform definition used in E-BBB-3 (see `Additional_files/docs/platform-definition.md` on branch `platform/2026-12-07`).

| File | Content |
|---|---|
| `platform_trials_review.md` | Two-page review (body) with Table 1 comparing definitions by perspective, a proposed definition, and references |
| `platform_trials_review.pdf` | Rendered A4 version: pages 1–2 are the review, pages 3–4 the references |
| `evidence_table.md` | About 70 sources by perspective (definitions, meta-research, regulators and HTA, industry, hospitals and ethics, statistics, designs in use, other sciences), each with its reading depth |
| `chatgpt_check_prompt.md` | Prompt for an independent check of the claims, the argument and missing literature by ChatGPT |
| `style.css` | Stylesheet used to render the PDF |

Rebuild the PDF with:

```bash
pandoc platform_trials_review.md -s --css style.css --metadata pagetitle="Platform trials review" -o platform_trials_review.html
google-chrome --headless --no-pdf-header-footer --print-to-pdf=platform_trials_review.pdf platform_trials_review.html
```

Sources marked "(not read in full)" were read at abstract or snippet level only; check them before reusing a number. Regulatory documents were read through a web-fetch summary of their full text; the quoted positions should be checked against the PDFs.

# NAR Genomics and Bioinformatics submission package

Proposed category **Standard Paper**. The paper extends the original SCAN-B report with analyses of continuous scores, expected reclassification, explanation agreement and noise transfer. [Scope and criteria](https://academic.oup.com/nargab/pages/scope_and_criteria)

## Files and submission address

- [Manuscript PDF](manuscript.pdf) contains the text, tables, six figures with alt text, and references.
- [Supplement PDF](supplement.pdf) contains the protocol details, sensitivity results, diagnostics, and reporting checklists.
- [Cover letter PDF](cover-letter.pdf) is a draft from the corresponding author to the editors.
- [Separate vector figures](../../results/figures/) are available if the submission form requests them.
- [ScholarOne submission portal](https://mc.manuscriptcentral.com/nargab)
- [Journal website](https://academic.oup.com/nargab) and [editorial office contact](https://academic.oup.com/nargab/pages/author-guidelines#contact-us)

## Author confirmations before upload

Hamid Jahani designed the study, wrote code, and contributed to manuscript writing. Nilofar Arabi contributed to data cleaning, coding, manuscript writing, and review. She approved the manuscript package and the stated authorship roles. Her affiliation is the Electrical Engineering Department, Yazd University, Yazd, Iran. The authors confirmed ethics approval for this secondary analysis, no funding, and no competing interests. They reviewed and validated the code, analysis, and manuscript.

1. Link Hamid Jahani's ORCID to his ScholarOne account as corresponding author. The author requested to omit his postal code from the title page. Confirm with the editorial office whether the journal will accept the affiliation without it. [Author guidelines](https://academic.oup.com/nargab/pages/author-guidelines)
2. Provide the name of the reviewing body that approved this secondary analysis and the approval reference if available. Confirm Hamid Jahani's approval to submit, exclusive consideration, and any overlapping work. [Author guidelines](https://academic.oup.com/nargab/pages/author-guidelines)
3. Authorize a public versioned archive and choose an OSI-approved license. Supply a reviewer-accessible release with the source, machine-readable results, pinned environment, and run instructions. Retain the `protocol-v1` and `models-frozen-v1` Git refs because the pipeline requires them. The journal scope specifies a GitHub release archived in Zenodo before acceptance. The shared NAR deposition policy names Figshare for DOI archiving of Git-hosted code before submission. Confirm which archive the editorial office expects for this package, then update the data statement and cover letter with the verified link and DOI. [Journal software criteria](https://academic.oup.com/nargab/pages/scope_and_criteria) · [NAR deposition policy](https://academic.oup.com/nar/pages/data_deposition_and_standardization)
4. Complete ScholarOne's Data Availability, Standardization, and Reproducibility Checklist. Provide at least six expert referee suggestions after screening them for conflicts. [Submission instructions](https://academic.oup.com/nargab/pages/author-guidelines)

The available data and code records include the [input manifest](../../results/data_manifest.json), [GEO development accession](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81538), [GEO validation accession](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058), [pipeline instructions](../../README.md), [generated results](../../results/), and [clean-checkout audit](../../reports/FINAL_AUDIT.md).

## Rebuild

Run from the repository root in PowerShell.

```powershell
Push-Location -LiteralPath 'manuscript'
try {
    latexmk -pdf -interaction=nonstopmode -halt-on-error '-outdir=../submission/nargab' '../submission/nargab/manuscript.tex' '../submission/nargab/supplement.tex' '../submission/nargab/cover-letter.tex'
} finally {
    Pop-Location
}
```

The PDFs use the journal's initial-submission single-column layout. They share the manuscript's study text, displays, result registry, and bibliography.

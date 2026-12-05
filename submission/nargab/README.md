# NAR Genomics and Bioinformatics submission package

Proposed category **Standard Paper**. The paper extends the original SCAN-B report with analyses of continuous scores, expected reclassification, explanation agreement and noise transfer. [Scope and criteria](https://academic.oup.com/nargab/pages/scope_and_criteria)

## Files and submission address

- [Manuscript PDF](manuscript.pdf) contains the text, tables, six figures with alt text, and references.
- [Supplement PDF](supplement.pdf) contains the protocol details, sensitivity results, diagnostics, and reporting checklists.
- [Cover letter PDF](cover-letter.pdf) is prepared for the corresponding author to review before submission.
- [Separate vector figures](../../results/figures/) are available if the submission form requests them.
- [ScholarOne submission portal](https://mc.manuscriptcentral.com/nargab)
- [Journal website](https://academic.oup.com/nargab) and [editorial office contact](https://academic.oup.com/nargab/pages/author-guidelines#contact-us)

## Author confirmations before upload

Hamid Jahani designed the study, wrote code, and contributed to manuscript writing. Nilofar Arabi contributed to data cleaning, coding, manuscript writing, and review. She approved the manuscript package and the stated authorship roles. Her affiliation is the Electrical Engineering Department, Yazd University, Yazd, Iran. The authors confirmed no funding and no competing interests. They reviewed and validated the code, analysis, and manuscript. The ethics section describes the public-data secondary analysis and reports the source investigators' oversight and consent.

1. Hamid will link his ORCID (0000-0002-2302-7674) to ScholarOne later. The listed postal codes are institutional postal codes; no personal or residential postal code is included. [Author guidelines](https://academic.oup.com/nargab/pages/author-guidelines)
2. Hamid Jahani confirms that this NAR manuscript is not under consideration elsewhere and has no overlapping text, data, or analyses with other work. [Author guidelines](https://academic.oup.com/nargab/pages/author-guidelines)
3. The updated MIT-licensed software release is public at https://doi.org/10.5281/zenodo.24855355 (version 0.1.1; source commit a3c05b90c8868e10518c7d593785034c685be2ef), and the code is public at [GitHub](https://github.com/Hamid-Jahani/scanb-replicate-repeatability-public). The tracked archive checksum was verified after upload. Retain the protocol-v1 and models-frozen-v1 Git refs because the pipeline requires them. [Journal software criteria](https://academic.oup.com/nargab/pages/scope_and_criteria).
4. At submission, complete ScholarOne's Data Availability, Standardization, and Reproducibility Checklist and enter the six potential reviewer suggestions; Hamid reviewed them and confirmed there are no conflicts. Registration and patient/public involvement statements are included in the manuscript. [Submission instructions](https://academic.oup.com/nargab/pages/author-guidelines)

Potential referee names, public contacts, and expertise notes are in [reviewer suggestions](reviewer-suggestions.md); Hamid has reviewed the six suggestions and confirmed that there are no conflicts; the list is ready to enter.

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

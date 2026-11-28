# AGENTS.md

This repository produces one scientific paper. The full, approved execution plan is `CODEX_PLAN.md`. Read it completely before doing anything, then execute its phases P0–P13 in order.

## Standing rules

1. **Follow `CODEX_PLAN.md`.** Section 4 is a locked study design. Do not add, drop or change analyses. If something cannot be done as written, apply the fallback named in the plan, or log the smallest possible change in `protocol/DEVIATIONS.md`.
2. **Run autonomously.** Do not stop to ask questions. Human-only decisions go to `reports/HUMAN_TODO.md` and a visible `\todoHuman{...}` placeholder in the LaTeX.
3. **Never fabricate.** No invented numbers, citations, DOIs, quotes, approvals, authors or disclosures. Every result number in the manuscript comes from `results/numbers.json` through `\res{key}`. Every citation must be in `literature/verified.csv`.
4. **Protect the validation data.** Nothing fitted, tuned or selected may read GSE96058. Tag `protocol-v1` before any QC or model touches validation expression values; tag `models-frozen-v1` before scoring.
5. **Report everything prespecified,** including null and unflattering results. Never pick a favourable task or model for the abstract.
6. **Test first, commit often.** Write the test, see it fail, implement, see it pass, commit. Keep `reports/STATUS.md` current so a new session can resume from it.
7. **Respect the machine.** Windows 11, PowerShell, 16 GB RAM, about 6.8 GB free on `G:`. Quote paths (the project path contains spaces). Never write a decompressed copy of the validation matrix. Keep `work/` under 1.5 GB.

## Commands

- Environment: `uv venv --python 3.12`, then `uv sync`
- Tests: `uv run pytest -q`
- Pipeline: `uv run python -m scanb.cli <stage>` (stages listed in `CODEX_PLAN.md`, section 5)
- Manuscript: `latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex` inside `manuscript/`

## Existing files (do not modify)

- `datasets/` — public GEO files for GSE81538 and GSE96058 (read-only, git-ignored)
- `papers/` — five reference PDFs (read-only, git-ignored)
- `SCAN-B Manuscript.md` — superseded draft; move it to `archive/` in P0 and do not reuse its text as results

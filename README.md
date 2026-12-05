# SCAN-B classifier repeatability

The approved study plan is in [CODEX_PLAN.md](CODEX_PLAN.md). The repository rules are in [AGENTS.md](AGENTS.md). Use Windows PowerShell from the repository root and keep the supplied GEO files in `datasets/` and the local literature in `papers/`.

The public source-code repository is [Hamid-Jahani/scanb-replicate-repeatability-public](https://github.com/Hamid-Jahani/scanb-replicate-repeatability-public); the versioned software archive is [Zenodo DOI 10.5281/zenodo.24855355](https://doi.org/10.5281/zenodo.24855355).

The [NAR Genomics and Bioinformatics submission package](submission/nargab/) contains the journal-formatted manuscript, supplement, cover letter, and author confirmations.

```powershell
uv venv --python 3.12
uv sync
uv run pytest -q
```

Run available pipeline stages with `uv run python -m scanb.cli <stage>`. Consult [reports/STATUS.md](reports/STATUS.md) for the execution checkpoint. The protocol commit must be tagged `protocol-v1` before validation expression QC. The frozen model commit must be tagged `models-frozen-v1` before validation scoring. The compressed GEO sources remain read-only, and the validation CSV is never decompressed to disk.

`scripts/run_study.ps1` resumes checkpointed development work and advances through result generation in protocol order. It verifies an independent cold refit before the frozen model tag. `scripts/verify_reproduction.ps1` checks the reviewed version in a fresh clone with a junction to the read-only dataset directory.

The manuscript and supplement build from `manuscript/` using `latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex supplement.tex` once their generated inputs are available.

## License

The software is distributed under the [MIT License](LICENSE).

# SCAN-B classifier repeatability

The approved study plan is in [CODEX_PLAN.md](CODEX_PLAN.md). The repository rules are in [AGENTS.md](AGENTS.md). Use Windows PowerShell from the repository root and keep the supplied GEO files in `datasets/` and the local literature in `papers/`.

```powershell
uv venv --python 3.12
uv sync
uv run pytest -q
```

Run available pipeline stages with `uv run python -m scanb.cli <stage>`. Consult [reports/STATUS.md](reports/STATUS.md) for the execution checkpoint. The protocol commit must be tagged `protocol-v1` before validation expression QC. The frozen model commit must be tagged `models-frozen-v1` before validation scoring. The compressed GEO sources remain read-only, and the validation CSV is never decompressed to disk.

The manuscript and supplement build from `manuscript/` using `latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex supplement.tex` once their generated inputs are available.

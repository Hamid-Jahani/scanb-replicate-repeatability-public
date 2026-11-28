param(
    [ValidateRange(1, 4)] [int] $Workers = 4
)

$ErrorActionPreference = 'Stop'
$study = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..'))
$parent = Split-Path -Parent $study
$clone = Join-Path $parent ('scanb-reproduction-' + [guid]::NewGuid().ToString('N'))
$env:PYTHONHASHSEED = '0'
$env:UV_CACHE_DIR = Join-Path $study '.uv-cache'
$env:UV_PYTHON_INSTALL_DIR = Join-Path $study '.uv-python'

git -C $study diff --quiet HEAD
if ($LASTEXITCODE -ne 0) { throw 'Commit and verify the reviewed study version before reproduction.' }
git clone --no-hardlinks -- $study $clone
if ($LASTEXITCODE -ne 0) { throw 'Fresh study clone failed.' }
New-Item -ItemType Junction -Path (Join-Path $clone 'datasets') -Target (Join-Path $study 'datasets') | Out-Null
Push-Location -LiteralPath $clone
try {
    uv sync --locked
    if ($LASTEXITCODE -ne 0) { throw 'Fresh environment setup failed.' }
    uv run python -u -m scanb.cli all --workers $Workers
    if ($LASTEXITCODE -ne 0) { throw 'Fresh pipeline run failed.' }
    uv run python -m scanb.audit $study $clone
    if ($LASTEXITCODE -ne 0) { throw 'Final audit prerequisites are incomplete.' }
} finally {
    Pop-Location
}
Set-Location -LiteralPath $study
$statusPath = Join-Path $study 'reports/STATUS.md'
$status = Get-Content -LiteralPath $statusPath -Raw
$status = $status -replace '(?m)^\| P13 Reproducibility and hand-off \| [^|]+\|\r?$', '| P13 Reproducibility and hand-off | Complete. See FINAL_AUDIT.md. |'
Set-Content -LiteralPath $statusPath -Value $status -Encoding utf8NoBOM -NoNewline
git add -- reports/FINAL_AUDIT.md reports/HUMAN_TODO.md reports/STATUS.md
if ($LASTEXITCODE -ne 0) { throw 'Could not stage the verified hand-off.' }
git commit -m 'report: record clean-clone reproduction and submission audit'
if ($LASTEXITCODE -ne 0) { throw 'Could not commit the verified hand-off.' }
git tag submission-candidate-v1
if ($LASTEXITCODE -ne 0) { throw 'Could not tag the submission candidate.' }
Write-Output "Verified clean clone: $clone"

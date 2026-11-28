param(
    [ValidateRange(1, 8)] [int] $Workers = 4
)

$ErrorActionPreference = 'Stop'
$study = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..'))
Set-Location -LiteralPath $study
$env:PYTHONHASHSEED = '0'
$env:PYTHONFAULTHANDLER = '1'
$env:UV_CACHE_DIR = Join-Path $study '.uv-cache'
$env:UV_PYTHON_INSTALL_DIR = Join-Path $study '.uv-python'
$env:MPLCONFIGDIR = Join-Path $study 'work/matplotlib'

function Invoke-Checked {
    param([string] $Program, [string[]] $Arguments)
    & $Program @Arguments
    if ($LASTEXITCODE -ne 0) { throw "$Program exited with code $LASTEXITCODE ($($Arguments -join ' '))" }
}

function Invoke-Stage {
    param([string] $Name, [string[]] $Options = @())
    Write-Output "Starting $Name"
    Invoke-Checked uv (@('run', 'python', '-u', '-m', 'scanb.cli', $Name) + $Options)
}

function Invoke-Development {
    param([string] $Name, [string[]] $Options = @())
    $requested = $Workers
    while ($requested -ge 1) {
        $log = Join-Path $study "work/$Name-workers$requested.log"
        & uv run python -u -m scanb.cli $Name --workers $requested @Options 2>&1 | Tee-Object -FilePath $log
        $code = $LASTEXITCODE
        if ($code -eq 0) { return }
        $canRetryWithFewerWorkers = Select-String -LiteralPath $log -Pattern 'ArrayMemoryError|MemoryError|Unable to allocate|paging file is too small|TerminatedWorkerError' -Quiet
        if (!$canRetryWithFewerWorkers -or $requested -eq 1) { throw "$Name failed. See $log." }
        $requested = [Math]::Max(1, [Math]::Floor($requested / 2))
        Write-Warning "Resuming $Name with $requested workers after a worker or allocation failure."
    }
}

function Set-Phase {
    param([string] $Phase, [string] $Value)
    $path = Join-Path $study 'reports/STATUS.md'
    $content = Get-Content -LiteralPath $path -Raw
    $pattern = '(?m)^\| ' + [regex]::Escape($Phase) + '( [^|]+\| )[^|]+\|\r?$'
    $matcher = [regex]::new($pattern)
    if ($matcher.Matches($content).Count -ne 1) { throw "Could not identify one status row for $Phase" }
    $updated = $matcher.Replace($content, ('| ' + $Phase + '$1' + $Value + ' |'), 1)
    Set-Content -LiteralPath $path -Value $updated -Encoding utf8NoBOM -NoNewline
}

function Save-Phase {
    param([string] $Message, [string[]] $Files, [string] $Tag = '')
    Invoke-Checked uv @('run', 'pytest', '-q')
    Invoke-Checked git (@('add', '--', 'reports/STATUS.md') + $Files)
    Invoke-Checked git @('diff', '--cached', '--check')
    & git diff --cached --quiet
    if ($LASTEXITCODE -eq 1) {
        Invoke-Checked git @('commit', '-m', $Message)
    } elseif ($LASTEXITCODE -ne 0) {
        throw 'Git could not inspect the staged checkpoint'
    }
    if ($Tag) { Invoke-Checked git @('tag', $Tag) }

    if ((Test-Path -LiteralPath 'G:/.ssh/test') -and (git remote get-url origin) -eq 'git@github.com:Hamid-Jahani/scanb-replicate-repeatability.git') {
        $env:GIT_SSH_COMMAND = '"C:/Program Files/Git/usr/bin/ssh.exe" -F none -o BatchMode=yes -o IdentitiesOnly=yes -o StrictHostKeyChecking=yes -o UserKnownHostsFile=G:/.ssh/known_hosts -o HostKeyAlgorithms=ssh-ed25519 -i G:/.ssh/test'
        & git push origin main --tags
        if ($LASTEXITCODE -ne 0) { Write-Warning 'The local checkpoint is committed. GitHub push failed.' }
    }
}

Invoke-Checked git @('merge-base', '--is-ancestor', 'protocol-v1', 'HEAD')
$pidFile = Join-Path $study 'work/p3-develop.pid'
if ((Test-Path -LiteralPath $pidFile) -and !(Test-Path -LiteralPath 'work/develop_manifest.json')) {
    $candidate = [int](Get-Content -LiteralPath $pidFile)
    $driver = Get-CimInstance Win32_Process -Filter "ProcessId=$candidate"
    if ($driver -and $driver.CommandLine -like '*scanb.cli develop*') {
        Write-Output "Waiting for the existing checkpointed development process ($candidate)"
        Wait-Process -Id $candidate -ErrorAction SilentlyContinue
    }
}

& git show-ref --verify --quiet refs/tags/models-frozen-v1
if ($LASTEXITCODE -ne 0) {
    Invoke-Development develop
    Set-Phase P3 'First fit complete. Verifying a separately checkpointed cold refit.'
    Invoke-Development freeze @('--verify-refit')
    Set-Phase P3 'Complete. Frozen hashes reproduced in a cold refit.'
    Save-Phase 'analysis: freeze independently reproduced development models' `
        @('results/frozen_manifest.json', 'results/model_refit_verified.json', 'results/tables/development_performance.csv') `
        'models-frozen-v1'
}

Invoke-Stage score
Set-Phase P4 'Complete. Model hashes, determinism, and attribution checks passed.'
Save-Phase 'analysis: score frozen models and audit local explanations' @(
    'results/scores.parquet', 'results/tables/accuracy_points.csv',
    'results/tables/explanation_matches.csv', 'results/tables/score_checks.csv'
)

Invoke-Stage reliability
Set-Phase P5 'Complete. Primary, secondary, and sensitivity outputs generated.'
Save-Phase 'analysis: estimate paired repeatability and expected reclassification' @(
    'results/reclassification.parquet', 'results/tables/reliability.csv', 'results/tables/accuracy.csv',
    'results/tables/explanation_reliability.csv', 'results/tables/gene_noise_share.csv'
)

Invoke-Stage compare
Invoke-Stage controls
Set-Phase P6 'Complete. Model contrasts, training refits, and context analyses generated.'
Save-Phase 'analysis: compare model design and sources of instability' @(
    'results/tables/ridge_path.csv', 'results/tables/model_contrasts.csv', 'results/tables/discordance.csv',
    'results/tables/run_order.csv', 'results/tables/reader_context.csv', 'results/tables/representativeness.csv',
    'results/tables/training_refits.csv'
)

Invoke-Stage noise
Set-Phase P7 'Complete. Noise generators, validation, dose response, and difference bank generated.'
Save-Phase 'analysis: evaluate technical noise structure and transplants' @('results/tables', 'results/noise_bank.parquet')

Invoke-Checked uv @('run', 'python', '-c', 'from pathlib import Path; import yaml; from scanb.external import run_external; root=Path.cwd(); run_external(root,yaml.safe_load((root / "config/analysis.yaml").read_text(encoding="utf-8")))')
Set-Phase P8 'Complete. See the external-confirmation decision and annotation evidence.'
Save-Phase 'analysis: record external cohort compatibility decision' @('results/external_confirmation.json')

foreach ($name in @('figures', 'tables', 'numbers')) { Invoke-Stage $name }
Set-Phase P9 'Figures, tables, and numbers generated. Visual inspection of the six PNG files pending.'
Save-Phase 'report: generate figures tables and traceable manuscript numbers' @(
    'results/figures', 'results/numbers.json', 'results/number_sources.json', 'manuscript/generated'
)
Write-Output 'P9 outputs are ready for the required visual inspection.'

# Compile an inspection copy as soon as the study numbers are available. The
# figure, PDF, and reviewer checks remain separate acceptance steps.
Invoke-Stage paper
Set-Phase P11 'Study PDFs compiled for inspection. Figure and internal reviews remain pending.'
Save-Phase 'report: compile inspection copies from the study results' @('manuscript/main.pdf', 'manuscript/supplement.pdf')

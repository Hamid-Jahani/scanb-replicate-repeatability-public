param(
    [ValidateRange(1, 6)] [int] $Workers = 4
)

$ErrorActionPreference = 'Stop'
$study = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..'))
$candidate = 'submission-candidate-v1'
$env:PYTHONHASHSEED = '0'
$env:PYTHONFAULTHANDLER = '1'
$env:UV_CACHE_DIR = Join-Path $study '.uv-cache'
$env:UV_PYTHON_INSTALL_DIR = Join-Path $study '.uv-python'

function Invoke-ClonePipeline {
    param([int] $WorkerCount)

    New-Item -ItemType Directory -Path 'work' -Force | Out-Null
    $requested = $WorkerCount
    while ($requested -ge 1) {
        $log = "work/reproduction-workers$requested.log"
        uv run python -u -m scanb.cli all --workers $requested 2>&1 | Tee-Object -FilePath $log
        if ($LASTEXITCODE -eq 0) { return }
        $canRetry = Select-String -LiteralPath $log -Pattern 'ArrayMemoryError|MemoryError|Unable to allocate|paging file is too small|TerminatedWorkerError' -Quiet
        if (!$canRetry -or $requested -eq 1) { throw "Clean-clone pipeline failed. See $log." }
        $requested = if ($requested -gt 4) { 4 } else { [Math]::Max(1, [Math]::Floor($requested / 2)) }
        Write-Warning "Resuming the same clone with $requested workers after a worker or allocation failure."
    }
}

function Publish-Candidate {
    $remote = git -C $study remote get-url origin
    if ($LASTEXITCODE -ne 0 -or $remote -ne 'git@github.com:Hamid-Jahani/scanb-replicate-repeatability.git') {
        throw 'The audited candidate requires the configured private study repository.'
    }
    $env:GIT_SSH_COMMAND = '"C:/Program Files/Git/usr/bin/ssh.exe" -F none -o BatchMode=yes -o IdentitiesOnly=yes -o StrictHostKeyChecking=yes -o UserKnownHostsFile=G:/.ssh/known_hosts -o HostKeyAlgorithms=ssh-ed25519 -i G:/.ssh/test'
    $ref = "refs/tags/$candidate"
    $tags = @('refs/tags/protocol-v1', 'refs/tags/models-frozen-v1', $ref)
    $expected = @{}
    foreach ($tag in $tags) {
        $expected[$tag] = git -C $study rev-parse --verify $tag
        if ($LASTEXITCODE -ne 0) { throw "The local $tag tag is missing." }
    }
    $expected['refs/heads/main'] = $expected[$ref]
    git -C $study push --atomic origin "${ref}:refs/heads/main" @tags
    if ($LASTEXITCODE -ne 0) { throw 'The local candidate is audited. GitHub publication failed.' }
    $published = git -C $study ls-remote --refs origin refs/heads/main @tags
    if ($LASTEXITCODE -ne 0) { throw 'Could not verify the published refs on GitHub.' }
    foreach ($remoteRef in $expected.Keys) {
        if ("$($expected[$remoteRef])`t$remoteRef" -notin $published) {
            throw "GitHub did not return the expected object for $remoteRef."
        }
    }
}

git -C $study show-ref --verify --quiet "refs/tags/$candidate"
if ($LASTEXITCODE -eq 0) {
    Publish-Candidate
    return
}

git -C $study diff --quiet HEAD
if ($LASTEXITCODE -ne 0) { throw 'Commit and verify the reviewed study version before reproduction.' }
Push-Location -LiteralPath $study
try {
    uv run python -m scanb.audit $study --preflight
    if ($LASTEXITCODE -ne 0) { throw 'Complete the internal review before reproducing the study.' }
} finally {
    Pop-Location
}
$source = git -C $study rev-parse --verify HEAD
if ($LASTEXITCODE -ne 0 -or $source -notmatch '^[0-9a-f]{40}$') { throw 'Could not identify the reviewed study commit.' }
$clone = Join-Path (Split-Path -Parent $study) "scanb-reproduction-$source"
if (!(Test-Path -LiteralPath $clone)) {
    git clone --no-hardlinks -- $study $clone
    if ($LASTEXITCODE -ne 0) { throw 'Fresh study clone failed.' }
} else {
    $existingCommit = git -C $clone rev-parse --verify HEAD
    if ($LASTEXITCODE -ne 0 -or $existingCommit -ne $source) { throw 'The reproduction folder has a different commit.' }
    $existingOrigin = git -C $clone remote get-url origin
    if ($LASTEXITCODE -ne 0 -or [System.IO.Path]::GetFullPath($existingOrigin) -ne $study) {
        throw 'The reproduction folder belongs to a different repository.'
    }
    Write-Output "Resuming the reproduction in $clone"
}
$inputs = Join-Path $study 'datasets'
$link = Join-Path $clone 'datasets'
if (Test-Path -LiteralPath $link) {
    $datasetLink = Get-Item -LiteralPath $link
    if ($datasetLink.LinkType -ne 'Junction' -or $datasetLink.LinkTarget -ne $inputs) {
        throw 'The reproduction data path does not link to the original GEO inputs.'
    }
} else {
    New-Item -ItemType Junction -Path $link -Target $inputs | Out-Null
}
Push-Location -LiteralPath $clone
try {
    uv sync --locked
    if ($LASTEXITCODE -ne 0) { throw 'Fresh environment setup failed.' }
    uv run python -m scanb.audit $clone --preflight
    if ($LASTEXITCODE -ne 0) { throw 'The reviewed commit must contain the internal review records.' }
    $annotation = Join-Path $study 'work/mendeley-gene-annotations.tsv'
    if (Test-Path -LiteralPath $annotation) {
        New-Item -ItemType Directory -Path 'work' -Force | Out-Null
        Copy-Item -LiteralPath $annotation -Destination 'work/mendeley-gene-annotations.tsv'
        $externalReceipt = 'results/external_confirmation.json'
        $originalReceipt = 'work/committed-external-confirmation.json'
        if ((Test-Path -LiteralPath $externalReceipt) -and !(Test-Path -LiteralPath $originalReceipt)) {
            Move-Item -LiteralPath $externalReceipt -Destination $originalReceipt
        }
    }
    Invoke-ClonePipeline -WorkerCount $Workers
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
git tag $candidate
if ($LASTEXITCODE -ne 0) { throw 'Could not tag the submission candidate.' }
Publish-Candidate
Write-Output "Verified clean clone: $clone"

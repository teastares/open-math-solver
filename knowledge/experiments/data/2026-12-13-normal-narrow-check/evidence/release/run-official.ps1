param(
    [Parameter(Mandatory)]
    [switch] $Authorized,
    [Parameter(Mandatory)]
    [ValidatePattern('^[a-fA-F0-9]{64}$')]
    [string] $PairedProofSha256,
    [ValidateSet('All', 'Freeze', 'Run')]
    [string] $Phase = 'All'
)
$ErrorActionPreference = 'Stop'
if (-not $Authorized) { throw '须有单独的正式六阶段执行授权' }
$env:PYTHONUTF8 = '1'
$root = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../..')).Path
$driver = Join-Path $PSScriptRoot 'official.py'
$python = Join-Path $root '.tools/python-3.14.8/python.exe'
$runtime = Join-Path $PSScriptRoot 'official'
$plan = Join-Path $runtime 'plan.json'
$results = Join-Path $runtime 'results'

function Invoke-Recorded([string] $Name, [string[]] $Options) {
    $log = Join-Path $runtime "$Name.log"
    $status = Join-Path $runtime "$Name-status.json"
    if ((Test-Path -LiteralPath $log) -or (Test-Path -LiteralPath $status)) {
        throw "拒绝覆盖已有六阶段记录 $Name"
    }
    & $python -B $driver @Options '--authorized' 2>&1 | Tee-Object -FilePath $log
    $code = $LASTEXITCODE
    @{ step = $Name; exit_code = $code } | ConvertTo-Json -Compress |
        Set-Content -LiteralPath $status -Encoding utf8
    if ($code -ne 0) { exit $code }
}

Push-Location -LiteralPath $root
try {
    if ($Phase -ne 'Run') {
        New-Item -ItemType Directory -Path $runtime -ErrorAction Stop | Out-Null
        Invoke-Recorded 'freeze' @('freeze', '--output', $plan, '--paired-proof-sha256', $PairedProofSha256)
    }
    if ($Phase -eq 'Freeze') { return }
    $frozen = Get-Content -LiteralPath (Join-Path $runtime 'freeze-status.json') -Raw | ConvertFrom-Json
    if ($frozen.step -cne 'freeze' -or $frozen.exit_code -ne 0) { throw '未完成发布冻结' }
    $saved = Get-Content -LiteralPath $plan -Raw -Encoding utf8 | ConvertFrom-Json -AsHashtable
    if ($saved.paired_proof_sha256 -ne $PairedProofSha256) { throw '配对证明与冻结时不一致' }
    $hash = (Get-FileHash -Algorithm SHA256 -LiteralPath $plan).Hash.ToLowerInvariant()
    $options = @('--plan', $plan, '--plan-sha256', $hash, '--output', $results)
    foreach ($stage in @('compatibility-development','compatibility-probe','development','probe','netlib','highs')) {
        Invoke-Recorded $stage (@('run', '--stage', $stage) + $options)
    }
    Invoke-Recorded 'audit' (@('audit') + $options)
} finally {
    Pop-Location
}

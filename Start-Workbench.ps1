param([int]$Port=8876, [ValidateRange(1,32)][int]$MaxJobs=2, [switch]$NoBrowser,
      [string]$WorkspacePath, [string]$ReferenceCache, [string]$PythonPath)
$ErrorActionPreference='Stop'
$projectRoot=$PSScriptRoot
$settingsFile=Join-Path $projectRoot '.runtime/workbench-launch.json'
if (Test-Path -LiteralPath $settingsFile) {
    $settings=Get-Content -Raw -Encoding UTF8 -LiteralPath $settingsFile | ConvertFrom-Json
    if (-not $PSBoundParameters.ContainsKey('Port')) {$Port=[int]$settings.port}
    if ($Port -eq [int]$settings.port) {
        if (-not $WorkspacePath) {$WorkspacePath=$settings.home}
        if (-not $ReferenceCache) {$ReferenceCache=$settings.reference_cache}
        if (-not $PythonPath) {$PythonPath=$settings.python}
    }
}
$py=Join-Path $projectRoot '.venv\Scripts\python.exe'
if ($PythonPath) {$py=(Resolve-Path -LiteralPath $PythonPath).Path}
if (-not (Test-Path -LiteralPath $py)) {throw 'Run Setup.ps1 once to install the local scientific environment.'}
$workDir=Join-Path $projectRoot 'workspace'
if ($WorkspacePath) {$workDir=$ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($WorkspacePath)}
if ($ReferenceCache) {$ReferenceCache=$ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($ReferenceCache)}
function Quote-PathArgument([string]$Value) {
    return '"' + ($Value -replace '(\\+)$','$1$1') + '"'
}
$url="http://127.0.0.1:$Port"
$ok=$false
try {$health=Invoke-RestMethod "$url/api/health" -TimeoutSec 2; $ok=$health.product -eq 'plant-sc-workbench'} catch {}
if (-not $ok) {
    [IO.Directory]::CreateDirectory($workDir) | Out-Null
    $arguments=@('app.py','--port',"$Port",'--max-jobs',"$MaxJobs",'--home',(Quote-PathArgument $workDir))
    if ($ReferenceCache) {$arguments+=@('--reference-cache',(Quote-PathArgument $ReferenceCache))}
    $proc=Start-Process -FilePath $py -ArgumentList $arguments -WorkingDirectory $projectRoot -WindowStyle Hidden -RedirectStandardOutput (Join-Path $workDir "service-$Port.out.log") -RedirectStandardError (Join-Path $workDir "service-$Port.err.log") -PassThru
    for ($n=0; $n -lt 45; $n++) {
        Start-Sleep -Milliseconds 400
        try {$health=Invoke-RestMethod "$url/api/health" -TimeoutSec 1; $ok=$health.product -eq 'plant-sc-workbench'} catch {}
        if ($ok) {break}
        if ($proc.HasExited) {break}
    }
    if (-not $ok) {throw "Service did not start. See $workDir\service-$Port.err.log"}
}
if (($WorkspacePath -and $health.home -ne $workDir) -or
    ($ReferenceCache -and $health.reference_cache -ne $ReferenceCache) -or
    ($PythonPath -and $health.python -ne $py)) {
    throw 'This port is serving a different workspace, reference cache or Python environment. Select a free port for this configuration.'
}
if (-not $NoBrowser) {Start-Process $url}
Write-Output $url


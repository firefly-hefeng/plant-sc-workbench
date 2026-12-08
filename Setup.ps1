param(
    [switch]$VerifyOnly,
    [ValidateSet('ath-tair10-62','osa-irgsp1-62','zma-b73v4-48')]
    [string[]]$References=@('ath-tair10-62','osa-irgsp1-62'),
    [ValidateRange(1,512)][int]$Threads=4,
    [ValidateRange(1,4096)][int]$MemoryGB=16
)
$ErrorActionPreference='Stop'
if (($References -contains 'zma-b73v4-48') -and (-not $PSBoundParameters.ContainsKey('MemoryGB'))) {
    $MemoryGB=48
}
Set-Location -LiteralPath $PSScriptRoot
$pythonPath=Join-Path $PSScriptRoot '.venv/Scripts/python.exe'
if (-not (Test-Path -LiteralPath $pythonPath)) {
    if ($VerifyOnly) {throw 'No project Python environment. Run Setup.ps1 to install.'}
    py -3.11 -m venv .venv
    if ($LASTEXITCODE -ne 0) {throw 'Python 3.11 is required.'}
}
if (-not $VerifyOnly) {
    & $pythonPath -m pip install -r requirements.txt -c requirements-lock.txt
    if ($LASTEXITCODE -ne 0) {throw 'Python environment install failed.'}
}
& $pythonPath -m pip check
if ($LASTEXITCODE -ne 0) {throw 'Dependency check failed.'}
if (-not $VerifyOnly) {
    & $pythonPath -B -X utf8 -c "from backend.upstream import capabilities; c=capabilities(); raise SystemExit(int(not all(c[k]['available'] for k in ('fastqc','multiqc','emptydrops'))))"
    if ($LASTEXITCODE -ne 0) {
        & $pythonPath -B -X utf8 resources/prepare_core_wsl.py
        if ($LASTEXITCODE -ne 0) {throw 'Open read QC and droplet engine installation failed. See the WSL output above.'}
    }
    & $pythonPath -B -X utf8 resources/prepare_soupx_wsl.py
    if ($LASTEXITCODE -ne 0) {throw 'SoupX environment verification failed.'}
    & $pythonPath -B -X utf8 resources/prepare_starsolo.py --threads $Threads --memory-gb $MemoryGB
    if ($LASTEXITCODE -ne 0) {throw 'STAR and TAIR10 reference setup failed.'}
    foreach ($rid in $References) {
        if ($rid -eq 'ath-tair10-62') {continue}
        & $pythonPath -B -X utf8 resources/prepare_plant_reference.py $rid --threads $Threads --memory-gb $MemoryGB
        if ($LASTEXITCODE -ne 0) {throw "Reference setup failed for $rid."}
    }
}
& $pythonPath -B -X utf8 resources/check_environment.py --references $References
if ($LASTEXITCODE -ne 0) {throw 'Scientific tool or reference verification failed.'}


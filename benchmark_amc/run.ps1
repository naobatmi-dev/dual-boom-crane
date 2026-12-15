$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$out = Join-Path $root 'output'
New-Item -ItemType Directory -Path $out -Force | Out-Null
$matlab = (Get-Command matlab.exe).Source
$python = (Get-Command python.exe).Source
$matlabPath = $root.Replace("'", "''")
$log = Join-Path $out 'matlab.log'
$command = "addpath('$matlabPath'); run_reference"
$job = Start-Process -FilePath $matlab -ArgumentList @('-logfile', ('"' + $log + '"'), '-batch', ('"' + $command + '"')) -WindowStyle Hidden -PassThru
$job.WaitForExit()
"MATLAB exit: $($job.ExitCode)" | Set-Content -LiteralPath (Join-Path $out 'exit_codes.txt')
Get-Content -LiteralPath $log
if ($job.ExitCode -ne 0) { exit $job.ExitCode }
foreach ($script in @('run_mujoco.py','run_existing.py','report.py')) {
    & $python -B (Join-Path $root $script) 2>&1 | Tee-Object -FilePath (Join-Path $out ($script + '.log'))
    $code = $LASTEXITCODE
    "$script exit: $code" | Add-Content -LiteralPath (Join-Path $out 'exit_codes.txt')
    if ($code -ne 0) { exit $code }
}

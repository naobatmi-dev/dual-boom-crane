$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$out = Join-Path $root 'output'
New-Item -ItemType Directory -Path $out -Force | Out-Null
$python = (Get-Command python.exe).Source
$matlab = (Get-Command matlab.exe).Source
$status = Join-Path $out 'exit_codes.txt'
Set-Content -LiteralPath $status -Value 'DualCraneMRRT variable-length benchmark'
function Run-PythonStep($name, $arguments = @()) {
    & $python -B (Join-Path $root $name) @arguments
    $code = $LASTEXITCODE
    "$name exit $code" | Add-Content -LiteralPath $status
    if ($code -ne 0) { throw "$name failed with exit $code" }
}
Run-PythonStep 'variable_mujoco.py' @('--prepare')
$matlabPath = $root.Replace("'", "''")
$matlabLog = Join-Path $out 'matlab.log'
$command = "addpath('$matlabPath'); variable_reference"
$job = Start-Process -FilePath $matlab -ArgumentList @('-logfile', ('"' + $matlabLog + '"'), '-batch', ('"' + $command + '"')) -WindowStyle Hidden -PassThru
$job.WaitForExit()
"MATLAB exit $($job.ExitCode)" | Add-Content -LiteralPath $status
Get-Content -LiteralPath $matlabLog
if ($job.ExitCode -ne 0) { exit $job.ExitCode }
Run-PythonStep 'variable_mujoco.py'
Run-PythonStep 'verify_variable.py'
Run-PythonStep 'refine_slack.py'
Run-PythonStep 'make_report.py'

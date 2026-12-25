# Installs transient-hunter and runs it every 30 minutes. No admin rights needed.
# Run it from a checkout of the ACHIRD repository:
# powershell -ExecutionPolicy Bypass -File src\achird\transient_hunter\setup.ps1
$ErrorActionPreference = "Stop"
$Src  = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot "..\..\.."))   # repository root
if (-not (Test-Path (Join-Path $Src "pyproject.toml"))) { throw "Run setup.ps1 from a checkout of the ACHIRD repository" }
$Data = Join-Path $HOME "transient-hunter-data"
$Venv = Join-Path $Data "venv"
New-Item -ItemType Directory -Force $Data | Out-Null
if (-not (Test-Path "$Venv\Scripts\python.exe")) { python -m venv $Venv }
if ($LASTEXITCODE) { throw "Python 3.11 or newer is needed: https://www.python.org/downloads/" }
# The standalone transient-hunter 0.1.0 package and ACHIRD's old package install the same hunter command
& "$Venv\Scripts\python.exe" -m pip uninstall --quiet --yes transient-hunter astron-research
& "$Venv\Scripts\python.exe" -m pip install --quiet --upgrade "$Src[transient-hunter-images]"
if ($LASTEXITCODE) { throw "Package installation failed" }
$Hunter = "$Venv\Scripts\hunter.exe"
& $Hunter --home $Data init
Write-Host "`nChecking the live services (can take a few minutes)..."
& $Hunter --home $Data doctor
if ($LASTEXITCODE) { Write-Host "Some checks failed: see above. The schedule is still installed; fix config.toml and rerun this script." }
$Action   = New-ScheduledTaskAction -Execute "$Venv\Scripts\pythonw.exe" -Argument "-m achird.transient_hunter.cli --home `"$Data`" run"
$Trigger  = New-ScheduledTaskTrigger -Once -At (Get-Date).AddMinutes(1) -RepetitionInterval (New-TimeSpan -Minutes 30)
$Settings = New-ScheduledTaskSettingsSet -StartWhenAvailable -MultipleInstances IgnoreNew -ExecutionTimeLimit (New-TimeSpan -Hours 5) -AllowStartIfOnBatteries -DontStopIfGoingOnBatteries
Register-ScheduledTask -TaskName "TransientHunter" -Action $Action -Trigger $Trigger -Settings $Settings -Force | Out-Null
Write-Host "`nRunning every 30 minutes while you are logged in. Dashboard: $Data\dashboard.html"
Write-Host "Remove with: Unregister-ScheduledTask TransientHunter"

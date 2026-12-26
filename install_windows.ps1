# Installs ACHIRD with Achird Radio and Achird Transient Hunter on Windows, in the folder .venv of the repository. No administrator rights are needed.
#   powershell -ExecutionPolicy Bypass -File install_windows.ps1
# The C++ part of Achird Radio comes from a ready-made package (.whl) in toolbox\dist when there is one for your Python version. Otherwise it is compiled, which needs Microsoft's C++ compiler.
param(
    [string]$Python = "",  # full path of python.exe; found automatically when omitted
    [string]$Wheel = ""    # full path of the ready-made package; by default the newest suitable one in toolbox\dist
)
$ErrorActionPreference = "Stop"
$Root = $PSScriptRoot
$Radio = Join-Path $Root "toolbox"
$Venv = Join-Path $Root ".venv"
$Version = [regex]::Match((Get-Content -Raw (Join-Path $Root "pyproject.toml")), '(?m)^version = "([^"]+)"').Groups[1].Value

# Prints the version as cp312, or nothing if this Python is not suitable
$Test = "import sys, platform; print('cp%d%d' % sys.version_info[:2] if (3, 11) <= sys.version_info[:2] <= (3, 13) and platform.machine() == 'AMD64' and sys.maxsize > 2**32 else '')"
$Candidates = @()
if ($Python) { $Candidates += $Python }
else {
    if (Get-Command py -ErrorAction SilentlyContinue) {
        $Found = & py -0p | ForEach-Object { if ($_ -match "3\.(11|12|13).*?([A-Za-z]:\\.*python\.exe)") { [pscustomobject]@{ Minor = $Matches[1]; Path = $Matches[2] } } }
        foreach ($Minor in "12", "13", "11") { $Candidates += @($Found | Where-Object { $_.Minor -eq $Minor } | ForEach-Object { $_.Path }) }
    }
    $Candidates += @(Get-Command python -All -ErrorAction SilentlyContinue | ForEach-Object { $_.Source })
}
$Tag = ""
foreach ($Exe in $Candidates) {
    $Tag = "$(& $Exe -c $Test)".Trim()
    if ($Tag) { $Python = $Exe; break }
}
if (-not $Tag) { throw "No 64-bit Python 3.11, 3.12 or 3.13 was found. Install it with:  winget install Python.Python.3.12   Then open a new window and run this script again." }
Write-Host "Python: $Python"

if (-not $Wheel) {
    $Wheel = "$(Get-ChildItem (Join-Path $Radio 'dist') -Filter "achird_radio-$Version-$Tag-$Tag-win_amd64.whl" -ErrorAction SilentlyContinue | Sort-Object LastWriteTime | Select-Object -Last 1 -ExpandProperty FullName)"
}
if ($Wheel) { Write-Host "Ready-made package: $Wheel"; $Toolbox = $Wheel }
else {
    $Where = Join-Path ${env:ProgramFiles(x86)} "Microsoft Visual Studio\Installer\vswhere.exe"
    $Compiler = if (Test-Path $Where) { & $Where -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath } else { "" }
    if (-not $Compiler) {
        throw @"
There is no ready-made package of version $Version for this Python version in toolbox\dist, and no C++ compiler. Do one of these, then run this script again:
  1. Put the .whl file for $Tag in $Radio\dist. The README in the folder toolbox says where to get it.
  2. Install Microsoft's compiler (several GB):
     winget install Microsoft.VisualStudio.2022.BuildTools --override "--wait --passive --add Microsoft.VisualStudio.Workload.VCTools --includeRecommended"
"@
    }
    Write-Host "Compiling with $Compiler"
    $Toolbox = $Radio
}

if (-not (Test-Path "$Venv\Scripts\python.exe")) { & $Python -m venv $Venv; if ($LASTEXITCODE) { throw "The virtual environment could not be made." } }
& "$Venv\Scripts\python.exe" -m pip install --quiet --upgrade pip
Write-Host "Installing (takes some minutes)..."
& "$Venv\Scripts\python.exe" -m pip install "${Root}[all]" "${Toolbox}[all]"
if ($LASTEXITCODE) { throw "The installation failed; see the messages above. An existing .venv with another Python version must be removed first." }
& "$Venv\Scripts\achird.exe" radio doctor
if ($LASTEXITCODE) { throw "The compiled part does not load." }
& "$Venv\Scripts\achird.exe" -q doctor
if ($LASTEXITCODE) { throw "A part of ACHIRD does not work; see the report above." }
Write-Host "`nReady. Try:`n  & `"$Venv\Scripts\achird.exe`" radio workflow run lotss_catalogue -w runs\first`n  & `"$Venv\Scripts\achird.exe`" --help"

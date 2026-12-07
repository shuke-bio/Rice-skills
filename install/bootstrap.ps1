# Rice-skills bootstrap for Windows PowerShell 5.1+
# Installs a private Miniforge runtime (Python + R) and creates the rice-skills
# conda environment. No administrator rights required.
#
# Usage:
#   powershell -ExecutionPolicy Bypass -File install/bootstrap.ps1 -Check
#   powershell -ExecutionPolicy Bypass -File install/bootstrap.ps1
#   powershell -ExecutionPolicy Bypass -File install/bootstrap.ps1 -Yes
#
# The script does not run during analysis and does not permanently modify PATH.

param(
    [switch]$Check,
    [switch]$Yes,
    [switch]$UseSystem,
    [string]$Prefix = "$env:USERPROFILE\.rice-skills-runtime",
    [string]$EnvName = "rice-skills",
    [string]$InstallerUrl = ""
)

$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent $PSScriptRoot
$reportDir = Join-Path $Root "runtime"

function Find-Conda {
    $cmd = Get-Command conda -ErrorAction SilentlyContinue
    if ($cmd) { return $cmd.Source }
    $local = Join-Path $Prefix "Scripts\conda.exe"
    if (Test-Path $local) { return $local }
    $local2 = Join-Path $Prefix "bin\conda"
    if (Test-Path $local2) { return $local2 }
    return $null
}

$conda = Find-Conda
Write-Host "Rice-skills bootstrap"
Write-Host "  repo:   $Root"
Write-Host "  prefix: $Prefix"
Write-Host "  env:    $EnvName"
if ($conda) { Write-Host "  conda:  $conda" } else { Write-Host "  conda:  not found" }

function Find-Rscript {
    $cmd = Get-Command Rscript -ErrorAction SilentlyContinue
    if ($cmd) { return $cmd.Source }
    $found = Get-ChildItem "C://Program Files//R//R-*//bin//Rscript.exe" -ErrorAction SilentlyContinue | Sort-Object FullName -Descending | Select-Object -First 1
    if ($found) { return $found.FullName }
    return $null
}

if ($UseSystem) {
    $rscript = Find-Rscript
    $python = (Get-Command python -ErrorAction SilentlyContinue).Source
    if (-not $rscript -or -not $python) {
        throw "UseSystem requested, but Rscript/Python was not found. Install R >= 4.3 and Python >= 3.10, or omit -UseSystem."
    }
    Write-Host "Using existing R: $rscript"
    Write-Host "Using existing Python: $python"
    if (-not $Yes) {
        $reply = Read-Host "Install missing Python/R packages into the existing runtime? [y/N]"
        if ($reply -notmatch '^(y|yes)$') { Write-Host "Cancelled."; exit 0 }
    }
    $venv = Join-Path $Root ".rice-venv"
    & $python -m venv $venv
    if ($LASTEXITCODE -ne 0) { throw "python -m venv failed" }
    $vpy = Join-Path $venv "Scripts\python.exe"
    & $vpy -m pip install --upgrade pip
    & $vpy -m pip install -r (Join-Path $Root "requirements.txt")
    if ($LASTEXITCODE -ne 0) { throw "pip install failed" }
    & $rscript (Join-Path $Root "install\install_r_deps.R") --install
    if ($LASTEXITCODE -ne 0) { throw "R package installation failed" }
    & $vpy -c "import sys; print('Python', sys.version.split()[0])"
    & $rscript -e "cat('R', getRversion(), '\n')"
    New-Item -ItemType Directory -Force -Path $reportDir | Out-Null
    [ordered]@{ mode="system"; rscript=$rscript; python=$python; created=(Get-Date).ToString("o") } | ConvertTo-Json | Set-Content -Encoding UTF8 (Join-Path $reportDir "bootstrap_report.json")
    Write-Host "Done. Python venv: $venv"
    exit 0
}

if ($Check) {
    $r = Find-Rscript
    $p = Get-Command python -ErrorAction SilentlyContinue
    if ($r) { Write-Host "  Rscript: $r" } else { Write-Host "  Rscript: not found" }
    if ($p) { Write-Host "  python:  $($p.Source)" } else { Write-Host "  python:  not found" }
    Write-Host "Check only; nothing installed."
    exit 0
}

if (-not $conda) {
    if (-not $InstallerUrl) {
        $InstallerUrl = "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Windows-x86_64.exe"
    }
    Write-Host ""
    Write-Host "No conda found. This will download Miniforge (~100 MB) and install it"
    Write-Host "under $Prefix, then create the '$EnvName' environment (~8 GB, 20-60 min)."
    Write-Host "Installer: $InstallerUrl"
    if (-not $Yes) {
        $reply = Read-Host "Continue? [y/N]"
        if ($reply -notmatch '^(y|yes)$') { Write-Host "Cancelled."; exit 0 }
    }
    $installer = Join-Path $env:TEMP "Miniforge3-Windows-x86_64.exe"
    Write-Host "Downloading Miniforge ..."
    Invoke-WebRequest -Uri $InstallerUrl -OutFile $installer -UseBasicParsing
    Write-Host "Installing Miniforge to $Prefix ..."
    $installArgs = @("/InstallationType=JustMe", "/RegisterPython=0", "/S", "/D=$Prefix")
    $proc = Start-Process -FilePath $installer -ArgumentList $installArgs -Wait -PassThru
    if ($proc.ExitCode -ne 0) { throw "Miniforge installer failed with exit code $($proc.ExitCode)" }
    $conda = Find-Conda
    if (-not $conda) { throw "conda was not found after installation under $Prefix" }
}

$envList = & $conda env list
$exists = $envList | Select-String -Pattern ("^\s*" + [regex]::Escape($EnvName) + "\s")
if (-not $exists) {
    Write-Host "Creating conda environment '$EnvName' from environment.yml ..."
    & $conda env create -f (Join-Path $Root "environment.yml")
    if ($LASTEXITCODE -ne 0) { throw "conda env create failed" }
} else {
    Write-Host "Updating existing conda environment '$EnvName' ..."
    & $conda env update -n $EnvName -f (Join-Path $Root "environment.yml") --prune
    if ($LASTEXITCODE -ne 0) { throw "conda env update failed" }
}

Write-Host "Verifying runtime ..."
& $conda run -n $EnvName python -c "import sys; print('Python', sys.version.split()[0])"
if ($LASTEXITCODE -ne 0) { throw "Python verification failed" }
& $conda run -n $EnvName Rscript -e "cat('R', getRversion(), '\n')"
if ($LASTEXITCODE -ne 0) { throw "R verification failed" }

New-Item -ItemType Directory -Force -Path $reportDir | Out-Null
$report = [ordered]@{
    prefix  = $Prefix
    env     = $EnvName
    conda   = $conda
    created = (Get-Date).ToString("o")
}
$report | ConvertTo-Json | Set-Content -Encoding UTF8 (Join-Path $reportDir "bootstrap_report.json")

Write-Host ""
Write-Host "Done. Activate with:"
Write-Host "  & '$conda' activate $EnvName"
Write-Host "Or run scripts with:"
Write-Host "  & '$conda' run -n $EnvName python scripts/..."
Write-Host "Report: $(Join-Path $reportDir 'bootstrap_report.json')"

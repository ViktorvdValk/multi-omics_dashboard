# Starts the Skin multi-omics dashboard. Called by "Start dashboard.cmd" in the repository folder.
#
# The dashboard runs in its own Python environment per Windows user: %LOCALAPPDATA%\venvs\<repository folder>
# (the same one hermes\python.cmd uses). This script
# 1. finds Anaconda/Miniconda (Start Menu "Anaconda Prompt" shortcuts, registry, CONDA_EXE/PATH, usual folders) and
#    activates it the way the Anaconda PowerShell Prompt does, so pip has the same network settings as there;
# 2. creates the environment if it is missing or broken, from a Python 3.12 or 3.11 of Anaconda (else 3.13, else it
#    asks conda for a Python 3.12), and installs requirements-lock.txt into it (the versions of uv.lock);
#    when requirements-lock.txt changes (after git pull) it installs again;
# 3. starts "streamlit run app.py" and opens the browser.
# Optional user environment variable MULTIOMICS_PYTHON: the Python (python.exe, or its environment folder) to build
# the environment from. To rebuild from scratch, delete the environment folder that is printed.
# Windows PowerShell 5.1 compatible; ASCII only.

$ErrorActionPreference = "Continue"
$Repo = Split-Path -Parent $PSScriptRoot
Set-Location -LiteralPath $Repo
try { $Host.UI.RawUI.WindowTitle = "Skin multi-omics dashboard" } catch { }

$RepoName = Split-Path -Leaf $Repo
$VenvRoot = Join-Path $env:LOCALAPPDATA "venvs"
$Venv     = Join-Path $VenvRoot $RepoName
$VenvPy   = Join-Path $Venv "Scripts\python.exe"
$Marker   = Join-Path $Venv "dashboard-installed.txt"
$LockFile = Join-Path $Repo "requirements-lock.txt"
$ReqFile  = Join-Path $Repo "requirements.txt"
$Packages = "streamlit plotly pandas numpy scipy openpyxl"

function Stop-WithMessage([string[]]$Lines) {
    Write-Host ""
    foreach ($l in $Lines) { Write-Host $l -ForegroundColor Yellow }
    Write-Host ""
    Read-Host "Press Enter to close this window" | Out-Null
    exit 2   # 2 = message shown and read; "Start dashboard.cmd" pauses only on other errors
}

function Write-Step([string]$Text) { Write-Host ""; Write-Host "== $Text" -ForegroundColor Cyan }

function Get-FullPath([string]$Path) {
    if (-not $Path) { return $null }
    $p = $Path.Trim().Trim("'").Trim('"').TrimEnd("\")
    if (-not $p) { return $null }
    try { return [IO.Path]::GetFullPath($p) } catch { return $null }
}

function Invoke-Quiet([string]$Exe, [string[]]$Arguments) {
    # runs a program, returns its last output line ($null when it fails)
    if (-not $Exe -or -not (Test-Path -LiteralPath $Exe)) { return $null }
    $out = & $Exe @Arguments 2>$null | Select-Object -Last 1
    if ($LASTEXITCODE -ne 0) { return $null }
    return [string]$out
}

# ------------------------------------------------------------------ 1. Anaconda / Miniconda
$Roots = New-Object System.Collections.ArrayList
function Add-Root([string]$Path) {
    $p = Get-FullPath $Path
    if (-not $p) { return }
    $isRoot = (Test-Path -LiteralPath (Join-Path $p "condabin")) -or (Test-Path -LiteralPath (Join-Path $p "Scripts\conda.exe"))
    if ($isRoot -and -not ($Roots | Where-Object { $_ -ieq $p })) { [void]$Roots.Add($p) }
}
try {
    $shell = New-Object -ComObject WScript.Shell
    $menus = @("$env:APPDATA\Microsoft\Windows\Start Menu\Programs", "$env:ProgramData\Microsoft\Windows\Start Menu\Programs") |
        Where-Object { $_ -and (Test-Path -LiteralPath $_) }
    Get-ChildItem -LiteralPath $menus -Recurse -Filter *.lnk -ErrorAction SilentlyContinue |
        Where-Object { $_.Name -match "Anaconda|Miniconda|Miniforge|conda" } | ForEach-Object {
            $a = [string]$shell.CreateShortcut($_.FullName).Arguments
            if ($a -match "([A-Za-z]:\\[^'`"]*?|\\\\[^'`"]*?)\\shell\\condabin\\conda-hook\.ps1") { Add-Root $matches[1] }
            if ($a -match "([A-Za-z]:\\[^'`"]*?|\\\\[^'`"]*?)\\Scripts\\activate\.bat") { Add-Root $matches[1] }
        }
} catch { }
foreach ($hive in @("HKCU:\Software\Python\ContinuumAnalytics", "HKLM:\Software\Python\ContinuumAnalytics",
                    "HKLM:\Software\WOW6432Node\Python\ContinuumAnalytics")) {
    Get-ChildItem -Path $hive -ErrorAction SilentlyContinue | ForEach-Object {
        $ip = Get-ItemProperty -Path (Join-Path $_.PSPath "InstallPath") -ErrorAction SilentlyContinue
        if ($ip) { Add-Root $ip.'(default)' }
    }
}
if ($env:CONDA_EXE) { Add-Root (Split-Path (Split-Path $env:CONDA_EXE -Parent) -Parent) }
Get-Command conda, conda.exe, conda.bat -ErrorAction SilentlyContinue | ForEach-Object {
    if ($_.Source) { Add-Root (Split-Path (Split-Path $_.Source -Parent) -Parent) }
}
foreach ($base in @($env:LOCALAPPDATA, $env:USERPROFILE, $env:ProgramData, $env:ProgramFiles, "C:\", "D:\")) {
    if (-not $base) { continue }
    foreach ($name in @("anaconda3", "miniconda3", "miniforge3")) { Add-Root (Join-Path $base $name) }
}
$CondaRoot = $null
if ($Roots.Count -gt 0) { $CondaRoot = $Roots[0] }

# Activate conda base like the Anaconda PowerShell Prompt: PATH (DLL folders, also needed by a venv made from
# Anaconda's Python), certificates, proxies and other variables the activation scripts set.
function Enable-Conda([string]$Root) {
    $hook = Join-Path $Root "shell\condabin\conda-hook.ps1"
    $ok = $false
    if (Test-Path -LiteralPath $hook) {
        try { . $hook; conda activate $Root; $ok = ($env:CONDA_PREFIX -ieq $Root) } catch { $ok = $false }
    }
    if (-not $ok) {
        $env:PATH = (@($Root, "$Root\Library\mingw-w64\bin", "$Root\Library\usr\bin", "$Root\Library\bin", "$Root\Scripts", "$Root\bin") -join ";") + ";" + $env:PATH
        $env:CONDA_PREFIX = $Root
    }
}
if ($CondaRoot) { Enable-Conda $CondaRoot }

# ------------------------------------------------------------------ 2. the dashboard's environment
function Get-PyVersion([string]$Py) {
    $v = Invoke-Quiet $Py @("-c", "import sys; print('%d.%d' % sys.version_info[:2])")
    if ($v -match "^\d+\.\d+$") { return [version]$v }
    return $null
}

function Find-BasePython {
    # a Python 3.11-3.13 to build the environment from; 3.12 and 3.11 first (the versions uv.lock was made for)
    $cands = New-Object System.Collections.ArrayList
    if ($env:MULTIOMICS_PYTHON) {
        $p = Get-FullPath $env:MULTIOMICS_PYTHON
        if ($p -and (Test-Path -LiteralPath (Join-Path $p "python.exe"))) { $p = Join-Path $p "python.exe" }
        $v = Get-PyVersion $p
        if (-not $v) { Stop-WithMessage @("MULTIOMICS_PYTHON points to '$($env:MULTIOMICS_PYTHON)', which is not a working python.exe.") }
        return [pscustomobject]@{ Path = $p; Version = $v }
    }
    $places = New-Object System.Collections.ArrayList
    foreach ($r in $Roots) {
        [void]$places.Add($r)
        Get-ChildItem -LiteralPath (Join-Path $r "envs") -Directory -ErrorAction SilentlyContinue | ForEach-Object { [void]$places.Add($_.FullName) }
    }
    $userConda = Join-Path $env:USERPROFILE ".conda"
    Get-ChildItem -LiteralPath (Join-Path $userConda "envs") -Directory -ErrorAction SilentlyContinue | ForEach-Object { [void]$places.Add($_.FullName) }
    $listed = Join-Path $userConda "environments.txt"
    if (Test-Path -LiteralPath $listed) { Get-Content -LiteralPath $listed -ErrorAction SilentlyContinue | ForEach-Object { [void]$places.Add($_) } }
    [void]$places.Add((Join-Path $VenvRoot "python3.12"))      # made by this script with conda, see below
    foreach ($pl in $places) {
        $p = Get-FullPath $pl
        if (-not $p) { continue }
        $py = Join-Path $p "python.exe"
        if (-not (Test-Path -LiteralPath $py) -or ($cands | Where-Object { $_.Path -ieq $py })) { continue }
        $v = Get-PyVersion $py
        if ($v) { [void]$cands.Add([pscustomobject]@{ Path = $py; Version = $v }) }
    }
    foreach ($want in @("3.12", "3.11")) {
        $hit = $cands | Where-Object { $_.Version -eq [version]$want } | Select-Object -First 1
        if ($hit) { return $hit }
    }
    # none: let conda make a Python 3.12 just for this (it has the same network access as the Anaconda prompt)
    if ($CondaRoot) {
        $target = Join-Path $VenvRoot "python3.12"
        Write-Step "No Python 3.12 or 3.11 found; installing Python 3.12 with conda in $target"
        $condaExe = Join-Path $CondaRoot "Scripts\conda.exe"
        if (-not (Test-Path -LiteralPath $condaExe)) { $condaExe = Join-Path $CondaRoot "condabin\conda.bat" }
        & $condaExe create -y -p $target python=3.12 pip | Out-Host
        $v = Get-PyVersion (Join-Path $target "python.exe")
        if ($v) { return [pscustomobject]@{ Path = (Join-Path $target "python.exe"); Version = $v } }
    }
    $hit = $cands | Where-Object { $_.Version -eq [version]"3.13" } | Select-Object -First 1
    if ($hit) { return $hit }
    $found = ($cands | ForEach-Object { "  $($_.Path)  (Python $($_.Version))" })
    Stop-WithMessage (@("No Python 3.11, 3.12 or 3.13 was found to build the dashboard's environment from.") + $found + @(
        "In the Anaconda PowerShell Prompt run:   conda create -y -p `"$VenvRoot\python3.12`" python=3.12",
        "and start the dashboard again."))
}

function Copy-PipSettings([string]$Py) {
    # pip settings of the Anaconda Python (index/mirror, proxy, certificates in its pip.ini) are not seen by the
    # new environment's pip; hand them over as PIP_* variables
    $lines = & $Py -m pip config list 2>$null
    foreach ($l in $lines) {
        if ($l -match "^[A-Za-z0-9_-]+\.([A-Za-z0-9_-]+)='(.*)'$") {
            $name = "PIP_" + ($matches[1].ToUpper() -replace "-", "_")
            if (-not (Test-Path "env:$name")) { Set-Item -Path "env:$name" -Value $matches[2] }
        }
    }
}

function Add-PrefixPath([string]$Prefix) {
    # a venv made from a conda Python needs that Python's DLL folders (OpenSSL, ...) in front of PATH
    if (-not $Prefix) { return }
    $env:PATH = (@($Prefix, "$Prefix\Library\mingw-w64\bin", "$Prefix\Library\usr\bin", "$Prefix\Library\bin", "$Prefix\Scripts") -join ";") + ";" + $env:PATH
}

$cfg = Join-Path $Venv "pyvenv.cfg"
if (Test-Path -LiteralPath $cfg) {
    $homeLine = Get-Content -LiteralPath $cfg -ErrorAction SilentlyContinue | Where-Object { $_ -match "^\s*home\s*=\s*(.+?)\s*$" } | Select-Object -First 1
    if ($homeLine -match "^\s*home\s*=\s*(.+?)\s*$") { Add-PrefixPath $matches[1] }
}

$lockHash = (Get-FileHash -LiteralPath $LockFile -Algorithm SHA256).Hash
$venvOk = $false
if (Test-Path -LiteralPath $VenvPy) { $venvOk = [bool](Get-PyVersion $VenvPy) }

if (-not $venvOk) {
    $base = Find-BasePython
    Write-Step "First start: building the dashboard's Python environment (a few minutes, only once)"
    Write-Host "Python $($base.Version): $($base.Path)"
    Write-Host "Environment: $Venv"
    if (Test-Path -LiteralPath (Join-Path $Venv "pyvenv.cfg")) {
        Remove-Item -LiteralPath $Venv -Recurse -Force -ErrorAction SilentlyContinue
    } elseif (Test-Path -LiteralPath $Venv) {
        Stop-WithMessage @("$Venv exists but is not a Python environment; move or delete it and start again.")
    }
    $basePy = [string]$base.Path
    Add-PrefixPath (Split-Path -Parent $basePy)
    New-Item -ItemType Directory -Path $VenvRoot -Force | Out-Null
    & $basePy -m venv $Venv
    if (-not (Get-PyVersion $VenvPy)) {
        Stop-WithMessage @("Creating the environment with $($base.Path) failed; the messages above say why.")
    }
    Copy-PipSettings $base.Path
} elseif ($CondaRoot) {
    Copy-PipSettings (Join-Path $CondaRoot "python.exe")
}

$installed = $null
if (Test-Path -LiteralPath $Marker) { $installed = (Get-Content -LiteralPath $Marker -TotalCount 1) }
if ($installed -ne $lockHash) {
    Write-Step "Installing the packages of requirements-lock.txt"
    & $VenvPy -m pip install --disable-pip-version-check -r $LockFile
    if ($LASTEXITCODE -ne 0) {
        Write-Host ""
        Write-Host "The exact versions could not be installed; trying the minimum versions of requirements.txt." -ForegroundColor Yellow
        & $VenvPy -m pip install --disable-pip-version-check -r $ReqFile
        if ($LASTEXITCODE -ne 0) {
            Stop-WithMessage @("Installing the packages failed; the messages above say why.",
                               "If pip cannot reach the internet here: check that pip works in the Anaconda PowerShell Prompt,",
                               "then start the dashboard again (what is already installed is kept).")
        }
        Write-Host "Installed from requirements.txt (versions may differ from the tested ones)." -ForegroundColor Yellow
    }
    Set-Content -LiteralPath $Marker -Value $lockHash -Encoding ASCII
}

$missing = Invoke-Quiet $VenvPy @("-c", "import importlib.util as u; print(' '.join(m for m in '$Packages'.split() if u.find_spec(m) is None))")
if ($missing) {
    Remove-Item -LiteralPath $Marker -Force -ErrorAction SilentlyContinue   # try the installation again next time
    Stop-WithMessage @("Packages are missing in $Venv : $missing", "Start the dashboard again to retry the installation.")
}

# ------------------------------------------------------------------ 3. start
# Streamlit asks for an e-mail address the very first time it runs; answer it once.
$st = Join-Path $env:USERPROFILE ".streamlit"
if (-not (Test-Path -LiteralPath $st)) { New-Item -ItemType Directory -Path $st -Force | Out-Null }
$cred = Join-Path $st "credentials.toml"
if (-not (Test-Path -LiteralPath $cred)) { Set-Content -LiteralPath $cred -Value "[general]`r`nemail = `"`"" -Encoding ASCII }

Write-Host ""
Write-Host "  Starting the dashboard. It opens in your browser in a few seconds." -ForegroundColor Green
Write-Host "  Keep this window open while you use it; close this window to stop it." -ForegroundColor Green
Write-Host ""
& $VenvPy -m streamlit run app.py --server.headless false --browser.gatherUsageStats false
if ($LASTEXITCODE -ne 0) { Stop-WithMessage @("The dashboard stopped with an error; the messages above say why.") }
exit 0

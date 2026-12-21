# Starts the Skin multi-omics dashboard. Called by "Start dashboard.cmd" in the repository folder.
#
# 1. Finds every Anaconda/Miniconda install: the Start Menu "Anaconda Prompt" shortcuts (the same place the
#    Anaconda PowerShell Prompt starts from), the registry, CONDA_EXE / PATH and the usual folders.
# 2. Lists their environments, including the ones in %USERPROFILE%\.conda\envs (where conda puts environments
#    when Anaconda is installed for all users) and every environment in %USERPROFILE%\.conda\environments.txt.
# 3. Asks each environment's own Python which Streamlit it has (without importing it) and takes the newest
#    (>= 1.40), or the environment named in the user variable MULTIOMICS_CONDA_ENV (a name or a full path).
#    No Anaconda environment with Streamlit: the project environment of hermes\install-hermes.cmd.
# 4. Activates it like the Anaconda prompt does and runs "streamlit run app.py".
# Windows PowerShell 5.1 compatible; ASCII only.

$ErrorActionPreference = "Continue"
$Repo = Split-Path -Parent $PSScriptRoot
Set-Location -LiteralPath $Repo
try { $Host.UI.RawUI.WindowTitle = "Skin multi-omics dashboard" } catch { }
$MinStreamlit = [version]"1.40"
$Packages = @("streamlit", "plotly", "pandas", "numpy", "scipy", "openpyxl")

function Stop-WithMessage([string[]]$Lines) {
    Write-Host ""
    foreach ($l in $Lines) { Write-Host $l -ForegroundColor Yellow }
    Write-Host ""
    Read-Host "Press Enter to close this window" | Out-Null
    exit 2   # 2 = message shown and read; "Start dashboard.cmd" pauses only on other errors
}

function Get-FullPath([string]$Path) {
    if (-not $Path) { return $null }
    $p = $Path.Trim().Trim("'").Trim('"').TrimEnd("\")
    if (-not $p) { return $null }
    try { return [IO.Path]::GetFullPath($p) } catch { return $null }
}

# ------------------------------------------------------------------ 1. conda installs
$Roots = New-Object System.Collections.ArrayList
function Add-Root([string]$Path) {
    $p = Get-FullPath $Path
    if (-not $p) { return }
    $isRoot = (Test-Path -LiteralPath (Join-Path $p "condabin")) -or (Test-Path -LiteralPath (Join-Path $p "Scripts\conda.exe"))
    if ($isRoot -and -not ($Roots | Where-Object { $_ -ieq $p })) { [void]$Roots.Add($p) }
}

# Start Menu shortcuts: "Anaconda Powershell Prompt" runs '<root>\shell\condabin\conda-hook.ps1',
# "Anaconda Prompt" runs '<root>\Scripts\activate.bat'.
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

# Registry (written by the Anaconda/Miniconda installers)
foreach ($hive in @("HKCU:\Software\Python\ContinuumAnalytics", "HKLM:\Software\Python\ContinuumAnalytics",
                    "HKLM:\Software\WOW6432Node\Python\ContinuumAnalytics")) {
    Get-ChildItem -Path $hive -ErrorAction SilentlyContinue | ForEach-Object {
        $ip = Get-ItemProperty -Path (Join-Path $_.PSPath "InstallPath") -ErrorAction SilentlyContinue
        if ($ip) { Add-Root $ip.'(default)' }
    }
}

# CONDA_EXE and conda on PATH (<root>\Scripts\conda.exe or <root>\condabin\conda.bat)
if ($env:CONDA_EXE) { Add-Root (Split-Path (Split-Path $env:CONDA_EXE -Parent) -Parent) }
Get-Command conda, conda.exe, conda.bat -ErrorAction SilentlyContinue | ForEach-Object {
    if ($_.Source) { Add-Root (Split-Path (Split-Path $_.Source -Parent) -Parent) }
}

# Usual folders
foreach ($base in @($env:LOCALAPPDATA, $env:USERPROFILE, $env:ProgramData, $env:ProgramFiles, "C:\", "D:\")) {
    if (-not $base) { continue }
    foreach ($name in @("anaconda3", "Anaconda3", "miniconda3", "Miniconda3", "miniforge3", "Miniforge3")) {
        Add-Root (Join-Path $base $name)
    }
}

# ------------------------------------------------------------------ 2. environments
$Envs = New-Object System.Collections.ArrayList
function Add-Env([string]$Path, [string]$Root) {
    $p = Get-FullPath $Path
    if (-not $p -or -not (Test-Path -LiteralPath (Join-Path $p "python.exe"))) { return }
    if ($Envs | Where-Object { $_.Path -ieq $p }) { return }
    [void]$Envs.Add([pscustomobject]@{ Path = $p; Root = $Root; Kind = "conda"; Version = $null })
}
foreach ($r in $Roots) {
    Add-Env $r $r
    Get-ChildItem -LiteralPath (Join-Path $r "envs") -Directory -ErrorAction SilentlyContinue | ForEach-Object { Add-Env $_.FullName $r }
}
$userConda = Join-Path $env:USERPROFILE ".conda"
$listed = Join-Path $userConda "environments.txt"
if (Test-Path -LiteralPath $listed) { Get-Content -LiteralPath $listed -ErrorAction SilentlyContinue | ForEach-Object { Add-Env $_ $null } }
Get-ChildItem -LiteralPath (Join-Path $userConda "envs") -Directory -ErrorAction SilentlyContinue | ForEach-Object { Add-Env $_.FullName $null }

$RepoName = Split-Path -Leaf $Repo
$venv = Join-Path $env:LOCALAPPDATA "venvs\$RepoName"
if (Test-Path -LiteralPath (Join-Path $venv "Scripts\python.exe")) {
    [void]$Envs.Add([pscustomobject]@{ Path = $venv; Root = $null; Kind = "venv"; Version = $null })
}

function Get-EnvPython($e) {
    if ($e.Kind -eq "venv") { return Join-Path $e.Path "Scripts\python.exe" }
    return Join-Path $e.Path "python.exe"
}

# Streamlit version per environment; find_spec/metadata do not import pandas, so no DLL trouble before activation
$probe = "import importlib.util as u, importlib.metadata as m; print(m.version('streamlit') if u.find_spec('streamlit') else '')"
foreach ($e in $Envs) {
    $out = & (Get-EnvPython $e) -c $probe 2>$null | Select-Object -Last 1
    if ($out -match "^(\d+(\.\d+)+)") { $e.Version = [version]$matches[1] }
}

# ------------------------------------------------------------------ 3. choose
$chosen = $null
$wanted = $env:MULTIOMICS_CONDA_ENV
if ($wanted) {
    $wp = Get-FullPath $wanted
    $chosen = $Envs | Where-Object { $_.Path -ieq $wp } | Select-Object -First 1
    if (-not $chosen -and $wanted -ieq "base") { $chosen = $Envs | Where-Object { $_.Root -and $_.Path -ieq $_.Root } | Select-Object -First 1 }
    if (-not $chosen) { $chosen = $Envs | Where-Object { (Split-Path -Leaf $_.Path) -ieq $wanted } | Select-Object -First 1 }
    if (-not $chosen -and $wp -and (Test-Path -LiteralPath (Join-Path $wp "python.exe"))) {
        Add-Env $wp $null; $chosen = $Envs | Where-Object { $_.Path -ieq $wp } | Select-Object -First 1
        $out = & (Get-EnvPython $chosen) -c $probe 2>$null | Select-Object -Last 1
        if ($out -match "^(\d+(\.\d+)+)") { $chosen.Version = [version]$matches[1] }
    }
    if (-not $chosen) {
        Stop-WithMessage @("The environment '$wanted' (from MULTIOMICS_CONDA_ENV) was not found.",
                           "Give its name or its full folder path, or remove that variable.")
    }
} else {
    # newest Streamlit; Anaconda before the project environment, a named environment before base
    $chosen = $Envs | Where-Object { $_.Version -and $_.Version -ge $MinStreamlit } |
        Sort-Object @{ Expression = { $_.Kind -eq "conda" }; Descending = $true },
                    @{ Expression = { $_.Version }; Descending = $true },
                    @{ Expression = { -not ($_.Root -and $_.Path -ieq $_.Root) }; Descending = $true } |
        Select-Object -First 1
}

if (-not $chosen -or -not $chosen.Version) {
    Write-Host ""
    Write-Host "No Python with Streamlit $MinStreamlit or newer was found. What was checked:" -ForegroundColor Yellow
    if ($Roots.Count -eq 0) { Write-Host "  Anaconda/Miniconda: none found" } else { foreach ($r in $Roots) { Write-Host "  Anaconda/Miniconda: $r" } }
    foreach ($e in $Envs) {
        $v = "no Streamlit"; if ($e.Version) { $v = "Streamlit $($e.Version)" }
        Write-Host ("  {0,-6} {1}  ->  {2}" -f $e.Kind, $e.Path, $v)
    }
    Stop-WithMessage @(
        "To fix it, open the Anaconda PowerShell Prompt in which the dashboard works, activate your environment",
        "(conda activate <name>) and run:   python -c `"import sys; print(sys.prefix)`"",
        "Then set a user environment variable MULTIOMICS_CONDA_ENV to the folder it prints",
        "(Windows search: 'Edit environment variables for your account') and start the dashboard again.",
        "If Streamlit is missing or too old there:   conda install -c conda-forge `"streamlit>=1.40`" plotly openpyxl")
}

# ------------------------------------------------------------------ 4. activate and start
$py = Get-EnvPython $chosen
Write-Host "Using $($chosen.Kind) environment $($chosen.Path) (Streamlit $($chosen.Version))"
if ($chosen.Kind -eq "conda") {
    # what 'conda activate' puts in front of PATH on Windows; enough for numpy/pandas/pyarrow DLLs
    $p = $chosen.Path
    $env:PATH = (@($p, "$p\Library\mingw-w64\bin", "$p\Library\usr\bin", "$p\Library\bin", "$p\Scripts", "$p\bin") -join ";") + ";" + $env:PATH
    $env:CONDA_PREFIX = $p
    $env:CONDA_DEFAULT_ENV = Split-Path -Leaf $p
}

$pkgList = $Packages -join " "
$missingProbe = "import importlib.util as u; print(' '.join(m for m in '$pkgList'.split() if u.find_spec(m) is None))"
$missing = (& $py -c $missingProbe 2>$null | Select-Object -Last 1)
if ($missing) {
    Stop-WithMessage @("Packages the dashboard needs are missing in $($chosen.Path): $missing",
                       "Install them in the Anaconda PowerShell Prompt (after conda activate):   conda install -c conda-forge $missing")
}
if ($chosen.Version -lt $MinStreamlit) {
    Stop-WithMessage @("Streamlit $($chosen.Version) in $($chosen.Path) is too old (needs $MinStreamlit or newer).",
                       "Update it in the Anaconda PowerShell Prompt:   conda install -c conda-forge `"streamlit>=1.40`"")
}

# Streamlit asks for an e-mail address the very first time it runs; answer it once.
$st = Join-Path $env:USERPROFILE ".streamlit"
if (-not (Test-Path -LiteralPath $st)) { New-Item -ItemType Directory -Path $st -Force | Out-Null }
$cred = Join-Path $st "credentials.toml"
if (-not (Test-Path -LiteralPath $cred)) { Set-Content -LiteralPath $cred -Value "[general]`r`nemail = `"`"" -Encoding ASCII }

Write-Host ""
Write-Host "  Starting the dashboard. It opens in your browser in a few seconds." -ForegroundColor Green
Write-Host "  Keep this window open while you use it; close this window to stop it." -ForegroundColor Green
Write-Host ""
& $py -m streamlit run app.py --server.headless false --browser.gatherUsageStats false
if ($LASTEXITCODE -ne 0) { Stop-WithMessage @("The dashboard stopped with an error; the messages above say why.") }
exit 0

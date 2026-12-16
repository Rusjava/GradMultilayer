# Build the GradMultilayer Windows installer.
#
# Steps:
#   1. Build the standalone executable with PyInstaller.
#   2. Compile the installer with Inno Setup 6.
#
# Usage (from the project root, i.e. C:\Fortran\GradMultilayer):
#   powershell -ExecutionPolicy Bypass -File packaging\build_installer.ps1

$ErrorActionPreference = "Stop"
$ProjectRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path

$Python = Join-Path $ProjectRoot ".venv\Scripts\python.exe"
if (-not (Test-Path $Python)) {
    throw "Virtual environment not found at $Python. Create it first: python -m venv .venv"
}

# --- 1. PyInstaller -------------------------------------------------------
Write-Host "Installing PyInstaller..." -ForegroundColor Cyan
& $Python -m pip install --disable-pip-version-check -q pyinstaller
if ($LASTEXITCODE -ne 0) { throw "pip install pyinstaller failed" }

Write-Host "Building GradMultilayer.exe with PyInstaller..." -ForegroundColor Cyan
Push-Location $ProjectRoot
try {
    & $Python -m PyInstaller --noconfirm --clean packaging\gradmultilayer.spec
    if ($LASTEXITCODE -ne 0) { throw "PyInstaller build failed" }
}
finally {
    Pop-Location
}

$Exe = Join-Path $ProjectRoot "dist\GradMultilayer.exe"
if (-not (Test-Path $Exe)) { throw "PyInstaller output not found: $Exe" }
Write-Host "Built $Exe" -ForegroundColor Green

# --- 2. Inno Setup --------------------------------------------------------
$Iscc = $null
$SearchPaths = @(
    "${env:ProgramFiles(x86)}\Inno Setup 6\ISCC.exe",
    "$env:ProgramFiles\Inno Setup 6\ISCC.exe",
    "${env:LOCALAPPDATA}\Programs\Inno Setup 6\ISCC.exe"
)
foreach ($p in $SearchPaths) {
    if (Test-Path $p) { $Iscc = $p; break }
}
if (-not $Iscc) {
    Write-Warning "Inno Setup (ISCC.exe) was not found. Install it from https://jrsoftware.org/isinfo.php and re-run, or compile packaging\installer.iss manually."
    Write-Host "The standalone executable is ready at $Exe" -ForegroundColor Green
    exit 0
}

Write-Host "Compiling installer with Inno Setup ($Iscc)..." -ForegroundColor Cyan
& $Iscc (Join-Path $ProjectRoot "packaging\installer.iss")
if ($LASTEXITCODE -ne 0) { throw "Inno Setup compile failed" }

$Setup = Join-Path $ProjectRoot "packaging\output\GradMultilayer-1.0.3-setup.exe"
Write-Host "Installer created: $Setup" -ForegroundColor Green

# Graded Multilayer Reflectivity (Python + Qt6)

A Python 3.15 + Qt6 (PySide6) desktop application that reimplements the X-ray
reflectivity theory of graded-period multilayer mirrors from the Fortran suite
in `C:\Fortran` and the paper

> R. M. Feshchenko, *Theory of Reflective X-ray Multilayer Structures with
> Graded Period and Its Applications*, J. Russ. Laser Res. **43**, 148 (2022)
> (`C:\Fortran\JRLR_Feshchenko2022.pdf`).

All programs are reimplemented **except `CALC.FOR`**.

## Features

- Three graded inverse-period models `q(z)`:
  - **tanh** — `q0·tanh(pz+ρ)`, closed-form Gauss hypergeometric ₂F₁ solution
    (`hypergeom.f90`).
  - **linear** — `q0·(pz+ρ)`, closed-form confluent-hypergeometric solution
    (paper Eq. 16, with the corrected `ν = ik²√(μ²−4B²)/(4pq₀)`).
  - **cuberoot** — `q0·(pz+ρ)^(1/3)`, closed-form parabolic-cylinder (Weber)
    solution (paper Eqs. 17–21, with the spurious `e^(iy²/4)` of Eq. 18
    corrected).
- Comparison overlays: **WKB** approximation (`wkbrefl.f90`, all models), the
  first-order **perturbation** (`purtref.FOR`, all models), and the exact
  recursive **matrix method** (`reflect.FOR`, `DREFLEC1/2/3.FOR`).
- Material pairs Cr/C, Co/C, Ni/C, Mo/Si, W/Si, W/B4C (and custom elements),
  with optical constants from the Chantler tables via `xraydb`.
- Reflectivity `R(λ)` plots, integrated reflectivity, and export to
  PNG/SVG/PDF (image) and CSV/text (data).
- **Inverse problem** (design) tab: solve the paper's Eqs. 46/47 for the
  inverse-period function `q(z)` from a target reflectivity (flat, triangle,
  double-hump or semicircle shape), convert to layer thicknesses, and
  forward-verify against the matrix method.
- Built-in help dialog.

## Layout

```
run.py                 entry point
xrayml/                core engine (NumPy/SciPy, no Qt)
  optical.py           optical constants via xraydb
  qmodels.py           q(z) profiles + layer thicknesses
  analytic.py          tanh/linear/cubic closed-form reflectivity
  coupled.py           direct coupled-wave (Riccati) solution (reference)
  perturbation.py      first-order perturbation (purtref.FOR)
  inverse.py           inverse problem (REVERS*.FOR): q(z) design + Eq. 43
  wkb.py               WKB reflectivity
  matrix.py            recursive Fresnel matrix method
  integrals.py         integrated reflectivity
  engine.py            orchestration
gui/                   PySide6 UI
packaging/             Windows installer (PyInstaller spec + Inno Setup)
tests/                 pytest unit tests
DESIGN.md              design document
```

## Setup

Requires Python 3.10+ (developed for 3.15).

```
cd C:\Fortran\GradMultilayer
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```

## Run

```
python run.py
```

Open the folder in PyCharm to use its interpreter/run-configuration tooling
(the `.idea/` directory is git-ignored and generated automatically).

## Tests

```
pytest
```

## Windows installer (Windows 10/11)

The app is packaged as a Windows installer with
[PyInstaller](https://pyinstaller.org) + [Inno Setup](https://jrsoftware.org/isinfo.php).
The installer prompts for the **installation directory** and offers an optional
**desktop shortcut**.

Prerequisites: install [Inno Setup 6](https://jrsoftware.org/isinfo.php) once,
then run:

```
powershell -ExecutionPolicy Bypass -File packaging\build_installer.ps1
```

This builds `dist\GradMultilayer.exe` and the installer
`packaging\output\GradMultilayer-1.0.0-setup.exe`. See `packaging\installer.iss`
for the installer options.

## License

GPL-3.0-or-later. See [LICENSE](LICENSE).

## Notes / conventions

- The engine works entirely in **nm** and **nm⁻¹** (matching the paper),
  so the Fortran code's internal `×1e8` cm/Å conversions are not needed.
- `xraydb` returns `n = 1 − δ − iβ`; the reflectivity formulas were derived
  for `n = 1 − δ + iβ`, so `optical.py` flips the sign of β (Im ε > 0).
- **Models:** the **tanh** model is the closed-form Gauss-hypergeometric
  solution (matches `hypergeom.f90` and the paper's Figs. 1–2). The **linear**
  model is the paper's Eq. (16) closed form with the corrected parameter
  `ν = ik²√(μ²−4B²)/(4pq₀)` and the auxiliary function
  `U₁(a,c,y) = −eʸ U(c−a,c,−y)` (the PDF misprints the radical in `ν`). The
  **cuberoot** model is the paper's Eqs. 17–21 closed form with the
  substitution error corrected: the spurious `e^(iy²/4)` in Eq. 18 is dropped,
  so `b = U(y)` obeys the parabolic-cylinder (Weber) equation
  `U″ + (y²/4 − a)U = 0`, `a = i/2 + 3k⁴B²/(2pq₀³)`, with solution
  `D_ν(y e^(iπ/4))`, `ν = ia − 1/2`. The linear and cubic-root closed forms
  assume `ρ = 1` (the offset is absorbed into `q₀` and `p`), so the engine
  fixes `ρ = 1` and the GUI disables the field for those models. All three
  agree with the exact recursive (matrix) method to within a few percent.
- **WKB:** the semiclassical reflectivity (Eq. 36) is evaluated with two
  corrections to the paper/Fortran: the resonant amplitude factor is
  `√(1 − e^(−2α))` (the square root of the barrier reflection probability), not
  `1 − e^(−2α)`, and the action `α` is the exact `∫√(−f₀) dz` rather than
  Eq. (40)'s doubled estimate `πk²B²(dz/dq)/Re(μ)` (which is 2× the exact
  integral). Together these bring the WKB peaks to within ~0.8–1.5× of the
  exact solution.
- `CONV.FOR` (arbitrary q(z) table) is deferred; see DESIGN.md §12.

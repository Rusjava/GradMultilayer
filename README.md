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
  - **tanh** — `q0·tanh(pz+ρ)`, exact solution via the Gauss hypergeometric
    function ₂F₁ (`hypergeom.f90`).
  - **linear** — `q0·(pz+ρ)`, confluent hypergeometric `U`.
  - **cuberoot** — `q0·(pz+ρ)^(1/3)`, parabolic-cylinder / `U`.
- Comparison overlays: **WKB** approximation (`wkbrefl.f90`) and the exact
  recursive **matrix method** (`reflect.FOR`, `DREFLEC1/2/3.FOR`).
- Material pairs Cr/C, Co/C, Ni/C, Mo/Si, W/Si, W/B4C (and custom elements),
  with optical constants from the Chantler tables via `xraydb`.
- Reflectivity `R(λ)` plots, integrated reflectivity, and export to
  PNG/SVG/PDF (image) and CSV/text (data).
- Built-in help dialog.

## Layout

```
run.py                 entry point
xrayml/                core engine (NumPy/SciPy, no Qt)
  optical.py           optical constants via xraydb
  qmodels.py           q(z) profiles + layer thicknesses
  analytic.py          exact reflectivity (tanh/linear/cuberoot)
  wkb.py               WKB reflectivity
  matrix.py            recursive Fresnel matrix method
  integrals.py         integrated reflectivity
  engine.py            orchestration
gui/                   PySide6 UI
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

## Notes / conventions

- The engine works entirely in **nm** and **nm⁻¹** (matching the paper),
  so the Fortran code's internal `×1e8` cm/Å conversions are not needed.
- `xraydb` returns `n = 1 − δ − iβ`; the reflectivity formulas were derived
  for `n = 1 − δ + iβ`, so `optical.py` flips the sign of β (Im ε > 0).
- The linear and cubic-root models assume `ρ = 1`, as in the paper.
- **Validation status:** the **tanh** model is validated (matches
  `hypergeom.f90` and the paper's Figs. 1–2). The **linear** and **cuberoot**
  models are implemented from the paper's Eqs. 12–21 but are *not* validated
  against a reference — the paper gives no reference implementation for them,
  and the auxiliary function definition (Eq. 14) could not be recovered exactly
  from the PDF. Treat their curves as indicative.
- `purtref.FOR` (perturbation) and `CONV.FOR` (arbitrary q(z) table) are
  deferred; see DESIGN.md §12.

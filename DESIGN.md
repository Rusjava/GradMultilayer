# Design Document — Graded X-ray Multilayer Reflectivity GUI

**Working title:** `xray_gui` (Python package `xrayml`)
**Target:** Python 3.15, Qt6 (PySide6)
**Scope:** Reimplement the numerical functionality of the Fortran suite in
`C:\Fortran` (all programs **except `CALC.FOR`**) behind a Qt6 GUI, with
plotting, help, and export to image/text.

---

## 1. Purpose

The `C:\Fortran` directory contains a research code suite that models X-ray
specular reflectivity of **graded-period (aperiodic) multilayer mirrors**
(Cr/C and other material pairs in the ~0.1–10 nm range). The underlying theory
is described in:

> R. M. Feshchenko, *Theory of Reflective X-ray Multilayer Structures with
> Graded Period and Its Applications*, J. Russ. Laser Res. **43**, 148 (2022)
> — file `C:\Fortran\JRLR_Feshchenko2022.pdf`.

This document specifies a Python 3.15 + Qt6 desktop application that
reproduces that functionality, exposes it through a GUI, and adds plotting,
help, and result export.

### 1.1 Scope (what "all above functionality" means)

Reimplemented from the Fortran sources:

| Source | Function | Priority |
|---|---|---|
| `hypergeom.f90` | tanh model, exact Gauss-₂F₁ reflectivity | P0 |
| *(paper §3.1–3.2)* | linear model, confluent-hypergeometric reflectivity | P0 |
| *(paper §3.2)* | cubic-root model, parabolic-cylinder/Weber reflectivity | P0 |
| `wkbrefl.f90` | WKB reflectivity (paper Eq. 36) | P1 |
| `reflect.FOR`, `DREFLEC1/2/3.FOR` | recursive Fresnel / matrix method (λ and θ scans) | P1 |
| `purtref.FOR` | first-order perturbation reflectivity | P2 |
| `GRAD.FOR`, `linegrad.FOR`, `CONV.FOR` | layer-thickness generation from `q(z)` | P1 |
| `integrad.FOR` | integrated reflectivity | P1 |
| `CALC.FOR` | *excluded* | — |

**Explicitly out of scope for v1:** the inverse problem (paper §5, Eqs. 46–47)
and integral-reflectivity maximization (paper §7, Eqs. 48–55), which are not
present in the Fortran sources. They are noted in §12 as future work.

---

## 2. Physics background (summary)

### 2.1 Model

Scalar Helmholtz equation (s-polarization; valid for p at small grazing angle):

```
d²E/dz² + k² [ ε(z) − cos²θ ] E = 0
```

- `k = 2π/λ` — wave number
- `θ` — grazing angle
- `ε(z)` — dielectric permittivity profile

The multilayer permittivity is expanded in its first spatial harmonic:

```
ε(z) = μ₀ + 4B cos( 2 ∫₀ᶻ q(z′) dz′ )
μ₀ = β·ε₁ + (1−β)·ε₂
B  = (ε₁ − ε₂) · sin(πβ) / (2π)
μ  = μ₀ − cos²θ
```

- `ε₁, ε₂` — permittivities of the two alternating materials
- `β = d₁/(d₁+d₂)` — fraction of the period occupied by material 1
  (**GUI parameter**; the paper overloads `β` with the absorption index —
  in code these are distinct variables)
- `q(z)` — the **inverse-period function** (the quantity being graded)

> Note: the paper's Eq. (4) prints `μ₀ = η ε₁ + (1−β) ε₂`; the `η` is a typo
> for `β`.

### 2.2 The three graded models

The paper derives exact closed-form reflectivity for exactly three `q(z)`:

| # | Model | `q(z)` | Special function | SciPy |
|---|---|---|---|---|
| 1 | **Linear** | `q₀(pz + ρ)` | confluent hypergeometric `U` (Tricomi) | `scipy.special.hyperu` |
| 2 | **Cubic-root** | `q₀(pz + ρ)^(1/3)` | parabolic-cylinder / `U` | `scipy.special.hyperu` (or `pbdv`) |
| 3 | **Hyperbolic-tangent** | `q₀·tanh(pz + ρ)` | Gauss hypergeometric `₂F₁` | `scipy.special.hyp2f1` / `mpmath.hyp2f1` |

Parameters (GUI inputs): `q₀` (inverse period, nm⁻¹), `p` (gradient, nm⁻¹),
`ρ` (offset, dimensionless). `ρ = 1` may be absorbed by redefinition in the
linear/cubic cases; it is kept explicit in the tanh case because there it
bounds `q ∈ [q₀ tanh ρ, q₀]`.

> **Correction to the request wording:** there is no "inverse-linear" model in
> the paper. The three exact models are **linear, cubic-root, tanh**. The
> cubic-root model was confirmed as the third model (§4 decisions).

---

## 3. Functional requirements

### 3.1 Inputs

1. **Material pair** — select material 1 and material 2 from a fixed list of
   elements relevant to this range: `Cr/C`, `Co/C`, `Ni/C`, `Mo/Si`, `W/Si`,
   `W/B₄C`, plus a free-form "element/element" pair. Each material needs:
   chemical formula (element symbol) and mass density (g/cm³).
2. **Layer fraction** `β` (0–1).
3. **Grazing angle** `θ` (deg), with a checkbox to clarify "grazing" vs
   "normal incidence" (the paper uses `θ = 90°` for normal incidence).
4. **Polarization**: `s` or `p`.
5. **Independent variable**: wavelength `λ` (nm) **or** grazing angle `θ` (deg),
   with a range (min, max, number of points).
6. **Model(s)**: checkboxes — tanh (hypergeometric), linear, cubic-root —
   allowing multiple models on one plot.
7. **Comparison overlays** (optional): WKB (Eq. 36), matrix method, periodic
   limit (`p → 0`).
8. **q(z) parameters**: `q₀`, `p`, `ρ` per selected model.

### 3.2 Outputs

1. Plot of reflectivity `R = |r|²` vs `λ` (nm) or vs `θ` (deg).
2. Optional overlays: `q(z)` profile and layer-thickness sequence `d_n`.
3. Integrated reflectivity value(s).
4. Export: plot image (PNG/SVG/PDF) and data table (CSV/text).

---

## 4. Technology stack

| Concern | Choice |
|---|---|
| Language | Python 3.15 |
| GUI | **PySide6** (Qt6) |
| Numerical core | NumPy, SciPy (`scipy.special`, `scipy.integrate`, `scipy.optimize`) |
| Optical constants | **`xraydb`** (Chantler scattering-factor tables; user-selected) |
| Special functions (robust) | `mpmath.hyp2f1` fallback near branch points |
| Plotting | Matplotlib, Qt backend `matplotlib.backends.backend_qtagg` |
| Packaging | `pyproject.toml`; `requirements.txt` |

**Platform note (to verify at setup):** Python 3.15.0 shipped Oct 2026;
PySide6, NumPy, and SciPy are expected to publish `cp315` wheels. This is a
minor setup risk, not a design risk.

---

## 5. Architecture

Three layers, strictly separated so the core is testable without a GUI:

```
┌─────────────────────────────────────────────┐
│  gui/  (PySide6)                            │
│  MainWindow · ParamsPanel · PlotWidget      │
│  ResultsPanel · HelpDialog · export         │
└──────────────────┬──────────────────────────┘
                   │  calls
┌──────────────────▼──────────────────────────┐
│  xrayml/  (core, no Qt)                     │
│  optical · qmodels · analytic · wkb         │
│  matrix · integrals · units                 │
└──────────────────┬──────────────────────────┘
                   │  depends on
┌──────────────────▼──────────────────────────┐
│  numpy · scipy · xraydb · mpmath            │
└─────────────────────────────────────────────┘
```

### 5.1 Directory layout

```
C:\Fortran\xray_gui\
├── DESIGN.md                 (this document)
├── README.md
├── requirements.txt
├── pyproject.toml
├── run.py                    (entry point)
├── xrayml/                   (core engine)
│   ├── __init__.py
│   ├── units.py              (nm ↔ cm, Å ↔ nm, energy ↔ wavelength)
│   ├── optical.py            (ε₁, ε₂ from xraydb)
│   ├── qmodels.py            (q(z) profiles, layer thicknesses)
│   ├── analytic.py           (linear / cubic-root / tanh reflectivity)
│   ├── wkb.py                (WKB reflectivity, Eq. 36)
│   ├── matrix.py             (recursive Fresnel matrix method)
│   ├── perturbation.py       (first-order perturbation)
│   └── integrals.py          (integrated reflectivity)
├── gui/
│   ├── __init__.py
│   ├── main_window.py
│   ├── params_panel.py
│   ├── plot_widget.py
│   ├── results_panel.py
│   ├── help_dialog.py
│   └── export.py
└── tests/
    ├── test_optical.py
    ├── test_qmodels.py
    ├── test_analytic.py
    ├── test_wkb.py
    ├── test_matrix.py
    └── test_against_fortran.py   (regression vs. Fortran executables)
```

---

## 6. Core engine design

All core functions take/return NumPy arrays; `λ` and `q₀⁻¹` are in **nm**, so
the GUI never sees the `×1e8` cm⁻¹ conversions the Fortran used internally.

### 6.1 `units.py`

- `angstrom_to_nm`, `nm_to_cm`, `ev_to_nm` (λ(nm) = 1239.84193 / E(eV)),
  `nm_to_ev`.
- `k_nm(lam) = 2π/lam` (nm⁻¹).

### 6.2 `optical.py` — optical constants

Use `xraydb` Chantler scattering factors (modern equivalent of the Henke
tables cited in the paper):

```python
from xraydb import f1_chantler, f2_chantler, atomic_number
f1 = f1_chantler(symbol, energy_eV)   # real part
f2 = f2_chantler(symbol, energy_eV)   # imaginary part
```

For a pure-element material of density `ρ` (g/cm³) and atomic mass `A`:

```
N      = ρ · N_A / A                  # atomic number density (cm⁻³)
r₀     = 2.8179e-13 cm                # classical electron radius
δ(λ)   = (r₀ λ² / 2π) · N · f1(λ)
β(λ)   = (r₀ λ² / 2π) · N · f2(λ)
n(λ)   = 1 − δ(λ) − i·β(λ)
ε(λ)   = n(λ)²
```

Return `ε₁(λ)`, `ε₂(λ)` as complex arrays over the requested `λ` grid, plus
`μ₀`, `B`, `μ` per §2.1:

```python
mu0 = beta*eps1 + (1-beta)*eps2
B   = (eps1 - eps2) * sin(pi*beta) / (2*pi)
mu  = mu0 - cos(theta)**2          # theta in radians
```

**Sign convention (must be validated, §10):** xraydb returns `(δ, β)` with
`n = 1 − δ − iβ`. The Fortran writes `ε = 1 + c·λ²(−s + i·t)`, i.e. `n = 1 − δ
+ i·β`. The two conventions differ only in the sign of the imaginary part.
We adopt `n = 1 − δ − iβ` (xraydb native) and apply the branch-cut rules
consistently; §10.2 validates the final `R(λ)` against the Fortran output for
Cr/C so the sign of the imaginary part is provably correct. Where a formula
references `√(μ² − 4B²)` or `√(4B² − (μ − q₀²/k²)²)`, the branch is chosen by
the sign of the real part, as in `hypergeom.f90`/`wkbrefl.f90`.

**Chantler vs Henke:** xraydb uses Chantler tables (more recent than the
paper's Henke reference); values agree to within a few percent. This is an
acceptable, documented deviation.

### 6.3 `qmodels.py` — profiles and layer thicknesses

```python
def q_linear(z, q0, p, rho):      return q0 * (p*z + rho)
def q_cuberoot(z, q0, p, rho):    return q0 * (p*z + rho)**(1/3)
def q_tanh(z, q0, p, rho):        return q0 * tanh(p*z + rho)
```

**Layer-thickness generation** (replaces `GRAD`, `linegrad`, `CONV`): solve
`2 ∫₀^{zₙ} q(z) dz = 2πn` for the boundary positions `zₙ`, then
`dₙ = zₙ − zₙ₋₁`.

- For tanh and cubic-root: root-find with `scipy.optimize.brentq` (the Fortran
  used fixed-point iteration; brentq is more robust).
- For linear: closed form `zₙ = [((ν+1)π n p/q₀ + 1)^(1/(ν+1)) − 1]/p` with
  `ν = 1` (generalizes to `q = q₀(1+pz)^ν` as in `linegrad.FOR`).
- `CONV` (discretize a tabulated `q(z)`) — v1 can accept a user-supplied
  `q(z)` CSV and reuse the same integration; otherwise optional.

Output: `zₙ` array and `dₙ` array, `n` layers.

### 6.4 `analytic.py` — exact reflectivity (the three models)

> **Implementation note (updated):** the linear and cubic-root models were
> ultimately implemented **not** via the special-function forms below (the
> paper's Eq. 14/16/21 contain a garbled `U1` definition), but by direct
> numerical integration of the coupled-wave boundary-value problem in
> `xrayml/coupled.py` (Riccati method). See the decisions log (§13). The tanh
> model below (§6.4.3) is implemented as described.

All three reduce to a ratio of special functions. `R = |r|²`.

#### 6.4.1 Linear — `q = q₀(pz + ρ)` (confluent hypergeometric)

With `ρ = 1`:

```
ν  = i k² √(μ² − 4B²) / (4 p q₀)
a  = i k² ( √(μ² − 4B²) + μ ) / (4 p q₀)
c  = 2ν + 1  =  i k² √(μ² − 4B²) / (2 p q₀) + 1
y₀ = −i q₀ / (2p)

r = i (k² B / (2 p q₀)) · U(a, c, y₀) / U(a+1, c, y₀)
```

`U(a,c,y)` is the Tricomi function → `scipy.special.hyperu(a, c, y)`.

#### 6.4.2 Cubic-root — `q = q₀(pz + ρ)^(1/3)` (parabolic cylinder)

With `ρ = 1`:

```
α  = 3 i k⁴ B² / (4 p q₀³)
y₀ = (3 q₀ / 2p) · ( 1 − μ k² / q₀² )

r = i k² B / (q₀² − μ k²)
    · U(α, 1/2, −i y₀²/2) / U(α+1, 3/2, −i y₀²/2)
```

Implemented uniformly via `scipy.special.hyperu`. (Equivalent to parabolic
cylinder `D`; `hyperu` avoids a redundant dependency.)

#### 6.4.3 Tanh — `q = q₀ tanh(pz + ρ)` (Gauss hypergeometric)

```
ζ = k² √(μ² − 4B²) / (4 p q₀)
ξ = k² √(4B² − (μ − q₀²/k²)²) / (4 p q₀)
a = 1 − [ i q₀² + i k² √(μ² − 4B²) − k² √(4B² − (μ − q₀²/k²)²) ] / (4 p q₀)
b =     [ i q₀² − i k² √(μ² − 4B²) + k² √(4B² − (μ − q₀²/k²)²) ] / (4 p q₀)
c = 1 − i k² √(μ² − 4B²) / (2 p q₀)
c′ = 1 + a + b − c  =  1 + i k² √((μ − q₀²/k²)² − 4B²) / (2 p q₀)

F₁ = ₂F₁(a,   b,   c′,   1 − tanh²ρ)
F₂ = ₂F₁(a+1, b+1, c′+1, 1 − tanh²ρ)

Q = i (k²/q₀) √(μ² − 4B²) (1 − tanh²ρ)
  + p (c′ − 1) tanh²ρ
  + 2 p (a b / c′) tanh²ρ (1 − tanh²ρ) · F₂/F₁

r = i (k² B / q₀) / { i [ q₀² tanh²ρ − μ k² ] / (2 q₀) + Q }
```

`₂F₁` via `scipy.special.hyp2f1`; near `z = 1` (i.e. `ρ → 0`) or near branch
points, fall back to `mpmath.hyp2f1` with `mpmath.mp` for the problematic
points only (the Fortran integrated the hypergeometric ODE with `NITER=100000`
precisely because of this; mpmath is more robust and faster).

> The `hypergeom.f90` code matches this with `rho=tanh(ro)`, `rho² = tanh²ρ`,
> `1−rho² = 1−tanh²ρ`, and its `b`/`b₁` are the paper's `B`/`b` respectively.

### 6.5 `wkb.py` — WKB reflectivity (paper Eq. 36)

```
f₀ = q²/4 + k⁴(μ² − 4B²)/(4 q²) − k² μ/2
γ  = √(−f₀)      (inside the band)
γ′ = √( f₀)      (outside the band)
turning points: q = k √(μ ± 2B)  →  z₁, z₂
```

For `λ` inside the resonant band `2π√μ/q₁ < λ < 2π√μ/q₂` (with `q₁ > q₂`):

```
α = ∫_{z₂}^{z₁} γ(z′) dz′
ψ = ∫₀^{z₂}    γ′(z′) dz′
A = [ μ − q²(0)/k² ] / (2B)
ω = 1 − exp(−2α)

r = [ 1 + i ω exp(2iψ) / (A − √(A² − 1)) ]
    / [ A + √(A² − 1) + i ω exp(2iψ) ]
```

Implementation: locate `z₁, z₂` with `scipy.optimize.brentq`; evaluate the
integrals with `scipy.integrate.quad` (complex integrand, integrate real and
imaginary parts). This replaces the fixed-point `croot` + Simpson `csum`
(10-interval) in `wkbrefl.f90`. Outside the band, output `R = 0` (as the
Fortran does).

### 6.6 `matrix.py` — recursive Fresnel / matrix method

Replaces `reflect.FOR` and `DREFLEC1/2/3.FOR`. Given the layer-thickness
sequence `dₙ` (§6.3) and per-layer `ε(λ)`:

```
k1 = √(ε₁ − cos²θ),   k2 = √(ε₂ − cos²θ)
s-pol:  rf = (k1 − k2)/(k1 + k2)
p-pol:  rf = (k1/ε₁ − k2/ε₂)/(k1/ε₁ + k2/ε₂)
```

Recursively combine from the substrate upward:

```
r₁ = (rf₁ + r·e^{iφ₁}) / (1 + rf₁·r·e^{iφ₁})
r  = (rf₂ + r₁·e^{iφ₂}) / (1 + rf₂·r₁·e^{iφ₂})
φ  = 2 k d β  (and 2 k d (1−β))
```

`R = |r|²`. A λ-scan (DREFLEC1/2) and a θ-scan (DREFLEC3) are both supported
by looping over the independent variable. This is the "reference" method the
analytic/WKB results are compared against.

### 6.7 `perturbation.py` — first-order perturbation (replaces `purtref.FOR`)

Optional (P2). Fresnel term plus the perturbation/resonant correction from
`purtref.FOR`; can be added later without changing the architecture.

### 6.8 `integrals.py` — integrated reflectivity (replaces `integrad.FOR`)

```
R_int = ∫ R(λ) dλ      (or ∫ R(θ) dθ)
```

`scipy.integrate.trapezoid`. Reported in the results panel.

---

## 7. GUI design (Qt6 / PySide6)

### 7.1 Main window layout

```
┌────────────────────────────────────────────────────────────┐
│  File   Model   Help                                        │  menubar
├───────────────┬────────────────────────────────────────────┤
│  Parameters   │                                            │
│  ──────────   │                                            │
│  Material 1:  │                                            │
│   [Cr ▾] ρ₁   │          Matplotlib PlotWidget             │
│  Material 2:  │                                            │
│   [C  ▾] ρ₂   │         R(λ) or R(θ), overlays            │
│  β:  [0.4 ]   │                                            │
│  θ:  [1.0°]   │                                            │
│  Pol: (•)s( )p│                                            │
│  X-axis:      │                                            │
│   (•)λ ( )θ   │                                            │
│  Range: min…  │                                            │
│   max, N      │                                            │
│  Models:      │                                            │
│   ☑ tanh  q₀ p ρ                                          │
│   ☑ linear  q₀ p ρ                                         │
│   ☐ cubic   q₀ p ρ                                         │
│  Overlays:    │                                            │
│   ☐ WKB ☐ matrix ☐ periodic                               │
│  ──────────   │                                            │
│  [ Compute ]  │                                            │
│  ──────────   │                                            │
│  Results      │                                            │
│  R_int = …    │                                            │
│  [Save img] [Save data]                                    │
└───────────────┴────────────────────────────────────────────┘
```

### 7.2 Widgets

- `MainWindow` — QMainWindow with menu bar (File: load/save project, export,
  quit; Model: presets; Help: help dialog, about).
- `ParamsPanel` — QFormLayout of the inputs above. Material pickers are
  `QComboBox` populated from a preset table (symbol + density); a free-form
  `QLineEdit` accepts custom elements. Angle uses a "grazing/normal" toggle
  that adjusts the `cos θ` convention.
- `PlotWidget` — `FigureCanvasQTAgg` hosting the Matplotlib figure; toolbar
  (zoom/pan/save) is the standard `NavigationToolbar2QT`.
- `ResultsPanel` — read-only `QPlainTextEdit`/`QTableWidget` with integrated
  reflectivity per model and a status line; buttons for export.
- `HelpDialog` — scrollable QTextBrowser rendering Markdown (formulas as text
  + LaTeX rendering optional via Matplotlib's mathtext).
- `export.py` — image save (`savefig` to PNG/SVG/PDF) and data save
  (`numpy.savetxt` / `pandas.DataFrame.to_csv` if pandas is added).

### 7.3 Workflow

1. Pick materials (Cr/C default), `β`, `θ`, polarization, x-axis and range.
2. Tick one or more models; set each model's `q₀, p, ρ`.
3. Optionally tick comparison overlays (WKB, matrix, periodic limit).
4. **Compute** — runs in a background `QThread` (so the UI stays responsive;
   the ₂F₁ loop is the slow part) and posts results to the plot.
5. **Save image** / **Save data**.

### 7.4 Defaults (from the paper, for validation)

- Hard X-ray: Cr/C, `q₀ = 1.3 nm⁻¹`, `ρ = 1.1`, `β = 0.5`, `θ = 1°`,
  `p = 1e-4 … 3e-3 nm⁻¹`.
- Soft ("carbon window"): Cr/C, `q₀ = 1.4 nm⁻¹`, `ρ = 1.58`, `β = 0.4`,
  `θ = 90°`, `p = 3e-4 … 3e-3 nm⁻¹`.

---

## 8. Plotting

- `R` vs `λ` (nm) or `R` vs `θ` (deg); log-linear and linear-linear toggle.
- Legend distinguishes models and overlays:
  - analytic tanh/linear/cubic (solid, distinct colors)
  - WKB (dashed red)
  - matrix method (dotted black)
  - periodic limit `p → 0` (dash-dotted blue)
- Secondary plot tab: `q(z)` vs `z` and `dₙ` vs layer number.
- Matplotlib `mathtext` for axis labels (`R`, `λ` (nm), `θ` (deg)).

---

## 9. Export

- **Image:** PNG (raster, default), SVG (vector), PDF (vector) via
  `Figure.savefig`.
- **Text/data:** CSV with columns `lambda_nm` (or `theta_deg`) and one column
  per model/overlay (`R_tanh`, `R_linear`, `R_cubic`, `R_wkb`, `R_matrix`),
  plus a header comment with all input parameters; optionally also `z_nm,
  q_inv_nm, d_nm` for the layer profile. Uses `numpy.savetxt` (no pandas
  dependency required).

---

## 10. Validation & testing

### 10.1 Unit tests (`tests/`)

- `test_optical.py` — compare `δ, β` vs published `xraydb` values for Cr and C
  at a few energies; check `μ₀, B, μ` against hand-computed values.
- `test_qmodels.py` — layer thicknesses `dₙ` sum to the expected total
  thickness; check `2∫q dz = 2πn` residual < 1e-9.
- `test_analytic.py` — tanh model reproduces `hypergeom.f90` for the Fig. 1
  parameters; linear/cubic-root reduce to the periodic limit as `p → 0`.
- `test_wkb.py` — WKB matches `wkbrefl.f90`; diverges near band edges as
  documented.
- `test_matrix.py` — matrix method matches `DREFLEC1` output; cross-checks the
  analytic tanh model (the paper reports the analytic formula agrees even
  better with the matrix method than the WKB formula).

### 10.2 Regression vs Fortran (critical)

`tests/test_against_fortran.py` runs the existing `.exe` files
(`hypergeom.exe`, `wkbrefl.exe`) in `C:\Fortran` for fixed inputs, parses their
output, and asserts the Python core matches to a tolerance (1e-3 relative on
`R`, looser near band edges). This is the definitive check of the optical-sign
and branch-cut conventions. If the executables can't be driven headlessly, the
same numbers are re-derived from the paper's Fig. 1/Fig. 2 values.

### 10.3 Acceptance criteria

- Reproduce paper Fig. 1 and Fig. 2 (Cr/C, tanh model, 4 panels in `p`).
- GUI is responsive during compute (background thread).
- Export produces a correct PNG and CSV that round-trip.

---

## 11. Risks & open issues

1. **Imaginary-part sign convention** (`n = 1 − δ − iβ` vs Fortran's `+iβ`) —
   mitigated by §10.2 regression; must be resolved before release.
2. **₂F₁ accuracy near `z → 1` and branch points** — mitigated with mpmath
   fallback; the SciPy `hyp2f1` can return NaN there.
3. **`√(μ² − 4B²)` branch selection** — must replicate the `hypergeom.f90`
   rule (choose branch by sign of real part); regression-tested.
4. **Chantler vs Henke** — small systematic offset (few %); documented.
5. **Python 3.15 / PySide6 wheel availability** — verify at setup; fall back
   to Python 3.14 if a wheel is missing.
6. **Units** — the Fortran mixes Å/cm/nm and `×1e8`; the core normalizes
   everything to nm at the boundary (§6.1) to eliminate this class of bug.
7. **Paper formula extraction** — Eq. 26's `Q` and the cubic-root `α` were
   reconstructed from the PDF text + companion code; cross-check against the
   PDF page image and the Fortran before trusting (flagged in §6.4).

---

## 12. Future work (out of scope for v1)

- Inverse problem (paper §5): target `R(λ)` or `R(θ)` → solve Eq. 46/47 by
  Euler → convert to `dₙ` (§6.3) → forward-calculate → compare.
- Integral-reflectivity maximization (paper §7): solve Eq. 49; report the
  upper bound (Eqs. 53–54) and optimal `β` (Eq. 55).
- Interface roughness and gradual-interface Fourier-coefficient correction.
- `CONV.FOR` arbitrary `q(z)`-table import.

---

## 13. Decisions log

| Date | Decision | Rationale |
|---|---|---|
| 2026-12-13 | Third model = **cubic-root** (not "inverse linear") | Matches the paper's three exact solutions |
| 2026-12-13 | Optical constants via **`xraydb`** (Chantler) | User-selected; no bundled data files; arbitrary element pairs |
| 2026-12-13 | **Design doc first**, then implementation | User preference |
| 2026-12-13 | Exclude `CALC.FOR` | Explicitly requested |
| 2026-12-13 | Linear/cubic solved via **direct coupled-wave (Riccati) integration** | The paper's closed forms (Eqs. 14/16/21) contain a garbled `U1` definition; the BVP solved numerically agrees with the matrix method to a few %, and reproduces the tanh closed form |

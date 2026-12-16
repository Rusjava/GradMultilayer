"""Help dialog describing the models and usage."""

from PySide6.QtWidgets import QDialog, QVBoxLayout, QTextBrowser, QDialogButtonBox

HELP_TEXT = """
<h1>Graded Multilayer Reflectivity</h1>

<p>This application models the X-ray specular reflectivity of
<em>graded-period</em> (aperiodic) multilayer mirrors, following the theory of
R. M. Feshchenko, <em>J. Russ. Laser Res.</em> <b>43</b>, 148 (2022).</p>

<p><em>This Python application was created with AI assistance.</em></p>

<h2>Physics</h2>
<p>The multilayer dielectric permittivity is expanded in its first spatial
harmonic</p>
<pre>eps(z) = mu0 + 4B cos( 2 * integral_0^z q(z') dz' )
mu0 = beta*eps1 + (1-beta)*eps2
B   = (eps1 - eps2) * sin(pi*beta) / (2*pi)</pre>
<p>where <code>q(z)</code> is the <em>inverse-period function</em> and
<code>beta = d1/(d1+d2)</code> is the fraction of the period occupied by
material 1.</p>

<h2>The three models</h2>
<table border="0" cellspacing="6">
<tr><th>Model</th><th>q(z)</th><th>Exact solution</th></tr>
<tr><td>tanh</td><td>q0·tanh(pz+ρ)</td><td>Gauss hypergeometric ₂F₁</td></tr>
<tr><td>linear</td><td>q0·(pz+ρ)</td><td>confluent hypergeometric U</td></tr>
<tr><td>cuberoot</td><td>q0·(pz+ρ)^(1/3)</td><td>parabolic-cylinder (Weber D)</td></tr>
</table>

<h2>Parameters</h2>
<ul>
<li><b>q0</b> — inverse-period scale (nm⁻¹). The central period is
2π/q0.</li>
<li><b>p</b> — gradient of the inverse period (nm⁻¹). Small p = slow grading.</li>
<li><b>ρ</b> — offset; only the tanh model uses it (q(z) ∈ [q0·tanh(ρ), q0]).
The linear and cubic-root closed forms assume ρ = 1, so the field is disabled
(and ρ fixed to 1) for those two models.</li>
<li><b>β</b> — fraction of material 1 in a bilayer.</li>
<li><b>θ</b> — grazing angle (degrees). θ = 90° is normal incidence.</li>
</ul>

<h2>Usage</h2>
<ol>
<li>Choose a material pair (Cr/C, Co/C, Ni/C, Mo/Si, W/Si, W/B4C, ...) or type
custom element symbols and densities.</li>
<li>Set the beam parameters and wavelength range (or press
"Auto range for model").</li>
<li>Select the model and its q(z) parameters.</li>
<li>Optionally overlay the WKB approximation, the first-order perturbation
(purtref), and/or the exact matrix method.</li>
<li>Press <b>Compute</b>.</li>
<li>Save the plot (PNG/SVG/PDF) or the data (CSV/text) via <b>Save...</b> or
the File menu.</li>
</ol>

<h2>Inverse problem (design)</h2>
<p>The <b>Inverse problem</b> tab designs a graded multilayer for a prescribed
target reflectivity, following the paper's Section 5:</p>
<ol>
<li>Integrate the first-order ODE (Eq. 46 for wavelength, Eq. 47 for grazing
angle) for the inverse-period function q(z) with an explicit Euler method.
Every target has two solutions (increasing and decreasing q(z)); pick the
branch.</li>
<li>Convert q(z) to bilayer thicknesses via Eq. 43 (2∫q dz = 2πn).</li>
<li>Forward-calculate the achieved reflectivity with the matrix method and
compare it with the target.</li>
</ol>
<p>Choose the independent variable (λ or θ), the target shape (flat, triangle,
double-hump, semicircle) and its peak reflectivity, the material pair, β and
polarization. The angle-domain mode needs grazing angles above the critical
angle (hard X-ray).</p>
<p>The first-order design is approximate: the achieved reflectivity matches the
target shape but may be somewhat elevated or reduced, and shows oscillations —
exactly as the paper reports.</p>

<h2>Notes</h2>
<p>The optical constants come from the Chantler tables (via the
<code>xraydb</code> package), the modern successor of the Henke tables used in
the paper.</p>
<p><b>Models:</b> the tanh (hypergeometric) model reproduces the paper's
Figs. 1–2 and matches the original <code>hypergeom.f90</code> program. The
linear model is the paper's Eq. 16 closed form (with the corrected parameter
<code>ν = ik²√(μ²−4B²)/(4pq₀)</code> and the auxiliary function
<code>U₁(a,c,y) = −eʸ U(c−a,c,−y)</code>). The cubic-root model is the paper's
Eqs. 17–21 closed form with the substitution error corrected: the spurious
<code>e^(iy²/4)</code> factor in Eq. 18 is dropped, so <code>b = U(y)</code>
satisfies the parabolic-cylinder (Weber) equation
<code>U″ + (y²/4 − a)U = 0</code> with <code>a = i/2 + 3k⁴B²/(2pq₀³)</code>, and
the solution is <code>D_ν(y e^(iπ/4))</code>, <code>ν = ia − 1/2</code>.
All three models agree with the exact recursive (matrix) method to within a
few percent.</p>
<p><b>WKB approximation:</b> the semiclassical reflectivity (paper Eq. 36) is
evaluated with two corrections to the paper/Fortran: the resonant amplitude
factor is <code>√(1 − e^(−2α))</code> (the square root of the barrier
reflection probability), not <code>1 − e^(−2α)</code>, and the action α is the
exact <code>∫√(−f₀) dz</code> rather than Eq. (40)'s doubled estimate
<code>πk²B²(dz/dq)/Re(μ)</code>. These bring the WKB peaks to within ~0.8–1.5×
of the exact solution (the uncorrected formula is off by ~2–5×).</p>
<p><b>Perturbation (purtref):</b> the first-order distorted-wave Born
approximation. It is valid inside the reflectivity band and diverges (clipped
at R = 1) near the band edges, where first-order theory breaks down. Its
agreement with the exact result is best in the middle of the band.</p>
"""


class HelpDialog(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Help")
        self.resize(640, 560)
        lay = QVBoxLayout(self)

        browser = QTextBrowser()
        browser.setHtml(HELP_TEXT)
        lay.addWidget(browser)

        buttons = QDialogButtonBox(QDialogButtonBox.Close)
        buttons.rejected.connect(self.reject)
        buttons.accepted.connect(self.accept)
        buttons.button(QDialogButtonBox.Close).clicked.connect(self.close)
        lay.addWidget(buttons)

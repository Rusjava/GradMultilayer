"""Inverse problem: design a graded multilayer for a target reflectivity.

Reimplements the paper's inverse problem (Feshchenko 2022, Section 5) and the
Fortran programs ``REVERS*.FOR``. Given a target reflectivity ``r`` versus
wavelength (Eq. 46) or grazing angle (Eq. 47), integrate the first-order ODE
for the inverse-period function ``q(z)`` with an explicit Euler method, convert
``q(z)`` to bilayer thicknesses via Eq. 43 (``2*int q dz = 2*pi*n``), and
forward-calculate the achieved reflectivity with the matrix method.

The ODEs (paper Eqs. 46 and 47)::

    wavelength : dz/dq = -(Re mu)^2 / (2 pi |B|^2 q^2) * ln[ (1-r(1+e^{4psi}))/(1-r(1-e^{4psi})) ]
    angle      : dz/dq = -q^2 / (2 pi k^4 |B|^2)   * ln[ (1-r(1+e^{4psi}))/(1-r(1-e^{4psi})) ]

The ``1/(2 pi)`` prefactor corresponds to the paper's Eq. (40) action estimate
``alpha = pi k^2 B^2 |dz/dq| / Re(mu)`` (twice the exact ``int sqrt(-f0) dz``).
This is kept deliberately: the inverse model uses ``tanh(alpha)`` (Eq. 44), and
``tanh(2 alpha_exact) ~ 1 - e^{-2 alpha_exact}``, so the doubled action
compensates the ``tanh`` vs ``1 - e^{-2 alpha}`` convention and gives the
correct profile depth (switching to the exact action doubles ``dz/dq`` and
overshoots the target reflectivity).

with ``q = k sqrt(Re mu)`` (Bragg condition), ``psi = Im(mu) q z / (2 Re mu)``
the accumulated absorption phase, and ``r = target reflectivity`` (0 < r < 1).

The ``-`` sign corresponds to the branch where ``q`` increases with depth
(the scan runs from long to short wavelength, or from grazing to normal
incidence); the opposite scan direction gives the decreasing-``q`` branch
(every target has at least two solutions). The solve stops when the log
argument becomes non-positive, which is the physical end of the achievable
band (``q_lim``, paper Eq. 51).

Everything is in nm / nm^-1 (the ``x1e8``/``x1e7``/``x1e4`` scalings of the
Fortran are not needed).
"""

import numpy as np

from . import optical, units, matrix


# --------------------------------------------------------------------------
# Target reflectivity shapes (replace S.FOR / S1.FOR / S2.FOR)
# --------------------------------------------------------------------------

def target_flat(x, x1, x2, peak):
    """Flat (table-like) target: ``peak`` on [x1, x2], else 0."""
    return np.where((x >= x1) & (x <= x2), float(peak), 0.0)


def target_triangle(x, x1, x2, peak):
    """Single triangle peaking at ``peak`` at the midpoint."""
    xm = 0.5 * (x1 + x2)
    r = np.zeros_like(x, dtype=float)
    left = (x >= x1) & (x <= xm)
    right = (x >= xm) & (x <= x2)
    r[left] = peak * (x[left] - x1) / (xm - x1)
    r[right] = peak * (x2 - x[right]) / (x2 - xm)
    return r


def target_double_hump(x, x1, x2, peak):
    """Double-hump (M-shape) target peaking at ``peak`` (S.FOR)."""
    xm = 0.5 * (x1 + x2)
    x4 = x1 + 0.25 * (x2 - x1)
    x5 = x1 + 0.75 * (x2 - x1)
    r = np.zeros_like(x, dtype=float)
    r = np.where((x >= x1) & (x <= x4), peak * (x - x1) / (x4 - x1), r)
    r = np.where((x >= x4) & (x <= xm), peak * (xm - x) / (xm - x4), r)
    r = np.where((x >= xm) & (x <= x5), peak * (x - xm) / (x5 - xm), r)
    r = np.where((x >= x5) & (x <= x2), peak * (x2 - x) / (x2 - x5), r)
    return r


def target_semicircle(x, x1, x2, peak):
    """Semicircular bump peaking at ``peak`` (S2.FOR)."""
    xm = 0.5 * (x1 + x2)
    rad = 0.5 * (x2 - x1)
    r = np.zeros_like(x, dtype=float)
    inside = (x >= x1) & (x <= x2)
    r[inside] = peak * np.sqrt(np.maximum(rad ** 2 - (x[inside] - xm) ** 2, 0.0)) / rad
    return r


def target_from_table(x, x_tab, r_tab):
    """Piecewise-linear target from a user table (paper Eq. 50 idea)."""
    return np.interp(x, np.asarray(x_tab, float), np.asarray(r_tab, float),
                     left=0.0, right=0.0)


TARGET_SHAPES = {
    "flat": target_flat,
    "triangle": target_triangle,
    "double_hump": target_double_hump,
    "semicircle": target_semicircle,
}


# --------------------------------------------------------------------------
# Eq. 43 : tabulated q(z) -> bilayer thicknesses
# --------------------------------------------------------------------------

def layers_from_qz(z_nm, q_inv_nm, max_layers=None):
    """Bilayer thicknesses ``d_n`` from a tabulated q(z) via Eq. 43.

    Solves ``integral_0^{z_n} q dz = pi*n`` for the boundary positions ``z_n``
    and returns ``d_n = z_n - z_{n-1}``. The table analogue of ``CONV.FOR`` /
    :func:`xrayml.qmodels.layer_thicknesses` for an arbitrary (non-analytic)
    profile.
    """
    z = np.asarray(z_nm, dtype=float)
    q = np.asarray(q_inv_nm, dtype=float)
    if z.size < 2 or np.any(q <= 0):
        return np.array([])

    # cumulative integral F(z) = int_0^z q dz' (trapezoid)
    dz = np.diff(z)
    traps = 0.5 * (q[1:] + q[:-1]) * dz
    F = np.concatenate([[0.0], np.cumsum(traps)])

    n_max = int(F[-1] / np.pi)
    if max_layers is not None:
        n_max = min(n_max, int(max_layers))

    zs = [0.0]
    for n in range(1, n_max + 1):
        zs.append(float(np.interp(np.pi * n, F, z)))
    return np.diff(np.asarray(zs))


# --------------------------------------------------------------------------
# Euler integration of the inverse ODE
# --------------------------------------------------------------------------

def _euler_step(re_mu, im_mu, absB, q, z, r, prefactor):
    """One Euler step of the inverse ODE.

    Returns ``(dz, q)`` with ``dz = prefactor(q, re_mu, absB) * ln(rt) * dq``,
    or ``None`` if the solve should stop (log argument non-positive).
    """
    if not (0.0 < r < 1.0):
        return None
    psi = im_mu * q * z / (2.0 * re_mu)
    RR = r / (1.0 - r)
    rt = (1.0 - RR * np.exp(4.0 * psi)) / (1.0 + RR * np.exp(4.0 * psi))
    if rt <= 0.0:
        return None
    return prefactor * np.log(rt)


def solve_wavelength(target_fn, lam_min, lam_max, n_points, theta_deg, beta,
                     sym1, rho1, sym2, rho2, branch="increasing",
                     polarization="s", q0=None):
    """Solve the wavelength-domain inverse problem (Eq. 46).

    Returns ``(lam_scan, z_nm, q_inv_nm)`` where ``lam_scan`` is the scan grid
    (ascending in wavelength), ``z_nm`` the depth profile and ``q_inv_nm`` the
    inverse-period profile at the reached points.
    """
    # scan direction: increasing-q branch runs from long to short wavelength
    if branch == "increasing":
        lam_scan = np.linspace(lam_max, lam_min, n_points)
    else:
        lam_scan = np.linspace(lam_min, lam_max, n_points)

    _, _, mu, B = _build_optical(lam_scan, theta_deg, beta, sym1, rho1,
                                 sym2, rho2, polarization)
    re_mu = np.real(mu)
    im_mu = np.imag(mu)
    absB = np.abs(B)
    k = units.wave_number(lam_scan)
    q = k * np.sqrt(re_mu)
    r = np.asarray(target_fn(lam_scan), dtype=float)

    z = 0.0
    z_vals = [0.0]
    q_vals = [q0 if q0 is not None else q[0]]

    for i in range(1, n_points):
        qi = q[i]
        dz_dq = -(re_mu[i]) ** 2 / (2.0 * np.pi * qi ** 2 * absB[i] ** 2)
        dz = _euler_step(re_mu[i], im_mu[i], absB[i], qi, z, r[i], dz_dq)
        if dz is None:
            break
        dq = abs(q[i] - q[i - 1])
        z = z + dz * dq
        z_vals.append(z)
        q_vals.append(qi)

    return lam_scan[:len(z_vals)], np.asarray(z_vals), np.asarray(q_vals)


def solve_angle(target_fn, theta_min, theta_max, n_points, lam_fixed_nm, beta,
                sym1, rho1, sym2, rho2, branch="decreasing",
                polarization="s", q0=None):
    """Solve the grazing-angle-domain inverse problem (Eq. 47).

    ``lam_fixed_nm`` is the fixed wavelength. Returns
    ``(theta_scan_deg, z_nm, q_inv_nm)``.
    """
    # q = k sqrt(Re(mu0 - cos^2 theta)) increases with theta; the Fortran scans
    # from theta_max downward (decreasing q).
    if branch == "decreasing":
        theta_scan = np.linspace(theta_max, theta_min, n_points)
    else:
        theta_scan = np.linspace(theta_min, theta_max, n_points)

    th = np.deg2rad(theta_scan)
    kk = units.wave_number(lam_fixed_nm)

    # mu0 and B base at the fixed wavelength
    lam1 = np.array([lam_fixed_nm])
    eps1, eps2 = optical.eps_pair(sym1, rho1, sym2, rho2, lam1)
    e1, e2 = eps1[0], eps2[0]
    mu0 = beta * e1 + (1.0 - beta) * e2
    B_base = (e1 - e2) * np.sin(np.pi * beta) / (2.0 * np.pi)
    if np.real(B_base) <= 0.0:
        B_base = -B_base

    mu = mu0 - np.cos(th) ** 2
    B = np.full(n_points, B_base)
    if polarization == "p":
        B = B * np.cos(2.0 * th)

    re_mu = np.real(mu)
    im_mu = np.imag(mu)
    if re_mu[0] <= 0.0:
        raise ValueError(
            "Re(mu) <= 0 at the start angle: the angle is below the critical "
            "angle. Use grazing angles above the critical angle (hard X-ray).")
    absB = np.abs(B)
    q = kk * np.sqrt(re_mu)
    r = np.asarray(target_fn(theta_scan), dtype=float)

    z = 0.0
    z_vals = [0.0]
    q_vals = [q0 if q0 is not None else q[0]]

    for i in range(1, n_points):
        if re_mu[i] <= 0.0:
            break
        qi = q[i]
        dz_dq = -qi ** 2 / (2.0 * np.pi * kk ** 4 * absB[i] ** 2)
        dz = _euler_step(re_mu[i], im_mu[i], absB[i], qi, z, r[i], dz_dq)
        if dz is None:
            break
        dq = abs(q[i] - q[i - 1])
        z = z + dz * dq
        z_vals.append(z)
        q_vals.append(qi)

    return theta_scan[:len(z_vals)], np.asarray(z_vals), np.asarray(q_vals)


# --------------------------------------------------------------------------
# Full pipeline: solve -> Eq. 43 -> matrix method
# --------------------------------------------------------------------------

def _build_optical(lam_nm, theta_deg, beta, sym1, rho1, sym2, rho2, polarization):
    """mu and B over a wavelength grid (mirrors engine.build_optical)."""
    eps1, eps2 = optical.eps_pair(sym1, rho1, sym2, rho2, lam_nm)
    theta = np.deg2rad(theta_deg)
    mu0 = beta * eps1 + (1.0 - beta) * eps2
    mu = mu0 - np.cos(theta) ** 2
    B = (eps2 - eps1) * np.sin(np.pi * beta) / (2.0 * np.pi)
    B = np.where(np.real(B) <= 0.0, -B, B)
    if polarization == "p":
        B = B * np.cos(2.0 * theta)
    return eps1, eps2, mu, B


def design_wavelength(target_fn, lam_min, lam_max, n_points, theta_deg, beta,
                      sym1, rho1, sym2, rho2, branch="increasing",
                      polarization="s", q0=None, max_layers=None):
    """Full wavelength-domain design: q(z) -> layers -> achieved R.

    Returns a dict with ``lam``, ``R_target``, ``R_achieved``, ``z``, ``q`` and
    ``d`` (bilayer thicknesses), plus a small summary.
    """
    lam_scan, z, q = solve_wavelength(
        target_fn, lam_min, lam_max, n_points, theta_deg, beta,
        sym1, rho1, sym2, rho2, branch, polarization, q0)

    lam = np.linspace(lam_min, lam_max, n_points)
    R_target = np.asarray(target_fn(lam), dtype=float)
    eps1, eps2 = optical.eps_pair(sym1, rho1, sym2, rho2, lam)
    d = layers_from_qz(z, q, max_layers)
    R_achieved = matrix.reflectivity_matrix(lam, theta_deg, beta, eps1, eps2,
                                            d, polarization) if d.size else np.zeros_like(lam)

    return {
        "lam": lam, "R_target": R_target, "R_achieved": R_achieved,
        "z": z, "q": q, "d": d,
    }


def design_angle(target_fn, theta_min, theta_max, n_points, lam_fixed_nm, beta,
                 sym1, rho1, sym2, rho2, branch="decreasing",
                 polarization="s", q0=None, max_layers=None):
    """Full angle-domain design: q(z) -> layers -> achieved R."""
    theta_scan, z, q = solve_angle(
        target_fn, theta_min, theta_max, n_points, lam_fixed_nm, beta,
        sym1, rho1, sym2, rho2, branch, polarization, q0)

    theta = np.linspace(theta_min, theta_max, n_points)
    R_target = np.asarray(target_fn(theta), dtype=float)
    lam1 = np.array([lam_fixed_nm])
    eps1, eps2 = optical.eps_pair(sym1, rho1, sym2, rho2, lam1)
    d = layers_from_qz(z, q, max_layers)
    if d.size:
        # angle scan at fixed wavelength: loop over angles (matrix method takes
        # a single fixed angle per call)
        R_achieved = np.array([
            matrix.reflectivity_matrix(lam1, float(t), beta, eps1, eps2, d,
                                       polarization)[0]
            for t in theta
        ])
    else:
        R_achieved = np.zeros(n_points)

    return {
        "theta": theta, "R_target": R_target, "R_achieved": R_achieved,
        "z": z, "q": q, "d": d,
    }

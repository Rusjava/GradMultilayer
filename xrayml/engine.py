"""High-level orchestration tying the core modules together.

The GUI calls :func:`compute` and friends; everything here is GUI-free and
unit-testable.
"""

import numpy as np

from . import (optical, analytic, wkb, matrix, integrals, qmodels, units,
                coupled, perturbation)


def build_optical(lam_nm, sym1, rho1, sym2, rho2, theta_deg, beta,
                  polarization="s"):
    """Return ``(eps1, eps2, mu, B)`` complex arrays over ``lam_nm``.

    Follows the original Fortran construction::

        mu0 = beta*eps1 + (1-beta)*eps2
        mu  = mu0 - cos(theta)^2
        B   = (eps2 - eps1) * sin(pi*beta) / (2*pi)
    with ``B`` negated when ``Re(B) <= 0`` and multiplied by ``cos(2*theta)``
    for p-polarization.
    """
    eps1, eps2 = optical.eps_pair(sym1, rho1, sym2, rho2, lam_nm)
    theta = np.deg2rad(theta_deg)
    mu0 = beta * eps1 + (1.0 - beta) * eps2
    mu = mu0 - np.cos(theta) ** 2
    B = (eps2 - eps1) * np.sin(np.pi * beta) / (2.0 * np.pi)
    B = np.where(np.real(B) <= 0.0, -B, B)
    if polarization == "p":
        B = B * np.cos(2.0 * theta)
    return eps1, eps2, mu, B


def analytic_spectrum(model, lam_nm, theta_deg, beta, sym1, rho1, sym2, rho2,
                      q0, p, rho, polarization="s", n_layers=None):
    """Exact reflectivity R(lambda) for ``model``.

    ``tanh`` and ``linear`` use the closed-form solutions (Gauss 2F1 and the
    paper's Eq. 16 respectively). ``cuberoot`` uses the direct numerical
    solution of the coupled-wave boundary-value problem
    (:func:`xrayml.coupled.spectrum`), integrated over the structure depth given
    by ``n_layers`` (so it matches the matrix method).
    """
    _, _, mu, B = build_optical(lam_nm, sym1, rho1, sym2, rho2,
                                theta_deg, beta, polarization)
    if model in ("tanh", "linear"):
        k = units.wave_number(lam_nm)
        return analytic.spectrum(model, k, mu, B, q0, p, rho)
    if n_layers is None:
        n_layers = 500
    z_max = qmodels.layer_positions(model, q0, p, rho, n_layers)[-1]
    return coupled.spectrum(model, lam_nm, mu, B, q0, p, rho, theta_deg,
                            polarization, z_max=z_max)


def wkb_spectrum(model, lam_nm, theta_deg, beta, sym1, rho1, sym2, rho2,
                 q0, p, rho, polarization="s"):
    """WKB reflectivity R(lambda) for a graded model (zero outside the band)."""
    _, _, mu, B = build_optical(lam_nm, sym1, rho1, sym2, rho2,
                                theta_deg, beta, polarization)
    k = units.wave_number(lam_nm)
    return wkb.spectrum(k, mu, B, q0, p, rho, theta_deg, model=model)


def perturbation_spectrum(model, lam_nm, theta_deg, beta, sym1, rho1, sym2,
                          rho2, q0, p, rho, polarization="s"):
    """First-order perturbation (DWBA) reflectivity R(lambda) (purtref.FOR)."""
    _, _, mu, B = build_optical(lam_nm, sym1, rho1, sym2, rho2,
                                theta_deg, beta, polarization)
    return perturbation.spectrum(model, lam_nm, mu, B, q0, p, rho, theta_deg,
                                 polarization)


def matrix_spectrum(lam_nm, theta_deg, beta, sym1, rho1, sym2, rho2,
                    q0, p, rho, n_layers, polarization="s", model="tanh"):
    """Recursive-matrix reflectivity R(lambda) for a graded multilayer."""
    eps1, eps2 = optical.eps_pair(sym1, rho1, sym2, rho2, lam_nm)
    d = qmodels.layer_thicknesses(model, q0, p, rho, n_layers)
    return matrix.reflectivity_matrix(lam_nm, theta_deg, beta, eps1, eps2, d,
                                      polarization)


def tanh_band_limits(q0, rho, theta_deg, frac=0.01):
    """Default wavelength range covering the resonant band of the tanh model.

    ``lambda in [2*pi*sin(theta)/(q0*1.06), 2*pi*sin(theta)*1.01/(q0*tanh(rho))]``
    as used by ``hypergeom.f90``/``wkbrefl.f90``.
    """
    st = np.sin(np.deg2rad(theta_deg))
    lo = 2.0 * np.pi * st / (q0 * 1.06)
    hi = 2.0 * np.pi * st * 1.01 / (q0 * np.tanh(rho))
    return lo, hi


def default_lam_range(model, q0, p, rho, theta_deg):
    """Suggest a sensible wavelength range for a model (nm)."""
    if model == "tanh":
        return tanh_band_limits(q0, rho, theta_deg)
    # For linear/cubic there is no bounded band; use a range around the
    # surface Bragg wavelength lambda0 = 2*pi*sin(theta)/q(rho).
    st = np.sin(np.deg2rad(theta_deg))
    if model == "linear":
        q_surf = q0 * rho
    else:  # cuberoot
        q_surf = q0 * np.cbrt(rho)
    lam0 = 2.0 * np.pi * st / q_surf
    return 0.8 * lam0, 1.2 * lam0


def compute(model, lam_nm, theta_deg, beta, sym1, rho1, sym2, rho2,
            q0, p, rho, polarization="s", overlays=(), n_layers=200):
    """Compute reflectivity curves for the model plus comparison overlays.

    Returns a dict mapping curve name -> R array, plus the integrated
    reflectivity of the primary curve.
    """
    lam_nm = np.asarray(lam_nm, dtype=float)
    results = {}

    results["analytic"] = analytic_spectrum(
        model, lam_nm, theta_deg, beta, sym1, rho1, sym2, rho2,
        q0, p, rho, polarization, n_layers=n_layers)

    if "wkb" in overlays:
        results["wkb"] = wkb_spectrum(
            model, lam_nm, theta_deg, beta, sym1, rho1, sym2, rho2,
            q0, p, rho, polarization)

    if "perturbation" in overlays:
        results["perturbation"] = perturbation_spectrum(
            model, lam_nm, theta_deg, beta, sym1, rho1, sym2, rho2,
            q0, p, rho, polarization)

    if "matrix" in overlays:
        results["matrix"] = matrix_spectrum(
            lam_nm, theta_deg, beta, sym1, rho1, sym2, rho2,
            q0, p, rho, n_layers, polarization, model)

    r_int = integrals.integrated_reflectivity(lam_nm, results["analytic"])
    return results, r_int

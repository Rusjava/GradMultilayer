"""Numerical solution of the coupled-wave equations (Riccati method).

The paper's exact solutions are now implemented in :mod:`xrayml.analytic`
(linear via Eq. 16, cubic-root via the corrected Weber-function form).  This
module solves the same underlying boundary-value problem *directly*, and is
retained as an independent reference against which the closed forms are
validated.

The coupled-wave system (paper Eq. 7) is reduced to a first-order Riccati
equation for the local reflection coefficient ``r(z) = b-(z)/b+(z)``::

    r' = -C(z) - 2 A(z) r - C(z) r^2
    A(z) = i k^2 / (2 q(z)) * [ mu - q(z)^2 / k^2 ]
    C(z) = i k^2 B / q(z)

with the radiation condition ``r(+inf) = 0``, integrated backwards to ``z=0``.
The reflectivity is ``R = |r(0)|^2``. The integration runs over the structure
depth ``z_max`` (the depth of the graded stack, i.e. where ``q(z)`` is cut off).

This reproduces the closed-form tanh result (``hypergeom.f90``) and agrees with
the exact recursive matrix method for the tanh, linear and cubic-root models.
"""

import numpy as np

from . import qmodels


def _z_max_from_range(model, q0, p, rho, q_target):
    """Depth z at which q(z) reaches ``q_target`` (or 0 if never reached)."""
    if q_target <= 0.0 or p <= 0.0:
        return 0.0
    if model == "linear":
        z = (q_target / q0 - rho) / p
    elif model == "cuberoot":
        z = (max(q_target / q0, 0.0) ** 3 - rho) / p
    elif model == "tanh":
        x = min(max(q_target / q0, -0.999999), 0.999999)
        z = (np.arctanh(x) - rho) / p
    else:
        raise ValueError(f"unknown model {model!r}")
    return max(z, 0.0)


def spectrum(model, lam_nm, mu, B, q0, p, rho, theta_deg, polarization="s",
             z_max=None, dz=0.1, z_factor=2.0, max_steps=500000):
    """Coupled-wave reflectivity ``R(lambda)`` for a graded model.

    Parameters
    ----------
    model : {"linear", "cuberoot", "tanh"}
        Graded inverse-period profile.
    lam_nm : array_like
        Wavelengths in nm.
    mu, B : array_like (complex)
        ``mu = mu0 - cos^2(theta)`` and the modulation amplitude ``B`` (already
        including any p-polarization factor), one value per wavelength.
    q0, p, rho : float
        Inverse-period parameters.
    theta_deg : float
        Grazing angle (only used to size the integration range when ``z_max``
        is not given).
    z_max : float, optional
        Structure depth in nm (the graded stack is cut off at ``z = z_max``).
        If ``None``, a depth covering the requested wavelength range is used.
    dz : float
        Maximum integration step in nm.
    z_factor : float
        When ``z_max`` is auto-computed, integrate to a depth where
        ``q = z_factor * k_max*sin(theta)``.
    """
    lam = np.asarray(lam_nm, dtype=float)
    mu = np.asarray(mu, dtype=complex)
    B = np.asarray(B, dtype=complex)
    del polarization  # already folded into B by the caller

    k = 2.0 * np.pi / lam

    if z_max is None:
        st = np.sin(np.deg2rad(theta_deg))
        k_sin_max = float((k * st).max())
        z_max = _z_max_from_range(model, q0, p, rho, z_factor * k_sin_max)

    z_max = max(float(z_max), 1.0)

    # resolve the oscillation at the deepest point (smallest period 2*pi/q)
    q_deep = float(qmodels.PROFILES[model](z_max, q0, p, rho))
    step = min(dz, 2.0 * np.pi / max(q_deep, 1e-9) / 8.0)

    n = int(round(z_max / step))
    if n > max_steps:
        n = max_steps
        step = z_max / n
    n = max(n, 2)

    z = np.linspace(0.0, z_max, n + 1)
    q = qmodels.PROFILES[model](z, q0, p, rho)[None, :]      # (1, nz)
    kk = k[:, None]
    mm = mu[:, None]
    bb = B[:, None]

    A = 1j * kk * kk / (2.0 * q) * (mm - q * q / (kk * kk))  # (nlam, nz)
    C = 1j * kk * kk * bb / q

    r = np.zeros(len(lam), dtype=complex)
    h = -step  # integrate backwards from z_max to 0
    for i in range(n - 1, -1, -1):
        A0, C0 = A[:, i], C[:, i]
        Ah = 0.5 * (A[:, i] + A[:, i + 1])
        Ch = 0.5 * (C[:, i] + C[:, i + 1])
        A1, C1 = A[:, i + 1], C[:, i + 1]

        k1 = -C0 - 2.0 * A0 * r - C0 * r * r
        r2 = r + 0.5 * h * k1
        k2 = -Ch - 2.0 * Ah * r2 - Ch * r2 * r2
        r3 = r + 0.5 * h * k2
        k3 = -Ch - 2.0 * Ah * r3 - Ch * r3 * r3
        r4 = r + h * k3
        k4 = -C1 - 2.0 * A1 * r4 - C1 * r4 * r4
        r = r + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    return np.abs(r) ** 2

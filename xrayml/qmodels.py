"""Inverse-period profiles ``q(z)`` and bilayer-thickness generation.

The multilayer permittivity is expanded in its first spatial harmonic
``eps(z) = mu0 + 4B cos(2 * integral_0^z q(z') dz')``. The three graded
models are distinguished by their inverse-period function ``q(z)``:

* ``tanh``     : q(z) = q0 * tanh(p*z + rho)
* ``linear``   : q(z) = q0 * (p*z + rho)
* ``cuberoot`` : q(z) = q0 * (p*z + rho)^(1/3)

The bilayer thicknesses ``d_n`` are obtained (paper Eq. 43) from the extrema
of the cosine, i.e. ``2 * integral_0^{z_n} q dz = 2*pi*n``, which is
equivalent to ``integral_0^{z_n} q dz = pi*n``.
"""

import numpy as np
from scipy.optimize import brentq


# --- profiles -----------------------------------------------------------

def q_tanh(z, q0, p, rho):
    return q0 * np.tanh(p * z + rho)


def q_linear(z, q0, p, rho):
    return q0 * (p * z + rho)


def q_cuberoot(z, q0, p, rho):
    return q0 * np.cbrt(p * z + rho)


PROFILES = {
    "tanh": q_tanh,
    "linear": q_linear,
    "cuberoot": q_cuberoot,
}


# --- analytic antiderivatives of q(z) -----------------------------------

def _F_tanh(z, q0, p, rho):
    # integral_0^z q0 tanh(pt + rho) dt
    return (q0 / p) * (np.log(np.cosh(p * z + rho)) - np.log(np.cosh(rho)))


def _F_linear(z, q0, p, rho):
    # integral_0^z q0 (pt + rho) dt
    return q0 * (0.5 * p * z * z + rho * z)


def _F_cuberoot(z, q0, p, rho):
    # integral_0^z q0 (pt + rho)^(1/3) dt
    return (3.0 * q0 / (4.0 * p)) * ((p * z + rho) ** (4.0 / 3.0)
                                     - rho ** (4.0 / 3.0))


ANTIDERIVATIVES = {
    "tanh": _F_tanh,
    "linear": _F_linear,
    "cuberoot": _F_cuberoot,
}


# --- inversions of q(z) --------------------------------------------------

def z_of_q(model, Q, q0, p, rho):
    """Depth ``z`` at which ``q(z) = Q`` (closed form for all three models).

    ``Q`` may be complex (the WKB turning points are complex). ``q`` grows
    monotonically with ``z`` for all three models.
    """
    if model == "tanh":
        return (np.arctanh(Q / q0) - rho) / p
    if model == "linear":
        return (Q / q0 - rho) / p
    if model == "cuberoot":
        return ((Q / q0) ** 3 - rho) / p
    raise ValueError(f"unknown model {model!r}")


def dz_dq(model, q, q0, p, rho):
    """Analytic ``dz/dq`` at a given inverse period ``q`` (may be complex)."""
    del rho
    if model == "tanh":
        return q0 / (p * (q0 * q0 - q * q))
    if model == "linear":
        return 1.0 / (p * q0)
    if model == "cuberoot":
        return 3.0 * q * q / (p * q0 ** 3)
    raise ValueError(f"unknown model {model!r}")


# --- layer generation ----------------------------------------------------

def layer_positions(model, q0, p, rho, n_layers):
    """Boundary positions ``z_n`` solving ``integral_0^{z_n} q dz = pi*n``.

    Returns an array ``[z_0, z_1, ..., z_n]`` with ``z_0 = 0``, in nm.
    """
    if model not in ANTIDERIVATIVES:
        raise ValueError(f"unknown model {model!r}; "
                         f"expected one of {sorted(ANTIDERIVATIVES)}")
    if p <= 0:
        raise ValueError("gradient parameter p must be > 0")
    F = ANTIDERIVATIVES[model]

    zs = [0.0]
    for n in range(1, n_layers + 1):
        target = np.pi * n
        lo = zs[-1]
        hi = lo + 1.0
        # grow the bracket until F(hi) exceeds the target
        for _ in range(200):
            if F(hi, q0, p, rho) >= target:
                break
            hi *= 2.0
        zn = brentq(lambda z: F(z, q0, p, rho) - target, lo, hi)
        zs.append(float(zn))
    return np.asarray(zs)


def layer_thicknesses(model, q0, p, rho, n_layers):
    """Bilayer thicknesses ``d_n = z_n - z_{n-1}`` in nm."""
    zs = layer_positions(model, q0, p, rho, n_layers)
    return np.diff(zs)


def profile_grid(model, q0, p, rho, z_max, n_points=500):
    """Return ``(z, q)`` arrays for plotting a q(z) profile."""
    z = np.linspace(0.0, z_max, n_points)
    return z, PROFILES[model](z, q0, p, rho)

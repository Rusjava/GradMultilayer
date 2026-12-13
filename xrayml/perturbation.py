"""First-order perturbation (distorted-wave) reflectivity.  (purtref.FOR)

Implements the first-order perturbation / distorted-wave Born approximation for
the reflection amplitude of a graded multilayer. Following ``purtref.FOR``::

    r = Fresnel
        - i B t /(2 sin th) y3^2 / (t sqrt(mu) - q(0))
        - sqrt(-i pi) B t / sin(th) y3^2 / sqrt(q'(z*)) exp(-2 i phi)

with ``t = k`` the wave number, ``z*`` the turning point ``q(z*) = t sqrt(mu)``,
``phi = integral_0^{z*} (q(z) - t sqrt(mu)) dz`` the detuning phase integral,
``q'(z*)`` the gradient of the inverse period at the turning point, and ``y3``
the surface field-enhancement factor. The first (Fresnel) term is
model-independent; only ``q(0)``, ``z*``, ``phi`` and ``q'(z*)`` depend on the
graded profile, which is how the tanh formula generalises to all three models.

Note: in ``purtref.FOR`` the phase is written ``exp(ps)`` with
``ps = 2i (t sqrt(mu) x2 - int q dz) = -2i phi`` (the trailing ``-`` in the
Fortran source is a free-form continuation character). The resulting
``exp(-2i phi)`` is the physically correct sign (the reflected wave decays with
absorption); the opposite sign would grow exponentially and is what earlier
transcriptions of the file produce.

The perturbation result is valid inside the reflectivity band and diverges
near its edges (where ``q'(z*) -> 0`` or ``t sqrt(mu) -> q(0)``); outside the
band the reflectivity is set to zero and the result clipped to ``[0, 1]``.
"""

import numpy as np

_SQRT_MINUS_I_PI = np.sqrt(-1j * np.pi)


def _q_surface(model, q0, p, rho):
    """q(0), the inverse period at the surface."""
    del p
    if model == "tanh":
        return q0 * np.tanh(rho)
    if model == "linear":
        return q0 * rho
    if model == "cuberoot":
        return q0 * np.cbrt(rho)
    raise ValueError(f"unknown model {model!r}")


def _turning_point(model, w, q0, p, rho):
    """z* solving q(z*) = w (w = t sqrt(mu))."""
    if model == "tanh":
        return np.arctanh(w / q0) / p - rho / p
    if model == "linear":
        return (w / q0 - rho) / p
    if model == "cuberoot":
        return ((w / q0) ** 3 - rho) / p
    raise ValueError(f"unknown model {model!r}")


def _phase(model, zstar, w, q0, p, rho):
    """phi = integral_0^{z*} (q(z) - w) dz."""
    if model == "tanh":
        intq = (q0 / p) * (np.log(np.cosh(p * zstar + rho))
                           - np.log(np.cosh(rho)))
    elif model == "linear":
        intq = q0 * (0.5 * p * zstar * zstar + rho * zstar)
    elif model == "cuberoot":
        intq = (3.0 * q0 / (4.0 * p)) * ((p * zstar + rho) ** (4.0 / 3.0)
                                         - rho ** (4.0 / 3.0))
    else:
        raise ValueError(f"unknown model {model!r}")
    return intq - w * zstar


def _grad_at_turn(model, w, q0, p, rho):
    """q'(z*) evaluated at the turning point (w = t sqrt(mu) = q(z*))."""
    del rho
    if model == "tanh":
        return q0 * p * (1.0 - (w / q0) ** 2)
    if model == "linear":
        return q0 * p
    if model == "cuberoot":
        return q0 * (p / 3.0) * (w / q0) ** (-2.0)
    raise ValueError(f"unknown model {model!r}")


def spectrum(model, lam_nm, mu, B, q0, p, rho, theta_deg, polarization="s"):
    """First-order perturbation reflectivity ``R(lambda)`` for a graded model.

    Parameters mirror :func:`xrayml.coupled.spectrum`; ``mu`` and ``B`` are the
    mean permittivity and modulation amplitude arrays (``B`` already including
    any p-polarization factor).
    """
    del polarization  # already folded into B by the caller

    lam = np.asarray(lam_nm, dtype=float)
    mu = np.asarray(mu, dtype=complex)
    B = np.asarray(B, dtype=complex)

    k = 2.0 * np.pi / lam
    th = np.deg2rad(theta_deg)
    st = np.sin(th)
    ct = np.cos(th)

    sqrt_mu = np.sqrt(mu)
    w = k * sqrt_mu                       # t sqrt(mu)

    s = np.sqrt(mu - ct * ct)
    fresnel = (st - s) / (st + s)
    y3 = 2.0 * st / (st + s)

    q_surf = _q_surface(model, q0, p, rho)
    zstar = _turning_point(model, w, q0, p, rho)
    phi = _phase(model, zstar, w, q0, p, rho)
    ps1 = _grad_at_turn(model, w, q0, p, rho)

    r = (fresnel
         - 1j * B * k / (2.0 * st) * y3 * y3 / (w - q_surf)
         - _SQRT_MINUS_I_PI * B * k / st * y3 * y3 / np.sqrt(ps1)
         * np.exp(-2.0j * phi))

    R = np.abs(r) ** 2

    # Zero outside the physical band (turning point inside the structure).
    q0_upper = q0 if model == "tanh" else np.inf
    in_band = (np.real(w) > q_surf) & (np.real(w) < q0_upper)
    R = np.where(in_band, R, 0.0)
    R = np.where(np.isfinite(R), R, 0.0)
    # First-order perturbation theory diverges at the band edges (q'(z*) -> 0
    # or w -> q(0)); clip to the physical range for a readable comparison curve.
    return np.clip(R, 0.0, 1.0)

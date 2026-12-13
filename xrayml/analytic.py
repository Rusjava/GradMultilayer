"""Exact analytic reflectivity for the three graded models.

Each routine returns the *complex* reflection amplitude ``r`` for a single
wavelength (specified through the wave number ``k``), so that ``R = |r|^2``.

The hyperbolic-tangent model follows ``hypergeom.f90`` verbatim (Gauss
hypergeometric function). The linear and cubic-root models follow the paper's
Eqs. (16) and (21), which are derived with ``rho = 1`` (the paper states this
is "without loss of generality"); therefore the ``rho`` offset is only
physically meaningful for the tanh model.
"""

import numpy as np
from scipy.special import hyp2f1, hyperu


def _hyp2f1(a, b, c, z):
    """Gauss 2F1 with an mpmath fallback near branch points / slow regions."""
    try:
        val = complex(hyp2f1(a, b, c, z))
    except Exception:
        val = complex(np.nan)
    if not np.all(np.isfinite([val.real, val.imag])):
        import mpmath
        val = complex(mpmath.hyp2f1(a, b, c, z))
    return val


def reflectivity_tanh(k, mu, B, q0, p, rho_offset):
    """Reflection amplitude for q(z) = q0*tanh(p*z + rho).  (hypergeom.f90)"""
    rho = float(np.tanh(rho_offset))
    rho2 = rho * rho
    t = k

    sq1 = np.sqrt(mu * mu / (B * B) / 4.0 - 1.0)
    if np.real(sq1) * np.real(mu / B) > 0.0:
        sq1 = -sq1

    sq2 = np.sqrt((mu - q0 * q0 / (t * t)) * (mu - q0 * q0 / (t * t))
                  / (B * B) / 4.0 - 1.0)
    if np.real(sq2) * np.real((mu - q0 * q0 / (t * t)) / B) > 0.0:
        sq2 = -sq2

    aa = 1.0 - 1j * (q0 + 2.0 * B * t * t / q0 * (sq1 - sq2)) / (4.0 * p)
    bb1 = 1j * (q0 - 2.0 * B * t * t / q0 * (sq1 - sq2)) / (4.0 * p)
    cc = 1.0 + 1j * t * t * B * sq2 / (p * q0)

    tmp = _hyp2f1(aa + 1, bb1 + 1, cc + 1, 1 - rho2) \
        / _hyp2f1(aa, bb1, cc, 1 - rho2)

    qq = (1j * B * t * t / q0 * sq1 * (1 - rho2)
          + p * (cc - 1) * rho2
          + 2.0 * p * aa * bb1 / cc * rho2 * (1 - rho2) * tmp)

    r = 1j * t * t * B / q0 / (1j * t * t / q0 / 2.0
                               * (q0 * q0 / (t * t) * rho2 - mu) + qq)
    return r


def reflectivity_linear(k, mu, B, q0, p, rho_offset=None):
    """Reflection amplitude for q(z) = q0*(p*z + rho), rho = 1.  (paper Eq. 16)

    The solution is expressed through the Tricomi confluent hypergeometric
    function U(a, c, y).
    """
    del rho_offset  # rho = 1 is assumed by the paper
    sq = np.sqrt(mu * mu - 4.0 * B * B)
    nu = 1j * k * k * sq / (4.0 * p * q0)
    a = 1j * k * k * (sq + mu) / (4.0 * p * q0)
    c = 2.0 * nu + 1.0
    y0 = -1j * q0 / (2.0 * p)

    ratio = hyperu(a, c, y0) / hyperu(a + 1.0, c, y0)
    r = 1j * (k * k * B / (2.0 * p * q0)) * ratio
    return r


def reflectivity_cuberoot(k, mu, B, q0, p, rho_offset=None):
    """Reflection amplitude for q(z) = q0*(p*z + rho)^(1/3).  (paper Eq. 21)"""
    del rho_offset  # rho = 1 is assumed by the paper
    alpha = 3.0j * k ** 4 * B * B / (4.0 * p * q0 ** 3)
    y0 = (3.0 * q0 / (2.0 * p)) * (1.0 - mu * k * k / (q0 * q0))

    ratio = hyperu(alpha, 0.5, -1j * y0 * y0 / 2.0) \
        / hyperu(alpha + 1.0, 1.5, -1j * y0 * y0 / 2.0)
    r = 1j * k * k * B / (q0 * q0 - mu * k * k) * ratio
    return r


#: name -> function(k, mu, B, q0, p, rho_offset) -> complex r
MODELS = {
    "tanh": reflectivity_tanh,
    "linear": reflectivity_linear,
    "cuberoot": reflectivity_cuberoot,
}


def spectrum(model, k, mu, B, q0, p, rho_offset):
    """Vectorised reflectivity ``R = |r|^2`` over wave numbers ``k``.

    ``mu`` and ``B`` are complex arrays of the same length as ``k``.
    """
    func = MODELS[model]
    k = np.asarray(k, dtype=float)
    out = np.empty_like(k)
    for i in range(k.size):
        r = func(float(k[i]), mu[i], B[i], q0, p, rho_offset)
        out[i] = np.real(r * np.conj(r))
    return out

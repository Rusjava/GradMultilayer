"""Exact analytic reflectivity for the tanh and linear graded models.

Each routine returns the *complex* reflection amplitude ``r`` for a single
wavelength (specified through the wave number ``k``), so that ``R = |r|^2``.

* ``reflectivity_tanh`` follows ``hypergeom.f90`` verbatim (Gauss 2F1).
* ``reflectivity_linear`` is the paper's Eq. (16) with the corrected parameter
  ``nu = i k^2 sqrt(mu^2 - 4B^2)/(4 p q0)`` (the PDF misprints the radical as
  ``sqrt(4 mu^2 - B^2)``) and the auxiliary function
  ``U1(a,c,y) = -e^y U(c-a, c, -y)`` (paper Eq. 14), where ``U`` is the
  standard Tricomi function.

The cubic-root model is solved in :mod:`xrayml.coupled` (numerical solution of
the coupled-wave boundary-value problem).
"""

import numpy as np

import mpmath as _mp
# The hypergeometric functions below have complex parameters with large
# imaginary parts (of order k^2/(4 p q0)); 20 digits gives accurate ratios
# without the extreme slowness of higher precision.
_mp.mp.dps = 20


def _hyp2f1(a, b, c, z):
    """Gauss 2F1 for complex parameters/argument (scipy only does real a,b,c)."""
    import mpmath
    return complex(mpmath.hyp2f1(a, b, c, z))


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

    Uses the corrected parameter ``nu = i k^2 sqrt(mu^2 - 4B^2)/(4 p q0)`` and
    the auxiliary function ``U1(a,c,y) = -e^y U(c-a, c, -y)`` (paper Eq. 14).
    The reflection amplitude is
    ``i k^2 B/(2 p q0) * U1(a,c,y0)/U1(a+1,c,y0)`` with
    ``a = i k^2 (sqrt(mu^2-4B^2) + mu)/(4 p q0)``,
    ``c = 1 + i k^2 sqrt(mu^2-4B^2)/(2 p q0)``, ``y0 = -i q0/(2 p)``.
    """
    del rho_offset  # rho = 1 is assumed by the paper
    import mpmath as mp
    k, q0, p = mp.mpf(k), mp.mpf(q0), mp.mpf(p)
    mu, B = mp.mpc(mu), mp.mpc(B)

    sq = mp.sqrt(mu * mu - 4.0 * B * B)
    a = mp.mpc(0, 1) * k * k * (sq + mu) / (4.0 * p * q0)
    c = mp.mpc(0, 1) * k * k * sq / (2.0 * p * q0) + 1.0
    y0 = -mp.mpc(0, 1) * q0 / (2.0 * p)

    # U1(a,c,y0)/U1(a+1,c,y0) = U(c-a, c, -y0) / U(c-a-1, c, -y0)
    ratio = mp.hyperu(c - a, c, -y0) / mp.hyperu(c - a - 1.0, c, -y0)
    return complex(mp.mpc(0, 1) * k * k * B / (2.0 * p * q0) * ratio)


#: name -> function(k, mu, B, q0, p, rho_offset) -> complex r
MODELS = {
    "tanh": reflectivity_tanh,
    "linear": reflectivity_linear,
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

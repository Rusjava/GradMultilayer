"""Exact analytic reflectivity for the hyperbolic-tangent graded model.

``reflectivity_tanh`` returns the *complex* reflection amplitude ``r`` for a
single wavelength (specified through the wave number ``k``), so that
``R = |r|^2``. It follows ``hypergeom.f90`` verbatim (Gauss hypergeometric
function) and is validated against the paper's figures.

The linear and cubic-root models are solved in :mod:`xrayml.coupled` (direct
numerical solution of the coupled-wave boundary-value problem), because the
paper's closed-form expressions for them (Eqs. 14, 16, 21) could not be
reproduced reliably from the PDF text layer.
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


#: name -> function(k, mu, B, q0, p, rho_offset) -> complex r
MODELS = {
    "tanh": reflectivity_tanh,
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

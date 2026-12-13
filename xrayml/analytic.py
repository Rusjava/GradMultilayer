"""Exact analytic reflectivity for the three graded models.

Each routine returns the *complex* reflection amplitude ``r`` for a single
wavelength (specified through the wave number ``k``), so that ``R = |r|^2``.

The hyperbolic-tangent model follows ``hypergeom.f90`` verbatim (Gauss
hypergeometric function) and is validated against the paper's figures.

The linear and cubic-root models follow the paper's Eqs. (12)-(21). They are
evaluated through the full reflectivity expression (paper Eq. 10) with the
boundary derivative ``b'(0)/b(0)`` obtained from the confluent-hypergeometric
/ parabolic-cylinder solution. These two models are *not* numerically
validated against a reference: the paper provides no reference implementation
for them (only the tanh model appears in its numerical experiments), and the
definition of the auxiliary function ``U1`` (Eq. 14) could not be recovered
exactly from the PDF text layer (its gamma arguments are garbled). They are
provided as a best-effort implementation using the standard Tricomi ``U``;
treat their numerical values as indicative only.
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
    """Reflection amplitude for q(z) = q0*(p*z + rho), rho = 1.

    Evaluates the full reflectivity expression (paper Eq. 10) with the
    boundary derivative b'(0)/b(0) obtained from the confluent-hypergeometric
    solution (paper Eqs. 12-15). Everything is computed in mpmath because the
    confluent hypergeometric function takes values of extremely small
    magnitude for these parameters (large imaginary parameters).
    """
    del rho_offset
    import mpmath as mp
    k, q0, p = mp.mpf(k), mp.mpf(q0), mp.mpf(p)
    mu, B = mp.mpc(mu), mp.mpc(B)

    sq = mp.sqrt(mu * mu - 4.0 * B * B)
    nu = mp.mpc(0, 1) * k * k * sq / (4.0 * p * q0)
    a = mp.mpc(0, 1) * k * k * (sq + mu) / (4.0 * p * q0)
    c = 2.0 * nu + 1.0
    y0 = -mp.mpc(0, 1) * q0 / (2.0 * p)

    U = mp.hyperu(a, c, y0)
    Uy = -a * mp.hyperu(a + 1.0, c + 1.0, y0)  # dU/dy = -a U(a+1, c+1, y)
    bpb = 2.0 * p * nu + mp.mpc(0, 1) * q0 / 2.0 \
        - mp.mpc(0, 1) * q0 * Uy / U
    denom = mp.mpc(0, 1) * (q0 * q0 - k * k * mu) / q0 - bpb
    r = mp.mpc(0, 1) * k * k * B / q0 / denom
    return complex(r)


def reflectivity_cuberoot(k, mu, B, q0, p, rho_offset=None):
    """Reflection amplitude for q(z) = q0*(p*z + rho)^(1/3), rho = 1.

    Full reflectivity expression (paper Eq. 10) from the parabolic-cylinder
    solution (paper Eqs. 17-21), computed in mpmath for the same reason as the
    linear model.
    """
    del rho_offset
    import mpmath as mp
    k, q0, p = mp.mpf(k), mp.mpf(q0), mp.mpf(p)
    mu, B = mp.mpc(mu), mp.mpc(B)

    alpha = mp.mpc(0, 3) * k ** 4 * B * B / (4.0 * p * q0 ** 3)
    s = mp.sqrt(3.0 * q0 / (2.0 * p))
    y0 = s * (1.0 - mu * k * k / (q0 * q0))
    yp0 = (2.0 * p / 3.0) * s
    x0 = -mp.mpc(0, 1) * y0 * y0 / 2.0

    U = mp.hyperu(alpha, mp.mpf(1) / 2, x0)
    Uap = mp.hyperu(alpha + 1.0, mp.mpf(3) / 2, x0)
    bpb = mp.mpc(0, 1) * y0 * yp0 * (mp.mpf(1) / 2 + alpha * Uap / U)
    denom = mp.mpc(0, 1) * (q0 * q0 - k * k * mu) / q0 - bpb
    r = mp.mpc(0, 1) * k * k * B / q0 / denom
    return complex(r)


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

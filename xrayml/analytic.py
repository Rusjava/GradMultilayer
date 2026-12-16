"""Exact analytic reflectivity for the tanh, linear and cubic-root models.

Each routine returns the *complex* reflection amplitude ``r`` for a single
wavelength (specified through the wave number ``k``), so that ``R = |r|^2``.

* ``reflectivity_tanh`` follows ``hypergeom.f90`` verbatim (Gauss 2F1).
* ``reflectivity_linear`` is the paper's Eq. (16) with the corrected parameter
  ``nu = i k^2 sqrt(mu^2 - 4B^2)/(4 p q0)`` (the PDF misprints the radical as
  ``sqrt(4 mu^2 - B^2)``) and the auxiliary function
  ``U1(a,c,y) = -e^y U(c-a, c, -y)`` (paper Eq. 14), where ``U`` is the
  standard Tricomi function.
* ``reflectivity_cuberoot`` is the paper's cubic-root case (Eqs. 17-21) with
  the corrected substitution (see its docstring).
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

    The paper writes the closed form for ``rho = 1``; the engine therefore
    fixes ``rho = 1`` for this model (see :func:`xrayml.engine.compute`).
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


def reflectivity_cuberoot(k, mu, B, q0, p, rho_offset=None):
    """Reflection amplitude for q(z) = q0*(p*z + rho)^(1/3), rho = 1.

    This is the paper's cubic-root case (Eqs. 17-21) with the substitution
    error corrected.  The PDF's Eq. (18) carries a spurious ``e^{i y^2/4}``
    factor: with ``b(z) = U(y)`` (no exponential) the coupled-wave equation
    (Eq. 8) reduces to the parabolic-cylinder (Weber) equation

        U'' + (y^2/4 - a) U = 0,     a = i/2 + 3 k^4 B^2 / (2 p q0^3),   (19)

    with the variable ``y = A ((p z + 1)^(2/3) - mu k^2 / q0^2)``,
    ``A = sqrt(3 q0 / (2 p))``.  The solution decaying as z -> +inf (Im y < 0
    along the physical path) is the Weber function

        U(y) = D_nu(y e^{i pi/4}),   nu = i a - 1/2 = -1 + 3 i k^4 B^2/(2 p q0^3).

    (The PDF's Eq. (20) ``e^{i y^2/4} U1(alpha,1/2,-i y^2/2)`` is the wrong
    branch of the same equation -- it satisfies the companion equation
    ``U'' + i y U' + 2 i alpha U = 0``, not (19).)  With the derivative
    ``D_nu'(z) = z/2 D_nu(z) - D_{nu+1}(z)`` the logarithmic derivative at the
    surface is ``b'(0)/b(0) = y'(0) e^{i pi/4} [ z0/2 - D_{nu+1}(z0)/D_nu(z0) ]``,
    ``z0 = y0 e^{i pi/4}``, and the reflection amplitude follows from the
    boundary condition (Eq. 9/10).  The result matches the matrix method.
    """
    del rho_offset  # rho = 1 is assumed by the paper
    import mpmath as mp
    k, q0, p = mp.mpf(k), mp.mpf(q0), mp.mpf(p)
    mu, B = mp.mpc(mu), mp.mpc(B)

    A = mp.sqrt(3.0 * q0 / (2.0 * p))
    e = mp.exp(mp.mpc(0, 1) * mp.pi / 4.0)          # e^{i pi/4}
    c0 = mu * k * k / (q0 * q0)
    y0 = A * (1.0 - c0)
    yp0 = (mp.mpf(2) / 3.0) * A * p                 # y'(0)
    a = mp.mpc(0, 1) / 2.0 + 3.0 * k ** 4 * B * B / (2.0 * p * q0 ** 3)
    nu = mp.mpc(0, 1) * a - mp.mpf(1) / 2.0         # = -1 + 3 i k^4 B^2/(2 p q0^3)

    z0 = y0 * e
    Dn = mp.pcfd(nu, z0)
    Dn1 = mp.pcfd(nu + 1.0, z0)
    bpb = yp0 * e * (z0 / 2.0 - Dn1 / Dn)           # b'(0)/b(0)

    D = q0 * q0 - mu * k * k
    r = mp.mpc(0, 1) * k * k * B / q0 / (mp.mpc(0, 1) * D / (2.0 * q0) - bpb)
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

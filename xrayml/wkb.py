"""WKB (quasiclassical) reflectivity.  (wkbrefl.f90, paper Eq. 36)

Implements the semiclassical reflectivity formula (paper Eq. 36) for the
graded inverse-period models. The tanh model reproduces ``wkbrefl.f90``
verbatim (closed-form turning point and phase integrals); the linear and
cubic-root models use the same Eq. 36 with the turning points from the
closed-form ``z(q)`` and the phase/action integrals evaluated numerically in
the q-domain. Reflectivity is zero outside the resonant band and clipped to
``[0, 1]``.
"""

import numpy as np
from scipy.integrate import quad

from . import qmodels


def _cq(t, h):
    """tanh(t + h) for complex t (the inverse-period function, scaled)."""
    tmp = np.exp(-2.0 * (t + h))
    return (1.0 - tmp) / (1.0 + tmp)


def _cgamma(t, q0, ro, mu, B, k):
    """Local WKB extinction coefficient (wkbrefl.f90 ``cgamma``)."""
    a = (mu - q0 * q0 * _cq(t, ro) * _cq(t, ro) / (k * k)) / (B * 2.0)
    bt = np.sqrt(a * a - 1.0)
    if np.real(a) * np.real(bt) <= 0.0:
        bt = -bt
    return B * k * k * bt / (q0 * _cq(t, ro))


def _cqa(t, q0, ro, mu, B, k):
    """A(z) = (mu - q^2/k^2) / (2B) at the (scaled) position t."""
    return (mu - _cq(t, ro) * _cq(t, ro) * q0 * q0 / (k * k)) / (B * 2.0)


def _cq1(k, mu, B, con):
    """k * sqrt(mu - 2B*w) with the branch chosen by the sign of its real part."""
    w = -1.0 if con else 1.0
    h = k * np.sqrt(mu - 2.0 * B * w)
    if np.real(h) <= 0.0:
        h = -h
    return h


def _croot(k, mu, B, q0, ro, con):
    """Fixed-point solution for the turning point (scaled position a = p*z)."""
    x0 = k * np.sqrt(np.real(mu)) / q0
    # (1-x0)/(1+x0) may be negative; the turning point is complex.
    x0 = np.log(complex((1.0 - x0) / (1.0 + x0))) / 2.0 - ro
    x1 = _cq1(k, mu, B, con)

    a = 0.0 + 0.0j
    bb = a + 1.0
    for _ in range(1000):
        bb = a
        a = -_cq(a, ro) + x1 / q0 + a
        denom = abs(a) + abs(bb)
        if denom == 0.0 or abs(abs(a) - abs(bb)) / denom < 0.005:
            break
    return a


def _csum(x1, x2, mu, B, k, q0, ro):
    """Adaptive Simpson integral of ``cgamma`` from ``x2`` to ``x1``."""
    n = 10
    s = 0.0 + 0.0j
    r = 1.0 + 0.0j
    for _ in range(200):
        h = (x1 - x2) / n
        tt = x2
        r = s
        s = _cgamma(tt, q0, ro, mu, B, k)
        for _i in range(1, n):
            tt = tt + h
            s = s + 2.0 * _cgamma(tt, q0, ro, mu, B, k)
        s = (s + _cgamma(x1, q0, ro, mu, B, k)) * h / 2.0
        n = n + 1
        denom = abs(s) + abs(r)
        if denom == 0.0 or abs(abs(s) - abs(r)) / denom < 0.02:
            break
    return s


def _assemble(a, ps, ps1):
    """Assemble the reflection amplitude from A, the phase ``ps`` and ``ps1``.

    ``r = (1 + X(a+rt)) / (a+rt + X)`` with ``X = sqrt(1 - e^{ps1}) e^{ps}`` and
    ``rt = sqrt(A^2 - 1)`` (branch chosen by the sign of the real part).

    The resonant amplitude factor is ``sqrt(1 - e^{ps1})`` = the square root of
    the barrier reflection *probability* ``1 - e^{-2 alpha}`` (ps1 = -2 alpha);
    the paper/Fortran drop the square root, which systematically distorts the
    amplitude in the small-action regime.  ``Re(ps1)`` is clipped so
    ``e^{ps1}`` does not overflow at the band centre, and the ratio is
    evaluated in whichever form keeps the exponential bounded (``e^{-ps}`` when
    ``Re(ps) > 0``, ``e^{ps}`` otherwise).
    """
    rt = np.sqrt(a * a - 1.0)
    if np.real(rt) * np.real(a) <= 0.0:
        rt = -rt
    ps1 = np.clip(np.real(ps1), -50.0, 50.0) + 1j * np.imag(ps1)

    w = np.sqrt(1.0 - np.exp(ps1))   # reflection amplitude sqrt(1 - e^{-2 alpha})
    if np.real(ps) > 0.0:
        # e^{ps} grows -> use the decaying e^{-ps}
        invX = np.exp(-ps) / w
        return (invX + (a + rt)) / (1.0 + (a + rt) * invX)
    # e^{ps} decays -> use the original form
    X = w * np.exp(ps)
    return (1.0 + X * (a + rt)) / (a + rt + X)


def reflectivity_wkb(k, mu, B, q0, p, ro):
    """Complex reflection amplitude for the WKB approximation (single k)."""
    y1 = 0.0 + 0.0j
    x2 = _croot(k, mu, B, q0, ro, False)
    ps = 2.0j * _csum(x2, y1, mu, B, k, q0, ro) / p - 1j * np.pi / 2.0

    # exact action int sqrt(-f0) dz over the two turning points (the paper's
    # Eq. (40) analytic estimate is 2x too large).
    q_lo = k * np.sqrt(mu - 2.0 * B)
    q_hi = k * np.sqrt(mu + 2.0 * B)
    alpha = _line_integral_q(
        lambda q: _gamma_q(q, k, mu, B) * qmodels.dz_dq("tanh", q, q0, p, ro),
        q_lo, q_hi)
    ps1 = -2.0 * alpha

    a = _cqa(0.0 + 0.0j, q0, ro, mu, B, k)
    return _assemble(a, ps, ps1)


# --- generic path (linear / cubic-root) -----------------------------------

def _gamma_prime_q(q, k, mu, B):
    """gamma' = sqrt(f0) = B k^2 sqrt(a^2 - 1) / q,  a = (mu - q^2/k^2)/(2B)."""
    a = (mu - q * q / (k * k)) / (2.0 * B)
    bt = np.sqrt(a * a - 1.0)
    if np.real(a) * np.real(bt) <= 0.0:
        bt = -bt
    return B * k * k * bt / q


def _gamma_q(q, k, mu, B):
    """gamma = sqrt(-f0) = B k^2 sqrt(1 - a^2) / q (real inside the band)."""
    a = (mu - q * q / (k * k)) / (2.0 * B)
    return B * k * k * np.sqrt(1.0 - a * a) / q


def _line_integral_q(func_q, q_a, q_b):
    """Integral of ``func_q(q) dq`` along the straight complex path q_a -> q_b."""
    def f(t):
        q = q_a + t * (q_b - q_a)
        return func_q(q) * (q_b - q_a)

    re = quad(lambda t: np.real(f(t)), 0.0, 1.0, limit=200)[0]
    im = quad(lambda t: np.imag(f(t)), 0.0, 1.0, limit=200)[0]
    return re + 1j * im


def reflectivity_wkb_generic(model, k, mu, B, q0, p, rho):
    """Complex WKB reflection amplitude for a general q(z) model.

    Turning points ``q = k sqrt(mu -/+ 2B)`` are found from the closed-form
    ``z(q)``; the phase ``psi = int gamma' dz`` and action ``alpha = int gamma dz``
    are evaluated as line integrals over q (avoids the q=0 branch point).

    The action is the exact ``int sqrt(-f0) dz``.  (The paper's Eq. (40)
    analytic estimate ``pi k^2 B^2 (dz/dq)/Re(mu)`` is twice this, but the
    reflectivity formula Eq. (36) requires the exact action together with the
    square-root amplitude ``sqrt(1 - e^{-2 alpha})``.)
    """
    q_surf = qmodels.PROFILES[model](0.0, q0, p, rho)
    a0 = (mu - q_surf * q_surf / (k * k)) / (2.0 * B)

    q_lo = k * np.sqrt(mu - 2.0 * B)   # near turning point q(z2)
    q_hi = k * np.sqrt(mu + 2.0 * B)   # far turning point q(z1)

    psi = _line_integral_q(
        lambda q: _gamma_prime_q(q, k, mu, B) * qmodels.dz_dq(model, q, q0, p, rho),
        q_surf, q_lo)
    alpha = _line_integral_q(
        lambda q: _gamma_q(q, k, mu, B) * qmodels.dz_dq(model, q, q0, p, rho),
        q_lo, q_hi)

    ps = 2.0j * psi - 1j * np.pi / 2.0
    ps1 = -2.0 * alpha
    return _assemble(a0, ps, ps1)


def in_band(k, q0, ro, theta_deg):
    """True where k lies inside the resonant band (wkbrefl.f90 condition)."""
    st = np.sin(np.deg2rad(theta_deg))
    lo = q0 * np.tanh(ro) / st / 0.98
    hi = q0 / st * 1.06
    return (k >= lo) & (k <= hi)


def in_band_generic(model, k, mu, q0, p, rho):
    """True where k lies inside the resonant band for a general q(z).

    Band condition (paper Eq. 32): ``q(0) <= k sqrt(Re mu) <= q(inf)``. For the
    unbounded linear/cubic-root models ``q -> inf``, so the band is one-sided.
    ``Re(mu) <= 0`` (below the critical angle) is treated as out of band.
    """
    re_mu = np.real(mu)
    q_surf = np.real(qmodels.PROFILES[model](0.0, q0, p, rho))
    w = k * np.sqrt(np.maximum(re_mu, 0.0))
    lo = q_surf / 0.98
    if model == "tanh":
        return (w >= lo) & (w <= q0 * 1.06)
    return (re_mu > 0.0) & (w >= lo)


def spectrum(k, mu, B, q0, p, ro, theta_deg=None, model="tanh"):
    """Vectorised WKB reflectivity R = |r|^2 (zero outside the band)."""
    k = np.asarray(k, dtype=float)
    out = np.zeros_like(k)
    if model == "tanh":
        band = in_band(k, q0, ro, theta_deg)
        for i in np.where(band)[0]:
            r = reflectivity_wkb(float(k[i]), mu[i], B[i], q0, p, ro)
            out[i] = np.real(r * np.conj(r))
    else:
        band = in_band_generic(model, k, mu, q0, p, ro)
        for i in np.where(band)[0]:
            r = reflectivity_wkb_generic(model, float(k[i]), mu[i], B[i],
                                         q0, p, ro)
            out[i] = np.real(r * np.conj(r))
    # The WKB amplitude diverges at the band edges (where the approximation
    # breaks down); clip to the physical range for a readable comparison curve.
    return np.clip(out, 0.0, 1.0)

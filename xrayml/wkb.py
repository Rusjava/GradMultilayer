"""WKB (quasiclassical) reflectivity for the tanh model.  (wkbrefl.f90)

Implements the semiclassical reflectivity formula (paper Eq. 36) with the
turning points, phase integrals and branch conventions of ``wkbrefl.f90``.
Reflectivity is zero outside the resonant band.
"""

import numpy as np


def _cq(t, h):
    """tanh(t + h) for complex t (the inverse-period function, scaled)."""
    tmp = np.exp(-2.0 * (t + h))
    return (1.0 - tmp) / (1.0 + tmp)


def _cqp(t):
    """1 / (1 - t^2)."""
    return 1.0 / (1.0 - t * t)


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


def reflectivity_wkb(k, mu, B, q0, p, ro):
    """Complex reflection amplitude for the WKB approximation (single k)."""
    y1 = 0.0 + 0.0j
    x2 = _croot(k, mu, B, q0, ro, False)
    y3 = k * np.sqrt(np.real(mu)) / q0
    ps = 2.0j * _csum(x2, y1, mu, B, k, q0, ro) / p - 1j * np.pi / 2.0
    ps1 = -2.0 * np.pi * k * k * B * B / mu * _cqp(y3) / p / q0

    a = _cqa(0.0 + 0.0j, q0, ro, mu, B, k)
    rt = np.sqrt(a * a - 1.0)
    if np.real(rt) * np.real(a) <= 0.0:
        rt = -rt

    # r = (1 + X*(a+rt)) / (a+rt + X)  with  X = (1 - e^{ps1}) e^{ps}.
    # e^{ps1} diverges at the band centre (y3 -> 1, where the WKB breaks down);
    # clip its exponent to keep the result finite (r -> a+rt in that limit),
    # and rewrite in terms of the decaying e^{-ps} for numerical stability.
    ps1 = np.clip(np.real(ps1), -50.0, 50.0) + 1j * np.imag(ps1)
    invX = np.exp(-ps) / (1.0 - np.exp(ps1))
    r = (invX + (a + rt)) / (1.0 + (a + rt) * invX)
    return r


def in_band(k, q0, ro, theta_deg):
    """True where k lies inside the resonant band (wkbrefl.f90 condition)."""
    st = np.sin(np.deg2rad(theta_deg))
    lo = q0 * np.tanh(ro) / st / 0.98
    hi = q0 / st * 1.06
    return (k >= lo) & (k <= hi)


def spectrum(k, mu, B, q0, p, ro, theta_deg):
    """Vectorised WKB reflectivity R = |r|^2 (zero outside the band)."""
    k = np.asarray(k, dtype=float)
    out = np.zeros_like(k)
    band = in_band(k, q0, ro, theta_deg)
    for i in np.where(band)[0]:
        r = reflectivity_wkb(float(k[i]), mu[i], B[i], q0, p, ro)
        out[i] = np.real(r * np.conj(r))
    # The WKB amplitude diverges at the band edges (where the approximation
    # breaks down); clip to the physical range for a readable comparison curve.
    return np.clip(out, 0.0, 1.0)

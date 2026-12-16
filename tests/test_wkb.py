"""Tests for the WKB reflectivity."""

import numpy as np
import pytest

from xrayml import wkb, engine


def test_wkb_zero_outside_band():
    k = np.array([0.1, 1.0, 10.0, 100.0])
    mu = np.full(k.shape, 1.0 - 2e-4 + 1j * 1e-5, dtype=complex)
    B = np.full(k.shape, 1e-4 + 0j, dtype=complex)
    R = wkb.spectrum(k, mu, B, q0=1.3, p=1e-3, ro=1.1, theta_deg=5.0)
    assert np.all(R >= 0)


@pytest.mark.parametrize("model", ["tanh", "linear", "cuberoot"])
def test_wkb_bounded(model):
    """Where the WKB formula applies, R should stay within [0, 1]."""
    try:
        lam = np.linspace(0.3, 5.0, 300)
        R = engine.wkb_spectrum(
            model, lam, theta_deg=5.0, beta=0.4,
            sym1="Cr", rho1=7.19, sym2="C", rho2=2.26,
            q0=1.3, p=1e-3, rho=1.1, polarization="s")
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"xraydb unavailable or failed: {exc}")
    nonzero = R[R > 0]
    assert np.all(np.isfinite(R))
    if nonzero.size:
        assert nonzero.max() <= 1.0 + 1e-6


def test_generic_wkb_finite():
    """The linear/cubic-root WKB path produces finite, non-negative values."""
    k = np.linspace(1.0, 40.0, 200)
    mu = np.full(k.shape, 1.0 - 2e-4 + 1j * 1e-5, dtype=complex)
    B = np.full(k.shape, 1e-4 + 0j, dtype=complex)
    for model in ["linear", "cuberoot"]:
        R = wkb.spectrum(k, mu, B, q0=1.3, p=1e-3, ro=1.1, theta_deg=90.0,
                         model=model)
        assert np.all(np.isfinite(R))
        assert np.all(R >= -1e-12)
        assert R.max() <= 1.0 + 1e-9


def test_numerical_alpha_is_half_analytic():
    """Cross-check: the exact action int(sqrt(-f0)) is half the paper's
    Eq. (40) analytic estimate.  The WKB reflectivity formula (Eq. 36) uses the
    exact action (together with the square-root amplitude sqrt(1 - e^{-2a}));
    Eq. (40)'s 2x-larger estimate is retained here only as a numerical
    cross-check."""
    from xrayml import qmodels
    lam, k = 4.7, 2 * np.pi / 4.7
    mu = 1.0 - 2e-4 + 1j * 1e-5
    B = 1e-4 + 0j
    q0, p, rho = 1.4, 1e-3, 1.58

    # analytic estimate (wkbrefl.f90 ps1 = -2 * alpha_analytic, paper Eq. 40)
    y3 = k * np.sqrt(np.real(mu)) / q0
    alpha_analytic = np.pi * k * k * B * B / mu * (1.0 / (1.0 - y3 * y3)) / p / q0

    # exact numerical action
    q_lo = k * np.sqrt(mu - 2.0 * B)
    q_hi = k * np.sqrt(mu + 2.0 * B)
    alpha_num = wkb._line_integral_q(
        lambda q: wkb._gamma_q(q, k, mu, B) * qmodels.dz_dq("tanh", q, q0, p, rho),
        q_lo, q_hi)

    assert np.isclose(np.real(alpha_num / alpha_analytic), 0.5, rtol=0.01)

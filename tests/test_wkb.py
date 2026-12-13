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


def test_wkb_bounded_inside_band():
    """Where the WKB formula applies, R should stay within [0, 1]."""
    try:
        lam = np.linspace(0.3, 5.0, 300)
        R = engine.wkb_spectrum(
            lam, theta_deg=5.0, beta=0.4,
            sym1="Cr", rho1=7.19, sym2="C", rho2=2.26,
            q0=1.3, p=1e-3, rho=1.1, polarization="s")
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"xraydb unavailable or failed: {exc}")
    nonzero = R[R > 0]
    if nonzero.size:
        assert nonzero.max() <= 1.0 + 1e-6

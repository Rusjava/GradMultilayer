"""Tests for the recursive matrix method."""

import numpy as np
import pytest

from xrayml import matrix, qmodels


def test_fresnel_polarizations():
    e1, e2 = 0.99, 0.98
    k1, k2 = np.sqrt(e1), np.sqrt(e2)
    rs = matrix._fresnel(k1, k2, e1, e2, "s")
    rp = matrix._fresnel(k1, k2, e1, e2, "p")
    assert abs(rs) <= 1
    assert abs(rp) <= 1


def test_matrix_bounded():
    lam = np.linspace(0.5, 3.0, 100)
    d = qmodels.layer_thicknesses("tanh", 1.3, 1e-3, 1.1, 100)
    try:
        from xrayml.optical import eps_pair
        eps1, eps2 = eps_pair("Cr", 7.19, "C", 2.26, lam)
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"xraydb unavailable: {exc}")
    R = matrix.reflectivity_matrix(lam, 5.0, 0.4, eps1, eps2, d, "s")
    assert np.all(np.isfinite(R))
    assert R.max() <= 1.0 + 1e-6

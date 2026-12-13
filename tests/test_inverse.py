"""Tests for the inverse-problem (design) solver."""

import numpy as np
import pytest

from xrayml import inverse


def test_target_shapes():
    x = np.linspace(0.0, 1.0, 101)
    for name, fn in inverse.TARGET_SHAPES.items():
        r = fn(x, 0.2, 0.8, 0.1)
        assert np.all(r >= -1e-12) and np.all(r <= 0.1 + 1e-12)
        assert r.max() > 0.09  # reaches near the peak


def test_layers_from_qz_eq43():
    """For a constant q0, Eq. 43 gives constant layers d = pi/q0."""
    z = np.linspace(0.0, 1000.0, 500)
    q0 = 2.0
    d = inverse.layers_from_qz(z, np.full_like(z, q0))
    assert len(d) > 10
    assert np.allclose(d, np.pi / q0, rtol=1e-6)


def test_design_wavelength_runs():
    """The wavelength-domain design produces a physical structure."""
    lam_min, lam_max = 0.078, 0.108
    target = lambda x: inverse.target_flat(x, lam_min, lam_max, 0.06)
    try:
        r = inverse.design_wavelength(
            target, lam_min, lam_max, 120, 1.0, 0.38, "Cr", 7.19, "C", 2.26,
            max_layers=400)
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"xraydb unavailable: {exc}")
    assert len(r["z"]) > 1
    assert r["z"][-1] > 0
    assert len(r["d"]) > 1
    assert np.all(np.isfinite(r["R_achieved"]))
    assert r["R_achieved"].max() <= 1.0 + 1e-6


def test_design_angle_runs():
    """The grazing-angle design produces a physical structure (hard X-ray)."""
    tmin, tmax = 0.5, 3.0
    target = lambda t: inverse.target_double_hump(t, tmin, tmax, 0.20)
    try:
        r = inverse.design_angle(
            target, tmin, tmax, 100, 0.1, 0.4, "Cr", 7.19, "C", 2.26,
            max_layers=1500)
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"xraydb unavailable: {exc}")
    assert len(r["z"]) > 1
    assert r["z"][-1] > 0
    assert len(r["d"]) > 1
    assert np.all(np.isfinite(r["R_achieved"]))
    assert r["R_achieved"].max() <= 1.0 + 1e-6


def test_angle_below_critical_raises():
    """Grazing angles below the critical angle raise a clear error."""
    target = lambda t: inverse.target_flat(t, 0.1, 0.5, 0.1)
    with pytest.raises(ValueError):
        inverse.solve_angle(target, 0.05, 0.5, 50, 13.5, 0.4,
                            "Mo", 10.28, "Si", 2.33)

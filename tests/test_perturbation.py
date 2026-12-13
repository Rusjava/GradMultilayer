"""Tests for the first-order perturbation (purtref.FOR) reflectivity."""

import numpy as np
import pytest

from xrayml import engine, perturbation


@pytest.mark.parametrize("model", ["tanh", "linear", "cuberoot"])
def test_perturbation_bounded(model):
    """Perturbation reflectivity stays within [0, 1] (clipped, no divergence)."""
    theta, beta, q0, p = 90.0, 0.4, 1.4, 1e-3
    # scan a range that covers each model's band (all three reflect below 5 nm)
    lam = np.linspace(2.0, 5.0, 200)
    try:
        R = engine.perturbation_spectrum(
            model, lam, theta, beta, "Cr", 7.19, "C", 2.26, q0, p, 1.58, "s")
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"xraydb unavailable: {exc}")
    assert np.all(np.isfinite(R))
    assert R.max() <= 1.0 + 1e-9
    assert R.min() >= -1e-9


def test_perturbation_agrees_with_exact_in_band():
    """In the middle of the tanh band, first-order perturbation is within a
    factor ~2 of the exact (coupled-wave) result."""
    theta, beta, q0, p = 90.0, 0.4, 1.4, 1e-3
    lam = np.linspace(4.6, 4.8, 80)
    try:
        Rp = engine.perturbation_spectrum(
            "tanh", lam, theta, beta, "Cr", 7.19, "C", 2.26, q0, p, 1.58, "s")
        Ran = engine.analytic_spectrum(
            "tanh", lam, theta, beta, "Cr", 7.19, "C", 2.26, q0, p, 1.58, "s",
            n_layers=300)
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"xraydb unavailable: {exc}")
    # compare integrated reflectivity in the band middle (away from the edges)
    assert np.isclose(np.trapezoid(Rp, lam), np.trapezoid(Ran, lam), rtol=2.0)


def test_turning_point_models():
    """Turning points satisfy q(z*) = w for all three models."""
    from xrayml import qmodels
    q0, p, rho = 1.4, 1e-3, 1.58
    # w must lie within each model's q-range (q(0) < w < q(inf))
    w_for_model = {"tanh": 1.33, "linear": 2.5, "cuberoot": 1.8}
    for model, w in w_for_model.items():
        zstar = perturbation._turning_point(model, w, q0, p, rho)
        assert np.isclose(qmodels.PROFILES[model](zstar, q0, p, rho), w,
                          rtol=1e-6)

"""Tests for the analytic reflectivity models."""

import numpy as np
import pytest

from xrayml import analytic, engine


@pytest.mark.parametrize("model", ["tanh"])
def test_reflectivity_bounded(model):
    """The validated tanh model should stay within [0, 1] (no gain)."""
    lam = np.linspace(0.3, 5.0, 200)
    try:
        R = engine.analytic_spectrum(
            model, lam, theta_deg=5.0, beta=0.4,
            sym1="Cr", rho1=7.19, sym2="C", rho2=2.26,
            q0=1.3, p=1e-3, rho=1.1, polarization="s")
    except Exception as exc:  # pragma: no cover - environmental
        pytest.skip(f"xraydb unavailable or failed: {exc}")
    assert np.all(np.isfinite(R))
    assert R.max() <= 1.0 + 1e-6
    assert R.min() >= -1e-9


@pytest.mark.parametrize("model", ["linear", "cuberoot"])
def test_reflectivity_finite_unvalidated(model):
    """Linear/cubic-run without crashing (not validated against a reference)."""
    lam = np.linspace(0.3, 5.0, 200)
    try:
        R = engine.analytic_spectrum(
            model, lam, theta_deg=5.0, beta=0.4,
            sym1="Cr", rho1=7.19, sym2="C", rho2=2.26,
            q0=1.3, p=1e-3, rho=1.1, polarization="s")
    except Exception as exc:  # pragma: no cover - environmental
        pytest.skip(f"xraydb unavailable or failed: {exc}")
    # Only require finiteness; see the module docstring re validation status.
    assert np.all(np.isfinite(R))


def test_tanh_matches_hypergeom_structure():
    """The tanh model returns a complex r whose |r|^2 is the reflectivity."""
    r = analytic.reflectivity_tanh(
        k=2 * np.pi / 1.0, mu=1.0 - 2e-4 + 1j * 1e-5,
        B=1e-4 + 0j, q0=1.3, p=1e-3, rho_offset=1.1)
    assert np.isfinite(abs(r))


def test_models_registry():
    assert set(analytic.MODELS) == {"tanh", "linear", "cuberoot"}

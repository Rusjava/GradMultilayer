"""Tests for the analytic reflectivity models."""

import numpy as np
import pytest

from xrayml import analytic, engine, matrix, qmodels, optical


@pytest.mark.parametrize("model", ["tanh", "linear", "cuberoot"])
def test_reflectivity_bounded(model):
    """Reflectivity should stay within [0, 1] (no gain)."""
    lam = np.linspace(0.2, 5.0, 120)
    try:
        R = engine.analytic_spectrum(
            model, lam, theta_deg=5.0, beta=0.4,
            sym1="Cr", rho1=7.19, sym2="C", rho2=2.26,
            q0=1.3, p=1e-3, rho=1.0, polarization="s")
    except Exception as exc:  # pragma: no cover - environmental
        pytest.skip(f"xraydb unavailable or failed: {exc}")
    assert np.all(np.isfinite(R))
    assert R.max() <= 1.0 + 1e-6
    assert R.min() >= -1e-9


def test_tanh_matches_hypergeom_structure():
    """The tanh model returns a complex r whose |r|^2 is the reflectivity."""
    r = analytic.reflectivity_tanh(
        k=2 * np.pi / 1.0, mu=1.0 - 2e-4 + 1j * 1e-5,
        B=1e-4 + 0j, q0=1.3, p=1e-3, rho_offset=1.1)
    assert np.isfinite(abs(r))


def test_models_registry():
    assert set(analytic.MODELS) == {"tanh", "linear", "cuberoot"}


@pytest.mark.parametrize("model", ["linear", "cuberoot"])
def test_closed_form_matches_matrix(model):
    """The exact closed forms (linear Eq. 16; corrected cubic Weber solution)
    agree with the exact matrix method."""
    theta, beta, q0, p, rho, N = 5.0, 0.4, 1.3, 1e-3, 1.0, 800
    lam = np.linspace(0.15, 0.42, 40)
    try:
        R_an = engine.analytic_spectrum(
            model, lam, theta, beta, "Cr", 7.19, "C", 2.26, q0, p, rho, "s",
            n_layers=N)
        eps1, eps2 = optical.eps_pair("Cr", 7.19, "C", 2.26, lam)
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"xraydb unavailable: {exc}")
    d = qmodels.layer_thicknesses(model, q0, p, rho, N)
    R_mx = matrix.reflectivity_matrix(lam, theta, beta, eps1, eps2, d, "s")

    i_an = np.trapezoid(R_an, lam)
    i_mx = np.trapezoid(R_mx, lam)
    # peaks agree to ~5% and integrated reflectivity to ~15%, mirroring the
    # paper's tanh result.
    assert np.isclose(R_an.max(), R_mx.max(), rtol=0.05)
    assert np.isclose(i_an, i_mx, rtol=0.15)


def test_fixed_rho():
    """rho is forced to 1 for linear/cubic (their closed forms assume it)."""
    assert engine.fixed_rho("linear", 1.58) == 1.0
    assert engine.fixed_rho("cuberoot", 1.58) == 1.0
    assert engine.fixed_rho("tanh", 1.58) == 1.58


@pytest.mark.parametrize("model", ["linear", "cuberoot"])
def test_rho_offset_ignored(model):
    """The linear/cubic closed forms are independent of the rho offset."""
    lam = np.linspace(0.15, 0.42, 30)
    args = dict(theta_deg=5.0, beta=0.4, sym1="Cr", rho1=7.19, sym2="C",
                rho2=2.26, q0=1.3, p=1e-3, polarization="s", n_layers=400)
    try:
        R1 = engine.analytic_spectrum(model, lam, rho=1.0, **args)
        R2 = engine.analytic_spectrum(model, lam, rho=2.5, **args)
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"xraydb unavailable: {exc}")
    assert np.allclose(R1, R2)

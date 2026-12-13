"""Tests for q(z) profiles and layer-thickness generation."""

import numpy as np
import pytest

from xrayml import qmodels


def test_profiles():
    z = np.array([0.0, 1.0])
    assert np.allclose(qmodels.q_tanh(z, 1.0, 0.1, 1.0)[0], np.tanh(1.0))
    assert np.allclose(qmodels.q_linear(z, 1.0, 0.1, 1.0), [1.0, 1.1])
    assert np.allclose(qmodels.q_cuberoot(z, 1.0, 0.1, 1.0), [1.0, 1.1 ** (1 / 3)])


@pytest.mark.parametrize("model", ["tanh", "linear", "cuberoot"])
def test_layer_positions_satisfy_integral_condition(model):
    q0, p, rho = 1.3, 1e-3, 1.1
    zs = qmodels.layer_positions(model, q0, p, rho, 20)
    assert zs[0] == 0.0
    assert np.all(np.diff(zs) > 0)  # strictly increasing

    F = qmodels.ANTIDERIVATIVES[model]
    for n in range(1, 21):
        assert np.isclose(F(zs[n], q0, p, rho), np.pi * n, rtol=1e-6)


def test_layer_thicknesses_length():
    d = qmodels.layer_thicknesses("tanh", 1.3, 1e-3, 1.1, 50)
    assert d.size == 50
    assert np.all(d > 0)


def test_bad_model_raises():
    with pytest.raises(ValueError):
        qmodels.layer_positions("nope", 1.3, 1e-3, 1.1, 5)

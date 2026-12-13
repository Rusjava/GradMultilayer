"""Tests for optical constants."""

import numpy as np
import pytest

from xrayml import optical


@pytest.mark.parametrize("symbol", ["Cr", "C", "Co", "Ni", "Mo", "Si", "W"])
def test_delta_beta_positive(symbol):
    """delta, beta should be real and positive (absorption) at X-ray energies."""
    lam = 1.0  # nm
    delta, beta = optical.delta_beta(symbol, 5.0, lam)
    assert delta > 0
    assert beta > 0


def test_dielectric_has_positive_imag_part():
    """The engine convention requires Im(eps) > 0 (absorption)."""
    eps = optical.dielectric("Cr", 7.19, 1.0)
    assert np.imag(eps) > 0


def test_unknown_material_raises():
    with pytest.raises(Exception):
        optical.dielectric("NotAnElement", 5.0, 1.0)


def test_material_pairs_well_formed():
    for label, (s1, r1, s2, r2) in optical.MATERIAL_PAIRS.items():
        assert isinstance(label, str)
        assert r1 > 0 and r2 > 0

"""Integrated reflectivity (replaces ``integrad.FOR``)."""

import numpy as np


def integrated_reflectivity(x, R):
    """Numerically integrate ``R`` over ``x`` (wavelength or angle)."""
    return float(np.trapezoid(np.asarray(R, dtype=float), np.asarray(x, dtype=float)))

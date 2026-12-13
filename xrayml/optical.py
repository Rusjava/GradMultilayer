"""Optical constants of materials via the ``xraydb`` package.

``xraydb`` provides the anomalous scattering components of the refractive
index from the Chantler tables (the modern successor of the Henke tables
referenced by the paper). For a pure element::

    n = 1 - delta - i*beta      (xraydb convention)

The original Fortran code instead uses ``n = 1 - delta + i*beta`` (so that
``Im(eps) > 0``, i.e. absorption), which is the convention the reflectivity
formulas in :mod:`xrayml.analytic` and :mod:`xrayml.wkb` were derived with.
We therefore flip the sign of ``beta`` here.
"""

import numpy as np

try:
    import xraydb
except ImportError as _exc:  # pragma: no cover - depends on environment
    xraydb = None
    _XRAYDB_IMPORT_ERROR = str(_exc)
else:
    _XRAYDB_IMPORT_ERROR = None


#: Preset material pairs relevant to the 0.1-10 nm range.
#: label -> (symbol1, density1 [g/cm^3], symbol2, density2 [g/cm^3])
MATERIAL_PAIRS = {
    "Cr/C":   ("Cr", 7.19,  "C",   2.26),
    "Co/C":   ("Co", 8.90,  "C",   2.26),
    "Ni/C":   ("Ni", 8.908, "C",   2.26),
    "Mo/Si":  ("Mo", 10.28, "Si",  2.33),
    "W/Si":   ("W",  19.25, "Si",  2.33),
    "W/B4C":  ("W",  19.25, "B4C", 2.52),
    "Cr/Sc":  ("Cr", 7.19,  "Sc",  2.985),
}


def require_xraydb():
    """Raise a helpful error if xraydb is not installed."""
    if xraydb is None:
        raise RuntimeError(
            "The 'xraydb' package is required for optical constants. "
            "Install it with:  pip install xraydb\n"
            f"(import failed: {_XRAYDB_IMPORT_ERROR})"
        )


def delta_beta(symbol, density, lam_nm):
    """Return ``(delta, beta)`` optical constants for a material.

    Parameters
    ----------
    symbol : str
        Element symbol or chemical formula (e.g. ``"Cr"``, ``"C"``, ``"B4C"``).
    density : float
        Mass density in g/cm^3.
    lam_nm : float or array_like
        Wavelength(s) in nm.

    Returns
    -------
    delta, beta : float or ndarray
        Optical constants in the xraydb convention ``n = 1 - delta - i*beta``
        (``beta > 0`` for absorption).
    """
    require_xraydb()
    scalar = np.ndim(lam_nm) == 0
    lam = np.atleast_1d(np.asarray(lam_nm, dtype=float))
    energy_ev = 1239.84193 / lam

    deltas = np.empty_like(lam)
    betas = np.empty_like(lam)
    for i, ev in enumerate(energy_ev):
        res = xraydb.xray_delta_beta(symbol, float(density), float(ev))
        # xraydb returns (delta, beta, [mu]); we only need the first two.
        deltas[i] = res[0]
        betas[i] = res[1]

    if scalar:
        return float(deltas[0]), float(betas[0])
    return deltas, betas


def dielectric(symbol, density, lam_nm):
    """Complex dielectric constant ``eps = n^2`` for a material.

    Uses ``n = 1 - delta + i*beta`` (so ``Im(eps) > 0`` for absorption),
    matching the convention of the original Fortran reflectivity codes.
    """
    delta, beta = delta_beta(symbol, density, lam_nm)
    n = 1.0 - delta + 1j * beta
    return n * n


def eps_pair(symbol1, density1, symbol2, density2, lam_nm):
    """Return ``(eps1, eps2)`` complex permittivities for a material pair."""
    return (dielectric(symbol1, density1, lam_nm),
            dielectric(symbol2, density2, lam_nm))

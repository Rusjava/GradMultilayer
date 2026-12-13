"""Optical constants of materials via the ``xraydb`` package.

``xraydb`` provides the anomalous scattering components of the refractive
index from the Chantler tables (the modern successor of the Henke tables
referenced by the paper). For a pure element::

    n = 1 - delta - i*beta      (xraydb convention)
    delta = (r0 lam^2 N_A rho / (2 pi A)) * (Z + f1)
    beta  = (r0 lam^2 N_A rho / (2 pi A)) * f2

where ``Z`` is the atomic number, ``f1, f2`` the anomalous scattering factors,
``A`` the atomic mass, ``rho`` the mass density, ``r0`` the classical electron
radius and ``N_A`` Avogadro's number.

The original Fortran code instead uses ``n = 1 - delta + i*beta`` (so that
``Im(eps) > 0``, i.e. absorption), which is the convention the reflectivity
formulas in :mod:`xrayml.analytic` and :mod:`xrayml.wkb` were derived with.
We therefore flip the sign of ``beta`` in :func:`dielectric`.
"""

import numpy as np

try:
    import xraydb
except ImportError as _exc:  # pragma: no cover - depends on environment
    xraydb = None
    _XRAYDB_IMPORT_ERROR = str(_exc)
else:
    _XRAYDB_IMPORT_ERROR = None

# Classical electron radius (cm) and Avogadro's number (mol^-1).
_R0_CM = 2.8179403262e-13
_N_AVOGADRO = 6.02214076e23
_HC_EV_NM = 1239.84193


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


def _is_element(symbol):
    """True if ``symbol`` is a single element (rather than a compound formula)."""
    try:
        xraydb.atomic_number(symbol)
        return True
    except Exception:
        return False


def delta_beta(symbol, density, lam_nm):
    """Return ``(delta, beta)`` optical constants for a material.

    Parameters
    ----------
    symbol : str
        Element symbol (fast path) or chemical formula (slow path, e.g. "B4C").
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
    lam = np.atleast_1d(np.asarray(lam_nm, dtype=float))
    scalar = np.ndim(lam_nm) == 0
    energy_ev = _HC_EV_NM / lam

    if _is_element(symbol):
        # Vectorised fast path for pure elements.
        Z = xraydb.atomic_number(symbol)
        A = xraydb.atomic_mass(symbol)
        f1 = xraydb.f1_chantler(symbol, energy_ev)
        f2 = xraydb.f2_chantler(symbol, energy_ev)
        # lambda in cm is lam_nm * 1e-7.
        factor = _R0_CM * _N_AVOGADRO * (lam * 1e-7) ** 2 * density \
            / (2.0 * np.pi * A)
        delta = factor * (Z + f1)
        beta = factor * f2
    else:
        # Compound formula: fall back to the (slower) material path.
        deltas = np.empty_like(lam)
        betas = np.empty_like(lam)
        for i, ev in enumerate(energy_ev):
            res = xraydb.xray_delta_beta(symbol, float(density), float(ev))
            deltas[i] = res[0]
            betas[i] = res[1]
        delta, beta = deltas, betas

    if scalar:
        return float(delta[0]), float(beta[0])
    return delta, beta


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

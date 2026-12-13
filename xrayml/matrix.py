"""Recursive Fresnel / matrix method for a multilayer stack.

Reimplements ``reflect.FOR`` and ``DREFLEC1/2/3.FOR``: the exact specular
reflectivity of a stack of bilayers, each of total thickness ``d_n`` with a
fraction ``beta`` of material 1 and ``(1 - beta)`` of material 2.
"""

import numpy as np


def _fresnel(k1, k2, e1, e2, polarization):
    """Single-interface Fresnel reflection coefficient."""
    if polarization == "s":
        return (k1 - k2) / (k1 + k2)
    # p-polarization
    return (k1 / e1 - k2 / e2) / (k1 / e1 + k2 / e2)


def reflectivity_matrix(lam_nm, theta_deg, beta, eps1, eps2, d_nm,
                        polarization="s"):
    """Specular reflectivity ``R(lambda)`` for a bilayer stack.

    Parameters
    ----------
    lam_nm : array_like
        Wavelengths in nm.
    eps1, eps2 : array_like
        Complex permittivities of the two materials at each wavelength.
    d_nm : array_like
        Bilayer thicknesses in nm (from :func:`xrayml.qmodels.layer_thicknesses`).
    """
    lam_nm = np.asarray(lam_nm, dtype=float)
    eps1 = np.asarray(eps1, dtype=complex)
    eps2 = np.asarray(eps2, dtype=complex)
    d = np.asarray(d_nm, dtype=float)
    ct = np.cos(np.deg2rad(theta_deg))

    out = np.empty_like(lam_nm)
    for j, lam in enumerate(lam_nm):
        e1 = eps1[j]
        e2 = eps2[j]
        k = 2.0 * np.pi / lam
        k1 = np.sqrt(e1 - ct * ct)
        k2 = np.sqrt(e2 - ct * ct)
        rf1 = _fresnel(k1, k2, e1, e2, polarization)
        rf2 = -rf1

        r = 0.0 + 0.0j
        # combine bilayers from the substrate (bottom) upward
        for thickness in d[::-1]:
            f1 = 2.0j * thickness * k * k1 * beta
            r1 = (rf1 + r * np.exp(f1)) / (1.0 + rf1 * r * np.exp(f1))
            f2 = 2.0j * thickness * k * k2 * (1.0 - beta)
            r = (rf2 + r1 * np.exp(f2)) / (1.0 + rf2 * r1 * np.exp(f2))
        out[j] = np.real(r * np.conj(r))
    return out

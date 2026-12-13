"""Unit-conversion helpers.

The whole core engine works in nanometres and inverse nanometres (the units
used throughout the paper), so the GUI never has to deal with the cm/Angstrom
conversions that the original Fortran code performed internally (its ``*1e8``
scalings of ``p`` and ``q0``).
"""

import numpy as np

#: Planck's constant times speed of light, in eV*nm.
HC_EV_NM = 1239.84193


def nm_to_ev(lam_nm):
    """Wavelength in nm -> photon energy in eV."""
    return HC_EV_NM / np.asarray(lam_nm, dtype=float)


def ev_to_nm(energy_ev):
    """Photon energy in eV -> wavelength in nm."""
    return HC_EV_NM / np.asarray(energy_ev, dtype=float)


def deg_to_rad(deg):
    """Angle in degrees -> radians."""
    return np.deg2rad(np.asarray(deg, dtype=float))


def wave_number(lam_nm):
    """Wave number k = 2*pi/lambda in nm^-1."""
    return 2.0 * np.pi / np.asarray(lam_nm, dtype=float)

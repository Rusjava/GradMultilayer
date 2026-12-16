"""xrayml - graded X-ray multilayer reflectivity engine.

Pure NumPy/SciPy core with no GUI dependencies. It reimplements the numerical
functionality of the Fortran suite in ``C:\\Fortran`` (see the companion paper
``JRLR_Feshchenko2022.pdf``) for the three graded inverse-period models:

* ``tanh``     : q(z) = q0 * tanh(p*z + rho)   -> Gauss hypergeometric 2F1
* ``linear``   : q(z) = q0 * (p*z + rho)       -> confluent hypergeometric U
* ``cuberoot`` : q(z) = q0 * (p*z + rho)^(1/3) -> parabolic-cylinder / U

All quantities use nanometres (nm) and inverse nanometres (nm^-1), matching
the paper's units. ``CALC.FOR`` is intentionally not reimplemented.
"""

from . import (units, optical, qmodels, analytic, wkb, matrix, integrals,
               engine, coupled, perturbation, inverse)

__version__ = "1.0.2"
__all__ = ["units", "optical", "qmodels", "analytic", "wkb", "matrix",
           "integrals", "engine", "coupled", "perturbation", "inverse"]

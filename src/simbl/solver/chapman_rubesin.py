"""Chapman-Rubesin parameter C of the similarity equations

For a perfect gas at constant pressure rho/rho_e = 1/theta, so with mu = mu(T) and
T = T_e*theta

    C = rho*mu/(rho_e*mu_e) = mu(T_e*theta) / (mu(T_e)*theta)

The first-order systems of the Falkner-Skan and Falkner-Skan-Cooke branches carry the
fluxes C f'', (C/Pr) theta' (and C g') as unknowns, so C enters them only algebraically:
the viscosity law is evaluated, never differentiated. Any viscosity law that is continuous
in T can therefore be used, also one whose derivative dmu/dT has a kink.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import NDArray

# imports only used in type annotations, not at runtime (improved performance)
if TYPE_CHECKING:
    from gas_models.transport import TransportModel

# --------------------------------------------------
# bounds that let unphysical trial states be evaluated
# --------------------------------------------------
# smallest temperature [K] at which the viscosity law is evaluated
MIN_TEMPERATURE = 1.0
# smallest theta in the density ratio and smallest C (trial states can reach theta <= 0)
MIN_RATIO = 1.0e-10


# --------------------------------------------------
# Chapman-Rubesin parameter
# --------------------------------------------------
def chapman_rubesin(theta: float, temp_edge: float, visc_model: TransportModel) -> float:
    """Chapman-Rubesin parameter C = mu(T_e theta) / (mu(T_e) theta)

    The bounds T >= MIN_TEMPERATURE, theta >= MIN_RATIO and C >= MIN_RATIO let the Newton
    iterations evaluate unphysical trial states (theta near zero or negative); they are not
    active in a physical solution.

    Args:
        theta (float): Static-temperature ratio T/T_e.
        temp_edge (float): Edge temperature T_e [K].
        visc_model (TransportModel): Viscosity model (from gas_models); only mu(T) is used.

    Returns:
        float: C.
    """
    # dimensional temperature, bounded from below for the viscosity law
    temp = max(theta * temp_edge, MIN_TEMPERATURE)

    # viscosity ratio mu/mu_e from the viscosity law
    mu_ratio = visc_model.mu(temp) / visc_model.mu(temp_edge)

    # C = (mu/mu_e) / theta, with theta and C bounded from below for trial states
    theta_bounded = max(theta, MIN_RATIO)
    c_value = max(mu_ratio / theta_bounded, MIN_RATIO)

    return c_value


def chapman_rubesin_points(
    theta: NDArray[np.float64],
    temp_edge: float,
    visc_model: TransportModel,
) -> NDArray[np.float64]:
    """C at every point of a profile; NaN where theta is not finite

    Args:
        theta (NDArray[np.float64]): theta = T/T_e at the points.
        temp_edge (float): Edge temperature T_e [K].
        visc_model (TransportModel): Viscosity model (from gas_models).

    Returns:
        NDArray[np.float64]: C at the points.
    """
    # the viscosity law takes one temperature at a time; a point that is not finite stays NaN
    c_values = np.full(len(theta), np.nan)
    for i, theta_value in enumerate(theta):
        if np.isfinite(theta_value):
            c_values[i] = chapman_rubesin(float(theta_value), temp_edge, visc_model)

    return c_values

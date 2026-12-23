"""Initial guess handling for the Falkner-Skan (2D) model

Owns:
- FS table configs (adiabatic + isothermal)
- build_y0: shooting variables --> 5-element ODE initial condition (state in flux form)
- get_initial_guess: public entry point for predictions
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from simbl.solver.lookup_table import LookupTable


# --------------------------------------------------
# build_y0: shooting variables -> ODE initial condition [f, f', C f'', theta, (C/Pr) theta']
# --------------------------------------------------
def build_y0(
    wall_bc: str,
    theta_wall: float | None,
    shooting_vars: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Build 5-element initial condition vector for FS ODE integration

    The state is [Y_0, ..., Y_4] = [f, f', C f'', theta, (C/Pr) theta'] of
    docs/theory/falkner_skan/reduction_of_order.md.

    Args:
        wall_bc (str): Wall boundary condition type: "isothermal" or "adiabatic"
        theta_wall (float or None): Wall temperature ratio T_w / T_e (isothermal only)
        shooting_vars (NDArray[np.float64]): Shooting variables [Y_2(0), theta_unknown]:
            the momentum flux C_w f''(0), then theta(0) (adiabatic) or the heat flux
            (C_w/Pr) theta'(0) (isothermal)

    Returns:
        NDArray[np.float64]: Initial conditions [Y_0(0), ..., Y_4(0)]
    """
    momentum_flux_0 = shooting_vars[0]
    theta_unknown = shooting_vars[1]

    if wall_bc == "isothermal":
        # wall temperature prescribed; the heat flux (C/Pr) theta'(0) is the shooting variable
        theta_0 = theta_wall
        heat_flux_0 = theta_unknown
    else:
        # adiabatic: zero heat flux (C/Pr) theta'(0) = 0; theta(0) is the shooting variable
        theta_0 = theta_unknown
        heat_flux_0 = 0.0

    # assemble y0 = [f(0), f'(0), C f''(0), theta(0), (C/Pr) theta'(0)] with f(0) = f'(0) = 0 (no slip)
    y0 = np.array([0.0, 0.0, momentum_flux_0, theta_0, heat_flux_0])

    return y0


# --------------------------------------------------
# get_initial_guess: public entry point for predictions
# --------------------------------------------------
def get_initial_guess(
    wall_bc: str,
    key_values: dict[str, float],
) -> NDArray[np.float64]:
    """Get initial guess for FS shooting method

    Args:
        wall_bc (str): Wall boundary condition type: "isothermal" or "adiabatic"
        key_values (dict[str, float]): Key field values for lookup (must contain all key_fields for this wall BC)

    Returns:
        NDArray[np.float64]: Predicted wall values [f''(0), theta(0) or theta'(0)]; the builder
            converts them to the unknowns of the state.
    """

    # adiabatic: key = (mach, beta, temp_edge),  values = (fpp_wall, theta_aw)
    if wall_bc == "adiabatic":
        lookup = LookupTable(
            key_fields=["mach", "beta", "temp_edge"],
            value_fields=["fpp_wall", "theta_aw"],
            default_values=[0.55, 3.0],
            fname="lookup_fs_adiabatic.json",
        )

    # isothermal: key = (mach, beta, theta_wall),  values = (fpp_wall, thetap_wall)
    elif wall_bc == "isothermal":
        lookup = LookupTable(
            key_fields=["mach", "beta", "theta_wall"],
            value_fields=["fpp_wall", "thetap_wall"],
            default_values=[0.50, 1.0],
            fname="lookup_fs_isothermal.json",
        )

    else:
        raise ValueError(f"Unknown wall_bc: {wall_bc!r}. Expected 'adiabatic' or 'isothermal'.")

    # predict shooting variables for this query point
    return lookup.predict(key_values)

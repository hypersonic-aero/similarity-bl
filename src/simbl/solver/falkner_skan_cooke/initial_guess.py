"""Initial guess handling for the Falkner-Skan-Cooke (3D) model

Owns:
- FSC adiabatic table config
- build_y0: shooting variables --> 7-element ODE initial condition (state in flux form)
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
# build_y0: shooting variables --> ODE initial condition [f, f', C f'', g, C g', S, Y_6]
# --------------------------------------------------
def build_y0(
    wall_bc: str,
    s_wall: float | None,
    shooting_vars: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Build 7-element initial condition vector for FSC ODE integration

    The state is [Y_0, ..., Y_6] = [f, f', C f'', g, C g', S, Y_6] of
    docs/theory/falkner_skan_cooke/reduction_of_order.md. At the wall f' = g = 0, so the
    energy flux is Y_6(0) = (C_w/Pr) S'(0).

    Args:
        wall_bc (str): Wall boundary condition type: "isothermal" or "adiabatic".
        s_wall (float or None): Wall total-enthalpy ratio S_w = (T_w/T_e)/(1 + lambda) (isothermal only).
        shooting_vars (NDArray[np.float64]): Shooting variables [Y_2(0), Y_4(0), s_unknown]: the
            momentum fluxes C_w f''(0) and C_w g'(0), then S(0) (adiabatic) or Y_6(0) (isothermal).

    Returns:
        NDArray[np.float64]: Initial conditions [Y_0(0), ..., Y_6(0)].
    """
    momentum_flux_0 = shooting_vars[0]
    crossflow_flux_0 = shooting_vars[1]
    s_unknown = shooting_vars[2]

    if wall_bc == "isothermal":
        # Wall temperature prescribed (S_w); the energy flux Y_6(0) is the shooting variable
        s_ratio_0 = s_wall
        energy_flux_0 = s_unknown
    else:
        # Adiabatic: zero heat flux Y_6(0) = 0; S(0) is the shooting variable
        s_ratio_0 = s_unknown
        energy_flux_0 = 0.0

    # assemble y0 = [f(0), f'(0), C f''(0), g(0), C g'(0), S(0), Y_6(0)], with
    # f(0) = f'(0) = g(0) = 0 (no slip)
    y0 = np.array([0.0, 0.0, momentum_flux_0, 0.0, crossflow_flux_0, s_ratio_0, energy_flux_0])

    return y0


# --------------------------------------------------
# get_initial_guess: public entry point for predictions
# --------------------------------------------------
def get_initial_guess(
    wall_bc: str,
    key_values: dict[str, float],
) -> NDArray[np.float64]:
    """Get initial guess for FSC shooting method

    An adiabatic wall with psi_p > 0 is looked up in the swept adiabatic table. An isothermal
    wall, and any wall at psi_p = 0, starts from the planar (Falkner-Skan) table, with a
    default g'(0).

    Args:
        wall_bc (str): Wall boundary condition type: "isothermal" or "adiabatic".
        key_values (dict[str, float]): Key field values for lookup (must contain all key_fields for this wall BC).

    Returns:
        NDArray[np.float64]: Predicted wall values [f''(0), g'(0), theta(0) or theta'(0)]; the
            builder converts them to the unknowns of the state.

    Raises:
        ValueError: If wall_bc is neither "adiabatic" nor "isothermal".
    """

    # validate inputs
    if wall_bc not in ("adiabatic", "isothermal"):
        raise ValueError(f"Unknown wall_bc: {wall_bc!r}. Expected 'adiabatic' or 'isothermal'.")

    # adiabatic wall with sweep: key = (mach, beta, psi_p, temp_edge),
    # values = (fpp_wall, gp_wall, theta_aw)
    if wall_bc == "adiabatic" and key_values.get("psi_p", None) != 0.0:
        lookup = LookupTable(
            key_fields=["mach", "beta", "psi_p", "temp_edge"],
            value_fields=["fpp_wall", "gp_wall", "theta_aw"],
            default_values=[0.55, 0.55, 3.0],
            fname="lookup_fsc_adiabatic.json",
        )
        guess = lookup.predict(key_values)

    # isothermal wall, and any wall at psi_p = 0: bootstrap from the Falkner-Skan lookup table
    # (FSC at psi_p = 0 reduces to FS in the streamwise and energy fields). The FSC adiabatic
    # table's entries at psi_p = 0 have g'(0) zero to 4e-9, not the wall value of the
    # decoupled crossflow equation, and simbl ships no isothermal FSC table. The crossflow
    # shooting variable g'(0) therefore gets a default, since crossflow decouples.
    else:
        from simbl.solver.falkner_skan.initial_guess import (
            get_initial_guess as fs_get_initial_guess,
        )

        # FS keys are a subset of FSC keys (no psi_p)
        fs_key_values = {k: v for k, v in key_values.items() if k != "psi_p"}
        # FS predict returns [fpp_wall, theta_aw] (adiabatic) or [fpp_wall, thetap_wall] (isothermal)
        fs_guess = fs_get_initial_guess(wall_bc, fs_key_values)
        # build the 3-element FSC guess: [fpp_wall, gp_wall, theta_aw or thetap_wall]
        # default gp_wall = 0.5 (consistent with low-sweep typical values)
        guess = np.array([fs_guess[0], 0.5, fs_guess[1]])

    return guess

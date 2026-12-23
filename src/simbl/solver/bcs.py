"""Wall boundary condition types

Defines the valid wall boundary condition types used internally
by the solver. Users specify wall_bc as a plain string
("isothermal" or "adiabatic") on SimilarityInputs.

Isothermal wall
    Known:   theta(0) = T_w / T_e
    Unknown: theta'(0)  -> shooting variable

Adiabatic wall
    Known:   theta'(0) = 0  (zero heat flux)
    Unknown: theta(0)   -> shooting variable
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

from enum import StrEnum
from typing import TYPE_CHECKING

# imports only used in type annotations, not at runtime (improved performance)
# avoids circular imports between solver modules
if TYPE_CHECKING:
    from simbl.solver.inputs import SimilarityInputs

# valid wall BC type strings (for validation)
VALID_WALL_BC_TYPES = {"isothermal", "adiabatic"}


# --------------------------------------------------
# wall boundary condition type enum (internal use)
# --------------------------------------------------
class WallBCType(StrEnum):
    """Wall boundary condition types (internal)"""

    ISOTHERMAL = "isothermal"
    ADIABATIC = "adiabatic"


# --------------------------------------------------
# initial guess of the temperature unknown at the wall
# --------------------------------------------------
def theta_unknown_guess(
    wall_bc: str,
    initial_theta_wall: float | None,
    initial_thetap_wall: float | None,
) -> float | None:
    """Return the user's guess for the temperature unknown at the wall, checked against the wall type

    The unknown is theta(0) = T_w/T_e at an adiabatic wall and theta'(0) at an isothermal wall.

    Args:
        wall_bc (str): "adiabatic" or "isothermal".
        initial_theta_wall (float or None): Guess for theta(0); adiabatic walls only.
        initial_thetap_wall (float or None): Guess for theta'(0); isothermal walls only.

    Returns:
        float or None: The guess that fits the wall type, or None.

    Raises:
        ValueError: if the guess that does not fit the wall type is given.
    """
    # validate inputs: each wall type fixes one of theta(0), theta'(0), so the guess for it is an error
    if wall_bc == "adiabatic" and initial_thetap_wall is not None:
        raise ValueError(
            "initial_thetap_wall is a guess for theta'(0), which an adiabatic wall fixes at 0; "
            "use initial_theta_wall for the guess of theta(0) = T_w/T_e."
        )
    if wall_bc == "isothermal" and initial_theta_wall is not None:
        raise ValueError(
            "initial_theta_wall is a guess for theta(0), which an isothermal wall fixes at T_w/T_e; "
            "use initial_thetap_wall for the guess of theta'(0)."
        )

    # select the guess that fits the wall type
    if wall_bc == "adiabatic":
        theta_unknown = initial_theta_wall
    else:
        theta_unknown = initial_thetap_wall

    return theta_unknown


# --------------------------------------------------
# adiabatic-wall temperature estimate
# --------------------------------------------------
def theta_aw_estimate(problem: SimilarityInputs) -> float:
    """Laminar recovery estimate Theta_aw = 1 + sqrt(Pr) * lambda, lambda = (gamma-1)/2 M_e^2

    The recovery factor of a laminar boundary layer is r = sqrt(Pr) (Pr^(1/3) is the
    turbulent value). Used for initial guesses only.

    Args:
        problem (SimilarityInputs): Physics specification.

    Returns:
        float: Estimate of T_aw/T_e.
    """
    # compute Theta_aw = 1 + r * lambda with the laminar recovery factor r = sqrt(Pr)
    theta_aw = 1.0 + problem.prandtl**0.5 * (problem.gamma - 1.0) / 2.0 * problem.mach_edge**2

    return theta_aw

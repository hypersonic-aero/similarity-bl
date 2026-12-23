"""Tests that a piecewise viscosity law is solved, with mu(T) alone.

The law is gas_models' Sutherland law with a low-temperature linear branch
("sutherland_low_temp"), with every parameter given here rather than taken from the model's
defaults: mu = c2 T_1 below T_1 = 40 K, mu = c2 T from T_1 to T_2 = 110.4 K, and
Sutherland's law c1 T^1.5/(T + S) above (c1 = 1.458e-6, S = 110.4 K). With
c2 = c1 sqrt(T_2)/(T_2 + S) mu is continuous at T_2. Since T_2 = S, where mu/T of
Sutherland's law is largest, the line c2 T is tangent to Sutherland's law there: dmu/dT is
continuous at T_2 as well, and only d2mu/dT2 jumps. The law's kink in dmu/dT is at T_1,
where dmu/dT steps from 0 to c2; these cases stay above T_1. The model given to the solver
has mu(T) only, no dmu/dT, so a solve that needs the derivative fails.

Each case crosses T_2 inside the layer. The reference values come from an independent
two-domain Chebyshev collocation solution of the same equations with the same law, with the
domains joined where T = T_2 (48/64, 64/96 and 96/128 nodes agree to 5e-12).
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import pytest
from gas_models.transport import get_transport_model

from simbl import SimilarityInputs, SolverOptions, solve_similarity

# --------------------------------------------------
# the law: mu and dmu/dT continuous at T_2 = S, every parameter explicit
# --------------------------------------------------
# Sutherland coefficient c1 [kg/(m s K^0.5)]
SUTHERLAND_C1 = 1.458e-6
# Sutherland constant S [K]
SUTHERLAND_S = 110.4
# lower switch temperature T_1 [K]: constant mu below, linear branch above
LOW_TEMPERATURE = 40.0
# upper switch temperature T_2 [K]: linear branch below, Sutherland's law above
KINK_TEMPERATURE = 110.4
# slope c2 [kg/(m s K)] of the linear branch for which mu is continuous at T_2
LINEAR_C2 = SUTHERLAND_C1 * KINK_TEMPERATURE**0.5 / (KINK_TEMPERATURE + SUTHERLAND_S)


class ViscosityOnly:
    """gas_models' SutherlandLowTemp with the continuous c2, offering mu(T) and nothing else."""

    def __init__(self) -> None:
        # every parameter of the law given, none from the model's defaults
        self._model = get_transport_model(
            "sutherland_low_temp",
            c1=SUTHERLAND_C1,
            c2=LINEAR_C2,
            S=SUTHERLAND_S,
            T1=LOW_TEMPERATURE,
            T2=KINK_TEMPERATURE,
        )

    def mu(self, temp: float) -> float:
        """Dynamic viscosity [Pa s] at temperature temp [K]."""
        return self._model.mu(temp)


# --------------------------------------------------
# cases on both sides of T_2
# --------------------------------------------------
# (equations, psi_p, M_e, beta, T_e, T_w or None) -> reference (f''(0), Theta_w or Theta'(0), g'(0))
CASES = {
    # adiabatic wall above T_2 (T_w = 222.5 K), edge below (T_e = 60 K)
    ("falkner_skan", 0.0, 4.0, 0.0, 60.0, None): (0.4911363885, 3.708935551, None),
    # cold wall below T_2 (T_w = 80 K), edge above (T_e = 220 K)
    ("falkner_skan", 0.0, 2.0, 0.0, 220.0, 80.0): (0.4497498051, 0.5260978003, None),
    # swept, with a pressure gradient: adiabatic wall at 149.5 K, edge at 60 K
    ("falkner_skan_cooke", 45.0, 3.0, 0.5, 60.0, None): (1.446684063, 2.491106994, 0.6012014768),
}


def _case_id(case: tuple) -> str:
    """Test id of a case: its parameters joined by '-'."""
    parts = []
    for value in case:
        parts.append(str(value))
    case_id = "-".join(parts)

    return case_id


@pytest.mark.parametrize("case", list(CASES), ids=_case_id)
def test_kinked_law_matches_the_reference(case: tuple) -> None:
    """Default options converge with a mu-only model and agree with the reference to 1e-6."""
    equations, psi_p, mach, beta, temp_edge, temp_wall = case
    if temp_wall is None:
        wall = {"wall_bc": "adiabatic"}
    else:
        wall = {"wall_bc": "isothermal", "temp_wall": temp_wall}
    inputs = SimilarityInputs(mach_edge=mach, temp_edge=temp_edge, beta=beta, psi_p=psi_p, **wall)

    # solve with the model that has no dmu/dT
    solution, result = solve_similarity(
        inputs, SolverOptions(equations=equations), visc_model=ViscosityOnly()
    )
    assert result.converged, result.stop_reason

    # check the wall values against the reference
    fpp0, theta_value, gp0 = CASES[case]
    if temp_wall is None:
        value = solution.theta[0]
    else:
        value = solution.thetap[0]
    assert solution.fpp[0] == pytest.approx(fpp0, abs=1e-6)
    assert value == pytest.approx(theta_value, abs=1e-6)
    if gp0 is not None:
        assert solution.gp[0] == pytest.approx(gp0, abs=1e-6)

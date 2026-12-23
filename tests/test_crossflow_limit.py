"""Tests that falkner_skan_cooke is continuous in psi_p at psi_p = 0.

At psi_p = 0 the crossflow g solves its decoupled equation with g(inf) = 1, as for psi_p > 0, so
g is the limit of the swept crossflow profile for psi_p -> 0, and f and theta are those of the
falkner_skan branch.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import pytest

from simbl import SimilarityInputs, solve_similarity
from simbl.solver.options import SolverOptions

# --------------------------------------------------
# cases: an adiabatic flat plate, a cooled wall with favourable and with adverse pressure gradient
# --------------------------------------------------
CASES = {
    "adiabatic_flat_plate": {"mach_edge": 0.5, "temp_edge": 220.0, "wall_bc": "adiabatic"},
    "isothermal_favourable": {
        "mach_edge": 4.0,
        "temp_edge": 220.0,
        "beta": 0.5,
        "wall_bc": "isothermal",
        "temp_wall": 220.0,
    },
    "adiabatic_adverse": {
        "mach_edge": 2.0,
        "temp_edge": 80.0,
        "beta": -0.05,
        "wall_bc": "adiabatic",
    },
}


# --------------------------------------------------
# g'(0) at psi_p = 0 is the limit of g'(0) for psi_p -> 0
# --------------------------------------------------
@pytest.mark.parametrize("case", list(CASES), ids=list(CASES))
def test_crossflow_continuous_at_psi_p_zero(case: str) -> None:
    """g'(0) at psi_p = 0 equals g'(0) at psi_p = 1e-6, 1e-7 and 1e-8, and g(eta_max) = 1."""
    # solve at psi_p = 0
    options = SolverOptions(equations="falkner_skan_cooke")
    solution, result = solve_similarity(SimilarityInputs(psi_p=0.0, **CASES[case]), options)
    assert result.converged, result.stop_reason
    assert solution.g[-1] == pytest.approx(1.0, abs=1e-8)

    # compare g'(0) with small positive psi_p; the solves agree to their Newton tolerance
    for psi_p in (1e-6, 1e-7, 1e-8):
        swept_solution, swept_result = solve_similarity(
            SimilarityInputs(psi_p=psi_p, **CASES[case]), options
        )
        assert swept_result.converged, swept_result.stop_reason
        assert solution.gp[0] == pytest.approx(swept_solution.gp[0], abs=1e-8)


# --------------------------------------------------
# f and theta at psi_p = 0 are those of the planar branch
# --------------------------------------------------
@pytest.mark.parametrize("case", list(CASES), ids=list(CASES))
def test_streamwise_and_energy_unchanged_at_psi_p_zero(case: str) -> None:
    """f''(0), theta(0) and theta'(0) at psi_p = 0 equal those of falkner_skan."""
    # solve both branches
    inputs = SimilarityInputs(psi_p=0.0, **CASES[case])
    swept_solution, _ = solve_similarity(inputs, SolverOptions(equations="falkner_skan_cooke"))
    planar_solution, _ = solve_similarity(inputs, SolverOptions(equations="falkner_skan"))

    # compare the wall values to the Newton tolerance
    assert swept_solution.fpp[0] == pytest.approx(planar_solution.fpp[0], abs=1e-7)
    assert swept_solution.theta[0] == pytest.approx(planar_solution.theta[0], abs=1e-7)
    assert swept_solution.thetap[0] == pytest.approx(planar_solution.thetap[0], abs=1e-7)


# --------------------------------------------------
# on the flat plate g = f'
# --------------------------------------------------
def test_crossflow_equals_streamwise_velocity_on_flat_plate() -> None:
    """For beta = 0, g and f' solve the same equation with the same boundary conditions, so g'(0) = f''(0)."""
    inputs = SimilarityInputs(psi_p=0.0, **CASES["adiabatic_flat_plate"])
    solution, _ = solve_similarity(inputs, SolverOptions(equations="falkner_skan_cooke"))
    assert solution.gp[0] == pytest.approx(solution.fpp[0], abs=1e-8)

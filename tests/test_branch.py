"""Tests that a solution with beta < 0 is returned on the branch connected to beta = 0.

For beta < 0 the equations can have two solutions: the attached one, on the branch that
continues to the flat plate, and one with reverse flow near the wall. The case is a cooled
swept wall in an adverse pressure gradient (falkner_skan_cooke, psi_p = 45 deg, M_e = 6,
beta = -0.05, T_e = 220 K, T_w/T_aw = 0.2) that has both: f''(0) = 0.18360 (attached) and
f''(0) = -0.05908 (reverse flow). The attached value agrees with an independent Chebyshev
collocation solution, 0.1836024579.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import warnings

import numpy as np
import pytest
from gas_models.transport import get_transport_model

from simbl import SimilarityInputs, SolverOptions, solve_similarity
from simbl.solver.falkner_skan_cooke.builder import build_solver_problem
from simbl.solver.shooting import ShootingResult, profile_result, shooting_method

# --------------------------------------------------
# the case and its two solutions
# --------------------------------------------------
# T_w = 0.2 T_aw, with T_aw = 1545.9 K of the adiabatic flat plate at the same edge state
INPUTS = SimilarityInputs(
    mach_edge=6.0,
    temp_edge=220.0,
    beta=-0.05,
    psi_p=45.0,
    wall_bc="isothermal",
    temp_wall=309.18,
)
OPTIONS = SolverOptions(equations="falkner_skan_cooke")
# f''(0) of the attached solution (independent collocation solution)
ATTACHED_FPP = 0.1836024579
# wall values [f''(0), g'(0), theta'(0)] near the reverse-flow solution
REVERSE_FLOW_GUESS = {"initial_fpp": -0.059, "initial_gp": 0.22, "initial_thetap_wall": 1.16}


def _reverse_flow_solution() -> ShootingResult:
    """The reverse-flow solution, by single shooting from wall values near it, reported as
    solve_similarity reports a result (profile and wall values)."""
    visc_model = get_transport_model(
        INPUTS.viscosity_model, **(INPUTS.viscosity_model_kwargs or {})
    )
    solver_problem = build_solver_problem(INPUTS, visc_model, **REVERSE_FLOW_GUESS)
    shot = shooting_method(solver_problem, OPTIONS)
    reverse_flow = profile_result(shot, solver_problem)

    return reverse_flow


# --------------------------------------------------
# a start that leads to the reverse-flow solution returns the attached one
# --------------------------------------------------
def test_reverse_flow_start_returns_attached_solution() -> None:
    """From the reverse-flow profile and wall values, simbl returns the attached solution."""
    # the start: the reverse-flow solution itself, with f''(0) < 0
    reverse_flow = _reverse_flow_solution()
    assert reverse_flow.converged
    assert reverse_flow.shooting_vars[0] == pytest.approx(-0.05908, abs=1e-5)

    # solve from it: the direct solve finds the reverse-flow solution again, the check replaces it
    solution, result = solve_similarity(
        INPUTS, OPTIONS, initial_profile=reverse_flow, **REVERSE_FLOW_GUESS
    )
    assert result.converged, result.stop_reason
    assert solution.fpp[0] == pytest.approx(ATTACHED_FPP, abs=1e-6)

    # the record: the direct solution is on another branch, the forward path reached the case
    branch = result.branch
    assert branch["check"] == "beta_continuation"
    assert branch["connected"] is False
    assert branch["direct_shooting_vars"][0] == pytest.approx(-0.05908, abs=1e-5)
    assert branch["forward"][-1]["reached"] == -0.05
    assert branch["forward_difference"] > 0.1
    assert result.continuation == branch["forward"]
    assert result.attempts[-1]["stage"] == "branch_check"


# --------------------------------------------------
# a direct solution on the connected branch is returned unchanged
# --------------------------------------------------
def test_direct_attached_solution_is_confirmed() -> None:
    """The default solve finds the attached solution directly; the forward path confirms it."""
    solution, result = solve_similarity(INPUTS, OPTIONS)
    assert result.converged, result.stop_reason
    assert solution.fpp[0] == pytest.approx(ATTACHED_FPP, abs=1e-6)

    # the returned solution is the direct one, not the end of the forward path
    branch = result.branch
    assert branch["connected"] is True
    assert branch["confirmed_by"] == "forward"
    assert branch["backward"] is None
    assert branch["forward_difference"] <= 1e-4
    np.testing.assert_array_equal(result.shooting_vars, branch["direct_shooting_vars"])
    assert result.continuation is None


# --------------------------------------------------
# the backward path confirms when the forward path stops short
# --------------------------------------------------
def test_backward_path_confirms_when_forward_stops_short() -> None:
    """With three continuation steps per path, the forward path stops at 3/4 of the way to beta
    (flat plate, beta/4, 3 beta/4); the backward path from the direct solution meets it there."""
    options = SolverOptions(equations="falkner_skan_cooke", max_continuation_steps=3)
    solution, result = solve_similarity(INPUTS, options)
    assert result.converged, result.stop_reason
    assert solution.fpp[0] == pytest.approx(ATTACHED_FPP, abs=1e-6)

    # the record: forward stopped short, backward compared at 3 beta/4
    branch = result.branch
    assert branch["connected"] is True
    assert branch["confirmed_by"] == "backward"
    assert branch["forward_difference"] is None
    assert branch["backward"][-1]["end"] == pytest.approx(0.75 * INPUTS.beta, abs=1e-15)
    assert branch["backward_difference"] <= 1e-4
    np.testing.assert_array_equal(result.shooting_vars, branch["direct_shooting_vars"])


# --------------------------------------------------
# a direct solution that cannot be confirmed is not returned as converged
# --------------------------------------------------
def test_unconfirmed_solution_is_not_converged() -> None:
    """With one continuation step allowed, neither path reaches its end: other_branch, NaN, warning."""
    options = SolverOptions(equations="falkner_skan_cooke", max_continuation_steps=1)
    with pytest.warns(UserWarning, match="other_branch"):
        solution, result = solve_similarity(INPUTS, options)
    assert not result.converged
    assert result.stop_reason == "other_branch"
    assert result.branch["connected"] is False
    assert np.all(np.isnan(solution.fpp))


# --------------------------------------------------
# beta >= 0 needs no check
# --------------------------------------------------
def test_no_branch_check_for_beta_zero() -> None:
    """For beta = 0 the result has no branch record and no check attempt."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _, result = solve_similarity(SimilarityInputs(mach_edge=2.0, temp_edge=220.0, beta=0.0))
    assert result.branch is None
    stages = []
    for attempt in result.attempts:
        stages.append(attempt["stage"])
    assert "branch_check" not in stages

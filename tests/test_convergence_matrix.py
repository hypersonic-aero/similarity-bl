"""A subset of the convergence matrix: plain calls with default options converge

Each case is solved with ``solve_similarity(inputs, SolverOptions(equations=...))`` and
compared with an independent collocation solution of the same equations (scipy solve_bvp,
tolerance 1e-9, eta_max = 14, unchanged to 1e-9 at eta_max = 20); g'(0) at psi_p = 0 comes
from an independent Chebyshev collocation solution (96 and 128 nodes agree to 1e-14).
Pr = 0.72, Sutherland.
The isothermal wall temperatures are T_w/T_aw = 0.2 or 0.5 of the adiabatic wall
temperature of the same case, or T_w = T_e. The subset holds the cases that single
shooting cannot solve: multiple shooting (hot layers with beta > 0, cold walls at M_e = 6)
and continuation (a beta leg; a wall-temperature and a beta leg), and one case without a
solution. Each case is solved once per test session.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from functools import cache

import numpy as np
import pytest

from simbl import SimilarityInputs, SolverOptions, solve_similarity
from simbl.solver.falkner_skan.solution import FalknerSkanSolution
from simbl.solver.falkner_skan_cooke.solution import FalknerSkanCookeSolution
from simbl.solver.shooting import ShootingResult

# (equations, psi_p, M_e, beta, T_e, T_w or None) -> (f''(0), Theta_w or Theta'(0), g'(0))
CASES = {
    ("falkner_skan", 0.0, 0.5, 0.5, 80.0, 80.0): (0.9288877831701894, 0.019623020372308918, 0.0),
    ("falkner_skan", 0.0, 1.0, -0.05, 80.0, 18.727567494726824): (
        0.5966325175520155,
        0.5225085004174046,
        0.0,
    ),
    ("falkner_skan", 0.0, 2.0, 0.5, 220.0, None): (1.2225083502395724, 1.6501394763283577, 0.0),
    ("falkner_skan_cooke", 45.0, 2.0, 0.5, 220.0, 183.28185646721133): (
        0.887631232164073,
        0.38872125411560987,
        0.5248897776153097,
    ),
    ("falkner_skan_cooke", 45.0, 4.0, -0.05, 220.0, None): (
        0.18756637364163903,
        3.7010231827796236,
        0.48744402849198454,
    ),
    ("falkner_skan_cooke", 0.0, 4.0, 0.5, 220.0, 220.0): (
        0.9744944332433596,
        1.2554567143576172,
        0.5402327515430372,
    ),
    ("falkner_skan", 0.0, 6.0, 0.0, 220.0, 309.1801919170412): (
        0.4531519851195933,
        2.2947435174227993,
        0.0,
    ),
    ("falkner_skan", 0.0, 4.0, 1.0, 80.0, None): (2.368119713416616, 3.4988280515996397, 0.0),
    ("falkner_skan_cooke", 45.0, 6.0, 1.0, 80.0, 267.56032416054614): (
        2.455167991822688,
        2.155776706946548,
        0.6995847535059022,
    ),
    ("falkner_skan", 0.0, 6.0, 1.0, 220.0, 220.0): (1.2810954534909322, 2.9370623217198903, 0.0),
}

CONTINUED = ("falkner_skan", 0.0, 4.0, 1.0, 80.0, None)
WALL_AND_BETA = ("falkner_skan", 0.0, 6.0, 1.0, 220.0, 220.0)
NO_SOLUTION = ("falkner_skan", 0.0, 6.0, -0.05, 80.0, 80.0)


@cache
def _solve(
    equations: str,
    psi_p: float,
    mach: float,
    beta: float,
    temp_edge: float,
    temp_wall: float | None,
) -> tuple[FalknerSkanSolution | FalknerSkanCookeSolution, ShootingResult]:
    if temp_wall is None:
        wall = {"wall_bc": "adiabatic"}
    else:
        wall = {"wall_bc": "isothermal", "temp_wall": temp_wall}
    inputs = SimilarityInputs(mach_edge=mach, temp_edge=temp_edge, beta=beta, psi_p=psi_p, **wall)
    solution, result = solve_similarity(inputs, SolverOptions(equations=equations))

    return solution, result


def _case_id(case: tuple) -> str:
    """Test id of a case: its parameters joined by '-'."""
    parts = []
    for value in case:
        parts.append(str(value))
    case_id = "-".join(parts)

    return case_id


@pytest.mark.parametrize("case", list(CASES), ids=_case_id)
def test_matrix_case_converges_to_the_reference(case: tuple) -> None:
    """Default options converge, and agree with the independent solution to 1e-5."""
    solution, result = _solve(*case)
    assert result.converged, result.stop_reason
    fpp0, theta_value, gp0 = CASES[case]
    value = solution.theta[0] if case[-1] is None else solution.thetap[0]
    got = [solution.fpp[0], value]
    want = [fpp0, theta_value]
    # the swept branch also has g'(0)
    if case[0] == "falkner_skan_cooke":
        got.append(solution.gp[0])
        want.append(gp0)
    np.testing.assert_allclose(got, want, rtol=0.0, atol=1e-5)


def test_continuation_is_reported() -> None:
    """Cases that need continuation say so in the result, leg by leg."""
    _, result = _solve(*CONTINUED)
    assert result.converged
    assert [leg["parameter"] for leg in result.continuation] == ["beta"]
    assert result.continuation[-1]["reached"] == 1.0
    _, result = _solve(*WALL_AND_BETA)
    assert result.converged
    assert [leg["parameter"] for leg in result.continuation] == ["theta_wall", "beta"]
    assert result.continuation[0]["reached"] == pytest.approx(220.0 / 220.0, abs=1e-12)


def test_case_without_solution_does_not_converge() -> None:
    """M_e = 6, beta = -0.05, T_w = T_e = 80 K: the attached branch ends at beta = -0.047005
    (independent solution with beta as unknown), so the beta leg stops short of -0.05."""
    with pytest.warns(UserWarning, match="no converged solution"):
        solution, result = _solve.__wrapped__(*NO_SOLUTION)
    assert not result.converged
    assert result.stop_reason == "continuation_failed"
    assert result.continuation[-1]["parameter"] == "beta"
    assert -0.047005 <= result.continuation[-1]["reached"] < -0.04
    assert np.all(np.isnan(solution.fp))


def test_hard_case_is_deterministic(monkeypatch: pytest.MonkeyPatch) -> None:
    """Twice the same bits, and the same bits again with a clock that runs very slowly or fast."""
    case = CONTINUED
    _, first = _solve(*case)
    _, second = _solve.__wrapped__(*case)

    import simbl.solver.shooting as shooting

    ticks = iter(range(0, 10**12, 10**6))
    monkeypatch.setattr(shooting.time, "monotonic", lambda: float(next(ticks)))
    _, slow_clock = _solve.__wrapped__(*case)

    for other in (second, slow_clock):
        assert other.converged == first.converged
        assert other.iterations == first.iterations
        assert other.continuation == first.continuation
        assert first.solution.tobytes() == other.solution.tobytes()
        assert first.shooting_vars.tobytes() == other.shooting_vars.tobytes()

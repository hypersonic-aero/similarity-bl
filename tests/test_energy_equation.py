"""Tests for the energy equation of the Falkner-Skan and Falkner-Skan-Cooke branches.

All cases use eta_max = 8, the domain of the reference values below, and moderate
edge Mach numbers.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import numpy as np
import pytest

from simbl import SimilarityInputs, solve_similarity
from simbl.solver.falkner_skan.solution import FalknerSkanSolution
from simbl.solver.falkner_skan_cooke.solution import FalknerSkanCookeSolution
from simbl.solver.options import SolverOptions

# domain of the reference values below
ETA_MAX = 8.0


# --------------------------------------------------
# helpers
# --------------------------------------------------
def _solve(
    equations: str,
    initial_fpp: float | None = None,
    initial_thetap_wall: float | None = None,
    initial_gp: float | None = None,
    **inputs: float | str,
) -> FalknerSkanSolution | FalknerSkanCookeSolution:
    """Solve one case and require convergence."""
    solution, result = solve_similarity(
        SimilarityInputs(**inputs),
        SolverOptions(eta_max=ETA_MAX, equations=equations),
        initial_fpp=initial_fpp,
        initial_thetap_wall=initial_thetap_wall,
        initial_gp=initial_gp,
    )
    assert result.converged, f"{equations} did not converge for {inputs}"
    return solution


# --------------------------------------------------
# exact solution: Pr = 1, adiabatic wall, any beta
#
# the total enthalpy is uniform, h_0 = h_0e, so
#   theta = 1 + lambda * (1 - f'^2),   lambda = (gamma - 1)/2 * M_e^2
# and the adiabatic wall temperature is theta_w = 1 + lambda
# --------------------------------------------------
@pytest.mark.parametrize(
    ("mach_edge", "beta"),
    [(0.5, 0.1), (0.5, 0.5), (2.0, 0.1)],
)
@pytest.mark.parametrize("equations", ["falkner_skan", "falkner_skan_cooke"])
def test_unit_prandtl_adiabatic_wall_has_uniform_total_enthalpy(
    equations: str, mach_edge: float, beta: float
) -> None:
    """Pr = 1 and an adiabatic wall give theta = 1 + lambda * (1 - f'^2) for any beta."""
    solution = _solve(
        equations,
        mach_edge=mach_edge,
        temp_edge=273.0,
        prandtl=1.0,
        beta=beta,
    )
    lam = 0.5 * (1.4 - 1.0) * mach_edge**2

    np.testing.assert_allclose(solution.theta[0], 1.0 + lam, rtol=0.0, atol=1e-6)
    np.testing.assert_allclose(
        solution.theta, 1.0 + lam * (1.0 - solution.fp**2), rtol=0.0, atol=1e-6
    )


# --------------------------------------------------
# both branches solve the same 2D problem without sweep
#
# reference: independent solve_bvp solution of the energy equation,
# Pr = 0.72, Sutherland, T_e = 220 K (columns: f''(0), theta(0), theta'(0)).
# The isothermal cases start from these values rounded to two digits
# (initial_fpp, initial_thetap_wall and, swept, initial_gp = 0).
# --------------------------------------------------
REFERENCE_NO_SWEEP = {
    (0.5, 0.5, "adiabatic"): (0.94683, 1.04120, 0.0),
    (0.5, 0.5, "isothermal"): (0.92859, 1.0, 0.01962),
    (2.0, 0.1, "adiabatic"): (0.70632, 1.66825, 0.0),
    (2.0, 0.1, "isothermal"): (0.59569, 1.0, 0.29227),
    (2.0, -0.05, "adiabatic"): (0.37122, 1.68216, 0.0),
    (2.0, -0.05, "isothermal"): (0.38102, 1.0, 0.27141),
}


@pytest.mark.parametrize(("mach_edge", "beta", "wall_bc"), list(REFERENCE_NO_SWEEP))
def test_falkner_skan_matches_falkner_skan_cooke_without_sweep(
    mach_edge: float, beta: float, wall_bc: str
) -> None:
    """Without sweep, both branches give the same wall values, and the reference ones."""
    fpp0, theta0, thetap0 = REFERENCE_NO_SWEEP[(mach_edge, beta, wall_bc)]
    inputs = {"mach_edge": mach_edge, "temp_edge": 220.0, "beta": beta, "wall_bc": wall_bc}
    guess = {}
    if wall_bc == "isothermal":
        inputs["temp_wall"] = 220.0
        guess = {"initial_fpp": round(fpp0, 2), "initial_thetap_wall": round(thetap0, 2)}

    fs = _solve("falkner_skan", **inputs, **guess)
    # the swept branch also gets a crossflow guess when the others are given
    fsc_guess = dict(guess)
    if guess:
        fsc_guess["initial_gp"] = 0.0
    fsc = _solve("falkner_skan_cooke", **inputs, **fsc_guess)

    np.testing.assert_allclose(fs.fpp[0], fsc.fpp[0], rtol=0.0, atol=1e-6)
    np.testing.assert_allclose(fs.theta[0], fsc.theta[0], rtol=0.0, atol=1e-6)
    np.testing.assert_allclose(fs.thetap[0], fsc.thetap[0], rtol=0.0, atol=1e-6)

    # the reference values are given to five decimals
    np.testing.assert_allclose(
        [fs.fpp[0], fs.theta[0], fs.thetap[0]], [fpp0, theta0, thetap0], rtol=0.0, atol=1e-4
    )


# --------------------------------------------------
# beta = 0 is unchanged
#
# reference values computed with simbl 0.6.0 (shooting, eta_max = 8, Sutherland)
# columns: inputs, f''(0), theta(0), theta'(0)
# --------------------------------------------------
BETA_ZERO_V060 = [
    (
        {"mach_edge": 2.0, "temp_edge": 220.0},
        0.5051735473919777,
        1.6765523700712635,
        0.0,
    ),
    (
        {"mach_edge": 4.0, "temp_edge": 220.0},
        0.5937426311016032,
        3.691808535003496,
        0.0,
    ),
    (
        {"mach_edge": 0.5, "temp_edge": 220.0, "prandtl": 1.0},
        0.47221102105052437,
        1.0500000034671142,
        0.0,
    ),
    (
        {"mach_edge": 2.0, "temp_edge": 220.0, "wall_bc": "isothermal", "temp_wall": 220.0},
        0.4646901132451382,
        1.0,
        0.2805238012201939,
    ),
    (
        {"mach_edge": 4.0, "temp_edge": 220.0, "wall_bc": "isothermal", "temp_wall": 660.0},
        0.5619151629352375,
        3.0,
        0.3496346305918848,
    ),
    (
        {
            "mach_edge": 0.5,
            "temp_edge": 273.0,
            "wall_bc": "isothermal",
            "temp_wall": 136.5,
            "prandtl": 1.0,
        },
        0.43800221467590383,
        0.5,
        0.2409012195214972,
    ),
]


@pytest.mark.parametrize(("inputs", "fpp0", "theta0", "thetap0"), BETA_ZERO_V060)
def test_falkner_skan_flat_plate_unchanged(
    inputs: dict, fpp0: float, theta0: float, thetap0: float
) -> None:
    """beta = 0 wall values are those of simbl 0.6.0, to 1e-7.

    Both meet the edge conditions to the shooting tolerance (1e-8), which fixes the wall values
    to about 1e-9. The Newton iteration starts from the guesses of the current lookup tables, not
    from those of 0.6.0, so the values agree to that level, not to the last bit (largest
    difference 2.8e-9).
    """
    solution = _solve("falkner_skan", **inputs)

    np.testing.assert_allclose(solution.fpp[0], fpp0, rtol=0.0, atol=1e-7)
    np.testing.assert_allclose(solution.theta[0], theta0, rtol=0.0, atol=1e-7)
    np.testing.assert_allclose(solution.thetap[0], thetap0, rtol=0.0, atol=1e-7)

"""Tests of the engineering wall quantities (c_f, St, q_w, r, thicknesses)."""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import dataclasses
import math

import numpy as np
import pytest

from simbl import SimilarityInputs, SolverOptions, solve_similarity, wall_quantities

# --------------------------------------------------
# worked example: flat plate, M_e = 4.82, T_0 = 450 K, Pr = 0.72, Sutherland air
# --------------------------------------------------
EXAMPLE_MACH = 4.82
EXAMPLE_TEMP_EDGE = 450.0 / (1.0 + 0.2 * EXAMPLE_MACH**2)

# expected values per wall: None is the adiabatic wall (T_aw = 392.2 K, r = 0.8439);
# columns C_w, c_f sqrt(Re_x), St sqrt(Re_x), 2 St/c_f, (delta_99/x) sqrt(Re_x), (delta*/x) sqrt(Re_x)
EXAMPLE_TABLE = {
    300.0: (0.8987, 0.6406, 0.3989, 1.2453, 12.380, 9.305),
    100.0: (1.0121, 0.6644, 0.4127, 1.2423, 8.044, 4.896),
    None: (0.8390, 0.6293, math.nan, math.nan, 14.194, 11.154),
}
EXAMPLE_RECOVERY_FACTOR = 0.8439


def example_problem(temp_wall: float | None) -> SimilarityInputs:
    """Inputs of the worked example for one wall temperature (None: adiabatic)."""

    # adiabatic or isothermal wall at the example's edge state
    if temp_wall is None:
        problem = SimilarityInputs(mach_edge=EXAMPLE_MACH, temp_edge=EXAMPLE_TEMP_EDGE)
    else:
        problem = SimilarityInputs(
            mach_edge=EXAMPLE_MACH,
            temp_edge=EXAMPLE_TEMP_EDGE,
            wall_bc="isothermal",
            temp_wall=temp_wall,
        )

    return problem


@pytest.fixture(scope="module")
def example_solutions() -> dict:
    """Solved example walls: problem, solution and wall quantities per wall temperature."""

    # solve each wall once for all tests of this module
    solved = {}
    for temp_wall in EXAMPLE_TABLE:
        problem = example_problem(temp_wall)
        solution, info = solve_similarity(problem)
        assert info.converged, info.stop_reason
        solved[temp_wall] = (problem, solution, wall_quantities(solution, problem))

    return solved


# --------------------------------------------------
# worked example to 1e-4
# --------------------------------------------------
@pytest.mark.parametrize("temp_wall", list(EXAMPLE_TABLE), ids=["300K", "100K", "adiabatic"])
def test_worked_example(example_solutions: dict, temp_wall: float | None) -> None:
    """The example table to 1e-4 (relative 1e-4 for the thicknesses printed to three decimals)."""

    # computed and expected values in the table's column order
    quantities = example_solutions[temp_wall][2]
    computed = (
        quantities.C_w,
        quantities.cf_sqrt_re_x,
        quantities.St_sqrt_re_x,
        quantities.reynolds_analogy,
        quantities.delta99_sqrt_re_x,
        quantities.displacement_thickness_sqrt_re_x,
    )
    expected = EXAMPLE_TABLE[temp_wall]

    # compare: St and 2 St/c_f are NaN on the adiabatic wall
    for value, reference in zip(computed, expected, strict=True):
        assert value == pytest.approx(reference, rel=1e-4, abs=1e-4, nan_ok=True)

    # recovery factor and adiabatic-wall temperature
    assert quantities.r == pytest.approx(EXAMPLE_RECOVERY_FACTOR, abs=1e-4)
    assert quantities.T_aw == pytest.approx(392.2, abs=0.05)


def test_adiabatic_wall_has_no_heat_flux(example_solutions: dict) -> None:
    """An adiabatic wall has q_w = 0 and an undefined St; its own wall is T_aw."""

    # adiabatic wall of the example
    problem, solution, quantities = example_solutions[None]

    # check
    assert quantities.q_w_h0e_sqrt_re_x == 0.0
    assert math.isnan(quantities.St_sqrt_re_x)
    assert quantities.theta_aw == solution.theta[0]


def test_heat_flux_scaling(example_solutions: dict) -> None:
    """q_w sqrt(Re_x)/(rho_e U_e h_0e) is St sqrt(Re_x) (T_w - T_aw)/T_0e: a cold wall takes heat."""

    # cold wall of the example
    problem, solution, quantities = example_solutions[300.0]
    temp_total = 450.0

    # check sign and scaling: T_w < T_aw, so q_w < 0 (from the gas into the wall)
    temp_difference = 300.0 - quantities.T_aw
    expected = quantities.St_sqrt_re_x * temp_difference / temp_total
    assert quantities.q_w_h0e_sqrt_re_x == pytest.approx(expected, rel=1e-12)
    assert quantities.q_w_h0e_sqrt_re_x < 0.0


# --------------------------------------------------
# beta = 0 identity c_f sqrt(Re_x) = (theta/x) sqrt(Re_x)
# --------------------------------------------------
@pytest.mark.parametrize("temp_wall", list(EXAMPLE_TABLE), ids=["300K", "100K", "adiabatic"])
def test_skin_friction_equals_momentum_thickness(
    example_solutions: dict, temp_wall: float | None
) -> None:
    """At beta = 0 the momentum integral gives c_f sqrt(Re_x) = (theta/x) sqrt(Re_x)."""

    # example wall on the default grid
    quantities = example_solutions[temp_wall][2]

    # check
    assert quantities.cf_sqrt_re_x == pytest.approx(
        quantities.momentum_thickness_sqrt_re_x, abs=1e-4
    )


def test_skin_friction_momentum_gap_falls_with_grid() -> None:
    """The gap c_f - theta is the trapezoid error of theta: second order in the eta spacing."""

    # solve the 300 K wall on two grids
    problem = example_problem(300.0)
    gaps = []
    for n_points in (500, 1000):
        options = SolverOptions(n_points=n_points)
        solution, info = solve_similarity(problem, options)
        assert info.converged, info.stop_reason
        quantities = wall_quantities(solution, problem, options=options)
        gaps.append(quantities.cf_sqrt_re_x - quantities.momentum_thickness_sqrt_re_x)

    # check: halving the spacing divides the gap by about 4
    assert gaps[0] / gaps[1] == pytest.approx(4.0, rel=0.05)


# --------------------------------------------------
# C = 1 and Pr = 1: Blasius skin friction and the Reynolds analogy
# --------------------------------------------------
def test_chapman_rubesin_one_prandtl_one() -> None:
    """With mu proportional to T (C = 1) and Pr = 1: c_f sqrt(Re_x) = 0.664, St sqrt(Re_x) = 0.332."""

    # hot wall at Mach 3 with a linear viscosity law
    problem = SimilarityInputs(
        mach_edge=3.0,
        temp_edge=200.0,
        wall_bc="isothermal",
        temp_wall=600.0,
        prandtl=1.0,
        viscosity_model="power_law",
        viscosity_model_kwargs={"mu_ref": 1.716e-5, "T_ref": 273.15, "m": 1.0},
    )
    solution, info = solve_similarity(problem)
    assert info.converged, info.stop_reason
    quantities = wall_quantities(solution, problem)

    # check the Blasius values and the Reynolds analogy 2 St/c_f = 1
    assert quantities.C_w == pytest.approx(1.0, abs=1e-12)
    assert quantities.cf_sqrt_re_x == pytest.approx(0.664, abs=5e-4)
    assert quantities.St_sqrt_re_x == pytest.approx(0.332, abs=5e-4)
    assert quantities.reynolds_analogy == pytest.approx(1.0, abs=1e-4)
    # with Pr = 1 the recovery factor is 1
    assert quantities.r == pytest.approx(1.0, abs=1e-4)


# --------------------------------------------------
# sharp cone (Mangler)
# --------------------------------------------------
def test_cone_factors(example_solutions: dict) -> None:
    """A cone multiplies c_f, St and q_w by sqrt(3) and the thicknesses by 1/sqrt(3)."""

    # flat plate and cone from the same solution
    problem, solution, plate = example_solutions[300.0]
    cone = wall_quantities(solution, problem, body="cone")
    root3 = math.sqrt(3.0)

    # check the factors; C_w, r and 2 St/c_f do not depend on the body
    assert cone.body == "cone"
    assert cone.cf_sqrt_re_x == pytest.approx(root3 * plate.cf_sqrt_re_x, rel=1e-12)
    assert cone.St_sqrt_re_x == pytest.approx(root3 * plate.St_sqrt_re_x, rel=1e-12)
    assert cone.q_w_h0e_sqrt_re_x == pytest.approx(root3 * plate.q_w_h0e_sqrt_re_x, rel=1e-12)
    assert cone.delta99_sqrt_re_x == pytest.approx(plate.delta99_sqrt_re_x / root3, rel=1e-12)
    assert cone.displacement_thickness_sqrt_re_x == pytest.approx(
        plate.displacement_thickness_sqrt_re_x / root3, rel=1e-12
    )
    assert cone.momentum_thickness_sqrt_re_x == pytest.approx(
        plate.momentum_thickness_sqrt_re_x / root3, rel=1e-12
    )
    assert cone.reynolds_analogy == pytest.approx(plate.reynolds_analogy, rel=1e-12)
    assert cone.r == pytest.approx(plate.r, rel=1e-12)


def test_cone_rejects_pressure_gradient() -> None:
    """The cone option is for beta = 0 only."""

    # adiabatic power-law edge
    problem = SimilarityInputs(mach_edge=2.0, temp_edge=220.0, beta=0.5)
    solution, info = solve_similarity(problem)
    assert info.converged, info.stop_reason

    # check
    with pytest.raises(ValueError, match="cone' needs beta = 0"):
        wall_quantities(solution, problem, body="cone")


# --------------------------------------------------
# power-law edge: the factor follows m
# --------------------------------------------------
def test_power_law_edge_uses_its_factor() -> None:
    """With beta != 0 the flat-plate sqrt(2) becomes sqrt(2(m + 1)), m = beta/(2 - beta)."""

    # adiabatic power-law edge
    problem = SimilarityInputs(mach_edge=2.0, temp_edge=220.0, beta=0.5)
    solution, info = solve_similarity(problem)
    assert info.converged, info.stop_reason
    quantities = wall_quantities(solution, problem)

    # check against the wall derivative and the eta-space thickness
    m_plus_1 = 2.0 / (2.0 - 0.5)
    assert quantities.cf_sqrt_re_x == pytest.approx(
        math.sqrt(2.0 * m_plus_1) * quantities.C_w * solution.fpp[0], rel=1e-12
    )
    assert quantities.momentum_thickness_sqrt_re_x == pytest.approx(
        math.sqrt(2.0 / m_plus_1) * solution.momentum_thickness(), rel=1e-12
    )


# --------------------------------------------------
# sweep
# --------------------------------------------------
def test_swept_reduces_to_planar_at_zero_angle(example_solutions: dict) -> None:
    """At psi_p = 0 the swept quantities are the planar ones and the spanwise c_f is zero."""

    # the 300 K wall with the swept equations at psi_p = 0
    problem, _, planar = example_solutions[300.0]
    options = SolverOptions(equations="falkner_skan_cooke")
    solution, info = solve_similarity(problem, options)
    assert info.converged, info.stop_reason
    swept = wall_quantities(solution, problem)

    # check: the solves agree to their Newton tolerance, and the resultant c_f is the planar one
    assert swept.cf_sqrt_re_x == pytest.approx(planar.cf_sqrt_re_x, rel=1e-6)
    assert swept.cf_x_sqrt_re_x == pytest.approx(planar.cf_sqrt_re_x, rel=1e-6)
    assert swept.cf_z_sqrt_re_x == 0.0
    for name in (
        "C_w",
        "q_w_h0e_sqrt_re_x",
        "St_sqrt_re_x",
        "reynolds_analogy",
        "T_aw",
        "r",
        "delta99_sqrt_re_x",
        "displacement_thickness_sqrt_re_x",
        "momentum_thickness_sqrt_re_x",
    ):
        assert getattr(swept, name) == pytest.approx(getattr(planar, name), rel=1e-6), name


def test_swept_components() -> None:
    """c_f,x and c_f,z use 1/2 rho_e Q_e^2; c_f is their resultant, and 2 St/c_f uses it."""

    # cooled swept power-law edge
    psi_p = 30.0
    problem = SimilarityInputs(
        mach_edge=3.0,
        temp_edge=220.0,
        beta=0.5,
        psi_p=psi_p,
        wall_bc="isothermal",
        temp_wall=300.0,
    )
    options = SolverOptions(equations="falkner_skan_cooke")
    solution, info = solve_similarity(problem, options)
    assert info.converged, info.stop_reason
    quantities = wall_quantities(solution, problem)

    # expected forms with k = m + 1 and the angle factors cos^2 and sin cos
    m_plus_1 = 2.0 / (2.0 - 0.5)
    cos_psi = math.cos(math.radians(psi_p))
    sin_psi = math.sin(math.radians(psi_p))
    shear = math.sqrt(2.0 * m_plus_1) * quantities.C_w
    assert quantities.cf_x_sqrt_re_x == pytest.approx(
        shear * solution.fpp[0] * cos_psi**2, rel=1e-12
    )
    assert quantities.cf_z_sqrt_re_x == pytest.approx(
        shear * solution.gp[0] * sin_psi * cos_psi, rel=1e-12
    )
    resultant = math.hypot(quantities.cf_x_sqrt_re_x, quantities.cf_z_sqrt_re_x)
    assert quantities.cf_sqrt_re_x == pytest.approx(resultant, rel=1e-12)

    # check the Stanton number uses rho_e Q_e and the analogy factor uses the resultant c_f
    st_expected = (
        -math.sqrt(0.5 * m_plus_1)
        * quantities.C_w
        * solution.thetap[0]
        * cos_psi
        / (problem.prandtl * (solution.theta[0] - quantities.theta_aw))
    )
    assert quantities.St_sqrt_re_x == pytest.approx(st_expected, rel=1e-12)
    assert quantities.reynolds_analogy == pytest.approx(
        2.0 * quantities.St_sqrt_re_x / quantities.cf_sqrt_re_x, rel=1e-12
    )


@pytest.mark.parametrize("psi_p", [0.0, 30.0, 60.0])
def test_swept_reynolds_analogy_is_one(psi_p: float) -> None:
    """With mu proportional to T (C = 1), Pr = 1 and beta = 0: 2 St/c_f = 1 for any psi_p.

    The resultant c_f carries cos(psi_p) like St does; c_f,x alone would give 1/cos(psi_p).
    """

    # hot swept flat plate with a linear viscosity law
    problem = SimilarityInputs(
        mach_edge=3.0,
        temp_edge=200.0,
        psi_p=psi_p,
        wall_bc="isothermal",
        temp_wall=600.0,
        prandtl=1.0,
        viscosity_model="power_law",
        viscosity_model_kwargs={"mu_ref": 1.716e-5, "T_ref": 273.15, "m": 1.0},
    )
    options = SolverOptions(equations="falkner_skan_cooke")
    solution, info = solve_similarity(problem, options)
    assert info.converged, info.stop_reason
    quantities = wall_quantities(solution, problem)

    # check the analogy with the resultant skin friction
    assert quantities.C_w == pytest.approx(1.0, abs=1e-12)
    assert quantities.reynolds_analogy == pytest.approx(1.0, abs=1e-6)


def test_swept_rejects_cone() -> None:
    """A swept solution has no cone option."""

    # swept flat plate
    problem = SimilarityInputs(mach_edge=2.0, temp_edge=220.0, psi_p=20.0)
    solution, info = solve_similarity(problem, SolverOptions(equations="falkner_skan_cooke"))
    assert info.converged, info.stop_reason

    # check
    with pytest.raises(ValueError, match="cone"):
        wall_quantities(solution, problem, body="cone")


# --------------------------------------------------
# adiabatic reference and failure modes
# --------------------------------------------------
def test_reuses_given_adiabatic_solution(example_solutions: dict) -> None:
    """A solved adiabatic solution passed in gives the same T_aw and St as the internal solve."""

    # example walls
    problem, solution, quantities = example_solutions[300.0]
    adiabatic_solution = example_solutions[None][1]

    # check
    reused = wall_quantities(solution, problem, adiabatic=adiabatic_solution)
    assert reused.T_aw == pytest.approx(quantities.T_aw, rel=1e-12)
    assert reused.St_sqrt_re_x == pytest.approx(quantities.St_sqrt_re_x, rel=1e-12)


def test_rejects_unconverged_solution(example_solutions: dict) -> None:
    """NaN profiles (a solve that did not converge) give no wall quantities."""

    # example wall with NaN profiles
    problem, solution, _ = example_solutions[300.0]
    nan_profile = np.full_like(solution.fpp, np.nan)
    unconverged = dataclasses.replace(solution, fpp=nan_profile)

    # check
    with pytest.raises(ValueError, match="did not converge"):
        wall_quantities(unconverged, problem)


def test_rejects_adiabatic_reference_for_adiabatic_wall(example_solutions: dict) -> None:
    """An adiabatic wall is its own reference."""

    # adiabatic wall of the example
    problem, solution, _ = example_solutions[None]

    # check
    with pytest.raises(ValueError, match="isothermal walls"):
        wall_quantities(solution, problem, adiabatic=solution)

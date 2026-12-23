"""Tests of the solver interface: initial-guess keywords, thickness names, stop reasons

The cases solve at the default options (eta_max = 15) unless stated.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
import numpy as np
import pytest

from simbl import SimilarityInputs, SolverOptions, solve_similarity
from simbl.solver.falkner_skan.solution import FalknerSkanSolution
from simbl.solver.falkner_skan_cooke.solution import FalknerSkanCookeSolution
from simbl.transform.eta2y import eta2y_levy_lees


# --------------------------------------------------
# thickness names
# --------------------------------------------------
@pytest.mark.parametrize("cls", [FalknerSkanSolution, FalknerSkanCookeSolution])
def test_thickness_methods_are_named_in_words(cls: type) -> None:
    """delta99(), displacement_thickness() and momentum_thickness(); there is no delta_star()."""
    assert hasattr(cls, "delta99")
    assert hasattr(cls, "displacement_thickness")
    assert hasattr(cls, "momentum_thickness")
    assert not hasattr(cls, "delta_star")


def test_displacement_thickness_value() -> None:
    """Incompressible flat plate: integral of (1 - f') at the Levy-Lees scale of eta."""
    solution, result = solve_similarity(SimilarityInputs(mach_edge=0.01, temp_edge=220.0))
    assert result.converged
    # Blasius with eta = y sqrt(U_e/(2 nu x)): delta* = 1.7208 / sqrt(2) = 1.2168 in eta
    np.testing.assert_allclose(solution.displacement_thickness(), 1.7208 / np.sqrt(2.0), rtol=1e-3)


# --------------------------------------------------
# initial-guess keywords
# --------------------------------------------------
def test_adiabatic_wall_rejects_the_isothermal_guess() -> None:
    """An adiabatic wall fixes theta'(0) = 0: the error names initial_theta_wall."""
    inputs = SimilarityInputs(mach_edge=2.0, temp_edge=220.0)
    with pytest.raises(ValueError, match="use initial_theta_wall"):
        solve_similarity(inputs, initial_thetap_wall=0.1)


def test_isothermal_wall_rejects_the_adiabatic_guess() -> None:
    """An isothermal wall fixes theta(0): the error names initial_thetap_wall."""
    inputs = SimilarityInputs(mach_edge=2.0, temp_edge=220.0, wall_bc="isothermal", temp_wall=220.0)
    with pytest.raises(ValueError, match="use initial_thetap_wall"):
        solve_similarity(inputs, initial_theta_wall=1.5)


def test_temperature_guess_keyword_depends_on_the_wall() -> None:
    """The temperature guess has one keyword per wall type; initial_theta_unknown is not one."""
    inputs = SimilarityInputs(mach_edge=2.0, temp_edge=220.0)
    with pytest.raises(TypeError):
        solve_similarity(inputs, initial_theta_unknown=1.5)


@pytest.mark.parametrize(
    ("wall", "keyword", "index"),
    [
        ({"wall_bc": "adiabatic"}, "initial_theta_wall", 3),
        ({"wall_bc": "isothermal", "temp_wall": 440.0}, "initial_thetap_wall", 4),
    ],
)
def test_guess_keyword_reaches_the_shooting_variable(wall: dict, keyword: str, index: int) -> None:
    """The fitting keyword is used as the guess and the case converges to the same values."""
    inputs = SimilarityInputs(mach_edge=2.0, temp_edge=220.0, **wall)
    reference, _ = solve_similarity(inputs)
    # the guess is the converged temperature unknown: theta(0) (index 3) or theta'(0) (index 4)
    if index == 3:
        guess = float(reference.theta[0])
    else:
        guess = float(reference.thetap[0])
    solution, result = solve_similarity(inputs, initial_fpp=reference.fpp[0], **{keyword: guess})
    assert result.converged
    assert result.iterations <= 2
    np.testing.assert_allclose(solution.fpp[0], reference.fpp[0], rtol=0.0, atol=1e-8)


# --------------------------------------------------
# stop reasons and non-converged results
# --------------------------------------------------
def test_max_solve_time_is_off_by_default() -> None:
    """No wall-clock cap unless the user sets one."""
    assert SolverOptions().max_solve_time is None


def test_time_limit_is_reported_and_warned() -> None:
    """A cap that is hit gives converged=False, stop_reason='time_limit' and a warning."""
    inputs = SimilarityInputs(mach_edge=2.0, temp_edge=220.0, beta=0.5)
    with pytest.warns(UserWarning, match="max_solve_time"):
        solution, result = solve_similarity(inputs, SolverOptions(max_solve_time=1e-9))
    assert not result.converged
    assert result.timed_out
    assert result.stop_reason == "time_limit"
    assert np.all(np.isnan(solution.fp))


def test_converged_result_reports_converged() -> None:
    """A converged solve says so in stop_reason."""
    _, result = solve_similarity(SimilarityInputs(mach_edge=2.0, temp_edge=220.0))
    assert result.converged
    assert result.stop_reason == "converged"
    assert result.continuation is None


def test_non_converged_result_has_nan_profiles() -> None:
    """A result that did not converge never returns the last iterate as profiles."""
    inputs = SimilarityInputs(mach_edge=2.0, temp_edge=220.0, beta=0.5)
    options = SolverOptions(max_iterations=5, continuation=False)
    with pytest.warns(UserWarning, match="no converged solution"):
        solution, result = solve_similarity(inputs, options)
    assert not result.converged
    assert result.stop_reason in {"max_iterations", "diverged", "no_descent"}
    assert np.all(np.isnan(solution.fp))
    assert np.all(np.isnan(solution.theta))


# --------------------------------------------------
# power-law length scale
# --------------------------------------------------
def test_eta2y_rejects_beta_two() -> None:
    """beta = 2 has no power-law exponent m; the length scale must not divide by zero."""
    eta = np.linspace(0.0, 8.0, 50)
    with pytest.raises(ValueError, match="beta < 2"):
        eta2y_levy_lees(
            eta, np.ones_like(eta), x=1.0, dens_edge=1.0, uvel_edge=100.0, visc_edge=1e-5, beta=2.0
        )

"""Tests for eta-to-y similarity coordinate transforms."""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from pathlib import Path

import numpy as np
import pytest
from typer.testing import CliRunner

from simbl.cli import cli
from simbl.io import write
from simbl.solver.solution import SimilaritySolution
from simbl.transform import eta2y


# --------------------------------------------------
# helpers
# --------------------------------------------------
def _write_json_profile(path: Path, eta: np.ndarray, theta: np.ndarray) -> None:
    """Write a simbl JSON solution with the given eta and theta = T/T_e.

    Args:
        path: Output path (.json).
        eta: Similarity coordinate.
        theta: Temperature ratio T/T_e at each eta.
    """

    # the velocity profiles do not enter eta2y; zeros keep the solution valid
    zeros = np.zeros_like(eta)
    solution = SimilaritySolution(
        eta=eta, f=zeros, fp=zeros, fpp=zeros, theta=theta, thetap=zeros, metadata={}
    )
    write(solution, path)


# --------------------------------------------------
# tests
# --------------------------------------------------
def test_eta2y_levy_lees_constant_tau() -> None:
    """Check Levy-Lees eta2y for constant theta against analytic scaling."""

    # build constant-temperature profile
    eta = np.array([0.0, 1.0, 2.0, 3.0])
    theta = np.ones_like(eta)

    # build dimensional edge state
    x = 2.0
    dens_edge = 4.0
    uvel_edge = 9.0
    visc_edge = 0.5

    # compute expected analytic inverse transform
    eta_scale = np.sqrt(dens_edge * uvel_edge / (2.0 * visc_edge * x))
    expected_y = eta / eta_scale

    # compute eta2y transform
    y = eta2y(
        eta=eta,
        theta=theta,
        x=x,
        dens_edge=dens_edge,
        uvel_edge=uvel_edge,
        visc_edge=visc_edge,
        transform="levy_lees",
    )

    # validate result
    np.testing.assert_allclose(y, expected_y)


def test_eta2y_levy_lees_integrates_theta() -> None:
    """Check Levy-Lees eta2y integrates theta with trapezoid rule."""

    # build profile with eta_scale = sqrt(rho_e U_e / (2 mu_e x)) equal to one
    eta = np.array([0.0, 1.0, 2.0])
    theta = np.array([1.0, 2.0, 3.0])
    expected_y = np.array([0.0, 1.5, 4.0])

    # compute eta2y transform
    y = eta2y(
        eta=eta,
        theta=theta,
        x=1.0,
        dens_edge=2.0,
        uvel_edge=1.0,
        visc_edge=1.0,
        transform="levy_lees",
    )

    # validate result
    np.testing.assert_allclose(y, expected_y)


def test_eta2y_rejects_illingworth_stewartson_as_unknown() -> None:
    """Check illingworth_stewartson gets the error of any unknown transform name."""

    # build simple input profile
    eta = np.array([0.0, 1.0])
    theta = np.array([1.0, 1.0])

    # validate the name raises the unknown-transform error that lists the valid names
    with pytest.raises(
        ValueError, match=r"Unknown eta2y transform 'illingworth_stewartson'\. Choose: levy_lees"
    ):
        eta2y(
            eta=eta,
            theta=theta,
            x=1.0,
            dens_edge=2.0,
            uvel_edge=1.0,
            visc_edge=1.0,
            transform="illingworth_stewartson",
        )


def test_eta2y_omitted_transform_uses_fsc_default() -> None:
    """Check omitted transform maps FSC equations to Levy-Lees."""

    # build simple input profile
    eta = np.array([0.0, 1.0, 2.0])
    theta = np.array([1.0, 1.5, 2.0])

    # compute using omitted and explicit transform names
    y_default = eta2y(
        eta=eta,
        theta=theta,
        x=1.0,
        dens_edge=2.0,
        uvel_edge=1.0,
        visc_edge=1.0,
        equations="falkner_skan_cooke",
    )
    y_explicit = eta2y(
        eta=eta,
        theta=theta,
        x=1.0,
        dens_edge=2.0,
        uvel_edge=1.0,
        visc_edge=1.0,
        transform="levy_lees",
    )

    # validate dispatch is equivalent
    np.testing.assert_allclose(y_default, y_explicit)


def test_eta2y_rejects_invalid_transform() -> None:
    """Check invalid transform names fail clearly."""

    # build simple input profile
    eta = np.array([0.0, 1.0])
    theta = np.array([1.0, 1.0])

    # validate bad transform raises
    with pytest.raises(ValueError, match="Unknown eta2y transform"):
        eta2y(
            eta=eta,
            theta=theta,
            x=1.0,
            dens_edge=2.0,
            uvel_edge=1.0,
            visc_edge=1.0,
            transform="bad_transform",
        )


def test_eta2y_rejects_mismatched_shapes() -> None:
    """Check eta and theta must describe the same one-dimensional grid."""

    # build eta and theta arrays with incompatible shapes
    eta = np.array([0.0, 1.0, 2.0])
    theta = np.array([1.0, 1.0])

    # validate shape mismatch raises
    with pytest.raises(ValueError, match="eta and theta must have the same shape"):
        eta2y(
            eta=eta,
            theta=theta,
            x=1.0,
            dens_edge=2.0,
            uvel_edge=1.0,
            visc_edge=1.0,
            transform="levy_lees",
        )


def test_eta2y_omitted_transform_requires_equations() -> None:
    """Check omitted transform requires equation family."""

    # build simple input profile
    eta = np.array([0.0, 1.0])
    theta = np.array([1.0, 1.0])

    # validate missing equations raises
    with pytest.raises(ValueError, match="equations must be provided"):
        eta2y(
            eta=eta,
            theta=theta,
            x=1.0,
            dens_edge=2.0,
            uvel_edge=1.0,
            visc_edge=1.0,
        )


def test_cli_eta2y_reads_json_solution(tmp_path: Path) -> None:
    """Check CLI reads a simbl JSON solution and writes eta/y output."""

    # create a JSON solution with eta and theta
    profile_path = tmp_path / "profile.json"
    _write_json_profile(
        profile_path, np.array([0.0, 1.0, 2.0, 3.0]), np.array([1.0, 2.0, 3.0, 4.0])
    )
    output_path = tmp_path / "y.txt"

    # run cli command on the JSON solution
    runner = CliRunner()
    result = runner.invoke(
        cli,
        [
            "eta2y",
            str(profile_path),
            "--x",
            "1.0",
            "--dens-edge",
            "2.0",
            "--uvel-edge",
            "1.0",
            "--visc-edge",
            "1.0",
            "--transform",
            "levy_lees",
            "--output",
            str(output_path),
        ],
    )

    # validate command completed and wrote expected output
    assert result.exit_code == 0, result.output
    output_table = np.loadtxt(output_path)
    np.testing.assert_allclose(output_table[:, 0], np.array([0.0, 1.0, 2.0, 3.0]))
    np.testing.assert_allclose(output_table[:, 1], np.array([0.0, 1.5, 4.0, 7.5]))


def test_eta2y_cone_is_flat_plate_over_sqrt3() -> None:
    """Check the sharp-cone y is the flat-plate y divided by sqrt(3) (Mangler)."""

    # build a profile with a varying temperature
    eta = np.array([0.0, 1.0, 2.0, 3.0])
    theta = np.array([3.0, 2.0, 1.5, 1.0])

    # map with the same edge state on a flat plate and on a cone
    edge_state = {"x": 0.3, "dens_edge": 0.05, "uvel_edge": 800.0, "visc_edge": 1.0e-5}
    y_plate = eta2y(eta=eta, theta=theta, transform="levy_lees", **edge_state)
    y_cone = eta2y(eta=eta, theta=theta, transform="levy_lees", body="cone", **edge_state)

    # validate the Mangler factor
    np.testing.assert_allclose(y_cone, y_plate / np.sqrt(3.0), rtol=1e-14)


def test_eta2y_cone_rejects_pressure_gradient() -> None:
    """Check the cone option is refused for beta != 0."""

    # build simple input profile
    eta = np.array([0.0, 1.0])
    theta = np.array([1.0, 1.0])

    # validate a cone with a pressure gradient raises
    with pytest.raises(ValueError, match="cone' needs beta = 0"):
        eta2y(
            eta=eta,
            theta=theta,
            x=1.0,
            dens_edge=2.0,
            uvel_edge=1.0,
            visc_edge=1.0,
            beta=0.5,
            body="cone",
            transform="levy_lees",
        )


def test_cli_eta2y_cone(tmp_path: Path) -> None:
    """Check the CLI passes --body cone to the transform."""

    # create a JSON solution with eta and theta
    profile_path = tmp_path / "profile.json"
    _write_json_profile(
        profile_path, np.array([0.0, 1.0, 2.0, 3.0]), np.array([1.0, 2.0, 3.0, 4.0])
    )
    output_path = tmp_path / "y.txt"

    # run the cli on a cone
    runner = CliRunner()
    result = runner.invoke(
        cli,
        [
            "eta2y",
            str(profile_path),
            "--x",
            "1.0",
            "--dens-edge",
            "2.0",
            "--uvel-edge",
            "1.0",
            "--visc-edge",
            "1.0",
            "--transform",
            "levy_lees",
            "--body",
            "cone",
            "--output",
            str(output_path),
        ],
    )

    # validate the flat-plate y of the same profile divided by sqrt(3)
    assert result.exit_code == 0, result.output
    output_table = np.loadtxt(output_path)
    np.testing.assert_allclose(output_table[:, 1], np.array([0.0, 1.5, 4.0, 7.5]) / np.sqrt(3.0))

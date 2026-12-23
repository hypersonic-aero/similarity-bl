"""Tests for mapping swept (Falkner-Skan-Cooke) similarity profiles onto physical grids.

The edge FlowState carries the total edge velocity Q_e; the profile's psi_p splits it into
the chordwise U_e = Q_e cos(psi_p) and the spanwise W_e = Q_e sin(psi_p).
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import dataclasses
import json
from pathlib import Path

import numpy as np
import pytest
from cfd_io import Dataset, StructuredGrid, read_hdf5, write_hdf5
from flow_state import FlowState, solve
from flow_state.io import write_json
from typer.testing import CliRunner

from simbl import SimilarityInputs, SolverOptions, eta2y, solve_similarity
from simbl.baseflow import BaseflowConfig, map_baseflow_to_grid
from simbl.cli import cli
from simbl.io import write

MACH_EDGE = 2.0
TEMP_EDGE = 220.0
PRES_EDGE = 2500.0
FIELD_NAMES = ("uvel", "vvel", "wvel", "temp", "pres", "dens", "visc")


# --------------------------------------------------
# helpers
# --------------------------------------------------
def _write_swept_profile(path: Path, beta: float, psi_p: float) -> dict[str, np.ndarray]:
    """Solve a converged adiabatic swept profile at Mach 2 and write it as JSON."""

    # solve on a short eta domain that converges by shooting
    problem = SimilarityInputs(mach_edge=MACH_EDGE, temp_edge=TEMP_EDGE, beta=beta, psi_p=psi_p)
    options = SolverOptions(equations="falkner_skan_cooke", eta_max=8.0, n_points=2001)
    solution, result = solve_similarity(problem, options)
    assert result.converged

    # write the profile with its inputs, so the mapper finds beta and psi_p
    write(solution, path, problem=problem, solver_options=options, shooting_result=result)
    profiles = {
        "eta": solution.eta,
        "f": solution.f,
        "fp": solution.fp,
        "theta": solution.theta,
        "g": solution.g,
    }

    return profiles


def _write_grid(path: Path, x: np.ndarray, y: np.ndarray) -> None:
    """Write a structured grid with wall-normal lines at the stations x."""
    shape = (x.size, y.size, 1)
    grid = StructuredGrid(
        x=np.broadcast_to(x[:, None, None], shape).copy(),
        y=np.broadcast_to(y[None, :, None], shape).copy(),
        z=np.zeros(shape),
    )
    write_hdf5(path, Dataset(grid=grid), dtype="f8")


def _map(tmp_path: Path, profile_path: Path, edge_path: Path, grid_path: Path, name: str) -> dict:
    """Run map_baseflow_to_grid and return the mapped fields of the first spanwise index."""
    output_path = map_baseflow_to_grid(
        BaseflowConfig(
            solution_input=profile_path,
            edge_state_input=edge_path,
            grid_input=grid_path,
            output=tmp_path / f"{name}.hdf5",
        )
    )
    flow = read_hdf5(output_path).flow
    fields = {field_name: flow[field_name].data[:, :, 0] for field_name in FIELD_NAMES}

    return fields


def _edge_state(mach: float) -> FlowState:
    """Edge FlowState whose speed is the total edge velocity Q_e = M_e a_e."""
    edge_state = solve(mach=mach, pres=PRES_EDGE, temp=TEMP_EDGE)

    return edge_state


# --------------------------------------------------
# psi_p = 0: the swept mapping is the planar mapping
# --------------------------------------------------
@pytest.mark.parametrize("beta", [0.0, 0.1])
def test_swept_mapping_at_zero_sweep_is_planar_mapping(tmp_path: Path, beta: float) -> None:
    """At psi_p = 0 the swept mapping of a profile gives the planar mapping of its f, Theta.

    Both mappings get the same f, f', Theta, so the check isolates the mapping from the
    solver: the swept equations at psi_p = 0 reproduce the planar profiles only to the
    solver tolerance.
    """

    # swept profile at psi_p = 0, and the same profiles written without g as a planar profile
    swept_path = tmp_path / "swept.json"
    _write_swept_profile(swept_path, beta=beta, psi_p=0.0)
    planar_data = json.loads(swept_path.read_text(encoding="utf-8"))
    del planar_data["profiles"]["g"]
    del planar_data["profiles"]["gp"]
    planar_data["metadata"]["solver"]["equations"] = "falkner_skan"
    planar_path = tmp_path / "planar.json"
    planar_path.write_text(json.dumps(planar_data), encoding="utf-8")

    edge_path = tmp_path / "edge_state.json"
    write_json(_edge_state(MACH_EDGE), edge_path)

    # one station (one edge FlowState fits one station when beta != 0), a grid line that
    # reaches beyond eta_max into the edge fill
    grid_path = tmp_path / "grid.hdf5"
    _write_grid(grid_path, np.array([1.0]), np.linspace(0.0, 0.02, 401))

    swept = _map(tmp_path, swept_path, edge_path, grid_path, "swept")
    planar = _map(tmp_path, planar_path, edge_path, grid_path, "planar")

    # every field agrees to 1e-10, and w vanishes
    for field_name in FIELD_NAMES:
        np.testing.assert_allclose(swept[field_name], planar[field_name], rtol=1e-10, atol=1e-12)
    assert np.all(swept["wvel"] == 0.0)


# --------------------------------------------------
# u/U_e = f' and w/W_e = g at every point
# --------------------------------------------------
@pytest.mark.parametrize(("beta", "psi_p"), [(0.0, 60.0), (0.1, 30.0)])
def test_swept_mapping_velocities_are_f_prime_and_g(
    tmp_path: Path, beta: float, psi_p: float
) -> None:
    """u = Q_e cos(psi_p) f', w = Q_e sin(psi_p) g and T = T_e Theta at every grid point."""
    profile_path = tmp_path / "simbl.json"
    profiles = _write_swept_profile(profile_path, beta=beta, psi_p=psi_p)
    edge_state = _edge_state(MACH_EDGE)
    edge_path = tmp_path / "edge_state.json"
    write_json(edge_state, edge_path)

    # chordwise and spanwise edge velocities of the documented split
    total_uvel_edge = float(edge_state.uvel)
    uvel_edge = total_uvel_edge * np.cos(np.deg2rad(psi_p))
    wvel_edge = total_uvel_edge * np.sin(np.deg2rad(psi_p))

    # grid points at the mapped similarity points (chordwise U_e in eta2y), plus edge fill
    x_station = 0.4
    source_y = eta2y(
        eta=profiles["eta"],
        theta=profiles["theta"],
        x=x_station,
        dens_edge=float(edge_state.dens),
        uvel_edge=uvel_edge,
        visc_edge=float(edge_state.mu),
        beta=beta,
        transform="levy_lees",
    )
    outer_y = source_y[-1] * np.array([1.5, 2.0])
    grid_y = np.concatenate((source_y, outer_y))
    grid_path = tmp_path / "grid.hdf5"
    _write_grid(grid_path, np.array([x_station]), grid_y)

    mapped = _map(tmp_path, profile_path, edge_path, grid_path, "baseflow")
    n_source = source_y.size

    # u/U_e = f', w/W_e = g and T/T_e = Theta at the similarity points
    np.testing.assert_allclose(mapped["uvel"][0, :n_source] / uvel_edge, profiles["fp"], atol=1e-12)
    np.testing.assert_allclose(mapped["wvel"][0, :n_source] / wvel_edge, profiles["g"], atol=1e-12)
    np.testing.assert_allclose(
        mapped["temp"][0, :n_source] / TEMP_EDGE, profiles["theta"], atol=1e-12
    )

    # beyond eta_max: the edge values U_e, W_e, T_e
    np.testing.assert_allclose(mapped["uvel"][0, n_source:], uvel_edge, rtol=1e-14)
    np.testing.assert_allclose(mapped["wvel"][0, n_source:], wvel_edge, rtol=1e-14)
    np.testing.assert_allclose(mapped["temp"][0, n_source:], TEMP_EDGE, rtol=1e-14)


# --------------------------------------------------
# continuity: d(rho u)/dx + d(rho v)/dy = 0
# --------------------------------------------------
@pytest.mark.parametrize("beta", [-0.05, 0.0, 0.1])
def test_swept_mapped_base_flow_satisfies_continuity(tmp_path: Path, beta: float) -> None:
    """The mapped swept field satisfies continuity to the discretization error.

    w does not vary along the span, so continuity has no w term. The edge is a chordwise
    power law U_e ~ x^m with a constant W_e, as on an infinite swept wing. It is
    isentropic in the chordwise velocity, d(ln rho_e) = -(U_e/a_e)^2 d(ln U_e), with
    U_e/a_e held constant over the three stations, and rho_e*mu_e is constant, so the
    power-law xi of eta2y holds. Each station gets its own edge FlowState (Q_e, rho_e,
    mu_e, M_e = Q_e/a_e) and its own psi_p = atan(W_e/U_e), and is mapped by
    map_baseflow_to_grid.
    """
    m = beta / (2.0 - beta)
    chordwise_mach = MACH_EDGE

    # one profile, solved at the middle station's psi_p
    uvel0 = 600.0
    wvel_edge = 900.0
    dens0 = 0.04
    visc0 = 1.4e-5
    psi_p0 = float(np.rad2deg(np.arctan2(wvel_edge, uvel0)))
    profile_path = tmp_path / "simbl.json"
    _write_swept_profile(profile_path, beta=beta, psi_p=psi_p0)
    profile_data = json.loads(profile_path.read_text(encoding="utf-8"))
    reference_state = _edge_state(MACH_EDGE)

    # three close stations and a fine wall-normal grid inside the boundary layer
    x = np.array([0.99, 1.0, 1.01])
    y = np.linspace(0.0, 0.003, 601)
    rho_u = np.empty((3, y.size))
    rho_v = np.empty((3, y.size))
    for station_index, x_station in enumerate(x):
        # power-law chordwise edge, constant spanwise edge velocity
        ratio = x_station / 1.0
        uvel_edge = uvel0 * ratio**m
        dens_edge = dens0 * ratio ** (-(chordwise_mach**2) * m)
        visc_edge = visc0 * ratio ** (chordwise_mach**2 * m)
        total_uvel_edge = float(np.hypot(uvel_edge, wvel_edge))
        sound_speed = uvel_edge / chordwise_mach

        # edge FlowState of the station: speed Q_e, Mach number Q_e/a_e
        station_state = dataclasses.replace(
            reference_state,
            uvel=total_uvel_edge,
            mach=total_uvel_edge / sound_speed,
            a=sound_speed,
            dens=dens_edge,
            mu=visc_edge,
            nu=visc_edge / dens_edge,
        )
        edge_path = tmp_path / f"edge_state_{station_index}.json"
        write_json(station_state, edge_path)

        # the same profile with the station's psi_p, so Q_e cos(psi_p) is the station's U_e
        profile_data["metadata"]["inputs"]["psi_p"] = float(
            np.rad2deg(np.arctan2(wvel_edge, uvel_edge))
        )
        station_profile_path = tmp_path / f"simbl_{station_index}.json"
        station_profile_path.write_text(json.dumps(profile_data), encoding="utf-8")

        grid_path = tmp_path / f"grid_{station_index}.hdf5"
        _write_grid(grid_path, np.array([x_station]), y)
        mapped = _map(
            tmp_path, station_profile_path, edge_path, grid_path, f"baseflow_{station_index}"
        )

        rho_u[station_index] = mapped["dens"][0] * mapped["uvel"][0]
        rho_v[station_index] = mapped["dens"][0] * mapped["vvel"][0]

    # second-order residual at the middle station
    drhou_dx = (rho_u[2] - rho_u[0]) / (x[2] - x[0])
    drhov_dy = np.gradient(rho_v[1], y, edge_order=2)
    residual = drhou_dx + drhov_dy
    max_residual = float(np.max(np.abs(residual)))
    scale = float(np.max(np.abs(drhou_dx)))
    assert max_residual < 1e-3 * scale


# --------------------------------------------------
# input checks and the command line
# --------------------------------------------------
def test_swept_mapping_rejects_profile_without_psi_p(tmp_path: Path) -> None:
    """A swept profile without psi_p cannot be split into U_e and W_e."""
    profile_path = tmp_path / "simbl.json"
    _write_swept_profile(profile_path, beta=0.0, psi_p=45.0)
    profile_data = json.loads(profile_path.read_text(encoding="utf-8"))
    del profile_data["metadata"]["inputs"]["psi_p"]
    profile_path.write_text(json.dumps(profile_data), encoding="utf-8")
    edge_path = tmp_path / "edge_state.json"
    write_json(_edge_state(MACH_EDGE), edge_path)
    grid_path = tmp_path / "grid.hdf5"
    _write_grid(grid_path, np.array([1.0]), np.linspace(0.0, 0.01, 11))

    with pytest.raises(ValueError, match="psi_p"):
        _map(tmp_path, profile_path, edge_path, grid_path, "baseflow")


def test_swept_mapping_rejects_unconverged_g(tmp_path: Path) -> None:
    """Edge filling requires g -> 1 at eta_max."""
    profile_path = tmp_path / "simbl.json"
    _write_swept_profile(profile_path, beta=0.0, psi_p=45.0)
    profile_data = json.loads(profile_path.read_text(encoding="utf-8"))
    profile_data["profiles"]["g"][-1] = 0.95
    profile_path.write_text(json.dumps(profile_data), encoding="utf-8")
    edge_path = tmp_path / "edge_state.json"
    write_json(_edge_state(MACH_EDGE), edge_path)
    grid_path = tmp_path / "grid.hdf5"
    _write_grid(grid_path, np.array([1.0]), np.linspace(0.0, 0.01, 11))

    with pytest.raises(ValueError, match="g error"):
        _map(tmp_path, profile_path, edge_path, grid_path, "baseflow")


def test_baseflow_cli_maps_swept_profile(tmp_path: Path) -> None:
    """simbl baseflow run maps a swept profile and writes a spanwise velocity."""
    psi_p = 45.0
    _write_swept_profile(tmp_path / "simbl.json", beta=0.0, psi_p=psi_p)
    edge_state = _edge_state(MACH_EDGE)
    write_json(edge_state, tmp_path / "edge_state.json")
    _write_grid(tmp_path / "grid.hdf5", np.array([0.5, 1.0]), np.linspace(0.0, 0.05, 51))
    config_path = tmp_path / "simbl_baseflow.toml"
    config_path.write_text(
        """\
[baseflow]
solution_input = "simbl.json"
edge_state_input = "edge_state.json"
grid_input = "grid.hdf5"
output = "baseflow.hdf5"
""",
        encoding="utf-8",
    )

    runner = CliRunner()
    result = runner.invoke(cli, ["baseflow", "run", "-c", str(config_path)])

    assert result.exit_code == 0, result.output
    flow = read_hdf5(tmp_path / "baseflow.hdf5").flow
    wvel_edge = float(edge_state.uvel) * np.sin(np.deg2rad(psi_p))
    np.testing.assert_allclose(flow["wvel"].data[:, 0, :], 0.0, atol=1e-12)
    np.testing.assert_allclose(flow["wvel"].data[:, -1, :], wvel_edge, rtol=1e-14)

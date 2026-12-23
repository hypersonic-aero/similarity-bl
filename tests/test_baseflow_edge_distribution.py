"""Tests for base-flow mapping and simbl run with an edge distribution along the body.

The similarity profiles come from cases that converge by shooting: a small eta_max (8) and a
moderate edge Mach number (2).
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
import pytest
from cfd_io import Dataset, StructuredGrid, read_hdf5, write_hdf5
from flow_state import solve
from flow_state.io import write_json
from gas_models.constants import R_AIR
from typer.testing import CliRunner

from simbl import SimilarityInputs, SolverOptions, solve_similarity
from simbl.baseflow import BaseflowConfig, map_baseflow_to_grid
from simbl.cli import cli
from simbl.io import read, write

MACH_EDGE = 2.0
TEMP_EDGE = 220.0
PRES_EDGE = 2500.0
FIELD_NAMES = ("uvel", "vvel", "wvel", "temp", "pres", "dens", "visc")


# --------------------------------------------------
# helpers
# --------------------------------------------------
def _write_profile(path: Path, beta: float, psi_p: float = 0.0) -> None:
    """Solve a converged adiabatic profile at Mach 2 and write it as JSON."""
    equations = "falkner_skan"
    if psi_p != 0.0:
        equations = "falkner_skan_cooke"
    problem = SimilarityInputs(mach_edge=MACH_EDGE, temp_edge=TEMP_EDGE, beta=beta, psi_p=psi_p)
    options = SolverOptions(equations=equations, eta_max=8.0, n_points=2001)
    solution, result = solve_similarity(problem, options)
    assert result.converged
    write(solution, path, problem=problem, solver_options=options, shooting_result=result)


def _write_grid(path: Path, x: np.ndarray, y: np.ndarray) -> None:
    """Write a structured grid with wall-normal lines at the stations x."""
    shape = (x.size, y.size, 1)
    grid = StructuredGrid(
        x=np.broadcast_to(x[:, None, None], shape).copy(),
        y=np.broadcast_to(y[None, :, None], shape).copy(),
        z=np.zeros(shape),
    )
    write_hdf5(path, Dataset(grid=grid), dtype="f8")


def _write_csv(path: Path, columns: dict[str, np.ndarray]) -> None:
    """Write an edge-distribution CSV with a header row."""
    names = list(columns)
    lines = [",".join(names)]
    for row in zip(*columns.values(), strict=True):
        lines.append(",".join(repr(float(value)) for value in row))
    path.write_text("\n".join(lines) + "\n")


def _map(config: BaseflowConfig) -> dict[str, np.ndarray]:
    """Run map_baseflow_to_grid and return the mapped fields of the first spanwise index."""
    output_path = map_baseflow_to_grid(config)
    flow = read_hdf5(output_path).flow
    fields = {name: flow[name].data[:, :, 0] for name in FIELD_NAMES}
    return fields


# --------------------------------------------------
# flat plate as a distribution: the power-law mapping
# --------------------------------------------------
@pytest.mark.parametrize("psi_p", [0.0, 30.0])
def test_flat_plate_distribution_maps_as_power_law(tmp_path: Path, psi_p: float) -> None:
    """A constant edge given as a distribution maps to the power-law (beta = 0) fields to 1e-10."""

    # profile and the edge FlowState (Q_e = M_e a_e)
    profile_path = tmp_path / "simbl.json"
    _write_profile(profile_path, beta=0.0, psi_p=psi_p)
    edge_state = solve(mach=MACH_EDGE, pres=PRES_EDGE, temp=TEMP_EDGE)
    edge_path = tmp_path / "edge_state.json"
    write_json(edge_state, edge_path)

    # the same edge at every station, split into U_e and W_e
    x = np.linspace(0.0, 0.5, 11)
    ones = np.ones(x.size)
    total_uvel = float(edge_state.uvel)
    columns = {
        "x": x,
        "uvel_edge": total_uvel * math.cos(math.radians(psi_p)) * ones,
        "dens_edge": float(edge_state.dens) * ones,
        "visc_edge": float(edge_state.mu) * ones,
        "temp_edge": float(edge_state.temp) * ones,
        "pres_edge": float(edge_state.pres) * ones,
    }
    if psi_p != 0.0:
        columns["wvel_edge"] = total_uvel * math.sin(math.radians(psi_p)) * ones
    distribution_path = tmp_path / "edge.csv"
    _write_csv(distribution_path, columns)

    # grid on the stations after the first
    grid_path = tmp_path / "grid.hdf5"
    _write_grid(grid_path, x[1:], np.linspace(0.0, 0.01, 121))

    # map both ways
    power_law = _map(
        BaseflowConfig(profile_path, edge_path, grid_path, tmp_path / "power_law.hdf5")
    )
    from_distribution = _map(
        BaseflowConfig(
            profile_path,
            edge_path,
            grid_path,
            tmp_path / "distribution.hdf5",
            edge_distribution=distribution_path,
        )
    )

    # check
    for name in FIELD_NAMES:
        np.testing.assert_allclose(
            from_distribution[name], power_law[name], rtol=1e-10, atol=1e-12, err_msg=name
        )


# --------------------------------------------------
# continuity with an edge that varies along the body
# --------------------------------------------------
@pytest.mark.parametrize(
    ("columns_given", "dens_exponent"),
    [
        # rho_e column of an isentropic edge: differences of ln rho_e
        ("dens", -(MACH_EDGE**2)),
        # T_e and p_e: rho_e = p_e/(R T_e) and the isentropic relation
        ("temp_pres", -(MACH_EDGE**2)),
        # rho_e column of an edge that is not isentropic
        ("dens", 0.8),
    ],
)
def test_distribution_base_flow_satisfies_continuity(
    tmp_path: Path, columns_given: str, dens_exponent: float
) -> None:
    """d(rho u)/dx + d(rho v)/dy = 0 to the discretization error with xi and beta from a distribution.

    U_e = U_1 x^m with M_e = 2 at every station; rho_e ~ x^(q m) with mu_e ~ x^(-q m), so rho_e mu_e is
    constant and the profile at beta = 2m/(m + 1) is locally similar at every station. q = -M_e^2
    is the isentropic edge; q = 0.8 is not, and needs the rho_e column.
    """

    # profile at beta = 0.1
    beta = 0.1
    exponent = beta / (2.0 - beta)
    profile_path = tmp_path / "simbl.json"
    _write_profile(profile_path, beta=beta)
    edge_state = solve(mach=MACH_EDGE, pres=PRES_EDGE, temp=TEMP_EDGE)
    edge_path = tmp_path / "edge_state.json"
    write_json(edge_state, edge_path)

    # edge distribution from the leading edge, with three close stations around x = 1 m
    x = np.array([0.0, 0.25, 0.5, 0.75, 0.98, 0.99, 1.0, 1.01, 1.02, 1.25])
    gamma = float(edge_state.gamma)
    gas_constant = float(edge_state.r_gas)
    uvel = 600.0 * x**exponent
    dens = 0.04 * np.ones(x.size)
    dens[1:] = 0.04 * x[1:] ** (dens_exponent * exponent)
    visc = 1.4e-5 * np.ones(x.size)
    visc[1:] = 1.4e-5 * x[1:] ** (-dens_exponent * exponent)
    temp = uvel**2 / (gamma * gas_constant * MACH_EDGE**2)
    temp[0] = TEMP_EDGE
    pres = dens * gas_constant * temp
    if columns_given == "dens":
        columns = {
            "x": x,
            "uvel_edge": uvel,
            "dens_edge": dens,
            "visc_edge": visc,
            "temp_edge": temp,
        }
    else:
        columns = {
            "x": x,
            "uvel_edge": uvel,
            "visc_edge": visc,
            "temp_edge": temp,
            "pres_edge": pres,
        }
    distribution_path = tmp_path / "edge.csv"
    _write_csv(distribution_path, columns)

    # map onto the three stations around x = 1 m, inside the layer
    stations = x[5:8]
    y = np.linspace(0.0, 0.003, 601)
    grid_path = tmp_path / "grid.hdf5"
    _write_grid(grid_path, stations, y)
    fields = _map(
        BaseflowConfig(
            profile_path,
            edge_path,
            grid_path,
            tmp_path / "baseflow.hdf5",
            edge_distribution=distribution_path,
        )
    )
    rho_u = fields["dens"] * fields["uvel"]
    rho_v = fields["dens"] * fields["vvel"]

    # second-order residual of continuity at the middle station
    drhou_dx = (rho_u[2] - rho_u[0]) / (stations[2] - stations[0])
    drhov_dy = np.gradient(rho_v[1], y, edge_order=2)
    residual = float(np.max(np.abs(drhou_dx + drhov_dy)))
    scale = float(np.max(np.abs(drhou_dx)))
    assert residual < 1e-3 * scale


# --------------------------------------------------
# simbl run with an edge distribution, then simbl baseflow run with its station profiles
# --------------------------------------------------
def test_run_and_baseflow_with_edge_distribution(tmp_path: Path) -> None:
    """simbl run solves each station; the base-flow mapping uses the profile of each station."""

    # smooth isentropic edge with a sharp leading edge
    gamma = 1.4
    gas_constant = R_AIR
    heat_capacity = gamma * gas_constant / (gamma - 1.0)
    x = np.linspace(0.0, 0.5, 6)
    uvel = 700.0 * (1.0 + 0.1 * np.tanh((x - 0.25) / 0.1))
    temp = 600.0 - uvel**2 / (2.0 * heat_capacity)
    pres = 5.0e5 * (temp / 600.0) ** (gamma / (gamma - 1.0))
    _write_csv(
        tmp_path / "edge.csv", {"x": x, "uvel_edge": uvel, "temp_edge": temp, "pres_edge": pres}
    )

    # config without [conditions]
    config_text = """\
equations = "falkner_skan"

[edge_distribution]
file = "edge.csv"

[numerics]
eta_max = 8.0
n_points = 801

[output]
filename = "station.json"
"""
    (tmp_path / "simbl_config.toml").write_text(config_text)
    result = CliRunner().invoke(cli, ["run", "-c", str(tmp_path / "simbl_config.toml")])
    assert result.exit_code == 0, result.output

    # station table and station files
    with (tmp_path / "station_stations.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert [row["status"] for row in rows] == ["converged"] * x.size
    for index, row in enumerate(rows):
        data = json.loads((tmp_path / row["file"]).read_text())
        assert data["metadata"]["station"]["x"] == pytest.approx(x[index], rel=0, abs=1e-15)
        assert data["metadata"]["inputs"]["beta"] == pytest.approx(float(row["beta"]), rel=1e-15)

    # map the stations after the first, each with its own profile
    edge_state = solve(mach=2.0, pres=float(pres[3]), temp=float(temp[3]))
    write_json(edge_state, tmp_path / "edge_state.json")
    _write_grid(tmp_path / "grid.hdf5", x[1:], np.linspace(0.0, 0.002, 41))
    station_files = ", ".join(f'"{row["file"]}"' for row in rows[1:])
    baseflow_text = f"""\
[baseflow]
solution_input = [{station_files}]
edge_state_input = "edge_state.json"
grid_input = "grid.hdf5"
output = "baseflow.hdf5"
edge_distribution = "edge.csv"
"""
    (tmp_path / "simbl_baseflow.toml").write_text(baseflow_text)
    result = CliRunner().invoke(
        cli, ["baseflow", "run", "-c", str(tmp_path / "simbl_baseflow.toml")]
    )
    assert result.exit_code == 0, result.output

    # wall temperature T_e theta(0) of each station's own profile
    flow = read_hdf5(tmp_path / "baseflow.hdf5").flow
    for line, row in enumerate(rows[1:]):
        profile = read(tmp_path / row["file"])
        expected_wall_temp = float(temp[line + 1]) * float(profile.theta[0])
        assert flow["temp"].data[line, 0, 0] == pytest.approx(expected_wall_temp, rel=1e-12)
        assert flow["pres"].data[line, 0, 0] == pytest.approx(float(pres[line + 1]), rel=1e-12)


def test_run_rejects_conditions_with_edge_distribution(tmp_path: Path) -> None:
    """[conditions] and [edge_distribution] exclude each other; --mach does not apply."""

    # both tables
    config_path = tmp_path / "simbl_config.toml"
    config_path.write_text(
        '[conditions]\nmach_edge = 2.0\ntemp_edge = 220.0\n\n[edge_distribution]\nfile = "edge.csv"\n'
    )
    result = CliRunner().invoke(cli, ["run", "-c", str(config_path)])
    assert result.exit_code == 1
    assert "exclude each other" in result.output

    # an override of a station condition
    config_path.write_text('[edge_distribution]\nfile = "edge.csv"\n')
    result = CliRunner().invoke(cli, ["run", "-c", str(config_path), "--mach", "3"])
    assert result.exit_code == 1
    assert "do not apply" in result.output

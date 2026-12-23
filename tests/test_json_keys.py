"""Pin the key names of simbl's JSON output.

The JSON file is simbl's only output format, and other tools read it. Each test writes a
solution and compares the keys at every level with the lists below, so that renaming,
adding or removing a key is a deliberate change: update the list here and the Output Files
page of the user guide (docs/user_guide/output_files/index.md) together.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from typer.testing import CliRunner

from simbl import SimilarityInputs, SolverOptions, solve_similarity, wall_quantities, write
from simbl.cli import cli

# --------------------------------------------------
# key lists of the JSON output
# --------------------------------------------------
TOP_KEYS = {"metadata", "profiles"}

# metadata of a planar solution written with inputs, options, result and wall quantities;
# a swept solution adds gp_wall, a station of an edge distribution adds station
METADATA_KEYS = {
    "schema_version",
    "generator",
    "generated",
    "inputs",
    "solver",
    "profile_transform",
    "numerics",
    "fpp_wall",
    "thetap_wall",
    "theta_wall",
    "convergence",
    "wall_quantities",
    "n_points",
}

GENERATOR_KEYS = {"name", "version"}

INPUT_KEYS = {
    "mach_edge",
    "temp_edge",
    "wall_bc",
    "temp_wall",
    "prandtl",
    "gamma",
    "beta",
    "psi_p",
    "viscosity_model",
    "viscosity_model_kwargs",
    "theta_wall",
}

SOLVER_KEYS = {"equations", "method"}

NUMERICS_KEYS = {
    "eta_max",
    "n_points",
    "tolerance",
    "max_iterations",
    "ode_method",
    "epsilon",
    "relaxation_factor",
    "equations",
    "continuation",
    "max_continuation_steps",
    "max_solve_time",
    "solver_method",
    "bvp_fallback",
    "fpp_edge_threshold",
    "thetap_edge_threshold",
    "gp_edge_threshold",
    "bdf_max_step_divisor",
    "store_history",
}

CONVERGENCE_KEYS = {
    "converged",
    "stop_reason",
    "continuation",
    "branch",
    "timed_out",
    "iterations",
    "shooting_vars",
    "residual",
    "residual_norm",
}

# one leg of a continuation path (convergence.continuation and the paths of the branch check)
LEG_KEYS = {"parameter", "start", "end", "steps", "reached"}

# the branch check of a direct solution with beta < 0 (convergence.branch)
BRANCH_KEYS = {
    "check",
    "connected",
    "confirmed_by",
    "direct_shooting_vars",
    "forward",
    "forward_difference",
    "backward",
    "backward_difference",
}

WALL_QUANTITY_KEYS = {
    "body",
    "C_w",
    "cf_sqrt_re_x",
    "cf_x_sqrt_re_x",
    "cf_z_sqrt_re_x",
    "q_w_h0e_sqrt_re_x",
    "St_sqrt_re_x",
    "reynolds_analogy",
    "theta_aw",
    "T_aw",
    "r",
    "delta99_sqrt_re_x",
    "displacement_thickness_sqrt_re_x",
    "momentum_thickness_sqrt_re_x",
}

STATION_KEYS = {"index", "x", "xi", "beta", "mach_edge", "temp_edge", "psi_p", "xi_divisor"}

PLANAR_PROFILE_KEYS = {"eta", "f", "fp", "fpp", "theta", "thetap"}

SWEPT_PROFILE_KEYS = PLANAR_PROFILE_KEYS | {"g", "gp"}


# --------------------------------------------------
# helpers
# --------------------------------------------------
def _solve_and_read(tmp_path: Path, inputs: SimilarityInputs, options: SolverOptions) -> dict:
    """Solve a case, write it with every optional block, and read the JSON back.

    Args:
        tmp_path: Folder for the JSON file.
        inputs: Physical inputs of the case.
        options: Solver options of the case.

    Returns:
        The parsed JSON document.
    """

    # solve the case and its wall quantities
    solution, result = solve_similarity(inputs, options)
    assert result.converged, result.stop_reason
    quantities = wall_quantities(solution, inputs, options=options)

    # write with inputs, options, result and wall quantities, then read the raw JSON
    path = tmp_path / "solution.json"
    write(
        solution,
        path,
        problem=inputs,
        solver_options=options,
        shooting_result=result,
        wall_quantities=quantities,
    )
    document = json.loads(path.read_text(encoding="utf-8"))

    return document


def _check_common_blocks(metadata: dict) -> None:
    """Check the metadata blocks that planar and swept solutions share.

    Args:
        metadata: The metadata object of a JSON solution.
    """

    # check: nested blocks of the metadata
    assert set(metadata["generator"]) == GENERATOR_KEYS
    assert set(metadata["inputs"]) == INPUT_KEYS
    assert set(metadata["solver"]) == SOLVER_KEYS
    assert set(metadata["numerics"]) == NUMERICS_KEYS
    assert set(metadata["convergence"]) == CONVERGENCE_KEYS
    assert set(metadata["wall_quantities"]) == WALL_QUANTITY_KEYS


# --------------------------------------------------
# tests
# --------------------------------------------------
def test_planar_json_keys(tmp_path: Path) -> None:
    """A planar solution with beta < 0 (so the branch check runs) has every pinned key."""

    # planar isothermal case with an adverse pressure gradient
    inputs = SimilarityInputs(
        mach_edge=2.0, temp_edge=220.0, wall_bc="isothermal", temp_wall=300.0, beta=-0.03
    )
    options = SolverOptions(equations="falkner_skan")
    document = _solve_and_read(tmp_path, inputs, options)
    metadata = document["metadata"]

    # check: top level, metadata and its blocks, profiles
    assert set(document) == TOP_KEYS
    assert set(metadata) == METADATA_KEYS
    _check_common_blocks(metadata)
    assert set(document["profiles"]) == PLANAR_PROFILE_KEYS

    # check: the branch record and the legs of its forward path
    branch = metadata["convergence"]["branch"]
    assert set(branch) == BRANCH_KEYS
    for leg in branch["forward"]:
        assert set(leg) == LEG_KEYS


def test_swept_json_keys(tmp_path: Path) -> None:
    """A swept solution adds gp_wall to the metadata and g, gp to the profiles."""

    # swept adiabatic case
    inputs = SimilarityInputs(mach_edge=2.0, temp_edge=220.0, psi_p=30.0)
    options = SolverOptions(equations="falkner_skan_cooke")
    document = _solve_and_read(tmp_path, inputs, options)
    metadata = document["metadata"]

    # check: top level, metadata and its blocks, profiles
    assert set(document) == TOP_KEYS
    assert set(metadata) == METADATA_KEYS | {"gp_wall"}
    _check_common_blocks(metadata)
    assert set(document["profiles"]) == SWEPT_PROFILE_KEYS


def test_station_json_keys(tmp_path: Path) -> None:
    """simbl run on an edge distribution adds the station record to each station file."""

    # flat-plate edge (constant edge state) at four stations
    x = np.linspace(0.0, 0.3, 4)
    columns = {
        "x": x,
        "uvel_edge": np.full_like(x, 500.0),
        "temp_edge": np.full_like(x, 220.0),
        "pres_edge": np.full_like(x, 2500.0),
    }
    with (tmp_path / "edge.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns.keys())
        writer.writerows(zip(*columns.values(), strict=True))

    # config of the edge-distribution run
    config_text = """\
equations = "falkner_skan"

[edge_distribution]
file = "edge.csv"

[output]
filename = "station.json"
"""
    config_path = tmp_path / "simbl_config.toml"
    config_path.write_text(config_text)

    # run every station
    result = CliRunner().invoke(cli, ["run", "-q", "-c", str(config_path)])
    assert result.exit_code == 0, result.output

    # check: metadata and station record of the last station file
    station_files = sorted(tmp_path.glob("station_*.json"))
    assert station_files
    document = json.loads(station_files[-1].read_text(encoding="utf-8"))
    metadata = document["metadata"]
    assert set(metadata) == METADATA_KEYS | {"station"}
    _check_common_blocks(metadata)
    assert set(metadata["station"]) == STATION_KEYS

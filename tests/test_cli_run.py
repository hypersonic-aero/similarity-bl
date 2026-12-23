"""Tests for `simbl run`: the config file by default name or with --config / -c."""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from simbl.cli import cli

runner = CliRunner()


# --------------------------------------------------
# run
# --------------------------------------------------
@pytest.mark.parametrize("use_option", [True, False])
def test_run_reads_the_default_config_or_the_one_given(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, use_option: bool
) -> None:
    """The Blasius example runs with -c, and as simbl_config.toml without it."""

    # copy the example into the test folder
    monkeypatch.chdir(tmp_path)
    copied = runner.invoke(cli, ["examples", "blasius"])
    assert copied.exit_code == 0, copied.output

    # run it: with -c, or renamed to the default config name
    if use_option:
        arguments = ["run", "-c", "blasius.toml"]
    else:
        Path("blasius.toml").rename("simbl_config.toml")
        arguments = ["run"]
    result = runner.invoke(cli, arguments)

    # check: Blasius wall shear, and the output file
    assert result.exit_code == 0, result.output
    assert "f''(0) = 0.4697" in result.output
    assert (tmp_path / "simbl.json").is_file()


def test_run_without_a_config_is_one_error_line(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """No simbl_config.toml in the folder: one error line, exit code 1."""

    # run in an empty folder
    monkeypatch.chdir(tmp_path)
    result = runner.invoke(cli, ["run"])

    # check
    assert result.exit_code == 1
    assert "error: config file not found: simbl_config.toml" in result.output


# --------------------------------------------------
# wall quantities in the run summary and the output metadata
# --------------------------------------------------
EXAMPLE_CONFIG = """\
equations = "falkner_skan"
[conditions]
mach_edge = 4.82
temp_edge = 79.69571
body = "{body}"
[wall]
type = "isothermal"
temp_wall = 300.0
[output]
filename = "{filename}"
"""


@pytest.mark.parametrize("body", ["planar", "cone"])
def test_run_writes_wall_quantities(tmp_path: Path, body: str) -> None:
    """simbl run prints the wall quantities and writes them to the JSON metadata."""

    # write the worked example's 300 K wall
    config_path = tmp_path / "simbl_config.toml"
    config_path.write_text(EXAMPLE_CONFIG.format(body=body, filename="simbl.json"))
    result = runner.invoke(cli, ["run", "-c", str(config_path)])
    assert result.exit_code == 0, result.output

    # check: the summary and the metadata; the cone has sqrt(3) times the flat-plate c_f
    assert "c_f sqrt(Re_x)" in result.output
    metadata = json.loads((tmp_path / "simbl.json").read_text())["metadata"]
    quantities = metadata["wall_quantities"]
    factor = {"planar": 1.0, "cone": 3.0**0.5}[body]
    assert quantities["body"] == body
    assert quantities["cf_sqrt_re_x"] == pytest.approx(0.6406 * factor, abs=1e-4 * factor)
    assert quantities["St_sqrt_re_x"] == pytest.approx(0.3989 * factor, abs=1e-4 * factor)
    assert quantities["r"] == pytest.approx(0.8439, abs=1e-4)


def test_run_adiabatic_wall_writes_null_stanton(tmp_path: Path) -> None:
    """St is undefined on an adiabatic wall: printed as undefined and written as null."""

    # adiabatic wall of the worked example
    config_text = EXAMPLE_CONFIG.format(body="planar", filename="simbl.json")
    config_text = config_text.replace(
        'type = "isothermal"\ntemp_wall = 300.0', 'type = "adiabatic"'
    )
    config_path = tmp_path / "simbl_config.toml"
    config_path.write_text(config_text)
    result = runner.invoke(cli, ["run", "-c", str(config_path)])
    assert result.exit_code == 0, result.output

    # check
    assert "undefined (adiabatic wall)" in result.output
    quantities = json.loads((tmp_path / "simbl.json").read_text())["metadata"]["wall_quantities"]
    assert quantities["St_sqrt_re_x"] is None
    assert quantities["T_aw"] == pytest.approx(392.2, abs=0.05)


def test_run_swept_example_writes_both_skin_frictions(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The swept example reports the chordwise, the spanwise and the resultant c_f."""

    # copy and run the swept example
    monkeypatch.chdir(tmp_path)
    copied = runner.invoke(cli, ["examples", "swept_plate_mach6"])
    assert copied.exit_code == 0, copied.output
    result = runner.invoke(cli, ["run", "-c", "swept_plate_mach6.toml"])

    # check
    assert result.exit_code == 0, result.output
    assert "c_f,x sqrt(Re_x)" in result.output
    assert "c_f,z sqrt(Re_x)" in result.output
    assert "c_f sqrt(Re_x), resultant" in result.output


def test_run_rejects_cone_with_pressure_gradient(tmp_path: Path) -> None:
    """A cone with beta != 0 is a config error."""

    # cone with a pressure gradient
    config_text = EXAMPLE_CONFIG.format(body="cone", filename="simbl.json")
    config_text = config_text.replace('body = "cone"', 'body = "cone"\nbeta = 0.5')
    config_path = tmp_path / "simbl_config.toml"
    config_path.write_text(config_text)
    result = runner.invoke(cli, ["run", "-c", str(config_path)])

    # check
    assert result.exit_code == 1
    assert "body = 'cone' needs beta = 0" in result.output


def test_run_rejects_a_misspelled_key(tmp_path: Path) -> None:
    """A misspelled key is one error line that names the table and the key."""

    # tolerance misspelled in [numerics]
    config_text = EXAMPLE_CONFIG.format(body="planar", filename="simbl.json")
    config_text += "\n[numerics]\ntolerence = 1e-9\n"
    config_path = tmp_path / "simbl_config.toml"
    config_path.write_text(config_text)
    result = runner.invoke(cli, ["run", "-c", str(config_path)])

    # check: exit code 1 and one line
    lines = [line for line in result.output.splitlines() if line.strip()]
    assert result.exit_code == 1
    assert len(lines) == 1, result.output
    assert lines[0].endswith("[numerics] tolerence: unknown key")


# --------------------------------------------------
# failed solves: one error line, no solution file
# --------------------------------------------------
FAILING_CONFIG = """\
equations = "falkner_skan"

[conditions]
mach_edge = 2.0
temp_edge = 220.0
beta = -0.5

[numerics]
max_iterations = 1

[output]
filename = "simbl.json"
"""


@pytest.mark.filterwarnings("ignore:max_iterations = 1 is very low")
def test_failed_run_is_one_error_line_and_no_file(tmp_path: Path) -> None:
    """A solve that does not converge exits 1 with one error line and writes no file."""

    # beta = -0.5 has no attached solution; one Newton iteration keeps the attempt short
    config_path = tmp_path / "simbl_config.toml"
    config_path.write_text(FAILING_CONFIG)
    result = runner.invoke(cli, ["run", "-c", str(config_path)])

    # check: exit code 1, one error line, no solution file
    lines = [line for line in result.output.splitlines() if line.strip()]
    assert result.exit_code == 1
    assert len(lines) == 1, result.output
    assert lines[0].startswith("error: solve did not converge")
    assert not (tmp_path / "simbl.json").exists()


@pytest.mark.filterwarnings("ignore:max_iterations = 1 is very low")
def test_edge_distribution_writes_the_converged_stations(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A station that does not converge gets no file; the others are written, exit code 1."""

    import dataclasses

    import simbl.solver

    # flat-plate edge (constant edge state) at five stations
    lines = ["x,uvel_edge,temp_edge,pres_edge"]
    for x in (0.0, 0.1, 0.2, 0.3, 0.4):
        lines.append(f"{x},500.0,220.0,2500.0")
    (tmp_path / "edge.csv").write_text("\n".join(lines) + "\n")
    config_path = tmp_path / "simbl_config.toml"
    config_path.write_text(
        'equations = "falkner_skan"\n\n[edge_distribution]\nfile = "edge.csv"\n\n'
        '[output]\nfilename = "station.json"\n'
    )

    # station 2 (the third solve) fails: the real solver with one iteration and no continuation
    real_solve = simbl.solver.solve_similarity
    calls = []

    def solve_failing_at_station_2(problem, options, **kwargs):
        calls.append(problem)
        if len(calls) == 3:
            options = dataclasses.replace(options, max_iterations=1, continuation=False)
            kwargs = {}
        result = real_solve(problem, options, **kwargs)

        return result

    monkeypatch.setattr(simbl.solver, "solve_similarity", solve_failing_at_station_2)
    result = runner.invoke(cli, ["run", "-q", "-c", str(config_path)])

    # check: exit code 1, one error line naming station 2, files of the other stations only
    output_lines = [line for line in result.output.splitlines() if line.strip()]
    assert result.exit_code == 1
    assert len(output_lines) == 1, result.output
    assert output_lines[0].startswith("error: station(s) 2 did not converge; 4 of 5 written")
    written = sorted(path.name for path in tmp_path.glob("station_*.json"))
    assert written == [
        "station_000.json",
        "station_001.json",
        "station_003.json",
        "station_004.json",
    ]
    table = (tmp_path / "station_stations.csv").read_text()
    assert "not converged" in table

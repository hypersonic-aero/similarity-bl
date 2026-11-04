"""Tests for `simbl run`: the config file by default name or with --config / -c."""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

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
    assert any(tmp_path.glob("*.dat"))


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

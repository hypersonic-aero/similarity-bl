"""Tests that the BVP path of Falkner-Skan-Cooke reports the same wall values as shooting.

The cases use a small eta_max (8) and a moderate edge Mach number, so that
shooting converges and gives the reference for the BVP path.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from simbl import SimilarityInputs, solve_similarity
from simbl.io import write
from simbl.solver.options import SolverOptions


# --------------------------------------------------
# shooting and BVP give the same wall values in the result and in the file
# --------------------------------------------------
@pytest.mark.parametrize(
    "wall",
    [
        {"wall_bc": "adiabatic"},
        {"wall_bc": "isothermal", "temp_wall": 440.0},
    ],
    ids=["adiabatic", "isothermal"],
)
def test_fsc_bvp_reports_shooting_wall_values(tmp_path: Path, wall: dict) -> None:
    """Every wall value reported by the BVP path equals the shooting one."""
    problem = SimilarityInputs(mach_edge=2.0, temp_edge=220.0, psi_p=30.0, **wall)

    wall_values = {}
    metadata = {}
    for method in ("shooting", "bvp"):
        options = SolverOptions(eta_max=8.0, equations="falkner_skan_cooke", solver_method=method)
        solution, result = solve_similarity(problem, options)
        assert result.converged, f"{method} did not converge"

        # shooting variables in shooting order: f''(0), g'(0), then theta'(0) or theta(0)
        theta_unknown = solution.thetap[0] if wall["wall_bc"] == "isothermal" else solution.theta[0]
        np.testing.assert_allclose(
            result.shooting_vars,
            [solution.fpp[0], solution.gp[0], theta_unknown],
            rtol=0.0,
            atol=1e-12,
        )
        wall_values[method] = result.shooting_vars

        # wall values written to file
        fname = tmp_path / f"{method}.json"
        write(solution, fname, problem=problem, solver_options=options, shooting_result=result)
        metadata[method] = json.loads(fname.read_text(encoding="utf-8"))["metadata"]

    # the BVP tolerance is 1e-6
    np.testing.assert_allclose(wall_values["bvp"], wall_values["shooting"], rtol=0.0, atol=1e-5)
    for key in ("fpp_wall", "thetap_wall", "theta_wall", "gp_wall"):
        np.testing.assert_allclose(
            metadata["bvp"][key], metadata["shooting"][key], rtol=0.0, atol=1e-5, err_msg=key
        )
    np.testing.assert_allclose(
        metadata["bvp"]["convergence"]["shooting_vars"],
        metadata["shooting"]["convergence"]["shooting_vars"],
        rtol=0.0,
        atol=1e-5,
    )

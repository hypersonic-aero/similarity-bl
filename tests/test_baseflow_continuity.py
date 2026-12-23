"""Tests that mapped base flows satisfy continuity, d(rho u)/dx + d(rho v)/dy = 0.

The similarity profiles come from cases that converge by shooting: a small
eta_max (8) and a moderate edge Mach number (2).
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from cfd_io import Dataset, StructuredGrid, read_hdf5, write_hdf5
from flow_state import solve
from flow_state.io import write_json
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline

from simbl import SimilarityInputs, solve_similarity
from simbl.baseflow import BaseflowConfig, map_baseflow_to_grid
from simbl.io import write
from simbl.solver.falkner_skan.solution import FalknerSkanSolution
from simbl.solver.options import SolverOptions
from simbl.solver.shooting import ShootingResult

MACH_EDGE = 2.0
TEMP_EDGE = 220.0


# --------------------------------------------------
# helpers
# --------------------------------------------------
def _solve(
    beta: float,
) -> tuple[SimilarityInputs, SolverOptions, FalknerSkanSolution, ShootingResult]:
    """Converged adiabatic profile at Mach 2."""
    problem = SimilarityInputs(mach_edge=MACH_EDGE, temp_edge=TEMP_EDGE, beta=beta)
    options = SolverOptions(eta_max=8.0, n_points=2001)
    solution, result = solve_similarity(problem, options)
    assert result.converged
    return problem, options, solution, result


def _continuity_residual(
    x: np.ndarray, y: np.ndarray, rho_u: np.ndarray, rho_v: np.ndarray
) -> tuple[float, float]:
    """Second-order residual of continuity at the middle station of three.

    Returns the largest |d(rho u)/dx + d(rho v)/dy| and the largest |d(rho u)/dx|.
    """
    drhou_dx = (rho_u[2] - rho_u[0]) / (x[2] - x[0])
    drhov_dy = np.gradient(rho_v[1], y, edge_order=2)
    residual = drhou_dx + drhov_dy

    # largest residual and the scale it is compared with
    max_residual = float(np.max(np.abs(residual)))
    scale = float(np.max(np.abs(drhou_dx)))

    return max_residual, scale


# --------------------------------------------------
# beta = 0: the mapped field of map_baseflow_to_grid
# --------------------------------------------------
def test_mapped_flat_plate_base_flow_satisfies_continuity(tmp_path: Path) -> None:
    """d(rho u)/dx + d(rho v)/dy vanishes to the discretization error."""
    problem, options, solution, result = _solve(beta=0.0)
    profile_path = tmp_path / "simbl.json"
    write(solution, profile_path, problem=problem, solver_options=options, shooting_result=result)

    edge_path = tmp_path / "edge_state.json"
    write_json(solve(mach=MACH_EDGE, pres=2500.0, temp=TEMP_EDGE), edge_path)

    # three close stations and a fine wall-normal grid inside the boundary layer
    x = np.array([0.99, 1.0, 1.01])
    y = np.linspace(0.0, 0.004, 801)
    grid = StructuredGrid(
        x=np.broadcast_to(x[:, None, None], (3, y.size, 1)).copy(),
        y=np.broadcast_to(y[None, :, None], (3, y.size, 1)).copy(),
        z=np.zeros((3, y.size, 1)),
    )
    grid_path = tmp_path / "grid.hdf5"
    write_hdf5(grid_path, Dataset(grid=grid), dtype="f8")

    output_path = map_baseflow_to_grid(
        BaseflowConfig(
            solution_input=profile_path,
            edge_state_input=edge_path,
            grid_input=grid_path,
            output=tmp_path / "baseflow.hdf5",
        )
    )
    flow = read_hdf5(output_path).flow
    dens = flow["dens"].data[:, :, 0]
    rho_u = dens * flow["uvel"].data[:, :, 0]
    rho_v = dens * flow["vvel"].data[:, :, 0]

    # the grid ends inside the mapped domain (no edge fill)
    max_residual, scale = _continuity_residual(x, y, rho_u, rho_v)
    assert max_residual < 1e-3 * scale


# --------------------------------------------------
# beta != 0: the Levy-Lees wall-normal velocity on an edge that varies with x
# --------------------------------------------------
@pytest.mark.parametrize("beta", [-0.05, 0.0, 0.1])
def test_levy_lees_wall_normal_velocity_satisfies_continuity(beta: float) -> None:
    """The Levy-Lees v satisfies continuity for a power-law edge, U_e ~ x^m.

    The edge is isentropic, d(ln rho_e) = -M_e^2 d(ln U_e), and rho_e*mu_e is
    constant, so xi = rho_e*mu_e*U_e*x/(m + 1) as in eta2y. M_e is held
    constant over the three stations.
    """
    from simbl.baseflow.mapper import _levy_lees_wall_normal_velocity

    _, _, solution, _ = _solve(beta=beta)
    m = beta / (2.0 - beta)

    # edge at the reference station x0 = 1 m
    uvel0 = 600.0
    dens0 = 0.04
    visc0 = 1.4e-5

    def edge(x: float) -> tuple[float, float, float]:
        ratio = x / 1.0
        uvel = uvel0 * ratio**m
        dens = dens0 * ratio ** (-(MACH_EDGE**2) * m)
        visc = visc0 * ratio ** (MACH_EDGE**2 * m)
        return uvel, dens, visc

    # physical coordinate of the similarity grid: y = sqrt(2 xi)/(rho_e U_e) * int_0^eta theta
    stretched = cumulative_trapezoid(solution.theta, solution.eta, initial=0.0)
    x = np.array([0.99, 1.0, 1.01])
    y = np.linspace(0.0, 0.003, 601)
    rho_u = np.empty((3, y.size))
    rho_v = np.empty((3, y.size))
    for i, x_station in enumerate(x):
        uvel, dens, visc = edge(x_station)
        xi = dens * visc * uvel * x_station / (m + 1.0)
        y_source = np.sqrt(2.0 * xi) / (dens * uvel) * stretched
        assert y_source[-1] > y[-1]
        vvel = _levy_lees_wall_normal_velocity(
            eta=solution.eta,
            f=solution.f,
            fp=solution.fp,
            theta=solution.theta,
            x=x_station,
            uvel_edge=uvel,
            nu_edge=visc / dens,
            beta=beta,
            mach_edge=MACH_EDGE,
        )
        rho = dens / solution.theta
        rho_u[i] = CubicSpline(y_source, rho * uvel * solution.fp)(y)
        rho_v[i] = CubicSpline(y_source, rho * vvel)(y)

    max_residual, scale = _continuity_residual(x, y, rho_u, rho_v)
    assert max_residual < 1e-3 * scale

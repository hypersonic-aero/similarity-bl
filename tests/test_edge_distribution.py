"""Tests for edge distributions along a body: xi by quadrature and the local beta.

The edges are written here: power laws (closed-form xi and beta), a flat plate, a sharp
cone, stagnation points and a smooth isentropic acceleration.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
from gas_models.constants import R_AIR
from scipy.integrate import quad
from typer.testing import CliRunner

from simbl import SimilarityInputs, SolverOptions, eta2y, solve_similarity, wall_quantities
from simbl.cli import cli
from simbl.io import write
from simbl.solver.solution import SimilaritySolution
from simbl.transform import edge_distribution, local_similarity_inputs, read_edge_distribution

# gas and total state of the isentropic test edge
GAMMA = 1.4
GAS_CONSTANT = R_AIR
CP = GAMMA * GAS_CONSTANT / (GAMMA - 1.0)
TEMP_TOTAL = 600.0
PRES_TOTAL = 5.0e5

# a smooth temperature-like profile for eta2y
ETA = np.linspace(0.0, 10.0, 201)
THETA = 1.0 + 2.0 * np.exp(-ETA)


# --------------------------------------------------
# helpers
# --------------------------------------------------
def _grid(kind: str, n_intervals: int, length: float = 1.0, start: float = 0.0) -> np.ndarray:
    """Stations from start to start + length: uniform, or clustered at the first station."""
    parameter = np.linspace(0.0, 1.0, n_intervals + 1)
    if kind == "uniform":
        surface_distance = length * parameter
    else:
        surface_distance = length * np.expm1(3.0 * parameter) / np.expm1(3.0)
    x = start + surface_distance
    return x


def _sutherland(temp: np.ndarray) -> np.ndarray:
    """Sutherland viscosity of air, as gas_models' air preset."""
    visc = 1.716e-5 * (temp / 273.15) ** 1.5 * (273.15 + 110.4) / (temp + 110.4)
    return visc


def _isentropic_edge(uvel: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """T_e, p_e, rho_e, mu_e of an isentropic edge with the total state above."""
    temp = TEMP_TOTAL - uvel**2 / (2.0 * CP)
    pres = PRES_TOTAL * (temp / TEMP_TOTAL) ** (GAMMA / (GAMMA - 1.0))
    dens = pres / (GAS_CONSTANT * temp)
    visc = _sutherland(temp)
    return temp, pres, dens, visc


def _smooth_uvel(x: np.ndarray) -> np.ndarray:
    """Sharp leading edge followed by a smooth expansion."""
    uvel = 700.0 * (1.0 + 0.1 * np.tanh((x - 0.4) / 0.15))
    return uvel


# --------------------------------------------------
# power law given as a distribution: closed-form xi, beta and y
# --------------------------------------------------
@pytest.mark.parametrize("exponent", [0.1, 0.5, 1.0 / 3.0])
@pytest.mark.parametrize("kind", ["uniform", "stretched"])
def test_power_law_distribution_gives_closed_form(exponent: float, kind: str) -> None:
    """U_e = a s^m with constant rho_e mu_e: xi, beta and y(eta) of the power law to 1e-8."""

    # power-law edge with its leading edge at x_0 = 0.2 m
    x = _grid(kind, 40, length=0.8, start=0.2)
    surface_distance = x - x[0]
    uvel = 600.0 * surface_distance**exponent
    dens = np.full(x.size, 0.05)
    visc = np.full(x.size, 1.8e-5)
    distribution = edge_distribution(x, uvel, dens_edge=dens, visc_edge=visc)

    # closed form: xi = rho mu a s^(m+1)/(m+1), beta = 2m/(m+1) at every station
    xi_exact = dens * visc * uvel * surface_distance / (exponent + 1.0)
    beta_exact = 2.0 * exponent / (exponent + 1.0)
    np.testing.assert_allclose(distribution.xi, xi_exact, rtol=1e-8, atol=0.0)
    np.testing.assert_allclose(distribution.beta, beta_exact, rtol=0.0, atol=1e-8)
    np.testing.assert_allclose(distribution.xi_divisor, exponent + 1.0, rtol=1e-8)
    assert distribution.xi_source == "quadrature"
    assert distribution.beta_source == "differences"

    # y(eta) at every station after the first, against the power-law path
    for index in range(1, x.size):
        y_distribution = eta2y(
            ETA, THETA, float(x[index]), transform="levy_lees", edge=distribution
        )
        y_power_law = eta2y(
            ETA,
            THETA,
            float(surface_distance[index]),
            float(dens[index]),
            float(uvel[index]),
            float(visc[index]),
            beta=beta_exact,
            transform="levy_lees",
        )
        np.testing.assert_allclose(y_distribution, y_power_law, rtol=1e-8, atol=0.0)


# --------------------------------------------------
# flat plate given as a distribution: the beta = 0 result
# --------------------------------------------------
def test_flat_plate_distribution_gives_beta_zero_result() -> None:
    """Constant edge state: xi = rho mu U s, beta = 0, k = 1 and the beta = 0 y, to 1e-10."""

    # constant edge on a non-uniform set of stations
    x = _grid("stretched", 30, length=1.5)
    uvel = np.full(x.size, 650.0)
    temp, pres, dens, visc = _isentropic_edge(uvel)
    distribution = edge_distribution(x, uvel, temp_edge=temp, pres_edge=pres)

    # check xi, beta and k
    xi_exact = dens * visc * uvel * x
    np.testing.assert_allclose(distribution.xi, xi_exact, rtol=1e-10, atol=0.0)
    np.testing.assert_allclose(distribution.beta, 0.0, rtol=0.0, atol=1e-10)
    np.testing.assert_allclose(distribution.xi_divisor, 1.0, rtol=1e-10)

    # y against the beta = 0 power-law path
    for index in (1, 10, x.size - 1):
        y_distribution = eta2y(
            ETA, THETA, float(x[index]), transform="levy_lees", edge=distribution
        )
        y_flat_plate = eta2y(
            ETA,
            THETA,
            float(x[index]),
            float(dens[0]),
            float(uvel[0]),
            float(visc[0]),
            transform="levy_lees",
        )
        np.testing.assert_allclose(y_distribution, y_flat_plate, rtol=1e-10, atol=0.0)


# --------------------------------------------------
# non-uniform spacing: same xi as a fine uniform distribution, second order
# --------------------------------------------------
def test_nonuniform_spacing_converges_to_fine_uniform_xi() -> None:
    """Stretched stations give the xi of a fine uniform set within the quadrature error, at order 2."""

    # smooth isentropic edge with a sharp leading edge
    def build(x: np.ndarray):
        uvel = _smooth_uvel(x)
        temp, pres, dens, visc = _isentropic_edge(uvel)
        distribution = edge_distribution(x, uvel, dens_edge=dens, visc_edge=visc)
        return distribution

    # reference: a fine uniform distribution, and adaptive quadrature as its check
    length = 1.0
    fine = build(_grid("uniform", 20480, length=length))
    xi_fine = float(fine.xi[-1])

    def integrand(position: float) -> float:
        uvel = _smooth_uvel(np.array([position]))
        _, _, dens, visc = _isentropic_edge(uvel)
        return float(dens[0] * visc[0] * uvel[0])

    xi_adaptive, _ = quad(integrand, 0.0, length, epsabs=0.0, epsrel=1e-13, limit=200)
    assert abs(xi_fine / xi_adaptive - 1.0) < 1e-9

    # stretched stations: error at x = L against the fine uniform xi, halving the spacing
    errors = []
    for n_intervals in (20, 40, 80, 160, 320):
        stretched = build(_grid("stretched", n_intervals, length=length))
        errors.append(abs(float(stretched.xi[-1]) / xi_fine - 1.0))
    orders = [math.log2(errors[index] / errors[index + 1]) for index in range(len(errors) - 1)]

    # second order once the spacing resolves the edge (the coarsest pair gives 2.16), and
    # within the quadrature error of the finest stretched set
    assert all(1.9 < order < 2.1 for order in orders[1:]), orders
    assert errors[-1] < 1e-5


# --------------------------------------------------
# sharp cone (j = 1, Mangler): the cone factors
# --------------------------------------------------
def test_sharp_cone_distribution_gives_cone_factors() -> None:
    """r_w = s sin(theta_c), uniform edge: xi = rho mu U r_w^2 s/3, k = 3, the cone's y and wall factors."""

    # uniform edge on a 10 deg cone, stations along the surface from the tip
    x = _grid("stretched", 25, length=0.6)
    radius = x * math.sin(math.radians(10.0))
    uvel = np.full(x.size, 900.0)
    temp, pres, dens, visc = _isentropic_edge(uvel)
    distribution = edge_distribution(x, uvel, temp_edge=temp, pres_edge=pres, radius_wall=radius)

    # check xi, beta and k = m + 1 + 2j = 3
    assert distribution.geometry_index == 1
    xi_exact = dens * visc * uvel * radius**2 * x / 3.0
    np.testing.assert_allclose(distribution.xi, xi_exact, rtol=1e-12, atol=0.0)
    np.testing.assert_allclose(distribution.beta, 0.0, rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(distribution.xi_divisor, 3.0, rtol=1e-12)

    # y: the cone of the power-law path, the flat plate's y divided by sqrt(3)
    for index in (1, 12, x.size - 1):
        y_distribution = eta2y(
            ETA, THETA, float(x[index]), transform="levy_lees", edge=distribution
        )
        y_cone = eta2y(
            ETA,
            THETA,
            float(x[index]),
            float(dens[0]),
            float(uvel[0]),
            float(visc[0]),
            body="cone",
            transform="levy_lees",
        )
        np.testing.assert_allclose(y_distribution, y_cone, rtol=1e-12, atol=0.0)

    # wall quantities with the station's k: the cone factors of the power-law path
    stations = local_similarity_inputs(distribution)
    problem = SimilarityInputs(
        mach_edge=float(stations.mach_edge[5]),
        temp_edge=float(stations.temp_edge[5]),
        wall_bc="isothermal",
        temp_wall=300.0,
    )
    solution, info = solve_similarity(problem)
    assert info.converged
    cone = wall_quantities(solution, problem, body="cone")
    station = wall_quantities(solution, problem, xi_divisor=float(stations.xi_divisor[5]))
    plate = wall_quantities(solution, problem)
    root3 = math.sqrt(3.0)
    assert station.cf_sqrt_re_x == pytest.approx(cone.cf_sqrt_re_x, rel=1e-12)
    assert station.St_sqrt_re_x == pytest.approx(cone.St_sqrt_re_x, rel=1e-12)
    assert station.momentum_thickness_sqrt_re_x == pytest.approx(
        cone.momentum_thickness_sqrt_re_x, rel=1e-12
    )
    assert station.cf_sqrt_re_x == pytest.approx(root3 * plate.cf_sqrt_re_x, rel=1e-12)


# --------------------------------------------------
# first station: stagnation point and sharp leading edge
# --------------------------------------------------
@pytest.mark.parametrize(("geometry_index", "beta_expected"), [(0, 1.0), (1, 0.5)])
def test_stagnation_point_beta(geometry_index: int, beta_expected: float) -> None:
    """U_e = a s at a stagnation point: beta_0 = 1 (plane) and 1/2 (axisymmetric, r_w = s).

    After the first station, beta converges at second order to the exact
    2 xi U_e'/(rho_e mu_e U_e^2 r_w^(2j)) with xi from adaptive quadrature.
    """

    # linear edge velocity near the stagnation point, with the isentropic edge state
    slope = 3.0e4

    def integrand(position: float) -> float:
        uvel = np.array([slope * position])
        _, _, dens, visc = _isentropic_edge(uvel)
        return float(dens[0] * visc[0] * uvel[0] * position ** (2 * geometry_index))

    errors = []
    for n_intervals in (20, 40, 80):
        x = _grid("uniform", n_intervals, length=0.01)
        uvel = slope * x
        temp, pres, dens, visc = _isentropic_edge(uvel)
        radius = None
        if geometry_index == 1:
            radius = x.copy()
        distribution = edge_distribution(
            x, uvel, dens_edge=dens, visc_edge=visc, temp_edge=temp, radius_wall=radius
        )

        # the limit at the first station, M_e = 0 there
        assert distribution.beta[0] == pytest.approx(beta_expected, rel=1e-12)
        assert distribution.mach_edge[0] == 0.0

        # exact beta after the first station
        xi_exact = np.array(
            [quad(integrand, 0.0, position, epsabs=0.0, epsrel=1e-13)[0] for position in x[1:]]
        )
        integrand_values = np.array([integrand(position) for position in x[1:]])
        beta_exact = 2.0 * xi_exact * slope / (integrand_values * uvel[1:])
        errors.append(float(np.max(np.abs(distribution.beta[1:] - beta_exact))))

    # second order
    assert errors[0] / errors[1] > 3.5 and errors[1] / errors[2] > 3.5, errors


def test_sharp_leading_edge_beta_is_zero() -> None:
    """U_e(x_0) > 0: beta_0 = 0, and the stations after it come from the differences."""

    x = _grid("uniform", 40)
    uvel = _smooth_uvel(x)
    temp, pres, _, _ = _isentropic_edge(uvel)
    distribution = edge_distribution(x, uvel, temp_edge=temp, pres_edge=pres)
    assert distribution.beta[0] == 0.0
    assert distribution.xi_divisor[0] == 1.0


# --------------------------------------------------
# d ln rho_e: from the rho_e column, or the isentropic fallback
# --------------------------------------------------
def test_density_derivative_from_data_and_isentropic_fallback() -> None:
    """On an isentropic edge, 2 d ln rho_e/d ln xi from rho_e data and from -(U_e/a_e)^2 beta agree."""

    # smooth isentropic edge, fine stations
    x = _grid("uniform", 400)
    uvel = _smooth_uvel(x)
    temp, pres, dens, visc = _isentropic_edge(uvel)

    # rho_e column given: differences of ln rho_e; T_e and p_e given: isentropic relation
    from_data = edge_distribution(x, uvel, dens_edge=dens, visc_edge=visc, temp_edge=temp)
    fallback = edge_distribution(x, uvel, temp_edge=temp, pres_edge=pres)
    assert from_data.dens_derivative_source == "data"
    assert fallback.dens_derivative_source == "isentropic"

    # same xi (rho_e = p_e/(R T_e), mu_e = mu(T_e)), and the same density derivative to the
    # difference error; xi = 0 at the first station leaves it undefined there
    np.testing.assert_allclose(fallback.xi, from_data.xi, rtol=1e-12)
    assert np.isnan(from_data.dens_log_derivative[0]) and np.isnan(fallback.dens_log_derivative[0])
    window = x >= 0.1
    difference = np.abs(
        from_data.dens_log_derivative[window] - fallback.dens_log_derivative[window]
    )
    assert np.max(difference) < 1e-4
    expected = -(fallback.mach_edge**2) * fallback.beta
    np.testing.assert_allclose(fallback.dens_log_derivative[1:], expected[1:], rtol=1e-12)


# --------------------------------------------------
# user-supplied beta and xi
# --------------------------------------------------
def test_given_beta_and_xi_are_used_as_given() -> None:
    """A beta column replaces the differences; a xi column replaces the quadrature."""

    x = _grid("uniform", 20)
    uvel = _smooth_uvel(x)
    temp, pres, dens, visc = _isentropic_edge(uvel)
    reference = edge_distribution(x, uvel, dens_edge=dens, visc_edge=visc, temp_edge=temp)

    # beta as given
    beta_given = np.linspace(0.0, 0.3, x.size)
    with_beta = edge_distribution(
        x, uvel, dens_edge=dens, visc_edge=visc, temp_edge=temp, beta=beta_given
    )
    assert with_beta.beta_source == "given"
    np.testing.assert_array_equal(with_beta.beta, beta_given)

    # xi as given (no rho_e or mu_e needed for xi, T_e for the Mach number)
    with_xi = edge_distribution(x, uvel, xi=reference.xi, temp_edge=temp)
    assert with_xi.xi_source == "given"
    np.testing.assert_array_equal(with_xi.xi, reference.xi)
    np.testing.assert_allclose(with_xi.beta, reference.beta, rtol=0.0, atol=1e-14)


# --------------------------------------------------
# swept wing: psi_p and M_e = Q_e/a_e
# --------------------------------------------------
def test_swept_local_inputs() -> None:
    """With W_e: tan(psi_p) = W_e/U_e, M_e = Q_e/a_e, and xi and beta from the chordwise U_e."""

    x = _grid("uniform", 30)
    uvel = _smooth_uvel(x)
    wvel = np.full(x.size, 500.0)
    temp = np.full(x.size, 250.0)
    pres = np.full(x.size, 4000.0)
    planar = edge_distribution(x, uvel, temp_edge=temp, pres_edge=pres)
    swept = edge_distribution(x, uvel, temp_edge=temp, pres_edge=pres, wvel_edge=wvel)
    stations = local_similarity_inputs(swept)

    # check
    np.testing.assert_allclose(stations.psi_p, np.rad2deg(np.arctan(wvel / uvel)), rtol=1e-14)
    np.testing.assert_allclose(
        stations.mach_edge, np.hypot(uvel, wvel) / np.sqrt(GAMMA * GAS_CONSTANT * temp), rtol=1e-14
    )
    np.testing.assert_array_equal(swept.xi, planar.xi)
    np.testing.assert_array_equal(swept.beta, planar.beta)


# --------------------------------------------------
# rejected inputs
# --------------------------------------------------
def test_rejects_inputs_that_do_not_determine_xi_or_a_station() -> None:
    """Missing rho_e/mu_e, too few stations, x off the stations and the first station."""

    x = _grid("uniform", 10)
    uvel = _smooth_uvel(x)
    temp, pres, dens, visc = _isentropic_edge(uvel)
    with pytest.raises(ValueError, match="xi needs rho_e and mu_e"):
        edge_distribution(x, uvel, temp_edge=temp)
    with pytest.raises(ValueError, match="at least 4 stations"):
        edge_distribution(x[:3], uvel[:3], dens_edge=dens[:3], visc_edge=visc[:3])
    with pytest.raises(ValueError, match="strictly increasing"):
        edge_distribution(x[::-1], uvel, dens_edge=dens, visc_edge=visc)

    distribution = edge_distribution(x, uvel, dens_edge=dens, visc_edge=visc)
    with pytest.raises(ValueError, match="not a station"):
        eta2y(ETA, THETA, 0.05, transform="levy_lees", edge=distribution)
    with pytest.raises(ValueError, match="first station"):
        eta2y(ETA, THETA, 0.0, transform="levy_lees", edge=distribution)
    with pytest.raises(ValueError, match="not both"):
        eta2y(ETA, THETA, 0.1, 1.0, 1.0, 1.0, transform="levy_lees", edge=distribution)
    with pytest.raises(ValueError, match="come from the distribution"):
        eta2y(ETA, THETA, 0.1, beta=0.1, transform="levy_lees", edge=distribution)


# --------------------------------------------------
# CSV file and the eta2y command
# --------------------------------------------------
def _write_csv(path: Path, columns: dict[str, np.ndarray]) -> None:
    """Write an edge-distribution CSV with a comment line and a header row."""
    names = list(columns)
    lines = ["# edge distribution written by the test", ",".join(names)]
    for row in zip(*columns.values(), strict=True):
        lines.append(",".join(repr(float(value)) for value in row))
    path.write_text("\n".join(lines) + "\n")


def test_read_edge_distribution_matches_arrays(tmp_path: Path) -> None:
    """The CSV reader gives the distribution of the same arrays; unknown columns are rejected."""

    x = _grid("stretched", 15)
    uvel = _smooth_uvel(x)
    temp, pres, _, _ = _isentropic_edge(uvel)
    path = tmp_path / "edge.csv"
    _write_csv(path, {"x": x, "uvel_edge": uvel, "temp_edge": temp, "pres_edge": pres})
    from_file = read_edge_distribution(path)
    from_arrays = edge_distribution(x, uvel, temp_edge=temp, pres_edge=pres)
    np.testing.assert_array_equal(from_file.xi, from_arrays.xi)
    np.testing.assert_array_equal(from_file.beta, from_arrays.beta)

    # unknown column
    bad_path = tmp_path / "bad.csv"
    _write_csv(bad_path, {"x": x, "uvel_edge": uvel, "rho": temp})
    with pytest.raises(ValueError, match="unknown columns rho"):
        read_edge_distribution(bad_path)


def test_cli_eta2y_with_edge_distribution(tmp_path: Path) -> None:
    """simbl eta2y --edge-distribution gives the y of the Python call at a station."""

    # distribution and a JSON solution
    x = _grid("uniform", 12)
    uvel = _smooth_uvel(x)
    temp, pres, _, _ = _isentropic_edge(uvel)
    edge_path = tmp_path / "edge.csv"
    _write_csv(edge_path, {"x": x, "uvel_edge": uvel, "temp_edge": temp, "pres_edge": pres})
    profile_path = tmp_path / "profile.json"
    zeros = np.zeros_like(ETA)
    profile = SimilaritySolution(
        eta=ETA, f=zeros, fp=zeros, fpp=zeros, theta=THETA, thetap=zeros, metadata={}
    )
    write(profile, profile_path)
    output_path = tmp_path / "y.txt"

    # run
    result = CliRunner().invoke(
        cli,
        [
            "eta2y",
            str(profile_path),
            "--x",
            repr(float(x[6])),
            "--transform",
            "levy_lees",
            "--edge-distribution",
            str(edge_path),
            "--output",
            str(output_path),
        ],
    )
    assert result.exit_code == 0, result.output

    # check against the Python call
    distribution = read_edge_distribution(edge_path)
    expected = eta2y(ETA, THETA, float(x[6]), transform="levy_lees", edge=distribution)
    written = np.loadtxt(output_path)
    np.testing.assert_allclose(written[:, 1], expected, rtol=1e-15)

    # an x between stations is one error line
    result = CliRunner().invoke(
        cli,
        [
            "eta2y",
            str(profile_path),
            "--x",
            "0.123",
            "--transform",
            "levy_lees",
            "--edge-distribution",
            str(edge_path),
        ],
    )
    assert result.exit_code == 1
    assert "not a station" in result.output


def test_station_solve_matches_direct_solve() -> None:
    """The inputs of a station solve like any SimilarityInputs (a check of the helper's units)."""

    x = _grid("uniform", 12)
    uvel = _smooth_uvel(x)
    temp, pres, _, _ = _isentropic_edge(uvel)
    stations = local_similarity_inputs(edge_distribution(x, uvel, temp_edge=temp, pres_edge=pres))

    # M_e of the isentropic edge, from its total temperature
    mach_expected = uvel / np.sqrt(GAMMA * GAS_CONSTANT * temp)
    np.testing.assert_allclose(stations.mach_edge, mach_expected, rtol=1e-14)
    problem = SimilarityInputs(
        mach_edge=float(stations.mach_edge[6]),
        temp_edge=float(stations.temp_edge[6]),
        beta=float(stations.beta[6]),
    )
    _, info = solve_similarity(problem, SolverOptions(eta_max=10.0, n_points=1001))
    assert info.converged

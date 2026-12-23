"""Edge distributions along a body: xi by quadrature and the local Hartree parameter beta.

An inviscid solution gives the edge state at discrete stations along the surface. This module
turns such a distribution into the Levy-Lees quantities of local similarity at each station:

    xi = int_{x_0}^x rho_e mu_e U_e r_w^(2j) dx,      beta = (2 xi / U_e) dU_e/dxi = 2 d ln U_e / d ln xi

with x the distance along the surface, x_0 the first station (the leading edge or the
stagnation point), j = 0 for a planar body and j = 1 for a body of revolution (r_w the body
radius, Mangler). On an infinite swept wing U_e is the chordwise edge velocity and the
spanwise W_e only sets the edge-streamline angle, tan(psi_p) = W_e/U_e.

Discrete rules (the same rule for every logarithmic derivative):

- xi: on each interval the integrand xi_x = rho_e mu_e U_e r_w^(2j) is a power law of s = x - x_0
  through its two end values, which is exact for a power-law edge and second order otherwise.
  The first interval is the power law of the second one when xi_x(x_0) = 0 (stagnation point,
  power-law start, cone tip), and the trapezoid rule when xi_x(x_0) > 0.
- beta = 2 d ln U_e / d ln xi by second-order three-point differences on the non-uniform
  ln xi grid of the stations with xi > 0 (one-sided at both ends of that range).
- At the first station xi = 0, beta is the limit of the local power law: with U_e(x_0) = 0,
  beta_0 = 2m/(m + 1 + 2j), m = d ln U_e / d ln s on the first interval (1 at a plane, 1/2 at an
  axisymmetric stagnation point); with U_e(x_0) > 0 (sharp leading edge), beta_0 = 0.
- No smoothing: the samples are used as given. A user-supplied beta replaces the differences.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
from gas_models.constants import R_AIR
from numpy.typing import NDArray

# imports only used in type annotations, not at runtime
if TYPE_CHECKING:
    from gas_models.transport import TransportModel

# --------------------------------------------------
# constants
# --------------------------------------------------
# gas constant of air [J/(kg K)]: R*/M0 of the U.S. Standard Atmosphere (1976), taken from
# gas_models so that simbl, the gas models and the atmosphere models use one value
GAS_CONSTANT_AIR = R_AIR

# fewest stations: the first one plus three with xi > 0 for the three-point differences
MIN_STATIONS = 4

# a position x matches a station when it is this close, relative to the distribution's length
STATION_MATCH_TOLERANCE = 1.0e-9

# columns of an edge-distribution file and what they hold (SI units)
EDGE_DISTRIBUTION_COLUMNS: dict[str, str] = {
    "x": "distance along the surface from the first station [m] (required)",
    "uvel_edge": "edge velocity U_e [m/s], chordwise on a swept wing (required)",
    "dens_edge": "edge density rho_e [kg/m^3]",
    "visc_edge": "edge dynamic viscosity mu_e [Pa s]",
    "temp_edge": "edge temperature T_e [K]",
    "pres_edge": "edge pressure p_e [Pa]",
    "xi": "Levy-Lees xi [kg^2/(m^2 s^2) times m^(2j)], replaces the quadrature",
    "beta": "Hartree parameter beta, replaces the differences",
    "radius_wall": "body radius r_w [m] of a body of revolution (j = 1)",
    "wvel_edge": "spanwise edge velocity W_e [m/s] of an infinite swept wing",
}


# --------------------------------------------------
# edge distribution data
# --------------------------------------------------
@dataclass(frozen=True, slots=True)
class EdgeDistribution:
    """Edge state along a body with the Levy-Lees xi and the local beta at each station.

    Arrays have one value per station. Optional quantities are None when they are neither
    given nor derivable from what is given.

    Attributes:
        x (NDArray): Distance along the surface [m]; x[0] is the leading edge or stagnation point.
        uvel_edge (NDArray): Edge velocity U_e [m/s] (chordwise on a swept wing).
        dens_edge (NDArray | None): Edge density rho_e, given or p_e / (R T_e).
        visc_edge (NDArray | None): Edge viscosity mu_e, given or mu(T_e).
        temp_edge (NDArray | None): Edge temperature T_e, given or p_e / (R rho_e).
        pres_edge (NDArray | None): Edge pressure p_e, given or rho_e R T_e.
        wvel_edge (NDArray | None): Spanwise edge velocity W_e of a swept wing.
        radius_wall (NDArray | None): Body radius r_w of a body of revolution.
        geometry_index (int): j = 0 (planar) or 1 (body of revolution, r_w given).
        xi (NDArray): Levy-Lees xi, xi[0] = 0.
        beta (NDArray): Hartree parameter beta at each station.
        dens_log_derivative (NDArray | None): 2 d ln rho_e / d ln xi for the wall-normal
            velocity: from rho_e by the rule of beta when rho_e is given, else from the
            isentropic relation -(U_e/a_e)^2 beta; NaN at xi = 0.
        radius_log_derivative (NDArray): 2 d ln r_w / d ln xi by the rule of beta (zero for
            j = 0); NaN at xi = 0 for j = 1.
        xi_divisor (NDArray): k = rho_e mu_e U_e r_w^(2j) (x - x_0) / xi, the local divisor
            of the power-law xi (m + 1 + 2j for a power-law edge); at x_0 the limit of the
            first interval's power law.
        mach_edge (NDArray | None): Edge Mach number Q_e / a_e, Q_e^2 = U_e^2 + W_e^2.
        psi_p (NDArray): Edge-streamline angle psi_p [deg], tan(psi_p) = W_e/U_e (zero without W_e).
        gamma (float): Ratio of specific heats of the edge gas.
        gas_constant (float): Gas constant R [J/(kg K)] of the edge gas.
        xi_source (str): ``quadrature`` or ``given``.
        beta_source (str): ``differences`` or ``given``.
        dens_derivative_source (str | None): ``data``, ``isentropic`` or None (not formed).
    """

    x: NDArray[np.float64]
    uvel_edge: NDArray[np.float64]
    dens_edge: NDArray[np.float64] | None
    visc_edge: NDArray[np.float64] | None
    temp_edge: NDArray[np.float64] | None
    pres_edge: NDArray[np.float64] | None
    wvel_edge: NDArray[np.float64] | None
    radius_wall: NDArray[np.float64] | None
    geometry_index: int
    xi: NDArray[np.float64]
    beta: NDArray[np.float64]
    dens_log_derivative: NDArray[np.float64] | None
    radius_log_derivative: NDArray[np.float64]
    xi_divisor: NDArray[np.float64]
    mach_edge: NDArray[np.float64] | None
    psi_p: NDArray[np.float64]
    gamma: float
    gas_constant: float
    xi_source: str
    beta_source: str
    dens_derivative_source: str | None

    def station_index(self, x: float) -> int:
        """Index of the station at x.

        Args:
            x: Distance along the surface [m].

        Returns:
            Index of the station that x matches to 1e-9 of the distribution's length.

        Raises:
            ValueError: if x is not a station; simbl does not interpolate between stations.
        """

        # search the stations for x
        length = float(self.x[-1] - self.x[0])
        tolerance = STATION_MATCH_TOLERANCE * length
        found = None
        for index, station_x in enumerate(self.x):
            if abs(float(station_x) - x) <= tolerance:
                found = index
                break

        # check
        if found is None:
            raise ValueError(
                f"x = {x} is not a station of the edge distribution ({self.x.size} stations from "
                f"{self.x[0]} to {self.x[-1]}); local similarity uses the stations as given, "
                "without interpolation between them"
            )

        return found


# --------------------------------------------------
# public constructor
# --------------------------------------------------
def edge_distribution(
    x: NDArray[np.float64],
    uvel_edge: NDArray[np.float64],
    *,
    dens_edge: NDArray[np.float64] | None = None,
    visc_edge: NDArray[np.float64] | None = None,
    temp_edge: NDArray[np.float64] | None = None,
    pres_edge: NDArray[np.float64] | None = None,
    xi: NDArray[np.float64] | None = None,
    beta: NDArray[np.float64] | None = None,
    radius_wall: NDArray[np.float64] | None = None,
    wvel_edge: NDArray[np.float64] | None = None,
    gamma: float = 1.4,
    gas_constant: float = GAS_CONSTANT_AIR,
    viscosity_model: str = "sutherland",
    viscosity_model_kwargs: dict[str, float] | None = None,
    transport: TransportModel | None = None,
) -> EdgeDistribution:
    """Build an edge distribution: xi by quadrature and the local beta at each station.

    Give U_e with either rho_e and mu_e, or T_e and p_e (rho_e = p_e/(R T_e), mu_e = mu(T_e)),
    or xi directly. T_e (given, or p_e/(R rho_e)) is needed for the Mach number.

    Args:
        x: Distance along the surface [m], strictly increasing; x[0] is the leading edge or
            stagnation point, where xi = 0.
        uvel_edge: Edge velocity U_e [m/s] (chordwise on a swept wing); U_e(x_0) >= 0 and
            U_e > 0 at every later station.
        dens_edge: Edge density rho_e [kg/m^3].
        visc_edge: Edge dynamic viscosity mu_e [Pa s].
        temp_edge: Edge temperature T_e [K].
        pres_edge: Edge pressure p_e [Pa].
        xi: Levy-Lees xi, replaces the quadrature; xi[0] = 0 and strictly increasing.
        beta: Hartree parameter at each station, replaces the differences.
        radius_wall: Body radius r_w [m] of a body of revolution (j = 1); r_w > 0 after x_0.
        wvel_edge: Spanwise edge velocity W_e [m/s] of an infinite swept wing (planar only).
        gamma: Ratio of specific heats of the edge gas.
        gas_constant: Gas constant R [J/(kg K)] of the edge gas.
        viscosity_model: gas_models transport model for mu_e = mu(T_e) when mu_e is not given.
        viscosity_model_kwargs: Parameters of the transport model (None: its air preset).
        transport: Transport model object with mu(T); replaces viscosity_model when given.

    Returns:
        The edge distribution with xi, beta and the derived edge quantities.

    Raises:
        ValueError: for too few stations, arrays of different lengths, x not increasing,
            nonpositive values where a logarithm is taken, an integrand that is not
            integrable at x_0, or inputs that do not determine xi.
    """

    # convert inputs to float arrays and check their shapes
    x = _as_station_array("x", x, None)
    n_stations = x.size
    uvel_edge = _as_station_array("uvel_edge", uvel_edge, n_stations)
    dens_given = _as_optional_array("dens_edge", dens_edge, n_stations)
    visc_given = _as_optional_array("visc_edge", visc_edge, n_stations)
    temp_given = _as_optional_array("temp_edge", temp_edge, n_stations)
    pres_given = _as_optional_array("pres_edge", pres_edge, n_stations)
    xi_given = _as_optional_array("xi", xi, n_stations)
    beta_given = _as_optional_array("beta", beta, n_stations)
    radius_wall = _as_optional_array("radius_wall", radius_wall, n_stations)
    wvel_edge = _as_optional_array("wvel_edge", wvel_edge, n_stations)

    # validate the stations and the edge velocity
    if n_stations < MIN_STATIONS:
        raise ValueError(
            f"an edge distribution needs at least {MIN_STATIONS} stations: got {n_stations}"
        )
    if not np.all(np.diff(x) > 0.0):
        raise ValueError("x must be strictly increasing along the surface")
    if uvel_edge[0] < 0.0 or np.any(uvel_edge[1:] <= 0.0):
        raise ValueError("uvel_edge must be >= 0 at the first station and > 0 at every later one")
    if gamma <= 1.0:
        raise ValueError(f"gamma must be > 1: got {gamma}")
    if gas_constant <= 0.0:
        raise ValueError(f"gas_constant must be > 0: got {gas_constant}")

    # geometry: j = 1 with a body radius, which must vanish nowhere after x_0
    geometry_index = 0
    if radius_wall is not None:
        geometry_index = 1
        if radius_wall[0] < 0.0 or np.any(radius_wall[1:] <= 0.0):
            raise ValueError(
                "radius_wall must be >= 0 at the first station and > 0 at every later one"
            )
        if wvel_edge is not None:
            raise ValueError(
                "wvel_edge (infinite swept wing) and radius_wall (body of revolution) exclude each other"
            )

    # complete the edge state from the gas law and the viscosity law
    dens, visc, temp, pres = _complete_edge_state(
        dens_given=dens_given,
        visc_given=visc_given,
        temp_given=temp_given,
        pres_given=pres_given,
        gas_constant=gas_constant,
        viscosity_model=viscosity_model,
        viscosity_model_kwargs=viscosity_model_kwargs,
        transport=transport,
    )

    # positive edge state where it is used in logarithms and square roots
    for name, values in (
        ("dens_edge", dens),
        ("visc_edge", visc),
        ("temp_edge", temp),
        ("pres_edge", pres),
    ):
        if values is not None and np.any(values <= 0.0):
            raise ValueError(f"{name} must be > 0 at every station")

    # distance from the first station, where xi starts
    surface_distance = x - x[0]

    # integrand of xi; also needed for the local divisor k when xi is given
    radius_factor = np.ones(n_stations)
    if radius_wall is not None:
        radius_factor = radius_wall**2
    integrand = None
    if dens is not None and visc is not None:
        integrand = dens * visc * uvel_edge * radius_factor

    # xi: given, or by the piecewise power-law quadrature
    if xi_given is not None:
        if xi_given[0] != 0.0 or not np.all(np.diff(xi_given) > 0.0):
            raise ValueError(
                "a given xi must start at 0 at the first station and increase strictly"
            )
        xi_values = xi_given
        xi_source = "given"
    elif integrand is not None:
        xi_values = _xi_piecewise_power_law(surface_distance, integrand)
        xi_source = "quadrature"
    else:
        raise ValueError(
            "xi needs rho_e and mu_e (dens_edge and visc_edge, or temp_edge and pres_edge), or xi itself"
        )

    # local divisor k = xi_x s / xi of the power-law form xi = xi_x s / k
    xi_divisor = _local_xi_divisor(surface_distance, xi_values, integrand)

    # beta: given, or 2 d ln U_e / d ln xi by three-point differences with the first-station limit
    if beta_given is not None:
        beta_values = beta_given
        beta_source = "given"
    else:
        beta_values = np.empty(n_stations)
        beta_values[1:] = 2.0 * _log_derivative(xi_values[1:], uvel_edge[1:])
        beta_values[0] = _first_station_beta(surface_distance, uvel_edge, geometry_index)
        beta_source = "differences"

    # 2 d ln r_w / d ln xi by the same rule (needed for the wall-normal velocity)
    radius_log_derivative = np.zeros(n_stations)
    if radius_wall is not None:
        radius_log_derivative[0] = np.nan
        radius_log_derivative[1:] = 2.0 * _log_derivative(xi_values[1:], radius_wall[1:])

    # edge Mach number Q_e / a_e and edge-streamline angle psi_p
    total_uvel = uvel_edge
    psi_p = np.zeros(n_stations)
    if wvel_edge is not None:
        total_uvel = np.hypot(uvel_edge, wvel_edge)
        psi_p = np.rad2deg(np.arctan2(wvel_edge, uvel_edge))
    mach_edge = None
    if temp is not None:
        sound_speed = np.sqrt(gamma * gas_constant * temp)
        mach_edge = total_uvel / sound_speed

    # 2 d ln rho_e / d ln xi: from rho_e when the column is given, else the isentropic
    # relation d ln rho_e = -(U_e/a_e)^2 d ln U_e with the chordwise U_e/a_e = M_e cos(psi_p)
    dens_log_derivative = None
    dens_derivative_source = None
    if dens_given is not None:
        dens_log_derivative = np.empty(n_stations)
        dens_log_derivative[0] = np.nan
        dens_log_derivative[1:] = 2.0 * _log_derivative(xi_values[1:], dens_given[1:])
        dens_derivative_source = "data"
    elif mach_edge is not None:
        chordwise_mach = mach_edge * np.cos(np.deg2rad(psi_p))
        dens_log_derivative = -(chordwise_mach**2) * beta_values
        dens_log_derivative[0] = np.nan
        dens_derivative_source = "isentropic"

    # collect
    distribution = EdgeDistribution(
        x=x,
        uvel_edge=uvel_edge,
        dens_edge=dens,
        visc_edge=visc,
        temp_edge=temp,
        pres_edge=pres,
        wvel_edge=wvel_edge,
        radius_wall=radius_wall,
        geometry_index=geometry_index,
        xi=xi_values,
        beta=beta_values,
        dens_log_derivative=dens_log_derivative,
        radius_log_derivative=radius_log_derivative,
        xi_divisor=xi_divisor,
        mach_edge=mach_edge,
        psi_p=psi_p,
        gamma=float(gamma),
        gas_constant=float(gas_constant),
        xi_source=xi_source,
        beta_source=beta_source,
        dens_derivative_source=dens_derivative_source,
    )

    return distribution


# --------------------------------------------------
# edge-distribution file (CSV)
# --------------------------------------------------
def read_edge_distribution(
    path: str | Path,
    *,
    gamma: float = 1.4,
    gas_constant: float = GAS_CONSTANT_AIR,
    viscosity_model: str = "sutherland",
    viscosity_model_kwargs: dict[str, float] | None = None,
    transport: TransportModel | None = None,
) -> EdgeDistribution:
    """Read an edge distribution from a CSV file with a header row of column names.

    Lines starting with ``#`` are comments. The columns are those of
    ``EDGE_DISTRIBUTION_COLUMNS`` in any order: ``x`` and ``uvel_edge`` are required, the
    others as for ``edge_distribution``.

    Args:
        path: CSV file.
        gamma: Ratio of specific heats of the edge gas.
        gas_constant: Gas constant R [J/(kg K)] of the edge gas.
        viscosity_model: gas_models transport model for mu_e = mu(T_e) when mu_e is not given.
        viscosity_model_kwargs: Parameters of the transport model (None: its air preset).
        transport: Transport model object with mu(T); replaces viscosity_model when given.

    Returns:
        The edge distribution.

    Raises:
        FileNotFoundError: if the file does not exist.
        ValueError: for unknown or repeated columns, a row of the wrong length, a value that is
            not a number, or a distribution that ``edge_distribution`` rejects.
    """

    # convert to Path object
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"edge distribution not found: {path}")

    # read the rows that are not comments or blank
    with path.open(newline="") as stream:
        data_lines = [line for line in stream if line.strip() and not line.lstrip().startswith("#")]
    rows = list(csv.reader(data_lines))
    if not rows:
        raise ValueError(f"{path}: no header row")

    # check the header
    header = [name.strip() for name in rows[0]]
    unknown = [name for name in header if name not in EDGE_DISTRIBUTION_COLUMNS]
    if unknown:
        valid = ", ".join(EDGE_DISTRIBUTION_COLUMNS)
        raise ValueError(f"{path}: unknown columns {', '.join(unknown)}; valid columns: {valid}")
    if len(set(header)) != len(header):
        raise ValueError(f"{path}: a column name appears twice")
    for required in ("x", "uvel_edge"):
        if required not in header:
            raise ValueError(f"{path}: the column {required} is required")

    # read the values column by column
    columns: dict[str, list[float]] = {name: [] for name in header}
    for line_number, row in enumerate(rows[1:], start=2):
        if len(row) != len(header):
            raise ValueError(
                f"{path}: data row {line_number} has {len(row)} values, the header {len(header)}"
            )
        for name, text in zip(header, row, strict=True):
            try:
                value = float(text)
            except ValueError:
                raise ValueError(
                    f"{path}: data row {line_number}, column {name}: {text!r} is not a number"
                ) from None
            columns[name].append(value)

    # build the distribution
    arrays = {name: np.asarray(values, dtype=np.float64) for name, values in columns.items()}
    distribution = edge_distribution(
        **arrays,
        gamma=gamma,
        gas_constant=gas_constant,
        viscosity_model=viscosity_model,
        viscosity_model_kwargs=viscosity_model_kwargs,
        transport=transport,
    )

    return distribution


# --------------------------------------------------
# local similarity inputs at each station
# --------------------------------------------------
@dataclass(frozen=True, slots=True)
class LocalSimilarityInputs:
    """Inputs of the local similarity problem at each station of an edge distribution.

    Each station is one similarity problem: ``SimilarityInputs(mach_edge=mach_edge[i],
    temp_edge=temp_edge[i], beta=beta[i], psi_p=psi_p[i], ...)`` with the gas, wall and
    viscosity of the case. ``xi_divisor[i]`` is the k that scales the wall quantities and
    thicknesses with sqrt(Re_x), Re_x = rho_e U_e (x - x_0) / mu_e, at that station.

    Attributes:
        x (NDArray): Distance along the surface [m].
        xi (NDArray): Levy-Lees xi.
        mach_edge (NDArray): Edge Mach number Q_e / a_e.
        temp_edge (NDArray): Edge temperature T_e [K].
        beta (NDArray): Hartree parameter beta.
        psi_p (NDArray): Edge-streamline angle psi_p [deg] (zero for a planar body).
        xi_divisor (NDArray): Local divisor k = rho_e mu_e U_e r_w^(2j) (x - x_0) / xi.
    """

    x: NDArray[np.float64]
    xi: NDArray[np.float64]
    mach_edge: NDArray[np.float64]
    temp_edge: NDArray[np.float64]
    beta: NDArray[np.float64]
    psi_p: NDArray[np.float64]
    xi_divisor: NDArray[np.float64]


def local_similarity_inputs(distribution: EdgeDistribution) -> LocalSimilarityInputs:
    """Local similarity inputs (M_e, T_e, beta, psi_p) at each station of an edge distribution.

    Args:
        distribution: Edge distribution with T_e (given or derived).

    Returns:
        The inputs at every station, the first one included.

    Raises:
        ValueError: if the distribution has no edge temperature, so no Mach number.
    """

    # check the edge temperature is known
    if distribution.temp_edge is None or distribution.mach_edge is None:
        raise ValueError(
            "local similarity inputs need T_e: give temp_edge, or pres_edge with dens_edge"
        )

    # collect
    inputs = LocalSimilarityInputs(
        x=distribution.x,
        xi=distribution.xi,
        mach_edge=distribution.mach_edge,
        temp_edge=distribution.temp_edge,
        beta=distribution.beta,
        psi_p=distribution.psi_p,
        xi_divisor=distribution.xi_divisor,
    )

    return inputs


# --------------------------------------------------
# quadrature and difference rules
# --------------------------------------------------
def _xi_piecewise_power_law(
    surface_distance: NDArray[np.float64],
    integrand: NDArray[np.float64],
) -> NDArray[np.float64]:
    """xi = int_0^s xi_x ds with xi_x a power law of s through the end values of each interval.

    On [s_i, s_i+1] with s_i > 0, xi_x = xi_x,i (s/s_i)^n and n = ln(xi_x,i+1/xi_x,i) / ln(s_i+1/s_i), so

        int xi_x ds = xi_x,i s_i [(s_i+1/s_i)^(n+1) - 1] / (n + 1),

    evaluated as xi_x,i s_i L phi((n+1) L), L = ln(s_i+1/s_i), phi(z) = (e^z - 1)/z, which stays
    accurate as n -> -1. The first interval [0, s_1] takes the second interval's exponent when
    xi_x(0) = 0 (xi_x,1 s_1 / (n + 1)), and the trapezoid rule when xi_x(0) > 0.

    Args:
        surface_distance: s = x - x_0 at each station, s_0 = 0, strictly increasing.
        integrand: xi_x = rho_e mu_e U_e r_w^(2j) at each station, xi_x,0 >= 0, xi_x > 0 after it.

    Returns:
        xi at each station, xi_0 = 0.

    Raises:
        ValueError: if xi_x(0) = 0 and the first power law is not integrable at s = 0 (n <= -1).
    """

    # intervals after the first: power law through the end values
    n_stations = surface_distance.size
    pieces = np.empty(n_stations - 1)
    for index in range(1, n_stations - 1):
        log_ratio = np.log(surface_distance[index + 1] / surface_distance[index])
        exponent = np.log(integrand[index + 1] / integrand[index]) / log_ratio
        scaled_growth = _relative_expm1((exponent + 1.0) * log_ratio)
        pieces[index] = integrand[index] * surface_distance[index] * log_ratio * scaled_growth

    # first interval: the power law of the second interval from g(0) = 0, else the trapezoid
    if integrand[0] == 0.0:
        exponent = np.log(integrand[2] / integrand[1]) / np.log(
            surface_distance[2] / surface_distance[1]
        )
        if exponent <= -1.0:
            raise ValueError(
                f"the integrand of xi grows as s^{exponent:.3g} near the first station, which is not integrable"
            )
        pieces[0] = integrand[1] * surface_distance[1] / (exponent + 1.0)
    else:
        pieces[0] = 0.5 * (integrand[0] + integrand[1]) * surface_distance[1]

    # accumulate from xi_0 = 0
    xi = np.concatenate(([0.0], np.cumsum(pieces)))

    return xi


def _relative_expm1(z: float) -> float:
    """phi(z) = (e^z - 1)/z, with phi(0) = 1."""

    # the limit at z = 0, else expm1 for accuracy at small z
    if z == 0.0:
        phi = 1.0
    else:
        phi = float(np.expm1(z) / z)

    return phi


def _log_derivative(xi: NDArray[np.float64], values: NDArray[np.float64]) -> NDArray[np.float64]:
    """d ln q / d ln xi by second-order three-point differences on the non-uniform ln xi grid.

    Central differences inside, one-sided second-order differences at both ends
    (numpy.gradient with edge_order=2). Exact when q is a power law of xi.

    Args:
        xi: xi > 0 at the stations used.
        values: q > 0 at the same stations.

    Returns:
        d ln q / d ln xi at each of these stations.
    """

    # differences of the logarithms
    log_xi = np.log(xi)
    log_values = np.log(values)
    derivative = np.gradient(log_values, log_xi, edge_order=2)

    return derivative


def _first_station_beta(
    surface_distance: NDArray[np.float64],
    uvel_edge: NDArray[np.float64],
    geometry_index: int,
) -> float:
    """beta at xi = 0: the limit of the local power law of the first interval.

    With U_e(x_0) = 0, U_e ~ s^m near the first station and r_w ~ s^j, so with rho_e mu_e
    constant there beta -> 2m/(m + 1 + 2j); m comes from the first two stations after x_0.
    With U_e(x_0) > 0 (sharp leading edge) beta -> 0.

    Args:
        surface_distance: s = x - x_0 at each station.
        uvel_edge: U_e at each station.
        geometry_index: j = 0 (planar) or 1 (body of revolution).

    Returns:
        beta at the first station.
    """

    # stagnation point or power-law start: exponent of U_e from the first two stations after x_0
    if uvel_edge[0] == 0.0:
        exponent = np.log(uvel_edge[2] / uvel_edge[1]) / np.log(
            surface_distance[2] / surface_distance[1]
        )
        beta_first = 2.0 * exponent / (exponent + 1.0 + 2.0 * geometry_index)
    else:
        beta_first = 0.0

    return float(beta_first)


def _local_xi_divisor(
    surface_distance: NDArray[np.float64],
    xi: NDArray[np.float64],
    integrand: NDArray[np.float64] | None,
) -> NDArray[np.float64]:
    """k = g s / xi at each station; at s = 0 the limit of the first interval's power law.

    Args:
        surface_distance: s = x - x_0 at each station.
        xi: xi at each station.
        integrand: g = rho_e mu_e U_e r_w^(2j), None when rho_e or mu_e is unknown.

    Returns:
        k at each station; NaN everywhere when g is unknown.
    """

    # unknown integrand: k is not defined
    divisor = np.full(surface_distance.size, np.nan)
    if integrand is not None:
        divisor[1:] = integrand[1:] * surface_distance[1:] / xi[1:]

        # limit at s = 0: g ~ s^n gives k -> n + 1; g(0) > 0 gives k -> 1
        if integrand[0] == 0.0:
            exponent = np.log(integrand[2] / integrand[1]) / np.log(
                surface_distance[2] / surface_distance[1]
            )
            divisor[0] = exponent + 1.0
        else:
            divisor[0] = 1.0

    return divisor


# --------------------------------------------------
# input helpers
# --------------------------------------------------
def _complete_edge_state(
    dens_given: NDArray[np.float64] | None,
    visc_given: NDArray[np.float64] | None,
    temp_given: NDArray[np.float64] | None,
    pres_given: NDArray[np.float64] | None,
    gas_constant: float,
    viscosity_model: str,
    viscosity_model_kwargs: dict[str, float] | None,
    transport: TransportModel | None,
) -> tuple[NDArray | None, NDArray | None, NDArray | None, NDArray | None]:
    """rho_e, mu_e, T_e, p_e from what is given, with p = rho R T and mu = mu(T)."""

    # start from the given columns
    dens = dens_given
    visc = visc_given
    temp = temp_given
    pres = pres_given

    # gas law p = rho R T: the third of the three from the other two
    if dens is None and temp is not None and pres is not None:
        dens = pres / (gas_constant * temp)
    if temp is None and dens is not None and pres is not None:
        temp = pres / (gas_constant * dens)
    if pres is None and dens is not None and temp is not None:
        pres = dens * gas_constant * temp

    # viscosity law mu_e = mu(T_e)
    if visc is None and temp is not None:
        if transport is None:
            from gas_models.transport import get_transport_model

            transport = get_transport_model(viscosity_model, **(viscosity_model_kwargs or {}))
        visc = np.asarray([transport.mu(float(value)) for value in temp], dtype=np.float64)

    return dens, visc, temp, pres


def _as_station_array(
    name: str, values: NDArray[np.float64], size: int | None
) -> NDArray[np.float64]:
    """One-dimensional float array of finite values with one value per station."""

    # convert and check
    array = np.asarray(values, dtype=np.float64)
    if array.ndim != 1:
        raise ValueError(f"{name} must be a one-dimensional array")
    if size is not None and array.size != size:
        raise ValueError(f"{name} has {array.size} values, x has {size}")
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain finite values only")

    return array


def _as_optional_array(
    name: str,
    values: NDArray[np.float64] | None,
    size: int,
) -> NDArray[np.float64] | None:
    """As _as_station_array, None stays None."""

    # convert when given
    array = None
    if values is not None:
        array = _as_station_array(name, values, size)

    return array

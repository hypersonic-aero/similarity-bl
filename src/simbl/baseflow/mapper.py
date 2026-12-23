"""Map converged similarity profiles onto structured physical grids."""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline

from simbl.baseflow.config import BaseflowConfig
from simbl.io import read
from simbl.solver.solution import SimilaritySolution
from simbl.transform import eta2y
from simbl.transform.edge_distribution import EdgeDistribution, read_edge_distribution
from simbl.transform.eta2y import power_law_m_plus_1

# imports only used in type annotations, not at runtime
if TYPE_CHECKING:
    from flow_state import FlowState


# --------------------------------------------------
# public mapping workflow
# --------------------------------------------------
def map_baseflow_to_grid(config: BaseflowConfig) -> Path:
    """Map one converged similarity profile onto a structured HDF5 grid.

    A Falkner-Skan profile (planar) gives u = U_e f', w = 0. A Falkner-Skan-Cooke profile
    (infinite swept wing) splits the total edge velocity Q_e of the edge FlowState with the
    profile's edge-streamline angle psi_p: U_e = Q_e cos(psi_p) chordwise along x, W_e =
    Q_e sin(psi_p) spanwise along z, so u = U_e f' and w = W_e g. Both use the Levy-Lees
    coordinates with the chordwise U_e: y from eta2y and v from the stream function.

    With ``config.edge_distribution`` every grid station is a station of the distribution:
    U_e, W_e, rho_e, mu_e, T_e, p_e, xi and beta are its values there, and the profile is the
    one of that station (or the single profile given).

    Args:
        config: Validated baseflow mapping configuration.

    Returns:
        Path to the HDF5 dataset containing the original grid and mapped fields.

    Raises:
        NotImplementedError: If the Mangler geometry transform is requested.
        ValueError: If profile, edge-state, or grid data are inconsistent.
    """

    # reject geometry mappings that are not yet implemented
    if config.geometry_transform == "mangler":
        raise NotImplementedError("geometry_transform='mangler' is not implemented; use 'none'")

    # load the FlowState reader only for this workflow
    from flow_state.io import read_json

    # read the edge FlowState (with an edge distribution it gives the gas and transport model)
    edge_state = read_json(config.edge_state_input)

    # map with the edge FlowState and the power-law xi, or with an edge distribution
    if config.edge_distribution is None:
        output_path = _map_with_edge_state(config, edge_state)
    else:
        output_path = _map_with_edge_distribution(config, edge_state)

    return output_path


# --------------------------------------------------
# mapping with the edge FlowState and the power-law xi
# --------------------------------------------------
def _map_with_edge_state(config: BaseflowConfig, edge_state: FlowState) -> Path:
    """Map one profile with the edge FlowState and the power-law xi of the profile's beta.

    Args:
        config: Validated baseflow mapping configuration without an edge distribution.
        edge_state: Dimensional edge FlowState.

    Returns:
        Path to the HDF5 dataset containing the original grid and mapped fields.
    """

    from cfd_io import Dataset, Field, StructuredGrid, read_hdf5, write_hdf5
    from gas_models.transport import transport_model_from_spec

    # read and validate the similarity solution
    profile = read(config.solution_input)
    _validate_profile_endpoint(profile, config.endpoint_tolerance)

    # read dimensional edge conditions required by eta2y and dimensionalization
    required_edge_values = {
        "uvel": edge_state.uvel,
        "dens": edge_state.dens,
        "visc": edge_state.mu,
    }
    missing_edge_values = [name for name, value in required_edge_values.items() if value is None]
    if missing_edge_values:
        missing = ", ".join(missing_edge_values)
        raise ValueError(f"edge FlowState is missing required values: {missing}")
    if edge_state.transport_model is None:
        raise ValueError("edge FlowState must contain a transport model")

    # the FlowState speed is the total edge velocity Q_e (U_e for a planar profile)
    total_uvel_edge = float(edge_state.uvel)
    dens_edge = float(edge_state.dens)
    visc_edge = float(edge_state.mu)
    transport = transport_model_from_spec(edge_state.transport_model)

    # read the structured physical grid
    grid_dataset = read_hdf5(config.grid_input)
    if not isinstance(grid_dataset.grid, StructuredGrid):
        raise TypeError("baseflow mapping requires a structured HDF5 grid")
    grid = grid_dataset.grid
    if grid.x.ndim != 3:
        raise ValueError("structured grid coordinates must have shape (ni, nj, nk)")
    if grid.x.shape[1] < 2:
        raise ValueError("structured grid must contain at least two wall-normal points")

    # allocate dimensional fields on the original grid
    field_data = {
        name: np.empty(grid.shape, dtype=np.float64)
        for name in ("uvel", "vvel", "wvel", "temp", "pres", "dens", "visc")
    }

    # map one similarity profile independently onto each wall-normal grid line
    ni, _, nk = grid.shape
    profile_inputs = profile.metadata.get("inputs", {})
    beta = float(profile_inputs.get("beta", 0.0))

    # check: with beta != 0 the edge state changes along x, so one edge FlowState fits
    # one streamwise station only; several stations need an edge distribution
    if beta != 0.0 and ni > 1:
        raise ValueError(
            f"beta = {beta:g} with one edge FlowState maps onto one streamwise station only "
            f"(the grid has {ni}); for several stations give [baseflow] edge_distribution"
        )

    # edge kinematic viscosity and Mach number of the wall-normal velocity
    nu_edge = visc_edge / dens_edge
    mach_edge = _edge_mach_number(edge_state, profile_inputs, beta)

    # split Q_e into the chordwise U_e = Q_e cos(psi_p) and the spanwise W_e = Q_e sin(psi_p);
    # a planar profile has psi_p = 0, so U_e = Q_e and W_e = 0 exactly
    psi_p = _edge_streamline_angle(profile, profile_inputs)
    uvel_edge = total_uvel_edge * np.cos(np.deg2rad(psi_p))
    wvel_edge = total_uvel_edge * np.sin(np.deg2rad(psi_p))

    # the Mach-number factor of v uses the chordwise U_e/a_e = M_e cos(psi_p), M_e = Q_e/a_e
    chordwise_mach_edge = mach_edge * np.cos(np.deg2rad(psi_p))

    for streamwise_index in range(ni):
        for spanwise_index in range(nk):
            x_line = grid.x[streamwise_index, :, spanwise_index]
            y_line = grid.y[streamwise_index, :, spanwise_index]
            x_station = float(x_line[0])

            # current planar mapping requires a constant-x wall-normal grid line
            if not np.allclose(x_line, x_station):
                raise ValueError(
                    "geometry_transform='none' requires constant x along each wall-normal grid line"
                )
            if x_station <= 0.0:
                raise ValueError(
                    "eta2y requires every streamwise station x to be greater than zero"
                )

            # compute physical distance from the local wall point
            wall_distance = np.abs(y_line - y_line[0])
            if not np.all(np.diff(wall_distance) > 0.0):
                raise ValueError(
                    "wall-normal grid distance must be strictly increasing from index j=0"
                )

            # map the converged similarity coordinate to physical distance (chordwise U_e)
            source_y = eta2y(
                eta=profile.eta,
                theta=profile.theta,
                x=x_station,
                dens_edge=dens_edge,
                uvel_edge=uvel_edge,
                visc_edge=visc_edge,
                beta=beta,
                transform=config.similarity_transform,
            )

            # build dimensional source profiles
            source_temp = edge_state.temp * profile.theta
            source_dens = dens_edge / profile.theta
            source_visc = np.asarray(
                [transport.mu(float(temp)) for temp in source_temp],
                dtype=np.float64,
            )
            source_vvel = _levy_lees_wall_normal_velocity(
                eta=profile.eta,
                f=profile.f,
                fp=profile.fp,
                theta=profile.theta,
                x=x_station,
                uvel_edge=uvel_edge,
                nu_edge=nu_edge,
                beta=beta,
                mach_edge=chordwise_mach_edge,
            )

            # spanwise velocity w = W_e g of a swept profile; a planar profile has w = 0
            if profile.g is None:
                source_wvel = np.zeros_like(profile.eta)
            else:
                source_wvel = wvel_edge * profile.g

            # interpolate inside eta_max and fill the outer grid with edge values
            field_data["uvel"][streamwise_index, :, spanwise_index] = _interpolate_with_edge_fill(
                source_y,
                uvel_edge * profile.fp,
                wall_distance,
                uvel_edge,
            )
            field_data["vvel"][streamwise_index, :, spanwise_index] = _interpolate_with_edge_fill(
                source_y,
                source_vvel,
                wall_distance,
                float(source_vvel[-1]),
            )
            field_data["wvel"][streamwise_index, :, spanwise_index] = _interpolate_with_edge_fill(
                source_y,
                source_wvel,
                wall_distance,
                wvel_edge,
            )
            field_data["temp"][streamwise_index, :, spanwise_index] = _interpolate_with_edge_fill(
                source_y,
                source_temp,
                wall_distance,
                edge_state.temp,
            )
            field_data["pres"][streamwise_index, :, spanwise_index] = edge_state.pres
            field_data["dens"][streamwise_index, :, spanwise_index] = _interpolate_with_edge_fill(
                source_y,
                source_dens,
                wall_distance,
                dens_edge,
            )
            field_data["visc"][streamwise_index, :, spanwise_index] = _interpolate_with_edge_fill(
                source_y,
                source_visc,
                wall_distance,
                visc_edge,
            )

    # preserve grid metadata and record the mapping inputs
    attrs = dict(grid_dataset.attrs)
    attrs.update(
        {
            "generated by": "simbl.baseflow",
            "simbl solution input": str(config.solution_input),
            "edge state input": str(config.edge_state_input),
            "similarity transform": config.similarity_transform,
            "geometry transform": config.geometry_transform,
            "simbl eta max": float(profile.eta[-1]),
            "simbl psi_p [deg]": psi_p,
        }
    )
    output_dataset = Dataset(
        grid=grid,
        flow={name: Field(values) for name, values in field_data.items()},
        attrs=attrs,
    )

    # write the mapped dataset and create requested parent directories
    config.output.parent.mkdir(parents=True, exist_ok=True)
    output_path = write_hdf5(config.output, output_dataset, dtype=config.dtype)

    return output_path


# --------------------------------------------------
# mapping with an edge distribution along the body
# --------------------------------------------------
def _map_with_edge_distribution(config: BaseflowConfig, edge_state: FlowState) -> Path:
    """Map the profiles of the stations of an edge distribution onto the grid.

    Each wall-normal grid line at x is the station of the distribution at x. Its profile is
    the one written for that station (``metadata["station"]["x"]``), or the single profile
    given, used at every station. y comes from eta2y with the station's xi, and v from the
    stream function with the station's beta, 2 d ln rho_e/d ln xi and xi.

    Args:
        config: Validated baseflow mapping configuration with an edge distribution.
        edge_state: Edge FlowState, which gives the gas and the transport model.

    Returns:
        Path to the HDF5 dataset containing the original grid and mapped fields.
    """

    from cfd_io import Dataset, Field, StructuredGrid, read_hdf5, write_hdf5
    from gas_models.transport import transport_model_from_spec

    # gas and transport model of the edge FlowState
    if edge_state.transport_model is None:
        raise ValueError("edge FlowState must contain a transport model")
    transport = transport_model_from_spec(edge_state.transport_model)

    # read the distribution with that gas and transport model
    distribution = read_edge_distribution(
        config.edge_distribution,
        gamma=float(edge_state.gamma),
        gas_constant=float(edge_state.r_gas),
        transport=transport,
    )

    # the mapping needs the full edge state and the density derivative at each station
    if distribution.radius_wall is not None:
        raise NotImplementedError(
            "mapping a body of revolution (radius_wall) needs the Mangler geometry transform, "
            "which is not implemented"
        )
    if (
        distribution.dens_edge is None
        or distribution.temp_edge is None
        or distribution.visc_edge is None
    ):
        raise ValueError(
            "the base-flow mapping needs rho_e, mu_e and T_e at every station of the edge distribution"
        )
    if distribution.dens_log_derivative is None:
        raise ValueError("the base-flow mapping needs rho_e or T_e to form d ln rho_e / d ln xi")

    # read the profiles and the station each belongs to
    if isinstance(config.solution_input, tuple):
        solution_paths = list(config.solution_input)
    else:
        solution_paths = [config.solution_input]
    profiles = [read(path) for path in solution_paths]
    for profile in profiles:
        _validate_profile_endpoint(profile, config.endpoint_tolerance)
    profile_by_station = _profiles_by_station(profiles, solution_paths, distribution)

    # read the structured physical grid
    grid_dataset = read_hdf5(config.grid_input)
    if not isinstance(grid_dataset.grid, StructuredGrid):
        raise TypeError("baseflow mapping requires a structured HDF5 grid")
    grid = grid_dataset.grid
    if grid.x.ndim != 3:
        raise ValueError("structured grid coordinates must have shape (ni, nj, nk)")
    if grid.x.shape[1] < 2:
        raise ValueError("structured grid must contain at least two wall-normal points")

    # allocate dimensional fields on the original grid
    field_data = {
        name: np.empty(grid.shape, dtype=np.float64)
        for name in ("uvel", "vvel", "wvel", "temp", "pres", "dens", "visc")
    }

    # map the profile of each station onto its wall-normal grid lines
    ni, _, nk = grid.shape
    for streamwise_index in range(ni):
        for spanwise_index in range(nk):
            x_line = grid.x[streamwise_index, :, spanwise_index]
            y_line = grid.y[streamwise_index, :, spanwise_index]
            x_station = float(x_line[0])

            # planar mapping requires a constant-x wall-normal grid line
            if not np.allclose(x_line, x_station):
                raise ValueError(
                    "geometry_transform='none' requires constant x along each wall-normal grid line"
                )

            # the station of the grid line and its profile
            station = distribution.station_index(x_station)
            if station == 0:
                raise ValueError(
                    "the first station of the edge distribution has xi = 0; the grid must start after it"
                )
            if station in profile_by_station:
                profile = profile_by_station[station]
            else:
                raise ValueError(
                    f"no profile for the station at x = {x_station} of the edge distribution"
                )

            # compute physical distance from the local wall point
            wall_distance = np.abs(y_line - y_line[0])
            if not np.all(np.diff(wall_distance) > 0.0):
                raise ValueError(
                    "wall-normal grid distance must be strictly increasing from index j=0"
                )

            # edge state of the station: chordwise U_e, spanwise W_e (swept profile only)
            uvel_edge = float(distribution.uvel_edge[station])
            dens_edge = float(distribution.dens_edge[station])
            visc_edge = float(distribution.visc_edge[station])
            temp_edge = float(distribution.temp_edge[station])
            pres_edge = float(distribution.pres_edge[station])
            wvel_edge = _station_spanwise_velocity(profile, distribution, station)

            # map the similarity coordinate to physical distance with the station's xi
            source_y = eta2y(
                eta=profile.eta,
                theta=profile.theta,
                x=x_station,
                transform=config.similarity_transform,
                edge=distribution,
            )

            # build dimensional source profiles
            source_temp = temp_edge * profile.theta
            source_dens = dens_edge / profile.theta
            source_visc = np.asarray(
                [transport.mu(float(temp)) for temp in source_temp],
                dtype=np.float64,
            )
            source_vvel = _station_wall_normal_velocity(
                eta=profile.eta,
                f=profile.f,
                fp=profile.fp,
                theta=profile.theta,
                distribution=distribution,
                station=station,
            )

            # spanwise velocity w = W_e g of a swept profile; a planar profile has w = 0
            if profile.g is None:
                source_wvel = np.zeros_like(profile.eta)
            else:
                source_wvel = wvel_edge * profile.g

            # interpolate inside eta_max and fill the outer grid with edge values
            line_fields = {
                "uvel": (uvel_edge * profile.fp, uvel_edge),
                "vvel": (source_vvel, float(source_vvel[-1])),
                "wvel": (source_wvel, wvel_edge),
                "temp": (source_temp, temp_edge),
                "dens": (source_dens, dens_edge),
                "visc": (source_visc, visc_edge),
            }
            for name, (source_values, edge_value) in line_fields.items():
                field_data[name][streamwise_index, :, spanwise_index] = _interpolate_with_edge_fill(
                    source_y,
                    source_values,
                    wall_distance,
                    edge_value,
                )
            field_data["pres"][streamwise_index, :, spanwise_index] = pres_edge

    # preserve grid metadata and record the mapping inputs
    attrs = dict(grid_dataset.attrs)
    attrs.update(
        {
            "generated by": "simbl.baseflow",
            "simbl solution input": ", ".join(str(path) for path in solution_paths),
            "edge state input": str(config.edge_state_input),
            "edge distribution": str(config.edge_distribution),
            "similarity transform": config.similarity_transform,
            "geometry transform": config.geometry_transform,
            "simbl d ln rho_e source": str(distribution.dens_derivative_source),
        }
    )
    output_dataset = Dataset(
        grid=grid,
        flow={name: Field(values) for name, values in field_data.items()},
        attrs=attrs,
    )

    # write the mapped dataset and create requested parent directories
    config.output.parent.mkdir(parents=True, exist_ok=True)
    output_path = write_hdf5(config.output, output_dataset, dtype=config.dtype)

    return output_path


def _profiles_by_station(
    profiles: list[SimilaritySolution],
    solution_paths: list[Path],
    distribution: EdgeDistribution,
) -> dict[int, SimilaritySolution]:
    """Station index of each profile: its stored station x, or every station for one profile.

    Args:
        profiles: Profiles read from the solution files.
        solution_paths: The files, for the error messages.
        distribution: Edge distribution of the mapping.

    Returns:
        Profile of each station that has one.

    Raises:
        ValueError: for several profiles of which one has no station, or two for one station.
    """

    # a single profile without a station serves every station
    profile_by_station: dict[int, SimilaritySolution] = {}
    single_without_station = len(profiles) == 1 and "station" not in profiles[0].metadata
    if single_without_station:
        for station in range(distribution.x.size):
            profile_by_station[station] = profiles[0]
    else:
        for profile, path in zip(profiles, solution_paths, strict=True):
            if "station" not in profile.metadata:
                raise ValueError(
                    f"{path}: profile has no station; with several profiles each needs its station x"
                )
            station = distribution.station_index(float(profile.metadata["station"]["x"]))
            if station in profile_by_station:
                raise ValueError(
                    f"{path}: a second profile for the station at x = {distribution.x[station]}"
                )
            profile_by_station[station] = profile

    return profile_by_station


def _station_spanwise_velocity(
    profile: SimilaritySolution,
    distribution: EdgeDistribution,
    station: int,
) -> float:
    """W_e of a station: from the distribution for a swept profile, zero for a planar one.

    Args:
        profile: Profile of the station.
        distribution: Edge distribution.
        station: Station index.

    Returns:
        W_e [m/s].

    Raises:
        ValueError: for a swept profile without W_e in the distribution, or a planar profile
            at a station with W_e != 0.
    """

    # swept profile: W_e from the distribution; planar profile: no spanwise edge velocity
    if profile.g is not None:
        if distribution.wvel_edge is None:
            raise ValueError(
                "a Falkner-Skan-Cooke profile needs wvel_edge in the edge distribution"
            )
        wvel_edge = float(distribution.wvel_edge[station])
    else:
        if distribution.wvel_edge is not None and distribution.wvel_edge[station] != 0.0:
            raise ValueError("a planar profile cannot be mapped at a station with wvel_edge != 0")
        wvel_edge = 0.0

    return wvel_edge


def _station_wall_normal_velocity(
    eta: NDArray[np.float64],
    f: NDArray[np.float64],
    fp: NDArray[np.float64],
    theta: NDArray[np.float64],
    distribution: EdgeDistribution,
    station: int,
) -> NDArray[np.float64]:
    """Wall-normal velocity of a locally similar profile at a station of an edge distribution.

    With psi = sqrt(2 xi) f(eta), rho v r_w^j = -d(psi)/dx at fixed y and df/dxi = 0, and
    y = sqrt(2 xi)/(rho_e U_e r_w^j) int_0^eta theta d(eta), the general form of
    _levy_lees_wall_normal_velocity is

        v = mu_e U_e r_w^j / sqrt(2 xi) * [(1 - beta - 2 d ln rho_e/d ln xi - 2j d ln r_w/d ln xi)
            f' int_0^eta theta d(eta) - theta f]

    For an isentropic edge 2 d ln rho_e/d ln xi = -(U_e/a_e)^2 beta, which gives the power-law
    factor 1 - beta + beta M_e^2; the distribution gives 2 d ln rho_e/d ln xi (from rho_e when
    it is given).

    Args:
        eta: Similarity coordinate.
        f: Stream function.
        fp: Velocity ratio u/U_e.
        theta: Temperature ratio T/T_e.
        distribution: Edge distribution.
        station: Station index (not the first station, xi > 0).

    Returns:
        Wall-normal velocity at each eta.
    """

    # int_0^eta theta d(eta), with the trapezoid rule that eta2y uses for y
    stretched_eta = cumulative_trapezoid(theta, eta, initial=0.0)

    # velocity scale mu_e U_e r_w^j / sqrt(2 xi) of the station
    radius_factor = 1.0
    if distribution.radius_wall is not None:
        radius_factor = float(distribution.radius_wall[station])
    visc_edge = float(distribution.visc_edge[station])
    uvel_edge = float(distribution.uvel_edge[station])
    xi = float(distribution.xi[station])
    velocity_scale = visc_edge * uvel_edge * radius_factor / np.sqrt(2.0 * xi)

    # d(eta)/dx at fixed y carries the x-variation of U_e, rho_e and r_w
    beta = float(distribution.beta[station])
    dens_term = float(distribution.dens_log_derivative[station])
    radius_term = distribution.geometry_index * float(distribution.radius_log_derivative[station])
    edge_factor = 1.0 - beta - dens_term - radius_term

    # v = scale * [edge_factor f' int_0^eta theta d(eta) - theta f]
    vvel = velocity_scale * (edge_factor * fp * stretched_eta - theta * f)

    return vvel


# --------------------------------------------------
# Levy-Lees wall-normal velocity
# --------------------------------------------------
def _levy_lees_wall_normal_velocity(
    eta: NDArray[np.float64],
    f: NDArray[np.float64],
    fp: NDArray[np.float64],
    theta: NDArray[np.float64],
    x: float,
    uvel_edge: float,
    nu_edge: float,
    beta: float,
    mach_edge: float,
) -> NDArray[np.float64]:
    """Wall-normal velocity of a locally similar Levy-Lees profile.

    With the stream function psi = sqrt(2 xi) f(eta), rho v = -d(psi)/dx at
    fixed y, and local similarity (df/dxi = 0):

        rho v = -(rho_e mu_e U_e / sqrt(2 xi)) * f - sqrt(2 xi) * f' * d(eta)/dx

    Since rho/rho_e = 1/theta, y = sqrt(2 xi)/(rho_e U_e) * int_0^eta theta d(eta), so

        d(eta)/dx = -(rho_e mu_e U_e / (2 xi)) * (1 - beta + beta M_e^2) * int_0^eta theta d(eta) / theta

    using dU_e/U_e = beta * dxi/(2 xi) and, for an isentropic edge,
    drho_e/rho_e = -(U_e/a_e)^2 dU_e/U_e. On an infinite swept wing U_e is the chordwise edge
    velocity and the spanwise W_e is constant, so d(Q_e^2/2) = U_e dU_e and the factor is the
    chordwise (U_e/a_e)^2 = M_e^2 cos^2(psi_p), not M_e^2 = (Q_e/a_e)^2. Written with
    M_e for the planar case, with xi = rho_e mu_e U_e x/(m + 1), as in eta2y,

        v = sqrt((m + 1) nu_e U_e / (2 x)) * [(1 - beta + beta M_e^2) f' int_0^eta theta d(eta) - theta f]

    For beta = 0: v = 1/2 sqrt(2 nu_e U_e / x) * (f' int_0^eta theta d(eta) - theta f).

    Args:
        eta: Similarity coordinate.
        f: Stream function.
        fp: Velocity ratio u/u_e.
        theta: Temperature ratio T/T_e.
        x: Streamwise station location in meters.
        uvel_edge: Edge streamwise velocity (chordwise U_e on a swept wing).
        nu_edge: Edge kinematic viscosity.
        beta: Hartree parameter of the station; m = beta / (2 - beta) inverts
            beta = 2m / (m + 1), which holds for constant rho_e mu_e.
        mach_edge: Edge Mach number U_e/a_e of the streamwise velocity (M_e cos(psi_p) on a
            swept wing).

    Returns:
        Wall-normal velocity at each eta.
    """

    # int_0^eta theta d(eta), with the trapezoid rule that eta2y uses for y
    stretched_eta = cumulative_trapezoid(theta, eta, initial=0.0)

    # velocity scale mu_e U_e / sqrt(2 xi) = sqrt((m + 1) nu_e U_e / (2 x))
    velocity_scale = np.sqrt(power_law_m_plus_1(beta) * nu_edge * uvel_edge / (2.0 * x))

    # d(eta)/dx at fixed y carries the x-variation of U_e and rho_e
    edge_factor = 1.0 - beta + beta * mach_edge**2

    # v = scale * [(1 - beta + beta M_e^2) f' int_0^eta theta d(eta) - theta f]
    vvel = velocity_scale * (edge_factor * fp * stretched_eta - theta * f)

    return vvel


def _edge_mach_number(edge_state: FlowState, profile_inputs: dict[str, Any], beta: float) -> float:
    """Edge Mach number for the wall-normal velocity (needed only for beta != 0).

    Args:
        edge_state: Dimensional edge FlowState of the base-flow mapping.
        profile_inputs: Inputs stored with the similarity profile (``metadata["inputs"]``).
        beta: Hartree parameter of the profile.

    Returns:
        M_e of the edge FlowState, else the profile's ``mach_edge``, else 0 for beta = 0.

    Raises:
        ValueError: for beta != 0 when neither source has the edge Mach number.
    """

    # take M_e from the edge FlowState, else from the inputs stored with the similarity profile
    if edge_state.mach is not None:
        mach_edge = float(edge_state.mach)
    elif "mach_edge" in profile_inputs:
        mach_edge = float(profile_inputs["mach_edge"])
    elif beta != 0.0:
        raise ValueError("beta != 0 requires the edge Mach number in the edge FlowState")
    else:
        # beta = 0: the wall-normal velocity does not depend on M_e
        mach_edge = 0.0

    return mach_edge


def _edge_streamline_angle(profile: SimilaritySolution, profile_inputs: dict[str, Any]) -> float:
    """Edge-streamline angle psi_p [deg] that splits Q_e into U_e and W_e.

    Args:
        profile: Similarity solution read from the solution file.
        profile_inputs: Inputs stored with the similarity profile (``metadata["inputs"]``).

    Returns:
        psi_p of a swept (Falkner-Skan-Cooke) profile, tan(psi_p) = W_e/U_e; 0 for a planar
        profile.

    Raises:
        ValueError: for a swept profile without ``psi_p`` in its inputs, or with psi_p outside
            [0, 90).
    """

    # planar profile: the edge velocity is chordwise
    if profile.g is None:
        psi_p = 0.0
    else:
        # swept profile: psi_p is an input of the solve, stored with the profile
        if "psi_p" not in profile_inputs:
            raise ValueError(
                "a Falkner-Skan-Cooke profile needs psi_p in its stored inputs to split Q_e "
                "into U_e and W_e"
            )
        psi_p = float(profile_inputs["psi_p"])

        # check the range of the solver input, tan(psi_p) = W_e/U_e with U_e > 0, W_e >= 0
        if not 0.0 <= psi_p < 90.0:
            raise ValueError(f"psi_p must be in [0, 90) degrees: got {psi_p}")

    return psi_p


# --------------------------------------------------
# validation and interpolation helpers
# --------------------------------------------------
def _validate_profile_endpoint(
    profile: SimilaritySolution,
    tolerance: float,
) -> None:
    """Require the finite eta domain to have reached uniform edge conditions."""

    endpoint_errors = {
        "fp": abs(float(profile.fp[-1]) - 1.0),
        "theta": abs(float(profile.theta[-1]) - 1.0),
        "fpp": abs(float(profile.fpp[-1])),
        "thetap": abs(float(profile.thetap[-1])),
    }

    # a swept profile also needs w/W_e = g -> 1 and g' -> 0
    if profile.g is not None:
        endpoint_errors["g"] = abs(float(profile.g[-1]) - 1.0)
        endpoint_errors["gp"] = abs(float(profile.gp[-1]))
    failed = {name: error for name, error in endpoint_errors.items() if error > tolerance}
    if failed:
        details = ", ".join(f"{name} error={error:.3e}" for name, error in failed.items())
        raise ValueError(
            "similarity profile has not converged to edge conditions at eta_max: "
            f"{details}; tolerance={tolerance:.3e}"
        )


def _interpolate_with_edge_fill(
    source_y: NDArray[np.float64],
    source_values: NDArray[np.float64],
    target_y: NDArray[np.float64],
    edge_value: float,
) -> NDArray[np.float64]:
    """Cubic-spline interpolate within eta_max and fill beyond it."""

    # validate the physical source coordinate
    if not np.all(np.diff(source_y) > 0.0):
        raise ValueError("eta2y output must be strictly increasing")

    # evaluate only inside the mapped similarity domain
    result = np.full(target_y.shape, edge_value, dtype=np.float64)
    interior = target_y <= source_y[-1]
    spline = CubicSpline(source_y, source_values, extrapolate=False)
    result[interior] = spline(target_y[interior])

    return result

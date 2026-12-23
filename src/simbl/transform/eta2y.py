"""Map similarity coordinate eta to physical wall-normal coordinate y."""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import NDArray

from simbl.solver.equations import VALID_EQUATIONS

# imports only used in type annotations, not at runtime
if TYPE_CHECKING:
    from simbl.transform.edge_distribution import EdgeDistribution

# --------------------------------------------------
# transform registries
# --------------------------------------------------
DEFAULT_ETA2Y_TRANSFORMS: dict[str, str] = {
    "falkner_skan": "levy_lees",
    "falkner_skan_cooke": "levy_lees",
}

Eta2YFunction = Callable[..., NDArray[np.float64]]

# body shapes of the Levy-Lees transformation and their geometry index j:
# - planar: flat plate or wedge, j = 0
# - cone: sharp cone with r_w = x sin(half angle), x along the surface (Mangler), j = 1
BODY_GEOMETRY_INDEX: dict[str, int] = {
    "planar": 0,
    "cone": 1,
}


# --------------------------------------------------
#  eta2y dispatcher
# --------------------------------------------------
def eta2y(
    eta: NDArray[np.float64],
    theta: NDArray[np.float64],
    x: float,
    dens_edge: float | None = None,
    uvel_edge: float | None = None,
    visc_edge: float | None = None,
    *,
    beta: float = 0.0,
    body: str = "planar",
    transform: str | None = None,
    equations: str | None = None,
    edge: EdgeDistribution | None = None,
) -> NDArray[np.float64]:
    """Map similarity coordinate eta to physical wall-normal coordinate y.

    Two ways to give the edge: the scalars ``dens_edge``, ``uvel_edge``, ``visc_edge`` with
    ``beta`` and ``body`` (power-law edge, the default), or an edge distribution ``edge``
    (xi by quadrature along the body), in which case x must be one of its stations.

    Args:
        eta: Similarity coordinate array.
        theta: Temperature ratio profile, theta = T / T_e.
        x: Streamwise station location in meters (distance along the surface).
        dens_edge: Dimensional edge density (power-law edge).
        uvel_edge: Dimensional edge streamwise velocity (power-law edge).
        visc_edge: Dimensional edge dynamic viscosity (power-law edge).
        beta: Hartree parameter beta = (2 xi / U_e) dU_e/dxi of the Levy-Lees transformation.
        body: Body shape, ``planar`` (flat plate, wedge) or ``cone`` (sharp cone, x along the
            surface, beta = 0 only).
        transform: Transform name. ``levy_lees`` is the only transform. If omitted, it is
            selected from ``equations``.
        equations: Governing equation family used when ``transform`` is omitted.
        edge: Edge distribution (``simbl.transform.edge_distribution``); replaces the edge
            scalars, ``beta`` and ``body``.

    Returns:
        Physical wall-normal coordinate array in meters.

    Raises:
        ValueError: If inputs are inconsistent or the transform cannot be resolved.
    """

    # validate the eta/theta coordinate pair before dispatching to the selected transform implementation
    if eta.ndim != 1:
        raise ValueError("eta must be a one-dimensional array")
    if theta.ndim != 1:
        raise ValueError("theta must be a one-dimensional array")
    if eta.shape != theta.shape:
        raise ValueError("eta and theta must have the same shape")
    if eta.size < 2:
        raise ValueError("eta and theta must contain at least two points")

    # resolve transform name from explicit name or equation-family default
    transform_name = _resolve_transform_name(transform=transform, equations=equations)

    # dispatch to concrete transform implementation
    transform_function = ETA2Y_TRANSFORMS[transform_name]

    # check that the edge is given one way only
    edge_scalars = (dens_edge, uvel_edge, visc_edge)
    if edge is None and any(value is None for value in edge_scalars):
        raise ValueError("eta2y needs dens_edge, uvel_edge and visc_edge, or an edge distribution")
    if edge is not None:
        if any(value is not None for value in edge_scalars):
            raise ValueError("give the edge state as scalars or as an edge distribution, not both")
        if beta != 0.0 or body != "planar":
            raise ValueError(
                "with an edge distribution, beta and the body come from the distribution"
            )

    # call transform function
    y = transform_function(
        eta=eta,
        theta=theta,
        x=x,
        dens_edge=dens_edge,
        uvel_edge=uvel_edge,
        visc_edge=visc_edge,
        beta=beta,
        body=body,
        edge=edge,
    )

    return y


# --------------------------------------------------
# eta 2 y transform for levy lees
# --------------------------------------------------
def eta2y_levy_lees(
    eta: NDArray[np.float64],
    theta: NDArray[np.float64],
    x: float,
    dens_edge: float | None = None,
    uvel_edge: float | None = None,
    visc_edge: float | None = None,
    beta: float = 0.0,
    body: str = "planar",
    edge: EdgeDistribution | None = None,
) -> NDArray[np.float64]:
    """Map eta to y using the Levy-Lees inverse transform.

    Evaluates y = sqrt(2 xi) / (rho_e U_e r_w^j) * int_0^eta theta d(eta) with the power-law
    xi = rho_e mu_e U_e r_w^(2j) x / (m + 1 + 2j), m = beta / (2 - beta), j = 0 for a planar
    body and j = 1 for a sharp cone (r_w proportional to x, beta = 0). The cone's y is the
    flat plate's y divided by sqrt(3) (Mangler). This xi is exact when rho_e mu_e is constant
    along the surface, as on a flat plate or a sharp cone (beta = 0); for an edge state that
    varies along the surface, xi = int_0^x rho_e U_e mu_e r_w^(2j) dx comes from the quadrature
    of an edge distribution ``edge``, and rho_e, U_e, r_w and j are those of its station at x.

    Args:
        eta: Similarity coordinate array.
        theta: Temperature ratio profile, theta = T / T_e.
        x: Streamwise station location in meters.
        dens_edge: Dimensional edge density.
        uvel_edge: Dimensional edge streamwise velocity.
        visc_edge: Dimensional edge dynamic viscosity.
        beta: Hartree parameter of the station; m = beta / (2 - beta) inverts
            beta = 2m / (m + 1), which holds for constant rho_e mu_e.
        body: Body shape, ``planar`` or ``cone``.
        edge: Edge distribution; replaces the edge scalars, beta and body.

    Returns:
        Physical wall-normal coordinate array in meters.

    Raises:
        ValueError: for beta >= 2, where the power law has no finite exponent m, for an
            unknown body, and for a cone with beta != 0; with an edge distribution, for an x
            that is not one of its stations, for the first station (xi = 0) and for a
            distribution without rho_e.
    """

    if edge is None:
        # compute Levy-Lees inverse scale from xi = rho_e * mu_e * u_e * r_w^(2j) * x / (m + 1 + 2j);
        # the factor r_w^j of eta cancels the r_w^j of sqrt(2 xi)
        xi_divisor = levy_lees_xi_divisor(beta, body)
        eta_scale = np.sqrt(xi_divisor * dens_edge * uvel_edge / (2.0 * visc_edge * x))
    else:
        # inverse scale rho_e U_e r_w^j / sqrt(2 xi) with the station's xi from the quadrature
        eta_scale = levy_lees_eta_scale(edge, x)

    # integrate inverse coordinate map
    y = _integrate_theta_over_eta(
        eta=eta,
        theta=theta,
        eta_scale=eta_scale,
    )

    return y


ETA2Y_TRANSFORMS: dict[str, Eta2YFunction] = {
    "levy_lees": eta2y_levy_lees,
}


# --------------------------------------------------
# function to check which transform should be used
# --------------------------------------------------
def _resolve_transform_name(transform: str | None, equations: str | None) -> str:
    """Resolve explicit transform names."""

    # resolve omitted transform from equation family
    if transform is None:
        if equations is None:
            raise ValueError("equations must be provided when transform is omitted")

        # normalize the equation name, strip whitespace, force to all lowercase and replace hyphens with underscores for flexible matching
        equations_key = equations.strip().lower().replace("-", "_")

        # validate the equation name and look up the default transform for that equation family
        if equations_key not in VALID_EQUATIONS:
            valid_equations = ", ".join(sorted(VALID_EQUATIONS))
            raise ValueError(f"Unknown equations '{equations}'. Choose: {valid_equations}")

        # look up the default transform for the validated equation family
        transform_key = DEFAULT_ETA2Y_TRANSFORMS[equations_key]

    else:
        # use the explicitly provided transform name
        transform_key = transform.strip().lower().replace("-", "_")

        # sanity check: validate the explicit transform name is known
        if transform_key not in ETA2Y_TRANSFORMS:
            valid_names = ", ".join(sorted(ETA2Y_TRANSFORMS))
            raise ValueError(f"Unknown eta2y transform '{transform}'. Choose: {valid_names}")

    return transform_key


# --------------------------------------------------
# helper function to integrate dy/deta = theta / eta_scale
# --------------------------------------------------
def _integrate_theta_over_eta(
    eta: NDArray[np.float64],
    theta: NDArray[np.float64],
    eta_scale: float,
) -> NDArray[np.float64]:
    """Integrate dy/deta = theta / eta_scale."""

    # integrate dy/deta = theta / eta_scale using a cumulative trapezoid rule

    # compute delta_eta
    delta_eta = np.diff(eta)
    # compute average theta for each segment
    average_theta = 0.5 * (theta[1:] + theta[:-1])
    # compute integral for each segment
    segment_integrals = average_theta * delta_eta
    # compute cumulative integral
    cumulative_integral = np.concatenate(([0.0], np.cumsum(segment_integrals)))
    # scale by eta_scale
    y = cumulative_integral / eta_scale

    return y


# --------------------------------------------------
# power-law length scale: m + 1 from beta
# --------------------------------------------------
def power_law_m_plus_1(beta: float) -> float:
    """Return m + 1 = 2 / (2 - beta) of the power law U_e = U_1 x^m with beta = 2m/(m + 1)

    Args:
        beta: Hartree parameter of the station.

    Returns:
        m + 1, positive for beta < 2.

    Raises:
        ValueError: for beta >= 2. beta = 2 is the limit m -> infinity (an exponential edge
            velocity), and beta > 2 gives m < -1; neither has the power-law xi = rho_e mu_e U_e x / (m + 1).
    """
    if beta >= 2.0:
        raise ValueError(
            f"beta = {beta}: the power-law length scale needs beta < 2 (m = beta/(2 - beta) is "
            "infinite at beta = 2 and below -1 beyond it); compute xi = int rho_e U_e mu_e dx instead"
        )

    # m + 1 = 2/(2 - beta) from m = beta/(2 - beta)
    m_plus_1 = 2.0 / (2.0 - beta)

    return m_plus_1


# --------------------------------------------------
# power-law length scale of a body: m + 1 + 2j from beta and the body shape
# --------------------------------------------------
def levy_lees_xi_divisor(beta: float, body: str = "planar") -> float:
    """Return m + 1 + 2j, the divisor of xi = rho_e mu_e U_e r_w^(2j) x / (m + 1 + 2j)

    For U_e = U_1 x^m and r_w proportional to x^j with constant rho_e mu_e, the Levy-Lees
    xi = int_0^x rho_e mu_e U_e r_w^(2j) dx integrates to rho_e mu_e U_e r_w^(2j) x / (m + 1 + 2j).
    A planar body (j = 0) gives m + 1; a sharp cone (j = 1, m = 0) gives 3, the Mangler factor.
    Every similarity scale with x follows from it: sqrt(Re_x) carries sqrt((m + 1 + 2j)/2)
    into the wall gradients and sqrt(2/(m + 1 + 2j)) into the thicknesses.

    Args:
        beta: Hartree parameter of the station.
        body: Body shape, ``planar`` (flat plate, wedge) or ``cone`` (sharp cone).

    Returns:
        m + 1 + 2j, positive for beta < 2.

    Raises:
        ValueError: for an unknown body, for a cone with beta != 0 (the sharp cone in a uniform
            edge flow is the only axisymmetric body with r_w proportional to x), and for beta >= 2.
    """

    # validate the body shape
    body_key = body.strip().lower()
    if body_key not in BODY_GEOMETRY_INDEX:
        valid_bodies = ", ".join(sorted(BODY_GEOMETRY_INDEX))
        raise ValueError(f"Unknown body '{body}'. Choose: {valid_bodies}")

    # check the cone is used for its similarity case only
    geometry_index = BODY_GEOMETRY_INDEX[body_key]
    if geometry_index == 1 and beta != 0.0:
        raise ValueError(
            f"body = 'cone' needs beta = 0 (a sharp cone in a uniform edge flow): got beta = {beta}"
        )

    # m + 1 from beta, then 2j for the body radius
    xi_divisor = power_law_m_plus_1(beta) + 2.0 * geometry_index

    return xi_divisor


# --------------------------------------------------
# inverse scale of eta at a station of an edge distribution
# --------------------------------------------------
def levy_lees_eta_scale(edge: EdgeDistribution, x: float) -> float:
    """Return rho_e U_e r_w^j / sqrt(2 xi), the scale with y = int_0^eta theta d(eta) / scale.

    Args:
        edge: Edge distribution.
        x: Distance along the surface [m]; must be a station after the first one.

    Returns:
        The inverse scale at the station [1/m].

    Raises:
        ValueError: for an x that is not a station, for the first station, where xi = 0 and
            the scale is a limit that a distribution does not give, and for a distribution
            without rho_e.
    """

    # find the station
    index = edge.station_index(x)
    if index == 0:
        raise ValueError(
            "the first station of an edge distribution has xi = 0, where y(eta) is a limit; "
            "map the stations after it"
        )
    if edge.dens_edge is None:
        raise ValueError("mapping eta to y needs rho_e: give dens_edge, or temp_edge and pres_edge")

    # rho_e U_e r_w^j / sqrt(2 xi) at the station
    radius_factor = 1.0
    if edge.radius_wall is not None:
        radius_factor = float(edge.radius_wall[index])
    dens_edge = float(edge.dens_edge[index])
    uvel_edge = float(edge.uvel_edge[index])
    xi = float(edge.xi[index])
    eta_scale = dens_edge * uvel_edge * radius_factor / np.sqrt(2.0 * xi)

    return eta_scale

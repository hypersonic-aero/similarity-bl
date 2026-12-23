"""Engineering wall quantities of a similarity solution

Computes, from the wall values of a solved profile, the quantities usually derived by hand:
the Chapman-Rubesin parameter at the wall C_w, the skin friction c_f, the scaled wall heat
flux, the Stanton number St, the Reynolds-analogy factor 2 St/c_f, the recovery factor r with
the adiabatic-wall temperature T_aw, and the thicknesses delta_99, delta* and theta. Every
quantity is returned in the x-independent form that a similarity solution gives:
c_f sqrt(Re_x), St sqrt(Re_x), q_w sqrt(Re_x)/(rho_e U_e h_0e) and (delta/x) sqrt(Re_x),
with Re_x = rho_e U_e x / mu_e.

Definitions:
    c_f = tau_w / (1/2 rho_e U_e^2)                            (planar)
    c_f,x = tau_w,x / (1/2 rho_e Q_e^2), c_f,z = tau_w,z / (1/2 rho_e Q_e^2)   (swept)
    c_f = |tau_w| / (1/2 rho_e Q_e^2), |tau_w| = (tau_w,x^2 + tau_w,z^2)^(1/2)  (swept, resultant)
    St = q_w / [rho_e Q_e c_p (T_w - T_aw)]                    (Q_e = U_e without sweep)
    2 St / c_f with the resultant c_f                          (1 at Pr = 1, C = 1, beta = 0)
    q_w = -k_w dT/dy at the wall, positive from the wall into the gas
    r = (T_aw - T_e) / (T_0e - T_e)

The x-scaling follows from the power-law Levy-Lees xi = rho_e mu_e U_e r_w^(2j) x / k with
k = m + 1 + 2j (simbl.transform.levy_lees_xi_divisor): a flat plate has k = 1, a planar
power-law edge U_e ~ x^m has k = m + 1 and a sharp cone k = 3. Wall gradients carry sqrt(k/2)
and thicknesses sqrt(2/k), so the cone's c_f sqrt(Re_x) and St sqrt(Re_x) are sqrt(3) times, and
its thicknesses 1/sqrt(3) times, those of the flat plate.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from gas_models.transport import get_transport_model

from simbl.solver.falkner_skan_cooke.solution import FalknerSkanCookeSolution
from simbl.solver.inputs import SimilarityInputs
from simbl.solver.main import solve_similarity
from simbl.solver.options import SolverOptions
from simbl.transform.eta2y import levy_lees_xi_divisor

# imports only used in type annotations, not at runtime (improved performance)
if TYPE_CHECKING:
    from gas_models.transport import TransportModel

    from simbl.solver.falkner_skan.solution import FalknerSkanSolution


# --------------------------------------------------
# wall quantities dataclass
# --------------------------------------------------
@dataclass(frozen=True, slots=True)
class WallQuantities:
    """Engineering wall quantities of a similarity solution in x-independent form

    Re_x = rho_e U_e x / mu_e with the chordwise U_e, the velocity of the Levy-Lees xi.

    Attributes:
        body (str): Body shape the quantities are scaled for, ``planar`` or ``cone``.
        C_w (float): Chapman-Rubesin parameter at the wall, rho_w mu_w / (rho_e mu_e).
        cf_sqrt_re_x (float): c_f sqrt(Re_x) of the resultant wall shear,
            c_f = |tau_w| / (1/2 rho_e Q_e^2) with |tau_w| = (tau_w,x^2 + tau_w,z^2)^(1/2);
            without sweep c_f = tau_w / (1/2 rho_e U_e^2).
        cf_x_sqrt_re_x (float | None): Chordwise c_f,x sqrt(Re_x), c_f,x = tau_w,x / (1/2 rho_e Q_e^2).
            None for a planar (Falkner-Skan) solution.
        cf_z_sqrt_re_x (float | None): Spanwise c_f,z sqrt(Re_x), c_f,z = tau_w,z / (1/2 rho_e Q_e^2).
            None for a planar (Falkner-Skan) solution.
        q_w_h0e_sqrt_re_x (float): Scaled wall heat flux q_w sqrt(Re_x) / (rho_e U_e h_0e), with
            the edge total enthalpy h_0e = c_p T_0e; positive from the wall into the gas.
        St_sqrt_re_x (float): St sqrt(Re_x), St = q_w / [rho_e Q_e c_p (T_w - T_aw)]. NaN on an
            adiabatic wall.
        reynolds_analogy (float): Reynolds-analogy factor 2 St / c_f with the resultant c_f.
            NaN on an adiabatic wall.
        theta_aw (float): T_aw / T_e of the adiabatic wall at the same edge state and beta.
        T_aw (float): Adiabatic-wall temperature [K].
        r (float): Recovery factor (T_aw - T_e) / (T_0e - T_e).
        delta99_sqrt_re_x (float): (delta_99 / x) sqrt(Re_x), delta_99 = y where u/U_e = 0.99.
        displacement_thickness_sqrt_re_x (float): (delta* / x) sqrt(Re_x).
        momentum_thickness_sqrt_re_x (float): (theta / x) sqrt(Re_x).
    """

    body: str
    C_w: float
    cf_sqrt_re_x: float
    cf_x_sqrt_re_x: float | None
    cf_z_sqrt_re_x: float | None
    q_w_h0e_sqrt_re_x: float
    St_sqrt_re_x: float
    reynolds_analogy: float
    theta_aw: float
    T_aw: float
    r: float
    delta99_sqrt_re_x: float
    displacement_thickness_sqrt_re_x: float
    momentum_thickness_sqrt_re_x: float


# --------------------------------------------------
# public api
# --------------------------------------------------
def wall_quantities(
    solution: FalknerSkanSolution | FalknerSkanCookeSolution,
    problem: SimilarityInputs,
    *,
    body: str = "planar",
    options: SolverOptions | None = None,
    visc_model: TransportModel | None = None,
    adiabatic: FalknerSkanSolution | FalknerSkanCookeSolution | None = None,
    xi_divisor: float | None = None,
) -> WallQuantities:
    """Compute the engineering wall quantities of a solved similarity profile

    St, r and T_aw need the adiabatic-wall temperature at the same edge state, beta and psi_p.
    On an adiabatic wall it is the solution's own wall temperature. On an isothermal wall
    simbl solves the adiabatic case, unless ``adiabatic`` passes one that is already solved.

    Args:
        solution: Converged similarity solution.
        problem: The inputs the solution was solved for.
        body: Body shape, ``planar`` (flat plate, wedge, swept wedge) or ``cone`` (sharp cone,
            x along the surface; beta = 0 and no sweep).
        options: Solver options of the adiabatic solve. Default: the equations of the
            solution, on its eta grid.
        visc_model: Viscosity model. Default: the model of ``problem``.
        adiabatic: Solved adiabatic solution at the same edge state, beta and psi_p, reused
            instead of solving it (isothermal walls only).
        xi_divisor: k = rho_e mu_e U_e r_w^(2j) x / xi of a station of an edge distribution
            (``EdgeDistribution.xi_divisor``, x from the first station), which replaces the
            power-law k of beta and body; ``body`` is then left at ``planar``.

    Returns:
        The wall quantities.

    Raises:
        ValueError: for a solution with non-finite profiles (a solve that did not converge),
            an unknown body, a cone with beta != 0 or a swept solution, ``adiabatic`` given
            for an adiabatic wall, ``options`` with other equations than the solution, or
            ``xi_divisor`` not positive or given with a body other than ``planar``.
        RuntimeError: if the adiabatic solve does not converge.

    Examples:
        >>> from simbl import SimilarityInputs, solve_similarity, wall_quantities
        >>> problem = SimilarityInputs(mach_edge=4.82, temp_edge=79.6957, wall_bc="isothermal", temp_wall=300.0)
        >>> solution, info = solve_similarity(problem)
        >>> quantities = wall_quantities(solution, problem)
        >>> round(quantities.cf_sqrt_re_x, 4)
        0.6406
    """

    # validate the solution: a solve that did not converge has NaN profiles
    profiles = (solution.fpp, solution.theta, solution.thetap)
    for values in profiles:
        if not np.all(np.isfinite(values)):
            raise ValueError("solution has non-finite profiles: the solve did not converge")

    # the swept branch has the crossflow profile g
    swept = isinstance(solution, FalknerSkanCookeSolution)
    if swept:
        equations = "falkner_skan_cooke"
    else:
        equations = "falkner_skan"

    # check the body: a cone is a similarity case only without pressure gradient and sweep
    if swept and body.strip().lower() == "cone":
        raise ValueError("body = 'cone' is not available for a swept (falkner_skan_cooke) solution")

    # k of the power-law xi from beta and the body, or the k of a station of an edge distribution
    if xi_divisor is None:
        xi_divisor = levy_lees_xi_divisor(problem.beta, body)
    else:
        if body.strip().lower() != "planar":
            raise ValueError("xi_divisor carries the body: leave body at 'planar'")
        if not xi_divisor > 0.0:
            raise ValueError(f"xi_divisor must be > 0: got {xi_divisor}")

    # default viscosity model: the one the problem was solved with
    if visc_model is None:
        visc_model = get_transport_model(
            problem.viscosity_model,
            **(problem.viscosity_model_kwargs or {}),
        )

    # edge state: compressibility parameter lambda = (gamma - 1)/2 M_e^2, with M_e = Q_e/a_e
    # in the swept branch, and the edge-streamline angle psi_p (U_e = Q_e cos(psi_p))
    temp_edge = problem.temp_edge
    compressibility = 0.5 * (problem.gamma - 1.0) * problem.mach_edge**2
    psi_p = math.radians(problem.psi_p)
    cos_psi = math.cos(psi_p)
    sin_psi = math.sin(psi_p)

    # wall values of the profiles
    theta_wall = float(solution.theta[0])
    fpp_wall = float(solution.fpp[0])
    thetap_wall = float(solution.thetap[0])

    # Chapman-Rubesin parameter at the wall: rho_w mu_w / (rho_e mu_e) = mu(T_w) / (mu_e Theta_w),
    # since rho_w / rho_e = 1 / Theta_w at constant pressure across the layer
    visc_wall = visc_model.mu(temp_edge * theta_wall)
    visc_edge = visc_model.mu(temp_edge)
    chapman_rubesin_wall = visc_wall / (visc_edge * theta_wall)

    # x-scaling factors: dy/deta = Theta sqrt(2/k) x / sqrt(Re_x)
    gradient_factor = math.sqrt(0.5 * xi_divisor)
    thickness_factor = math.sqrt(2.0 / xi_divisor)

    # skin friction: tau_w,x = C_w rho_e U_e^2 f''(0) sqrt(k/2) / sqrt(Re_x), divided by
    # 1/2 rho_e U_e^2 (planar) or 1/2 rho_e Q_e^2 (swept, U_e^2 / Q_e^2 = cos^2 psi_p)
    cf_chordwise = 2.0 * gradient_factor * chapman_rubesin_wall * fpp_wall * cos_psi**2

    # spanwise skin friction: tau_w,z = C_w rho_e U_e W_e g'(0) sqrt(k/2) / sqrt(Re_x),
    # with U_e W_e / Q_e^2 = cos(psi_p) sin(psi_p)
    # resultant skin friction: |tau_w| = (tau_w,x^2 + tau_w,z^2)^(1/2) over 1/2 rho_e Q_e^2;
    # it is the skin friction of the Reynolds analogy, and the planar c_f without sweep
    cf_x_sqrt_re_x = None
    cf_z_sqrt_re_x = None
    if swept:
        gp_wall = float(solution.gp[0])
        cf_x_sqrt_re_x = cf_chordwise
        cf_z_sqrt_re_x = 2.0 * gradient_factor * chapman_rubesin_wall * gp_wall * sin_psi * cos_psi
        cf_sqrt_re_x = math.hypot(cf_x_sqrt_re_x, cf_z_sqrt_re_x)
    else:
        cf_sqrt_re_x = cf_chordwise

    # wall heat flux: q_w = -k_w dT/dy = -(C_w / Pr) c_p T_e Theta'(0) rho_e U_e sqrt(k/2) / sqrt(Re_x);
    # scaled with rho_e U_e h_0e, h_0e = c_p T_e (1 + lambda), this is the S'(0) form, since
    # S'(0) = Theta'(0) / (1 + lambda) at the wall (u = w = 0)
    # (an adiabatic wall has Theta'(0) = 0 and q_w = 0 exactly, written as +0.0)
    heat_flux_te = -gradient_factor * chapman_rubesin_wall * thetap_wall / problem.prandtl
    if problem.wall_bc == "adiabatic":
        heat_flux_te = 0.0
    q_w_h0e_sqrt_re_x = heat_flux_te / (1.0 + compressibility)

    # adiabatic-wall temperature: the solution's own wall on an adiabatic wall, otherwise
    # the adiabatic solve at the same edge state, beta and psi_p
    if problem.wall_bc == "adiabatic":
        if adiabatic is not None:
            raise ValueError(
                "adiabatic= is for isothermal walls; an adiabatic solution is its own reference"
            )
        theta_aw = theta_wall
    else:
        if adiabatic is None:
            adiabatic = _solve_adiabatic(solution, problem, equations, options, visc_model)
        theta_aw = float(adiabatic.theta[0])
    recovery_factor = (theta_aw - 1.0) / compressibility

    # Stanton number based on T_w - T_aw and rho_e Q_e c_p: undefined on an adiabatic wall
    # (q_w = 0 and T_w = T_aw); St / c_f uses the resultant c_f, so that 2 St / c_f = 1 on the
    # (swept) flat plate at Pr = 1 and C = 1 for any psi_p
    theta_difference = theta_wall - theta_aw
    if problem.wall_bc == "adiabatic" or theta_difference == 0.0:
        stanton_sqrt_re_x = math.nan
        reynolds_analogy = math.nan
    else:
        stanton_sqrt_re_x = heat_flux_te * cos_psi / theta_difference
        reynolds_analogy = 2.0 * stanton_sqrt_re_x / cf_sqrt_re_x

    # thicknesses: y = sqrt(2/k) x / sqrt(Re_x) int Theta d eta; delta_99 integrates
    # Theta up to eta_99 (as eta2y does), not eta_99 times the scale
    eta_99 = solution.delta99()
    delta99_sqrt_re_x = thickness_factor * _integrate_theta_to(solution.eta, solution.theta, eta_99)
    displacement_sqrt_re_x = thickness_factor * solution.displacement_thickness()
    momentum_sqrt_re_x = thickness_factor * solution.momentum_thickness()

    # collect
    quantities = WallQuantities(
        body=body.strip().lower(),
        C_w=chapman_rubesin_wall,
        cf_sqrt_re_x=cf_sqrt_re_x,
        cf_x_sqrt_re_x=cf_x_sqrt_re_x,
        cf_z_sqrt_re_x=cf_z_sqrt_re_x,
        q_w_h0e_sqrt_re_x=q_w_h0e_sqrt_re_x,
        St_sqrt_re_x=stanton_sqrt_re_x,
        reynolds_analogy=reynolds_analogy,
        theta_aw=theta_aw,
        T_aw=temp_edge * theta_aw,
        r=recovery_factor,
        delta99_sqrt_re_x=delta99_sqrt_re_x,
        displacement_thickness_sqrt_re_x=displacement_sqrt_re_x,
        momentum_thickness_sqrt_re_x=momentum_sqrt_re_x,
    )

    return quantities


# --------------------------------------------------
# helpers
# --------------------------------------------------
def _solve_adiabatic(
    solution: FalknerSkanSolution | FalknerSkanCookeSolution,
    problem: SimilarityInputs,
    equations: str,
    options: SolverOptions | None,
    visc_model: TransportModel,
) -> FalknerSkanSolution | FalknerSkanCookeSolution:
    """Solve the adiabatic wall at the edge state, beta and psi_p of an isothermal problem."""

    # default options: the solution's equations on its eta grid
    if options is None:
        options = SolverOptions(
            equations=equations,
            eta_max=float(solution.eta[-1]),
            n_points=int(solution.eta.size),
        )
    elif options.equations != equations:
        raise ValueError(
            f"options.equations = {options.equations!r} but the solution is {equations!r}"
        )

    # the same problem with an adiabatic wall
    adiabatic_problem = dataclasses.replace(problem, wall_bc="adiabatic", temp_wall=None)

    # solve and check: an unconverged reference temperature is never used
    adiabatic, info = solve_similarity(adiabatic_problem, options, visc_model=visc_model)
    if not info.converged:
        raise RuntimeError(f"adiabatic-wall solve for T_aw did not converge ({info.stop_reason})")

    return adiabatic


def _integrate_theta_to(eta: np.ndarray, theta: np.ndarray, eta_end: float) -> float:
    """Trapezoid integral of Theta from the wall to eta_end, the integral of eta2y."""

    # grid points below eta_end, closed by the interpolated end point
    below = eta < eta_end
    eta_part = np.append(eta[below], eta_end)
    theta_part = np.append(theta[below], np.interp(eta_end, eta, theta))

    # integrate
    integral = float(np.trapezoid(theta_part, eta_part))

    return integral

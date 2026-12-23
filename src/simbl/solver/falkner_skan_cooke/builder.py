"""Falkner-Skan-Cooke problem builder

Constructs a SolverProblem for the 3D compressible Falkner-Skan-Cooke model
(7-equation ODE in flux form, 3 shooting variables).

Implements Liu (2021), Phys. Fluids 33, 126109, Eqs. 16-18.
State vector (docs/theory/falkner_skan_cooke/reduction_of_order.md):
[Y_0, ..., Y_6] = [f, f', C f'', g, C g', S, Y_6], with S = h_0/h_0e and Y_6 the energy flux
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import NDArray

from simbl.solver.bcs import theta_aw_estimate, theta_unknown_guess
from simbl.solver.falkner_skan_cooke.initial_guess import build_y0, get_initial_guess
from simbl.solver.falkner_skan_cooke.ode import bl_ode, profile_to_state, state_to_profile
from simbl.solver.profiles import build_initial_profile
from simbl.solver.shooting import SolverProblem

# imports only used in type annotations, not at runtime (improved performance)
# avoids circular imports between solver modules
if TYPE_CHECKING:
    from gas_models.transport import TransportModel

    from simbl.solver.inputs import SimilarityInputs


# --------------------------------------------------
# problem builder
# called from main.py to assemble everything the generic shooting method
# needs: ODE function, initial condition builder, residual, and initial guess
# --------------------------------------------------
def build_solver_problem(
    problem: SimilarityInputs,
    visc_model: TransportModel,
    *,
    initial_fpp: float | None = None,
    initial_gp: float | None = None,
    initial_theta_wall: float | None = None,
    initial_thetap_wall: float | None = None,
) -> SolverProblem:
    """Build a SolverProblem for the Falkner-Skan-Cooke model

    Args:
        problem (SimilarityInputs): Physics specification (including psi_p).
        visc_model (TransportModel): Viscosity model instance.
        initial_fpp (float, optional): Override initial guess for f''(0).
        initial_gp (float, optional): Override initial guess for g'(0) (crossflow velocity gradient at wall).
        initial_theta_wall (float, optional): Override initial guess for theta(0) (adiabatic wall only).
        initial_thetap_wall (float, optional): Override initial guess for theta'(0) (isothermal wall only).

    Returns:
        SolverProblem: Ready-to-solve problem for the generic shooter. Its initial guess is in the
            unknowns of the state: [C_w f''(0), C_w g'(0), S_w] (adiabatic) or
            [C_w f''(0), C_w g'(0), Y_6(0)] (isothermal), converted from the wall values of the
            lookup table or the user.
    """
    # resolve initial guess, as wall values [f''(0), g'(0), theta(0) or theta'(0)]
    # user can partially override initial guess or rely entirely on the lookup table
    theta_unknown = theta_unknown_guess(problem.wall_bc, initial_theta_wall, initial_thetap_wall)
    if initial_fpp is not None and initial_gp is not None and theta_unknown is not None:
        # if user provided all three shooting variables, use them directly (precedence over lookup table)
        guess = np.array([initial_fpp, initial_gp, theta_unknown])
    else:
        # some lookup logic is needed

        # build key_values dict for lookup table
        key_values = {"mach": problem.mach_edge, "beta": problem.beta, "psi_p": problem.psi_p}
        if problem.wall_bc == "adiabatic":
            key_values["temp_edge"] = problem.temp_edge
        elif problem.wall_bc == "isothermal":
            key_values["theta_wall"] = problem.theta_wall

        # get initial guess from lookup table based on problem parameters (wired in initial_guess module)
        guess = get_initial_guess(wall_bc=problem.wall_bc, key_values=key_values).copy()

        # for adiabatic walls, replace the lookup-table theta_aw estimate with the laminar
        # recovery temperature 1 + sqrt(Pr)*lambda, a reliable start for every M_e and T_e.
        if problem.wall_bc == "adiabatic":
            theta_aw_est = theta_aw_estimate(problem)
            guess[2] = theta_aw_est

        # apply any user overrides if provided on top of lookup prediction
        if initial_fpp is not None:
            guess[0] = initial_fpp
        if initial_gp is not None:
            guess[1] = initial_gp
        if theta_unknown is not None:
            guess[2] = theta_unknown

    # ODE setup: precompute the loop-invariant parameters lambda and cos^2(psi_p), then bind
    # everything into a two-argument function for solve_ivp

    # the energy equation depends on the edge state through lambda = (gamma-1)/2 * M_e^2
    # (M_e = Q_e/a_e) and the edge-streamline angle psi_p, cos(psi_p) = U_e/Q_e.
    # The solver always receives local edge conditions, so both are constants here.
    # Computing them once here avoids repeating trig + arithmetic on every ODE call.
    psi_p_rad = np.radians(problem.psi_p)
    cos2_psi_p = np.cos(psi_p_rad) ** 2
    lam = (problem.gamma - 1.0) / 2.0 * problem.mach_edge**2

    def ode_func(eta: float, y: NDArray[np.float64]) -> NDArray[np.float64]:
        return bl_ode(eta, y, problem, visc_model, lam, cos2_psi_p)

    # conversions between the state [f, f', C f'', g, C g', S, Y_6] and the profile
    # [f, f', f'', theta, theta', g, g'], with C from the viscosity law
    def to_profile(y: NDArray[np.float64]) -> NDArray[np.float64]:
        return state_to_profile(y, problem, visc_model, lam, cos2_psi_p)

    def to_state(profile: NDArray[np.float64]) -> NDArray[np.float64]:
        return profile_to_state(profile, problem, visc_model, lam, cos2_psi_p)

    # wall profile of the guess: f = f' = g = 0, f''(0), g'(0), and theta(0) and theta'(0) from the wall type
    if problem.wall_bc == "isothermal":
        wall_profile = np.array([0.0, 0.0, guess[0], problem.theta_wall, guess[2], 0.0, guess[1]])
    else:
        wall_profile = np.array([0.0, 0.0, guess[0], guess[2], 0.0, 0.0, guess[1]])

    # the wall value S_w = theta_w/(1 + lambda) of an isothermal wall (f' = g = 0 at the wall)
    s_wall = None
    if problem.wall_bc == "isothermal":
        s_wall = problem.theta_wall / (1.0 + lam)

    # Initial condition builder (3 shooting variables -> 7-element y0)
    # State vector: [f, f', C f'', g, C g', S, Y_6]
    # Note: S_w = theta_w/(1 + lambda), with theta_w = T_wall/T_edge, is passed to build_y0
    def build_initial_condition(s: NDArray[np.float64]) -> NDArray[np.float64]:
        return build_y0(wall_bc=problem.wall_bc, s_wall=s_wall, shooting_vars=s)

    # Residual function for boundary conditions at eta -> infinity:
    #   fp(inf) = 1     (streamwise velocity reaches edge value)
    #   g(inf) = g_edge_target
    #   S(inf) = 1      (total enthalpy reaches edge value; with f' = g = 1, theta = 1)
    #
    # g = w/W_e is normalized by the edge crossflow, so g(inf) = 1 for every psi_p.
    # At psi_p = 0 (W_e = 0) g is the limit of the crossflow profile for psi_p -> 0: the
    # crossflow equation does not contain psi_p and does not act on f and theta there
    # (lambda sin^2(psi_p) = 0), so the output is continuous in psi_p.
    g_edge_target = 1.0

    def residual(y_edge: NDArray[np.float64]) -> NDArray[np.float64]:
        return np.array(
            [
                # f'(inf) - 1
                y_edge[1] - 1.0,
                # g(inf) - g_edge_target
                y_edge[3] - g_edge_target,
                # S(inf) - 1
                y_edge[5] - 1.0,
            ]
        )

    # boundary condition function for solve_bvp (collocation fallback)
    #
    # state vector: [f, f', C f'', g, C g', S, Y_6]  (indices 0-6)
    # wall: f=0, f'=0, g=0 always; S or the energy flux Y_6 fixed depending on wall_bc
    # edge: f'=1, S=1, g=g_edge_target
    if problem.wall_bc == "isothermal":

        def bc_func(ya: NDArray[np.float64], yb: NDArray[np.float64]) -> NDArray[np.float64]:
            return np.array(
                [
                    # f(0) = 0
                    ya[0],
                    # f'(0) = 0
                    ya[1],
                    # S(0) = S_w = (Tw/Te)/(1 + lambda)
                    ya[5] - s_wall,
                    # g(0) = 0
                    ya[3],
                    # f'(inf) = 1
                    yb[1] - 1.0,
                    # S(inf) = 1
                    yb[5] - 1.0,
                    # g(inf) = g_edge_target
                    yb[3] - g_edge_target,
                ]
            )

        # shooting unknowns, in shooting order: C_w f''(0), C_w g'(0), Y_6(0) — state indices 2, 4, 6
        sv_indices = [2, 4, 6]

    else:
        # adiabatic: Y_6(0) = (C_w/Pr) S'(0) = 0; S(0) is the shooting unknown
        def bc_func(ya: NDArray[np.float64], yb: NDArray[np.float64]) -> NDArray[np.float64]:
            return np.array(
                [
                    # f(0) = 0
                    ya[0],
                    # f'(0) = 0
                    ya[1],
                    # Y_6(0) = 0  (zero heat flux)
                    ya[6],
                    # g(0) = 0
                    ya[3],
                    # f'(inf) = 1
                    yb[1] - 1.0,
                    # S(inf) = 1
                    yb[5] - 1.0,
                    # g(inf) = g_edge_target
                    yb[3] - g_edge_target,
                ]
            )

        # shooting unknowns, in shooting order: C_w f''(0), C_w g'(0), S(0) — state indices 2, 4, 5
        sv_indices = [2, 4, 5]

    # the initial guess in the unknowns of the state: the wall profile of the guessed wall values
    # converted to the state (C_w f''(0), C_w g'(0), and S_w or Y_6(0))
    wall_state = to_state(wall_profile)
    initial_unknowns = wall_state[sv_indices]

    # the wall values that correspond to the shooting variables, as profile indices:
    # f''(0), g'(0), then theta'(0) (isothermal) or theta(0) (adiabatic)
    if problem.wall_bc == "isothermal":
        wall_value_indices = [2, 6, 4]
    else:
        wall_value_indices = [2, 6, 3]

    # pack into SolverProblem dataclass (convenience wrapper) for the generic shooting method (defined in shooting.py)
    solver_problem = SolverProblem(
        ode_function=ode_func,
        build_initial_condition=build_initial_condition,
        residual_function=residual,
        n_shooting=3,
        initial_guess=initial_unknowns,
        bc_function=bc_func,
        shooting_var_indices=sv_indices,
        state_to_profile=to_profile,
        profile_to_state=to_state,
        wall_value_indices=wall_value_indices,
    )

    # absolute integration tolerance of S and Y_6 divided by (1 + lambda): theta = (1 + lambda) S - ...
    # and the heat flux is (1 + lambda) Y_6 at the wall, so an error in S or Y_6 is an error (1 + lambda)
    # times larger in theta; with this factor `tolerance` bounds the error in theta, as in the planar state
    scale_s = 1.0 / (1.0 + lam)
    solver_problem.atol_scale = np.array([1.0, 1.0, 1.0, 1.0, 1.0, scale_s, scale_s])

    # model profile (Crocco-Busemann temperature on an erf velocity shape), converted to the
    # state, that starts multiple shooting and the bvp solver when no neighbouring solution is available
    solver_problem.profile_guess = lambda eta: to_state(
        build_initial_profile(problem, solver_problem, eta)
    )

    return solver_problem

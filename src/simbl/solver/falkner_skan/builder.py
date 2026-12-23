"""Falkner-Skan problem builder

Constructs a SolverProblem for the 2D compressible Falkner-Skan model
(5-equation ODE in flux form, 2 shooting variables).

State vector (docs/theory/falkner_skan/reduction_of_order.md):
[Y_0, ..., Y_4] = [f, f', C f'', theta, (C/Pr) theta']
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import NDArray

from simbl.solver.bcs import theta_aw_estimate, theta_unknown_guess
from simbl.solver.falkner_skan.initial_guess import build_y0, get_initial_guess
from simbl.solver.falkner_skan.ode import bl_ode, profile_to_state, state_to_profile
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
    initial_theta_wall: float | None = None,
    initial_thetap_wall: float | None = None,
) -> SolverProblem:
    """Build a SolverProblem for the Falkner-Skan model

    Args:
        problem (SimilarityInputs): Physics specification.
        visc_model (TransportModel): Viscosity model instance.
        initial_fpp (float, optional): Override initial guess for f''(0).
        initial_theta_wall (float, optional): Override initial guess for theta(0) (adiabatic wall only).
        initial_thetap_wall (float, optional): Override initial guess for theta'(0) (isothermal wall only).

    Returns:
        SolverProblem: Ready-to-solve problem for the generic shooter. Its initial guess is in the
            unknowns of the state: [C_w f''(0), theta(0)] (adiabatic) or [C_w f''(0), (C_w/Pr) theta'(0)]
            (isothermal), converted from the wall values of the lookup table or the user.
    """
    # resolve initial guess, as wall values [f''(0), theta(0) or theta'(0)]
    # user can partially override initial guess or rely entirely on the lookup table
    theta_unknown = theta_unknown_guess(problem.wall_bc, initial_theta_wall, initial_thetap_wall)
    if initial_fpp is not None and theta_unknown is not None:
        # if user provided both shooting variables, use them directly (precedence over lookup table)
        guess = np.array([initial_fpp, theta_unknown])
    else:
        # some lookup logic is needed

        # build key_values dict for lookup table
        key_values = {"mach": problem.mach_edge, "beta": problem.beta}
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
            guess[1] = theta_aw_est

        # apply any user overrides if provided on top of lookup prediction
        if initial_fpp is not None:
            guess[0] = initial_fpp
        if theta_unknown is not None:
            guess[1] = theta_unknown

    # conversions between the state [f, f', C f'', theta, (C/Pr) theta'] and the profile
    # [f, f', f'', theta, theta'], with C from the viscosity law
    def to_profile(y: NDArray[np.float64]) -> NDArray[np.float64]:
        return state_to_profile(y, problem, visc_model)

    def to_state(profile: NDArray[np.float64]) -> NDArray[np.float64]:
        return profile_to_state(profile, problem, visc_model)

    # wall profile of the guess: f = f' = 0, f''(0), and theta(0) and theta'(0) from the wall type
    if problem.wall_bc == "isothermal":
        wall_profile = np.array([0.0, 0.0, guess[0], problem.theta_wall, guess[1]])
    else:
        wall_profile = np.array([0.0, 0.0, guess[0], guess[1], 0.0])

    # ODE setup: bind problem and visc_model into a two argument function for solve_ivp
    def ode_func(eta: float, y: NDArray[np.float64]) -> NDArray[np.float64]:
        return bl_ode(eta, y, problem, visc_model)

    # initial condition builder (2 shooting variables -> 5-element y0 = [Y_0(0), ..., Y_4(0)])
    def build_initial_condition(s: NDArray[np.float64]) -> NDArray[np.float64]:
        return build_y0(wall_bc=problem.wall_bc, theta_wall=problem.theta_wall, shooting_vars=s)

    # residual function: f'(inf) = 1 (Y_1), theta(inf) = 1 (Y_3)
    def residual(y_edge: NDArray[np.float64]) -> NDArray[np.float64]:
        return np.array(
            [
                # f'(inf) - 1
                y_edge[1] - 1.0,
                # theta(inf) - 1
                y_edge[3] - 1.0,
            ]
        )

    # boundary condition function for solve_bvp (collocation fallback)
    #
    # encodes both wall and edge BCs as a single residual vector:
    #   ya = state at eta=0 (wall),  yb = state at eta=eta_max (edge)
    # state vector: [Y_0, ..., Y_4] = [f, f', C f'', theta, (C/Pr) theta']   (indices 0-4)
    #
    # isothermal wall: theta(0) = theta_wall (known), heat flux Y_4(0) = shooting variable
    # adiabatic wall:  heat flux Y_4(0) = 0 (known),  theta(0)  = shooting variable
    if problem.wall_bc == "isothermal":
        theta_wall_val = problem.theta_wall

        def bc_func(ya: NDArray[np.float64], yb: NDArray[np.float64]) -> NDArray[np.float64]:
            return np.array(
                [
                    # f(0) = 0
                    ya[0],
                    # f'(0) = 0
                    ya[1],
                    # theta(0) = Tw/Te
                    ya[3] - theta_wall_val,
                    # f'(inf) = 1
                    yb[1] - 1.0,
                    # theta(inf) = 1
                    yb[3] - 1.0,
                ]
            )

        # shooting unknowns are C_w f''(0) and (C_w/Pr) theta'(0) — state indices 2 and 4
        sv_indices = [2, 4]

    else:
        # adiabatic: Y_4(0) = (C_w/Pr) theta'(0) = 0 is the fixed wall BC; theta(0) is unknown
        def bc_func(ya: NDArray[np.float64], yb: NDArray[np.float64]) -> NDArray[np.float64]:
            return np.array(
                [
                    # f(0) = 0
                    ya[0],
                    # f'(0) = 0
                    ya[1],
                    # (C/Pr) theta'(0) = 0  (zero heat flux)
                    ya[4],
                    # f'(inf) = 1
                    yb[1] - 1.0,
                    # theta(inf) = 1
                    yb[3] - 1.0,
                ]
            )

        # shooting unknowns are C_w f''(0) and theta(0) — state indices 2 and 3
        sv_indices = [2, 3]

    # the initial guess in the unknowns of the state: the wall profile of the guessed wall values
    # converted to the state (C_w f''(0), and theta(0) or (C_w/Pr) theta'(0))
    wall_state = to_state(wall_profile)
    initial_unknowns = wall_state[sv_indices]

    # the wall values that correspond to the shooting variables, as profile indices:
    # f''(0), then theta(0) (adiabatic) or theta'(0) (isothermal), the same indices as in the state
    wall_value_indices = list(sv_indices)

    # pack into SolverProblem dataclass (convenience wrapper) for the generic shooting method (defined in shooting.py)
    solver_problem = SolverProblem(
        ode_function=ode_func,
        build_initial_condition=build_initial_condition,
        residual_function=residual,
        n_shooting=2,
        initial_guess=initial_unknowns,
        bc_function=bc_func,
        shooting_var_indices=sv_indices,
        state_to_profile=to_profile,
        profile_to_state=to_state,
        wall_value_indices=wall_value_indices,
    )

    # model profile (Crocco-Busemann temperature on an erf velocity shape), converted to the
    # state, that starts multiple shooting and the bvp solver when no neighbouring solution is available
    solver_problem.profile_guess = lambda eta: to_state(
        build_initial_profile(problem, solver_problem, eta)
    )

    return solver_problem

"""Main solver entry point

Dispatches to the appropriate model solver (Falkner-Skan or Falkner-Skan-Cooke),
runs the shooting method (continuing from a solvable case when the requested one
cannot be solved directly) or the bvp method, and returns the solution.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import dataclasses
import warnings
from typing import TYPE_CHECKING

import numpy as np
from gas_models.transport import get_transport_model

from simbl.solver.bcs import theta_unknown_guess
from simbl.solver.bvp import bvp_method
from simbl.solver.continuation import confirm_branch, continue_to_target
from simbl.solver.falkner_skan.solution import FalknerSkanSolution
from simbl.solver.falkner_skan_cooke.solution import FalknerSkanCookeSolution
from simbl.solver.options import SolverOptions
from simbl.solver.shooting import (
    ShootingResult,
    SolveBudget,
    SolverProblem,
    SolveTimeLimit,
    plausibility_failure,
    profile_result,
    shooting_method,
)

# imports only used in type annotations, not at runtime (improved performance)
# avoids circular imports between solver modules
if TYPE_CHECKING:
    from gas_models.transport import TransportModel

    from simbl.solver.inputs import SimilarityInputs


# --------------------------------------------------
# solve_similarity
# --------------------------------------------------
def solve_similarity(
    problem: SimilarityInputs,
    options: SolverOptions | None = None,
    *,
    visc_model: TransportModel | None = None,
    initial_fpp: float | None = None,
    initial_theta_wall: float | None = None,
    initial_thetap_wall: float | None = None,
    initial_gp: float | None = None,
    initial_profile: ShootingResult | None = None,
) -> tuple[FalknerSkanSolution | FalknerSkanCookeSolution, ShootingResult]:
    """Solve the compressible similarity boundary layer equations

    This is the main solver entry point. Dispatches to the appropriate
    solver based on the `equations` argument.

    With the default ``solver_method="shooting"`` the solve runs these stages, each only
    when the previous one did not converge:

    1. single shooting from the initial guess (lookup table, or the user's guesses);
    2. multiple shooting from the same guess;
    3. if the user gave guesses: stages 1-2 again from the default guess;
    4. continuation (``options.continuation``): from the adiabatic flat plate, which is
       solved directly, in steps of Mach number, wall temperature and beta to the requested
       case; ``result.continuation`` then lists the legs;
    5. the BVP solver, if ``options.bvp_fallback`` is set.

    For beta < 0 the equations can have a second solution beyond the fold at separation, which
    away from the fold has reverse flow near the wall.
    A solution found directly (stages 1-3, 5, or ``solver_method="bvp"``) is checked by
    continuation in beta between the flat plate and the requested case, and the solution on
    the branch connected to beta = 0 is returned (``stop_reason="other_branch"`` when that
    branch does not reach the requested beta). ``result.branch`` records the check.

    The result reports why the solve stopped (``result.stop_reason``). A result that did not
    converge has NaN profiles.

    The solver integrates the first-order system in flux form (the unknowns C f'', the heat flux
    and, swept, C g', of the reduction-of-order pages), so that only the viscosity mu(T) is needed.
    The result reports the profile [f, f', f'', theta, theta'(, g, g')] in ``result.solution`` and
    the wall values in ``result.shooting_vars``, formed from the fluxes.

    ``problem`` can be omitted and replaced with keyword arguments that are
    forwarded directly to :class:`~simbl.solver.inputs.SimilarityInputs`.
    ``mach`` is accepted as a shorthand for ``mach_edge``.

    Args:
        problem (SimilarityInputs): Physics specification (Mach, temperature, wall BC, etc.).
        options (SolverOptions, optional): Numerical settings. If None, uses defaults. Also carries the `equations` field.
        visc_model (TransportModel, optional): Existing gas-models viscosity model. If omitted, construct the model
            from ``problem.viscosity_model`` and ``problem.viscosity_model_kwargs``.
        initial_fpp (float, optional): Override initial guess for f''(0).
        initial_theta_wall (float, optional): Override initial guess for theta(0) = T_w/T_e. Adiabatic walls only;
            an isothermal wall raises ValueError.
        initial_thetap_wall (float, optional): Override initial guess for theta'(0). Isothermal walls only;
            an adiabatic wall raises ValueError.
        initial_gp (float, optional): Override initial guess for g'(0), the crossflow gradient at the wall (FSC only).
        initial_profile (ShootingResult, optional): Full solution profile from a nearby converged solve (e.g. the previous
            Mach point), as solve_similarity returns it. Multiple shooting starts its node states from it, and
            the BVP fallback starts from it.

    Returns:
        tuple[FalknerSkanSolution | FalknerSkanCookeSolution, ShootingResult]: Solution profiles and shooting method convergence info.

    Raises:
        ValueError: for an initial guess that does not fit the wall type, or mismatched equations and psi_p.

    Examples:
        Quickest form — pass fields directly:

        >>> from simbl import solve_similarity, SimilarityInputs
        >>> solution, info = solve_similarity(SimilarityInputs(mach_edge=6.0, temp_edge=55.0))

        Explicit ``SimilarityInputs`` object:

        >>> from simbl import solve_similarity, SimilarityInputs
        >>> problem = SimilarityInputs(mach_edge=4.0, temp_edge=220.0, wall_bc="adiabatic")
        >>> solution, info = solve_similarity(problem)

        Falkner-Skan-Cooke with an edge-streamline angle psi_p:

        >>> problem = SimilarityInputs(mach_edge=2.0, temp_edge=220.0, psi_p=30.0)
        >>> solution, info = solve_similarity(problem, SolverOptions(equations="falkner_skan_cooke"))
    """
    # set default options if not provided
    if options is None:
        options = SolverOptions()

    equations = options.equations

    # catch mismatched equations/psi_p before doing any work
    if equations == "falkner_skan" and problem.psi_p != 0.0:
        raise ValueError(
            f"psi_p={problem.psi_p} is set but equations='falkner_skan' (2D). "
            "Use equations='falkner_skan_cooke' for swept-wing problems."
        )
    # FSC at psi_p == 0 is allowed: the crossflow equation decouples
    # (lambda sin^2(psi_p) = 0 in the energy equation, g solves an independent
    # linear BVP), and f and theta solve the falkner_skan equations (in the
    # total-enthalpy form with psi_p = 0, for every beta).

    # create viscosity model from configuration when no existing model is supplied
    if visc_model is None:
        visc_model = get_transport_model(
            problem.viscosity_model,
            **(problem.viscosity_model_kwargs or {}),
        )

    # check the temperature guess against the wall type before doing any work
    theta_unknown_guess(problem.wall_bc, initial_theta_wall, initial_thetap_wall)

    # model-specific builder and solution class
    if equations == "falkner_skan":
        # import model-specific builder functions
        from simbl.solver.falkner_skan.builder import build_solver_problem
        from simbl.solver.falkner_skan.solution import build_solution

    elif equations == "falkner_skan_cooke":
        # import model-specific builder functions
        from simbl.solver.falkner_skan_cooke.builder import build_solver_problem
        from simbl.solver.falkner_skan_cooke.solution import build_solution

    else:
        # unknown model => raise error and list valid options
        raise ValueError(
            f"Unknown equations: {equations!r}. Choose 'falkner_skan' or 'falkner_skan_cooke'."
        )

    # collect the user's guesses for the builder (g'(0) only for the swept branch)
    user_guess = {
        "initial_fpp": initial_fpp,
        "initial_theta_wall": initial_theta_wall,
        "initial_thetap_wall": initial_thetap_wall,
    }
    if equations == "falkner_skan_cooke":
        user_guess["initial_gp"] = initial_gp
    # stage 3 retries from the default guess only when the user gave one
    has_user_guess = any(value is not None for value in user_guess.values())

    # build the model-specific solver problem dataclass, which includes:
    # - the ODE system
    # - the initial condition builder
    # - the residual function
    # - the number of shooting variables
    # - the initial guess
    #
    # inputs are the SimilarityInputs of the case (the requested one, or a continuation step)
    # visc_model is the transport model instance (e.g. Sutherland) coming from gas_models
    # guess holds the optional overrides for the initial guess
    def build(
        inputs: SimilarityInputs, guess: dict[str, float | None] | None = None
    ) -> SolverProblem:
        """SolverProblem of a case: the ODE system, residual, BCs and initial guess."""

        # default empty dicts for optional arguments
        if guess is None:
            guess = {}

        solver_problem = build_solver_problem(inputs, visc_model, **guess)

        return solver_problem

    # the problem of the requested case with the user's guesses; it also converts between the
    # integrated state and the reported profile
    solver_problem = build(problem, user_guess)

    # the user's profile as the integrated state of the requested case
    if initial_profile is not None:
        initial_state = solver_problem.profile_to_state(initial_profile.solution)
        initial_profile = dataclasses.replace(initial_profile, solution=initial_state)

    # optional wall-clock cap (None by default: no clock is read at all)
    budget = SolveBudget(options.max_solve_time)

    # initialize the attempt log, the iteration count and the result; the bvp fallback starts
    # from the user's profile, else from the last case the continuation solved
    attempts: list[dict] = []
    iterations = 0
    result: ShootingResult | None = None
    best_profile = initial_profile
    # whether the result comes from the continuation (stage 4), which starts at beta = 0
    continued = False

    # dispatch to solver
    #
    # "bvp"              : scipy.integrate.solve_bvp only (robust, slower)
    # "shooting"         : Newton shooting only (default, fast)
    try:
        if options.solver_method == "bvp":
            # BVP solver

            # shooting (without continuation) first; the BVP starts from its profile if it
            # converged and from the Crocco-Busemann model profile otherwise
            shot = shooting_method(
                solver_problem, options, budget=budget, initial_profile=initial_profile
            )
            attempts += shot.attempts or []
            iterations += shot.iterations
            start = shot if shot.converged else initial_profile

            # run bvp solver
            result = _run_bvp(solver_problem, options, start, problem, budget)
            attempts.append({"stage": "bvp", "stop_reason": result.stop_reason, "iterations": 0})

        else:
            # shooting solver (default)

            # 1-2: single, then multiple shooting from the initial guess
            result = shooting_method(
                solver_problem, options, budget=budget, initial_profile=initial_profile
            )
            attempts += result.attempts or []
            iterations += result.iterations

            # 3: the user's guesses failed: try the default guess
            if not result.converged and has_user_guess:
                result = shooting_method(
                    build(problem), options, budget=budget, initial_profile=initial_profile
                )
                for attempt in result.attempts or []:
                    attempts.append(dict(attempt, guess="default"))
                iterations += result.iterations

            # 4: continuation from a case that converges directly
            if not result.converged and options.continuation:
                result, last_converged = continue_to_target(problem, options, build, budget)
                attempts.append(
                    {
                        "stage": "continuation",
                        "stop_reason": result.stop_reason,
                        "iterations": result.iterations,
                    }
                )
                iterations += result.iterations
                continued = result.converged
                # the last case the continuation solved is the best start for the bvp
                if best_profile is None:
                    best_profile = last_converged

            # 5: BVP fallback, after a deterministic failure of the shooting stages
            if not result.converged and options.bvp_fallback:
                continuation = result.continuation
                result = _run_bvp(build(problem), options, best_profile, problem, budget)
                result.continuation = continuation
                attempts.append(
                    {"stage": "bvp", "stop_reason": result.stop_reason, "iterations": 0}
                )

        # beta < 0: return the solution on the branch connected to beta = 0. The continuation
        # starts at beta = 0 and follows that branch; a direct solution is checked by
        # continuation in beta
        if result.converged and problem.beta < 0.0:
            if continued:
                result.branch = {"check": "continuation", "connected": True}
            else:
                result, check_iterations = confirm_branch(problem, options, build, budget, result)
                attempts.append(
                    {
                        "stage": "branch_check",
                        "stop_reason": result.stop_reason,
                        "iterations": check_iterations,
                    }
                )
                iterations += check_iterations

    except SolveTimeLimit:
        # the optional cap was hit: report it, never as converged
        placeholder = solver_problem
        n_state = placeholder.build_initial_condition(placeholder.initial_guess).shape[0]
        eta = np.linspace(0.0, options.eta_max, options.n_points)
        if options.solver_method == "shooting":
            method = "shooting"
        else:
            method = "bvp"
        result = ShootingResult(
            converged=False,
            timed_out=True,
            iterations=iterations,
            eta=eta,
            solution=np.full((n_state, len(eta)), np.nan),
            shooting_vars=placeholder.initial_guess.copy(),
            residual=np.full(placeholder.n_shooting, np.nan),
            method=method,
            stop_reason="time_limit",
        )
        attempts.append({"stage": "time_limit", "stop_reason": "time_limit", "iterations": 0})
        warnings.warn(
            f"solve stopped by max_solve_time = {options.max_solve_time} s before it converged "
            "(converged=False, stop_reason='time_limit'); max_solve_time is a cap against runaway "
            "solves, not a convergence setting",
            stacklevel=2,
        )

    # report the iterations and attempts of all stages
    result.iterations = iterations
    result.attempts = attempts

    # report the profile and the wall values, formed from the fluxes of the integrated state
    result = profile_result(result, solver_problem)

    # warn about a result that did not converge
    if not result.converged:
        if result.stop_reason == "implausible" and np.all(np.isfinite(result.solution[:, -1])):
            message = plausibility_failure(result.solution[:, -1], options)
            if message is not None:
                warnings.warn(message, stacklevel=2)
        if result.stop_reason != "time_limit":
            warnings.warn(
                f"no converged solution (stop_reason={result.stop_reason!r}); the profiles are NaN",
                stacklevel=2,
            )
        # never return the last iterate as if it were a solution
        result.solution = np.full_like(result.solution, np.nan)

    # build model-specific solution dataclass
    return build_solution(result), result


def _run_bvp(
    solver_problem: SolverProblem,
    options: SolverOptions,
    start: ShootingResult | None,
    problem: SimilarityInputs,
    budget: SolveBudget,
) -> ShootingResult:
    """BVP collocation from a converged profile if there is one, else from the model profile.

    Args:
        solver_problem (SolverProblem): Problem of the requested case.
        options (SolverOptions): Numerical settings.
        start (ShootingResult or None): Profile to start from; ignored unless it is finite.
        problem (SimilarityInputs): The requested case (for the model profile).
        budget (SolveBudget): Optional wall-clock cap of the solve.

    Returns:
        ShootingResult: Result of the BVP solver.
    """
    if start is not None and not np.all(np.isfinite(start.solution)):
        start = None
    result = bvp_method(
        solver_problem, options, initial_profile=start, problem=problem, budget=budget
    )
    return result

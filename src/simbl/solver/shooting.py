"""Newton shooting methods

Solves the two-point boundary value problem of the similarity equations by shooting:
single shooting with a Newton iteration on the wall unknowns, and, when that fails,
multiple shooting with a damped Newton iteration. Model-agnostic -- operates only
through the SolverProblem abstraction.

The work is bounded deterministically: every integration stops after a fixed number
of right-hand-side evaluations or as soon as the state leaves a plausible range, and
every Newton iteration counts against ``max_iterations``. Whether a solve converges
therefore depends only on the options, never on the wall clock. ``max_solve_time``
is an optional safety cap on top of that.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import dataclasses
import math
import time
from collections.abc import Callable
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp

from simbl.solver.options import SolverOptions

# imports only used in type annotations, not at runtime
# (OptimizeResult is the base class of the result solve_ivp returns)
if TYPE_CHECKING:
    from scipy.optimize import OptimizeResult

# --------------------------------------------------
# deterministic work bounds of a single integration
# --------------------------------------------------

# an integration is abandoned after this many right-hand-side evaluations; a well-posed
# trial needs a few hundred, a trajectory that blows up can need millions
MAX_RHS_EVALUATIONS = 5_000
# an integration is abandoned as soon as any state component exceeds this magnitude
# (f grows like eta, every other component is of order one on a physical trajectory)
STATE_BOUND = 1.0e6
# length of the segments of multiple shooting, in eta (0.5 needs fewer continuation steps
# than 1.0 for hot layers, e.g. M_e = 10, beta = 1: 17 against 67 steps)
SEGMENT_LENGTH = 0.5
# multiple shooting integrates each segment this much more tightly than the Newton tolerance
INTEGRATION_TOLERANCE_FACTOR = 1.0e-2
# smallest damping factor of the multiple-shooting line search
MIN_DAMPING = 1.0 / 1024.0


# --------------------------------------------------
# exceptions of the bounded solve
# --------------------------------------------------
class SolveTimeLimit(Exception):
    """Raised when the optional wall-clock cap ``max_solve_time`` is exceeded."""


class _IntegrationAbandoned(Exception):
    """Raised from the right-hand side when a trial integration is abandoned."""


# --------------------------------------------------
# optional wall-clock cap
# --------------------------------------------------
class SolveBudget:
    """Optional wall-clock cap shared by all stages of one solve.

    The clock is read only when a cap is set, so a solve without a cap does
    not depend on the clock in any way.

    Args:
        max_solve_time (float or None): Cap in seconds, or None for no cap.
    """

    def __init__(self, max_solve_time: float | None) -> None:
        self.deadline = None if max_solve_time is None else time.monotonic() + max_solve_time

    def check(self) -> None:
        """Raise SolveTimeLimit when the cap is set and exceeded."""
        if self.deadline is not None and time.monotonic() > self.deadline:
            raise SolveTimeLimit


# --------------------------------------------------
# SolverProblem dataclass
# --------------------------------------------------
@dataclass
class SolverProblem:
    """Internal interface: model-specific code -> generic shooter

    Built by each model's build_solver_problem() function.
    The generic shooting method operates exclusively through
    this abstraction, with no direct imports from model packages.

    The state y is the one the model integrates: the first-order system in flux form,
    Y_0 ... Y_4 (planar) or Y_0 ... Y_6 (swept), of the reduction-of-order pages. The profile
    is the same solution in the variables simbl reports, [f, f', f'', theta, theta'] (planar)
    or [f, f', f'', theta, theta', g, g'] (swept); state_to_profile and profile_to_state
    convert between the two.

    Attributes:
        ode_function (Callable): ODE right-hand side with signature f(eta, y) -> dy.
        build_initial_condition (Callable[[NDArray], NDArray]): Maps shooting variables to initial condition vector y(0).
        residual_function (Callable[[NDArray], NDArray]): Maps edge state y(eta_max) to residual vector.
        n_shooting (int): Number of shooting variables.
        initial_guess (NDArray[np.float64]): Starting values for the shooting variables.
        state_to_profile (Callable[[NDArray], NDArray]): Maps a state, shape (n_state,) or
            (n_state, n_points), to the profile of the same shape.
        profile_to_state (Callable[[NDArray], NDArray]): The inverse of state_to_profile.
        wall_value_indices (list[int]): Indices into the profile of the wall values that correspond
            to the shooting variables, in shooting order (f''(0), then g'(0), then theta(0) or theta'(0)).
        atol_scale (NDArray[np.float64] or None): Factor per state component of the absolute
            integration tolerance; None for 1.
    """

    ode_function: Callable[[float, NDArray[np.float64]], NDArray[np.float64]]
    build_initial_condition: Callable[[NDArray[np.float64]], NDArray[np.float64]]
    residual_function: Callable[[NDArray[np.float64]], NDArray[np.float64]]
    n_shooting: int
    initial_guess: NDArray[np.float64]
    # boundary condition function for solve_bvp: bc(ya, yb) -> residual vector
    # encodes wall BCs in ya and edge BCs in yb; set by the model builder
    bc_function: (
        Callable[[NDArray[np.float64], NDArray[np.float64]], NDArray[np.float64]] | None
    ) = None
    # indices into the state vector y that correspond to the shooting variables
    # (the unknowns the shooting method optimises at the wall)
    # used by bvp_method to extract equivalent wall values from the BVP solution
    shooting_var_indices: list[int] | None = None
    # model state y(eta) (Crocco-Busemann temperature on a velocity shape), used to start
    # multiple shooting and the bvp solver when no neighbouring solution is available
    profile_guess: Callable[[NDArray[np.float64]], NDArray[np.float64]] | None = None
    # conversions between the integrated state (fluxes) and the reported profile (gradients);
    # set by the model builder
    state_to_profile: Callable[[NDArray[np.float64]], NDArray[np.float64]] | None = None
    profile_to_state: Callable[[NDArray[np.float64]], NDArray[np.float64]] | None = None
    # profile indices of the wall values that correspond to the shooting variables
    wall_value_indices: list[int] | None = None
    # factor per state component of the absolute integration tolerance (None: 1 for every component);
    # the swept builder sets 1/(1 + lambda) for S and its flux, which are (1 + lambda) times smaller
    # than the theta and heat flux they carry, so that `tolerance` bounds the same error as in theta
    atol_scale: NDArray[np.float64] | None = None


# --------------------------------------------------
# ShootingResult dataclass
# --------------------------------------------------
@dataclass
class ShootingResult:
    """Result from shooting method"""

    converged: bool
    """Indicates whether the solution converged within the specified tolerance and iteration limit"""
    timed_out: bool
    """True when the solve stopped because the optional max_solve_time cap was exceeded"""
    iterations: int
    """Newton iterations of the whole solve: all attempts and continuation steps together"""
    eta: NDArray[np.float64]
    """Similarity coordinate array corresponding to the solution"""
    solution: NDArray[np.float64]
    """Solution array at each eta point, shape (n_variables, n_eta); NaN when not converged.
    In the result of solve_similarity the rows are the profile [f, f', f'', theta, theta'] (FS) or
    [f, f', f'', theta, theta', g, g'] (FSC); inside the solver they are the integrated state
    (SolverProblem.state_to_profile converts)"""
    shooting_vars: NDArray[np.float64]
    """Shooting variable values at the wall. In the result of solve_similarity: f''(0), then (FSC only) g'(0),
    then theta(0) (adiabatic) or theta'(0) (isothermal); inside the solver: the unknown wall values of the
    integrated state (the fluxes C f'', C g' and the heat flux, or theta(0) or S(0))"""
    residual: NDArray[np.float64]
    """Final residual vector at the edge (should be close to zero if converged)"""
    method: str
    """Numerical method that produced this result: "shooting", "multiple_shooting" or "bvp"."""
    history: list[dict] | None = None
    """Per-iteration convergence history when options.store_history=True.
    Each entry: {"iteration": int, "shooting_vars": NDArray, "residual_norm": float}.
    None when store_history=False (default)."""
    stop_reason: str = ""
    """Why the solve stopped: "converged", or the reason it did not converge:
    "max_iterations" (Newton iteration limit), "diverged" (the trajectory of the current guess blows up
    and cannot be integrated), "no_descent" (the damped Newton step could not reduce the residual),
    "implausible" (converged to a profile that fails the far-field plausibility checks),
    "continuation_failed" (continuation could not reach the requested case),
    "continuation_steps" (continuation step limit), "bvp_failed" (BVP solver), "time_limit"
    (the optional max_solve_time cap), "other_branch" (for beta < 0: the solution found directly
    is not on the branch connected to beta = 0, and that branch does not reach the requested beta)."""
    continuation: list[dict] | None = None
    """None when the requested case was solved directly. Otherwise the continuation path, one
    entry per leg: {"parameter": "mach_edge" | "theta_wall" | "beta", "start": float, "end": float,
    "steps": int, "reached": float}, in the order the legs were run, from a case solved directly to the requested case."""
    attempts: list[dict] | None = None
    """Every attempt of the solve in order: {"stage": ..., "stop_reason": ..., "iterations": ...}."""
    branch: dict | None = None
    """None for beta >= 0. For beta < 0, how the solution was placed on the branch connected to beta = 0:
    {"check": "continuation", "connected": True} when the continuation reached it from beta = 0, else the record of the
    check by continuation in beta of a direct solution (simbl.solver.continuation.confirm_branch):
    {"check": "beta_continuation", "connected", "confirmed_by", "direct_shooting_vars", "forward",
    "forward_difference", "backward", "backward_difference"}."""

    # special method (dunder): controls how the object is printed / repr'd
    def __repr__(self) -> str:

        # format shooting variables and residual as compact inline lists
        svars = ", ".join(f"{v:.6g}" for v in self.shooting_vars)
        resid = ", ".join(f"{v:.3e}" for v in self.residual)
        # branch check of beta < 0: whether the solution lies on the branch connected to beta = 0
        branch_text = "-"
        if self.branch is not None:
            branch_text = f"connected={self.branch['connected']} ({self.branch['check']})"
        # build a readable multi-line block
        lines = [
            "ShootingResult",
            f"  converged   : {self.converged}",
            f"  stop_reason : {self.stop_reason}",
            f"  timed_out   : {self.timed_out}",
            f"  iterations  : {self.iterations}",
            f"  method      : {self.method}",
            f"  continued   : {self.continuation is not None}",
            f"  branch      : {branch_text}",
            f"  eta range   : [{self.eta[0]:.4g}, {self.eta[-1]:.4g}]  ({len(self.eta)} points)",
            f"  solution    : shape {self.solution.shape}",
            f"  shoot vars  : [{svars}]",
            f"  residual    : [{resid}]",
        ]
        return "\n".join(lines)


# --------------------------------------------------
# bounded integration of one interval
# --------------------------------------------------
def _integrate(
    solver_problem: SolverProblem,
    y0: NDArray[np.float64],
    eta_start: float,
    eta_end: float,
    t_eval: NDArray[np.float64] | None,
    *,
    method: str,
    rtol: float,
    atol: float,
    bdf_max_step: float,
    budget: SolveBudget,
) -> OptimizeResult | None:
    """Integrate the ODE over [eta_start, eta_end]; return the solve_ivp result or None.

    The integration is abandoned (None) when the right-hand side has been evaluated
    MAX_RHS_EVALUATIONS times, when the state leaves |y| <= STATE_BOUND or is not finite,
    or when both the requested method and the BDF fallback fail. SolveTimeLimit propagates.

    Args:
        solver_problem (SolverProblem): Problem whose ode_function is integrated.
        y0 (NDArray[np.float64]): State at eta_start.
        eta_start (float): Start of the interval.
        eta_end (float): End of the interval.
        t_eval (NDArray[np.float64] or None): Output points, or None for the solver's own steps.
        method (str): solve_ivp method of the first attempt.
        rtol (float): Relative tolerance.
        atol (float): Absolute tolerance, multiplied per component by solver_problem.atol_scale when set.
        bdf_max_step (float): Largest step of the BDF fallback.
        budget (SolveBudget): Optional wall-clock cap of the solve.

    Returns:
        OptimizeResult or None: The successful solve_ivp result, or None.

    Raises:
        SolveTimeLimit: when the optional cap of ``budget`` is exceeded.
    """
    # a start state that is not finite or out of range cannot be integrated
    start_ok = np.all(np.isfinite(y0)) and np.max(np.abs(y0)) <= STATE_BOUND

    # absolute tolerance per state component: atol, times the model's factor where it sets one
    if solver_problem.atol_scale is None:
        atol_values = atol
    else:
        atol_values = atol * solver_problem.atol_scale

    # count the right-hand-side evaluations of the current attempt
    n_evaluations = 0

    # right-hand side that abandons the integration deterministically
    def rhs(eta_val: float, y: NDArray[np.float64]) -> NDArray[np.float64]:
        nonlocal n_evaluations
        n_evaluations += 1

        # check the work bound and the state range
        if n_evaluations > MAX_RHS_EVALUATIONS:
            raise _IntegrationAbandoned
        if not np.all(np.isfinite(y)) or np.max(np.abs(y)) > STATE_BOUND:
            raise _IntegrationAbandoned

        # check the optional wall-clock cap (reads the clock only when a cap is set)
        budget.check()

        return solver_problem.ode_function(eta_val, y)

    # the solve_ivp result; None when the integration is abandoned or fails
    result = None
    if start_ok:
        # integrate with the requested method
        try:
            sol = solve_ivp(
                rhs,
                (eta_start, eta_end),
                y0,
                method=method,
                t_eval=t_eval,
                rtol=rtol,
                atol=atol_values,
            )
        except (ValueError, OverflowError, ZeroDivisionError, _IntegrationAbandoned):
            sol = None

        if sol is not None and sol.success:
            result = sol
        else:
            # fallback: BDF is an implicit method, more stable for stiff ODEs
            n_evaluations = 0
            try:
                sol = solve_ivp(
                    rhs,
                    (eta_start, eta_end),
                    y0,
                    method="BDF",
                    t_eval=t_eval,
                    rtol=rtol,
                    atol=atol_values,
                    max_step=bdf_max_step,
                )
            except (ValueError, OverflowError, ZeroDivisionError, _IntegrationAbandoned):
                sol = None
            if sol is not None and sol.success:
                result = sol

    return result


# --------------------------------------------------
# far-field plausibility checks
# --------------------------------------------------
def plausibility_failure(y_edge: NDArray[np.float64], options: SolverOptions) -> str | None:
    """Return a message when the edge profile fails a plausibility check, else None.

    A genuine asymptotic solution has f'', theta' and (swept) g' -> 0 at the far field.
    A large value means Newton converged to a spurious oscillatory branch that meets the
    far-field condition at one point by coincidence, or that eta_max is too small.

    Args:
        y_edge (NDArray[np.float64]): Profile at eta_max, [f, f', f'', theta, theta'(, g, g')]
            (SolverProblem.state_to_profile of the edge state).
        options (SolverOptions): Holds the thresholds (None disables a check).

    Returns:
        str or None: Message of the first failed check, or None when all pass.
    """
    # checks as (profile index, name, threshold): f'' and theta', and g' for the swept profile
    checks = [(2, "f''", options.fpp_edge_threshold), (4, "theta'", options.thetap_edge_threshold)]
    if len(y_edge) > 6:
        checks.append((6, "g'", options.gp_edge_threshold))

    # search the first failed check
    message = None
    for index, name, threshold in checks:
        if threshold is not None and abs(y_edge[index]) >= threshold:
            message = (
                f"Possible spurious solution: {name}(eta_max) = {float(y_edge[index]):.4f} "
                f"exceeds threshold {threshold}. Newton may have converged to a non-physical "
                "branch, or eta_max is too small."
            )
            break

    return message


# --------------------------------------------------
# Newton shooting: single shooting, then multiple shooting
# --------------------------------------------------
def shooting_method(
    solver_problem: SolverProblem,
    options: SolverOptions,
    *,
    budget: SolveBudget | None = None,
    initial_profile: ShootingResult | None = None,
    single: bool = True,
    multiple: bool = True,
) -> ShootingResult:
    """Solve the BVP by shooting: single shooting first, then multiple shooting

    Single shooting is a Newton iteration on the wall unknowns. It fails when the trial
    trajectories blow up or when the edge residual is so sensitive to the wall unknowns
    that it cannot be brought below the tolerance (the sensitivity grows with eta_max and
    is largest for hot layers with beta > 0). Multiple shooting
    then splits [0, eta_max] into segments of length SEGMENT_LENGTH, takes the state at
    every interior node as an additional unknown, and solves the wall unknowns, the node
    states and the continuity conditions with a damped Newton iteration.

    Args:
        solver_problem (SolverProblem): Model-specific problem definition.
        options (SolverOptions): Numerical settings.
        budget (SolveBudget, optional): Optional wall-clock cap shared with other stages.
        initial_profile (ShootingResult, optional): Converged profile of a neighbouring case;
            multiple shooting starts its node states from it. Without it, the model profile
            (solver_problem.profile_guess) is used.
        single (bool): Run single shooting.
        multiple (bool): Run multiple shooting when single shooting did not converge.

    Returns:
        ShootingResult: The converged result, or the last attempt with converged=False.
            ``attempts`` lists the stages that ran. ``solution`` holds the last iterate.

    Raises:
        SolveTimeLimit: when the optional cap of ``budget`` is exceeded.
    """
    if budget is None:
        budget = SolveBudget(options.max_solve_time)

    # initialize the attempt log, the result and the iteration count
    attempts: list[dict] = []
    result = None
    total_iterations = 0

    # single shooting from the initial guess
    if single:
        result = _single_shooting(solver_problem, options, budget)
        total_iterations += result.iterations
        attempts.append(
            {
                "stage": "single_shooting",
                "stop_reason": result.stop_reason,
                "iterations": result.iterations,
            }
        )

    # multiple shooting when single shooting did not run or did not converge
    if multiple and (result is None or not result.converged):
        result_ms = _multiple_shooting(solver_problem, options, budget, initial_profile)
        total_iterations += result_ms.iterations
        attempts.append(
            {
                "stage": "multiple_shooting",
                "stop_reason": result_ms.stop_reason,
                "iterations": result_ms.iterations,
            }
        )
        result = result_ms

    # report the Newton iterations and the attempts of both stages
    result.iterations = total_iterations
    result.attempts = attempts

    return result


# --------------------------------------------------
# single shooting with a Newton iteration on the wall unknowns
# --------------------------------------------------
def _single_shooting(
    solver_problem: SolverProblem,
    options: SolverOptions,
    budget: SolveBudget,
) -> ShootingResult:
    """Single shooting with a finite-difference Newton iteration on the wall unknowns

    Args:
        solver_problem (SolverProblem): Model-specific problem definition with its initial guess.
        options (SolverOptions): Numerical settings.
        budget (SolveBudget): Optional wall-clock cap of the solve.

    Returns:
        ShootingResult: The last iterate, with converged and stop_reason.
    """

    # discretize eta (similarity coordinate) based on specified max and number of points
    eta = np.linspace(0, options.eta_max, options.n_points)

    # perturbation step size for centered finite-difference Jacobian (default 0.005, see options.py)
    epsilon = np.full(solver_problem.n_shooting, options.epsilon)

    # initialize shooting variables
    s = solver_problem.initial_guess.copy()
    n_state = solver_problem.build_initial_condition(s).shape[0]

    def _edge(
        s_guess: NDArray[np.float64], *, edge_only: bool = False
    ) -> tuple[NDArray[np.float64], OptimizeResult | None]:
        """Integrate with trial shooting variables; return (edge state, solve_ivp result or None).

        A failed or abandoned integration returns the edge sentinel 1e30, so that the
        residual is large and finite and the Newton iteration can step away from it.
        """
        y0 = solver_problem.build_initial_condition(s_guess)
        points = np.array([options.eta_max]) if edge_only else eta
        sol = _integrate(
            solver_problem,
            y0,
            0.0,
            options.eta_max,
            points,
            method=options.ode_method,
            rtol=options.tolerance,
            atol=options.tolerance,
            bdf_max_step=options.eta_max / options.bdf_max_step_divisor,
            budget=budget,
        )
        if sol is None:
            y_edge = np.full(n_state, 1.0e30)
        else:
            y_edge = sol.y[:, -1]
            # guard: clamp inf/nan edge values to a large finite value so that the residual
            # function receives valid input and the Newton iteration can detect the large
            # residual and take a corrective step rather than propagating non-finite values
            # through the Jacobian build
            y_edge = np.where(np.isfinite(y_edge), y_edge, np.sign(y_edge + 1) * 1.0e30)

        return y_edge, sol

    # Newton-Raphson iteration loop
    #
    # shooting variables s = the unknown wall values of the state (the fluxes C f'', (C g',)
    # and theta(0) or S(0), or the heat flux) are the unknowns
    # each iteration:
    #   1. integrate the ODE from eta=0 to eta=eta_max using current s
    #   2. evaluate the residual F(s) = y(eta_max) - target boundary conditions
    #   3. build the Jacobian J = dF/ds via centered finite differences
    #   4. solve J * delta_s = F for the Newton correction
    #   5. update s <- s - delta_s
    # repeat until ||F|| < tolerance

    # initialize convergence flag
    converged = False
    # initialize iteration counter
    iteration = 0
    # initialize residual vector
    F = np.zeros(solver_problem.n_shooting)
    # convergence history: populated only when options.store_history=True
    history: list[dict] | None = [] if options.store_history else None

    stop_reason = "max_iterations"
    for iteration in range(1, options.max_iterations + 1):  # noqa: B007
        # integrate ODE with current shooting variables
        y_edge, sol = _edge(s)

        # the trajectory of the current guess cannot be integrated (it blows up): the
        # finite-difference Jacobian of the sentinel edge values is zero, so the iteration
        # cannot move; stop instead of repeating it
        if sol is None:
            stop_reason = "diverged"
            break

        # compute residual vector F(s) = y(eta_max) - target boundary conditions (set in builder.py of the respective model)
        F = solver_problem.residual_function(y_edge)

        # record convergence history if requested
        if history is not None:
            history.append(
                {
                    "iteration": iteration,
                    "shooting_vars": s.copy(),
                    "residual_norm": float(np.linalg.norm(F)),
                }
            )

        # check convergence (tolerance defaults to 1e-8 if it is not user defined, see options.py)
        if np.all(np.abs(F) < options.tolerance):
            converged = True
            break

        # build Jacobian via centered finite differences:
        #   J[:, j] = (F(s + eps_j * e_j) - F(s - eps_j * e_j)) / (2 * eps_j)
        # each column j requires two perturbed integrations (forward and backward)

        # initialize Jacobian matrix
        J = np.zeros((solver_problem.n_shooting, solver_problem.n_shooting))

        # loop over each shooting variable to compute finite difference columns
        for j in range(solver_problem.n_shooting):
            # true copy of shooting variables for forward and backward perturbations (avoid in-place modification issues)
            s_fwd = s.copy()
            s_bwd = s.copy()

            # perturb the j-th shooting variable forward and backward by epsilon[j]
            s_fwd[j] += epsilon[j]
            s_bwd[j] -= epsilon[j]

            # integrate with forward and backward perturbed shooting variables, only storing edge values for residual evaluation
            # edge_only=True speeds up integration by skipping interpolation of the full solution array on the whole eta grid
            y_edge_fwd, _ = _edge(s_fwd, edge_only=True)
            y_edge_bwd, _ = _edge(s_bwd, edge_only=True)

            # compute residuals for forward and backward perturbations
            F_fwd = solver_problem.residual_function(y_edge_fwd)
            F_bwd = solver_problem.residual_function(y_edge_bwd)

            # compute the j-th column of the Jacobian using centered finite difference
            J[:, j] = (F_fwd - F_bwd) / (2.0 * epsilon[j])

        # newton-raphson update
        try:
            # solve for the update to shooting variables: J * delta_s = F => delta_s = J^{-1} * F
            delta_s = np.linalg.solve(J, F)

            # proposed next shooting variables
            s_next = s - delta_s

            # guard: if the Newton step produced non-finite shooting variables
            # (can happen when the Jacobian is ill-conditioned and F contains
            # inf/nan from ODE overflow during perturbation integrations),
            # reject the step and reduce epsilon instead of propagating inf
            if not np.all(np.isfinite(s_next)):
                epsilon *= options.relaxation_factor
                continue

            # update shooting variables for the next iteration
            s = s_next

        except np.linalg.LinAlgError:
            # singular Jacobian => cannot solve for update => reduce epsilon and try again
            # a smaller epsilon can resolve near-singular columns caused by
            # perturbations that overshoot into a flat region of the residual
            epsilon *= options.relaxation_factor
            continue

    # final integration with the last shooting variables
    _, sol = _edge(s)
    solution = sol.y if sol is not None else np.full((n_state, len(eta)), np.nan)

    # post-convergence physical plausibility check
    #
    # a genuine asymptotic solution has f''(eta_max) -> 0 as the velocity
    # profile flattens to the freestream value.  a large f''(eta_max) means
    # Newton converged to a spurious oscillatory branch that satisfies the
    # far-field BC at one point by coincidence, not by asymptotic decay
    # (plausibility_failure checks f'', theta' and, swept, g')
    if converged:
        stop_reason = "converged"
        if sol is None:
            converged = False
            stop_reason = "implausible"
        elif (
            plausibility_failure(solver_problem.state_to_profile(solution[:, -1]), options)
            is not None
        ):
            converged = False
            stop_reason = "implausible"

    # package results into ShootingResult dataclass for convenient access by caller
    return ShootingResult(
        converged=converged,
        timed_out=False,
        iterations=iteration,
        eta=eta,
        solution=solution,
        shooting_vars=s.copy(),
        residual=F,
        method="shooting",
        history=history,
        stop_reason=stop_reason,
    )


# --------------------------------------------------
# multiple shooting with a damped Newton iteration
# --------------------------------------------------
def _multiple_shooting(
    solver_problem: SolverProblem,
    options: SolverOptions,
    budget: SolveBudget,
    initial_profile: ShootingResult | None,
) -> ShootingResult:
    """Multiple shooting: wall unknowns, node states and continuity solved together

    Args:
        solver_problem (SolverProblem): Model-specific problem definition with its initial guess.
        options (SolverOptions): Numerical settings.
        budget (SolveBudget): Optional wall-clock cap of the solve.
        initial_profile (ShootingResult or None): Converged neighbouring profile that starts
            the node states; without it, the model profile or a single trajectory of the guess.

    Returns:
        ShootingResult: The last iterate, with converged and stop_reason.
    """

    # output grid, sizes and the initial guess of the shooting variables
    eta = np.linspace(0, options.eta_max, options.n_points)
    n_s = solver_problem.n_shooting
    s0 = solver_problem.initial_guess.copy()
    n_state = solver_problem.build_initial_condition(s0).shape[0]

    # nodes 0 = eta_0 < eta_1 < ... < eta_K = eta_max
    n_seg = max(1, math.ceil(options.eta_max / SEGMENT_LENGTH - 1e-9))
    nodes = np.linspace(0.0, options.eta_max, n_seg + 1)

    # node states: from the neighbouring solution, else from the model profile
    if initial_profile is not None and np.all(np.isfinite(initial_profile.solution)):
        # interpolate each state component at the nodes, constant beyond the end of the profile
        node_rows = []
        for i in range(n_state):
            component = initial_profile.solution[i]
            node_rows.append(np.interp(nodes, initial_profile.eta, component, right=component[-1]))
        y_nodes = np.vstack(node_rows)
        # f grows linearly beyond the end of a shorter neighbouring profile
        if initial_profile.eta[-1] < options.eta_max:
            beyond = nodes > initial_profile.eta[-1]
            y_nodes[0, beyond] = initial_profile.solution[0, -1] + (
                nodes[beyond] - initial_profile.eta[-1]
            )
    elif solver_problem.profile_guess is not None:
        y_nodes = solver_problem.profile_guess(nodes)
    else:
        y_nodes = None

    # segment integrations: tighter than the Newton tolerance, short BDF steps
    rtol = options.tolerance * INTEGRATION_TOLERANCE_FACTOR
    bdf_max_step = SEGMENT_LENGTH / 10.0

    def segment_end(k: int, start: NDArray[np.float64]) -> NDArray[np.float64] | None:
        """State at the end of segment k from its start state, or None if it cannot be integrated."""
        sol = _integrate(
            solver_problem,
            start,
            nodes[k],
            nodes[k + 1],
            None,
            method=options.ode_method,
            rtol=rtol,
            atol=rtol,
            bdf_max_step=bdf_max_step,
            budget=budget,
        )
        end_state = None
        if sol is not None:
            end_state = sol.y[:, -1]
        return end_state

    def starts(z: NDArray[np.float64]) -> list[NDArray[np.float64]]:
        """Start states of all segments from the unknowns z = [s, Y(eta_1), ..., Y(eta_{K-1})]."""
        # segment 0 starts from the wall state of the shooting variables
        out = [solver_problem.build_initial_condition(z[:n_s])]
        # segment k >= 1 starts from the node state Y(eta_k), stored after s and Y(eta_1) .. Y(eta_{k-1})
        for k in range(1, n_seg):
            slice_start = n_s + (k - 1) * n_state
            slice_end = n_s + k * n_state
            out.append(z[slice_start:slice_end])
        return out

    def residual(z: NDArray[np.float64]) -> NDArray[np.float64] | None:
        """Continuity residuals of segments 0..K-2, then the edge residual of segment K-1."""
        # integrate every segment from its start; stop at the first that cannot be integrated
        segment_starts = starts(z)
        ends = []
        failed_segment = None
        for k in range(n_seg):
            end = segment_end(k, segment_starts[k])
            if end is None:
                failed_segment = k
                break
            ends.append(end)

        # no residual when a segment cannot be integrated
        residual_vector = None
        if failed_segment is None:
            parts = [ends[k] - segment_starts[k + 1] for k in range(n_seg - 1)]
            parts.append(solver_problem.residual_function(ends[-1]))
            residual_vector = np.concatenate(parts)
        return residual_vector

    # unknowns z = [s, Y(eta_1), ..., Y(eta_{K-1})]
    if y_nodes is None:
        # no profile available: start the nodes from a single trajectory of the guess
        first = _integrate(
            solver_problem,
            solver_problem.build_initial_condition(s0),
            0.0,
            options.eta_max,
            nodes,
            method=options.ode_method,
            rtol=rtol,
            atol=rtol,
            bdf_max_step=bdf_max_step,
            budget=budget,
        )
        if first is not None:
            y_nodes = first.y

    # convergence history: populated only when options.store_history=True
    history: list[dict] | None = [] if options.store_history else None

    # residual at the start; None when the nodes have no start or a segment cannot be integrated
    R = None
    if y_nodes is not None:
        z = np.concatenate([s0] + [y_nodes[:, k] for k in range(1, n_seg)])
        R = residual(z)

    if R is None:
        # multiple shooting cannot start
        result = _failed_ms(eta, n_state, s0, n_s, "no_descent", 0)
    else:
        # initialize convergence flag, stop reason and iteration counter
        converged = False
        stop_reason = "max_iterations"
        iteration = 0
        for iteration in range(1, options.max_iterations + 1):  # noqa: B007
            # record convergence history if requested
            if history is not None:
                history.append(
                    {
                        "iteration": iteration,
                        "shooting_vars": z[:n_s].copy(),
                        "residual_norm": float(np.linalg.norm(R)),
                    }
                )

            # check convergence: every residual (continuity and edge) below the tolerance
            if np.all(np.abs(R) < options.tolerance):
                converged = True
                stop_reason = "converged"
                break

            # Jacobian: block structure. Segment k's end depends only on its own start, so each
            # block is built from perturbations of that start; node k+1 enters with -I.
            size = len(z)
            J = np.zeros((size, size))
            segment_starts = starts(z)
            failed = False
            for k in range(n_seg):
                # rows of segment k: its continuity conditions, or the edge residual for the last one
                if k < n_seg - 1:
                    n_rows = n_state
                else:
                    n_rows = n_s
                row = slice(k * n_state, k * n_state + n_rows)
                # columns of segment k's start: the shooting variables, or the node state Y(eta_k)
                if k == 0:
                    cols = range(0, n_s)
                else:
                    cols = range(n_s + (k - 1) * n_state, n_s + k * n_state)
                # centered finite differences of the segment end with respect to its start
                for j in cols:
                    h = 1.0e-6 * max(1.0, abs(z[j]))
                    zp = z.copy()
                    zm = z.copy()
                    zp[j] += h
                    zm[j] -= h
                    # perturbed start of segment k: the wall state, or the node state Y(eta_k)
                    if k == 0:
                        start_p = solver_problem.build_initial_condition(zp[:n_s])
                        start_m = solver_problem.build_initial_condition(zm[:n_s])
                    else:
                        start_p = zp[cols.start : cols.stop]
                        start_m = zm[cols.start : cols.stop]
                    # integrate the perturbed segment; stop when it cannot be integrated
                    end_p = segment_end(k, start_p)
                    end_m = segment_end(k, start_m)
                    if end_p is None or end_m is None:
                        failed = True
                        break
                    # continuity rows differentiate the end state, the last rows the edge residual
                    if k < n_seg - 1:
                        J[row, j] = (end_p - end_m) / (2.0 * h)
                    else:
                        residual_p = solver_problem.residual_function(end_p)
                        residual_m = solver_problem.residual_function(end_m)
                        J[row, j] = (residual_p - residual_m) / (2.0 * h)
                if failed:
                    break
                # continuity Y(end of k) - Y_k+1: the next node enters with -I
                if k < n_seg - 1:
                    next_node_col = n_s + k * n_state
                    J[row, next_node_col : next_node_col + n_state] -= np.eye(n_state)
            if failed:
                stop_reason = "no_descent"
                break

            # Newton step from J dz = R; least squares when J is singular
            try:
                dz = np.linalg.solve(J, R)
            except np.linalg.LinAlgError:
                dz = np.linalg.lstsq(J, R, rcond=None)[0]

            # reject a non-finite step
            if not np.all(np.isfinite(dz)):
                stop_reason = "no_descent"
                break

            # damped Newton: halve the step until the residual norm decreases
            norm = np.linalg.norm(R)
            damping = 1.0
            accepted = False
            while damping >= MIN_DAMPING:
                z_try = z - damping * dz
                R_try = residual(z_try)
                if R_try is not None and np.linalg.norm(R_try) < (1.0 - 1.0e-4 * damping) * norm:
                    accepted = True
                    break
                damping /= 2.0
            if not accepted:
                stop_reason = "no_descent"
                break

            # update the unknowns and their residual for the next iteration
            z = z_try
            R = R_try

        # extract the shooting variables and the edge residual of the last iterate
        s = z[:n_s].copy()
        edge_residual = R[-n_s:].copy()

        # assemble the profile on the output grid, segment by segment, from the node states
        solution = np.full((n_state, len(eta)), np.nan)
        segment_starts = starts(z)
        for k in range(n_seg):
            last = k == n_seg - 1
            # output points of segment k: [eta_k, eta_k+1), the last segment including eta_max
            if last:
                below_end = eta <= nodes[k + 1]
            else:
                below_end = eta < nodes[k + 1]
            mask = (eta >= nodes[k]) & below_end
            if not np.any(mask):
                continue
            sol = _integrate(
                solver_problem,
                segment_starts[k],
                nodes[k],
                nodes[k + 1],
                eta[mask],
                method=options.ode_method,
                rtol=rtol,
                atol=rtol,
                bdf_max_step=bdf_max_step,
                budget=budget,
            )
            if sol is None:
                converged = False
                if stop_reason == "converged":
                    stop_reason = "no_descent"
                break
            solution[:, mask] = sol.y

        edge_profile = solver_problem.state_to_profile(solution[:, -1])
        if converged and plausibility_failure(edge_profile, options) is not None:
            converged = False
            stop_reason = "implausible"

        result = ShootingResult(
            converged=converged,
            timed_out=False,
            iterations=iteration,
            eta=eta,
            solution=solution,
            shooting_vars=s,
            residual=edge_residual,
            method="multiple_shooting",
            history=history,
            stop_reason=stop_reason,
        )

    return result


def _failed_ms(
    eta: NDArray[np.float64],
    n_state: int,
    s0: NDArray[np.float64],
    n_s: int,
    reason: str,
    iterations: int,
) -> ShootingResult:
    """Result of a multiple-shooting attempt that could not start.

    Args:
        eta (NDArray[np.float64]): Output grid.
        n_state (int): Size of the state vector.
        s0 (NDArray[np.float64]): Initial guess of the shooting variables.
        n_s (int): Number of shooting variables.
        reason (str): Stop reason.
        iterations (int): Newton iterations done.

    Returns:
        ShootingResult: converged=False, NaN profiles and residual.
    """
    failed = ShootingResult(
        converged=False,
        timed_out=False,
        iterations=iterations,
        eta=eta,
        solution=np.full((n_state, len(eta)), np.nan),
        shooting_vars=s0.copy(),
        residual=np.full(n_s, np.nan),
        method="multiple_shooting",
        stop_reason=reason,
    )

    return failed


# --------------------------------------------------
# result in the reported variables
# --------------------------------------------------
def profile_result(result: ShootingResult, solver_problem: SolverProblem) -> ShootingResult:
    """The result with the solution as the profile and the shooting variables as wall values.

    The solver integrates the state in flux form; simbl reports the profile
    [f, f', f'', theta, theta'(, g, g')] and the wall values f''(0)(, g'(0)), theta(0) or
    theta'(0). The wall values are taken from the wall state of the solution, or, when the
    solution is not finite, from the state the shooting variables give at the wall.

    Args:
        result (ShootingResult): Result whose solution is the integrated state.
        solver_problem (SolverProblem): Problem of the same case (for the conversions).

    Returns:
        ShootingResult: A copy with solution and shooting_vars in the reported variables.
    """
    # wall state: of the solution when it is finite, else built from the shooting variables
    if np.all(np.isfinite(result.solution[:, 0])):
        wall_state = result.solution[:, 0]
    else:
        wall_state = solver_problem.build_initial_condition(result.shooting_vars)

    # wall values in shooting order, from the wall profile
    wall_profile = solver_problem.state_to_profile(wall_state)
    wall_values = wall_profile[solver_problem.wall_value_indices].copy()

    # the whole solution as the profile
    profile = solver_problem.state_to_profile(result.solution)
    reported = dataclasses.replace(result, solution=profile, shooting_vars=wall_values)

    return reported

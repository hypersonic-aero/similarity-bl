"""Continuation from a case that can be solved directly to the requested case

When the shooting method cannot solve the requested case from its initial guess,
the solver starts from the flat plate with an adiabatic wall (beta = 0), which it
solves directly, and walks to the requested case in small steps of one parameter
at a time. Each step starts from the converged solution of the previous one.

Legs, in this order, each only when needed:

1. Mach number: only when the adiabatic flat plate at the requested M_e does not
   converge directly. It then starts at M_e = MACH_START and steps lambda =
   (gamma-1)/2 M_e^2 linearly to its requested value.
2. Wall temperature (isothermal walls): the adiabatic solution is the isothermal
   solution with Theta_w = Theta_aw and Theta'_w = 0, so the wall condition is
   switched there and Theta_w steps linearly from Theta_aw to the requested value.
3. beta: from 0 to the requested value, with the requested wall.

The wall leg comes before the beta leg because a cooled wall moves separation to
more adverse beta: an adverse case with a cold wall can have a solution where the
adiabatic case at the same beta has none.

The step in the leg parameter t in [0, 1] starts at INITIAL_STEP, doubles after
every accepted step (at most to the end of the leg) and is halved after every
rejected one. A leg fails when the step falls below MIN_STEP; the solve fails when
the number of steps (accepted and rejected) reaches max_continuation_steps.

For beta < 0 the equations can have two solutions at the same beta: the attached
one, on the branch that continues to the flat plate (beta = 0), and a solution with a
smaller f''(0), on the branch beyond the fold (separation), which away from the fold
has reverse flow near the wall. Newton finds whichever is closer to its start.
confirm_branch checks a solution found directly by continuation in beta (see there)
and returns the one on the branch connected to beta = 0.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import dataclasses
from collections.abc import Callable
from typing import TYPE_CHECKING

import numpy as np

from simbl.solver.shooting import (
    ShootingResult,
    SolveBudget,
    SolverProblem,
    profile_result,
    shooting_method,
)

# imports only used in type annotations, not at runtime (improved performance)
# avoids circular imports between solver modules
if TYPE_CHECKING:
    from simbl.solver.inputs import SimilarityInputs
    from simbl.solver.options import SolverOptions

# --------------------------------------------------
# continuation settings
# --------------------------------------------------
# Mach number at which the Mach leg starts
MACH_START = 0.5
# first step of a leg, as a fraction of the leg
INITIAL_STEP = 0.25
# a leg fails when its step falls below this fraction of the leg
MIN_STEP = 1.0 / 256.0
# two converged solutions of the same case are the same solution when their shooting variables
# agree to this tolerance, relative to max(|value|, 1); solutions on the two branches near the
# fold differ by about 2 sqrt(beta - beta_sep) in f''(0), far more than the Newton tolerance
BRANCH_TOLERANCE = 1.0e-4


# --------------------------------------------------
# stop of a leg
# --------------------------------------------------
class _ContinuationStop(Exception):
    """A leg could not be completed; carries the stop reason."""

    def __init__(self, reason: str) -> None:
        super().__init__(reason)
        self.reason = reason


# --------------------------------------------------
# continuation from the adiabatic flat plate to the requested case
# --------------------------------------------------
def continue_to_target(
    problem: SimilarityInputs,
    options: SolverOptions,
    build: Callable[[SimilarityInputs], SolverProblem],
    budget: SolveBudget,
) -> tuple[ShootingResult, ShootingResult | None]:
    """Solve ``problem`` by continuation from the adiabatic flat plate

    Args:
        problem (SimilarityInputs): The requested case.
        options (SolverOptions): Numerical settings (max_continuation_steps among them).
        build (Callable): Builds the SolverProblem of an intermediate case with its default guess.
        budget (SolveBudget): Optional wall-clock cap shared with the rest of the solve.

    Returns:
        tuple[ShootingResult, ShootingResult | None]: The requested case, converged, with
            ``continuation`` set to the legs; or the last attempt with converged=False and
            stop_reason "continuation_failed" or "continuation_steps", whose ``continuation``
            records how far each leg got. Second: the last case the continuation solved, if any.
    """
    # the tracker counts the steps and iterations and records the legs
    tracker = _Tracker(options, build, budget)

    # the adiabatic flat plate (beta = 0) at the requested Mach number and edge state
    base = dataclasses.replace(problem, beta=0.0, wall_bc="adiabatic", temp_wall=None)
    try:
        # start: the adiabatic flat plate at the requested Mach number, else at MACH_START
        state = None
        if base != problem:
            state = tracker.solve_start(base)
        if state is None:
            if problem.mach_edge <= MACH_START:
                raise _ContinuationStop("continuation_failed")
            start = dataclasses.replace(base, mach_edge=MACH_START)
            state = tracker.solve_start(start)
            if state is None:
                raise _ContinuationStop("continuation_failed")
            mach2_start = MACH_START**2
            mach2_end = problem.mach_edge**2

            # case at t of the Mach leg: M_e^2, and so lambda, linear in t
            def mach_case_at(t: float) -> SimilarityInputs:
                mach2 = mach2_start + t * (mach2_end - mach2_start)
                mach_edge = float(np.sqrt(mach2))
                case = dataclasses.replace(base, mach_edge=mach_edge)
                return case

            state = tracker.leg("mach_edge", MACH_START, problem.mach_edge, state, mach_case_at)

        # wall temperature: switch to an isothermal wall at Theta_aw, then step Theta_w
        if problem.wall_bc == "isothermal":
            # Theta_aw: theta(0) of the wall profile of the adiabatic solution
            wall_profile = build(base).state_to_profile(state.solution[:, 0])
            theta_aw = float(wall_profile[3])
            temp_edge = problem.temp_edge
            iso = dataclasses.replace(base, wall_bc="isothermal", temp_wall=theta_aw * temp_edge)
            # the same solution: shooting variables [C f''(0), (C g'(0),) heat flux = 0]
            state = _as_isothermal(state, build(iso))
            target = problem.theta_wall

            # case at t of the wall leg: Theta_w linear in t
            def wall_case_at(t: float) -> SimilarityInputs:
                theta_wall = theta_aw + t * (target - theta_aw)
                case = dataclasses.replace(iso, temp_wall=theta_wall * temp_edge)
                return case

            state = tracker.leg("theta_wall", theta_aw, target, state, wall_case_at)

        # beta: from 0 to the requested value with the requested wall
        if problem.beta != 0.0:
            wall_case = dataclasses.replace(problem, beta=0.0)
            beta = problem.beta

            # case at t of the beta leg: beta linear in t
            def beta_case_at(t: float) -> SimilarityInputs:
                case = dataclasses.replace(wall_case, beta=t * beta)
                return case

            state = tracker.leg("beta", 0.0, beta, state, beta_case_at)
    except _ContinuationStop as stop:
        # a leg failed: report the last attempt as not converged, with how far each leg got
        result = tracker.last if tracker.last is not None else tracker.failed_placeholder(problem)
        result.converged = False
        result.stop_reason = stop.reason
        result.continuation = tracker.legs
        result.iterations = tracker.iterations
        last_converged = tracker.converged
    else:
        # every leg reached its end: the last state is the requested case
        state.continuation = tracker.legs
        state.iterations = tracker.iterations
        state.stop_reason = "converged"
        result = state
        last_converged = state

    return result, last_converged


# --------------------------------------------------
# branch of a solution with beta < 0
# --------------------------------------------------
def confirm_branch(
    problem: SimilarityInputs,
    options: SolverOptions,
    build: Callable[[SimilarityInputs], SolverProblem],
    budget: SolveBudget,
    direct: ShootingResult,
) -> tuple[ShootingResult, int]:
    """Check that a direct solution with beta < 0 lies on the branch connected to beta = 0

    The check continues in beta, with the requested wall, between the flat plate and the
    requested case:

    1. forward: from the flat plate (solved directly, else by continuation) beta steps from 0
       to the requested value. When this reaches the case at the direct solution (shooting
       variables within BRANCH_TOLERANCE), the direct solution is confirmed.
    2. backward, only when the forward path stops short or reaches another solution: beta steps
       from the requested value back to the last value the forward path solved before it (0
       when it solved none), starting from the direct solution. When this reaches that value at
       the forward path's solution, the direct solution is confirmed: the forward path stopped
       near the fold, or jumped there to the other branch. Away from the fold the two branches
       are far apart, so the forward path follows its branch there.
    3. Otherwise the direct solution lies on another branch. The result is then the solution
       the forward path reached, which is connected to beta = 0, or, when the forward path
       stopped short, converged=False with stop_reason "other_branch".

    The result's ``branch`` records the check: {"check": "beta_continuation", "connected":
    bool, "confirmed_by": "forward" | "backward" | None, "direct_shooting_vars": list,
    "forward": legs, "forward_difference": float | None, "backward": legs | None,
    "backward_difference": float | None}. "direct_shooting_vars" are the wall values of the
    direct solution, as solve_similarity reports shooting variables (f''(0), (g'(0),) theta(0)
    or theta'(0)). A difference is the largest difference of the
    shooting variables, relative to max(|value|, 1), at the end of the path (None when the
    path did not reach its end); the backward leg's "end" is the beta where it is compared.

    Args:
        problem (SimilarityInputs): The requested case, beta < 0.
        options (SolverOptions): Numerical settings (max_continuation_steps per path).
        build (Callable): Builds the SolverProblem of an intermediate case with its default guess.
        budget (SolveBudget): Optional wall-clock cap shared with the rest of the solve.
        direct (ShootingResult): The converged direct solution of ``problem``.

    Returns:
        tuple[ShootingResult, int]: The solution on the connected branch (``direct`` itself
            when it is confirmed), or a result with converged=False and stop_reason
            "other_branch"; and the Newton iterations of the check.
    """
    # the flat plate with the requested wall, and the requested beta
    flat = dataclasses.replace(problem, beta=0.0)
    beta = problem.beta

    # forward: the flat plate, solved directly, else by continuation from the adiabatic flat plate
    forward_tracker = _Tracker(options, build, budget)
    flat_solution = None
    forward_solution = None
    try:
        flat_solution = forward_tracker.solve_start(flat)
    except _ContinuationStop:
        flat_solution = None
    if flat_solution is None:
        flat_result, _ = continue_to_target(flat, options, build, budget)
        forward_tracker.iterations += flat_result.iterations
        forward_tracker.legs += flat_result.continuation or []
        if flat_result.converged:
            flat_solution = flat_result

    # forward: beta from 0 to the requested value along the branch of the flat plate
    if flat_solution is not None:
        # case at t of the forward leg: beta linear in t
        def forward_case_at(t: float) -> SimilarityInputs:
            case = dataclasses.replace(flat, beta=t * beta)
            return case

        try:
            forward_solution = forward_tracker.leg(
                "beta", 0.0, beta, flat_solution, forward_case_at
            )
        except _ContinuationStop:
            forward_solution = None

    # compare the end of the forward path with the direct solution
    forward_difference = None
    if forward_solution is not None:
        forward_difference = _difference(direct, forward_solution)
    forward_confirms = forward_difference is not None and forward_difference <= BRANCH_TOLERANCE

    # the cases the forward path solved before the requested one: the flat plate, then the
    # accepted steps of its beta leg
    solved_before = []
    if flat_solution is not None:
        solved_before.append((0.0, flat_solution))
    for beta_value, solution in forward_tracker.accepted:
        if beta_value != beta:
            solved_before.append((beta_value, solution))

    # backward, only when the forward path did not confirm: beta from the requested value to the
    # last value the forward path solved before it
    backward_tracker = None
    backward_difference = None
    if not forward_confirms and solved_before:
        backward_tracker = _Tracker(options, build, budget)
        compare_beta, compare_solution = solved_before[-1]

        # case at t of the backward leg: beta linear in t, from the requested value to compare_beta
        def backward_case_at(t: float) -> SimilarityInputs:
            case = dataclasses.replace(flat, beta=beta + t * (compare_beta - beta))
            return case

        try:
            backward_solution = backward_tracker.leg(
                "beta", beta, compare_beta, direct, backward_case_at
            )
        except _ContinuationStop:
            backward_solution = None
        # the backward path confirms when it ends at the forward path's solution
        if backward_solution is not None:
            backward_difference = _difference(compare_solution, backward_solution)
    backward_confirms = backward_difference is not None and backward_difference <= BRANCH_TOLERANCE

    # decide which path confirmed the direct solution, if any
    if forward_confirms:
        confirmed_by = "forward"
    elif backward_confirms:
        confirmed_by = "backward"
    else:
        confirmed_by = None

    # record the check, with the wall values of the direct solution as solve_similarity reports them
    backward_legs = None
    if backward_tracker is not None:
        backward_legs = backward_tracker.legs
    direct_wall_values = profile_result(direct, build(problem)).shooting_vars
    record = {
        "check": "beta_continuation",
        "connected": confirmed_by is not None,
        "confirmed_by": confirmed_by,
        "direct_shooting_vars": [float(value) for value in direct_wall_values],
        "forward": forward_tracker.legs,
        "forward_difference": forward_difference,
        "backward": backward_legs,
        "backward_difference": backward_difference,
    }

    # the direct solution when it is confirmed, else the connected one, else no solution
    if confirmed_by is not None:
        result = direct
    elif forward_solution is not None:
        result = forward_solution
        result.continuation = forward_tracker.legs
        result.stop_reason = "converged"
    else:
        result = dataclasses.replace(direct)
        result.converged = False
        result.stop_reason = "other_branch"
    result.branch = record

    # the Newton iterations of both paths
    iterations = forward_tracker.iterations
    if backward_tracker is not None:
        iterations += backward_tracker.iterations

    return result, iterations


def _difference(reference: ShootingResult, other: ShootingResult) -> float:
    """Largest difference of the shooting variables, relative to max(|reference value|, 1).

    Args:
        reference (ShootingResult): Converged solution whose values set the scale.
        other (ShootingResult): Converged solution of the same case.

    Returns:
        float: max_i |other_i - reference_i| / max(|reference_i|, 1).
    """
    scale = np.maximum(np.abs(reference.shooting_vars), 1.0)
    relative = np.abs(other.shooting_vars - reference.shooting_vars) / scale
    difference = float(np.max(relative))

    return difference


# --------------------------------------------------
# switch of the wall condition at Theta_w = Theta_aw
# --------------------------------------------------
def _as_isothermal(state: ShootingResult, isothermal_problem: SolverProblem) -> ShootingResult:
    """The adiabatic solution as the isothermal one at Theta_w = Theta_aw (same profile).

    Args:
        state (ShootingResult): Converged adiabatic solution.
        isothermal_problem (SolverProblem): Problem of the isothermal case at Theta_w = Theta_aw;
            its last shooting variable is the wall heat flux of the state.

    Returns:
        ShootingResult: The same solution with the last shooting variable, the heat flux at the
            wall ((C/Pr) Theta'(0), or Y_6(0) for the swept state), equal to its value 0.
    """
    heat_flux_index = isothermal_problem.shooting_var_indices[-1]
    shooting_vars = state.shooting_vars.copy()
    shooting_vars[-1] = float(state.solution[heat_flux_index, 0])
    isothermal_state = dataclasses.replace(state, shooting_vars=shooting_vars)

    return isothermal_state


# --------------------------------------------------
# step control and bookkeeping of the legs
# --------------------------------------------------
class _Tracker:
    """Runs the steps, counts them and the Newton iterations, records the legs.

    Args:
        options (SolverOptions): Numerical settings (max_continuation_steps among them).
        build (Callable): Builds the SolverProblem of a case with its default guess.
        budget (SolveBudget): Optional wall-clock cap of the solve.

    Attributes:
        steps (int): Continuation steps so far, accepted and rejected.
        iterations (int): Newton iterations of all steps.
        legs (list[dict]): One record per leg: parameter, start, end, steps, reached.
        last (ShootingResult or None): The last attempt.
        converged (ShootingResult or None): The last converged case.
        accepted (list[tuple[float, ShootingResult]]): Parameter value and solution of every
            accepted step of the legs, in order.
        use_single (bool): Whether the next step starts with single shooting.
    """

    def __init__(self, options: SolverOptions, build: Callable, budget: SolveBudget) -> None:
        self.options = options
        self.build = build
        self.budget = budget
        self.steps = 0
        self.iterations = 0
        self.legs: list[dict] = []
        self.last: ShootingResult | None = None
        self.converged: ShootingResult | None = None
        self.accepted: list[tuple[float, ShootingResult]] = []
        self.use_single = True

    def _count_step(self) -> None:
        """Count one step; raise _ContinuationStop when max_continuation_steps is reached."""
        # check the step limit before the step is taken
        if self.steps >= self.options.max_continuation_steps:
            raise _ContinuationStop("continuation_steps")
        self.steps += 1

    def solve_start(self, inputs: SimilarityInputs) -> ShootingResult | None:
        """Solve a start case directly from its default guess.

        Args:
            inputs (SimilarityInputs): The start case.

        Returns:
            ShootingResult or None: The converged result, or None.
        """
        # solve the start case from its default guess
        self._count_step()
        result = shooting_method(self.build(inputs), self.options, budget=self.budget)
        self.iterations += result.iterations
        self.last = result

        # a converged start case also decides whether the next step starts with single shooting
        started = None
        if result.converged:
            self.use_single = result.method == "shooting"
            self.converged = result
            started = result
        return started

    def leg(
        self,
        name: str,
        start: float,
        end: float,
        state: ShootingResult,
        inputs_at: Callable[[float], SimilarityInputs],
    ) -> ShootingResult:
        """Step from t = 0 (state) to t = 1 along inputs_at(t).

        Args:
            name (str): Parameter of the leg ("mach_edge", "theta_wall" or "beta").
            start (float): Parameter value at t = 0, for the record.
            end (float): Parameter value at t = 1, for the record.
            state (ShootingResult): Converged solution at t = 0.
            inputs_at (Callable[[float], SimilarityInputs]): The case at t.

        Returns:
            ShootingResult: Converged solution at t = 1.

        Raises:
            _ContinuationStop: when the step falls below MIN_STEP or the step limit is reached.
        """
        # record the leg; "reached" follows the accepted steps
        record = {"parameter": name, "start": start, "end": end, "steps": 0, "reached": start}
        self.legs.append(record)
        # a leg of zero length is already at its end: the loop below does not run
        if start == end:
            t = 1.0
        else:
            t = 0.0
        # initialize the step and the previous accepted point of the secant predictor
        dt = INITIAL_STEP
        previous: tuple[float, np.ndarray] | None = None
        while t < 1.0:
            # count the step and build the case at the trial parameter
            self._count_step()
            record["steps"] += 1
            t_new = min(1.0, t + dt)
            solver_problem = self.build(inputs_at(t_new))
            # predictor: secant through the last two accepted steps, else the last one
            guess = state.shooting_vars.copy()
            if previous is not None:
                t_previous, shooting_vars_previous = previous
                if t > t_previous:
                    guess = guess + (guess - shooting_vars_previous) * (t_new - t) / (
                        t - t_previous
                    )
            solver_problem.initial_guess = guess

            # solve the step from the predicted wall values and the previous profile
            result = shooting_method(
                solver_problem,
                self.options,
                budget=self.budget,
                initial_profile=state,
                single=self.use_single,
            )
            self.iterations += result.iterations
            self.last = result
            # accept: advance and double the step; reject: halve it, and fail below MIN_STEP
            if result.converged:
                previous = (t, state.shooting_vars.copy())
                state = result
                self.converged = result
                t = t_new
                record["reached"] = start + t * (end - start)
                self.accepted.append((record["reached"], result))
                self.use_single = result.method == "shooting"
                dt = min(2.0 * dt, 1.0)
            else:
                dt /= 2.0
                if dt < MIN_STEP:
                    raise _ContinuationStop("continuation_failed")
        return state

    def failed_placeholder(self, problem: SimilarityInputs) -> ShootingResult:
        """A non-converged result when no attempt produced one.

        Args:
            problem (SimilarityInputs): The requested case.

        Returns:
            ShootingResult: converged=False with NaN profiles and residual.
        """
        solver_problem = self.build(problem)
        n_state = solver_problem.build_initial_condition(solver_problem.initial_guess).shape[0]
        eta = np.linspace(0.0, self.options.eta_max, self.options.n_points)
        placeholder = ShootingResult(
            converged=False,
            timed_out=False,
            iterations=0,
            eta=eta,
            solution=np.full((n_state, len(eta)), np.nan),
            shooting_vars=solver_problem.initial_guess.copy(),
            residual=np.full(solver_problem.n_shooting, np.nan),
            method="shooting",
        )

        return placeholder

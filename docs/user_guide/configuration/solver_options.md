# Solver Options

Solver options describe how the similarity problem is solved: the $\eta$ grid, the
convergence tolerance and the iteration limits. In a TOML configuration they sit in the
`[numerics]` table; in Python they are the fields of `SolverOptions`. The equation family is
chosen with the [inputs](solver_inputs.md), although in Python it is also a field of
`SolverOptions`.

## Minimal Case

The [minimal case](solver_inputs.md#minimal-case) of the inputs page on a shorter,
finer $\eta$ grid with a tighter tolerance:

=== "CLI"

    ```toml
    # simbl_config.toml (added to the inputs of the minimal case)
    [numerics]
    # outer end of the eta grid
    eta_max = 12.0
    # number of eta grid points
    n_points = 801
    # convergence tolerance of the edge conditions
    tolerance = 1e-10
    ```

    ```bash
    simbl run
    ```

=== "Python"

    ```python
    from simbl import SolverOptions

    options = SolverOptions(
        equations="falkner_skan", eta_max=12.0, n_points=801, tolerance=1e-10
    )
    ```

=== "MATLAB"

    With `pyenv` pointing to the Python that has simbl (see [MATLAB Usage](../matlab_usage.md)):

    ```matlab
    % solver options; n_points is an integer in Python, so it is passed as int32
    options = py.simbl.SolverOptions( ...
        pyargs( ...
            "equations", "falkner_skan", ...
            "eta_max", 12.0, ...
            "n_points", int32(801), ...
            "tolerance", 1e-10 ...
        ) ...
    );
    ```

## Options

The first six options can be set in TOML and in Python, the others in Python (and MATLAB)
only. MATLAB passes the integer options `n_points`, `max_iterations` and
`max_continuation_steps` as `int32`.

| Option | TOML key | Python | Default | Meaning |
|---|---|---|---|---|
| Domain | `[numerics]` `eta_max` | `eta_max` | 15.0 | Outer end $\eta_{max}$ of the similarity coordinate |
| Grid | `[numerics]` `n_points` | `n_points` | 500 | Number of $\eta$ grid points |
| Tolerance | `[numerics]` `tolerance` | `tolerance` | 1e-8 | Convergence tolerance of the edge conditions |
| Iteration limit | `[numerics]` `max_iterations` | `max_iterations` | 30 | Newton iterations of each shooting attempt |
| Integrator | `[numerics]` `ode_method` | `ode_method` | `"LSODA"` | Method of SciPy's `solve_ivp` |
| Time cap | `[numerics]` `max_solve_time` | `max_solve_time` | none | Advanced: wall-clock cap [s] of one solve (see below) |
| Continuation | | `continuation` | `True` | Continue automatically from a case that converges when the requested one does not. The [branch check](../../numerical_methods/index.md) of a direct solution with $\beta < 0$ runs either way |
| Continuation limit | | `max_continuation_steps` | 40 | Limit on the continuation steps of one solve, and of each path of the branch check |
| Solver method | | `solver_method` | `"shooting"` | `"shooting"`, or `"bvp"` for SciPy's collocation solver `solve_bvp` |
| BVP fallback | | `bvp_fallback` | `False` | With `"shooting"`: retry with the collocation solver when shooting does not converge |
| Plausibility of $f''$ | | `fpp_edge_threshold` | 0.01 | Largest $\lvert f''(\eta_{max})\rvert$ of a converged profile; `None` turns the check off |
| Plausibility of $\Theta'$ | | `thetap_edge_threshold` | 0.5 | Largest $\lvert\Theta'(\eta_{max})\rvert$ of a converged profile; `None` turns the check off |
| Plausibility of $g'$ | | `gp_edge_threshold` | 0.01 | Largest $\lvert g'(\eta_{max})\rvert$ of a converged `falkner_skan_cooke` profile; `None` turns the check off |
| Jacobian step | | `epsilon` | 0.005 | Perturbation of the finite-difference Jacobian |
| Jacobian step reduction | | `relaxation_factor` | 0.5 | Factor on `epsilon` when the Jacobian is singular |
| BDF step limit | | `bdf_max_step_divisor` | 50.0 | Largest step $\eta_{max}$/divisor of the BDF integrator that shooting falls back to |
| Iteration history | | `store_history` | `False` | Record the shooting variables and the residual norm of every Newton iteration in `info.history` |

For most flat-plate and swept-plate studies the defaults are a good starting point.
Increase `eta_max` if the profiles have not reached their edge values by the end of the
domain. When a case does not converge from its initial guess, the solver continues to it
from the adiabatic flat plate in steps of Mach number, wall temperature and $\beta$, and says
so in the result (see [Numerical Method](../../numerical_methods/index.md)).

### Advanced: `max_solve_time`

`max_solve_time` caps the wall-clock time of one solve, in seconds. It is a safety net against
runaway solves, not a convergence setting, and it is off by default. Without it, whether a
case converges depends only on the iteration limits, the tolerances and the continuation
steps, so the same inputs give the same result on any machine. A solve stopped by the cap
returns `converged = False` with `stop_reason = "time_limit"` and issues a warning.

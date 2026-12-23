# Run Solver

The solver combines the physical inputs and the numerical options and returns the
similarity solution, with a record of how it was obtained.

=== "CLI"

    ```bash
    simbl run                          # reads simbl_config.toml in the current folder
    simbl run -c case/flat_plate.toml  # reads another configuration
    simbl run --mach 6.0 --beta 0.5    # overrides keys of the configuration
    ```

    `simbl run` prints the wall values, the convergence and the
    [wall quantities](output_files/wall_quantities.md), and writes the [output file](output_files/index.md)
    named by `[output]` `filename` (default `simbl.json`), relative to the configuration file.
    A solve that does not converge prints one `error:` line, writes no file and exits with
    code 1.
    Its options:

    | Option | Meaning |
    |---|---|
    | `--config`, `-c` | Configuration file (default `simbl_config.toml`) |
    | `--mach`, `-m` | Overrides `[conditions]` `mach_edge` |
    | `--temp-edge` | Overrides `[conditions]` `temp_edge` |
    | `--beta`, `-b` | Overrides `[conditions]` `beta` |
    | `--wall`, `-w` | Overrides `[wall]` `type` |
    | `--temp-wall` | Overrides `[wall]` `temp_wall` |
    | `--equations` | Overrides `equations` |
    | `--eta-max` | Overrides `[numerics]` `eta_max` |
    | `--n-points` | Overrides `[numerics]` `n_points` |
    | `--output`, `-o` | Output file (`.json`), relative to the current folder |
    | `--quiet`, `-q` | No console output |

=== "Python"

    ```python
    from simbl import (
        SimilarityInputs,
        SolverOptions,
        solve_similarity,
        wall_quantities,
        write,
    )

    inputs = SimilarityInputs(mach_edge=5.0, temp_edge=220.0)
    options = SolverOptions(equations="falkner_skan")

    solution, info = solve_similarity(inputs, options)
    quantities = wall_quantities(solution, inputs)
    write(
        solution,
        "simbl.json",
        problem=inputs,
        solver_options=options,
        shooting_result=info,
        wall_quantities=quantities,
    )
    ```

    `solve_similarity` returns the solution and the convergence record `info`;
    `wall_quantities` computes the [wall quantities](output_files/wall_quantities.md), and `write` saves
    all of it as the [output file](output_files/index.md), the same file `simbl run` writes.

=== "MATLAB"

    With `pyenv` pointing to the Python that has simbl (see [MATLAB Usage](matlab_usage.md)):

    ```matlab
    % define the problem and the solver options
    inputs = py.simbl.SimilarityInputs( ...
        pyargs( ...
            "mach_edge", 5.0, ...
            "temp_edge", 220.0 ...
        ) ...
    );
    options = py.simbl.SolverOptions( ...
        pyargs( ...
            "equations", "falkner_skan" ...
        ) ...
    );

    % solve: the returned Python tuple (solution, info) is indexed like a cell array
    result = py.simbl.solve_similarity(inputs, options);
    solution = result{1};
    info = result{2};

    % wall quantities of the solved profile
    quantities = py.simbl.wall_quantities(solution, inputs);

    % write the output file; keyword arguments go in pyargs, after the positional ones
    py.simbl.write( ...
        solution, "simbl.json", ...
        pyargs( ...
            "problem", inputs, ...
            "solver_options", options, ...
            "shooting_result", info, ...
            "wall_quantities", quantities ...
        ) ...
    );
    ```

## The Solution

The native solution is expressed in similarity space, on the Levy-Lees coordinate $\eta$:

| Field | Meaning |
|---|---|
| `eta` | Similarity coordinate $\eta$ |
| `f`, `fp`, `fpp` | Stream function $f$, streamwise velocity ratio $f' = u/U_e$, and $f''$ |
| `theta`, `thetap` | Temperature ratio $\Theta = T/T_e$ and $\Theta'$; the density ratio is $\rho/\rho_e = 1/\Theta$ |
| `g`, `gp` | Crossflow ratio $g = w/W_e$ and $g'$; `falkner_skan_cooke` only |

## How The Solution Was Obtained

The second return value, `info`, records the solve; the output file holds the same fields
under `metadata.convergence`:

| Field | Meaning |
|---|---|
| `converged` | `True` when the edge conditions are met to `tolerance` and the profile is plausible |
| `stop_reason` | `"converged"`, or why the solve stopped (see [Numerical Method](../numerical_methods/index.md)) |
| `method` | `"shooting"`, `"multiple_shooting"` or `"bvp"`: the method that produced the result |
| `continuation` | `None` when the case was solved directly, else the continuation legs |
| `branch` | `None` for $\beta \ge 0$; for $\beta < 0$, how the solution was placed on the branch connected to $\beta = 0$ (see [Numerical Method](../numerical_methods/index.md)) |
| `iterations` | Newton iterations of the whole solve |
| `shooting_vars` | The wall values found: $f''(0)$, then $g'(0)$ for `falkner_skan_cooke`, then $\Theta(0)$ (adiabatic wall) or $\Theta'(0)$ (isothermal wall) |
| `residual` | Residual of the edge conditions at the end of the solve |
| `timed_out` | `True` when the optional `max_solve_time` cap stopped the solve |

A result that did not converge has NaN profiles and comes with a warning.

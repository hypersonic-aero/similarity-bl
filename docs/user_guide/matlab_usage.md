# MATLAB Usage

MATLAB can use `simbl` through MATLAB's built-in Python interface. The MATLAB tabs of the
user guide translate the Python calls with the rules below.

## Setup

First, make sure `simbl` is installed in a Python environment:

```bash
pip install similarity-bl
```

In MATLAB, point `pyenv` to that Python executable. For example, if `simbl` is
installed in the `dev` conda environment:

```matlab
pyenv("Version", "/opt/miniconda3/envs/dev/bin/python3")
```

`simbl` is then available as `py.simbl`, without an import step:
`py.simbl.solve_similarity(...)`, `py.simbl.write(...)`.

## Translation Rules

| Python | MATLAB |
|---|---|
| `from simbl import solve_similarity`, then `solve_similarity(...)` | `py.simbl.solve_similarity(...)` |
| Keyword arguments, `f(a, key=value)` | `f(a, pyargs("key", value))`: `pyargs` holds all keyword arguments and comes after the positional ones |
| Integer arguments (`n_points`, `max_iterations`, `max_continuation_steps`) | `int32(801)`: MATLAB numbers are doubles, which Python receives as floats |
| Strings, `"falkner_skan"` | `"falkner_skan"` |
| `None` | Leave the argument out |
| A returned tuple, `solution, info = solve_similarity(...)` | `result = py.simbl.solve_similarity(...);` then `solution = result{1};` and `info = result{2};` |
| A NumPy array, `solution.eta` | `double(py.array.array('d', solution.eta.tolist()))` |
| Reading an [output file](output_files/index.md) | `data = jsondecode(fileread("simbl.json"));` |

## Examples

=== "Falkner-Skan"

    This example solves an isothermal Mach 5 Falkner-Skan profile, maps the
    similarity coordinate to physical $y$, and plots $u/U_e$ and $T/T_e$.

    ```matlab
    % point MATLAB to the Python environment containing simbl
    pyenv("Version", "/opt/miniconda3/envs/dev/bin/python3")

    % define the local similarity problem
    inputs = py.simbl.SimilarityInputs( ...
        pyargs( ...
            "mach_edge", 5.0, ...
            "temp_edge", 220.0, ...
            "temp_wall", 300.0, ...
            "wall_bc", "isothermal" ...
        ) ...
    );

    % solve the default Falkner-Skan equations
    result = py.simbl.solve_similarity(inputs);
    solution = result{1};
    info = result{2};

    % define dimensional local edge scales for this station
    x_station = 0.5;
    dens_edge = 0.02;
    uvel_edge = 500.0;
    visc_edge = 1.5e-5;

    % map eta to physical y
    y_py = py.simbl.eta2y( ...
        pyargs( ...
            "eta", solution.eta, ...
            "theta", solution.theta, ...
            "x", x_station, ...
            "dens_edge", dens_edge, ...
            "uvel_edge", uvel_edge, ...
            "visc_edge", visc_edge, ...
            "equations", "falkner_skan" ...
        ) ...
    );

    % convert Python/NumPy arrays to MATLAB double arrays
    eta = double(py.array.array('d', solution.eta.tolist()));
    y = double(py.array.array('d', y_py.tolist()));
    y_mm = 1000.0 .* y;
    uvel = double(py.array.array('d', solution.fp.tolist()));
    temp = double(py.array.array('d', solution.theta.tolist()));

    % plot profiles
    subplot(1, 2, 1)
    plot(uvel, y_mm, 'r', 'LineWidth', 2)
    grid on
    xlabel('u/U_e')
    ylabel('y (mm)')
    set(gca, 'FontSize', 16)

    subplot(1, 2, 2)
    plot(temp, y_mm, 'b', 'LineWidth', 2)
    grid on
    xlabel('T/T_e')
    ylabel('y (mm)')
    set(gca, 'FontSize', 16)
    ```

=== "Falkner-Skan-Cooke"

    For swept flows, pass `psi_p`, the edge-streamline angle $\psi_p$ ($\tan\psi_p = W_e/U_e$), in the inputs and select
    `falkner_skan_cooke` in the solver options. The FSC solution includes the
    crossflow profile `solution.g`, which is $w/W_e$. This example also maps
    the profiles to physical $y$ for comparison with CFD or experimental data.

    ```matlab
    % point MATLAB to the Python environment containing simbl
    pyenv("Version", "/opt/miniconda3/envs/dev/bin/python3")

    % define the local swept-flow problem
    inputs = py.simbl.SimilarityInputs( ...
        pyargs( ...
            "mach_edge", 6.0, ...
            "temp_edge", 55.0, ...
            "temp_wall", 300.0, ...
            "wall_bc", "isothermal", ...
            "psi_p", 70.0 ...
        ) ...
    );

    % select the Falkner-Skan-Cooke equation family
    options = py.simbl.SolverOptions( ...
        pyargs( ...
            "equations", "falkner_skan_cooke" ...
        ) ...
    );

    % solve
    result = py.simbl.solve_similarity(inputs, options);
    solution = result{1};
    info = result{2};

    % define dimensional local edge scales for this station
    x_station = 0.5;
    dens_edge = 0.02;
    uvel_edge = 500.0;
    visc_edge = 1.5e-5;

    % map eta to physical y
    y_py = py.simbl.eta2y( ...
        pyargs( ...
            "eta", solution.eta, ...
            "theta", solution.theta, ...
            "x", x_station, ...
            "dens_edge", dens_edge, ...
            "uvel_edge", uvel_edge, ...
            "visc_edge", visc_edge, ...
            "equations", "falkner_skan_cooke" ...
        ) ...
    );

    % convert Python/NumPy arrays to MATLAB double arrays
    eta = double(py.array.array('d', solution.eta.tolist()));
    y = double(py.array.array('d', y_py.tolist()));
    y_mm = 1000.0 .* y;
    uvel = double(py.array.array('d', solution.fp.tolist()));
    wvel = double(py.array.array('d', solution.g.tolist()));
    temp = double(py.array.array('d', solution.theta.tolist()));
    dens = 1.0 ./ temp;

    % plot streamwise and crossflow profiles
    subplot(1, 2, 1)
    plot(uvel, y_mm, 'r', 'LineWidth', 2)
    grid on
    xlabel('u/U_e')
    ylabel('y (mm)')
    set(gca, 'FontSize', 16)

    subplot(1, 2, 2)
    plot(wvel, y_mm, 'b', 'LineWidth', 2)
    grid on
    xlabel('w/W_e')
    ylabel('y (mm)')
    set(gca, 'FontSize', 16)
    ```


## Field Names

The common solver output fields are summarized on the
[Run Solver](run_solver.md) page.

For density under the constant-pressure boundary-layer approximation, use
`rho_rhoe = 1.0 ./ temp` in MATLAB, where `temp` is $T/T_e$.

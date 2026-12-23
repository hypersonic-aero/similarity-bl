# Solver Inputs

Solver inputs describe the local physical similarity problem: the equation family, the
edge state, the pressure gradient, the wall and the gas. In a TOML configuration they sit in
the tables below. In Python they are the fields of `SimilarityInputs`, except the equation
family, which is the `equations` field of `SolverOptions`.

## Minimal Case

A planar boundary layer at $M_e = 5$, $T_e = 220$ K on an isothermal wall at 300 K; every
input that is not given takes its default.

=== "CLI"

    ```toml
    # simbl_config.toml: planar boundary layer at Mach 5 on an isothermal wall
    equations = "falkner_skan"

    [conditions]
    # edge Mach number M_e
    mach_edge = 5.0
    # edge temperature T_e [K]
    temp_edge = 220.0

    [wall]
    # wall boundary condition: adiabatic or isothermal
    type = "isothermal"
    # wall temperature T_w [K]
    temp_wall = 300.0
    ```

    ```bash
    simbl run
    ```

    `simbl init` writes a template with every key and a comment above each.

=== "Python"

    ```python
    from simbl import SimilarityInputs, SolverOptions, solve_similarity

    inputs = SimilarityInputs(
        mach_edge=5.0, temp_edge=220.0, wall_bc="isothermal", temp_wall=300.0
    )
    options = SolverOptions(equations="falkner_skan")

    solution, info = solve_similarity(inputs, options)
    ```

=== "MATLAB"

    With `pyenv` pointing to the Python that has simbl (see [MATLAB Usage](../matlab_usage.md)):

    ```matlab
    % define the local similarity problem
    inputs = py.simbl.SimilarityInputs( ...
        pyargs( ...
            "mach_edge", 5.0, ...
            "temp_edge", 220.0, ...
            "wall_bc", "isothermal", ...
            "temp_wall", 300.0 ...
        ) ...
    );

    % select the equation family
    options = py.simbl.SolverOptions( ...
        pyargs( ...
            "equations", "falkner_skan" ...
        ) ...
    );

    % solve: the returned Python tuple (solution, info) is indexed like a cell array
    result = py.simbl.solve_similarity(inputs, options);
    solution = result{1};
    info = result{2};
    ```

The command line and the Python call give $f''(0) = 0.461633$ and $\Theta'(0) = 1.590284$;
MATLAB calls the same Python function with the same arguments.

## Inputs

MATLAB passes the Python names with `pyargs`.

| Input | TOML key | Python | Meaning |
|---|---|---|---|
| Equation family | `equations` (top level) | `SolverOptions(equations=...)` | `falkner_skan` (default) or `falkner_skan_cooke`, short forms `fs` and `fsc`; see below |
| Edge Mach number | `[conditions]` `mach_edge` | `mach_edge` | $M_e > 0$; for `falkner_skan_cooke` $Q_e/a_e$, with the total edge velocity $Q_e$. Required |
| Edge temperature | `[conditions]` `temp_edge` | `temp_edge` | $T_e$ [K] $> 0$. Required |
| Pressure gradient | `[conditions]` `beta` | `beta` | Hartree parameter $\beta = (2\xi/U_e)\,dU_e/d\xi$ of the Levy-Lees transformation. Default 0 (flat plate) |
| Edge-streamline angle | `[conditions]` `psi_p` | `psi_p` | $\psi_p$ [deg], $0 \le \psi_p < 90$, $\tan\psi_p = W_e/U_e$; `falkner_skan_cooke` only. It equals the sweep angle $\Lambda$ only where $\beta = 0$. Default 0 |
| Body | `[conditions]` `body` | `wall_quantities(..., body=...)` | `planar` (default) or `cone`: the body the [wall quantities](../output_files/wall_quantities.md) are scaled for. The profiles do not depend on it. A cone needs $\beta = 0$ and $\psi_p = 0$ |
| Ratio of specific heats | `[gas]` `gamma` | `gamma` | $\gamma > 1$. Default 1.4 |
| Prandtl number | `[gas]` `prandtl` | `prandtl` | $Pr > 0$. Default 0.72 |
| Wall condition | `[wall]` `type` | `wall_bc` | `adiabatic` (default) or `isothermal` |
| Wall temperature | `[wall]` `temp_wall` | `temp_wall` | $T_w$ [K] $> 0$; required for an isothermal wall, absent for an adiabatic one |
| Viscosity law | `[viscosity]` `model` | `viscosity_model` | Law $\mu(T)$ from gas-models: `sutherland` (default), `sutherland_low_temp`, `sutherland_blended`, `keyes` or `power_law` |
| Sutherland reference viscosity | `[viscosity]` `mu_ref` | `viscosity_model_kwargs={"mu_ref": ...}` | $\mu_{ref}$ [Pa s]; replaces the value for air |
| Sutherland reference temperature | `[viscosity]` `T_ref` | `viscosity_model_kwargs={"T_ref": ...}` | $T_{ref}$ [K]; replaces the value for air |
| Sutherland constant | `[viscosity]` `S_mu` | `viscosity_model_kwargs={"S": ...}` | $S_\mu$ [K]; replaces the value for air |

## Equation Family

| Equation family | Use case | Main profiles |
|---|---|---|
| `falkner_skan` | Planar flow: flat plate, wedge, power-law edge | $u/U_e$, $T/T_e$, $\rho/\rho_e$ |
| `falkner_skan_cooke` | Swept flow with crossflow: infinite swept wing or plate | $u/U_e$, $w/W_e$, $T/T_e$, $\rho/\rho_e$ |

The equations of each family are on the [Falkner-Skan](../../theory/falkner_skan/index.md) and
[Falkner-Skan-Cooke](../../theory/falkner_skan_cooke/index.md) theory pages.

## Edge Conditions That Vary Along A Body

The inputs above describe one station. When the edge conditions vary with the streamwise
location, an `[edge_distribution]` table replaces `[conditions]`, and `simbl` solves a
locally self-similar problem at each station of the distribution rather than one fully
non-similar streamwise evolution: see
[Edge Distribution (Local Similarity)](edge_distribution.md).

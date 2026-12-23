# Output Files

`simbl` writes each solution to one JSON file: `simbl run` names it with `[output]` `filename`
(default `simbl.json`) or `--output`, and Python writes it with `simbl.write`. JSON is the only
output format. The file holds two objects: `metadata`, which records the inputs, the solver
settings and the result of the solve, and `profiles`, the solved profiles on the $\eta$ grid.

## Example

An excerpt of the file of the [minimal case](../configuration/solver_inputs.md#minimal-case), with the
lists cut to three values and most keys left out:

```json
{
  "metadata": {
    "schema_version": 1,
    "generator": {"name": "similarity-bl", "version": "0.7.0"},
    "inputs": {"mach_edge": 5.0, "temp_edge": 220.0, "wall_bc": "isothermal", "temp_wall": 300.0, "theta_wall": 1.3636363636363635},
    "solver": {"equations": "falkner_skan", "method": "shooting"},
    "fpp_wall": 0.461633,
    "thetap_wall": 1.590284,
    "theta_wall": 1.363636,
    "convergence": {"converged": true, "stop_reason": "converged", "iterations": 4},
    "wall_quantities": {"cf_sqrt_re_x": 0.613754, "St_sqrt_re_x": 0.383227, "r": 0.838999}
  },
  "profiles": {
    "eta": [0.0, 0.03006, 0.06012],
    "fp": [0.0, 0.013933, 0.027975],
    "theta": [1.363636, 1.410934, 1.457191]
  }
}
```

## Reading A Result Back

=== "Python"

    `simbl.io.read` returns the solution with its profiles as arrays and the metadata as a
    dictionary:

    ```python
    from simbl.io import read

    solution = read("simbl.json")

    # profiles: eta, f, fp, fpp, theta, thetap, and g, gp for a swept solution
    print(solution.eta[-1], solution.fp[-1])

    # metadata: the same keys as in the file
    print(solution.metadata["fpp_wall"])
    print(solution.metadata["wall_quantities"]["cf_sqrt_re_x"])
    ```

    `read` refuses a file whose profiles are not finite, which is the file of a solve that
    did not converge (`simbl run` writes none; `write` from Python can); `json.load` reads
    any file.

=== "MATLAB"

    `jsondecode` turns the file into a struct with the same field names; lists become column
    vectors and `null` becomes `[]`:

    ```matlab
    % read the output file into a MATLAB struct
    data = jsondecode(fileread("simbl.json"));

    % profiles: eta, f, fp, fpp, theta, thetap, and g, gp for a swept solution
    disp([data.profiles.eta(end), data.profiles.fp(end)])

    % metadata: the same keys as in the file
    disp(data.metadata.fpp_wall)
    disp(data.metadata.wall_quantities.cf_sqrt_re_x)
    ```

## Keys

All values are dimensionless unless a unit is given. Where a key below holds no value, the
file has `null`.

### Top level

| Key | Meaning |
|---|---|
| `metadata` | Inputs, solver settings and result of the solve |
| `profiles` | Solved profiles on the $\eta$ grid |

### `metadata`

| Key | Meaning |
|---|---|
| `schema_version` | Version of this file layout (1) |
| `generator` | `name` (`"similarity-bl"`) and `version` of the package that wrote the file |
| `generated` | Time the file was written, ISO 8601 in UTC |
| `inputs` | The [solver inputs](../configuration/solver_inputs.md) (below) |
| `solver` | `equations`: the equation family, `falkner_skan` or `falkner_skan_cooke`; `method`: the method that produced the result, `shooting`, `multiple_shooting` or `bvp` |
| `profile_transform` | The $\eta \to y$ transform the profiles belong to: `levy_lees` |
| `numerics` | The [solver options](../configuration/solver_options.md), one key per `SolverOptions` field (below) |
| `fpp_wall` | $f''(0)$ |
| `thetap_wall` | $\Theta'(0)$ |
| `theta_wall` | $\Theta(0) = T_w/T_e$ |
| `gp_wall` | $g'(0)$; `falkner_skan_cooke` only |
| `convergence` | How the solution was obtained (below) |
| `wall_quantities` | The [wall quantities](wall_quantities.md) (below) |
| `station` | The station of an edge distribution (below); files of an edge-distribution run only |
| `n_points` | Number of $\eta$ points of the profiles |

`simbl run` writes every block. From Python, `write` adds `inputs`, `solver`, `numerics`,
`convergence` and `wall_quantities` when it is given `problem`, `solver_options`,
`shooting_result` and `wall_quantities`; `solver.method` needs `shooting_result` as well.

### `metadata.inputs`

| Key | Meaning |
|---|---|
| `mach_edge` | Edge Mach number $M_e$; $Q_e/a_e$ for `falkner_skan_cooke` |
| `temp_edge` | Edge temperature $T_e$ [K] |
| `wall_bc` | `adiabatic` or `isothermal` |
| `temp_wall` | Wall temperature $T_w$ [K]; `null` on an adiabatic wall |
| `prandtl` | Prandtl number $Pr$ |
| `gamma` | Ratio of specific heats $\gamma$ |
| `beta` | Hartree parameter $\beta$ |
| `psi_p` | Edge-streamline angle $\psi_p$ [deg] |
| `viscosity_model` | Viscosity law from gas-models |
| `viscosity_model_kwargs` | Parameters that replace those of the law for air (`mu_ref`, `T_ref`, `S`), or `null` |
| `theta_wall` | $\Theta_w = T_w/T_e$ of an isothermal wall; `null` on an adiabatic wall |

### `metadata.numerics`

One key per `SolverOptions` field, with the meanings of
[Solver Options](../configuration/solver_options.md#options): `eta_max`, `n_points`, `tolerance`,
`max_iterations`, `ode_method`, `epsilon`, `relaxation_factor`, `equations`, `continuation`,
`max_continuation_steps`, `max_solve_time`, `solver_method`, `bvp_fallback`,
`fpp_edge_threshold`, `thetap_edge_threshold`, `gp_edge_threshold`, `bdf_max_step_divisor`,
`store_history`.

### `metadata.convergence`

The fields of the result `info` of `solve_similarity`, under the same names (see
[Run Solver](../run_solver.md#how-the-solution-was-obtained)):

| Key | Meaning |
|---|---|
| `converged` | `true` when the edge conditions are met to `tolerance` and the profile is plausible |
| `stop_reason` | `converged`, or why the solve stopped (see [Numerical Method](../../numerical_methods/index.md)) |
| `continuation` | `null` when the case was solved directly, else the list of continuation legs (below) |
| `branch` | `null` for $\beta \ge 0$, else the branch record (below) |
| `timed_out` | `true` when the optional `max_solve_time` cap stopped the solve |
| `iterations` | Newton iterations of the whole solve |
| `shooting_vars` | The wall values found: $f''(0)$, then $g'(0)$ for `falkner_skan_cooke`, then $\Theta(0)$ (adiabatic wall) or $\Theta'(0)$ (isothermal wall) |
| `residual` | Residual of the edge conditions, one value per shooting variable |
| `residual_norm` | Euclidean norm of `residual` |

A continuation leg steps one parameter from a case that was solved to the requested one:

| Key | Meaning |
|---|---|
| `parameter` | The parameter stepped: `mach_edge`, `theta_wall` or `beta` |
| `start` | Its value at the start of the leg |
| `end` | Its value at the end of the leg |
| `steps` | Continuation steps of the leg |
| `reached` | The value the leg reached; `end` when it got there |

The branch record of a solution with $\beta < 0$ has one of two forms. When continuation from
$\beta = 0$ reached the case, it is `{"check": "continuation", "connected": true}`. When the
case was solved directly, the solution was checked by continuation in $\beta$
([Numerical Method](../../numerical_methods/index.md)):

| Key | Meaning |
|---|---|
| `check` | `beta_continuation` |
| `connected` | `true` when the solution is on the branch connected to $\beta = 0$ |
| `confirmed_by` | The path that confirmed the direct solution, `forward` or `backward`, or `null` |
| `direct_shooting_vars` | The wall values of the direct solution, ordered as `shooting_vars` |
| `forward` | Legs of the path from $\beta = 0$ to the requested $\beta$ |
| `forward_difference` | Largest difference of the shooting variables at the end of the forward path, relative to $\max(\lvert value\rvert, 1)$; `null` when the path did not reach its end |
| `backward` | Legs of the path from the requested $\beta$ back toward $\beta = 0$, or `null` when it did not run |
| `backward_difference` | The same difference at the end of the backward path, or `null` |

### `metadata.wall_quantities`

The [wall quantities](../../theory/wall_quantities.md#definitions), with $Re_x = \rho_eU_ex/\mu_e$:

| Key | Meaning |
|---|---|
| `body` | `planar` or `cone`: the body the quantities are scaled for |
| `C_w` | Chapman-Rubesin parameter at the wall, $\rho_w\mu_w/(\rho_e\mu_e)$ |
| `cf_sqrt_re_x` | $c_f\sqrt{Re_x}$ of the resultant wall shear |
| `cf_x_sqrt_re_x` | $c_{f,x}\sqrt{Re_x}$, chordwise; `null` for `falkner_skan` |
| `cf_z_sqrt_re_x` | $c_{f,z}\sqrt{Re_x}$, spanwise; `null` for `falkner_skan` |
| `q_w_h0e_sqrt_re_x` | Wall heat flux $q_w\sqrt{Re_x}/(\rho_eU_eh_{0,e})$, positive from the wall into the gas |
| `St_sqrt_re_x` | $St\sqrt{Re_x}$; `null` on an adiabatic wall |
| `reynolds_analogy` | Reynolds-analogy factor $2St/c_f$; `null` on an adiabatic wall |
| `theta_aw` | $\Theta_{aw} = T_{aw}/T_e$ |
| `T_aw` | Adiabatic-wall temperature $T_{aw}$ [K] |
| `r` | Recovery factor $(T_{aw} - T_e)/(T_{0,e} - T_e)$ |
| `delta99_sqrt_re_x` | $(\delta_{99}/x)\sqrt{Re_x}$ |
| `displacement_thickness_sqrt_re_x` | $(\delta^*/x)\sqrt{Re_x}$ |
| `momentum_thickness_sqrt_re_x` | $(\theta/x)\sqrt{Re_x}$ |

### `metadata.station`

A run on an [edge distribution](../configuration/edge_distribution.md) writes one file per station,
`<stem>_<index>.json` next to the configured output, and a summary table
`<stem>_stations.csv` with one row per station. Each file records its station:

| Key | Meaning |
|---|---|
| `index` | Station number, from 0 |
| `x` | Streamwise location $x$ [m] |
| `xi` | Levy-Lees $\xi = \int_{x_0}^x \rho_e\mu_eU_er_w^{2j}\,dx$ [SI], from the first station $x_0$ |
| `beta` | Local Hartree parameter $\beta$ |
| `mach_edge` | Local edge Mach number $M_e$ |
| `temp_edge` | Local edge temperature $T_e$ [K] |
| `psi_p` | Local edge-streamline angle $\psi_p$ [deg] |
| `xi_divisor` | $k = \rho_e\mu_eU_er_w^{2j}x/\xi$ |

### `profiles`

Lists of `n_points` values on the $\eta$ grid:

| Key | Meaning |
|---|---|
| `eta` | Levy-Lees similarity coordinate $\eta$ |
| `f` | Stream function $f$ |
| `fp` | Streamwise velocity ratio $f' = u/U_e$ |
| `fpp` | $f''$ |
| `theta` | Temperature ratio $\Theta = T/T_e$; the density ratio is $\rho/\rho_e = 1/\Theta$ |
| `thetap` | $\Theta'$ |
| `g` | Crossflow ratio $g = w/W_e$; `falkner_skan_cooke` only |
| `gp` | $g'$; `falkner_skan_cooke` only |

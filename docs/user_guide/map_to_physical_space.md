# Map To Physical Space

Similarity profiles are naturally functions of $\eta$. For comparison against
CFD, experiment, or geometry-based data, map the profile to the physical
wall-normal coordinate $y$.

The inverse transform uses the temperature profile $\Theta = T/T_e$ and local edge
scales. Both equation families use the inverse of the Levy-Lees transformation, the
only transform simbl provides (`transform = "levy_lees"`).

`eta2y` maps one profile at a station $x$:

$$
\begin{aligned}
y &= \frac{\sqrt{2\xi}}{\rho_e U_e r_w^j}\int_0^\eta \Theta\, d\hat\eta, \\
\xi &= \frac{\rho_e \mu_e U_e r_w^{2j} x}{m + 1 + 2j}, \\
m &= \frac{\beta}{2 - \beta},
\end{aligned}
$$

with $j = 0$ for a planar body (flat plate, wedge) and $j = 1$ for a sharp cone with
$x$ along the surface. A cone is a similarity case only for $\beta = 0$; there its $y$ is
the flat-plate $y$ divided by $\sqrt{3}$ (Mangler). Select it with `body="cone"` in
Python or `--body cone` on the command line:

=== "CLI"

    ```bash
    simbl eta2y simbl.json --x 0.3 --dens-edge 0.05 --uvel-edge 800 --visc-edge 1e-5 \
        --equations falkner_skan --body cone
    ```

    `simbl eta2y` reads the [output file](output_files/index.md) of `simbl run` and prints $\eta$ and
    $y$; `--output` writes them to a file instead.

=== "Python"

    ```python
    from simbl import eta2y
    from simbl.io import read

    # eta and theta of the output file of simbl run
    solution = read("simbl.json")
    y = eta2y(
        eta=solution.eta,
        theta=solution.theta,
        x=0.3,
        dens_edge=0.05,
        uvel_edge=800.0,
        visc_edge=1e-5,
        equations="falkner_skan",
        body="cone",
    )
    ```

This $\xi$ holds for a power-law edge with constant $\rho_e\mu_e$. For an edge that varies
along the body in another way, give an edge distribution: $\xi$ then comes from a quadrature
along the surface ([Edge Distribution (Local Similarity)](configuration/edge_distribution.md)).

Physical-space mapping is optional. If the downstream task only needs similarity
profiles, the eta-space solution can be used directly.

## Map Onto A Structured Grid

=== "CLI"

    Write the similarity solution as JSON, then generate the baseflow mapping
    configuration:

    ```bash
    simbl run -c simbl_config.toml
    simbl baseflow init
    ```

    Edit `simbl_baseflow.toml` to identify the solution, edge state, input grid, and
    output file:

    ```toml
    [baseflow]
    solution_input = "simbl.json"
    edge_state_input = "edge_state.json"
    grid_input = "grid.hdf5"
    output = "baseflow.hdf5"
    similarity_transform = "levy_lees"
    geometry_transform = "none"
    farfield_fill = "edge"
    endpoint_tolerance = 1.0e-3
    dtype = "f8"
    ```

    All paths are resolved relative to the configuration file. Run the
    mapping with:

    ```bash
    simbl baseflow run -c simbl_baseflow.toml
    ```

=== "Python"

    ```python
    from pathlib import Path

    from simbl.baseflow import BaseflowConfig, map_baseflow_to_grid

    # the solution of simbl run, the edge FlowState, the input grid and the output file
    config = BaseflowConfig(
        solution_input=Path("simbl.json"),
        edge_state_input=Path("edge_state.json"),
        grid_input=Path("grid.hdf5"),
        output=Path("baseflow.hdf5"),
    )
    output_path = map_baseflow_to_grid(config)
    ```

The command preserves the input coordinates and writes `uvel`, `vvel`, `wvel`,
`temp`, `pres`, `dens`, and `visc` fields through `cfd-io`. Cubic splines map the
solution inside its eta domain. Grid points beyond the mapped `eta_max` receive
the exact freestream values from the edge FlowState rather than extrapolated
spline values.

Farfield filling is allowed only when the similarity endpoint satisfies the
configured convergence tolerance for `fp`, `theta`, `fpp`, and `thetap` (and `g`,
`gp` for a swept profile). Planar Falkner-Skan and swept Falkner-Skan-Cooke profiles
are mapped; the Mangler geometry mapping (`geometry_transform = "mangler"`) is
rejected explicitly.

The Levy-Lees $\xi$ is the power law of `eta2y`, $\xi = \rho_e\mu_eU_ex/(m+1)$ with
$m = \beta/(2-\beta)$ from the profile's $\beta$. It is exact for constant
$\rho_e\mu_e$, as on a flat plate.

The wall-normal velocity $v$ follows from the stream function and carries the change of $U_e$
and of the edge density along $x$
([derivation](../theory/similarity_to_physical_coordinate_transform/levy_lees.md#wall-normal-velocity)).

With $\beta \ne 0$ the edge state changes along $x$, while one edge FlowState holds the edge
state of one station only. The mapping therefore takes a profile with $\beta \ne 0$ onto a grid
with one streamwise station and rejects a grid with several; for several stations give an edge
distribution ([Edge Distribution (Local Similarity)](configuration/edge_distribution.md#base-flow-mapping)).

## Swept (Falkner-Skan-Cooke) Profiles

A Falkner-Skan-Cooke solution describes the boundary layer of an infinite swept
wing at one chordwise station. `map_baseflow_to_grid` and `simbl baseflow run`
map it with the same configuration as a planar profile. These are the
conventions:

| | convention |
|---|---|
| axes | $x$ chordwise (the grid's $x$, normal to the leading edge), $y$ normal to the wall, $z$ spanwise (along the leading edge); nothing varies along $z$ |
| edge FlowState | the total edge state: its speed is $Q_e = \sqrt{U_e^2 + W_e^2}$ and its Mach number $M_e = Q_e/a_e$, the same $M_e$ as the solver input `mach_edge` |
| split of $Q_e$ | the profile's stored input `psi_p` (degrees, $0 \le \psi_p < 90$): $U_e = Q_e\cos\psi_p$, $W_e = Q_e\sin\psi_p$, $\tan\psi_p = W_e/U_e$ |
| sign of $w$ | $w \ge 0$: $z$ points so that the spanwise edge velocity $W_e$ is positive |
| `uvel` | $u = U_e f'$, chordwise |
| `wvel` | $w = W_e g$, spanwise |
| $y$ | `eta2y` with the chordwise $U_e$ (the $U_e$ of the Levy-Lees $\xi$ and $\eta$), not $Q_e$ |
| `vvel` | the planar $v$ with the chordwise $U_e$ and the chordwise Mach number $M_e\cos\psi_p$, not $M_e$ ([derivation](../theory/similarity_to_physical_coordinate_transform/levy_lees.md#wall-normal-velocity)) |
| `temp`, `dens`, `pres`, `visc` | $T = T_e\Theta$, $\rho = \rho_e/\Theta$, $p = p_e$, $\mu(T)$ from the edge FlowState's transport model, as for a planar profile |
| beyond $\eta_{max}$ | the edge values $U_e$, $W_e$, $T_e$, $\rho_e$, $\mu_e$; $v$ keeps its value at $\eta_{max}$ |

At $\psi_p = 0$ the mapping is the planar one, with $w = 0$. The grid's $x$ must be
the chordwise coordinate: a grid aligned with the free stream or with the edge
streamline has to be rotated first.

### Worked Example

A swept flat plate at one station: $M_e = 5$ ($Q_e/a_e$), $T_e = 60$ K, $p_e = 500$ Pa,
an isothermal wall at 300 K, $\psi_p = 70^\circ$, $\beta = 0$, Sutherland viscosity,
$Pr = 0.72$, and one wall-normal line at $x = 0.3$ m.

```python
from pathlib import Path

import numpy as np
from cfd_io import Dataset, StructuredGrid, read_hdf5, write_hdf5
from flow_state import solve
from flow_state.io import write_json

from simbl import SimilarityInputs, SolverOptions, solve_similarity
from simbl.baseflow import BaseflowConfig, map_baseflow_to_grid
from simbl.io import write

# swept similarity solve: M_e = Q_e/a_e, psi_p = edge-streamline angle [deg]
problem = SimilarityInputs(
    mach_edge=5.0, temp_edge=60.0, wall_bc="isothermal", temp_wall=300.0, psi_p=70.0
)
options = SolverOptions(equations="falkner_skan_cooke")
solution, info = solve_similarity(problem, options)
write(solution, "simbl.json", problem=problem, solver_options=options, shooting_result=info)

# edge FlowState: its speed is the total edge velocity Q_e
edge_state = solve(mach=5.0, pres=500.0, temp=60.0)
write_json(edge_state, "edge_state.json")

# one wall-normal grid line at x = 0.3 m
y = np.array([0.0, 0.5e-3, 1.0e-3, 2.0e-3, 3.0e-3, 4.0e-3, 6.0e-3])
grid = StructuredGrid(
    x=np.full((1, y.size, 1), 0.3), y=y.reshape(1, -1, 1), z=np.zeros((1, y.size, 1))
)
write_hdf5("grid.hdf5", Dataset(grid=grid), dtype="f8")

config = BaseflowConfig(
    solution_input=Path("simbl.json"),
    edge_state_input=Path("edge_state.json"),
    grid_input=Path("grid.hdf5"),
    output=Path("baseflow.hdf5"),
)
flow = read_hdf5(map_baseflow_to_grid(config)).flow
```

The edge FlowState has $a_e = 155.28$ m/s, so $Q_e = 776.41$ m/s,
$U_e = Q_e\cos 70^\circ = 265.55$ m/s and $W_e = Q_e\sin 70^\circ = 729.59$ m/s.
The mapped line:

| $y$ [mm] | $u$ [m/s] | $v$ [m/s] | $w$ [m/s] | $T$ [K] |
|---|---|---|---|---|
| 0.0 | 0.00 | 0.000 | 0.00 | 300.00 |
| 0.5 | 23.84 | 0.010 | 65.49 | 299.35 |
| 1.0 | 47.78 | 0.040 | 131.27 | 295.19 |
| 2.0 | 96.35 | 0.168 | 264.73 | 275.90 |
| 3.0 | 145.85 | 0.408 | 400.73 | 240.87 |
| 4.0 | 194.94 | 0.796 | 535.60 | 189.28 |
| 6.0 | 263.32 | 1.957 | 723.47 | 70.04 |

At $\beta = 0$, $g$ and $f'$ satisfy the same equation, $(Cg')' + fg' = 0$, with the
same boundary values, so $g = f'$ and $u/U_e = w/W_e$ at every point: at $y = 2$ mm both are $0.3628$. The
same field comes from the command line, with `simbl init --equations fsc` edited to
these conditions (`mach_edge = 5.0`, `temp_edge = 60.0`, `psi_p = 70.0`, an
isothermal wall at 300 K), then `simbl run -c simbl_config.toml`, `simbl baseflow init`
and `simbl baseflow run -c simbl_baseflow.toml` next to `edge_state.json` and `grid.hdf5`.

See the [Similarity to Physical Coordinate Transform](../theory/similarity_to_physical_coordinate_transform/index.md)
theory page for definitions.

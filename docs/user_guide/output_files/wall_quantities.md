# Wall Quantities

A similarity solution fixes the skin friction, the heat transfer and the thicknesses at every
station up to a factor of $\sqrt{Re_x}$. `wall_quantities` returns them in that $x$-independent
form, and `simbl run` prints them and writes them to its output file, so they need not be
worked out by hand from $f''(0)$ and $\Theta'(0)$.
The quantities are defined and their similarity forms derived on the
[Wall Quantities](../../theory/wall_quantities.md) theory page.

=== "CLI"

    ```toml
    # simbl_config.toml: flat plate at Mach 4.82 on an isothermal wall at 300 K
    equations = "falkner_skan"

    [conditions]
    # edge Mach number M_e
    mach_edge = 4.82
    # edge temperature T_e [K]
    temp_edge = 79.6957
    # body the wall quantities are scaled for: planar or cone
    body = "planar"

    [wall]
    # wall boundary condition: adiabatic or isothermal
    type = "isothermal"
    # wall temperature T_w [K]
    temp_wall = 300.0
    ```

    ```bash
    simbl run
    ```

=== "Python"

    ```python
    from simbl import SimilarityInputs, solve_similarity, wall_quantities

    problem = SimilarityInputs(
        mach_edge=4.82, temp_edge=79.6957, wall_bc="isothermal", temp_wall=300.0
    )
    solution, info = solve_similarity(problem)
    quantities = wall_quantities(solution, problem)
    print(quantities.cf_sqrt_re_x, quantities.St_sqrt_re_x, quantities.r)
    ```

## What it returns

`wall_quantities` returns a `WallQuantities` record; `simbl run` prints the same values and
writes them under `metadata.wall_quantities` of its [output file](index.md). Every value
is in the $x$-independent form, with $Re_x = \rho_eU_ex/\mu_e$ and the chordwise $U_e$.

| Group | Fields | Theory |
|---|---|---|
| Wall state | `C_w` ($C_w = \rho_w\mu_w/(\rho_e\mu_e)$), `T_aw`, `theta_aw`, `r` | [definitions](../../theory/wall_quantities.md#definitions) |
| Skin friction | `cf_sqrt_re_x` $= c_f\sqrt{Re_x}$ | [similarity forms](../../theory/wall_quantities.md#similarity-forms) |
| Swept skin friction | `cf_x_sqrt_re_x`, `cf_z_sqrt_re_x` (`None` without sweep); `cf_sqrt_re_x` is then the resultant | [sweep](../../theory/wall_quantities.md#sweep) |
| Heat transfer | `q_w_h0e_sqrt_re_x`, `St_sqrt_re_x`, `reynolds_analogy` | [similarity forms](../../theory/wall_quantities.md#similarity-forms) |
| Thicknesses | `delta99_sqrt_re_x`, `displacement_thickness_sqrt_re_x`, `momentum_thickness_sqrt_re_x` | [similarity forms](../../theory/wall_quantities.md#similarity-forms) |
| Body | `body`: `planar` or `cone` | [sharp cone](../../theory/wall_quantities.md#sharp-cone) |

$T_{aw}$ is the wall temperature of the adiabatic solution at the same edge state and $\beta$.
On an isothermal wall, `wall_quantities` solves that case (with the solution's equations and
$\eta$ grid, or the `options` given); a solved one can be passed as `adiabatic=` instead. On an
adiabatic wall $St$ and $2St/c_f$ are undefined: they are `NaN` in Python and `null` in the JSON
output.

Select the cone with `body="cone"` (Python) or `body = "cone"` in `[conditions]` (config). It is
refused for $\beta \ne 0$ and for a swept solution. `simbl run` prints the swept resultant as
`c_f sqrt(Re_x), resultant`. Quantities along the edge streamline are not provided.

At a station of an edge distribution, `wall_quantities(..., xi_divisor=k)` takes the station's
divisor $k$ in place of the power-law one
([$\xi$ by quadrature](../../theory/similarity_to_physical_coordinate_transform/levy_lees.md#xi-by-quadrature)).

## Worked example

Flat plate, $M_e = 4.82$, $T_{0,e} = 450$ K ($T_e = 79.6957$ K), $Pr = 0.72$, $\gamma = 1.4$,
Sutherland's law for air:

=== "CLI"

    The configuration at the top of this page, for the 300 K wall:

    ```text
    $ simbl run
    ...
      Wall quantities (planar, Re_x = rho_e U_e x/mu_e):
        C_w                              = 0.898686
        c_f sqrt(Re_x)                   = 0.640636
        q_w sqrt(Re_x)/(rho_e U_e h_0e)  = -0.0817404
        St sqrt(Re_x)                    = 0.398898
        2 St/c_f                         = 1.24532
        T_aw [K]                         = 392.212
        r                                = 0.843944
        (delta_99/x) sqrt(Re_x)          = 12.3801
        (delta*/x) sqrt(Re_x)            = 9.30489
        (theta/x) sqrt(Re_x)             = 0.640582
    ```

    For the 100 K wall set `temp_wall = 100.0`; for the adiabatic wall set
    `type = "adiabatic"` and remove `temp_wall`.

=== "Python"

    ```python
    from simbl import SimilarityInputs, solve_similarity, wall_quantities

    mach_edge = 4.82
    temp_edge = 450.0 / (1.0 + 0.2 * mach_edge**2)
    for temp_wall in (300.0, 100.0, None):
        if temp_wall is None:
            problem = SimilarityInputs(mach_edge=mach_edge, temp_edge=temp_edge)
        else:
            problem = SimilarityInputs(
                mach_edge=mach_edge, temp_edge=temp_edge, wall_bc="isothermal", temp_wall=temp_wall
            )
        solution, info = solve_similarity(problem)
        quantities = wall_quantities(solution, problem)
        print(temp_wall, quantities)
    ```

| $T_w$ (K) | $C_w$ | $c_f\sqrt{Re_x}$ | $St\sqrt{Re_x}$ | $2St/c_f$ | $\frac{q_w\sqrt{Re_x}}{\rho_eU_eh_{0,e}}$ | $\frac{\delta_{99}}{x}\sqrt{Re_x}$ | $\frac{\delta^*}{x}\sqrt{Re_x}$ | $\frac{\theta}{x}\sqrt{Re_x}$ |
|---|---|---|---|---|---|---|---|---|
| 300 | 0.8987 | 0.6406 | 0.3989 | 1.2453 | −0.08174 | 12.380 | 9.305 | 0.6406 |
| 100 | 1.0121 | 0.6644 | 0.4127 | 1.2423 | −0.26799 | 8.044 | 4.896 | 0.6644 |
| adiabatic (392.2) | 0.8390 | 0.6293 | – | – | 0 | 14.194 | 11.154 | 0.6292 |

All three walls have $T_{aw} = 392.2$ K and $r = 0.8439$. Both isothermal walls are colder than
$T_{aw}$, so $q_w < 0$: heat flows from the gas into the wall. On a sharp cone (`body="cone"`)
the 300 K wall has $c_f\sqrt{Re_x} = 1.1096$, $St\sqrt{Re_x} = 0.6909$ and
$(\delta_{99}/x)\sqrt{Re_x} = 7.148$.

The output file holds the same values under `metadata.wall_quantities`
(see [Output Files](index.md)).

To get dimensional values at a station, multiply or divide by $\sqrt{Re_x}$: for example
$\tau_w = \tfrac12\rho_eU_e^2\,(c_f\sqrt{Re_x})/\sqrt{Re_x}$ and
$\delta_{99} = x\,(\delta_{99}/x\cdot\sqrt{Re_x})/\sqrt{Re_x}$.

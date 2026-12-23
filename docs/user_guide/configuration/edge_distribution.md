# Edge Distribution (Local Similarity)

On a real body (a blunt nose, an ogive, a ramp) the inviscid edge velocity is not a power law
of $x$. Local similarity treats each station along the body as its own similarity problem,
with the local edge Mach number $M_e$, edge temperature $T_e$, Hartree parameter $\beta$
and, on a swept wing, edge-streamline angle $\psi_p$. This page shows how to give simbl an
edge distribution along the surface, for example one read from an inviscid solution, and how
to solve it. How simbl forms the inputs and what the approximation assumes is derived on the
[Local Similarity Along A Body](../../theory/local_similarity.md) theory page.

Without an edge distribution nothing changes: `eta2y`, the base-flow mapping and
`simbl run` keep the power-law edge of [Map To Physical Space](../map_to_physical_space.md),
$\xi = \rho_e\mu_eU_er_w^{2j}x/(m+1+2j)$.

## Inputs

An edge distribution gives the edge state at stations $x_0 < x_1 < \dots < x_N$ along the
surface, at least four of them. The first station $x_0$ is where $\xi = 0$: the sharp leading
edge or the stagnation point. In Python it is built with `edge_distribution(x, uvel_edge, ...)`
and read from a CSV file with `read_edge_distribution(path, ...)`. The file has a header row
with the column names below, in any order; lines starting with `#` are comments. All values
are in SI units.

| Column | Symbol | |
|---|---|---|
| `x` | $x$ | distance along the surface [m], required |
| `uvel_edge` | $U_e$ | edge velocity [m/s], chordwise on a swept wing, required; $U_e(x_0) \ge 0$, $U_e > 0$ after $x_0$ |
| `dens_edge` | $\rho_e$ | edge density [kg/m³] |
| `visc_edge` | $\mu_e$ | edge viscosity [Pa s] |
| `temp_edge` | $T_e$ | edge temperature [K] |
| `pres_edge` | $p_e$ | edge pressure [Pa] |
| `xi` | $\xi$ | Levy–Lees $\xi$, replaces the quadrature; $\xi(x_0) = 0$ |
| `beta` | $\beta$ | Hartree parameter, replaces the differences below |
| `radius_wall` | $r_w$ | body radius [m] of a body of revolution ($j = 1$) |
| `wvel_edge` | $W_e$ | spanwise edge velocity [m/s] of an infinite swept wing |

Give $U_e$ with $\rho_e$ and $\mu_e$, or with $T_e$ and $p_e$, or with $\xi$ itself. The
missing edge values follow from $p_e = \rho_eRT_e$ and from the viscosity law,
$\mu_e = \mu(T_e)$ (the gas constant $R$, $\gamma$ and the viscosity model are arguments,
air by default). The Mach number needs $T_e$:

$$
\begin{aligned}
M_e &= \frac{Q_e}{\sqrt{\gamma RT_e}}, \\
Q_e^2 &= U_e^2 + W_e^2, \\
\tan\psi_p &= \frac{W_e}{U_e}.
\end{aligned}
$$

Without `wvel_edge`, $Q_e = U_e$ and $\psi_p = 0$. A body of revolution takes $x$ along the
meridian and $r_w$ as the distance of the wall from the axis (Mangler); `radius_wall` and
`wvel_edge` exclude each other.

## What simbl does

simbl forms $\xi$ at every station by a quadrature along the surface ([theory](../../theory/similarity_to_physical_coordinate_transform/levy_lees.md#xi-by-quadrature))
and the local $\beta$ by differences of $\ln U_e$ in $\ln\xi$ ([theory](../../theory/local_similarity.md#the-local-beta)),
unless the file gives them in the `xi` and `beta` columns. Each station is then solved as a
similarity problem of its own, starting from the wall values of the previous station.
`wall_quantities(..., xi_divisor=k)` gives the wall quantities of a station with its divisor
$k = \xi_x(x - x_0)/\xi$ ([theory](../../theory/similarity_to_physical_coordinate_transform/levy_lees.md#xi-by-quadrature)), with $Re_x = \rho_eU_e(x - x_0)/\mu_e$.

## Limits

- $\xi$ is exact for a power-law edge and second order for a smooth one ([theory](../../theory/similarity_to_physical_coordinate_transform/levy_lees.md#xi-by-quadrature)).
- $\beta$ is least accurate at the first stations after a sharp leading edge; give it there in
  the `beta` column ([theory](../../theory/local_similarity.md#bias-next-to-a-sharp-leading-edge)).
- simbl does not smooth the samples, and $\beta$ from noisy data (relative noise of $10^{-4}$ or
  more) is not usable: smooth $U_e$ or give `beta` ([theory](../../theory/local_similarity.md#noisy-data)).
- A stagnation point has $M_e = 0$, which `SimilarityInputs` does not accept: `simbl run` skips
  that station and lists it ([theory](../../theory/local_similarity.md#the-first-station)).
- Local similarity needs $\beta$, $M_e$ and the wall temperature to change slowly along the
  surface; it is least reliable approaching separation and after a change of the wall
  temperature ([theory](../../theory/local_similarity.md#what-local-similarity-assumes)).
- simbl uses the stations as given: it does not interpolate between them. `eta2y` and the
  base-flow mapping need $x$ to be a station (to $10^{-9}$ of the distribution's length).

## Worked Example

The example writes an edge distribution for an isentropic expansion after a sharp leading edge
(perfect-gas air with $T_0 = 600$ K and $p_0 = 5$ bar, $U_e = 700[1 + 0.1\tanh((x - 0.25)/0.1)]$
m/s on 21 stations clustered at the leading edge, $x$ rounded to 0.1 mm), then solves an adiabatic wall at each
station, starting each solve from the wall values of the previous one.

=== "CLI"

    With `edge_distribution.csv` written by the script of the Python tab, a config with an
    `[edge_distribution]` table and no `[conditions]` solves every station. Without `gas_constant` in `[edge_distribution]`, the gas
    constant of the edge gas is that of air, $R = R^*/M_0 = 287.0531$ J/(kg K), taken from
    gas-models, the value the script used:

    ```toml
    # equation family: falkner_skan or falkner_skan_cooke
    equations = "falkner_skan"

    [edge_distribution]
    # edge-distribution CSV file, relative to this config file
    file = "edge_distribution.csv"

    [numerics]
    # outer end of the eta grid
    eta_max = 10.0
    # number of eta grid points
    n_points = 1001

    [output]
    # output file; station i is written to simbl_<i>.json
    filename = "simbl.json"
    ```

    `simbl run -c simbl_config.toml` writes `simbl_000.json` to `simbl_020.json`, one per station,
    each with its station ($x$, $\xi$, $\beta$, $M_e$, $T_e$, $\psi_p$, $k$) in the metadata, and the
    table `simbl_stations.csv` with the inputs, the status and the wall values of every station. A
    station whose solve does not converge gets no file; the run writes the others, names the
    failed stations in one `error:` line and exits with code 1. The
    gas and the viscosity come from `[gas]` and `[viscosity]`. With
    `equations = "falkner_skan_cooke"` the file needs `wvel_edge`.
    `simbl eta2y simbl_012.json --x 0.1816 --edge-distribution edge_distribution.csv --equations falkner_skan`
    maps the profile of the station at $x = 0.1816$ m.

=== "Python"

    ```python
    """Local similarity along a body from an edge distribution."""

    import numpy as np
    from gas_models.constants import R_AIR

    from simbl import SimilarityInputs, SolverOptions, eta2y, solve_similarity, wall_quantities
    from simbl.transform import local_similarity_inputs, read_edge_distribution

    # edge of an isentropic expansion after a sharp leading edge (perfect-gas air,
    # T_0 = 600 K, p_0 = 5 bar), 21 stations clustered at the leading edge; the gas constant
    # of air R = R*/M_0 from gas-models
    gamma = 1.4
    gas_constant = R_AIR
    heat_capacity = gamma * gas_constant / (gamma - 1.0)
    parameter = np.linspace(0.0, 1.0, 21)
    x = np.round(0.5 * np.expm1(2.0 * parameter) / np.expm1(2.0), 4)
    uvel_edge = 700.0 * (1.0 + 0.1 * np.tanh((x - 0.25) / 0.1))
    temp_edge = 600.0 - uvel_edge**2 / (2.0 * heat_capacity)
    pres_edge = 5.0e5 * (temp_edge / 600.0) ** (gamma / (gamma - 1.0))

    # write it as an edge-distribution file
    table = np.column_stack((x, uvel_edge, temp_edge, pres_edge))
    np.savetxt(
        "edge_distribution.csv",
        table,
        delimiter=",",
        header="x,uvel_edge,temp_edge,pres_edge",
        comments="",
    )

    # xi by quadrature and the local beta, then the inputs of each station
    edge = read_edge_distribution("edge_distribution.csv", gamma=gamma, gas_constant=gas_constant)
    stations = local_similarity_inputs(edge)

    # march: each station starts from the wall values of the previous one
    options = SolverOptions(eta_max=10.0, n_points=1001)
    guesses = {}
    print("    x [m]      beta     M_e    T_e [K]  f''(0)  T_aw/T_e  c_f sqrt(Re_x)  delta_99 [mm]")
    for index in range(edge.x.size):
        problem = SimilarityInputs(
            mach_edge=float(stations.mach_edge[index]),
            temp_edge=float(stations.temp_edge[index]),
            beta=float(stations.beta[index]),
            gamma=gamma,
        )
        solution, info = solve_similarity(problem, options, **guesses)
        assert info.converged
        guesses = {
            "initial_fpp": float(solution.fpp[0]),
            "initial_theta_wall": float(solution.theta[0]),
        }

        # wall quantities with the station's k = rho_e mu_e U_e x / xi
        quantities = wall_quantities(solution, problem, xi_divisor=float(stations.xi_divisor[index]))

        # boundary-layer thickness from y(eta) with the station's xi (not at x_0, where xi = 0)
        delta_99 = 0.0
        if index > 0:
            y = eta2y(
                solution.eta, solution.theta, float(edge.x[index]), equations="falkner_skan", edge=edge
            )
            delta_99 = float(np.interp(0.99, solution.fp, y))
        if index % 4 == 0:
            print(
                f"{edge.x[index]:9.4f}  {stations.beta[index]:8.4f}  {stations.mach_edge[index]:6.3f}  "
                f"{stations.temp_edge[index]:7.2f}  {solution.fpp[0]:6.4f}  {solution.theta[0]:8.4f}  "
                f"{quantities.cf_sqrt_re_x:14.4f}  {1e3 * delta_99:13.4f}"
            )
    ```

    It prints every fourth station:

    ```text
        x [m]      beta     M_e    T_e [K]  f''(0)  T_aw/T_e  c_f sqrt(Re_x)  delta_99 [mm]
       0.0000    0.0000   1.570   401.89  0.5034    1.4169          0.6385         0.0000
       0.0385    0.0051   1.574   401.21  0.5136    1.4188          0.6506         0.2093
       0.0959    0.0377   1.589   398.61  0.5750    1.4255          0.7240         0.3219
       0.1816    0.2788   1.675   384.26  0.9293    1.4632          1.1263         0.3859
       0.3094    0.5810   2.026   329.47  1.3392    1.6642          1.3596         0.5418
       0.5000    0.0169   2.194   305.65  0.5668    1.8113          0.5527         1.1899
    ```

## Base-Flow Mapping

`simbl baseflow run` takes the distribution with `edge_distribution = "edge_distribution.csv"`
in `[baseflow]`. Every grid station must then be a station of the distribution after $x_0$,
and its edge state, $\xi$ and $\beta$ are those of the distribution. `solution_input` is the
list of the station files of `simbl run` (each matched to its station by $x$), or one profile,
used at every station. The edge FlowState gives the gas and the transport model. The
wall-normal velocity carries the change of $\rho_e$ along the surface
([derivation](../../theory/similarity_to_physical_coordinate_transform/levy_lees.md#wall-normal-velocity)):
from the `dens_edge` column when the file has one, so that an edge that is not isentropic (a blunt
body whose boundary layer swallows the entropy layer) is mapped with its own density, and from the
isentropic relation otherwise. A body of revolution is not mapped (the Mangler geometry transform
of the mapping is not implemented).

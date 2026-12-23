"""Run command for the simbl CLI."""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import math
import warnings
from pathlib import Path
from typing import Annotated

import typer

# --------------------------------------------------
# default file names
# --------------------------------------------------
DEFAULT_CONFIG = Path("simbl_config.toml")


# --------------------------------------------------
# run command: load config, apply overrides, run solver
#
# simbl run takes an optional config file (--config / -c, default simbl_config.toml),
# and optional cli overrides for config values
# --------------------------------------------------
def cmd_run(
    config: Annotated[
        Path,
        typer.Option("--config", "-c", help="TOML configuration file."),
    ] = DEFAULT_CONFIG,
    # --------------------------------------------------
    # optional cli overrides (applied on top of config file values)
    # --------------------------------------------------
    mach: Annotated[
        float | None,
        typer.Option("--mach", "-m", help="Edge Mach number."),
    ] = None,
    temp_edge: Annotated[
        float | None,
        typer.Option("--temp-edge", help="Edge temperature [K]."),
    ] = None,
    beta: Annotated[
        float | None,
        typer.Option("--beta", "-b", help="Falkner-Skan pressure gradient parameter."),
    ] = None,
    wall: Annotated[
        str | None,
        typer.Option("--wall", "-w", help="Wall BC: adiabatic or isothermal."),
    ] = None,
    temp_wall: Annotated[
        float | None,
        typer.Option("--temp-wall", help="Wall temperature [K] (isothermal only)."),
    ] = None,
    equations: Annotated[
        str | None,
        typer.Option(
            "--equations", help="Governing equations: falkner_skan or falkner_skan_cooke."
        ),
    ] = None,
    eta_max: Annotated[
        float | None,
        typer.Option("--eta-max", help="Maximum similarity coordinate."),
    ] = None,
    n_points: Annotated[
        int | None,
        typer.Option("--n-points", help="Number of grid points."),
    ] = None,
    # --------------------------------------------------
    # output options
    # --------------------------------------------------
    output: Annotated[
        Path | None,
        typer.Option("--output", "-o", help="Override the configured output file."),
    ] = None,
    quiet: Annotated[
        bool,
        typer.Option("--quiet", "-q", help="Suppress console output."),
    ] = False,
) -> None:
    """Solve the similarity boundary layer equations.

    Examples:

        simbl run

        simbl run -c config.toml --mach 6.0

        simbl run -c config.toml --output one_off_result.json
    """

    # load necessary functions and classes for config handling and solving
    from simbl.config.config_ops import config_load, config_to_inputs
    from simbl.config.schema import SolverConfig
    from simbl.io import write
    from simbl.solver import solve_similarity
    from simbl.solver.wall_quantities import wall_quantities

    # load config file

    # if the config file does not exist, print an error and exit
    config_path = config
    if not config_path.exists():
        typer.echo(
            f"error: config file not found: {config_path} "
            "(generate one with `simbl init`, or pass one with --config)",
            err=True,
        )
        raise typer.Exit(1)

    # try to load the config file, catch any exceptions and print an error message
    try:
        cfg = config_load(config_path)
    except Exception as error:
        typer.echo(f"error: parsing {config_path}: {error}", err=True)
        raise typer.Exit(1) from None

    # an edge distribution gives the conditions of each station: no condition overrides
    condition_overrides = (mach, temp_edge, beta)
    if cfg.edge_distribution is not None and any(
        value is not None for value in condition_overrides
    ):
        typer.echo(
            "error: --mach, --temp-edge and --beta do not apply to an [edge_distribution], "
            "which gives the conditions of each station",
            err=True,
        )
        raise typer.Exit(1)

    # apply cli overrides

    # convert cfg pydantic model to dict to more easily apply overrides
    cfg_dict = cfg.model_dump()
    if mach is not None:
        cfg_dict["conditions"]["mach_edge"] = mach
    if temp_edge is not None:
        cfg_dict["conditions"]["temp_edge"] = temp_edge
    if beta is not None:
        cfg_dict["conditions"]["beta"] = beta
    if wall is not None:
        cfg_dict["wall"]["type"] = wall
    if temp_wall is not None:
        cfg_dict["wall"]["temp_wall"] = temp_wall
    if equations is not None:
        cfg_dict["equations"] = equations
    if eta_max is not None:
        cfg_dict["numerics"]["eta_max"] = eta_max
    if n_points is not None:
        cfg_dict["numerics"]["n_points"] = n_points

    # validate the config with the cli overrides applied

    # to catch any errors in the overrides
    try:
        # provide dict to pydantic model
        # ** to unpack the dict into keyword arguments
        cfg = SolverConfig(**cfg_dict)
    except Exception as error:
        typer.echo(f"error: invalid configuration: {error}", err=True)
        raise typer.Exit(1) from None

    # resolve explicit CLI output from the working directory and configured
    # output relative to the configuration file
    if output is not None:
        output_path = output
    else:
        output_path = Path(cfg.output.filename)
        if not output_path.is_absolute():
            output_path = config_path.parent / output_path

    # an edge distribution: local similarity at each of its stations, one output file each
    if cfg.edge_distribution is not None:
        _run_edge_distribution(cfg, config_path, output_path, quiet)
        return

    # convert validated config to solver inputs and run
    # the config is split up into problem specification and solver options for user convenience
    problem, options = config_to_inputs(cfg)

    # run the solver; its Python warnings are recorded and reported below as CLI lines
    with warnings.catch_warnings(record=True) as solver_warnings:
        warnings.simplefilter("always")
        try:
            sol, info = solve_similarity(problem, options)
        except Exception as error:
            typer.echo(f"error: solver: {error}", err=True)
            raise typer.Exit(1) from None

    # a solve that did not converge: one error line, no output file
    if not info.converged:
        typer.echo(f"error: {_failure_text(info)}; no output written", err=True)
        raise typer.Exit(1)

    # warnings of the converged solve, one line each
    for record in solver_warnings:
        typer.echo(f"warning: {record.message}", err=True)

    # compute the engineering wall quantities; the adiabatic solve for T_aw of an
    # isothermal wall uses the same options
    quantities = None
    try:
        quantities = wall_quantities(sol, problem, body=cfg.conditions.body, options=options)
    except Exception as error:
        typer.echo(f"warning: wall quantities not computed: {error}", err=True)

    # print summary to console

    if not quiet:
        typer.echo(f"Mach = {problem.mach_edge}, beta = {problem.beta}, wall = {problem.wall_bc}")
        typer.echo(f"  f''(0) = {sol.fpp[0]:.6f}")
        typer.echo(f"  theta(0)  = {sol.theta[0]:.6f}")
        typer.echo(f"  theta'(0) = {sol.thetap[0]:.6f}")
        # g'(0) is only present for Falkner-Skan-Cooke solutions
        if hasattr(sol, "gp"):
            typer.echo(f"  g'(0)  = {sol.gp[0]:.6f}")
        typer.echo(
            f"  Converged: {info.converged} ({info.iterations} iterations, stop: {info.stop_reason})"
        )
        # report the continuation legs when the solve continued from a case it could solve directly
        if info.continuation is not None:
            leg_texts = []
            for leg in info.continuation:
                leg_texts.append(f"{leg['parameter']} {leg['start']:.4g} -> {leg['reached']:.4g}")
            legs = ", ".join(leg_texts)
            typer.echo(f"  Continued: {legs}")
        # report how a solution with beta < 0 was placed on the branch connected to beta = 0
        if info.branch is not None:
            if info.branch["check"] == "continuation":
                branch_text = "connected to beta = 0 (reached by continuation)"
            elif info.branch["connected"]:
                branch_text = (
                    f"connected to beta = 0 (confirmed by the {info.branch['confirmed_by']} path)"
                )
            else:
                branch_text = "direct solution on another branch, replaced by the connected one"
            typer.echo(f"  Branch: {branch_text}")

        # wall quantities: one line each, the swept c_f components only for a swept solution
        if quantities is not None:
            _echo_wall_quantities(quantities)

    # write output file

    try:
        write(
            sol,
            output_path,
            problem=problem,
            solver_options=options,
            shooting_result=info,
            wall_quantities=quantities,
        )
    except Exception as error:
        typer.echo(f"Error writing output: {error}", err=True)
        raise typer.Exit(1) from None
    if not quiet:
        typer.echo(f"  Output: {output_path}")


# --------------------------------------------------
# run command helpers
# --------------------------------------------------
def _run_edge_distribution(cfg, config_path: Path, output_path: Path, quiet: bool) -> None:
    """Solve local similarity at each station of an edge distribution and write one file per station.

    Station i is written to ``<stem>_<i><suffix>`` next to the configured output, with its
    station (x, xi, beta, ...) in the metadata, and every station to ``<stem>_stations.csv``.
    Each solve starts from the wall values of the last converged station. A station whose
    inputs simbl cannot solve (M_e = 0 at a stagnation point, psi_p = 90 deg at an attachment
    line) is skipped and listed. A station whose solve does not converge gets no file; the
    command writes the converged stations and the station table, then ends with one error
    line that names the failed stations and exit code 1.

    Args:
        cfg: Validated solver configuration with an [edge_distribution].
        config_path: Config file; the distribution file is relative to its folder.
        output_path: Configured output file, the pattern of the station files.
        quiet: Suppress console output.
    """

    from simbl.config.config_ops import (
        config_to_options,
        config_to_station_inputs,
        config_viscosity_kwargs,
    )
    from simbl.io import write
    from simbl.solver import solve_similarity
    from simbl.solver.wall_quantities import wall_quantities
    from simbl.transform.edge_distribution import local_similarity_inputs, read_edge_distribution

    # read the edge distribution with the gas and viscosity of the config
    distribution_path = Path(cfg.edge_distribution.file)
    if not distribution_path.is_absolute():
        distribution_path = config_path.parent / distribution_path
    try:
        distribution = read_edge_distribution(
            distribution_path,
            gamma=cfg.gas.gamma,
            gas_constant=cfg.edge_distribution.gas_constant,
            viscosity_model=cfg.viscosity.model,
            viscosity_model_kwargs=config_viscosity_kwargs(cfg) or None,
        )
        stations = local_similarity_inputs(distribution)
    except Exception as error:
        typer.echo(f"error: edge distribution {distribution_path}: {error}", err=True)
        raise typer.Exit(1) from None

    # the swept branch needs the spanwise W_e, the planar branch has none
    swept = cfg.equations == "falkner_skan_cooke"
    if swept and distribution.wvel_edge is None:
        typer.echo(
            "error: falkner_skan_cooke needs the column wvel_edge in the edge distribution",
            err=True,
        )
        raise typer.Exit(1)
    if not swept and distribution.wvel_edge is not None:
        typer.echo(
            'error: the edge distribution has wvel_edge: use equations = "falkner_skan_cooke"',
            err=True,
        )
        raise typer.Exit(1)

    # solve each station, starting from the wall values of the last converged one
    options = config_to_options(cfg)
    n_stations = stations.x.size
    n_digits = max(3, len(str(n_stations - 1)))
    rows = []
    previous_solution = None
    failed_stations = []
    n_written = 0
    n_skipped = 0
    for index in range(n_stations):
        # station record, stored with the solution and in the station table
        station = {
            "index": index,
            "x": float(stations.x[index]),
            "xi": float(stations.xi[index]),
            "beta": float(stations.beta[index]),
            "mach_edge": float(stations.mach_edge[index]),
            "temp_edge": float(stations.temp_edge[index]),
            "psi_p": float(stations.psi_p[index]),
            "xi_divisor": float(stations.xi_divisor[index]),
        }
        station_path = output_path.with_name(
            f"{output_path.stem}_{index:0{n_digits}d}{output_path.suffix}"
        )
        row = dict(station)
        row.update(
            {
                "status": "",
                "fpp_wall": "",
                "theta_wall": "",
                "thetap_wall": "",
                "gp_wall": "",
                "file": "",
            }
        )

        # inputs of the station; a station simbl cannot solve is skipped
        try:
            problem = config_to_station_inputs(
                cfg,
                mach_edge=station["mach_edge"],
                temp_edge=station["temp_edge"],
                beta=station["beta"],
                psi_p=station["psi_p"],
            )
        except ValueError as error:
            row["status"] = f"skipped: {error}"
            rows.append(row)
            n_skipped += 1
            continue

        # solve from the previous station's wall values; the solver's Python warnings are
        # recorded, so that a failed station is reported once, in the error line at the end
        guesses = _previous_station_guesses(previous_solution, problem.wall_bc, swept)
        with warnings.catch_warnings(record=True) as solver_warnings:
            warnings.simplefilter("always")
            try:
                solution, info = solve_similarity(problem, options, **guesses)
            except Exception as error:
                row["status"] = f"failed: {error}"
                rows.append(row)
                failed_stations.append(index)
                continue

        # a station that did not converge gets no file
        if not info.converged:
            row["status"] = f"not converged: {_failure_text(info)}"
            rows.append(row)
            failed_stations.append(index)
            continue

        # warnings of the converged solve, one line each
        for record in solver_warnings:
            typer.echo(f"warning: station {index}: {record.message}", err=True)

        # wall quantities with the station's xi divisor k
        previous_solution = solution
        row["status"] = "converged"
        quantities = None
        try:
            quantities = wall_quantities(
                solution, problem, options=options, xi_divisor=station["xi_divisor"]
            )
        except Exception as error:
            typer.echo(f"warning: station {index}: wall quantities not computed: {error}", err=True)

        # write the station's solution
        write(
            solution,
            station_path,
            problem=problem,
            solver_options=options,
            shooting_result=info,
            wall_quantities=quantities,
            station=station,
        )
        row["fpp_wall"] = float(solution.fpp[0])
        row["theta_wall"] = float(solution.theta[0])
        row["thetap_wall"] = float(solution.thetap[0])
        if swept:
            row["gp_wall"] = float(solution.gp[0])
        row["file"] = station_path.name
        rows.append(row)
        n_written += 1

    # write the station table
    table_path = output_path.with_name(f"{output_path.stem}_stations.csv")
    _write_station_table(table_path, rows)

    # print summary to console
    if not quiet:
        typer.echo(
            f"Edge distribution: {distribution_path} ({n_stations} stations, xi by {distribution.xi_source}, beta by {distribution.beta_source})"
        )
        for row in rows:
            typer.echo(
                f"  {row['index']:{n_digits}d}  x = {row['x']:.6g}  beta = {row['beta']:.6g}  "
                f"M_e = {row['mach_edge']:.6g}  T_e = {row['temp_edge']:.6g}  psi_p = {row['psi_p']:.6g}  {row['status']}"
            )
        typer.echo(f"  Stations: {table_path}")
    if n_skipped:
        typer.echo(f"warning: {n_skipped} station(s) skipped; see {table_path}", err=True)
    if failed_stations:
        failed_list = ", ".join(str(index) for index in failed_stations)
        typer.echo(
            f"error: station(s) {failed_list} did not converge; {n_written} of {n_stations} "
            f"written; see {table_path}",
            err=True,
        )
        raise typer.Exit(1)


def _failure_text(info) -> str:
    """Describe a solve that did not converge in one phrase.

    Args:
        info: Convergence record of the solve (ShootingResult).

    Returns:
        Why the solve stopped, for the error line.
    """

    # the time cap is a setting of [numerics], every other reason is the solver's stop reason
    if info.timed_out:
        text = "solve stopped by the max_solve_time cap in [numerics] before it converged"
    else:
        text = f"solve did not converge (stop reason: {info.stop_reason})"

    return text


def _previous_station_guesses(previous_solution, wall_bc: str, swept: bool) -> dict[str, float]:
    """Wall values of the previous station as the guesses of the next solve (none at the first)."""

    # no converged station yet: the solver's default guesses
    guesses: dict[str, float] = {}
    if previous_solution is not None:
        guesses["initial_fpp"] = float(previous_solution.fpp[0])

        # the temperature unknown at the wall: theta(0) when adiabatic, theta'(0) when isothermal
        if wall_bc == "adiabatic":
            guesses["initial_theta_wall"] = float(previous_solution.theta[0])
        else:
            guesses["initial_thetap_wall"] = float(previous_solution.thetap[0])

        # crossflow wall gradient of the swept branch
        if swept:
            guesses["initial_gp"] = float(previous_solution.gp[0])

    return guesses


def _write_station_table(table_path: Path, rows: list[dict]) -> None:
    """Write the station table of an edge-distribution run as CSV."""

    import csv

    # one row per station, in the order of the distribution
    columns = list(rows[0])
    table_path.parent.mkdir(parents=True, exist_ok=True)
    with table_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def _echo_wall_quantities(quantities) -> None:
    """Print the wall quantities block of the run summary."""

    # with sweep, c_f is the resultant of the chordwise and spanwise wall shear, the c_f of 2 St/c_f
    if quantities.cf_x_sqrt_re_x is None:
        cf_label = "c_f sqrt(Re_x)"
    else:
        cf_label = "c_f sqrt(Re_x), resultant"

    # label and value of each line; None is a quantity this case does not have
    lines = [
        ("C_w", quantities.C_w),
        (cf_label, quantities.cf_sqrt_re_x),
        ("c_f,x sqrt(Re_x)", quantities.cf_x_sqrt_re_x),
        ("c_f,z sqrt(Re_x)", quantities.cf_z_sqrt_re_x),
        ("q_w sqrt(Re_x)/(rho_e U_e h_0e)", quantities.q_w_h0e_sqrt_re_x),
        ("St sqrt(Re_x)", quantities.St_sqrt_re_x),
        ("2 St/c_f", quantities.reynolds_analogy),
        ("T_aw [K]", quantities.T_aw),
        ("r", quantities.r),
        ("(delta_99/x) sqrt(Re_x)", quantities.delta99_sqrt_re_x),
        ("(delta*/x) sqrt(Re_x)", quantities.displacement_thickness_sqrt_re_x),
        ("(theta/x) sqrt(Re_x)", quantities.momentum_thickness_sqrt_re_x),
    ]

    # print; St and 2 St/c_f are NaN on an adiabatic wall
    typer.echo(f"  Wall quantities ({quantities.body}, Re_x = rho_e U_e x/mu_e):")
    for label, value in lines:
        if value is None:
            continue
        if math.isnan(value):
            value_text = "undefined (adiabatic wall)"
        else:
            value_text = f"{value:.6g}"
        typer.echo(f"    {label:32s} = {value_text}")

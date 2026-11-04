"""Run command for the simbl CLI."""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

from pathlib import Path
from typing import Annotated

try:
    import typer
except ImportError as exc:  # pragma: no cover
    raise ImportError(
        "The simbl CLI requires typer. Install it with: pip install similarity-bl[cli]"
    ) from exc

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

        simbl run -c config.toml --output one_off_result.dat
    """

    # load necessary functions and classes for config handling and solving
    from simbl.config.config_ops import config_load, config_to_inputs
    from simbl.config.schema import SolverConfig
    from simbl.io import write
    from simbl.solver import solve_similarity

    # --------------------------------------------------
    # load config file
    # --------------------------------------------------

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

    # --------------------------------------------------
    # apply cli overrides
    # --------------------------------------------------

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

    # --------------------------------------------------
    # validate the config with the cli overrides applied
    # --------------------------------------------------

    # to catch any errors in the overrides
    try:
        # provide dict to pydantic model
        # ** to unpack the dict into keyword arguments
        cfg = SolverConfig(**cfg_dict)
    except Exception as error:
        typer.echo(f"error: invalid configuration: {error}", err=True)
        raise typer.Exit(1) from None

    # convert validated config to solver inputs and run
    # the config is split up into problem specification and solver options for user convenience
    problem, options = config_to_inputs(cfg)

    # resolve explicit CLI output from the working directory and configured
    # output relative to the configuration file
    if output is not None:
        output_path = output
    else:
        output_path = Path(cfg.output.filename)
        if not output_path.is_absolute():
            output_path = config_path.parent / output_path

    # --------------------------------------------------
    # run the solver
    # --------------------------------------------------

    try:
        sol, info = solve_similarity(problem, options)
    except Exception as error:
        typer.echo(f"error: solver: {error}", err=True)
        raise typer.Exit(1) from None

    # --------------------------------------------------
    # print summary to console
    # --------------------------------------------------

    if not quiet:
        typer.echo(f"Mach = {problem.mach_edge}, beta = {problem.beta}, wall = {problem.wall_bc}")
        typer.echo(f"  f''(0) = {sol.fpp[0]:.6f}")
        typer.echo(f"  tau(0)   = {sol.tau[0]:.6f}")
        typer.echo(f"  tau'(0)  = {sol.taup[0]:.6f}")
        # g'(0) is only present for Falkner-Skan-Cooke solutions
        if hasattr(sol, "gp"):
            typer.echo(f"  g'(0)  = {sol.gp[0]:.6f}")
        typer.echo(f"  Converged: {info.converged} ({info.iterations} iterations)")
        if info.timed_out:
            typer.echo(
                "warning: solve timed out - increase max_solve_time in [numerics] if this case should converge",
                err=True,
            )
        elif not info.converged:
            typer.echo("warning: solve did not converge", err=True)

    # --------------------------------------------------
    # write output file
    # --------------------------------------------------

    try:
        write(
            sol,
            output_path,
            problem=problem,
            solver_options=options,
            shooting_result=info,
        )
    except Exception as error:
        typer.echo(f"Error writing output: {error}", err=True)
        raise typer.Exit(1) from None
    if not quiet:
        typer.echo(f"  Output: {output_path}")

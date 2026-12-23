"""Eta-to-physical-y command for the simbl CLI."""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import sys
from pathlib import Path
from typing import Annotated

import numpy as np
import typer
from gas_models.constants import R_AIR


# --------------------------------------------------
# eta2y command: map similarity coordinate to physical wall-normal coordinate
# --------------------------------------------------
def cmd_eta2y(
    profile: Annotated[
        Path,
        typer.Argument(help="simbl JSON solution (the output of simbl run)."),
    ],
    x: Annotated[
        float,
        typer.Option(
            "--x", help="Streamwise station location in meters (a station of --edge-distribution)."
        ),
    ],
    dens_edge: Annotated[
        float | None,
        typer.Option("--dens-edge", help="Dimensional edge density (power-law edge)."),
    ] = None,
    uvel_edge: Annotated[
        float | None,
        typer.Option("--uvel-edge", help="Dimensional edge streamwise velocity (power-law edge)."),
    ] = None,
    visc_edge: Annotated[
        float | None,
        typer.Option("--visc-edge", help="Dimensional edge dynamic viscosity (power-law edge)."),
    ] = None,
    beta: Annotated[
        float,
        typer.Option("--beta", help="Hartree pressure-gradient parameter."),
    ] = 0.0,
    body: Annotated[
        str,
        typer.Option(
            "--body", help="Body shape: planar (flat plate, wedge) or cone (sharp cone, beta = 0)."
        ),
    ] = "planar",
    output: Annotated[
        Path | None,
        typer.Option("--output", "-o", help="Output table path. Prints to stdout if omitted."),
    ] = None,
    equations: Annotated[
        str | None,
        typer.Option("--equations", help="Equation family used when --transform is omitted."),
    ] = None,
    transform: Annotated[
        str | None,
        typer.Option("--transform", help="Transform name: levy_lees (the only transform)."),
    ] = None,
    edge_distribution: Annotated[
        Path | None,
        typer.Option(
            "--edge-distribution",
            help="Edge-distribution CSV (x, uvel_edge, ...): xi by quadrature, replaces the edge options, --beta and --body.",
        ),
    ] = None,
    gamma: Annotated[
        float,
        typer.Option(
            "--gamma", help="Ratio of specific heats of the edge gas (--edge-distribution)."
        ),
    ] = 1.4,
    gas_constant: Annotated[
        float,
        typer.Option(
            "--gas-constant",
            help="Gas constant R [J/(kg K)] of the edge gas (--edge-distribution).",
        ),
    ] = R_AIR,
    viscosity_model: Annotated[
        str,
        typer.Option(
            "--viscosity-model",
            help="Viscosity model for mu_e = mu(T_e) when the distribution has no visc_edge.",
        ),
    ] = "sutherland",
) -> None:
    """Map eta to physical y using a similarity coordinate transform.

    The edge is a power law (--dens-edge, --uvel-edge, --visc-edge, --beta, --body) or an
    edge distribution along the body (--edge-distribution), with x one of its stations.
    """

    # load reader and transform helpers only when the command runs
    from simbl.io import read
    from simbl.transform import eta2y, read_edge_distribution

    # read the edge distribution, if one is given
    edge = None
    if edge_distribution is not None:
        try:
            edge = read_edge_distribution(
                edge_distribution,
                gamma=gamma,
                gas_constant=gas_constant,
                viscosity_model=viscosity_model,
            )
        except Exception as error:
            typer.echo(f"error: edge distribution {edge_distribution}: {error}", err=True)
            raise typer.Exit(1) from None

    # read eta and theta = T/T_e from the JSON solution
    try:
        solution = read(profile)
    except Exception as error:
        typer.echo(f"error: profile {profile}: {error}", err=True)
        raise typer.Exit(1) from None
    eta = solution.eta
    theta = solution.theta

    # compute physical wall-normal coordinate
    try:
        y = eta2y(
            eta=eta,
            theta=theta,
            x=x,
            dens_edge=dens_edge,
            uvel_edge=uvel_edge,
            visc_edge=visc_edge,
            beta=beta,
            body=body,
            transform=transform,
            equations=equations,
            edge=edge,
        )
    except ValueError as error:
        typer.echo(f"Error mapping eta to y: {error}", err=True)
        raise typer.Exit(1) from None

    # write eta/y table to file or stdout
    try:
        _write_eta2y_output(output=output, eta=eta, y=y)
    except Exception as error:
        typer.echo(f"Error writing eta2y output: {error}", err=True)
        raise typer.Exit(1) from None

    # report output path when a file was written
    if output is not None:
        typer.echo(f"Wrote: {output}")


# --------------------------------------------------
# eta2y command helpers
# --------------------------------------------------
def _write_eta2y_output(output: Path | None, eta: np.ndarray, y: np.ndarray) -> None:
    """Write eta/y table to a file or stdout.

    Args:
        output: Output path, or None to print to stdout.
        eta: Similarity coordinate array.
        y: Physical wall-normal coordinate array.
    """

    # build output table
    table = np.column_stack((eta, y))

    # write to stdout when no output path is requested
    if output is None:
        np.savetxt(sys.stdout, table, header="eta y", comments="# ")
        return

    # write to requested output path
    output.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(output, table, header="eta y", comments="# ")

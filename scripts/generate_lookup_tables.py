"""Generate the Falkner-Skan lookup tables of initial guesses

Writes, in src/simbl/data/:
    lookup_fs_adiabatic.json   keys (mach, beta, temp_edge),  values (fpp_wall, theta_aw)
    lookup_fs_isothermal.json  keys (mach, beta, theta_wall), values (fpp_wall, thetap_wall)
and, for each, a *_failed.json with the grid points that have no converged solution.

Every entry is a converged simbl solution (Pr = 0.72, gamma = 1.4, Sutherland, default
SolverOptions, no time limit). For each (mach, temp_edge) of the adiabatic grid, and each
(mach, theta_wall) of the isothermal grid (at T_EDGE_ISOTHERMAL), the solver starts at
beta = 0 and goes up to 1 and down to -0.15 from the previous converged point, passing its
wall values and profile as the starting point. Each solve may continue on its own
(SolverOptions.continuation) when that start does not converge. A point that does not converge
is not stored: it goes to the failed file, and the chain goes on from the last converged point.

Usage:
    python scripts/generate_lookup_tables.py [--output-dir DIR] [--workers N] [--tables adiabatic isothermal]
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import argparse
import json
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from simbl import SimilarityInputs, solve_similarity
from simbl.solver.options import SolverOptions

# --------------------------------------------------
# table grids
# --------------------------------------------------
MACH = [0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0]
TEMP_EDGE = [55.0, 100.0, 200.0, 300.0, 500.0]
BETA_UP = [0.0, 0.1, 0.2, 0.33, 0.5, 0.75, 1.0]
BETA_DOWN = [0.0, -0.05, -0.1, -0.15]
# isothermal grid: Theta_w = T_w/T_e at one edge temperature
THETA_WALL = [0.2, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0]
T_EDGE_ISOTHERMAL = 220.0

DATA_DIR = Path(__file__).resolve().parents[1] / "src" / "simbl" / "data"


# --------------------------------------------------
# one chain of beta continuation
# --------------------------------------------------
def _solve_chain(wall_bc: str, mach: float, third_key: float) -> tuple[list[dict], list[dict]]:
    """Solve all beta values for one (mach, temp_edge) or (mach, theta_wall) chain.

    Args:
        wall_bc: "adiabatic" or "isothermal".
        mach: Edge Mach number of the chain.
        third_key: T_e [K] (adiabatic) or Theta_w (isothermal, at T_EDGE_ISOTHERMAL).

    Returns:
        The table entries of the converged points and the failed points.
    """
    # silence the solver's warnings: failed points are listed in the failed file
    warnings.simplefilter("ignore")
    options = SolverOptions()

    # inputs common to the chain and the key fields of its entries
    if wall_bc == "adiabatic":
        base = {"mach_edge": mach, "temp_edge": third_key, "wall_bc": "adiabatic"}
        key = {"temp_edge": third_key}
    else:
        base = {
            "mach_edge": mach,
            "temp_edge": T_EDGE_ISOTHERMAL,
            "wall_bc": "isothermal",
            "temp_wall": third_key * T_EDGE_ISOTHERMAL,
        }
        key = {"theta_wall": third_key}

    # walk up in beta from 0, then down from the beta = 0 solution
    entries: list[dict] = []
    failed: list[dict] = []
    start = None
    for betas in (BETA_UP, BETA_DOWN):
        previous = start
        for beta in betas:
            # beta = 0 is solved once, at the start of the upward walk
            if beta == 0.0 and start is not None:
                continue
            point = {"mach": mach, "beta": beta, **key}

            # start from the previous converged point: its wall values and its profile
            guess = {}
            if previous is not None:
                theta_guess = (
                    "initial_theta_wall" if wall_bc == "adiabatic" else "initial_thetap_wall"
                )
                theta_index = 3 if wall_bc == "adiabatic" else 4
                guess = {
                    "initial_fpp": float(previous.solution[2, 0]),
                    theta_guess: float(previous.solution[theta_index, 0]),
                    "initial_profile": previous,
                }
            # solve; a point that does not converge goes to the failed list
            solution, result = solve_similarity(
                SimilarityInputs(beta=beta, **base), options, **guess
            )
            if not result.converged:
                failed.append(point)
                continue

            # store the wall values of the converged point and continue the chain from it
            if wall_bc == "adiabatic":
                values = {"fpp_wall": float(solution.fpp[0]), "theta_aw": float(solution.theta[0])}
            else:
                values = {
                    "fpp_wall": float(solution.fpp[0]),
                    "thetap_wall": float(solution.thetap[0]),
                }
            entries.append({**point, **values})
            previous = result
            if beta == 0.0:
                start = result

    return entries, failed


# --------------------------------------------------
# write one table and its failed points
# --------------------------------------------------
def _write(output_dir: Path, wall_bc: str, entries: list[dict], failed: list[dict]) -> None:
    """Write one table and its list of failed points.

    Args:
        output_dir: Folder of the JSON files.
        wall_bc: "adiabatic" or "isothermal".
        entries: Converged points with their values.
        failed: Points without a converged solution.
    """
    # key and value fields of the table
    third_key_name = "temp_edge" if wall_bc == "adiabatic" else "theta_wall"
    values = ["fpp_wall", "theta_aw"] if wall_bc == "adiabatic" else ["fpp_wall", "thetap_wall"]

    # sort the points by their keys
    entries.sort(key=lambda entry: (entry["mach"], entry["beta"], entry[third_key_name]))
    failed.sort(key=lambda entry: (entry["mach"], entry["beta"], entry[third_key_name]))

    # build the table: metadata with the settings of the solves, then the entries
    settings = {
        "equations": "falkner_skan",
        "wall_bc": wall_bc,
        "prandtl": 0.72,
        "gamma": 1.4,
        "viscosity_model": "sutherland",
        "eta_max": SolverOptions().eta_max,
    }
    if wall_bc == "isothermal":
        settings["temp_edge"] = T_EDGE_ISOTHERMAL
    table = {
        "metadata": {
            "key_fields": ["mach", "beta", third_key_name],
            "value_fields": values,
            "entries_count": len(entries),
            "generated_by": "scripts/generate_lookup_tables.py",
            "settings": settings,
        },
        "entries": entries,
    }

    # build the list of failed points
    failed_table = {
        "metadata": {
            "description": "Grid points where the solver did not converge.",
            "count": len(failed),
        },
        "failed_points": failed,
    }

    # write both files
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / f"lookup_fs_{wall_bc}.json").write_text(
        json.dumps(table, indent=2) + "\n", encoding="utf-8"
    )
    (output_dir / f"lookup_fs_{wall_bc}_failed.json").write_text(
        json.dumps(failed_table, indent=2) + "\n", encoding="utf-8"
    )
    print(f"{wall_bc}: {len(entries)} entries, {len(failed)} failed points")


# --------------------------------------------------
# main
# --------------------------------------------------
def main() -> None:
    """Generate the tables and write them with their lists of failed points."""
    # read the command-line options
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-dir", type=Path, default=DATA_DIR)
    parser.add_argument("--workers", type=int, default=None)
    parser.add_argument(
        "--tables",
        nargs="+",
        default=["adiabatic", "isothermal"],
        choices=["adiabatic", "isothermal"],
    )
    args = parser.parse_args()

    # generate each requested table
    for wall_bc in args.tables:
        third_keys = TEMP_EDGE if wall_bc == "adiabatic" else THETA_WALL

        # build the chains: one per (mach, third_key), as three argument lists for pool.map
        chain_wall_bcs = []
        chain_machs = []
        chain_third_keys = []
        for mach in MACH:
            for third_key in third_keys:
                chain_wall_bcs.append(wall_bc)
                chain_machs.append(mach)
                chain_third_keys.append(third_key)

        # solve the chains in parallel
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            results = list(pool.map(_solve_chain, chain_wall_bcs, chain_machs, chain_third_keys))

        # collect the entries and the failed points of all chains, in chain order
        entries = []
        failed = []
        for chain_entries, chain_failed in results:
            entries.extend(chain_entries)
            failed.extend(chain_failed)

        _write(args.output_dir, wall_bc, entries, failed)


if __name__ == "__main__":
    main()

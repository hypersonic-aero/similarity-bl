"""Configuration contract for mapping similarity profiles onto physical grids."""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

import tomllib
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from simbl.transform.eta2y import ETA2Y_TRANSFORMS


# --------------------------------------------------
# baseflow config
# --------------------------------------------------
@dataclass(frozen=True, slots=True)
class BaseflowConfig:
    """Validated inputs for one physical-grid baseflow mapping.

    Without ``edge_distribution`` the edge state is the edge FlowState and xi is the power law
    of the profile's beta. With it, xi, beta and the edge state come from the distribution at
    each grid station, which must be one of its stations; ``solution_input`` is then one
    profile for every station, or a tuple of profiles written by ``simbl run`` from the same
    distribution, each matched to its station by x. The edge FlowState gives the gas and the
    transport model.
    """

    solution_input: Path | tuple[Path, ...]
    edge_state_input: Path
    grid_input: Path
    output: Path
    similarity_transform: str = "levy_lees"
    geometry_transform: str = "none"
    farfield_fill: str = "edge"
    endpoint_tolerance: float = 1.0e-3
    dtype: str = "f8"
    edge_distribution: Path | None = None

    def __post_init__(self) -> None:
        """Validate mapping options and file formats."""

        # one profile, or several matched to the stations of an edge distribution
        if isinstance(self.solution_input, tuple):
            solution_paths = list(self.solution_input)
            if not solution_paths:
                raise ValueError("[baseflow].solution_input must name at least one profile")
            if len(solution_paths) > 1 and self.edge_distribution is None:
                raise ValueError(
                    "[baseflow].solution_input lists several profiles only with an edge_distribution"
                )
        else:
            solution_paths = [self.solution_input]

        # validate supported input and output formats
        json_paths = {"edge_state_input": self.edge_state_input}
        for path in solution_paths:
            if path.suffix.lower() != ".json":
                raise ValueError("[baseflow].solution_input must use .json files")
        for field_name, path in json_paths.items():
            if path.suffix.lower() != ".json":
                raise ValueError(f"[baseflow].{field_name} must use a .json file")
        if self.edge_distribution is not None and self.edge_distribution.suffix.lower() != ".csv":
            raise ValueError("[baseflow].edge_distribution must use a .csv file")

        hdf5_paths = {"grid_input": self.grid_input, "output": self.output}
        for field_name, path in hdf5_paths.items():
            if path.suffix.lower() not in {".h5", ".hdf5"}:
                raise ValueError(f"[baseflow].{field_name} must use an HDF5 file")

        # validate transform and interpolation policies
        valid_similarity_transforms = set(ETA2Y_TRANSFORMS)
        if self.similarity_transform not in valid_similarity_transforms:
            valid = ", ".join(sorted(valid_similarity_transforms))
            raise ValueError(f"[baseflow].similarity_transform must be one of: {valid}")
        if self.geometry_transform not in {"none", "mangler"}:
            raise ValueError("[baseflow].geometry_transform must be 'none' or 'mangler'")
        if self.farfield_fill != "edge":
            raise ValueError("[baseflow].farfield_fill currently supports only 'edge'")
        if self.endpoint_tolerance <= 0.0:
            raise ValueError("[baseflow].endpoint_tolerance must be greater than zero")
        if self.dtype not in {"f4", "f8"}:
            raise ValueError("[baseflow].dtype must be 'f4' or 'f8'")


# --------------------------------------------------
# config parser
# --------------------------------------------------
def load_baseflow_config(path: str | Path) -> BaseflowConfig:
    """Read and validate a focused ``[baseflow]`` TOML config.

    Args:
        path: Baseflow config path.

    Returns:
        Validated baseflow mapping config.
    """

    # read the focused TOML document
    path = Path(path)
    with path.open("rb") as stream:
        data = tomllib.load(stream)

    # reject tables other than [baseflow], a misspelled table name included
    unknown_tables = sorted(set(data) - {"baseflow"})
    if unknown_tables:
        unknown = ", ".join(unknown_tables)
        raise ValueError(f"unknown tables in the baseflow config: {unknown}")

    section = data.get("baseflow")
    if not isinstance(section, dict):
        raise TypeError("config must contain a [baseflow] table")

    # reject misspelled or unsupported fields
    allowed_keys = {
        "solution_input",
        "edge_state_input",
        "grid_input",
        "output",
        "similarity_transform",
        "geometry_transform",
        "farfield_fill",
        "endpoint_tolerance",
        "dtype",
        "edge_distribution",
    }
    unknown_keys = sorted(set(section) - allowed_keys)
    if unknown_keys:
        unknown = ", ".join(unknown_keys)
        raise ValueError(f"unknown [baseflow] fields: {unknown}")

    # resolve artifact paths relative to the config location
    config_directory = path.parent

    # profiles: one path, or a list of paths (one per station of an edge distribution)
    if isinstance(section.get("solution_input"), list):
        solution_input = tuple(
            _resolve_path(value, "solution_input", config_directory)
            for value in section["solution_input"]
        )
    else:
        solution_input = _required_path(section, "solution_input", config_directory)

    # optional edge distribution along the body
    edge_distribution = None
    if "edge_distribution" in section:
        edge_distribution = _required_path(section, "edge_distribution", config_directory)

    config = BaseflowConfig(
        solution_input=solution_input,
        edge_state_input=_required_path(section, "edge_state_input", config_directory),
        grid_input=_required_path(section, "grid_input", config_directory),
        output=_required_path(section, "output", config_directory),
        similarity_transform=str(section.get("similarity_transform", "levy_lees")),
        geometry_transform=str(section.get("geometry_transform", "none")),
        farfield_fill=str(section.get("farfield_fill", "edge")),
        endpoint_tolerance=float(section.get("endpoint_tolerance", 1.0e-3)),
        dtype=str(section.get("dtype", "f8")),
        edge_distribution=edge_distribution,
    )

    return config


def _required_path(section: dict[str, Any], name: str, directory: Path) -> Path:
    """Read one required path relative to the config directory."""
    value = section.get(name)
    path = _resolve_path(value, name, directory)

    return path


def _resolve_path(value: Any, name: str, directory: Path) -> Path:
    """Check one path string and resolve it relative to the config directory."""
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"[baseflow].{name} must be a nonempty path string")

    path = Path(value)
    if not path.is_absolute():
        path = directory / path

    return path


# --------------------------------------------------
# starter config
# --------------------------------------------------
BASEFLOW_CONFIG_TEMPLATE = """\
# Generated by: simbl baseflow init
# Edit the section below, then run: simbl baseflow run

# --------------------------------------------------
# physical-grid baseflow mapping
# --------------------------------------------------

[baseflow]
# converged SIMBL JSON solution; with an edge distribution also a list of the
# per-station solutions of simbl run, e.g. ["simbl_000.json", "simbl_001.json"]
solution_input = "simbl.json"

# dimensional edge FlowState JSON
edge_state_input = "edge_state.json"

# structured HDF5 grid generated by grid-generator
grid_input = "grid.hdf5"

# HDF5 grid plus mapped dimensional flow fields
output = "baseflow.hdf5"

# similarity-coordinate inversion: levy_lees (the only transform)
similarity_transform = "levy_lees"

# optional geometry mapping: none or mangler
geometry_transform = "none"

# values outside the converged profile use exact edge conditions
farfield_fill = "edge"

# maximum endpoint residual accepted before edge filling
endpoint_tolerance = 1.0e-3

# HDF5 floating-point storage: f4 or f8
dtype = "f8"

# optional edge distribution along the body (CSV with columns x, uvel_edge, ...): xi by
# quadrature and the local beta at each grid station, which must be a station of the file;
# the edge FlowState then gives only the gas and the transport model
# edge_distribution = "edge_distribution.csv"
"""

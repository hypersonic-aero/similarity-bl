"""Pydantic schemas for TOML configuration validation.

Maps the TOML config format to validated Python objects:

    [conditions]: edge flow conditions (Mach, temperature, beta, edge-streamline angle psi_p, body)
    [gas]: thermophysical gas properties (gamma, Prandtl number)
    [wall]: wall boundary condition (type, temp_wall)
    [viscosity]: viscosity model selection and parameters
    [numerics]: numerical settings (grid, tolerances, ODE method)
    [output]: solution file path (.json)
    [edge_distribution]: edge distribution along a body, replaces [conditions] (optional)
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

from typing import Literal

from gas_models.constants import R_AIR
from gas_models.transport import available_transport_models
from pydantic import BaseModel, Field, field_validator, model_validator

from simbl.solver.bcs import WallBCType
from simbl.solver.equations import EQUATIONS_ALIASES, VALID_EQUATIONS


# --------------------------------------------------
# ConditionsConfig: flow conditions at the edge of the boundary layer
# --------------------------------------------------
class ConditionsConfig(BaseModel):
    """Edge flow conditions (Mach, temperature, pressure gradient, gas properties)"""

    # reject misspelled keys
    model_config = {"extra": "forbid"}

    # Field(...) with no default means required, omitting these in the TOML raises a ValidationError
    mach_edge: float = Field(
        ..., gt=0, description="Edge Mach number (Q_e/a_e in the swept branch)"
    )
    temp_edge: float = Field(..., gt=0, description="Edge temperature [K]")
    # all remaining fields are optional - defaults applied if absent in TOML
    beta: float = Field(default=0.0, description="Falkner-Skan pressure gradient parameter")
    psi_p: float = Field(
        default=0.0,
        ge=0,
        lt=90,
        description="Edge-streamline angle psi_p [deg], tan(psi_p) = W_e/U_e (0 = 2D Falkner-Skan, >0 = Falkner-Skan-Cooke)",
    )
    # body shape of the wall quantities (c_f, St, thicknesses); the profiles do not depend on it
    body: Literal["planar", "cone"] = Field(
        default="planar",
        description="Body shape for the wall quantities: planar (flat plate, wedge) or cone (sharp cone, beta = 0)",
    )

    @model_validator(mode="after")
    def _validate_cone(self) -> ConditionsConfig:
        # cross-field check: a sharp cone is a similarity case only without pressure gradient and sweep
        if self.body == "cone" and (self.beta != 0.0 or self.psi_p != 0.0):
            raise ValueError("body = 'cone' needs beta = 0 and psi_p = 0")
        return self


# --------------------------------------------------
# GasConfig: thermophysical gas properties
# --------------------------------------------------
class GasConfig(BaseModel):
    """Thermophysical gas properties (ratio of specific heats, Prandtl number)."""

    # reject misspelled keys
    model_config = {"extra": "forbid"}

    gamma: float = Field(default=1.4, gt=1, description="Specific heat ratio")
    prandtl: float = Field(default=0.72, gt=0, description="Prandtl number")


# --------------------------------------------------
# WallConfig: wall boundary condition
# --------------------------------------------------
class WallConfig(BaseModel):
    """Wall boundary condition (adiabatic or isothermal)."""

    # reject misspelled keys
    model_config = {"extra": "forbid"}

    # wall BC type: adiabatic or isothermal, default adiabatic if [wall] section is present but type is omitted
    type: WallBCType = Field(default=WallBCType.ADIABATIC, description="Wall BC type")
    # float | None: temp_wall is optional, None is valid for adiabatic, required for isothermal
    # cross-field check enforcing this rule lives in SolverConfig._validate_wall below
    temp_wall: float | None = Field(None, gt=0, description="Wall temperature [K] (for isothermal)")


# --------------------------------------------------
# ViscosityConfig: viscosity model selection
# --------------------------------------------------
class ViscosityConfig(BaseModel):
    """Viscosity model selection (model name resolved via gas_models)."""

    # reject misspelled keys
    model_config = {"extra": "forbid"}

    model: str = Field(default="sutherland", description="Viscosity model (from gas_models)")
    # optional Sutherland overrides - if set, passed directly to get_transport_model()
    # as kwargs, replacing the built-in air() preset values.
    # These match the Sutherland dataclass fields in gas_models:
    # - mu_ref: reference viscosity [Pa s] (air default: 1.716e-5)
    # - T_ref: reference temperature [K] (air default: 273.15)
    # - S_mu: Sutherland constant [K] (air default: 110.4), gas_models' keyword S
    mu_ref: float | None = Field(
        default=None, gt=0, description="Reference viscosity [Pa s] (Sutherland override)"
    )
    T_ref: float | None = Field(
        default=None, gt=0, description="Reference temperature [K] (Sutherland override)"
    )
    S_mu: float | None = Field(
        default=None, gt=0, description="Sutherland constant S_mu [K] (Sutherland override)"
    )

    @field_validator("model")
    @classmethod
    def validate_model(cls, v: str) -> str:
        # query gas_models at validation time - rejects unknown model names immediately
        valid = available_transport_models()
        if v not in valid:
            raise ValueError(f"Unknown viscosity model '{v}'. Available: {', '.join(valid)}")
        return v


# --------------------------------------------------
# NumericsConfig: ODE integrator and grid settings
# --------------------------------------------------
class NumericsConfig(BaseModel):
    """Numerical method and grid settings (integrator, grid size, convergence)."""

    # reject misspelled keys
    model_config = {"extra": "forbid"}

    eta_max: float = Field(default=15.0, gt=0, description="Maximum similarity coordinate")
    n_points: int = Field(default=500, gt=10, description="Number of grid points")
    tolerance: float = Field(default=1e-8, gt=0, description="Convergence tolerance")
    max_iterations: int = Field(
        default=30, gt=0, description="Maximum Newton iterations of each shooting attempt"
    )
    ode_method: str = Field(default="LSODA", description="ODE integrator method")
    max_solve_time: float | None = Field(
        default=None,
        gt=0,
        description=(
            "Advanced: wall-clock cap [s] on one solve_similarity call, a safety net against "
            "runaway solves, not a convergence setting. Absent (default): no cap."
        ),
    )


# --------------------------------------------------
# OutputConfig: solution artifact
# --------------------------------------------------
class OutputConfig(BaseModel):
    """Similarity solution output artifact."""

    # reject misspelled keys
    model_config = {"extra": "forbid"}

    filename: str = Field(default="simbl.json", min_length=1, description="Output path")

    @field_validator("filename")
    @classmethod
    def _validate_filename(cls, value: str) -> str:
        suffix = value.lower().rsplit(".", maxsplit=1)
        if len(suffix) != 2 or suffix[1] != "json":
            raise ValueError("output filename must use .json")
        return value


# --------------------------------------------------
# EdgeDistributionConfig: local similarity along a body
# --------------------------------------------------
class EdgeDistributionConfig(BaseModel):
    """Edge distribution along a body (CSV), solved by local similarity at each station."""

    # reject misspelled keys
    model_config = {"extra": "forbid"}

    file: str = Field(
        ..., min_length=1, description="Edge-distribution CSV, relative to the config file"
    )
    gas_constant: float = Field(
        default=R_AIR, gt=0, description="Gas constant R of the edge gas [J/(kg K)]"
    )


# --------------------------------------------------
# top-level config
# --------------------------------------------------
class SolverConfig(BaseModel):
    """Unified solver configuration.

    equations = "falkner_skan"

    [conditions]
    mach_edge = 6.0
    temp_edge = 300.0
    beta = 0.0

    [gas]
    gamma = 1.4
    prandtl = 0.72

    [wall]
    type = "isothermal"
    temp_wall = 600.0

    [viscosity]
    model = "sutherland"

    [numerics]
    eta_max = 15.0
    n_points = 500
    tolerance = 1e-8
    max_iterations = 30
    ode_method = "LSODA"

    [output]
    filename = "simbl.json"
    """

    # reject misspelled keys
    model_config = {"extra": "forbid"}

    # equations: which governing ODE system to solve
    # "falkner_skan" (default) or "falkner_skan_cooke" (swept wing)
    # this is the top-level dispatch key passed to solve_similarity(equations=...)
    equations: str = Field(
        default="falkner_skan",
        description="Governing equations: falkner_skan or falkner_skan_cooke",
    )
    # conditions is required unless an edge distribution gives the conditions of each station
    conditions: ConditionsConfig | None = None
    # edge distribution along a body: local similarity at each of its stations (optional)
    edge_distribution: EdgeDistributionConfig | None = None
    # gas properties default to air if [gas] section is absent
    gas: GasConfig = Field(default_factory=lambda: GasConfig())
    # default_factory=WallConfig constructs a fresh WallConfig() if the [wall] section is absent
    wall: WallConfig = Field(default_factory=WallConfig)
    viscosity: ViscosityConfig = Field(default_factory=ViscosityConfig)
    numerics: NumericsConfig = Field(default_factory=NumericsConfig)
    output: OutputConfig = Field(default_factory=OutputConfig)

    @field_validator("equations")
    @classmethod
    def _validate_equations(cls, v: str) -> str:
        # normalize short aliases (fs, fsc) to their canonical form
        v = EQUATIONS_ALIASES.get(v, v)
        if v not in VALID_EQUATIONS:
            raise ValueError(
                f"Unknown equations '{v}'. Choose: {', '.join(sorted(VALID_EQUATIONS))}"
            )
        return v

    @model_validator(mode="after")
    def _validate_conditions_source(self) -> SolverConfig:
        # cross-field check: the edge conditions come from [conditions] or from the edge distribution
        if self.conditions is None and self.edge_distribution is None:
            raise ValueError("the config needs [conditions] or [edge_distribution]")
        if self.conditions is not None and self.edge_distribution is not None:
            raise ValueError(
                "[conditions] and [edge_distribution] exclude each other: the distribution gives the conditions of each station"
            )
        return self

    @field_validator("wall")
    @classmethod
    def _validate_wall(cls, v: WallConfig) -> WallConfig:
        # cross-field check: isothermal wall requires an explicit wall temperature
        # lives here (on SolverConfig) rather than on WallConfig because it needs
        # both fields of WallConfig visible at once as a complete object
        if v.type == WallBCType.ISOTHERMAL and v.temp_wall is None:
            raise ValueError("temp_wall must be specified for isothermal wall BC")
        return v

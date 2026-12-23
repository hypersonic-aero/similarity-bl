"""Templates for generated SIMBL configuration files.

Two templates:
    CONFIG_TEMPLATE_FS  - 2D Falkner-Skan (flat plate, wedge)
    CONFIG_TEMPLATE_FSC - 3D Falkner-Skan-Cooke (swept wing, adds psi_p)

CONFIG_TEMPLATE is an alias for CONFIG_TEMPLATE_FS (default for `simbl init`).

The templates are f-strings: the commented-out gas_constant shows the default, the gas constant
of air from gas_models. A literal brace in a template has to be written doubled.
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from gas_models.constants import R_AIR

# --------------------------------------------------
# Falkner-Skan (2D) template
# --------------------------------------------------

CONFIG_TEMPLATE_FS = f"""\
# simbl configuration file for Falkner-Skan (2D)
# run: simbl run -c simbl_config.toml

# equations: "falkner_skan" or "fs" for 2D, "falkner_skan_cooke" or "fsc" for 3D
equations = "falkner_skan"

# --------------------------------------------------
# conditions
# --------------------------------------------------

[conditions]
# edge mach number
mach_edge = 6.0
# edge temperature [K]
temp_edge = 300.0
# hartree parameter beta = (2 xi/U_e) dU_e/dxi of the station (Levy-Lees xi);
# 2m/(m+1) for U_e = U_1 x^m only if rho_e mu_e is constant along the surface
beta = 0.0
# body shape of the wall quantities: "planar" (flat plate, wedge) or "cone"
# (sharp cone, x along the surface, beta = 0 only); the profiles are the same
body = "planar"

# --------------------------------------------------
# gas properties
# --------------------------------------------------

[gas]
# ratio of specific heats
gamma = 1.4
# Prandtl number
prandtl = 0.72

# --------------------------------------------------
# wall boundary condition
# --------------------------------------------------

[wall]
# wall BC: "adiabatic" or "isothermal"
type = "adiabatic"
# wall temperature [K] (isothermal only)
# temp_wall = 600.0

# --------------------------------------------------
# viscosity model
# --------------------------------------------------

[viscosity]
# available models: sutherland, sutherland_low_temp, sutherland_blended, keyes, power_law
model = "sutherland"

# --------------------------------------------------
# numerical solver options
# --------------------------------------------------

[numerics]
# maximum similarity coordinate (eta = 8-20 usually sufficient)
eta_max = 15.0
# number of grid points
n_points = 500
# shooting convergence tolerance
tolerance = 1e-8
# maximum Newton iterations of each shooting attempt
max_iterations = 30
# ode integrator method passed to scipy.integrate.solve_ivp (LSODA, RK45, RK23, DOP853, Radau, BDF)
ode_method = "LSODA"
# advanced, normally left out: wall-clock cap [s] on one solve, a safety net against runaway
# solves, not a convergence setting; without it (the default) whether a case converges
# depends only on the settings above
# max_solve_time = 60.0

# --------------------------------------------------
# solution output
# --------------------------------------------------

[output]
# solution file (JSON)
filename = "simbl.json"

# --------------------------------------------------
# edge distribution along a body (optional)
# --------------------------------------------------

# local similarity at each station of an edge distribution, e.g. from an inviscid solution;
# it gives M_e, T_e and beta of every station, so remove [conditions] to use it. The CSV has
# a header row with the columns x and uvel_edge, and dens_edge with visc_edge, or temp_edge
# with pres_edge, or xi; optional: beta, radius_wall (body of revolution), temp_edge.
# Each station is written to <filename stem>_<index>, all of them to <stem>_stations.csv
# [edge_distribution]
# edge-distribution CSV file, relative to this config file
# file = "edge_distribution.csv"
# gas constant R of the edge gas [J/(kg K)]
# gas_constant = {R_AIR!r}
"""

# --------------------------------------------------
# Falkner-Skan-Cooke (3D) template
# --------------------------------------------------

CONFIG_TEMPLATE_FSC = f"""\
# simbl configuration file for Falkner-Skan-Cooke (3D)
# run: simbl run -c simbl_config.toml

# equations: "falkner_skan" or "fs" for 2D, "falkner_skan_cooke" or "fsc" for 3D
equations = "falkner_skan_cooke"

# --------------------------------------------------
# conditions
# --------------------------------------------------

[conditions]
# edge mach number Q_e/a_e, formed with the total edge velocity Q_e
mach_edge = 6.0
# edge temperature [K]
temp_edge = 300.0
# hartree parameter beta = (2 xi/U_e) dU_e/dxi of the station (Levy-Lees xi);
# 2m/(m+1) for U_e = U_1 x^m only if rho_e mu_e is constant along the surface
beta = 0.0
# edge-streamline angle psi_p [deg], tan(psi_p) = W_e/U_e (0 = 2D, must be < 90);
# it equals the sweep angle only for beta = 0
psi_p = 45.0

# --------------------------------------------------
# gas properties
# --------------------------------------------------

[gas]
# ratio of specific heats
gamma = 1.4
# Prandtl number
prandtl = 0.72

# --------------------------------------------------
# wall boundary condition
# --------------------------------------------------

[wall]
# wall BC: "adiabatic" or "isothermal"
type = "adiabatic"
# wall temperature [K] (isothermal only)
# temp_wall = 600.0

# --------------------------------------------------
# viscosity model
# --------------------------------------------------

[viscosity]
# available models: sutherland, sutherland_low_temp, sutherland_blended, keyes, power_law
model = "sutherland"

# --------------------------------------------------
# numerical solver options
# --------------------------------------------------

[numerics]
# maximum similarity coordinate (eta = 8-20 usually sufficient)
eta_max = 15.0
# number of grid points
n_points = 500
# shooting convergence tolerance
tolerance = 1e-8
# maximum Newton iterations of each shooting attempt
max_iterations = 30
# ode integrator method passed to scipy.integrate.solve_ivp (LSODA, RK45, RK23, DOP853, Radau, BDF)
ode_method = "LSODA"
# advanced, normally left out: wall-clock cap [s] on one solve, a safety net against runaway
# solves, not a convergence setting; without it (the default) whether a case converges
# depends only on the settings above
# max_solve_time = 60.0

# --------------------------------------------------
# solution output
# --------------------------------------------------

[output]
# solution file (JSON)
filename = "simbl.json"

# --------------------------------------------------
# edge distribution along a swept wing (optional)
# --------------------------------------------------

# local similarity at each station of an edge distribution, e.g. from an inviscid solution;
# it gives M_e = Q_e/a_e, T_e, beta and psi_p of every station, so remove [conditions] to use
# it. The CSV has a header row with the columns x, uvel_edge (chordwise U_e) and wvel_edge
# (spanwise W_e), and dens_edge with visc_edge, or temp_edge with pres_edge, or xi; optional:
# beta, temp_edge. Each station is written to <filename stem>_<index>, all of them to
# <stem>_stations.csv
# [edge_distribution]
# edge-distribution CSV file, relative to this config file
# file = "edge_distribution.csv"
# gas constant R of the edge gas [J/(kg K)]
# gas_constant = {R_AIR!r}
"""

# --------------------------------------------------
# default alias
# --------------------------------------------------

# CONFIG_TEMPLATE defaults to FS (2D); used by simbl init when no --model is given
CONFIG_TEMPLATE = CONFIG_TEMPLATE_FS

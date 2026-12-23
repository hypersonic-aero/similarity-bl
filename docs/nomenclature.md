# Nomenclature

simbl writes its equations, inputs and outputs in one notation. This page lists the
symbols simbl uses, with the name each one has in the code, the configuration and
the output files where it has one. A prime denotes the derivative with respect to
$\eta$. A subscript on a profile symbol means its value at that location
($\Theta_w = T_w/T_e$, $S_{aw}$); the subscripts are listed at the end.

## Abbreviations

| Abbreviation | Meaning |
|---|---|
| BL | Boundary layer |
| FS | Falkner–Skan (`falkner_skan`) |
| FSC | Falkner–Skan–Cooke, the swept branch (`falkner_skan_cooke`) |

## Similarity variables and profiles

| Symbol | Meaning | simbl name |
|---|---|---|
| $\eta$ | Levy–Lees similarity coordinate | `eta` |
| $\eta_{max}$ | Outer edge of the computational domain, where the edge conditions are imposed | `eta_max` |
| $\eta_{99}$ | $\eta$ at which $f' = 0.99$ | `delta99()` |
| $\eta_x$ | $\partial\eta/\partial x$ | |
| $\xi$ | Levy–Lees streamwise variable, $\xi = \int_0^x \rho_e\mu_eU_e\,r_w^{2j}\,dx$ (Mangler form; $r_w^{2j} = 1$ for a planar body) | |
| $\xi_x$ | $d\xi/dx = \rho_e\mu_eU_e\,r_w^{2j}$, the integrand of $\xi$ | |
| $\psi$ | Stream function, $\psi = \sqrt{2\xi}\,f(\xi,\eta)$ | |
| $f$ | Nondimensional stream function | `f` |
| $f'$ | Velocity ratio $u/U_e$ | `fp` |
| $f''$ | Second derivative of $f$ | `fpp` |
| $g$ | Crossflow velocity ratio $w/W_e$ (swept branch; at $\psi_p = 0$ its limit for $\psi_p\to 0$) | `g`, `gp` for $g'$ |
| $\Theta$ | Static-temperature ratio $T/T_e$ | `theta`, `thetap` for $\Theta'$ |
| $S$ | Total-enthalpy ratio $h_0/h_{0,e}$ | |

## Wall and edge values

| Symbol | Meaning | simbl name |
|---|---|---|
| $\Theta_w$ | Wall temperature ratio $T_w/T_e$ | `theta_wall` |
| $\Theta_{aw}$ | Adiabatic-wall temperature ratio $T_{aw}/T_e$ | `theta_aw` (lookup tables) |
| $S_w$, $S_{aw}$ | Wall values of $h_0/h_{0,e}$: at a wall of given temperature, $S_w = \Theta_w/(1+\lambda)$, and at an adiabatic wall | |
| $U_e$, $W_e$, $Q_e$ | Chordwise, spanwise and total edge velocity | |
| $U_\infty$, $M_\infty$ | Free-stream velocity and Mach number | |
| $a_e$ | Speed of sound at the edge, $M_e = Q_e/a_e$ | |

## Parameters

| Symbol | Meaning | simbl name |
|---|---|---|
| $\beta$ | Hartree parameter $\beta = (2\xi/U_e)\,dU_e/d\xi$; equal to $2m/(m+1)$ for $U_e = U_1x^m$ only if $\rho_e\mu_e$ is constant along the surface | `beta` |
| $\beta_{sep}$ | Smallest $\beta$ of the attached branch (separation) | |
| $m$ | Power-law exponent, $U_e = U_1x^m$ | |
| $U_1$ | Power-law constant, $U_e = U_1x^m$; at a stagnation point ($m = 1$) the strain rate | |
| $C$ | Chapman–Rubesin parameter $\rho\mu/(\rho_e\mu_e)$, wall value $C_w$ | |
| $\lambda$ | Compressibility parameter $(\gamma-1)M_e^2/2$ | |
| $\Lambda$ | Sweep angle | |
| $\psi_p$ | Edge-streamline angle to the chordwise direction, $\tan\psi_p = W_e/U_e$; equal to the sweep $\Lambda$ only where $U_e$ is the velocity normal to the leading edge | `psi_p` [deg] |
| $S_\mu$ | Sutherland constant | `S_mu` (configuration) |
| $\omega$ | Viscosity power-law exponent, $\mu \propto T^\omega$ | |
| $r$ | Recovery factor | |
| $\gamma$ | Ratio of specific heats $c_p/c_v$ | `gamma` |
| $R$ | Specific gas constant, $p = \rho RT$ | |

## Body geometry

| Symbol | Meaning | simbl name |
|---|---|---|
| $j$ | Geometry index, 0 for a planar and 1 for an axisymmetric body | `body` (`planar`, `cone`) |
| $r_w$ | Body radius | |
| $r$ | Distance of a point from the axis (axisymmetric equations) | |
| $\phi$ | Angle of the wall to the axis of a body of revolution | |
| $\theta_c$ | Cone half-angle | |
| $\kappa$ | Longitudinal curvature of the wall | |
| $\varepsilon_r$ | Transverse-curvature parameter $\delta\cos\phi/r_w$ | |
| $\theta$ | Azimuth of a body of revolution (axisymmetric equations; elsewhere the momentum thickness) | |

## Wall quantities

| Symbol | Meaning | simbl name |
|---|---|---|
| $c_f$ | Skin-friction coefficient $\tau_w/(\tfrac12\rho_eU_e^2)$; with sweep the resultant $c_f = \lvert\tau_w\rvert/(\tfrac12\rho_eQ_e^2) = (c_{f,x}^2 + c_{f,z}^2)^{1/2}$ | `cf_sqrt_re_x` $= c_f\sqrt{Re_x}$ |
| $c_{f,x}$, $c_{f,z}$ | Chordwise and spanwise skin-friction coefficients on the swept wing, $\tau_{w,x}/(\tfrac12\rho_eQ_e^2)$ and $\tau_{w,z}/(\tfrac12\rho_eQ_e^2)$ | |
| $\tau_{w,x}$, $\tau_{w,z}$ | Chordwise and spanwise wall shear stress | |
| $St$ | Stanton number $q_w/[\rho_eU_ec_p(T_w - T_{aw})]$; on the swept wing with $\rho_eQ_e$ | `St_sqrt_re_x` $= St\sqrt{Re_x}$ |
| $q_w$ | Wall heat flux | |

## Thicknesses and other quantities

| Symbol | Meaning | simbl name |
|---|---|---|
| $\delta$ | Boundary-layer thickness (as an order of magnitude) | |
| $\delta_{99}$ | Boundary-layer thickness, $u = 0.99U_e$ | `delta99()` |
| $\delta^*$ | Displacement thickness | `displacement_thickness()` |
| $\theta$ | Momentum thickness | `momentum_thickness()` |
| $\tau$ | Shear stress ($\tau_w$ at the wall); with two indices ($\tau_{xy}$, $\tau_{xx}$, $\tau_{\theta\theta}$) a component of the viscous stress tensor | |
| $e_{\theta\theta}$ | Hoop strain rate of the axisymmetric equations | |
| $\Phi$ | Viscous-dissipation function | |
| $L$ | Length scale of the body along the surface | |
| $\varepsilon$ | Small parameter $\delta/L$ | |
| $V$ | Scale of the wall-normal velocity $v$ | |
| $x$, $y$, $z$ | Coordinates along, normal to and across the surface (on the swept wing $x$ is chordwise) | |
| $u$, $v$, $w$ | Velocity components in the $x$, $y$ and $z$ directions | |
| $x_0$ | Origin of $\xi$ along a body, $\xi(x_0) = 0$ ([local similarity along a body](user_guide/configuration/edge_distribution.md)) | |

## Numerical method

| Symbol | Meaning | simbl name |
|---|---|---|
| $Y_i$ | State vector of the shooting and Newton methods: $Y_0 \dots Y_4 = f,\ f',\ Cf'',\ \Theta,\ (C/Pr)\Theta'$ (planar), $Y_0 \dots Y_6 = f,\ f',\ Cf'',\ g,\ Cg',\ S,\ Y_6$ (swept, $Y_6$ the energy flux); see the reduction-of-order pages | `y[i]` |
| $F(\eta, Y)$ | Right-hand side of the first-order system $Y' = F$ | `ode_function` |
| $\boldsymbol{s}$ | Vector of the unknown wall values of the shooting method | `shooting_vars` (reported as $f''(0)$, $g'(0)$, $\Theta_w$ or $\Theta'(0)$) |
| $\boldsymbol{E}$ | Vector of the edge residuals of the shooting method, components $E_k$ | `residual` |
| $\mathsf{J}$ | Jacobian $\partial E_k/\partial s_l$ of the shooting method | |
| $\eta_k$ | Nodes of multiple shooting | |

## Thermodynamic and transport properties

| Symbol | Meaning |
|---|---|
| $\rho$ | Density |
| $p$ | Pressure |
| $T$, $T_0$ | Static and total temperature |
| $h$, $h_0$ | Static and total enthalpy |
| $\mu$, $\nu$ | Dynamic and kinematic viscosity |
| $k$ | Thermal conductivity |
| $c_p$, $c_v$ | Specific heats at constant pressure and constant volume |

## Nondimensional numbers

| Symbol | Meaning | simbl name |
|---|---|---|
| $M_e$ | Edge Mach number; in the swept branch $Q_e/a_e$, formed with the total edge velocity | `mach_edge` |
| $Pr$ | Prandtl number | `prandtl` |
| $Re_x$ | Reynolds number $\rho_eU_ex/\mu_e$, with the chordwise $U_e$ also on the swept wing | |
| $Re_L$ | Reynolds number based on $L$ | |

## Subscripts

| Subscript | Meaning |
|---|---|
| $e$ | Boundary-layer edge |
| $w$ | Wall |
| $aw$ | Adiabatic wall |
| $0$ | Total (stagnation) value |
| $\infty$ | Free stream |
| $sep$ | Separation |
| $\mathrm{ref}$ | Reference value |

# Falkner-Skan Equations

The `falkner_skan` branch solves the compressible laminar boundary layer on a planar surface
at one station. The [2D boundary-layer equations](../boundary_layer_equations/2d_equations.md)
are written in the Levy-Lees variables [^levy_1954][^lees_1956], and at the station the
derivatives along the surface are neglected (local similarity). The result is a system of
ordinary differential equations in the wall-normal similarity variable $\eta$. The
[derivation](derivation.md) gives every step. The [reduction of order](reduction_of_order.md)
gives the first-order system that the solver integrates.

## Assumptions

All assumptions are listed here; the derivation adds no others.

- Steady, two-dimensional, laminar flow over a stationary wall.
- Calorically perfect gas: $\gamma$, $c_p$ and $Pr$ constant, $p = \rho RT$, $h = c_pT$.
- Viscosity $\mu(T)$ from a viscosity law (Sutherland, power law); $k = \mu c_p/Pr$.
- Thin layer, $\delta/L \ll 1$ with $Re_L$ large, so the
  [boundary-layer equations](../boundary_layer_equations/2d_equations.md) hold and the pressure
  is constant across the layer.
- The edge state may vary along the surface: $U_e(x)$, $T_e(x)$, $\rho_e(x)$, $\mu_e(x)$ and $M_e(x)$
  are not assumed constant. The outer flow is inviscid and adiabatic, so the edge total
  enthalpy $h_{0,e}$ is constant and $c_p\,dT_e = -U_e\,dU_e$.
- **Local similarity at fixed total enthalpy:** at the station,
  $\partial f/\partial\xi = \partial S/\partial\xi = 0$, with $S = h_0/h_{0,e}$. All coefficients
  ($\beta$, $M_e$, $T_e$, $T_w$) take their local values. The energy equation is then written in
  $\Theta = T/T_e$, keeping the term $2\xi\,\partial\Theta/\partial\xi$ that this choice implies.

Exact similarity holds only for $\beta = 0$ with a uniform edge (flat plate, and the wedge or
cone behind an attached shock), and at the stagnation point ($M_e\to 0$). For $\beta\neq 0$ at
finite Mach number, the edge temperature and Mach number change along the surface, so a
solution with $\beta\neq 0$ is a locally similar one, not an exact similarity solution. Its
accuracy depends on how fast $\beta$, $M_e$ and $T_w$ change along the surface (see
[range of validity](derivation.md#range-of-validity)).

## Variables

**Levy-Lees coordinates and stream function:**

$$
\begin{aligned}
\xi &= \int_0^x \rho_e U_e\mu_e\,d\tilde{x}, \\
\eta &= \frac{U_e}{\sqrt{2\xi}}\int_0^y \rho\,d\tilde{y}, \\
\psi &= \sqrt{2\xi}\,f(\xi,\eta), \\
\frac{u}{U_e} &= f'
\end{aligned}
$$

with $\rho u = \partial\psi/\partial y$, $\rho v = -\partial\psi/\partial x$.

**Parameters and property ratios:**

$$
\begin{aligned}
\beta &= \frac{2\xi}{U_e}\frac{dU_e}{d\xi}, \\
C &= \frac{\rho\mu}{\rho_e\mu_e}, \\
\Theta &= \frac{T}{T_e}, \\
\lambda &= \frac{\gamma-1}{2}M_e^2, \\
M_e &= \frac{U_e}{a_e}
\end{aligned}
$$

$\beta$ is the Hartree parameter of the station. For $U_e = U_1x^m$ it equals $2m/(m+1)$ only
when $\rho_e\mu_e$ is constant along the surface, which holds for $m = 0$ but not for a
compressible edge with $m\neq 0$.

## The problem simbl solves

$$
\left(Cf''\right)' + ff'' + \beta\left[\Theta - (f')^2\right] = 0
$$

$$
\left(\frac{C}{Pr}\Theta'\right)' + f\Theta' + (\gamma-1)M_e^2C(f'')^2
= (\gamma-1)M_e^2\beta f'\left[\Theta - (f')^2\right]
$$

$$
C = \frac{1}{\Theta}\frac{\mu(T_e\Theta)}{\mu_e}
$$

**Boundary conditions:**

$$
\begin{aligned}
\eta = 0:&\quad f = 0,\quad f' = 0, \\
&\quad \Theta = \Theta_w = \frac{T_w}{T_e}\ \text{(isothermal)}\ \text{or}\ \Theta' = 0\ \text{(adiabatic)}; \\
\eta\to\infty:&\quad f'\to 1,\quad \Theta\to 1
\end{aligned}
$$

The parameters of a station are $\beta$, $M_e$, $\Theta_w$ (or the adiabatic wall), $Pr$, $\gamma$,
$T_e$ and the viscosity law. The energy equation is the total-enthalpy equation at fixed $S$,
rewritten in $\Theta$; its right-hand side is the term $2\xi f'\,\partial\Theta/\partial\xi$ that a
locally similar $S$ implies. For $Pr = 1$ and an adiabatic wall it gives
$\Theta = 1 + \lambda[1 - (f')^2]$ and $T_{aw} = T_{0,e}$ for every $\beta$.

!!! note "Other transformations"
    The Illingworth-Stewartson transformation leads to the same similarity variable and to
    equivalent equations, differing only in the definition of the pressure-gradient
    parameter; simbl does not use it.

[^levy_1954]: Levy, S. (1954). Effect of large temperature changes (including viscous heating) upon laminar boundary layers with variable free-stream velocity. *Journal of the Aeronautical Sciences*, 21(7), 459–474. DOI: [10.2514/8.3088](https://doi.org/10.2514/8.3088)
[^lees_1956]: Lees, L. (1956). Laminar heat transfer over blunt-nosed bodies at hypersonic flight speeds. *Jet Propulsion*, 26(4), 259–269. DOI: [10.2514/8.6977](https://doi.org/10.2514/8.6977)

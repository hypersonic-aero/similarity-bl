# Falkner-Skan-Cooke Equations

The `falkner_skan_cooke` branch solves the compressible laminar boundary layer of an infinite
swept wing at one chordwise station. The
[boundary-layer equations of the swept wing](../boundary_layer_equations/quasi_3d_equations.md)
are written in the Levy-Lees variables, and the derivatives along the chord are neglected at
the station (local similarity). The [derivation](derivation.md) gives every step. The
[reduction of order](reduction_of_order.md) gives the first-order system that the solver
integrates. Liu [^liu_2021] gives a published treatment of the compressible
Falkner-Skan-Cooke boundary layer.

## Assumptions

All assumptions are listed here; the derivation adds no others.

- Steady, laminar flow with three velocity components $(u, v, w)$ over a stationary wall; infinite
  span, $\partial/\partial z = 0$ for every quantity, including the edge pressure.
- Calorically perfect gas: $\gamma$, $c_p$ and $Pr$ constant, $p = \rho RT$, $h = c_pT$.
- Viscosity $\mu(T)$ from a viscosity law; $k = \mu c_p/Pr$.
- Thin layer, with chordwise and spanwise velocities of the same order.
- The chordwise edge state may vary along the chord: $U_e(x)$, $T_e(x)$, $\rho_e(x)$, $\mu_e(x)$,
  $M_e(x)$ and $\psi_p(x)$ are not assumed constant. $W_e$ is constant (no spanwise pressure
  gradient), and so is $h_{0,e}$ (inviscid, adiabatic outer flow).
- **Local similarity at fixed total enthalpy:** at the station,
  $\partial f/\partial\xi = \partial g/\partial\xi = \partial S/\partial\xi = 0$, with all coefficients at
  their local values. The energy equation is then written in $\Theta = T/T_e$, keeping the term
  $2\xi\,\partial\Theta/\partial\xi$ that this implies.

Exact similarity holds only on the swept flat plate ($\beta = 0$) and at the attachment line
($\cos\psi_p = 0$). Elsewhere the solution is locally similar; the rate
$(1+\lambda)\beta\cos^2\psi_p$ at which $\lambda$ changes along the chord should be small (see
[range of validity](derivation.md#range-of-validity)).

## Variables

$$
\begin{aligned}
\xi &= \int_0^x \rho_eU_e\mu_e\,d\tilde{x}, \\
\eta &= \frac{U_e}{\sqrt{2\xi}}\int_0^y \rho\,d\tilde{y}, \\
\psi &= \sqrt{2\xi}\,f(\xi,\eta)
\end{aligned}
$$

$$
\begin{aligned}
\frac{u}{U_e} &= f', \\
\frac{w}{W_e} &= g, \\
\Theta &= \frac{T}{T_e}, \\
\beta &= \frac{2\xi}{U_e}\frac{dU_e}{d\xi}, \\
C &= \frac{\rho\mu}{\rho_e\mu_e}
\end{aligned}
$$

The edge velocity, its angle and the Mach number:

$$
\begin{aligned}
Q_e &= \sqrt{U_e^2 + W_e^2}, \\
\cos\psi_p &= \frac{U_e}{Q_e}, \\
\sin\psi_p &= \frac{W_e}{Q_e}, \\
M_e &= \frac{Q_e}{a_e}, \\
\lambda &= \frac{\gamma-1}{2}M_e^2
\end{aligned}
$$

simbl's input `psi_p` is the edge-streamline angle $\psi_p$, and `mach_edge` is $M_e = Q_e/a_e$,
formed with the total edge velocity. $\psi_p$ equals the geometric sweep angle $\Lambda$ only where
the chordwise velocity is that of the free stream, $U_e = U_\infty\cos\Lambda$, as on a swept flat
plate.

## The problem simbl solves

$$
\left(Cf''\right)' + ff'' + \beta\left[\Theta - (f')^2\right] = 0
$$

$$
\left(Cg'\right)' + fg' = 0
$$

$$
\begin{aligned}
&\left(\frac{C}{Pr}\Theta'\right)' + f\Theta' + (\gamma-1)M_e^2C\left[(f'')^2\cos^2\psi_p + (g')^2\sin^2\psi_p\right] \\
&\quad = (\gamma-1)M_e^2\beta\cos^2\psi_p\,f'\left[\Theta - (f')^2\right]
\end{aligned}
$$

$$
C = \frac{1}{\Theta}\frac{\mu(T_e\Theta)}{\mu_e}
$$

**Boundary conditions:**

$$
\begin{aligned}
\eta = 0:&\quad f = 0,\quad f' = 0,\quad g = 0, \\
&\quad \Theta = \Theta_w\ \text{(isothermal)}\ \text{or}\ \Theta' = 0\ \text{(adiabatic)}; \\
\eta\to\infty:&\quad f'\to 1,\quad g\to 1,\quad \Theta\to 1
\end{aligned}
$$

The parameters of a station are $\beta$, $M_e$, $\psi_p$, $\Theta_w$ (or the adiabatic wall), $Pr$,
$\gamma$, $T_e$ and the viscosity law. For $\psi_p = 0$ the equations for $f$ and $\Theta$ are those of
the [`falkner_skan` branch](../falkner_skan/index.md), and $g$ solves the decoupled linear
equation with $g\to 1$ at the edge. There $W_e = 0$, so $w = W_e\,g = 0$ and $g = w/W_e$ is not
defined by the flow itself: simbl returns the limit of $g$ for $\psi_p\to 0$, the profile that a
small spanwise edge velocity would have. The crossflow equation does not contain $\psi_p$, so this
$g$ is the one of the swept problem, and the output is continuous in $\psi_p$. For $Pr = 1$ and an adiabatic wall, $S\equiv 1$ and $T_{aw} = T_{0,e}$ for every $\beta$.

!!! note "Other transformations"
    The Illingworth-Stewartson transformation leads to the same similarity variable and to
    equivalent equations, differing only in the definition of the pressure-gradient
    parameter; simbl does not use it.

[^liu_2021]: Liu, Z. (2021). Compressible Falkner–Skan–Cooke boundary layer on a flat plate. *Physics of Fluids*, 33(12), 126109. DOI: [10.1063/5.0075233](https://doi.org/10.1063/5.0075233)

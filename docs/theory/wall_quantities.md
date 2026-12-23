# Wall Quantities

A similarity solution fixes the skin friction, the heat transfer and the thicknesses at every
station up to a factor of $\sqrt{Re_x}$. This page defines these wall quantities and derives their
similarity forms on a planar body, on a sharp cone and on an infinite swept wing. How to compute
them is shown on the [Wall Quantities](../user_guide/output_files/wall_quantities.md) page of the user guide.

## Definitions

The Reynolds number is $Re_x = \rho_eU_ex/\mu_e$, with the chordwise edge velocity $U_e$ (the
velocity in $\xi$) and $x$ along the surface. The wall heat flux $q_w = -k_w\,\partial T/\partial y|_w$ is
positive from the wall into the gas.

| Quantity | Definition |
|---|---|
| Chapman–Rubesin parameter at the wall | $C_w = \rho_w\mu_w/(\rho_e\mu_e)$ |
| Skin friction | $c_f = \tau_w / (\tfrac12\rho_eU_e^2)$ (with sweep: the resultant, see below) |
| Scaled wall heat flux | $q_w\sqrt{Re_x}/(\rho_eU_eh_{0,e})$, $h_{0,e} = c_pT_{0,e}$ |
| Stanton number | $St = q_w / [\rho_eU_ec_p(T_w - T_{aw})]$ |
| Reynolds-analogy factor | $2St/c_f$ |
| Adiabatic-wall temperature | $T_{aw}$, and $\Theta_{aw} = T_{aw}/T_e$ |
| Recovery factor | $r = (T_{aw} - T_e)/(T_{0,e} - T_e)$ |
| Boundary-layer thickness | $\delta_{99}$: $y$ where $u/U_e = 0.99$ |
| Displacement thickness | $\delta^* = \int_0^\infty\left(1 - \frac{\rho u}{\rho_eU_e}\right)dy$ |
| Momentum thickness | $\theta = \int_0^\infty\frac{\rho u}{\rho_eU_e}\left(1 - \frac{u}{U_e}\right)dy$ |

$St$ is based on $T_w - T_{aw}$, not on $T_w - T_e$ or $T_w - T_{0,e}$: with this reference it
changes little with the wall temperature (by 3.5 % between the 300 K and 100 K walls of the
[worked example](../user_guide/output_files/wall_quantities.md#worked-example)). $T_{aw}$ is the wall temperature of the
adiabatic solution at the same edge state and $\beta$. On an adiabatic wall $q_w = 0$ and $T_w = T_{aw}$,
so $St$ and $2St/c_f$ are undefined.

## Similarity forms

For a power-law edge velocity $U_e = U_1x^m$ with constant $\rho_e\mu_e$, the skin friction, the
wall heat flux and the thicknesses are

$$
\boxed{
c_f\sqrt{Re_x} = \sqrt{2(m+1)}\,C_wf''(0)
},
$$

$$
\boxed{
\begin{aligned}
\frac{q_w\sqrt{Re_x}}{\rho_eU_eh_{0,e}} &= -\sqrt{\frac{m+1}{2}}\,\frac{C_w}{Pr}\,S'(0), \\
S'(0) &= \frac{\Theta'(0)}{1+\lambda}, \\
\lambda &= \frac{\gamma-1}{2}M_e^2,
\end{aligned}
}
$$

$$
\boxed{
St\sqrt{Re_x} = -\sqrt{\frac{m+1}{2}}\,\frac{C_w}{Pr}\,\frac{\Theta'(0)}{\Theta_w - \Theta_{aw}},
\qquad
r = \frac{\Theta_{aw} - 1}{\lambda}
},
$$

$$
\boxed{
\begin{aligned}
\frac{\delta_{99}}{x}\sqrt{Re_x} &= \sqrt{\frac{2}{m+1}}\int_0^{\eta_{99}}\Theta\,d\eta, \\
\frac{\delta^*}{x}\sqrt{Re_x} &= \sqrt{\frac{2}{m+1}}\int_0^{\infty}(\Theta - f')\,d\eta, \\
\frac{\theta}{x}\sqrt{Re_x} &= \sqrt{\frac{2}{m+1}}\int_0^{\infty}f'(1-f')\,d\eta.
\end{aligned}
}
$$

??? details "Derivation from the Levy-Lees variables"

    With the Levy–Lees variables, $\partial\eta/\partial y = \rho U_e/\sqrt{2\xi}$ and
    $\rho_w\mu_w = C_w\rho_e\mu_e$. For a power-law edge velocity $U_e = U_1x^m$ with constant
    $\rho_e\mu_e$, $\xi = \rho_e\mu_eU_ex/(m+1)$ and

    $$
    \frac{\sqrt{2\xi}}{\rho_eU_e} = \sqrt{\frac{2}{m+1}}\,\frac{x}{\sqrt{Re_x}},
    \qquad
    m = \frac{\beta}{2-\beta}.
    $$

    The wall shear $\tau_w = \mu_w\,\partial u/\partial y|_w$, the wall heat flux and the thicknesses follow
    with these two relations. Here $S = h_0/h_{0,e}$ and $S'(0) = \Theta'(0)/(1+\lambda)$ because
    $u = 0$ at the wall.

The $\eta$ integrals are the solution methods `delta99()` (which gives $\eta_{99}$),
`displacement_thickness()` and `momentum_thickness()`; $\delta_{99}$ integrates $\Theta$ up to $\eta_{99}$,
as [`eta2y`](../user_guide/map_to_physical_space.md) does. The flat plate has $m = 0$: $c_f\sqrt{Re_x} = \sqrt2\,C_wf''(0)$.
With $\beta \ne 0$ and a compressible edge, $\rho_e\mu_e$ varies along the surface and the
power-law $\xi$ is a local estimate (see [Levy–Lees inverse transform](similarity_to_physical_coordinate_transform/levy_lees.md)).

On a flat plate ($\beta = 0$) the momentum integral gives $\theta/x\cdot\sqrt{Re_x} = c_f\sqrt{Re_x}$. The two
are computed independently (a wall derivative and a trapezoidal integral), and their difference,
about $5\times10^{-5}$ on the default grid of 500 points, falls by a factor of 4 each time the
number of points is doubled.

## Sharp cone

On a sharp cone at zero incidence the edge state is uniform ($\beta = 0$), and with
$r_w = x\sin\theta_c$ the Mangler transformation [^mangler_1948] [^lees_1956] gives
$\xi = \rho_e\mu_eU_er_w^2x/3$: the factor $m + 1$ above becomes 3. At the same $x$, edge state
and wall temperature, $c_f$, $St$ and $q_w$ are $\sqrt3$ times, and the thicknesses $1/\sqrt3$
times, those of the flat plate ([derivation](boundary_layer_equations/mangler.md#example-sharp-cone)).

## Sweep

For a `falkner_skan_cooke` solution, with $Q_e^2 = U_e^2 + W_e^2$ and $\tan\psi_p = W_e/U_e$, the
chordwise and spanwise skin frictions are reported separately, both based on the edge dynamic
pressure of the total edge velocity, together with the skin friction of the resultant wall shear
$|\tau_w| = (\tau_{w,x}^2 + \tau_{w,z}^2)^{1/2}$:

$$
\boxed{
\begin{aligned}
c_{f,x} &= \frac{\tau_{w,x}}{\tfrac12\rho_eQ_e^2},
&\quad
c_{f,x}\sqrt{Re_x} &= \sqrt{2(m+1)}\,C_wf''(0)\cos^2\psi_p, \\
c_{f,z} &= \frac{\tau_{w,z}}{\tfrac12\rho_eQ_e^2},
&\quad
c_{f,z}\sqrt{Re_x} &= \sqrt{2(m+1)}\,C_wg'(0)\sin\psi_p\cos\psi_p,
\end{aligned}
}
$$

$$
\boxed{
c_f = \frac{|\tau_w|}{\tfrac12\rho_eQ_e^2} = \left(c_{f,x}^2 + c_{f,z}^2\right)^{1/2}
}
$$

(fields `cf_x_sqrt_re_x`, `cf_z_sqrt_re_x` and `cf_sqrt_re_x`). The Stanton number uses
$\rho_eQ_ec_p(T_w - T_{aw})$, $2St/c_f$ uses the resultant $c_f$, and $Re_x = \rho_eU_ex/\mu_e$
stays chordwise:

$$
\boxed{
St\sqrt{Re_x} = -\sqrt{\frac{m+1}{2}}\,\frac{C_w}{Pr}\,\frac{\Theta'(0)\cos\psi_p}{\Theta_w - \Theta_{aw}}
},
$$

with $M_e = Q_e/a_e$ in $\lambda$, $h_{0,e}$ and $r$. The scaled heat flux and the thicknesses keep
their planar forms. At $\psi_p = 0$ all of them are the planar values, the resultant $c_f$ is
the planar $c_f$, and $c_{f,z} = 0$.

The Reynolds analogy needs the resultant. For $\beta = 0$ the crossflow profile is $g = f'$, so
the resultant shear and the Stanton number both carry $\cos\psi_p$, and with $Pr = 1$ and $C = 1$
$2St/c_f = 1$ for every $\psi_p$, as on the flat plate. With $c_{f,x}$, which carries
$\cos^2\psi_p$, the same ratio would be $1/\cos\psi_p$.

[^mangler_1948]: Mangler, W. (1948). Zusammenhang zwischen ebenen und rotationssymmetrischen Grenzschichten in kompressiblen Flüssigkeiten. *Zeitschrift für Angewandte Mathematik und Mechanik*, 28(4), 97–103. <https://doi.org/10.1002/zamm.19480280401>
[^lees_1956]: Lees, L. (1956). Laminar heat transfer over blunt-nosed bodies at hypersonic flight speeds. *Jet Propulsion*, 26(4), 259–269.

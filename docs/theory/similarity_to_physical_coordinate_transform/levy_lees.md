# Levy-Lees Inverse Transform

This page derives the map from $\eta$ to $y$ that `simbl.transform.eta2y` evaluates
(`transform="levy_lees"`, the only transform and the default for both equation families),
$\xi$ by quadrature along a body, and the wall-normal velocity of the mapped base flow.

## Coordinate derivative

The Levy-Lees variable and its wall-normal derivative (the prefactor does not depend on $y$)
are

$$
\eta = \frac{U_e}{\sqrt{2\xi}}\int_0^y\rho\,d\tilde{y},
\qquad
\frac{\partial\eta}{\partial y} = \frac{\rho U_e}{\sqrt{2\xi}}.
$$

With $\rho = \rho_e/\Theta$ at constant pressure, the inverse derivative is

$$
\frac{\partial y}{\partial\eta} = \frac{\sqrt{2\xi}}{\rho_eU_e}\,\Theta,
$$

and integrating from the wall:

$$
y(\eta) = \frac{\sqrt{2\xi}}{\rho_eU_e}\int_0^\eta\Theta\,d\tilde{\eta}.
$$

`eta2y` evaluates the integral with the cumulative trapezoidal rule on the solver's $\eta$ grid.

## The streamwise variable

$\xi = \int_0^x\rho_eU_e\mu_e\,d\tilde{x}$ depends on the edge state along the whole surface upstream of
the station.

**Uniform edge** ($\beta = 0$: flat plate, or wedge with an attached shock). $\rho_e$, $U_e$ and $\mu_e$
are constant, and

$$
\xi = \rho_e\mu_eU_ex,
\qquad
\eta = \sqrt{\frac{U_e}{2\nu_ex}}\int_0^y\frac{\rho}{\rho_e}\,d\tilde{y}.
$$

**Power-law edge with constant $\rho_e\mu_e$.** For $U_e = U_1x^m$, the incompressible streamwise
variable is $\int_0^x U_e\,d\tilde{x} = xU_e/(m+1)$, and with $\rho_e\mu_e$ constant along the
surface $\xi$ is $\rho_e\mu_e$ times it. The Hartree parameter is then $\beta = 2m/(m+1)$:

$$
\begin{aligned}
\xi &= \frac{\rho_e\mu_eU_ex}{m+1}, \\
\frac{\sqrt{2\xi}}{\rho_eU_e} &= \sqrt{\frac{2\nu_ex}{(m+1)U_e}}, \\
m &= \frac{\beta}{2-\beta}.
\end{aligned}
$$

`eta2y` uses this form, with $m$ from the station's $\beta$:

$$
y(\eta) = \sqrt{\frac{2\nu_ex}{(m+1)U_e}}\int_0^\eta\Theta\,d\tilde{\eta}.
$$

On a sharp cone (`body="cone"`, $\beta = 0$ only) the Mangler transformation gives
$\xi = \rho_e\mu_eU_er_w^2x/3$ with $\eta$ scaled by $r_w$, so $m + 1$ is replaced by 3 and $y$ is
the flat-plate $y$ divided by $\sqrt{3}$ (see [Mangler transformation](../boundary_layer_equations/mangler.md)).

!!! warning "Limits of the power-law form"
    In compressible flow with $m\neq 0$ the edge state is not uniform: $c_p\,dT_e = -U_e\,dU_e$,
    so $T_e$, $\mu_e$, $\rho_e$ and $M_e$ change along the surface, and $\rho_e\mu_e$ is not constant.
    The power-law $\xi$ is then a local estimate, and $y$ is off by the factor
    $\sqrt{\xi_{\text{true}}/\xi}$. It is exact for $\beta = 0$. For an edge state that varies along the
    surface, $\xi$ should come from a quadrature of $\rho_eU_e\mu_e$ over the surface, which
    `eta2y` does for an edge distribution ([$\xi$ by quadrature](#xi-by-quadrature)).

## $\xi$ by quadrature

$$
\xi(x) = \int_{x_0}^{x} \rho_e\mu_eU_er_w^{2j}\,d\tilde x,
\qquad j = 0 \text{ (planar)},\ 1 \text{ (body of revolution)}.
$$

With $s = x - x_0$ and the integrand $\xi_x = d\xi/dx = \rho_e\mu_eU_er_w^{2j}$, simbl takes $\xi_x$ on each
interval $[s_i, s_{i+1}]$ as the power law through its end values,

$$
\boxed{
\begin{aligned}
\xi_x &= \xi_{x,i}\left(\frac{s}{s_i}\right)^{n_i}, \\
n_i &= \frac{\ln(\xi_{x,i+1}/\xi_{x,i})}{\ln(s_{i+1}/s_i)}, \\
\int_{s_i}^{s_{i+1}} \xi_x\,ds &= \frac{\xi_{x,i+1}s_{i+1} - \xi_{x,i}s_i}{n_i + 1}.
\end{aligned}
}
$$

On the first interval, $\xi_x$ is the power law of the second interval when $\xi_x(x_0) = 0$ (a
stagnation point, a power-law start, the tip of a cone), which gives $\xi_{x,1}s_1/(n_1+1)$, and
the trapezoid rule when $\xi_x(x_0) > 0$ (a sharp leading edge with $U_e(x_0) > 0$ on a planar body).

The rule is exact for a power-law edge (a wedge, a flat plate, a sharp cone) on any spacing,
and second order for a smooth edge. A rule built on polynomials (trapezoid, Simpson, a
spline) drops to order $1 + m$ near a power-law start, where $\xi_x \propto s^m$: with $m = 0.1$,
the closed-form $\xi$ to $10^{-8}$ would need more than $10^7$ stations. Measured errors of
$\xi$ (largest relative error for $x \ge 0.05$ m on $[0, 0.5]$ m, the edge of the
[worked example](../../user_guide/configuration/edge_distribution.md#worked-example)):

| intervals | 10 | 40 | 160 | 640 |
|---|---|---|---|---|
| uniform | $4.0\times10^{-3}$ | $2.6\times10^{-4}$ | $1.6\times10^{-5}$ | $1.0\times10^{-6}$ |
| clustered at $x_0$ | $6.1\times10^{-3}$ | $3.8\times10^{-4}$ | $2.4\times10^{-5}$ | $1.5\times10^{-6}$ |
| power law $U_e = U_1s^{0.1}$, either spacing | $\le 2\times10^{-15}$ | | | |

The local divisor $k = \xi_x\,s/\xi$ is $m + 1 + 2j$ for a power-law edge (1 for a flat plate, 3
for a sharp cone). It carries the $x$-dependence of the wall quantities: `wall_quantities(...,
xi_divisor=k)` gives $c_f\sqrt{Re_x}$, $St\sqrt{Re_x}$ and the thicknesses of a station, with
$Re_x = \rho_eU_e(x - x_0)/\mu_e$.

## Wall-normal velocity

The base-flow mapping ([Map To Physical Space](../../user_guide/map_to_physical_space.md)) needs
the wall-normal velocity $v$ of each mapped profile as well as $y(\eta)$.

**Power-law edge.**
The wall-normal velocity comes from the stream function $\psi = \sqrt{2\xi}\,f$
with $\rho v = -\partial\psi/\partial x$ at fixed $y$ and local similarity:

$$
\boxed{
v = \sqrt{\frac{(m+1)\,\nu_e U_e}{2x}}
\left[\left(1 - \beta + \beta\,\frac{U_e^2}{a_e^2}\right) f' \int_0^\eta \Theta\, d\hat\eta
- \Theta f\right]
}.
$$

The factor $1 - \beta + \beta U_e^2/a_e^2$ carries the change of $U_e$ and of the
isentropic edge density along $x$.

On an infinite swept wing $U_e$ is the chordwise edge velocity. $W_e$ is constant along the chord,
so $Q_e\,dQ_e = U_e\,dU_e$ and the Mach-number factor is the chordwise $U_e^2/a_e^2 = M_e^2\cos^2\psi_p$,
not $M_e^2$.

**Edge distribution.**
With an edge distribution, $\xi$ and $\beta$ are those of the stations, and the wall-normal
velocity follows from the stream function with $\partial f/\partial\xi = 0$:

$$
\boxed{
v = \frac{\mu_eU_er_w^{\,j}}{\sqrt{2\xi}}
\left[\left(1 - \beta - 2\frac{d\ln\rho_e}{d\ln\xi} - 2j\frac{d\ln r_w}{d\ln\xi}\right)
f'\int_0^\eta\Theta\,d\hat\eta - \Theta f\right]
}.
$$

$d\ln\rho_e/d\ln\xi$ comes from the `dens_edge` column by the same differences as $\beta$
([local $\beta$](../local_similarity.md#the-local-beta)), so
an edge that is not isentropic (a blunt body whose boundary layer swallows the entropy layer) is
mapped with its own density. Without that column it comes from the isentropic relation
$d\ln\rho_e = -(U_e/a_e)^2\,d\ln U_e$, with the chordwise $U_e/a_e = M_e\cos\psi_p$, which for a
power-law edge gives the factor $1 - \beta + \beta M_e^2$ of the power-law mapping.

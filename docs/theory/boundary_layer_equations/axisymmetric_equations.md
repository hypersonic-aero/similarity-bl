## Assumptions

All assumptions of this page are collected here.

- Steady, laminar flow past an axisymmetric body aligned with the oncoming stream.
  Every meridional plane (a plane through the axis) sees the same flow, and the
  velocity has no component around the axis (no swirl).
- Calorically perfect gas: constant $\gamma$, $c_p$ and $Pr$, static enthalpy
  $h = c_p T$, total enthalpy $h_0 = h + u^2/2$.
- Newtonian fluid with Stokes' hypothesis. The viscosity depends on temperature
  (Sutherland or power law), and the conductivity is $k = \mu c_p/Pr$.
- The edge state varies along the surface: $U_e(x)$, $T_e(x)$, $\rho_e(x)$,
  $\mu_e(x)$, $p_e(x)$ and $M_e(x)$ are set by the inviscid outer flow. Because the
  outer flow is inviscid and adiabatic, the edge total enthalpy $h_{0,e}$ is the
  same at every station.
- Thin layer in three senses:
    - thin compared with the streamwise length, $\varepsilon = \delta/L \ll 1$
      (large $Re_L$);
    - thin compared with the body radius, $\varepsilon_r = \delta\cos\phi/r_w \ll 1$
      (transverse curvature, defined below);
    - thin compared with the radius of curvature of the wall in the meridional
      plane, $\kappa\delta \ll 1$ (longitudinal curvature).

## Geometry and Coordinates

The coordinates follow the wall in the meridional plane.

| Symbol | Meaning |
|---|---|
| $x$ | Arc length along the wall in the meridional plane, measured from the nose |
| $y$ | Distance from the wall along its normal |
| $u$, $v$ | Velocity components along $x$ and $y$ |
| $r_w(x)$ | Body radius, measured from the axis and perpendicular to it |
| $\phi(x)$ | Angle between the wall tangent and the axis |
| $\kappa(x)$ | Curvature of the wall in the meridional plane (positive for a convex wall) |
| $r$ | Distance of a point from the axis |
| $j$ | $0$ for planar flow, $1$ for a body of revolution |

Moving a distance $dx$ along the wall changes the body radius by $dx\sin\phi$:

$$
\frac{dr_w}{dx}
=
\sin\phi
$$

The wall normal is tilted by $\phi$ against the radial direction, so a point at
height $y$ above the wall lies at the distance

$$
r(x,y)
=
r_w(x)+y\cos\phi(x)
$$

from the axis.

## Boundary-Layer Equations

For a body of revolution the compressible laminar boundary-layer equations differ
from the [planar ones](2d_equations.md) in one place only: the continuity
equation carries the body radius $r_w$. Momentum and energy keep their planar
form. With the index $j$, both cases are written as one system
(see for example [^schlichting_2017][^cebeci_2005]):

$$
\boxed{
\begin{aligned}
    \frac{\partial(\rho ur_w^{\,j})}{\partial x}
    +\frac{\partial(\rho vr_w^{\,j})}{\partial y}
    &=0,
    \\
    \rho u\frac{\partial u}{\partial x}
    +\rho v\frac{\partial u}{\partial y}
    &=
    \rho_eU_e\frac{dU_e}{dx}
    +\frac{\partial}{\partial y}
    \left(\mu\frac{\partial u}{\partial y}\right),
    \\
    \rho u\frac{\partial h_0}{\partial x}
    +\rho v\frac{\partial h_0}{\partial y}
    &=
    \frac{\partial}{\partial y}
    \left(\frac{\mu}{Pr}\frac{\partial h_0}{\partial y}\right)
    +\frac{\partial}{\partial y}
    \left[
        \left(1-\frac{1}{Pr}\right)\mu u
        \frac{\partial u}{\partial y}
    \right],
    \\[0.5em]
    j
    &=
    \begin{cases}
        0 & \text{planar},
        \\
        1 & \text{axisymmetric}.
    \end{cases}
\end{aligned}
}
$$

??? details "Derivation from the body-fitted equations"

    ### Body-Fitted Governing Equations

    The starting point is the steady compressible Navier–Stokes system written in
    the body-fitted coordinates $(x, y)$. The wall curvature enters through the
    metric factor $1+\kappa y$ (the length of a line element along $x$ at height
    $y$ divided by $dx$), the body of revolution through the factor $r^j$.
    Because $h$ denotes the static enthalpy, the metric factor is always written out.

    **Continuity.** The mass balance of a ring-shaped element, divided by its
    volume, gives the conservative form

    $$
    \frac{1}{\left(1+\kappa y\right)r^j}
    \left[
        \frac{\partial\left(\rho r^ju\right)}{\partial x}
        +
        \frac{\partial\left[\rho\left(1+\kappa y\right)r^jv\right]}{\partial y}
    \right]
    =
    0
    $$

    Expanding the derivatives with $\partial r/\partial x = (1+\kappa y)\sin\phi$
    and $\partial r/\partial y = \cos\phi$ gives

    $$
    \frac{1}{1+\kappa y}\frac{\partial(\rho u)}{\partial x}
    +
    \frac{\partial(\rho v)}{\partial y}
    +
    \frac{\kappa\rho v}{1+\kappa y}
    +
    j\,\rho\,\frac{u\sin\phi+v\cos\phi}{r}
    =
    0
    $$

    The last term is new compared with a curved planar wall. The fluid moves away
    from the axis with the speed $u\sin\phi+v\cos\phi$, and a ring of fluid is
    stretched as it moves outward.

    **Stresses.** That stretching is a normal strain rate around the axis,

    $$
    e_{\theta\theta}
    =
    j\,\frac{u\sin\phi+v\cos\phi}{r}
    $$

    where $\theta$ is the azimuth. The velocity divergence is the sum of the three
    normal strain rates,

    $$
    \nabla\cdot\boldsymbol{u}
    =
    \frac{1}{1+\kappa y}
    \left(
        \frac{\partial u}{\partial x}
        +\kappa v
    \right)
    +\frac{\partial v}{\partial y}
    +e_{\theta\theta}
    $$

    and with Stokes' hypothesis the stresses that appear in the equations are

    $$
    \begin{aligned}
        \tau_{xx}
        &=
        \frac{2\mu}{1+\kappa y}
        \left(
            \frac{\partial u}{\partial x}
            +\kappa v
        \right)
        -\frac{2}{3}\mu\,\nabla\cdot\boldsymbol{u},
        \\
        \tau_{yy}
        &=
        2\mu\frac{\partial v}{\partial y}
        -\frac{2}{3}\mu\,\nabla\cdot\boldsymbol{u},
        \\
        \tau_{\theta\theta}
        &=
        2\mu e_{\theta\theta}
        -\frac{2}{3}\mu\,\nabla\cdot\boldsymbol{u},
        \\
        \tau_{xy}
        &=
        \mu\left(
            \frac{1}{1+\kappa y}\frac{\partial v}{\partial x}
            +\frac{\partial u}{\partial y}
            -\frac{\kappa u}{1+\kappa y}
        \right).
    \end{aligned}
    $$

    The term $-\kappa u/(1+\kappa y)$ in the shear stress ensures that a rigid
    rotation about the centre of curvature is stress-free.

    **Momentum.** On a small piece of a ring, the hoop stress $\tau_{\theta\theta}$
    pulls on the two cut faces, which are inclined to each other, so the two forces
    add up to a net force toward the axis, with components $-\sin\phi$ along $x$ and $-\cos\phi$
    along $y$. Adding this force to the stress divergence written in the body-fitted
    coordinates gives the streamwise momentum equation

    $$
    \begin{aligned}
    \rho\left(
        \frac{u}{1+\kappa y}\frac{\partial u}{\partial x}
        +v\frac{\partial u}{\partial y}
        +\frac{\kappa uv}{1+\kappa y}
    \right)
    &=
    -\frac{1}{1+\kappa y}\frac{\partial p}{\partial x}
    +\frac{1}{1+\kappa y}\frac{\partial\tau_{xx}}{\partial x}
    \\
    &\quad
    +\frac{\partial\tau_{xy}}{\partial y}
    +\frac{2\kappa\tau_{xy}}{1+\kappa y}
    \\
    &\quad
    +j\left[
        \left(\tau_{xx}-\tau_{\theta\theta}\right)\frac{\sin\phi}{r}
        +\tau_{xy}\frac{\cos\phi}{r}
    \right]
    \end{aligned}
    $$

    and the wall-normal momentum equation is

    $$
    \begin{aligned}
    \rho\left(
        \frac{u}{1+\kappa y}\frac{\partial v}{\partial x}
        +v\frac{\partial v}{\partial y}
        -\frac{\kappa u^2}{1+\kappa y}
    \right)
    &=
    -\frac{\partial p}{\partial y}
    +\frac{1}{1+\kappa y}\frac{\partial\tau_{xy}}{\partial x}
    \\
    &\quad
    +\frac{\partial\tau_{yy}}{\partial y}
    +\frac{\kappa\left(\tau_{yy}-\tau_{xx}\right)}{1+\kappa y}
    \\
    &\quad
    +j\left[
        \tau_{xy}\frac{\sin\phi}{r}
        +\left(\tau_{yy}-\tau_{\theta\theta}\right)\frac{\cos\phi}{r}
    \right]
    \end{aligned}
    $$

    Terms with $\kappa$ come from the wall curvature, terms with $j$ from the body
    radius.

    **Energy.** In terms of the static enthalpy, with the conduction term written
    as the divergence of $k\nabla T$ in the body-fitted coordinates,

    $$
    \begin{aligned}
        \rho\left(
            \frac{u}{1+\kappa y}\frac{\partial h}{\partial x}
            +v\frac{\partial h}{\partial y}
        \right)
        &=
        \frac{u}{1+\kappa y}\frac{\partial p}{\partial x}
        +v\frac{\partial p}{\partial y}
        \\
        &\quad
        +\frac{1}{1+\kappa y}\frac{\partial}{\partial x}
        \left(\frac{k}{1+\kappa y}\frac{\partial T}{\partial x}\right)
        +\frac{\partial}{\partial y}
        \left(k\frac{\partial T}{\partial y}\right)
        \\
        &\quad
        +\frac{\kappa k}{1+\kappa y}\frac{\partial T}{\partial y}
        +j\left[
            \frac{k\sin\phi}{\left(1+\kappa y\right)r}\frac{\partial T}{\partial x}
            +\frac{k\cos\phi}{r}\frac{\partial T}{\partial y}
        \right]
        +\Phi
    \end{aligned}
    $$

    where $\Phi$ adds up the products of every stress with the matching strain rate,

    $$
    \begin{aligned}
        \Phi
        &=
        \frac{\tau_{xx}}{1+\kappa y}
        \left(
            \frac{\partial u}{\partial x}
            +\kappa v
        \right)
        +\tau_{yy}\frac{\partial v}{\partial y}
        +\tau_{\theta\theta}e_{\theta\theta}
        \\
        &\quad
        +\tau_{xy}
        \left(
            \frac{1}{1+\kappa y}\frac{\partial v}{\partial x}
            +\frac{\partial u}{\partial y}
            -\frac{\kappa u}{1+\kappa y}
        \right).
    \end{aligned}
    $$

    The perfect-gas law and $\mu(T)$, $k(T)$ close the system. With $\kappa = 0$
    and $j = 0$ these are the planar Cartesian equations.

    ### Order-of-Magnitude Analysis

    Each equation contains its planar terms, terms with $\kappa$, and geometric
    terms with $\sin\phi/r$ or $\cos\phi/r$. The scales are those of the planar
    analysis: $x\sim L$, $y\sim\delta$, $u\sim U_e$, $v\sim V$,
    $\varepsilon=\delta/L\ll1$. Two more scales describe the geometry.

    **Geometric scales.** The radius grows along the surface; integrating
    $dr_w/dx=\sin\phi$ from the nose gives $r_w\sim L\sin\phi$, hence

    $$
    \frac{\sin\phi}{r_w}
    \sim
    \frac{1}{L}
    $$

    The factor $\cos\phi/r_w$ is measured against the layer thickness through the
    transverse-curvature parameter

    $$
    \varepsilon_r
    =
    \frac{\delta\cos\phi}{r_w},
    \quad\text{so that}\quad
    \frac{\cos\phi}{r_w}
    =
    \frac{\varepsilon_r}{\delta}
    $$

    In terms of $\varepsilon_r$ the distance from the axis is

    $$
    r
    =
    r_w
    \Biggl(
        1
        +
        \underbrace{
        \frac{y\cos\phi}{r_w}
        }_{\mathcal{O}(\varepsilon_r)}
    \Biggr)
    $$

    For a layer that is thin compared with the body radius, $\varepsilon_r\ll1$, and
    $r$ is replaced with $r_w$ in every geometric term. Note that $\varepsilon_r$ is
    a parameter of its own: it measures $\delta$ against $r_w$, not against $L$.

    The $\kappa$ terms are those of a curved planar wall, with $\rho$ as a factor
    and $\mu$, $k$ inside the stresses and the heat flux. Relative to the leading
    terms they carry an extra factor $\kappa\delta$; for $\kappa\delta\ll1$ they
    are dropped and $1+\kappa y$ is replaced by one.

    **Continuity.** As in planar flow, the wall-normal mass-flux derivative must
    balance the streamwise one, so $V\sim\varepsilon U_e$. The geometric term
    $\rho u\sin\phi/r$ is as large as the planar terms, so it is kept. The term
    $\rho v\cos\phi/r$ is smaller by the factor $\varepsilon_r$ and is dropped.

    **Streamwise momentum.** With the stresses inserted, the divergence cancels in
    the normal-stress difference,

    $$
    \tau_{xx}-\tau_{\theta\theta}
    =
    2\mu\left(
        \frac{\partial u}{\partial x}
        -e_{\theta\theta}
    \right)
    $$

    The velocity gradients scale as

    $$
    \begin{aligned}
    \frac{\partial u}{\partial x}
    &\sim
    \frac{\partial v}{\partial y}
    \sim
    \frac{U_e}{L},
    \\
    \frac{\partial u}{\partial y}
    &\sim
    \frac{U_e}{\delta},
    \\
    \frac{\partial v}{\partial x}
    &\sim
    \frac{\varepsilon U_e}{L}
    \end{aligned}
    $$

    and the hoop strain rate as

    $$
    e_{\theta\theta}
    =
    \underbrace{
    u\frac{\sin\phi}{r}
    }_{U_e/L}
    +
    \underbrace{
    v\frac{\cos\phi}{r}
    }_{\varepsilon U_e\,\varepsilon_r/\delta=\varepsilon_rU_e/L}
    \sim
    \frac{U_e}{L}
    $$

    so that $\nabla\cdot\boldsymbol{u}\sim U_e/L$ as well. Convection balances
    wall-normal diffusion; this balance does not involve the geometry, so the
    thickness scale is the planar one,

    $$
    \mu_e\frac{U_e}{\delta^2}
    \sim
    \rho_e\frac{U_e^2}{L},
    \qquad
    \varepsilon^2
    \sim
    Re_L^{-1}
    $$

    The transverse-curvature term $\mu(\cos\phi/r)\,\partial u/\partial y$ (from
    $\tau_{xy}\cos\phi/r$) is smaller than the wall-normal diffusion
    $\partial(\mu\,\partial u/\partial y)/\partial y$ by the factor $\varepsilon_r$.
    With variable viscosity the remaining stress terms do not combine into a
    Laplacian, so each is estimated separately:

    $$
    \begin{aligned}
        &2\underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial u}{\partial x}\right)}
            _{\mu_eU_e/L^2}
        \;-\;\frac{2}{3}\underbrace{\frac{\partial}{\partial x}
            \left(\mu\,\nabla\cdot\boldsymbol{u}\right)}
            _{\mu_eU_e/L^2}
        \;+\;\underbrace{\frac{\partial}{\partial y}
            \left(\mu\frac{\partial v}{\partial x}\right)}
            _{\mu_eU_e/L^2}
        \\
        &\quad
        \;+\;2\underbrace{\mu\frac{\sin\phi}{r}
            \left(\frac{\partial u}{\partial x}-e_{\theta\theta}\right)}
            _{\mu_eU_e/L^2}
        \;+\;\underbrace{\mu\frac{\cos\phi}{r}
            \frac{\partial v}{\partial x}}
            _{\varepsilon_r\mu_eU_e/L^2}
    \end{aligned}
    $$

    The thickness balance expresses the viscous scales through the convective
    scale $\rho_eU_e^2/L$,

    $$
    \mu_e\frac{U_e}{L^2}
    =
    \varepsilon^2\mu_e\frac{U_e}{\delta^2}
    \sim
    \varepsilon^2\rho_e\frac{U_e^2}{L},
    \qquad
    \varepsilon_r\mu_e\frac{U_e}{L^2}
    \sim
    \varepsilon_r\varepsilon^2\rho_e\frac{U_e^2}{L}
    $$

    and division by $\rho_eU_e^2/L$ gives their orders relative to the leading
    terms:

    $$
    \begin{aligned}
        &2\underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial u}{\partial x}\right)}
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        \;-\;\frac{2}{3}\underbrace{\frac{\partial}{\partial x}
            \left(\mu\,\nabla\cdot\boldsymbol{u}\right)}
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        \;+\;\underbrace{\frac{\partial}{\partial y}
            \left(\mu\frac{\partial v}{\partial x}\right)}
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        \\
        &\quad
        \;+\;2\underbrace{\mu\frac{\sin\phi}{r}
            \left(\frac{\partial u}{\partial x}-e_{\theta\theta}\right)}
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        \;+\;\underbrace{\mu\frac{\cos\phi}{r}
            \frac{\partial v}{\partial x}}
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon_r\varepsilon^2)}}
    \end{aligned}
    $$

    For $\varepsilon\rightarrow0$ and $\varepsilon_r\rightarrow0$ every geometric
    term drops out, and the streamwise momentum equation is the planar one:

    $$
    \boxed{
    \rho\left(
        u\frac{\partial u}{\partial x}
        +v\frac{\partial u}{\partial y}
    \right)
    =
    -\frac{\partial p}{\partial x}
    +\frac{\partial}{\partial y}
    \left(\mu\frac{\partial u}{\partial y}\right)
    }
    $$

    **Wall-normal momentum.** Here the normal-stress difference is
    $\tau_{yy}-\tau_{\theta\theta}=2\mu(\partial v/\partial y-e_{\theta\theta})$.
    The convective terms are of order $\varepsilon\rho_eU_e^2/L$, a factor
    $\varepsilon^2$ below the pressure-gradient scale $\rho_eU_e^2/\delta$. The
    stress terms scale as

    $$
    \begin{aligned}
        &\underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial u}{\partial y}\right)}
            _{\mu_eU_e/(L\delta)}
        \;+\;\underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial v}{\partial x}\right)}
            _{\varepsilon\mu_eU_e/L^2}
        \;+\;2\underbrace{\frac{\partial}{\partial y}
            \left(\mu\frac{\partial v}{\partial y}\right)}
            _{\mu_eU_e/(L\delta)}
        \;-\;\frac{2}{3}\underbrace{\frac{\partial}{\partial y}
            \left(\mu\,\nabla\cdot\boldsymbol{u}\right)}
            _{\mu_eU_e/(L\delta)}
        \\
        &\quad
        \;+\;\underbrace{\mu\frac{\sin\phi}{r}
            \frac{\partial u}{\partial y}}
            _{\mu_eU_e/(L\delta)}
        \;+\;\underbrace{\mu\frac{\sin\phi}{r}
            \frac{\partial v}{\partial x}}
            _{\varepsilon\mu_eU_e/L^2}
        \;+\;2\underbrace{\mu\frac{\cos\phi}{r}
            \left(\frac{\partial v}{\partial y}-e_{\theta\theta}\right)}
            _{\varepsilon_r\mu_eU_e/(L\delta)}
    \end{aligned}
    $$

    With the thickness balance, $\mu_eU_e/(L\delta)\sim\varepsilon\rho_eU_e^2/L$ and
    $\varepsilon\mu_eU_e/L^2\sim\varepsilon^3\rho_eU_e^2/L$. Relative to
    $\rho_eU_e^2/\delta$:

    $$
    \begin{aligned}
        &\underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial u}{\partial y}\right)}
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        \;+\;\underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial v}{\partial x}\right)}
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^4)}}
        \;+\;2\underbrace{\frac{\partial}{\partial y}
            \left(\mu\frac{\partial v}{\partial y}\right)}
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        \;-\;\frac{2}{3}\underbrace{\frac{\partial}{\partial y}
            \left(\mu\,\nabla\cdot\boldsymbol{u}\right)}
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        \\
        &\quad
        \;+\;\underbrace{\mu\frac{\sin\phi}{r}
            \frac{\partial u}{\partial y}}
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        \;+\;\underbrace{\mu\frac{\sin\phi}{r}
            \frac{\partial v}{\partial x}}
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^4)}}
        \;+\;2\underbrace{\mu\frac{\cos\phi}{r}
            \left(\frac{\partial v}{\partial y}-e_{\theta\theta}\right)}
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon_r\varepsilon^2)}}
    \end{aligned}
    $$

    Nothing balances the pressure gradient, so the pressure is constant across the
    layer, as in planar flow:

    $$
    \boxed{
    \frac{\partial p}{\partial y}
    =
    0
    }
    $$

    **Energy.** All terms of the compressible energy equation are scaled. With the
    stresses inserted, the dissipation is the planar one plus the square of
    $e_{\theta\theta}$. With $\partial p/\partial y=0$ and a static-enthalpy
    difference $\Delta h$ across the layer, the scales are

    $$
    \begin{aligned}
        &\underbrace{\rho u\frac{\partial h}{\partial x}}_{\rho_eU_e\Delta h/L}
        +\underbrace{\rho v\frac{\partial h}{\partial y}}_{\rho_eU_e\Delta h/L}
        =
        \underbrace{u\frac{dp_e}{dx}}_{\rho_eU_e^3/L}
        +\underbrace{\frac{\partial}{\partial x}\left(k\frac{\partial T}{\partial x}\right)}_{k_e\Delta T/L^2}
        +\underbrace{\frac{\partial}{\partial y}\left(k\frac{\partial T}{\partial y}\right)}_{k_e\Delta T/\delta^2}
        \\
        &\quad
        +\underbrace{k\frac{\sin\phi}{r}\frac{\partial T}{\partial x}}_{k_e\Delta T/L^2}
        \quad
        +\underbrace{k\frac{\cos\phi}{r}\frac{\partial T}{\partial y}}_{\varepsilon_rk_e\Delta T/\delta^2}
        \\
        &\quad
        +2\,\underbrace{\mu\left(\frac{\partial u}{\partial x}\right)^2}_{\mu_eU_e^2/L^2}
        \quad
        +2\,\underbrace{\mu\left(\frac{\partial v}{\partial y}\right)^2}_{\mu_eU_e^2/L^2}
        \quad
        +2\,\underbrace{\mu e_{\theta\theta}^2}_{\mu_eU_e^2/L^2}
        \quad
        -\frac{2}{3}\,\underbrace{\mu\left(\nabla\cdot\boldsymbol{u}\right)^2}_{\mu_eU_e^2/L^2}
        \\
        &\quad
        +\underbrace{\mu\left(\frac{\partial u}{\partial y}\right)^2}_{\mu_eU_e^2/\delta^2}
        \quad
        +2\,\underbrace{\mu\frac{\partial u}{\partial y}\frac{\partial v}{\partial x}}_{\mu_eU_e^2/L^2}
        \quad
        +\underbrace{\mu\left(\frac{\partial v}{\partial x}\right)^2}_{\varepsilon^2\mu_eU_e^2/L^2}
    \end{aligned}
    $$

    With $k_e\Delta T=\mu_e\Delta h/Pr$ and the thickness balance, division by
    $\rho_eU_e\Delta h/L$ gives

    $$
    \begin{aligned}
        &\underbrace{\rho u\frac{\partial h}{\partial x}}_{\mathcal{O}(1)}
        +\underbrace{\rho v\frac{\partial h}{\partial y}}_{\mathcal{O}(1)}
        =
        \underbrace{u\frac{dp_e}{dx}}_{\mathcal{O}(U_e^2/\Delta h)}
        +\underbrace{\frac{\partial}{\partial x}\left(k\frac{\partial T}{\partial x}\right)}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2/Pr)}}
        +\underbrace{\frac{\partial}{\partial y}\left(k\frac{\partial T}{\partial y}\right)}_{\mathcal{O}(1/Pr)}
        \\
        &\quad
        +\underbrace{k\frac{\sin\phi}{r}\frac{\partial T}{\partial x}}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2/Pr)}}
        \quad
        +\underbrace{k\frac{\cos\phi}{r}\frac{\partial T}{\partial y}}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon_r/Pr)}}
        \\
        &\quad
        +2\,\underbrace{\mu\left(\frac{\partial u}{\partial x}\right)^2}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        \quad
        +2\,\underbrace{\mu\left(\frac{\partial v}{\partial y}\right)^2}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        \\
        &\quad
        +2\,\underbrace{\mu e_{\theta\theta}^2}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        \quad
        -\frac{2}{3}\,\underbrace{\mu\left(\nabla\cdot\boldsymbol{u}\right)^2}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        \\
        &\quad
        +\underbrace{\mu\left(\frac{\partial u}{\partial y}\right)^2}_{\mathcal{O}(U_e^2/\Delta h)}
        \quad
        +2\,\underbrace{\mu\frac{\partial u}{\partial y}\frac{\partial v}{\partial x}}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        \quad
        +\underbrace{\mu\left(\frac{\partial v}{\partial x}\right)^2}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^4U_e^2/\Delta h)}}
    \end{aligned}
    $$

    The retained shear dissipation $\mu(\partial u/\partial y)^2$ has the same
    relative order $U_e^2/\Delta h$ as the pressure work, without a factor $1/Pr$;
    only the conduction term carries $1/Pr$. All geometric terms drop out, and the
    energy equation is the planar one:

    $$
    \boxed{
    \rho\left(
        u\frac{\partial h}{\partial x}
        +v\frac{\partial h}{\partial y}
    \right)
    =
    u\frac{dp_e}{dx}
    +\frac{\partial}{\partial y}
    \left(k\frac{\partial T}{\partial y}\right)
    +\mu\left(\frac{\partial u}{\partial y}\right)^2
    }
    $$

    **Summary of the geometric terms.** Orders are relative to the leading terms of
    each equation. Only the lateral-spreading term of the continuity equation
    survives.

    | Equation | Geometric term | Relative order | |
    |---|---|---|---|
    | Continuity | $\rho u\,\sin\phi/r$ | $\mathcal{O}(1)$ | retained |
    | | $\rho v\,\cos\phi/r$ | $\mathcal{O}(\varepsilon_r)$ | neglected |
    | Streamwise momentum | $2\mu\left(\partial u/\partial x-e_{\theta\theta}\right)\sin\phi/r$ | $\mathcal{O}(\varepsilon^2)$ | neglected |
    | | $\mu\left(\partial u/\partial y\right)\cos\phi/r$ | $\mathcal{O}(\varepsilon_r)$ | neglected |
    | | $\mu\left(\partial v/\partial x\right)\cos\phi/r$ | $\mathcal{O}(\varepsilon_r\varepsilon^2)$ | neglected |
    | Wall-normal momentum | $\mu\left(\partial u/\partial y\right)\sin\phi/r$ | $\mathcal{O}(\varepsilon^2)$ | neglected |
    | | $\mu\left(\partial v/\partial x\right)\sin\phi/r$ | $\mathcal{O}(\varepsilon^4)$ | neglected |
    | | $2\mu\left(\partial v/\partial y-e_{\theta\theta}\right)\cos\phi/r$ | $\mathcal{O}(\varepsilon_r\varepsilon^2)$ | neglected |
    | Energy | $k\left(\partial T/\partial x\right)\sin\phi/r$ | $\mathcal{O}(\varepsilon^2/Pr)$ | neglected |
    | | $k\left(\partial T/\partial y\right)\cos\phi/r$ | $\mathcal{O}(\varepsilon_r/Pr)$ | neglected |
    | | $2\mu e_{\theta\theta}^2$ | $\mathcal{O}(\varepsilon^2U_e^2/\Delta h)$ | neglected |

    The transverse-curvature terms (those with $\cos\phi/r$) are first order in
    $\varepsilon_r = \delta\cos\phi/r_w$; they are dropped because the layer is thin
    compared with the body radius, not because they are $\mathcal{O}(\varepsilon^2)$.

    ### Axisymmetric Boundary-Layer Equations

    Without the neglected terms, with $r=r_w$ and $\sin\phi=dr_w/dx$, the continuity
    equation becomes

    $$
    \frac{\partial(\rho u)}{\partial x}
    +
    \underbrace{
    \frac{\rho u}{r_w}\frac{dr_w}{dx}
    }_{\text{lateral spreading}}
    +\frac{\partial(\rho v)}{\partial y}
    =
    0
    $$

    Multiplying by $r_w$, which depends on $x$ only, and combining the first two
    terms by the product rule:

    $$
    \frac{\partial(\rho ur_w)}{\partial x}
    +\frac{\partial(\rho vr_w)}{\partial y}
    =
    0
    $$

    Lateral spreading is the only geometric effect at leading order. Where $r_w$
    increases, the fluid of the layer is distributed over a larger circumference,
    and the layer is thinner than the planar layer under the same edge conditions.

    The momentum and energy equations are the planar ones, and so is the
    total-enthalpy equation obtained from them. Writing the pressure gradient with
    the edge Euler equation and combining the planar and the axisymmetric
    continuity equations with the index $j$ gives the system at the top of this
    page; the boundary conditions are those of the planar layer.

    **Validity of $\varepsilon_r\ll1$.** Two cases need attention. On a blunt nose
    of radius $R$, $r_w=R\sin(x/R)$ and $\phi=\pi/2-x/R$, so $\cos\phi=\sin(x/R)$
    and

    $$
    \varepsilon_r
    =
    \frac{\delta\cos\phi}{r_w}
    =
    \frac{\delta\sin(x/R)}{R\sin(x/R)}
    =
    \frac{\delta}{R}
    $$

    The condition only requires the layer to be thin compared with the nose radius,
    which holds at high Reynolds number, so the stagnation point is included. On a
    long slender body, for example a cylinder aligned with the flow, $\phi=0$ and
    $\varepsilon_r=\delta/r_w$ grows downstream; once $\delta$ is comparable with
    $r_w$, $r$ can no longer be replaced with $r_w$ and the equations above do not
    apply.

The energy equation is written for the total enthalpy $h_0$. For $j=0$ the
continuity equation is the planar one; for $j=1$ the factor $r_w$ accounts for
the growing circumference of the body.

### Boundary Conditions

At the wall the fluid sticks and does not pass through the surface, and either the
wall temperature is prescribed or the wall is adiabatic. Far from the wall the
velocity and the total enthalpy reach their edge values:

$$
\begin{aligned}
    y=0:
    &\quad
    u=0,
    \quad
    v=0,
    \quad
    h_0=h_w
    \ \text{or}\
    \frac{\partial h_0}{\partial y}=0,
    \\
    y\rightarrow\infty:
    &\quad
    u\rightarrow U_e,
    \quad
    h_0\rightarrow h_{0,e},
\end{aligned}
$$

with $h_w = c_pT_w$ for a prescribed wall temperature. They are the conditions
of the planar layer; the body radius does not enter them.

### Outer Flow and Closure

The pressure does not change across the layer (shown in the derivation above), so
it equals the edge pressure $p_e(x)$. The inviscid edge flow relates its gradient
to the edge velocity:

$$
-\frac{dp_e}{dx}
=\rho_e U_e\frac{dU_e}{dx}
$$

This relation has been used for the pressure-gradient term of the momentum
equation above. With constant pressure across the layer, the perfect-gas
law gives the density from the temperature,

$$
\frac{\rho}{\rho_e}=\frac{T_e}{T}
$$

and the temperature follows from $h_0 = c_pT + u^2/2$. The viscosity follows from
$\mu(T)$.

The [Mangler transformation](mangler.md) turns these equations into the planar
Levy–Lees equations.

[^schlichting_2017]: Schlichting, H. & Gersten, K. (2017). *Boundary-Layer Theory*, 9th ed. Springer. DOI: [10.1007/978-3-662-52919-5](https://doi.org/10.1007/978-3-662-52919-5)
[^cebeci_2005]: Cebeci, T. & Cousteix, J. (2005). *Modeling and Computation of Boundary-Layer Flows*, 2nd ed. Horizons Publishing, Long Beach, and Springer, Berlin. DOI: [10.1007/3-540-27624-6](https://doi.org/10.1007/3-540-27624-6)

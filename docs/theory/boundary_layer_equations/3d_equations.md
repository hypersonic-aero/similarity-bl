This page states the steady, three-dimensional compressible laminar boundary-layer
equations, their boundary conditions and the outer-flow relations that drive them.
They are the starting point of the [quasi-3D equations](quasi_3d_equations.md)
used for swept and yawed geometries. The collapsible section below derives them
from the Navier–Stokes equations in the same way as the
[2D equations](2d_equations.md) (see also [^schlichting_2017][^liu_2021]).
Symbols are listed in the [Nomenclature](../../nomenclature.md).

## Assumptions

All assumptions are collected here; nothing further is assumed in the derivation.

- Steady, three-dimensional, laminar flow over a stationary surface, in surface
  coordinates: $x$ streamwise and $z$ spanwise along the wall, $y$ out of it, with
  velocity components $u$, $v$, $w$.
- Calorically perfect gas: $p=\rho RT$, $h=c_pT$, with constant $c_p$, $c_v$ and
  $\gamma$.
- Temperature-dependent transport properties $\mu(T)$ (power law or Sutherland's
  law) and $k(T)$, the latter either from its own law or from $k=\mu c_p/Pr$.
  The properties are not constant across the layer.
- Thin layer: the thickness $\delta$ is small compared with the length $L$ over
  which the flow changes in both surface directions, $\varepsilon=\delta/L\ll1$.
- The spanwise velocity is of the same order as the streamwise one, $w\sim u$
  (for a swept wing: a finite sweep angle). This does not mean that the edge values
  are equal.
- $Pr=O(1)$ and $U_e^2/\Delta h=O(1)$ (high-speed flow), as in two dimensions.
- The edge state $U_e(x,z)$, $W_e(x,z)$, $T_e(x,z)$, $\rho_e(x,z)$, $p_e(x,z)$ is
  set by the outer inviscid flow and **varies along the surface**. It is not
  assumed constant; the edge values are used only as scales for the
  order-of-magnitude estimates.

## Boundary-Layer Equations

$$
\boxed{
\begin{aligned}
    \frac{\partial(\rho u)}{\partial x}
    +\frac{\partial(\rho v)}{\partial y}
    +\frac{\partial(\rho w)}{\partial z}&=0,
    \\
    \rho\left(
        u\frac{\partial u}{\partial x}
        +v\frac{\partial u}{\partial y}
        +w\frac{\partial u}{\partial z}
    \right)
    &=-\frac{\partial p_e}{\partial x}
    +\frac{\partial}{\partial y}
    \left(\mu\frac{\partial u}{\partial y}\right),
    \\
    \frac{\partial p}{\partial y}&=0,
    \\
    \rho\left(
        u\frac{\partial w}{\partial x}
        +v\frac{\partial w}{\partial y}
        +w\frac{\partial w}{\partial z}
    \right)
    &=-\frac{\partial p_e}{\partial z}
    +\frac{\partial}{\partial y}
    \left(\mu\frac{\partial w}{\partial y}\right),
    \\
    \rho\left(
        u\frac{\partial h}{\partial x}
        +v\frac{\partial h}{\partial y}
        +w\frac{\partial h}{\partial z}
    \right)
    &=u\frac{\partial p_e}{\partial x}
    +w\frac{\partial p_e}{\partial z}
    \\
    &\quad
    +\frac{\partial}{\partial y}
    \left(k\frac{\partial T}{\partial y}\right)
    +\mu\left(\frac{\partial u}{\partial y}\right)^2
    +\mu\left(\frac{\partial w}{\partial y}\right)^2.
\end{aligned}
}
$$

??? details "Derivation from the Navier–Stokes equations"

    ### Governing equations

    The starting point is the compressible Navier–Stokes equations for a Newtonian
    gas with Stokes' hypothesis, without body forces or heat sources. Mass and
    momentum conservation read

    $$
    \begin{aligned}
        \frac{\partial\rho}{\partial t}
        +\frac{\partial(\rho u)}{\partial x}
        +\frac{\partial(\rho v)}{\partial y}
        +\frac{\partial(\rho w)}{\partial z}&=0,
        \\
        \rho\left(
            \frac{\partial u}{\partial t}
            +u\frac{\partial u}{\partial x}
            +v\frac{\partial u}{\partial y}
            +w\frac{\partial u}{\partial z}
        \right)
        &=-\frac{\partial p}{\partial x}
        +\frac{\partial\tau_{xx}}{\partial x}
        +\frac{\partial\tau_{xy}}{\partial y}
        +\frac{\partial\tau_{xz}}{\partial z},
        \\
        \rho\left(
            \frac{\partial v}{\partial t}
            +u\frac{\partial v}{\partial x}
            +v\frac{\partial v}{\partial y}
            +w\frac{\partial v}{\partial z}
        \right)
        &=-\frac{\partial p}{\partial y}
        +\frac{\partial\tau_{xy}}{\partial x}
        +\frac{\partial\tau_{yy}}{\partial y}
        +\frac{\partial\tau_{yz}}{\partial z},
        \\
        \rho\left(
            \frac{\partial w}{\partial t}
            +u\frac{\partial w}{\partial x}
            +v\frac{\partial w}{\partial y}
            +w\frac{\partial w}{\partial z}
        \right)
        &=-\frac{\partial p}{\partial z}
        +\frac{\partial\tau_{xz}}{\partial x}
        +\frac{\partial\tau_{yz}}{\partial y}
        +\frac{\partial\tau_{zz}}{\partial z},
    \end{aligned}
    $$

    with the normal stresses

    $$
    \begin{aligned}
        \tau_{xx}
        &=2\mu\frac{\partial u}{\partial x}
        -\frac{2}{3}\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
            +\frac{\partial w}{\partial z}
        \right),
        \\
        \tau_{yy}
        &=2\mu\frac{\partial v}{\partial y}
        -\frac{2}{3}\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
            +\frac{\partial w}{\partial z}
        \right),
        \\
        \tau_{zz}
        &=2\mu\frac{\partial w}{\partial z}
        -\frac{2}{3}\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
            +\frac{\partial w}{\partial z}
        \right),
    \end{aligned}
    $$

    and the shear stresses (the tensor is symmetric)

    $$
    \begin{aligned}
        \tau_{xy}
        &=\mu\left(
            \frac{\partial u}{\partial y}
            +\frac{\partial v}{\partial x}
        \right),
        \\
        \tau_{xz}
        &=\mu\left(
            \frac{\partial u}{\partial z}
            +\frac{\partial w}{\partial x}
        \right),
        \\
        \tau_{yz}
        &=\mu\left(
            \frac{\partial v}{\partial z}
            +\frac{\partial w}{\partial y}
        \right).
    \end{aligned}
    $$

    The viscosity stays inside the derivatives because it varies with temperature.
    The energy equation for the static enthalpy $h$ is

    $$
    \begin{aligned}
        \rho\left(
            \frac{\partial h}{\partial t}
            +u\frac{\partial h}{\partial x}
            +v\frac{\partial h}{\partial y}
            +w\frac{\partial h}{\partial z}
        \right)
        &=\frac{\partial p}{\partial t}
        +u\frac{\partial p}{\partial x}
        \\
        &\quad+v\frac{\partial p}{\partial y}
        +w\frac{\partial p}{\partial z}
        \\
        &\quad+\frac{\partial}{\partial x}
        \left(k\frac{\partial T}{\partial x}\right)
        +\frac{\partial}{\partial y}
        \left(k\frac{\partial T}{\partial y}\right)
        \\
        &\quad+\frac{\partial}{\partial z}
        \left(k\frac{\partial T}{\partial z}\right)
        +\Phi,
    \end{aligned}
    $$

    with the dissipation function

    $$
    \begin{aligned}
        \Phi
        &=\tau_{xx}\frac{\partial u}{\partial x}
        +\tau_{yy}\frac{\partial v}{\partial y}
        +\tau_{zz}\frac{\partial w}{\partial z}
        \\
        &\quad+\tau_{xy}\left(
            \frac{\partial u}{\partial y}
            +\frac{\partial v}{\partial x}
        \right)
        +\tau_{xz}\left(
            \frac{\partial u}{\partial z}
            +\frac{\partial w}{\partial x}
        \right)
        +\tau_{yz}\left(
            \frac{\partial v}{\partial z}
            +\frac{\partial w}{\partial y}
        \right).
    \end{aligned}
    $$

    For steady flow all $\partial/\partial t$ terms are dropped. Setting $w=0$ and
    $\partial/\partial z=0$ gives the starting equations of the
    [2D derivation](2d_equations.md).

    ### Scales

    The scales are those of the 2D analysis, extended to the spanwise direction.
    The flow changes over $L$ in both surface directions and over $\delta$ across
    the layer:

    $$
    \begin{aligned}
    x&\sim z\sim L,
    \\
    y&\sim\delta,
    \\
    \varepsilon&=\frac{\delta}{L}\ll1.
    \end{aligned}
    $$

    Both tangential velocities have the scale $U_e$; the wall-normal scale $V$ is
    still unknown:

    $$
    u\sim w\sim U_e,
    \qquad
    v\sim V.
    $$

    Pressure, gas properties and enthalpy are scaled as in two dimensions,

    $$
    \begin{aligned}
    p&\sim\rho_eU_e^2,
    \\
    \rho&\sim\rho_e,
    \\
    \mu&\sim\mu_e,
    \\
    k&\sim k_e,
    \\
    h&\sim\Delta h=c_p\Delta T,
    \end{aligned}
    $$

    with $Pr=O(1)$ and $U_e^2/\Delta h=O(1)$. These estimates do not cover a weak
    crossflow ($w\ll U_e$) or spanwise variation on a length scale much shorter
    than $L$. Most terms below already appear in the 2D analysis; the new
    ones contain $w$ or a $z$-derivative.

    ### Continuity

    The steady continuity equation is

    $$
    \frac{\partial(\rho u)}{\partial x}
    +\frac{\partial(\rho v)}{\partial y}
    +\frac{\partial(\rho w)}{\partial z}
    =
    0,
    $$

    and its terms scale as

    $$
    \begin{aligned}
        \frac{\partial(\rho u)}{\partial x}
        &\sim\frac{\rho_eU_e}{L},
        \\
        \frac{\partial(\rho v)}{\partial y}
        &\sim\frac{\rho_eV}{\delta},
        \\
        \frac{\partial(\rho w)}{\partial z}
        &\sim\frac{\rho_eU_e}{L}.
    \end{aligned}
    $$

    The two tangential terms are of the same size, and the wall-normal term has to
    balance them:

    $$
    \frac{\rho_eV}{\delta}
    \sim
    \frac{\rho_eU_e}{L},
    \qquad
    \frac{V}{U_e}\sim\frac{\delta}{L}=\varepsilon.
    $$

    So $V\sim\varepsilon U_e$ as in two dimensions, and all three terms are kept.

    ### Streamwise momentum

    With $\tau_{xx}$, $\tau_{xy}$ and $\tau_{xz}$ inserted:

    $$
    \begin{aligned}
        \rho\left(
            u\frac{\partial u}{\partial x}
            +v\frac{\partial u}{\partial y}
            +w\frac{\partial u}{\partial z}
        \right)
        &=-\frac{\partial p}{\partial x}
        +2\frac{\partial}{\partial x}
        \left(\mu\frac{\partial u}{\partial x}\right)
        \\
        &\quad-\frac{2}{3}\frac{\partial}{\partial x}
        \left[\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
            +\frac{\partial w}{\partial z}
        \right)\right]
        \\
        &\quad+\frac{\partial}{\partial y}
        \left(\mu\frac{\partial u}{\partial y}\right)
        +\frac{\partial}{\partial y}
        \left(\mu\frac{\partial v}{\partial x}\right)
        \\
        &\quad+\frac{\partial}{\partial z}
        \left(\mu\frac{\partial u}{\partial z}\right)
        +\frac{\partial}{\partial z}
        \left(\mu\frac{\partial w}{\partial x}\right).
    \end{aligned}
    $$

    New compared with 2D are the spanwise convection, the two derivatives of
    $\tau_{xz}$, and $\partial w/\partial z$ in the divergence. The new gradients
    scale as

    $$
    \frac{\partial u}{\partial z}
    \sim
    \frac{\partial w}{\partial x}
    \sim
    \frac{\partial w}{\partial z}
    \sim
    \frac{U_e}{L},
    $$

    so the divergence keeps the scale $U_e/L$, and the new terms scale as

    $$
    \begin{aligned}
        \rho w\frac{\partial u}{\partial z}
        &\sim\rho_e\frac{U_e^2}{L},
        \\
        \frac{\partial}{\partial z}
        \left(\mu\frac{\partial u}{\partial z}\right)
        &\sim\mu_e\frac{U_e}{L^2},
        \\
        \frac{\partial}{\partial z}
        \left(\mu\frac{\partial w}{\partial x}\right)
        &\sim\mu_e\frac{U_e}{L^2}.
    \end{aligned}
    $$

    Since $\rho w\,\partial u/\partial z$ is of convective size, nothing changes in
    the argument for the thickness: inertia is balanced against wall-normal shear
    diffusion exactly as in 2D,

    $$
    \rho_e\frac{U_e^2}{L}
    \sim
    \mu_e\frac{U_e}{\delta^2}
    \quad\Longrightarrow\quad
    \varepsilon\sim Re_L^{-1/2},
    $$

    with $Re_L=\rho_eU_eL/\mu_e$. The viscous scale of the new terms then becomes

    $$
    \mu_e\frac{U_e}{L^2}
    =
    \left(\frac{\delta}{L}\right)^2
    \underbrace{\mu_e\frac{U_e}{\delta^2}}_{\sim\rho_eU_e^2/L}
    \sim
    \varepsilon^2\rho_e\frac{U_e^2}{L}.
    $$

    With the refined scales of the 2D terms, every term has the dimensional scale

    $$
    \begin{aligned}
        &\underbrace{\rho u\frac{\partial u}{\partial x}}
            _{\rho_eU_e^2/L}
        \;+\;
        \underbrace{\rho v\frac{\partial u}{\partial y}}
            _{\rho_eU_e^2/L}
        \;+\;
        \underbrace{\rho w\frac{\partial u}{\partial z}}
            _{\rho_eU_e^2/L}
        =
        -\underbrace{\frac{\partial p}{\partial x}}
            _{\rho_eU_e^2/L}
        \;+\;
        2\underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial u}{\partial x}\right)}
            _{\varepsilon^2\rho_eU_e^2/L}
        \\
        &-\frac{2}{3}\underbrace{\frac{\partial}{\partial x}
            \left[\mu\left(
                \frac{\partial u}{\partial x}
                +\frac{\partial v}{\partial y}
                +\frac{\partial w}{\partial z}
            \right)\right]}
            _{\varepsilon^2\rho_eU_e^2/L}
        \;+\;
        \underbrace{\frac{\partial}{\partial y}
            \left(\mu\frac{\partial u}{\partial y}\right)}
            _{\rho_eU_e^2/L}
        \;+\;
        \underbrace{\frac{\partial}{\partial y}
            \left(\mu\frac{\partial v}{\partial x}\right)}
            _{\varepsilon^2\rho_eU_e^2/L}
        \\
        &+\underbrace{\frac{\partial}{\partial z}
            \left(\mu\frac{\partial u}{\partial z}\right)}
            _{\varepsilon^2\rho_eU_e^2/L}
        \;+\;
        \underbrace{\frac{\partial}{\partial z}
            \left(\mu\frac{\partial w}{\partial x}\right)}
            _{\varepsilon^2\rho_eU_e^2/L}.
    \end{aligned}
    $$

    Divided by the convective scale $\rho_eU_e^2/L$, the terms have the orders
    written under them:

    $$
    \begin{aligned}
        &\underbrace{
            \frac{\rho u\dfrac{\partial u}{\partial x}}
                 {\rho_eU_e^2/L}
        }
            _{\mathcal{O}(1)}
        +\underbrace{
            \frac{\rho v\dfrac{\partial u}{\partial y}}
                 {\rho_eU_e^2/L}
        }
            _{\mathcal{O}(1)}
        +\underbrace{
            \frac{\rho w\dfrac{\partial u}{\partial z}}
                 {\rho_eU_e^2/L}
        }
            _{\mathcal{O}(1)}
        = -\underbrace{
            \frac{\dfrac{\partial p}{\partial x}}
                 {\rho_eU_e^2/L}
        }
            _{\mathcal{O}(1)}
        \\
        &+ 2\underbrace{
            \frac{\dfrac{\partial}{\partial x}
                \left(\mu\dfrac{\partial u}{\partial x}\right)}
                 {\rho_eU_e^2/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        -\frac{2}{3}\underbrace{
            \frac{\dfrac{\partial}{\partial x}
                \left[\mu\left(
                \dfrac{\partial u}{\partial x}
                +\dfrac{\partial v}{\partial y}
                +\dfrac{\partial w}{\partial z}
                \right)\right]}
                 {\rho_eU_e^2/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial y}
                \left(\mu\dfrac{\partial u}{\partial y}\right)}
                 {\rho_eU_e^2/L}
        }
            _{\mathcal{O}(1)}
        \\
        &+\underbrace{
            \frac{\dfrac{\partial}{\partial y}
                \left(\mu\dfrac{\partial v}{\partial x}\right)}
                 {\rho_eU_e^2/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial z}
                \left(\mu\dfrac{\partial u}{\partial z}\right)}
                 {\rho_eU_e^2/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial z}
                \left(\mu\dfrac{\partial w}{\partial x}\right)}
                 {\rho_eU_e^2/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}.
    \end{aligned}
    $$

    In the limit $\varepsilon\rightarrow0$ the diffusion along both surface
    directions is lost, but convection by $w$ is not:

    $$
    \boxed{
    \rho\left(
        u\frac{\partial u}{\partial x}
        +v\frac{\partial u}{\partial y}
        +w\frac{\partial u}{\partial z}
    \right)
    =
    -\frac{\partial p}{\partial x}
    +\frac{\partial}{\partial y}
    \left(\mu\frac{\partial u}{\partial y}\right)
    }.
    $$

    ### Wall-normal momentum

    With $\tau_{xy}$, $\tau_{yy}$ and $\tau_{yz}$ inserted:

    $$
    \begin{aligned}
        \rho\left(
            u\frac{\partial v}{\partial x}
            +v\frac{\partial v}{\partial y}
            +w\frac{\partial v}{\partial z}
        \right)
        &=-\frac{\partial p}{\partial y}
        +\frac{\partial}{\partial x}
        \left(\mu\frac{\partial u}{\partial y}\right)
        +\frac{\partial}{\partial x}
        \left(\mu\frac{\partial v}{\partial x}\right)
        \\
        &\quad+2\frac{\partial}{\partial y}
        \left(\mu\frac{\partial v}{\partial y}\right)
        -\frac{2}{3}\frac{\partial}{\partial y}
        \left[\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
            +\frac{\partial w}{\partial z}
        \right)\right]
        \\
        &\quad+\frac{\partial}{\partial z}
        \left(\mu\frac{\partial v}{\partial z}\right)
        +\frac{\partial}{\partial z}
        \left(\mu\frac{\partial w}{\partial y}\right).
    \end{aligned}
    $$

    Compared with 2D, the equation gains spanwise convection and two derivatives
    of $\tau_{yz}$. With $\partial v/\partial z\sim\varepsilon U_e/L$ and
    $\partial w/\partial y\sim U_e/\delta$, their sizes are

    $$
    \begin{aligned}
        \rho w\frac{\partial v}{\partial z}
        &\sim\rho_eU_e\frac{\varepsilon U_e}{L}
        =\varepsilon\rho_e\frac{U_e^2}{L},
        \\
        \frac{\partial}{\partial z}
        \left(\mu\frac{\partial v}{\partial z}\right)
        &\sim\mu_e\frac{\varepsilon U_e}{L^2},
        \\
        \frac{\partial}{\partial z}
        \left(\mu\frac{\partial w}{\partial y}\right)
        &\sim\mu_e\frac{U_e}{L\delta}.
    \end{aligned}
    $$

    With the thickness balance $\mu_eU_e/\delta^2\sim\rho_eU_e^2/L$ the two viscous
    scales become

    $$
    \begin{aligned}
        \mu_e\frac{\varepsilon U_e}{L^2}
        &=\varepsilon\left(\frac{\delta}{L}\right)^2
        \underbrace{\mu_e\frac{U_e}{\delta^2}}_{\sim\rho_eU_e^2/L}
        \sim\varepsilon^3\rho_e\frac{U_e^2}{L},
        \\
        \mu_e\frac{U_e}{L\delta}
        &=\frac{\delta}{L}
        \underbrace{\mu_e\frac{U_e}{\delta^2}}_{\sim\rho_eU_e^2/L}
        \sim\varepsilon\rho_e\frac{U_e^2}{L}.
    \end{aligned}
    $$

    The second derivatives of $v$ along the surface,
    $\partial(\mu\,\partial v/\partial x)/\partial x$ and
    $\partial(\mu\,\partial v/\partial z)/\partial z$, are therefore two orders of
    $\varepsilon$ below the other viscous terms. Together with the 2D terms:

    $$
    \begin{aligned}
        &\underbrace{\rho u\frac{\partial v}{\partial x}}
            _{\varepsilon\rho_eU_e^2/L}
        \;+\;
        \underbrace{\rho v\frac{\partial v}{\partial y}}
            _{\varepsilon\rho_eU_e^2/L}
        \;+\;
        \underbrace{\rho w\frac{\partial v}{\partial z}}
            _{\varepsilon\rho_eU_e^2/L}
        =
        -\underbrace{\frac{\partial p}{\partial y}}
            _{\rho_eU_e^2/\delta}
        \\
        &\quad\;+\;
        \underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial u}{\partial y}\right)}
            _{\varepsilon\rho_eU_e^2/L}
        \;+\;
        \underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial v}{\partial x}\right)}
            _{\varepsilon^3\rho_eU_e^2/L}
        \\
        &\quad+2\underbrace{\frac{\partial}{\partial y}
            \left(\mu\frac{\partial v}{\partial y}\right)}
            _{\varepsilon\rho_eU_e^2/L}
        \;-\;
        \frac{2}{3}\underbrace{\frac{\partial}{\partial y}
            \left[\mu\left(
                \frac{\partial u}{\partial x}
                +\frac{\partial v}{\partial y}
                +\frac{\partial w}{\partial z}
            \right)\right]}
            _{\varepsilon\rho_eU_e^2/L}
        \\
        &\quad\;+\;
        \underbrace{\frac{\partial}{\partial z}
            \left(\mu\frac{\partial v}{\partial z}\right)}
            _{\varepsilon^3\rho_eU_e^2/L}
        \;+\;
        \underbrace{\frac{\partial}{\partial z}
            \left(\mu\frac{\partial w}{\partial y}\right)}
            _{\varepsilon\rho_eU_e^2/L}.
    \end{aligned}
    $$

    The reference scale is that of the pressure gradient, $\rho_eU_e^2/\delta$.
    Divided by it, every other scale is multiplied by $\delta/L=\varepsilon$, and
    the terms have the orders written under them:

    $$
    \begin{aligned}
        &\underbrace{
            \frac{\rho u\dfrac{\partial v}{\partial x}}
                 {\rho_eU_e^2/\delta}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        +\underbrace{
            \frac{\rho v\dfrac{\partial v}{\partial y}}
                 {\rho_eU_e^2/\delta}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        +\underbrace{
            \frac{\rho w\dfrac{\partial v}{\partial z}}
                 {\rho_eU_e^2/\delta}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        = -\underbrace{
            \frac{\dfrac{\partial p}{\partial y}}
                 {\rho_eU_e^2/\delta}
        }
            _{\mathcal{O}(1)}
        \\
        &+\underbrace{
            \frac{\dfrac{\partial}{\partial x}
                \left(\mu\dfrac{\partial u}{\partial y}\right)}
                 {\rho_eU_e^2/\delta}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial x}
                \left(\mu\dfrac{\partial v}{\partial x}\right)}
                 {\rho_eU_e^2/\delta}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^4)}}
        +2\underbrace{
            \frac{\dfrac{\partial}{\partial y}
                \left(\mu\dfrac{\partial v}{\partial y}\right)}
                 {\rho_eU_e^2/\delta}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        \\
        &- \frac{2}{3}\underbrace{
            \frac{\dfrac{\partial}{\partial y}
                \left[\mu\left(
                \dfrac{\partial u}{\partial x}
                +\dfrac{\partial v}{\partial y}
                +\dfrac{\partial w}{\partial z}
                \right)\right]}
                 {\rho_eU_e^2/\delta}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial z}
                \left(\mu\dfrac{\partial v}{\partial z}\right)}
                 {\rho_eU_e^2/\delta}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^4)}}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial z}
                \left(\mu\dfrac{\partial w}{\partial y}\right)}
                 {\rho_eU_e^2/\delta}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}.
    \end{aligned}
    $$

    Only the pressure gradient survives as $\varepsilon\rightarrow0$:

    $$
    \boxed{
    \frac{\partial p}{\partial y}=0
    }.
    $$

    Across the layer the pressure does not change; it is the edge pressure, which
    now depends on $x$ and $z$:

    $$
    p(x,y,z)=p_e(x,z).
    $$

    The density–temperature relation $\rho/\rho_e=T_e/T$ follows from the gas law
    as in the [2D derivation](2d_equations.md).

    ### Spanwise momentum

    With $\tau_{xz}$, $\tau_{yz}$ and $\tau_{zz}$ inserted, the spanwise momentum
    equation is

    $$
    \begin{aligned}
        \rho\left(
            u\frac{\partial w}{\partial x}
            +v\frac{\partial w}{\partial y}
            +w\frac{\partial w}{\partial z}
        \right)
        &=-\frac{\partial p}{\partial z}
        +\frac{\partial}{\partial x}
        \left(\mu\frac{\partial u}{\partial z}\right)
        +\frac{\partial}{\partial x}
        \left(\mu\frac{\partial w}{\partial x}\right)
        \\
        &\quad+\frac{\partial}{\partial y}
        \left(\mu\frac{\partial v}{\partial z}\right)
        +\frac{\partial}{\partial y}
        \left(\mu\frac{\partial w}{\partial y}\right)
        \\
        &\quad+2\frac{\partial}{\partial z}
        \left(\mu\frac{\partial w}{\partial z}\right)
        -\frac{2}{3}\frac{\partial}{\partial z}
        \left[\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
            +\frac{\partial w}{\partial z}
        \right)\right].
    \end{aligned}
    $$

    It mirrors the streamwise equation with $u\leftrightarrow w$ and
    $x\leftrightarrow z$, and every term in it is new. Its convection terms and
    pressure gradient scale as

    $$
    \begin{aligned}
        \rho u\frac{\partial w}{\partial x}
        &\sim\rho_e\frac{U_e^2}{L},
        \\
        \rho v\frac{\partial w}{\partial y}
        &\sim\rho_e(\varepsilon U_e)\frac{U_e}{\delta}
        =\rho_e\frac{U_e^2}{L},
        \\
        \rho w\frac{\partial w}{\partial z}
        &\sim\rho_e\frac{U_e^2}{L},
        \\
        \frac{\partial p}{\partial z}
        &\sim\rho_e\frac{U_e^2}{L},
    \end{aligned}
    $$

    and its viscous terms as

    $$
    \begin{aligned}
        \frac{\partial}{\partial x}
        \left(\mu\frac{\partial u}{\partial z}\right)
        &\sim\mu_e\frac{U_e}{L^2},
        \\
        \frac{\partial}{\partial x}
        \left(\mu\frac{\partial w}{\partial x}\right)
        &\sim\mu_e\frac{U_e}{L^2},
        \\
        \frac{\partial}{\partial y}
        \left(\mu\frac{\partial v}{\partial z}\right)
        &\sim\mu_e\frac{\varepsilon U_e}{L\delta},
        \\
        \frac{\partial}{\partial y}
        \left(\mu\frac{\partial w}{\partial y}\right)
        &\sim\mu_e\frac{U_e}{\delta^2},
        \\
        2\frac{\partial}{\partial z}
        \left(\mu\frac{\partial w}{\partial z}\right)
        &\sim\mu_e\frac{U_e}{L^2},
        \\
        \frac{2}{3}\frac{\partial}{\partial z}
        \left[\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
            +\frac{\partial w}{\partial z}
        \right)\right]
        &\sim\mu_e\frac{U_e}{L^2}.
    \end{aligned}
    $$

    With the thickness balance the viscous scales become

    $$
    \begin{aligned}
        \mu_e\frac{U_e}{\delta^2}
        &\sim\rho_e\frac{U_e^2}{L},
        \\
        \mu_e\frac{U_e}{L^2}
        &=\left(\frac{\delta}{L}\right)^2
        \underbrace{\mu_e\frac{U_e}{\delta^2}}_{\sim\rho_eU_e^2/L}
        \sim\varepsilon^2\rho_e\frac{U_e^2}{L},
        \\
        \mu_e\frac{\varepsilon U_e}{L\delta}
        &=\varepsilon\frac{\delta}{L}
        \underbrace{\mu_e\frac{U_e}{\delta^2}}_{\sim\rho_eU_e^2/L}
        \sim\varepsilon^2\rho_e\frac{U_e^2}{L},
    \end{aligned}
    $$

    so that every term has the scale

    $$
    \begin{aligned}
        &\underbrace{\rho u\frac{\partial w}{\partial x}}
            _{\rho_eU_e^2/L}
        \;+\;
        \underbrace{\rho v\frac{\partial w}{\partial y}}
            _{\rho_eU_e^2/L}
        \;+\;
        \underbrace{\rho w\frac{\partial w}{\partial z}}
            _{\rho_eU_e^2/L}
        =
        -\underbrace{\frac{\partial p}{\partial z}}
            _{\rho_eU_e^2/L}
        \\
        &\quad\;+\;
        \underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial u}{\partial z}\right)}
            _{\varepsilon^2\rho_eU_e^2/L}
        \;+\;
        \underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial w}{\partial x}\right)}
            _{\varepsilon^2\rho_eU_e^2/L}
        \\
        &\quad+\underbrace{\frac{\partial}{\partial y}
            \left(\mu\frac{\partial v}{\partial z}\right)}
            _{\varepsilon^2\rho_eU_e^2/L}
        \;+\;
        \underbrace{\frac{\partial}{\partial y}
            \left(\mu\frac{\partial w}{\partial y}\right)}
            _{\rho_eU_e^2/L}
        \\
        &\quad\;+\;
        2\underbrace{\frac{\partial}{\partial z}
            \left(\mu\frac{\partial w}{\partial z}\right)}
            _{\varepsilon^2\rho_eU_e^2/L}
        \;-\;
        \frac{2}{3}\underbrace{\frac{\partial}{\partial z}
            \left[\mu\left(
                \frac{\partial u}{\partial x}
                +\frac{\partial v}{\partial y}
                +\frac{\partial w}{\partial z}
            \right)\right]}
            _{\varepsilon^2\rho_eU_e^2/L}.
    \end{aligned}
    $$

    Divided by the convective scale $\rho_eU_e^2/L$, the terms have the orders
    written under them:

    $$
    \begin{aligned}
        &\underbrace{
            \frac{\rho u\dfrac{\partial w}{\partial x}}
                 {\rho_eU_e^2/L}
        }
            _{\mathcal{O}(1)}
        +\underbrace{
            \frac{\rho v\dfrac{\partial w}{\partial y}}
                 {\rho_eU_e^2/L}
        }
            _{\mathcal{O}(1)}
        +\underbrace{
            \frac{\rho w\dfrac{\partial w}{\partial z}}
                 {\rho_eU_e^2/L}
        }
            _{\mathcal{O}(1)}
        = -\underbrace{
            \frac{\dfrac{\partial p}{\partial z}}
                 {\rho_eU_e^2/L}
        }
            _{\mathcal{O}(1)}
        \\
        &+\underbrace{
            \frac{\dfrac{\partial}{\partial x}
                \left(\mu\dfrac{\partial u}{\partial z}\right)}
                 {\rho_eU_e^2/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial x}
                \left(\mu\dfrac{\partial w}{\partial x}\right)}
                 {\rho_eU_e^2/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial y}
                \left(\mu\dfrac{\partial v}{\partial z}\right)}
                 {\rho_eU_e^2/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        \\
        &+\underbrace{
            \frac{\dfrac{\partial}{\partial y}
                \left(\mu\dfrac{\partial w}{\partial y}\right)}
                 {\rho_eU_e^2/L}
        }
            _{\mathcal{O}(1)}
        + 2\underbrace{
            \frac{\dfrac{\partial}{\partial z}
                \left(\mu\dfrac{\partial w}{\partial z}\right)}
                 {\rho_eU_e^2/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        - \frac{2}{3}\underbrace{
            \frac{\dfrac{\partial}{\partial z}
                \left[\mu\left(
                \dfrac{\partial u}{\partial x}
                +\dfrac{\partial v}{\partial y}
                +\dfrac{\partial w}{\partial z}
                \right)\right]}
                 {\rho_eU_e^2/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}.
    \end{aligned}
    $$

    As in the streamwise equation, only the wall-normal diffusion is left of the
    viscous terms:

    $$
    \boxed{
    \rho\left(
        u\frac{\partial w}{\partial x}
        +v\frac{\partial w}{\partial y}
        +w\frac{\partial w}{\partial z}
    \right)
    =
    -\frac{\partial p}{\partial z}
    +\frac{\partial}{\partial y}
    \left(\mu\frac{\partial w}{\partial y}\right)
    }.
    $$

    ### Energy

    The stresses are inserted into $\Phi$. In the three normal-stress terms the
    divergence parts add up to the square of the divergence:

    $$
    \begin{aligned}
    \tau_{xx}\frac{\partial u}{\partial x}
    +\tau_{yy}\frac{\partial v}{\partial y}
    +\tau_{zz}\frac{\partial w}{\partial z}
    &=
    2\mu\left[
        \left(\frac{\partial u}{\partial x}\right)^2
        +\left(\frac{\partial v}{\partial y}\right)^2
        +\left(\frac{\partial w}{\partial z}\right)^2
    \right]
    \\
    &\quad-\frac{2}{3}\mu\left(
        \frac{\partial u}{\partial x}
        +\frac{\partial v}{\partial y}
        +\frac{\partial w}{\partial z}
    \right)^2.
    \end{aligned}
    $$

    Each shear-stress term is a square, for instance

    $$
    \tau_{xz}\left(
        \frac{\partial u}{\partial z}
        +\frac{\partial w}{\partial x}
    \right)
    =
    \mu\left(
        \frac{\partial u}{\partial z}
        +\frac{\partial w}{\partial x}
    \right)^2,
    $$

    and the three squares are expanded, each into two squares and a cross term. In
    the pressure work $\partial p/\partial y=0$, and the tangential gradients are
    those of $p_e(x,z)$. The energy equation becomes

    $$
    \begin{aligned}
        \rho\left(
            u\frac{\partial h}{\partial x}
            +v\frac{\partial h}{\partial y}
            +w\frac{\partial h}{\partial z}
        \right)
        &=u\frac{\partial p_e}{\partial x}
        +\cancelto{0}{v\frac{\partial p}{\partial y}}
        +w\frac{\partial p_e}{\partial z}
        \\
        &\quad+\frac{\partial}{\partial x}
        \left(k\frac{\partial T}{\partial x}\right)
        +\frac{\partial}{\partial y}
        \left(k\frac{\partial T}{\partial y}\right)
        +\frac{\partial}{\partial z}
        \left(k\frac{\partial T}{\partial z}\right)
        \\
        &\quad+2\mu\left(\frac{\partial u}{\partial x}\right)^2
        +2\mu\left(\frac{\partial v}{\partial y}\right)^2
        +2\mu\left(\frac{\partial w}{\partial z}\right)^2
        \\
        &\quad-\frac{2}{3}\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
            +\frac{\partial w}{\partial z}
        \right)^2
        \\
        &\quad+\mu\left(\frac{\partial u}{\partial y}\right)^2
        +2\mu\frac{\partial u}{\partial y}\frac{\partial v}{\partial x}
        +\mu\left(\frac{\partial v}{\partial x}\right)^2
        \\
        &\quad+\mu\left(\frac{\partial u}{\partial z}\right)^2
        +2\mu\frac{\partial u}{\partial z}\frac{\partial w}{\partial x}
        +\mu\left(\frac{\partial w}{\partial x}\right)^2
        \\
        &\quad+\mu\left(\frac{\partial v}{\partial z}\right)^2
        +2\mu\frac{\partial v}{\partial z}\frac{\partial w}{\partial y}
        +\mu\left(\frac{\partial w}{\partial y}\right)^2.
    \end{aligned}
    $$

    Beyond the 2D terms there are spanwise convection, pressure work and
    conduction, the normal-stress term $2\mu(\partial w/\partial z)^2$, and six
    shear terms in the bottom two rows. The velocity divergence is still of size
    $U_e/L$. The additional terms have the sizes

    $$
    \begin{aligned}
        \rho w\frac{\partial h}{\partial z}
        &\sim\rho_eU_e\frac{\Delta h}{L},
        \\
        w\frac{\partial p_e}{\partial z}
        &\sim\rho_e\frac{U_e^3}{L},
        \\
        \frac{\partial}{\partial z}
        \left(k\frac{\partial T}{\partial z}\right)
        &\sim k_e\frac{\Delta T}{L^2},
        \\
        \mu\left(\frac{\partial w}{\partial z}\right)^2,
        \;
        \mu\left(\frac{\partial u}{\partial z}\right)^2,
        \;
        \mu\frac{\partial u}{\partial z}\frac{\partial w}{\partial x},
        \;
        \mu\left(\frac{\partial w}{\partial x}\right)^2
        &\sim\mu_e\frac{U_e^2}{L^2},
        \\
        \mu\left(\frac{\partial v}{\partial z}\right)^2
        &\sim\mu_e\frac{\varepsilon^2U_e^2}{L^2},
        \\
        \mu\frac{\partial v}{\partial z}\frac{\partial w}{\partial y}
        &\sim\mu_e\frac{\varepsilon U_e^2}{L\delta},
        \\
        \mu\left(\frac{\partial w}{\partial y}\right)^2
        &\sim\mu_e\frac{U_e^2}{\delta^2}.
    \end{aligned}
    $$

    None of these scales is new; using $k_e=\mu_ec_p/Pr$ and the thickness
    balance as in 2D gives

    $$
    \begin{aligned}
        k_e\frac{\Delta T}{L^2}
        &\sim\frac{\varepsilon^2}{Pr}\rho_e\frac{U_e\Delta h}{L},
        \\
        \mu_e\frac{U_e^2}{L^2}
        \sim
        \mu_e\frac{\varepsilon U_e^2}{L\delta}
        &\sim\varepsilon^2\rho_e\frac{U_e^3}{L},
        \\
        \mu_e\frac{\varepsilon^2U_e^2}{L^2}
        &\sim\varepsilon^4\rho_e\frac{U_e^3}{L},
        \\
        \mu_e\frac{U_e^2}{\delta^2}
        &\sim\rho_e\frac{U_e^3}{L}.
    \end{aligned}
    $$

    Divided by the convective scale $\rho_eU_e\Delta h/L$, the terms have the
    orders written under them. Conduction carries $1/Pr$; pressure work and
    dissipation carry $U_e^2/\Delta h$, without a Prandtl number:

    $$
    \begin{aligned}
        &\underbrace{
            \frac{\rho u\dfrac{\partial h}{\partial x}}
                 {\rho_eU_e\Delta h/L}
        }
            _{\mathcal{O}(1)}
        +\underbrace{
            \frac{\rho v\dfrac{\partial h}{\partial y}}
                 {\rho_eU_e\Delta h/L}
        }
            _{\mathcal{O}(1)}
        +\underbrace{
            \frac{\rho w\dfrac{\partial h}{\partial z}}
                 {\rho_eU_e\Delta h/L}
        }
            _{\mathcal{O}(1)}
        =\underbrace{
            \frac{u\dfrac{\partial p_e}{\partial x}}
                 {\rho_eU_e\Delta h/L}
        }
            _{\mathcal{O}(U_e^2/\Delta h)}
        \\
        &+\underbrace{
            \frac{w\dfrac{\partial p_e}{\partial z}}
                 {\rho_eU_e\Delta h/L}
        }
            _{\mathcal{O}(U_e^2/\Delta h)}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial x}
                \left(k\dfrac{\partial T}{\partial x}\right)}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2/Pr)}}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial y}
                \left(k\dfrac{\partial T}{\partial y}\right)}
                 {\rho_eU_e\Delta h/L}
        }
            _{\mathcal{O}(1/Pr)}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial z}
                \left(k\dfrac{\partial T}{\partial z}\right)}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2/Pr)}}
        \\
        &+2\,\underbrace{
            \frac{\mu\left(\dfrac{\partial u}{\partial x}\right)^2}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        +2\,\underbrace{
            \frac{\mu\left(\dfrac{\partial v}{\partial y}\right)^2}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        +2\,\underbrace{
            \frac{\mu\left(\dfrac{\partial w}{\partial z}\right)^2}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        -\frac{2}{3}\,\underbrace{
            \frac{\mu\left(
                \dfrac{\partial u}{\partial x}
                +\dfrac{\partial v}{\partial y}
                +\dfrac{\partial w}{\partial z}\right)^2}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        \\
        &+\underbrace{
            \frac{\mu\left(\dfrac{\partial u}{\partial y}\right)^2}
                 {\rho_eU_e\Delta h/L}
        }
            _{\mathcal{O}(U_e^2/\Delta h)}
        +2\,\underbrace{
            \frac{\mu\dfrac{\partial u}{\partial y}\dfrac{\partial v}{\partial x}}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        +\underbrace{
            \frac{\mu\left(\dfrac{\partial v}{\partial x}\right)^2}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^4U_e^2/\Delta h)}}
        +\underbrace{
            \frac{\mu\left(\dfrac{\partial u}{\partial z}\right)^2}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        \\
        &+2\,\underbrace{
            \frac{\mu\dfrac{\partial u}{\partial z}\dfrac{\partial w}{\partial x}}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        +\underbrace{
            \frac{\mu\left(\dfrac{\partial w}{\partial x}\right)^2}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        +\underbrace{
            \frac{\mu\left(\dfrac{\partial v}{\partial z}\right)^2}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^4U_e^2/\Delta h)}}
        +2\,\underbrace{
            \frac{\mu\dfrac{\partial v}{\partial z}\dfrac{\partial w}{\partial y}}
                 {\rho_eU_e\Delta h/L}
        }
            _{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
        \\
        &+\underbrace{
            \frac{\mu\left(\dfrac{\partial w}{\partial y}\right)^2}
                 {\rho_eU_e\Delta h/L}
        }
            _{\mathcal{O}(U_e^2/\Delta h)}.
    \end{aligned}
    $$

    With $Pr=O(1)$ and $U_e^2/\Delta h=O(1)$, three spanwise terms, convection,
    pressure work and the dissipation $\mu(\partial w/\partial y)^2$, match their
    streamwise counterparts in size and stay:

    $$
    \boxed{
    \begin{aligned}
    \rho\left(
        u\frac{\partial h}{\partial x}
        +v\frac{\partial h}{\partial y}
        +w\frac{\partial h}{\partial z}
    \right)
    &=
    u\frac{\partial p_e}{\partial x}
    +w\frac{\partial p_e}{\partial z}
    \\
    &\quad+\frac{\partial}{\partial y}
    \left(k\frac{\partial T}{\partial y}\right)
    +\mu\left(\frac{\partial u}{\partial y}\right)^2
    +\mu\left(\frac{\partial w}{\partial y}\right)^2
    \end{aligned}
    }.
    $$

    Continuity, the two tangential momentum equations with $p=p_e(x,z)$,
    $\partial p/\partial y=0$ and this energy equation form the set at the top of
    the page.

The outer flow imposes the pressure $p_e(x,z)$. The unknowns $u$, $v$, $w$, $T$ and
$\rho$ follow from the mass balance, the $x$- and $z$-momentum balances and the
energy balance, with $h=c_pT$, the transport laws $\mu(T)$ and $k(T)$, and the
density–temperature relation, which follows from $\partial p/\partial y=0$ and the
gas law exactly as in two dimensions:

$$
\frac{\rho}{\rho_e}
=
\frac{T_e}{T}.
$$

Relative to the [2D equations](2d_equations.md), the substantial derivatives
contain $w\,\partial/\partial z$, and a crossflow momentum equation appears that is
built like the streamwise one. In the energy equation, spanwise pressure work
$w\,\partial p_e/\partial z$ and the dissipation $\mu(\partial w/\partial y)^2$ are
added, so the heating is driven by the wall-normal shear of the whole tangential
velocity vector.
For $w=0$ and $\partial/\partial z=0$ the 2D equations are recovered. Unlike the
incompressible case, where momentum can be solved without energy, here $\rho$ and
$\mu$ depend on $T$, and $T$ depends on both $u$ and $w$ through the dissipation,
so all velocity components and the temperature are coupled.

## Boundary Conditions

At a stationary wall without suction or blowing all three velocity components
vanish. The thermal condition is a prescribed wall temperature or an adiabatic
wall, as in two dimensions:

$$
y=0:
\quad
u=0,
\quad
v=0,
\quad
w=0,
\quad
T=T_w(x,z)
\ \text{or}\
\frac{\partial T}{\partial y}=0.
$$

At the edge both tangential velocity components and the temperature approach the
outer flow,

$$
y\rightarrow\infty:
\quad
u\rightarrow U_e(x,z),
\quad
w\rightarrow W_e(x,z),
\quad
T\rightarrow T_e(x,z),
$$

and the edge density is $\rho_e=p_e/(RT_e)$.

## Outer Inviscid Flow

Evaluated at the edge, where every $y$ derivative is zero, the $x$- and
$z$-momentum equations reduce to those of the inviscid outer flow:

$$
\begin{aligned}
    \rho_e\left(
        U_e\frac{\partial U_e}{\partial x}
        +W_e\frac{\partial U_e}{\partial z}
    \right)
    &=-\frac{\partial p_e}{\partial x},
    \\
    \rho_e\left(
        U_e\frac{\partial W_e}{\partial x}
        +W_e\frac{\partial W_e}{\partial z}
    \right)
    &=-\frac{\partial p_e}{\partial z}.
\end{aligned}
$$

The edge velocities $U_e(x,z)$ and $W_e(x,z)$ thus fix both tangential pressure
gradients. Where the pressure gradient has a component normal to the edge
streamline, it turns the slower fluid near the wall more strongly than the edge
flow, and the layer develops a crossflow.

[^schlichting_2017]: Schlichting, H. & Gersten, K. (2017). *Boundary-Layer Theory*, 9th ed. Springer. DOI: [10.1007/978-3-662-52919-5](https://doi.org/10.1007/978-3-662-52919-5)
[^liu_2021]: Liu, Z. (2021). Compressible Falkner–Skan–Cooke boundary layer on a flat plate. *Physics of Fluids*, 33(12), 126109. DOI: [10.1063/5.0075233](https://doi.org/10.1063/5.0075233)

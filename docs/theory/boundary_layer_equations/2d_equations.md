This page states the steady, two-dimensional compressible laminar boundary-layer
equations solved by simbl, their boundary conditions and the outer-flow relation
that drives them. The collapsible section below shows how they follow from the
Navier–Stokes equations by an order-of-magnitude analysis, and the last section
rewrites the energy equation in terms of the total enthalpy, which is the form
used by the similarity derivations (see also [^white_2006][^schlichting_2017]).
Symbols are listed in the [Nomenclature](../../nomenclature.md).

## Assumptions

All assumptions are collected here; nothing further is assumed in the derivation.

- Steady, two-dimensional, laminar flow over a stationary surface; $x$ runs along
  the surface and $y$ normal to it, with velocity components $u$ and $v$.
- Calorically perfect gas: $p=\rho RT$, $h=c_pT$, with constant $c_p$, $c_v$ and
  $\gamma$.
- Temperature-dependent transport properties $\mu(T)$ (power law or Sutherland's
  law) and $k(T)$, the latter either from its own law or from $k=\mu c_p/Pr$.
  The properties are not constant across the layer.
- Thin layer: the thickness $\delta$ is small compared with the length $L$ over
  which the flow changes along the surface, $\varepsilon=\delta/L\ll1$.
- $Pr=O(1)$, so that the thermal and viscous layers have comparable thickness, and
  $U_e^2/\Delta h=O(1)$, so that kinetic and thermal energy are of the same order
  (high-speed flow).
- The edge state $U_e(x)$, $T_e(x)$, $\rho_e(x)$, $p_e(x)$ is set by the outer
  inviscid flow and **varies along the surface**. It is not assumed constant;
  the edge values are used only as scales for the order-of-magnitude estimates.

## Boundary-Layer Equations

Continuity, streamwise momentum, wall-normal momentum and energy reduce to

$$
\boxed{
\begin{aligned}
    \frac{\partial(\rho u)}{\partial x}
    +\frac{\partial(\rho v)}{\partial y}&=0,
    \\
    \rho\left(
        u\frac{\partial u}{\partial x}
        +v\frac{\partial u}{\partial y}
    \right)
    &=-\frac{dp_e}{dx}
    +\frac{\partial}{\partial y}
    \left(\mu\frac{\partial u}{\partial y}\right),
    \\
    \frac{\partial p}{\partial y}&=0,
    \\
    \rho\left(
        u\frac{\partial h}{\partial x}
        +v\frac{\partial h}{\partial y}
    \right)
    &=u\frac{dp_e}{dx}
    +\frac{\partial}{\partial y}
    \left(k\frac{\partial T}{\partial y}\right)
    +\mu\left(\frac{\partial u}{\partial y}\right)^2.
\end{aligned}
}
$$

??? details "Derivation from the Navier–Stokes equations"

    ### Governing equations

    The starting point is the steady, two-dimensional form of the compressible
    Navier–Stokes equations for a Newtonian gas with Stokes' hypothesis. They are
    the general unsteady three-dimensional equations (see the
    [3D page](3d_equations.md)) with $\partial/\partial t=0$, $w=0$ and
    $\partial/\partial z=0$:

    $$
    \begin{aligned}
        \frac{\partial(\rho u)}{\partial x}
        +\frac{\partial(\rho v)}{\partial y}&=0,
        \\
        \rho\left(u\frac{\partial u}{\partial x}
        +v\frac{\partial u}{\partial y}\right)
        &=-\frac{\partial p}{\partial x}
        +\frac{\partial\tau_{xx}}{\partial x}
        +\frac{\partial\tau_{xy}}{\partial y},
        \\
        \rho\left(u\frac{\partial v}{\partial x}
        +v\frac{\partial v}{\partial y}\right)
        &=-\frac{\partial p}{\partial y}
        +\frac{\partial\tau_{xy}}{\partial x}
        +\frac{\partial\tau_{yy}}{\partial y},
    \end{aligned}
    $$

    with the viscous stresses

    $$
    \begin{aligned}
        \tau_{xx}
        &=2\mu\frac{\partial u}{\partial x}
        -\frac{2}{3}\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
        \right),
        \\
        \tau_{yy}
        &=2\mu\frac{\partial v}{\partial y}
        -\frac{2}{3}\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
        \right),
        \\
        \tau_{xy}
        &=\mu\left(
            \frac{\partial u}{\partial y}
            +\frac{\partial v}{\partial x}
        \right).
    \end{aligned}
    $$

    The energy equation, written for the static enthalpy $h$, is

    $$
    \rho\left(u\frac{\partial h}{\partial x}
    +v\frac{\partial h}{\partial y}\right)
    =u\frac{\partial p}{\partial x}
    +v\frac{\partial p}{\partial y}
    +\frac{\partial}{\partial x}\left(k\frac{\partial T}{\partial x}\right)
    +\frac{\partial}{\partial y}\left(k\frac{\partial T}{\partial y}\right)
    +\Phi,
    $$

    with the dissipation function

    $$
    \Phi
    =\tau_{xx}\frac{\partial u}{\partial x}
    +\tau_{yy}\frac{\partial v}{\partial y}
    +\tau_{xy}\left(
        \frac{\partial u}{\partial y}
        +\frac{\partial v}{\partial x}
    \right).
    $$

    The viscosity stays inside the derivatives because it varies with temperature.

    ### Scales

    Let $L$ be the length over which the flow changes along the surface and
    $\delta$ the layer thickness:

    $$
    \begin{aligned}
    \varepsilon&=\frac{\delta}{L}\ll1,
    \\
    x&\sim L,
    \\
    y&\sim\delta=\varepsilon L.
    \end{aligned}
    $$

    Pressure is measured on the dynamic-pressure scale,

    $$
    p\sim\rho_e U_e^2,
    $$

    which is only a reference; it says nothing yet about how $p$ varies in either
    direction. The streamwise velocity scale is $U_e$, and the wall-normal scale
    $V$ is still unknown:

    $$
    u\sim U_e,
    \qquad
    v\sim V.
    $$

    The density, viscosity and conductivity are scaled with $\rho_e$, $\mu_e$ and
    $k_e$. These are order-of-magnitude scales only; the local properties keep
    their variation through the layer. With $\Delta h$ and $\Delta T$ the enthalpy
    and temperature differences across the layer,

    $$
    \begin{aligned}
    \frac{\partial h}{\partial x}&\sim\frac{\Delta h}{L},
    \\
    \frac{\partial h}{\partial y}&\sim\frac{\Delta h}{\delta},
    \\
    \Delta h&=c_p\Delta T,
    \end{aligned}
    $$

    and the same holds for $T$ with $\Delta T$. As listed under the assumptions,
    $Pr=\mu_e c_p/k_e=O(1)$ and $U_e^2/\Delta h=O(1)$.

    ### Continuity

    The two terms of the continuity equation are estimated as

    $$
    \begin{aligned}
        \frac{\partial(\rho u)}{\partial x}
        &\sim\frac{\rho_e U_e}{L},
        \\
        \frac{\partial(\rho v)}{\partial y}
        &\sim\frac{\rho_e V}{\delta}.
    \end{aligned}
    $$

    If one of them were larger, it would be the only term left and would have to
    vanish on its own. They must therefore be of the same size:

    $$
    \frac{\rho_e U_e}{L}
    \sim\frac{\rho_e V}{\delta},
    \qquad
    \frac{V}{U_e}\sim\frac{\delta}{L}=\varepsilon,
    $$

    so $V\sim\varepsilon U_e$, as in incompressible flow.

    ### Streamwise momentum

    With the stresses inserted, the streamwise momentum equation reads

    $$
    \begin{aligned}
        \rho\left(
            u\frac{\partial u}{\partial x}
            +v\frac{\partial u}{\partial y}
        \right)
        ={}&-\frac{\partial p}{\partial x}
        \\
        &+2\frac{\partial}{\partial x}
        \left(\mu\frac{\partial u}{\partial x}\right)
        -\frac{2}{3}\frac{\partial}{\partial x}
        \left[\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
        \right)\right]
        \\
        &+\frac{\partial}{\partial y}
        \left(\mu\frac{\partial u}{\partial y}\right)
        +\frac{\partial}{\partial y}
        \left(\mu\frac{\partial v}{\partial x}\right).
    \end{aligned}
    $$

    The velocity gradients scale as

    $$
    \begin{aligned}
        \frac{\partial u}{\partial x} & \sim\frac{U_e}{L},
        \\
        \frac{\partial v}{\partial y}
        & \sim\frac{\varepsilon U_e}{\delta}
        =\frac{U_e}{L},
        \\
        \frac{\partial u}{\partial y} & \sim\frac{U_e}{\delta},
        \\
        \frac{\partial v}{\partial x} & \sim\frac{\varepsilon U_e}{L}.
    \end{aligned}
    $$

    Each term then has the dimensional scale written under it:

    $$
    \begin{aligned}
        &\underbrace{\rho u\frac{\partial u}{\partial x}}
            _{\rho_e U_e^2/L}
        +\underbrace{\rho v\frac{\partial u}{\partial y}}
            _{\rho_e\varepsilon U_e^2/\delta}
        =-\underbrace{\frac{\partial p}{\partial x}}
            _{\rho_e U_e^2/L}
        \\
        &+2\underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial u}{\partial x}\right)}
            _{\mu_e U_e/L^2}
        -\frac{2}{3}\underbrace{\frac{\partial}{\partial x}
            \left[\mu\left(
                \frac{\partial u}{\partial x}
                +\frac{\partial v}{\partial y}
            \right)\right]}
            _{\mu_e U_e/L^2}
        \\
        &+\underbrace{\frac{\partial}{\partial y}
            \left(\mu\frac{\partial u}{\partial y}\right)}
            _{\mu_e U_e/\delta^2}
        +\underbrace{\frac{\partial}{\partial y}
            \left(\mu\frac{\partial v}{\partial x}\right)}
            _{\mu_e\varepsilon U_e/(L\delta)}.
    \end{aligned}
    $$

    **Thickness.** With inertia alone, the viscous terms drop out, only the inviscid
    equations remain, and the velocity cannot be brought to zero at the wall. With
    diffusion alone, nothing carries the layer downstream or joins it to the outer
    flow.
    The thickness is therefore the one at which streamwise inertia and
    wall-normal shear diffusion are of the same size:

    $$
    \rho_e\frac{U_e^2}{L}
    \sim\mu_e\frac{U_e}{\delta^2}.
    $$

    Solving for $\delta$,

    $$
    \delta^2\sim\frac{\mu_e L}{\rho_e U_e}
    \quad\Longrightarrow\quad
    \left(\frac{\delta}{L}\right)^2
    \sim\frac{\mu_e}{\rho_e U_e L}
    =\frac{1}{Re_L},
    $$

    with the edge Reynolds number $Re_L=\rho_e U_e L/\mu_e$, so that

    $$
    \varepsilon=\frac{\delta}{L}\sim Re_L^{-1/2},
    \qquad
    \varepsilon^2\sim Re_L^{-1}.
    $$

    The relation gives the order of magnitude of the thickness of an attached
    laminar layer; it does not predict the local thickness itself. With this balance the remaining viscous scales become

    $$
    \mu_e\frac{U_e}{L^2}
    =\left(\frac{\delta}{L}\right)^2
    \mu_e\frac{U_e}{\delta^2}
    \sim\varepsilon^2\rho_e\frac{U_e^2}{L},
    \qquad
    \mu_e\frac{\varepsilon U_e}{L\delta}
    =\varepsilon\frac{\delta}{L}
    \mu_e\frac{U_e}{\delta^2}
    \sim\varepsilon^2\rho_e\frac{U_e^2}{L}.
    $$

    Dividing the equation by the convective scale $\rho_e U_e^2/L$ gives the
    relative order of each term:

    $$
    \begin{aligned}
        &\underbrace{
            \frac{\rho u\,\dfrac{\partial u}{\partial x}}
                 {\rho_e U_e^2/L}
        }_{\mathcal{O}(1)}
        +\underbrace{
            \frac{\rho v\,\dfrac{\partial u}{\partial y}}
                 {\rho_e U_e^2/L}
        }_{\mathcal{O}(1)}
        =-\underbrace{
            \frac{\dfrac{\partial p}{\partial x}}
                 {\rho_e U_e^2/L}
        }_{\mathcal{O}(1)}
        \\
        &+2\underbrace{
            \frac{\dfrac{\partial}{\partial x}
                \left(\mu\dfrac{\partial u}{\partial x}\right)}
                 {\rho_e U_e^2/L}
        }_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        -\frac{2}{3}\underbrace{
            \frac{\dfrac{\partial}{\partial x}
                \left[\mu\left(
                    \dfrac{\partial u}{\partial x}
                    +\dfrac{\partial v}{\partial y}
                \right)\right]}
                 {\rho_e U_e^2/L}
        }_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        \\
        &+\underbrace{
            \frac{\dfrac{\partial}{\partial y}
                \left(\mu\dfrac{\partial u}{\partial y}\right)}
                 {\rho_e U_e^2/L}
        }_{\mathcal{O}(1)}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial y}
                \left(\mu\dfrac{\partial v}{\partial x}\right)}
                 {\rho_e U_e^2/L}
        }_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}.
    \end{aligned}
    $$

    Both convection terms, the pressure gradient (the forcing by the outer flow)
    and the wall-normal shear diffusion are kept. For $\varepsilon\rightarrow0$ the
    three $\mathcal{O}(\varepsilon^2)$ terms drop out:

    $$
    \boxed{
    \rho\left(
        u\frac{\partial u}{\partial x}
        +v\frac{\partial u}{\partial y}
    \right)
    =-\frac{\partial p}{\partial x}
    +\frac{\partial}{\partial y}
    \left(\mu\frac{\partial u}{\partial y}\right)
    }.
    $$

    ### Wall-normal momentum

    With the stresses inserted, the wall-normal momentum equation reads

    $$
    \begin{aligned}
        \rho\left(
            u\frac{\partial v}{\partial x}
            +v\frac{\partial v}{\partial y}
        \right)
        ={}&-\frac{\partial p}{\partial y}
        +\frac{\partial}{\partial x}
        \left(\mu\frac{\partial u}{\partial y}\right)
        +\frac{\partial}{\partial x}
        \left(\mu\frac{\partial v}{\partial x}\right)
        \\
        &+2\frac{\partial}{\partial y}
        \left(\mu\frac{\partial v}{\partial y}\right)
        -\frac{2}{3}\frac{\partial}{\partial y}
        \left[\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
        \right)\right].
    \end{aligned}
    $$

    The velocity gradients have the scales found above. On the common pressure
    reference, the wall-normal pressure gradient scales as

    $$
    \frac{\partial p}{\partial y}\sim\frac{\rho_e U_e^2}{\delta}.
    $$

    The convection terms scale as

    $$
    \begin{aligned}
        \rho u\frac{\partial v}{\partial x}
        &\sim\rho_e U_e\frac{\varepsilon U_e}{L}
        =\varepsilon\rho_e\frac{U_e^2}{L},
        \\
        \rho v\frac{\partial v}{\partial y}
        &\sim\rho_e(\varepsilon U_e)\frac{\varepsilon U_e}{\delta}
        =\varepsilon\rho_e\frac{U_e^2}{L},
    \end{aligned}
    $$

    and the viscous terms as

    $$
    \begin{aligned}
        \frac{\partial}{\partial x}
        \left(\mu\frac{\partial u}{\partial y}\right)
        &\sim\mu_e\frac{U_e}{L\delta},
        \\
        \frac{\partial}{\partial x}
        \left(\mu\frac{\partial v}{\partial x}\right)
        &\sim\mu_e\frac{\varepsilon U_e}{L^2},
        \\
        2\frac{\partial}{\partial y}
        \left(\mu\frac{\partial v}{\partial y}\right)
        &\sim\mu_e\frac{\varepsilon U_e}{\delta^2}
        =\mu_e\frac{U_e}{L\delta},
        \\
        \frac{2}{3}\frac{\partial}{\partial y}
        \left[\mu\left(
            \frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}
        \right)\right]
        &\sim\mu_e\frac{U_e}{L\delta}.
    \end{aligned}
    $$

    Each viscous scale is written as a multiple of $\mu_e U_e/\delta^2$, which the
    thickness balance sets equal to $\rho_e U_e^2/L$:

    $$
    \begin{aligned}
        \mu_e\frac{U_e}{L\delta}
        &=\frac{\delta}{L}
        \overbrace{\mu_e\frac{U_e}{\delta^2}}^{\sim\rho_e U_e^2/L}
        \sim\varepsilon\rho_e\frac{U_e^2}{L},
        \\
        \mu_e\frac{\varepsilon U_e}{L^2}
        &=\varepsilon\left(\frac{\delta}{L}\right)^2
        \underbrace{\mu_e\frac{U_e}{\delta^2}}_{\sim\rho_e U_e^2/L}
        \sim\varepsilon^3\rho_e\frac{U_e^2}{L},
        \\
        \mu_e\frac{\varepsilon U_e}{\delta^2}
        &=\varepsilon
        \underbrace{\mu_e\frac{U_e}{\delta^2}}_{\sim\rho_e U_e^2/L}
        \sim\varepsilon\rho_e\frac{U_e^2}{L}.
    \end{aligned}
    $$

    The term $\partial(\mu\,\partial v/\partial x)/\partial x$ is thus two orders of
    $\varepsilon$ below the other viscous terms. In the full equation:

    $$
    \begin{aligned}
        &\underbrace{\rho u\frac{\partial v}{\partial x}}
            _{\varepsilon\rho_e U_e^2/L}
        +\underbrace{\rho v\frac{\partial v}{\partial y}}
            _{\varepsilon\rho_e U_e^2/L}
        =-\underbrace{\frac{\partial p}{\partial y}}
            _{\rho_e U_e^2/\delta}
        \\
        &+\underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial u}{\partial y}\right)}
            _{\varepsilon\rho_e U_e^2/L}
        +\underbrace{\frac{\partial}{\partial x}
            \left(\mu\frac{\partial v}{\partial x}\right)}
            _{\varepsilon^3\rho_e U_e^2/L}
        \\
        &+2\underbrace{\frac{\partial}{\partial y}
            \left(\mu\frac{\partial v}{\partial y}\right)}
            _{\varepsilon\rho_e U_e^2/L}
        -\frac{2}{3}\underbrace{\frac{\partial}{\partial y}
            \left[\mu\left(
                \frac{\partial u}{\partial x}
                +\frac{\partial v}{\partial y}
            \right)\right]}
            _{\varepsilon\rho_e U_e^2/L}.
    \end{aligned}
    $$

    The reference scale of this equation is that of the pressure gradient,
    $\rho_e U_e^2/\delta=\varepsilon^{-1}\rho_e U_e^2/L$. Dividing by it multiplies
    every other scale by $\varepsilon$:

    $$
    \begin{aligned}
        &\underbrace{
            \frac{\rho u\dfrac{\partial v}{\partial x}}
                 {\rho_e U_e^2/\delta}
        }_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        +\underbrace{
            \frac{\rho v\dfrac{\partial v}{\partial y}}
                 {\rho_e U_e^2/\delta}
        }_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        =-\underbrace{
            \frac{\dfrac{\partial p}{\partial y}}
                 {\rho_e U_e^2/\delta}
        }_{\mathcal{O}(1)}
        \\
        &+\underbrace{
            \frac{\dfrac{\partial}{\partial x}
                \left(\mu\dfrac{\partial u}{\partial y}\right)}
                 {\rho_e U_e^2/\delta}
        }_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        +\underbrace{
            \frac{\dfrac{\partial}{\partial x}
                \left(\mu\dfrac{\partial v}{\partial x}\right)}
                 {\rho_e U_e^2/\delta}
        }_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^4)}}
        \\
        &+2\underbrace{
            \frac{\dfrac{\partial}{\partial y}
                \left(\mu\dfrac{\partial v}{\partial y}\right)}
                 {\rho_e U_e^2/\delta}
        }_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}
        -\frac{2}{3}\underbrace{
            \frac{\dfrac{\partial}{\partial y}
                \left[\mu\left(
                    \dfrac{\partial u}{\partial x}
                    +\dfrac{\partial v}{\partial y}
                \right)\right]}
                 {\rho_e U_e^2/\delta}
        }_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2)}}.
    \end{aligned}
    $$

    Only the pressure gradient is left as $\varepsilon\rightarrow0$:

    $$
    \boxed{\frac{\partial p}{\partial y}=0}.
    $$

    The pressure does not change across the layer and equals the edge pressure,

    $$
    p(x,y)=p_e(x),
    $$

    which still depends on $x$, so $\partial p/\partial x=dp_e/dx$ in the
    streamwise momentum equation.

    **Density.** The gas law holds at every point of the layer, including the edge,
    and the pressure is the same at both at a given $x$:

    $$
    \rho RT
    =
    \underbrace{p(x,y)}_{=\,p_e(x)}
    =
    \rho_eRT_e.
    $$

    Division by $\rho_e RT$ gives

    $$
    \boxed{
    \frac{\rho}{\rho_e}
    =
    \frac{T_e}{T}
    }.
    $$

    Density is thus no longer an independent unknown: a hot region near the wall
    is a region of low density. The step uses a single value of $R$ through the
    layer and would have to be changed for a gas whose molar mass varies, as in
    dissociation.

    ### Energy

    The stresses are inserted into $\Phi$ and the shear term is expanded. With
    $\partial p/\partial y=0$ the wall-normal pressure work vanishes and
    $\partial p/\partial x=dp_e/dx$:

    $$
    \begin{aligned}
    \rho\left(
        u\frac{\partial h}{\partial x}
        +v\frac{\partial h}{\partial y}
    \right)
    ={}&u\frac{dp_e}{dx}
    +\cancelto{0}{v\frac{\partial p}{\partial y}}
    +\frac{\partial}{\partial x}
        \left(k\frac{\partial T}{\partial x}\right)
    +\frac{\partial}{\partial y}
        \left(k\frac{\partial T}{\partial y}\right)
    \\
    &+2\mu\left(\frac{\partial u}{\partial x}\right)^2
    +2\mu\left(\frac{\partial v}{\partial y}\right)^2
    -\frac{2}{3}\mu\left(
        \frac{\partial u}{\partial x}
        +\frac{\partial v}{\partial y}
    \right)^2
    \\
    &+\mu\left(\frac{\partial u}{\partial y}\right)^2
    +2\mu\frac{\partial u}{\partial y}\frac{\partial v}{\partial x}
    +\mu\left(\frac{\partial v}{\partial x}\right)^2.
    \end{aligned}
    $$

    The square $\mu(\partial u/\partial y+\partial v/\partial x)^2$ gives three
    terms, including the cross term $2\mu\,(\partial u/\partial y)(\partial v/\partial x)$.
    Both convection terms scale as $\rho_e U_e\Delta h/L$ (the wall-normal one as
    $\rho_e(\varepsilon U_e)\Delta h/\delta$), and the pressure work as
    $u\,dp_e/dx\sim\rho_e U_e^3/L$. The conduction and dissipation terms scale as

    $$
    \begin{aligned}
        \frac{\partial}{\partial x}
        \left(k\frac{\partial T}{\partial x}\right)
        &\sim k_e\frac{\Delta T}{L^2},
        \\
        \frac{\partial}{\partial y}
        \left(k\frac{\partial T}{\partial y}\right)
        &\sim k_e\frac{\Delta T}{\delta^2},
        \\
        \mu\left(\frac{\partial u}{\partial x}\right)^2
        &\sim\mu_e\frac{U_e^2}{L^2},
        \\
        \mu\left(\frac{\partial v}{\partial y}\right)^2
        &\sim\mu_e\frac{U_e^2}{L^2},
        \\
        \mu\left(\frac{\partial u}{\partial x}
            +\frac{\partial v}{\partial y}\right)^2
        &\sim\mu_e\frac{U_e^2}{L^2},
        \\
        \mu\left(\frac{\partial u}{\partial y}\right)^2
        &\sim\mu_e\frac{U_e^2}{\delta^2},
        \\
        \mu\frac{\partial u}{\partial y}\frac{\partial v}{\partial x}
        &\sim\mu_e\frac{\varepsilon U_e^2}{L\delta},
        \\
        \mu\left(\frac{\partial v}{\partial x}\right)^2
        &\sim\mu_e\frac{\varepsilon^2 U_e^2}{L^2}.
    \end{aligned}
    $$

    The conductivity is written with the Prandtl number, $k_e=\mu_e c_p/Pr$, so
    $k_e\Delta T=\mu_e\Delta h/Pr$. Each scale is again expressed through
    $\mu_e U_e/\delta^2\sim\rho_e U_e^2/L$:

    $$
    \begin{aligned}
        k_e\frac{\Delta T}{\delta^2}
        &=\frac{1}{Pr}\frac{\Delta h}{U_e}
        \overbrace{\mu_e\frac{U_e}{\delta^2}}^{\sim\rho_e U_e^2/L}
        \sim\frac{1}{Pr}\rho_e\frac{U_e\Delta h}{L},
        \\
        k_e\frac{\Delta T}{L^2}
        &=\frac{\varepsilon^2}{Pr}\frac{\Delta h}{U_e}
        \underbrace{\mu_e\frac{U_e}{\delta^2}}_{\sim\rho_e U_e^2/L}
        \sim\frac{\varepsilon^2}{Pr}\rho_e\frac{U_e\Delta h}{L},
        \\
        \mu_e\frac{U_e^2}{\delta^2}
        &=U_e
        \underbrace{\mu_e\frac{U_e}{\delta^2}}_{\sim\rho_e U_e^2/L}
        \sim\rho_e\frac{U_e^3}{L},
        \\
        \mu_e\frac{U_e^2}{L^2}
        &=\varepsilon^2U_e
        \underbrace{\mu_e\frac{U_e}{\delta^2}}_{\sim\rho_e U_e^2/L}
        \sim\varepsilon^2\rho_e\frac{U_e^3}{L},
        \\
        \mu_e\frac{\varepsilon U_e^2}{L\delta}
        &=\varepsilon^2U_e
        \underbrace{\mu_e\frac{U_e}{\delta^2}}_{\sim\rho_e U_e^2/L}
        \sim\varepsilon^2\rho_e\frac{U_e^3}{L},
        \\
        \mu_e\frac{\varepsilon^2 U_e^2}{L^2}
        &=\varepsilon^4U_e
        \underbrace{\mu_e\frac{U_e}{\delta^2}}_{\sim\rho_e U_e^2/L}
        \sim\varepsilon^4\rho_e\frac{U_e^3}{L}.
    \end{aligned}
    $$

    Dividing by the convective scale $\rho_e U_e\Delta h/L$ gives the relative
    orders. The pressure work and the shear dissipation both carry the factor
    $U_e^2/\Delta h$; the conduction terms carry $1/Pr$:

    $$
    \begin{aligned}
    &\underbrace{\frac{\rho u\dfrac{\partial h}{\partial x}}
        {\rho_e U_e\Delta h/L}}_{\mathcal{O}(1)}
    +\underbrace{\frac{\rho v\dfrac{\partial h}{\partial y}}
        {\rho_e U_e\Delta h/L}}_{\mathcal{O}(1)}
    =\underbrace{\frac{u\dfrac{dp_e}{dx}}
        {\rho_e U_e\Delta h/L}}_{\mathcal{O}(U_e^2/\Delta h)}
    \\
    &+\underbrace{\frac{\dfrac{\partial}{\partial x}
        \left(k\dfrac{\partial T}{\partial x}\right)}
        {\rho_e U_e\Delta h/L}}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2/Pr)}}
    +\underbrace{\frac{\dfrac{\partial}{\partial y}
        \left(k\dfrac{\partial T}{\partial y}\right)}
        {\rho_e U_e\Delta h/L}}_{\mathcal{O}(1/Pr)}
    \\
    &+2\underbrace{\frac{\mu\left(\dfrac{\partial u}{\partial x}\right)^2}
        {\rho_e U_e\Delta h/L}}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
    +2\underbrace{\frac{\mu\left(\dfrac{\partial v}{\partial y}\right)^2}
        {\rho_e U_e\Delta h/L}}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
    \\
    &-\frac{2}{3}\underbrace{\frac{\mu\left(
        \dfrac{\partial u}{\partial x}+\dfrac{\partial v}{\partial y}\right)^2}
        {\rho_e U_e\Delta h/L}}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
    +\underbrace{\frac{\mu\left(\dfrac{\partial u}{\partial y}\right)^2}
        {\rho_e U_e\Delta h/L}}_{\mathcal{O}(U_e^2/\Delta h)}
    \\
    &+2\underbrace{\frac{\mu\dfrac{\partial u}{\partial y}\dfrac{\partial v}{\partial x}}
        {\rho_e U_e\Delta h/L}}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^2U_e^2/\Delta h)}}
    +\underbrace{\frac{\mu\left(\dfrac{\partial v}{\partial x}\right)^2}
        {\rho_e U_e\Delta h/L}}_{\cancelto{\ll1}{\mathcal{O}(\varepsilon^4U_e^2/\Delta h)}}.
    \end{aligned}
    $$

    With $Pr=O(1)$ and $U_e^2/\Delta h=O(1)$, all terms that are not marked
    $\ll1$ are of the same order. The shear dissipation is of order
    $U_e^2/\Delta h$, not $U_e^2/(Pr\,\Delta h)$: it is the Prandtl number that
    weights conduction, not dissipation. Only for $U_e^2\ll\Delta h$, that is at low
    speed, could dissipation be dropped. Dropping the terms marked $\ll1$ gives

    $$
    \boxed{
    \rho\left(
        u\frac{\partial h}{\partial x}
        +v\frac{\partial h}{\partial y}
    \right)
    =u\frac{dp_e}{dx}
    +\frac{\partial}{\partial y}
        \left(k\frac{\partial T}{\partial y}\right)
    +\mu\left(\frac{\partial u}{\partial y}\right)^2
    }.
    $$

    Together with continuity, the streamwise momentum equation with
    $\partial p/\partial x=dp_e/dx$, and $\partial p/\partial y=0$, this is the
    set of boundary-layer equations at the top of the page.

The outer flow imposes the pressure $p_e(x)$. The unknowns $u$, $v$, $T$ and
$\rho$ follow from continuity, streamwise momentum and energy, closed by the gas
model

$$
\begin{aligned}
p&=\rho R T,
\\
h&=c_pT,
\\
e&=c_vT,
\\
\gamma&=\frac{c_p}{c_v},
\end{aligned}
$$

by the transport laws $\mu(T)$ and $k(T)$, where the conductivity may be taken
from a constant Prandtl number,

$$
k=\frac{\mu c_p}{Pr},
$$

and by the density–temperature relation that follows from $\partial p/\partial y=0$
(see the derivation):

$$
\boxed{
\frac{\rho}{\rho_e}
=
\frac{T_e}{T}
}.
$$

## Boundary Conditions

A stationary wall that does not let fluid through gives no slip and no penetration,

$$
y=0:
\quad
u=0,
\quad
v=0.
$$

The thermal condition at the wall is either a prescribed temperature,

$$
T(x,0)=T_w(x),
$$

or zero heat flux (adiabatic wall),

$$
q_w=-k\left.\frac{\partial T}{\partial y}\right|_{y=0}=0.
$$

An adiabatic wall is not at the edge temperature: its temperature is part of the
solution and is raised by viscous dissipation. At the edge of the layer,
$y\rightarrow\infty$, the profiles approach the outer inviscid flow:

$$
\begin{aligned}
u& \rightarrow U_e(x),
\\
T&\rightarrow T_e(x),
\\
p&\rightarrow p_e(x),
\\
\rho&\rightarrow\rho_e(x).
\end{aligned}
$$

The edge density is $\rho_e=p_e/(RT_e)$. All four edge values are functions of $x$.

## Outer Inviscid Flow

Because $p=p_e(x)$ across the layer, the pressure gradient in the momentum and
energy equations is that of the edge flow. The edge flow is inviscid, and its
streamwise momentum balance gives

$$
-\frac{dp_e}{dx}
=\rho_e U_e\frac{dU_e}{dx}.
$$

With this relation the pressure gradient can be replaced by the prescribed edge
velocity $U_e(x)$. Both $\rho_e$ and $U_e$ on the right-hand side vary with $x$.

## Total-Enthalpy Form

For the similarity solutions the energy equation is used in terms of the total
enthalpy. The total enthalpy and the shear stress are

$$
h_0=h+\frac{u^2}{2},
\qquad
\tau=\mu\frac{\partial u}{\partial y}.
$$

Multiplying the streamwise momentum equation by $u$ and using
$u\,\partial u/\partial x=\partial(u^2/2)/\partial x$ (and likewise for $y$) gives
a transport equation for the kinetic energy:

$$
\rho\left(
    u\frac{\partial}{\partial x}\left(\frac{u^2}{2}\right)
    +v\frac{\partial}{\partial y}\left(\frac{u^2}{2}\right)
\right)
=-u\frac{dp_e}{dx}
+u\frac{\partial}{\partial y}
\left(\mu\frac{\partial u}{\partial y}\right).
$$

Adding it to the energy equation cancels the pressure work $u\,dp_e/dx$:

$$
\rho\left(
    u\frac{\partial h_0}{\partial x}
    +v\frac{\partial h_0}{\partial y}
\right)
=\frac{\partial}{\partial y}
\left(k\frac{\partial T}{\partial y}\right)
+u\frac{\partial}{\partial y}
\left(\mu\frac{\partial u}{\partial y}\right)
+\mu\left(\frac{\partial u}{\partial y}\right)^2.
$$

The viscous work and the dissipation combine into one derivative,

$$
u\frac{\partial}{\partial y}
\left(\mu\frac{\partial u}{\partial y}\right)
+\mu\left(\frac{\partial u}{\partial y}\right)^2
=\frac{\partial}{\partial y}
\left(\mu u\frac{\partial u}{\partial y}\right)
=\frac{\partial}{\partial y}(u\tau),
$$

which gives the total-enthalpy equation

$$
\rho\left(
    u\frac{\partial h_0}{\partial x}
    +v\frac{\partial h_0}{\partial y}
\right)
=
\frac{\partial}{\partial y}
\left(
    k\frac{\partial T}{\partial y}
    +u\tau
\right).
$$

**Prandtl-number form.** By the chain rule, $u\,\partial u/\partial y=\partial(u^2/2)/\partial y$,
so the viscous-work flux is $\mu$ times the wall-normal gradient of $u^2/2$:

$$
\mu u\frac{\partial u}{\partial y}
=\mu\frac{\partial}{\partial y}\left(\frac{u^2}{2}\right).
$$

For a calorically perfect gas $dh=c_p\,dT$, and with $Pr=\mu c_p/k$ the heat flux
becomes

$$
k\frac{\partial T}{\partial y}
=\frac{k}{c_p}\frac{\partial h}{\partial y}
=\frac{\mu}{Pr}\frac{\partial h}{\partial y}.
$$

The static enthalpy is replaced by $h=h_0-u^2/2$:

$$
\frac{\partial h}{\partial y}
=\frac{\partial h_0}{\partial y}
-\frac{\partial}{\partial y}\left(\frac{u^2}{2}\right).
$$

The conductive and viscous-work fluxes together are then

$$
k\frac{\partial T}{\partial y}
+\mu u\frac{\partial u}{\partial y}
=
\frac{\mu}{Pr}
\left[
    \frac{\partial h_0}{\partial y}
    -\frac{\partial}{\partial y}\left(\frac{u^2}{2}\right)
\right]
+\mu\frac{\partial}{\partial y}\left(\frac{u^2}{2}\right),
$$

and after collecting the kinetic-energy terms

$$
k\frac{\partial T}{\partial y}
+\mu u\frac{\partial u}{\partial y}
=
\frac{\mu}{Pr}\frac{\partial h_0}{\partial y}
+\left(1-\frac{1}{Pr}\right)\mu
\frac{\partial}{\partial y}\left(\frac{u^2}{2}\right).
$$

The total-enthalpy equation becomes

$$
\boxed{
\rho\left(
    u\frac{\partial h_0}{\partial x}
    +v\frac{\partial h_0}{\partial y}
\right)
=
\frac{\partial}{\partial y}
\left(\frac{\mu}{Pr}\frac{\partial h_0}{\partial y}\right)
+\frac{\partial}{\partial y}
\left[
    \left(1-\frac{1}{Pr}\right)\mu
    \frac{\partial}{\partial y}\left(\frac{u^2}{2}\right)
\right]
}.
$$

This equation contains **no pressure gradient**: the pressure work of the energy
equation has cancelled against $u$ times the pressure gradient of the momentum
equation. No restriction on $U_e(x)$ is needed for it.
The velocity field enters only through the viscous-work term, which is
proportional to $1-1/Pr$. For $Pr=1$ that term vanishes and

$$
\rho\left(
    u\frac{\partial h_0}{\partial x}
    +v\frac{\partial h_0}{\partial y}
\right)
=
\frac{\partial}{\partial y}
\left(\mu\frac{\partial h_0}{\partial y}\right),
$$

i.e. $h_0$ obeys the same operator as $u$ in the streamwise momentum equation
with $dp_e/dx=0$. The similarity derivations ([Falkner–Skan](../falkner_skan/index.md))
start from the boxed total-enthalpy equation.

[^white_2006]: White, F. M. (2006). *Viscous Fluid Flow*, 3rd ed. McGraw-Hill, New York.
[^schlichting_2017]: Schlichting, H. & Gersten, K. (2017). *Boundary-Layer Theory*, 9th ed. Springer. DOI: [10.1007/978-3-662-52919-5](https://doi.org/10.1007/978-3-662-52919-5)

# Quasi-3D Boundary Layer (Infinite Swept Wing)

On an infinite swept wing nothing changes along the span. In wing-aligned coordinates, $x$ is
chordwise (normal to the leading edge), $y$ normal to the wall and $z$ spanwise (parallel to
the leading edge); $\Lambda$ is the sweep angle. The equations below follow from the
[3D boundary-layer equations](3d_equations.md) with $\partial/\partial z = 0$. They are the
starting point of the [Falkner-Skan-Cooke derivation](../falkner_skan_cooke/derivation.md).

## Assumptions

- The assumptions of the [3D boundary-layer equations](3d_equations.md): steady, laminar,
  calorically perfect gas, $\mu(T)$, thin layer, chordwise and spanwise velocities of the same
  order (finite sweep).
- Infinite span: $\partial/\partial z = 0$ for every flow quantity, including the edge pressure.
- The chordwise edge state $U_e(x)$, $T_e(x)$, $\rho_e(x)$, $p_e(x)$ may vary along the chord.

## Reduction of the 3D equations

The spanwise derivatives drop out term by term. Continuity:

$$
\frac{\partial(\rho u)}{\partial x} + \frac{\partial(\rho v)}{\partial y}
+ \underbrace{\frac{\partial(\rho w)}{\partial z}}_{0} = 0.
$$

Chordwise momentum, without spanwise convection:

$$
\rho\left(u\frac{\partial u}{\partial x} + v\frac{\partial u}{\partial y}
+ \underbrace{w\frac{\partial u}{\partial z}}_{0}\right)
= -\frac{dp_e}{dx} + \frac{\partial}{\partial y}\left(\mu\frac{\partial u}{\partial y}\right).
$$

Spanwise momentum, without spanwise convection and without a spanwise pressure gradient:

$$
\rho\left(u\frac{\partial w}{\partial x} + v\frac{\partial w}{\partial y}
+ \underbrace{w\frac{\partial w}{\partial z}}_{0}\right)
= -\underbrace{\frac{\partial p_e}{\partial z}}_{0} + \frac{\partial}{\partial y}\left(\mu\frac{\partial w}{\partial y}\right).
$$

Energy: spanwise convection and spanwise pressure work drop out, the dissipation of the
spanwise shear stays:

$$
\begin{aligned}
\rho\left(u\frac{\partial h}{\partial x} + v\frac{\partial h}{\partial y}
+ \underbrace{w\frac{\partial h}{\partial z}}_{0}\right)
&= u\frac{dp_e}{dx} + \underbrace{w\frac{\partial p_e}{\partial z}}_{0} \\
&\quad + \frac{\partial}{\partial y}\left(k\frac{\partial T}{\partial y}\right)
+ \mu\left(\frac{\partial u}{\partial y}\right)^2 + \mu\left(\frac{\partial w}{\partial y}\right)^2.
\end{aligned}
$$

## Boundary-layer equations of the infinite swept wing

$$
\boxed{
\begin{aligned}
\frac{\partial(\rho u)}{\partial x} + \frac{\partial(\rho v)}{\partial y} &= 0,\\
\rho\left(u\frac{\partial u}{\partial x} + v\frac{\partial u}{\partial y}\right)
&= -\frac{dp_e}{dx} + \frac{\partial}{\partial y}\left(\mu\frac{\partial u}{\partial y}\right),\\
\frac{\partial p}{\partial y} &= 0,\\
\rho\left(u\frac{\partial w}{\partial x} + v\frac{\partial w}{\partial y}\right)
&= \frac{\partial}{\partial y}\left(\mu\frac{\partial w}{\partial y}\right),\\
\rho\left(u\frac{\partial h}{\partial x} + v\frac{\partial h}{\partial y}\right)
&= u\frac{dp_e}{dx} + \frac{\partial}{\partial y}\left(k\frac{\partial T}{\partial y}\right)
+ \mu\left(\frac{\partial u}{\partial y}\right)^2 + \mu\left(\frac{\partial w}{\partial y}\right)^2.
\end{aligned}
}
$$

Compared with the [2D equations](2d_equations.md), there is a spanwise momentum equation and a
second dissipation term. The spanwise momentum equation has no pressure gradient: only
viscous stresses change $w$. Boundary conditions:

$$
\begin{aligned}
y = 0:&\quad u = 0,\quad v = 0,\quad w = 0,\quad T = T_w\ \text{or}\ \frac{\partial T}{\partial y} = 0; \\
y\to\infty:&\quad u\to U_e(x),\quad w\to W_e,\quad T\to T_e(x).
\end{aligned}
$$

In incompressible flow the chordwise problem can be solved without the spanwise one. In a
compressible layer this independence is lost: $\rho$ and $\mu$ depend on $T$, and $T$ depends on
$w$ through the dissipation $\mu(\partial w/\partial y)^2$. The coupling vanishes only as
$M_e\to 0$.

## Edge conditions

At the edge, $u = U_e(x)$, $w = W_e$, and wall-normal derivatives vanish. The spanwise momentum
equation evaluated there leaves

$$
\rho_eU_e\frac{dW_e}{dx} = 0\quad\Rightarrow\quad W_e = \text{const},
$$

with the value set by the free stream, $W_e = U_\infty\sin\Lambda$. The chordwise momentum equation
at the edge gives the planar Euler relation,

$$
-\frac{dp_e}{dx} = \rho_eU_e\frac{dU_e}{dx}.
$$

The magnitude of the edge velocity and the edge-streamline angle $\psi_p$ are

$$
\begin{aligned}
Q_e &= \sqrt{U_e^2 + W_e^2}, \\
\cos\psi_p &= \frac{U_e}{Q_e}, \\
\sin\psi_p &= \frac{W_e}{Q_e}.
\end{aligned}
$$

$\psi_p$ is the sweep angle $\Lambda$ only where $U_e = U_\infty\cos\Lambda$, for example on a swept
flat plate ($\beta = 0$). Where the flow accelerates or decelerates along the chord, $\psi_p$
changes with $x$ and differs from $\Lambda$. simbl's input `psi_p` is $\psi_p$.

Both velocity components carry kinetic energy. The edge total enthalpy is constant because
the outer flow is inviscid and adiabatic, the edge Mach number is formed with $Q_e$, and the
stagnation temperature has its planar form:

$$
h_{0,e} = c_pT_e + \frac{U_e^2 + W_e^2}{2} = c_pT_e + \frac{Q_e^2}{2} = \text{const},
$$

$$
M_e = \frac{Q_e}{a_e},
\qquad
T_{0,e} = \frac{h_{0,e}}{c_p} = T_e + \frac{Q_e^2}{2c_p} = T_e\left(1 + \frac{\gamma-1}{2}M_e^2\right).
$$

With $h_{0,e}$ and $W_e$ constant, the edge temperature responds to the chordwise acceleration
only:

$$
0 = c_p\frac{dT_e}{dx} + U_e\frac{dU_e}{dx} + W_e\underbrace{\frac{dW_e}{dx}}_{0}
\quad\Rightarrow\quad
c_p\frac{dT_e}{dx} = -U_e\frac{dU_e}{dx}.
$$

### Edge state from a pressure distribution

For a wing of sweep $\Lambda$ in a free stream $M_\infty$, $p_\infty$, $T_\infty$, the inviscid
pressure $p_e(x)$ is that of the unswept section at $M_\infty\cos\Lambda$ (the inviscid equations
are independent of the constant spanwise velocity). Without a shock, the stagnation state of
the edge flow is that of the free stream,

$$
\begin{aligned}
T_{0,e} &= T_{0,\infty} = T_\infty\left(1 + \frac{\gamma-1}{2}M_\infty^2\right),
\\
p_{0,e} &= p_{0,\infty} = p_\infty\left(1 + \frac{\gamma-1}{2}M_\infty^2\right)^{\gamma/(\gamma-1)},
\end{aligned}
$$

and the isentropic relation gives the edge temperature, then the edge velocities:

$$
\begin{aligned}
\frac{T_e}{T_{0,e}} &= \left(\frac{p_e}{p_{0,e}}\right)^{(\gamma-1)/\gamma},
\\
Q_e &= \sqrt{2c_p\left(T_{0,e} - T_e\right)},
\\
U_e &= \sqrt{Q_e^2 - W_e^2} = \sqrt{2c_p\left(T_{0,e} - T_e\right) - W_e^2}.
\end{aligned}
$$

$\psi_p$, $M_e$ and $\rho_e = p_e/(RT_e)$ then follow at every station. If $M_\infty\cos\Lambda > 1$, a
shock stands ahead of the leading edge. It leaves $W_e$ and $T_{0,e}$ unchanged and lowers
$p_{0,e}$, which then replaces $p_{0,\infty}$ above.

## Total-enthalpy form

The total enthalpy of the swept layer contains both velocity components,

$$
h_0 = h + \frac{u^2 + w^2}{2}.
$$

The chordwise part combines as in two dimensions (energy plus $u$ times chordwise momentum,
which removes the pressure work). The spanwise part adds the kinetic energy $w^2/2$, whose
convective terms are $w$ times those of $w$; the spanwise momentum equation turns them into a
viscous term, which combines with the spanwise dissipation:

$$
\rho\left[u\frac{\partial}{\partial x}\left(\frac{w^2}{2}\right) + v\frac{\partial}{\partial y}\left(\frac{w^2}{2}\right)\right]
= w\,\rho\left(u\frac{\partial w}{\partial x} + v\frac{\partial w}{\partial y}\right)
= w\frac{\partial}{\partial y}\left(\mu\frac{\partial w}{\partial y}\right),
$$

$$
\mu\left(\frac{\partial w}{\partial y}\right)^2 + w\frac{\partial}{\partial y}\left(\mu\frac{\partial w}{\partial y}\right)
= \frac{\partial}{\partial y}\left(\mu w\frac{\partial w}{\partial y}\right).
$$

The total-enthalpy equation is then a balance of fluxes:

$$
\rho\left(u\frac{\partial h_0}{\partial x} + v\frac{\partial h_0}{\partial y}\right)
= \frac{\partial}{\partial y}\left(k\frac{\partial T}{\partial y} + \mu u\frac{\partial u}{\partial y} + \mu w\frac{\partial w}{\partial y}\right).
$$

With $k\,\partial T/\partial y = (\mu/Pr)\,\partial h/\partial y$ and $h = h_0 - (u^2+w^2)/2$, the
kinetic-energy parts of the heat flux and of the viscous work collect into one term:

$$
\boxed{
\rho\left(u\frac{\partial h_0}{\partial x} + v\frac{\partial h_0}{\partial y}\right)
= \frac{\partial}{\partial y}\left(\frac{\mu}{Pr}\frac{\partial h_0}{\partial y}\right)
+ \frac{\partial}{\partial y}\left[\left(1 - \frac{1}{Pr}\right)\mu\frac{\partial}{\partial y}\left(\frac{u^2 + w^2}{2}\right)\right]
}
$$

It is the [2D total-enthalpy equation](2d_equations.md) with $u^2$ replaced by $u^2 + w^2$, and it
contains no pressure gradient.

For $Pr = 1$ and an adiabatic wall, $h_0 = h_{0,e}$ satisfies the equation and its boundary
conditions, and with $Q_e^2/(c_pT_e) = (\gamma-1)M_e^2$:

$$
\frac{T}{T_e} = 1 + \frac{\gamma-1}{2}M_e^2\left(1 - \frac{u^2 + w^2}{Q_e^2}\right).
$$

The adiabatic wall reaches $T_{aw} = T_{0,e}$, which contains the kinetic energy of both
components: sweep lowers the chordwise Mach number but not the recovery temperature.

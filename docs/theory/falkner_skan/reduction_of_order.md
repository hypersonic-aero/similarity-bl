# Reduction of Order

This page turns the locally similar equations of the [derivation](derivation.md) into the
first-order system that `simbl.solver.falkner_skan.ode.bl_ode` integrates. The momentum
equation and the energy equation in the temperature form are

$$
\left(Cf''\right)' + ff'' + \beta\left[\Theta - (f')^2\right] = 0,
$$

$$
\left(\frac{C}{Pr}\Theta'\right)' + f\Theta' + (\gamma-1)M_e^2C(f'')^2
= (\gamma-1)M_e^2\beta f'\left[\Theta - (f')^2\right],
$$

where primes denote $d/d\eta$. For $\beta = 0$ they are the flat-plate equations; the
right-hand side and the pressure-gradient term of the momentum equation are what local
similarity adds for $\beta\neq 0$.

## Chapman-Rubesin parameter

For a perfect gas at constant pressure $\rho/\rho_e = 1/\Theta$, so with $\mu = \mu(T)$ and
$T = T_e\Theta$

$$
C = \frac{\rho\mu}{\rho_e\mu_e} = \frac{\mu(T_e\Theta)}{\mu_e\Theta}.
$$

$C$ depends on the solution through $\Theta$, and the outer derivatives of both equations act
on products with $C$: on $Cf''$ and on $(C/Pr)\Theta'$.

## Fluxes as unknowns

Expanding these derivatives by the product rule, $(Cf'')' = C'f'' + Cf'''$, would bring in
$C' = (dC/d\Theta)\,\Theta'$, and with it the derivative $d\mu/dT$ of the viscosity law. The
products themselves are taken as unknowns instead, so that no derivative of $C$ appears. The
unknowns are

$$
\begin{aligned}
Y_0 &= f, \\
Y_1 &= f', \\
Y_2 &= Cf'', \\
Y_3 &= \Theta, \\
Y_4 &= \frac{C}{Pr}\Theta'.
\end{aligned}
$$

$Y_2$ is the shear stress and $Y_4$ the heat flux in the transformed variables. The velocity
and temperature gradients follow from them,

$$
f'' = \frac{Y_2}{C},\qquad \Theta' = Pr\,\frac{Y_4}{C},
$$

so that $ff'' = Y_0Y_2/C$, $f\Theta' = Pr\,Y_0Y_4/C$ and $C(f'')^2 = Y_2^2/C$. With these, the
momentum equation is $Y_2' = -Y_0Y_2/C - \beta(Y_3 - Y_1^2)$, and the energy equation is
$Y_4' = -Pr\,Y_0Y_4/C - (\gamma-1)M_e^2Y_2^2/C + (\gamma-1)M_e^2\beta Y_1(Y_3 - Y_1^2)$.

## First-order system

!!! info ""

    $$
    \begin{aligned}
    Y_0' &= Y_1,\\
    Y_1' &= \frac{Y_2}{C},\\
    Y_2' &= -\frac{Y_0Y_2}{C} - \beta\left(Y_3 - Y_1^2\right),\\
    Y_3' &= Pr\,\frac{Y_4}{C},\\
    Y_4' &= -Pr\,\frac{Y_0Y_4}{C} - (\gamma-1)M_e^2\frac{Y_2^2}{C}
    + (\gamma-1)M_e^2\beta\,Y_1\left(Y_3 - Y_1^2\right),\\
    C &= \frac{\mu(T_eY_3)}{\mu_eY_3}.
    \end{aligned}
    $$

$C$ enters only algebraically, through the viscosity $\mu(T)$ itself. The viscosity law is never
differentiated, so any law that is continuous in $T$ can be used. A law whose derivative
$d\mu/dT$ jumps, such as Sutherland's law with a linear branch at low temperature, gives a
right-hand side that is still continuous in $\eta$; with $d\mu/dT$ in the equations, the
right-hand side would jump where the layer crosses the kink.

In the code, $Y_k$ is the array element `y[k]`. The code bounds $T\geq 1\ \mathrm{K}$,
$\Theta\geq 10^{-10}$ and $C\geq 10^{-10}$ when it evaluates $C$, so that trial steps of the
iteration with unphysical values can be evaluated; the bounds are not active in a physical
solution.

## Boundary conditions

$$
\begin{aligned}
\eta = 0:&\quad Y_0 = 0,\quad Y_1 = 0, \\
&\quad Y_3 = \Theta_w\ \text{(isothermal)}\ \text{or}\ Y_4 = 0\ \text{(adiabatic)}; \\
\eta = \eta_{\max}:&\quad Y_1 = 1,\quad Y_3 = 1.
\end{aligned}
$$

Two wall values are unknown: $\boldsymbol{s} = (Y_2(0),\ Y_4(0))$ for an isothermal wall and
$\boldsymbol{s} = (Y_2(0),\ Y_3(0))$ for an adiabatic wall. Shooting finds them with a Newton
iteration on the two edge conditions; the `bvp` method solves for the whole profile at once.

## Reported profiles and wall values

simbl reports the profiles $f$, $f'$, $f''$, $\Theta$ and $\Theta'$ and the wall values
$f''(0) = Y_2(0)/C_w$, $\Theta_w$ and $\Theta'(0) = Pr\,Y_4(0)/C_w$, formed from the fluxes with
$C$ at each point. The initial guesses (lookup tables, user guesses) are given as $f''(0)$ and
$\Theta_w$ or $\Theta'(0)$, and are converted to $\boldsymbol{s}$ in the same way.

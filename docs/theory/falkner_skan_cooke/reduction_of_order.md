# Reduction of Order

This page turns the locally similar equations of the [derivation](derivation.md) into the
first-order system that `simbl.solver.falkner_skan_cooke.ode.bl_ode` integrates. The momentum
equations and the energy equation in the total-enthalpy form are

$$
\left(Cf''\right)' + ff'' + \beta\left[\Theta - (f')^2\right] = 0,
\qquad
\left(Cg'\right)' + fg' = 0,
$$

$$
\left(\frac{C}{Pr}S'\right)' + fS'
+ \frac{2\lambda}{1+\lambda}\left[\left(1-\frac{1}{Pr}\right)C\left(f'f''\cos^2\psi_p + gg'\sin^2\psi_p\right)\right]' = 0,
$$

with $S = h_0/h_{0,e}$, $\lambda = \frac{\gamma-1}{2}M_e^2$, $M_e = Q_e/a_e$, and primes for $d/d\eta$.
The closure gives the temperature ratio,

$$
(1+\lambda)S = \Theta + \lambda\cos^2\psi_p(f')^2 + \lambda\sin^2\psi_p\,g^2,
$$

and the Chapman-Rubesin parameter is, as in the [planar case](../falkner_skan/reduction_of_order.md),
$C = \mu(T_e\Theta)/(\mu_e\Theta)$.

## Fluxes as unknowns

The outer derivatives act on $Cf''$, on $Cg'$ and on the sum of the conduction and the
viscous-work flux of the energy equation. As in the planar case, these products are taken as
unknowns, so that $d\mu/dT$ is not needed:

$$
Y_0 = f,\quad Y_1 = f',\quad Y_2 = Cf'',\quad Y_3 = g,\quad Y_4 = Cg',\quad Y_5 = S,
$$

$$
Y_6 = \frac{C}{Pr}S' + \frac{2\lambda}{1+\lambda}\left(1-\frac{1}{Pr}\right)C\left(f'f''\cos^2\psi_p + gg'\sin^2\psi_p\right).
$$

With $Cf'f'' = Y_1Y_2$ and $Cgg' = Y_3Y_4$, the definition of $Y_6$ gives the gradient of $S$,

$$
S' = \frac{Pr}{C}\left[Y_6 - \frac{2\lambda}{1+\lambda}\left(1-\frac{1}{Pr}\right)\left(Y_1Y_2\cos^2\psi_p + Y_3Y_4\sin^2\psi_p\right)\right],
$$

and the energy equation becomes $Y_6' = -Y_0S'$.

## First-order system

!!! info ""

    $$
    \begin{aligned}
    Y_0' &= Y_1, & Y_1' &= \frac{Y_2}{C},\\
    Y_2' &= -\frac{Y_0Y_2}{C} - \beta\left(\Theta - Y_1^2\right), & Y_3' &= \frac{Y_4}{C},\\
    Y_4' &= -\frac{Y_0Y_4}{C}, & Y_5' &= S',\\
    Y_6' &= -Y_0S',
    \end{aligned}
    $$

with $S'$ from the relation above, and $\Theta$ and $C$ from the closure:

$$
\Theta = (1+\lambda)Y_5 - \lambda\left(Y_1^2\cos^2\psi_p + Y_3^2\sin^2\psi_p\right),
\qquad
C = \frac{\mu(T_e\Theta)}{\mu_e\Theta}.
$$

As in the planar branch, only $\mu(T)$ enters, so any viscosity law that is continuous in $T$ can
be used. In the code $Y_k$ is the array element `y[k]`, and $T\geq 1\ \mathrm{K}$,
$\Theta\geq 10^{-10}$ and $C\geq 10^{-10}$ are bounded only so that unphysical trial steps can be
evaluated.

For $\psi_p = 0$ the crossflow drops out of $\Theta$ and $Y_6$, and $Y_0$, $Y_1$, $Y_2$, $Y_5$, $Y_6$
solve the planar equations in the total-enthalpy form; $g$ then solves its own linear equation,
with $g(\eta_{max}) = 1$ (the limit $\psi_p\to 0$).

## Boundary conditions

At the wall $Y_1 = Y_3 = 0$, so that $Y_6 = (C_w/Pr)S'(0)$, and an adiabatic wall is $Y_6 = 0$:

$$
\begin{aligned}
\eta = 0:&\quad Y_0 = 0,\quad Y_1 = 0,\quad Y_3 = 0, \\
&\quad Y_5 = S_w\ \text{(isothermal)}\ \text{or}\ Y_6 = 0\ \text{(adiabatic)}; \\
\eta = \eta_{\max}:&\quad Y_1 = 1,\quad Y_3 = 1,\quad Y_5 = 1,
\end{aligned}
$$

with $S_w = \Theta_w/(1+\lambda)$. Three wall values are unknown:
$\boldsymbol{s} = (Y_2(0),\ Y_4(0),\ Y_6(0))$ for an isothermal wall and
$\boldsymbol{s} = (Y_2(0),\ Y_4(0),\ Y_5(0))$ for an adiabatic wall, where $Y_5(0) = S_{aw}$.

## Reported profiles and wall values

simbl reports $f$, $f'$, $f''$, $\Theta$, $\Theta'$, $g$ and $g'$, formed from the state with $C$
at each point: $f'' = Y_2/C$, $g' = Y_4/C$, $\Theta$ from the closure, and
$\Theta' = (1+\lambda)S' - 2\lambda\left(f'f''\cos^2\psi_p + gg'\sin^2\psi_p\right)$. At the wall
this gives $\Theta_w = (1+\lambda)S_w$ and $\Theta'(0) = (1+\lambda)\,Pr\,Y_6(0)/C_w$. The initial
guesses ($f''(0)$, $g'(0)$, and $\Theta_w$ or $\Theta'(0)$) are converted to $\boldsymbol{s}$ in the
same way.

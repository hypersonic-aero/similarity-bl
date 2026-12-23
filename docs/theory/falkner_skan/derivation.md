# Derivation (Levy-Lees)

This page derives the equations of the `falkner_skan` branch from the compressible
boundary-layer equations. It uses the Levy-Lees transformation [^levy_1954][^lees_1956], which
refers every quantity to the local edge state. No assumption is made about the edge
distribution: $U_e$, $T_e$, $\rho_e$, $\mu_e$ and $M_e$ are functions of $x$. The equations stay
exact until the local-similarity approximation is made, in the last section. The
[overview](index.md) collects the assumptions and the resulting problem.

## Starting equations

The steady, planar [boundary-layer equations](../boundary_layer_equations/2d_equations.md) are used with the energy
equation in its total-enthalpy form. The pressure gradient is replaced by the edge Euler
relation $-dp_e/dx = \rho_e U_e\,dU_e/dx$:

$$
\frac{\partial(\rho u)}{\partial x} + \frac{\partial(\rho v)}{\partial y} = 0,
$$

$$
\rho u\frac{\partial u}{\partial x} + \rho v\frac{\partial u}{\partial y}
= \rho_e U_e\frac{dU_e}{dx} + \frac{\partial}{\partial y}\left(\mu\frac{\partial u}{\partial y}\right),
$$

$$
\rho u\frac{\partial h_0}{\partial x} + \rho v\frac{\partial h_0}{\partial y}
= \frac{\partial}{\partial y}\left(\frac{\mu}{Pr}\frac{\partial h_0}{\partial y}\right)
+ \frac{\partial}{\partial y}\left[\left(1-\frac{1}{Pr}\right)\mu u\frac{\partial u}{\partial y}\right].
$$

At the wall the velocity vanishes and either the wall temperature or a zero heat flux is
given; far from the wall the velocity and the total enthalpy reach their edge values:

$$
\begin{aligned}
y = 0:&\quad u = 0,\quad v = 0,\quad h_0 = h_w\ \text{or}\ \frac{\partial h_0}{\partial y} = 0, \\
y\to\infty:&\quad u \to U_e,\quad h_0 \to h_{0,e}.
\end{aligned}
$$

Here $h_w = c_pT_w$. The outer flow is inviscid and adiabatic, so $h_{0,e}$ is the same at
every station, while $U_e$ and $T_e$ change together along the surface. The pressure does not
vary across the layer, so the perfect-gas law gives

$$
\frac{\rho}{\rho_e} = \frac{T_e}{T},
$$

and $T$ follows from $h_0 = c_pT + u^2/2$; the viscosity follows from a law $\mu(T)$.

## Transformed coordinates

Continuity conserves the mass flux $\rho u$, so the wall distance is weighted with the
density before it is scaled. Accumulating $\rho_e\mu_e U_e$ along the surface gives the
streamwise variable, and scaling the density-weighted wall distance with it gives the
similarity variable:

$$
\boxed{\xi(x) = \int_0^x \rho_e(\tilde{x})\,U_e(\tilde{x})\,\mu_e(\tilde{x})\,d\tilde{x}}
$$

$$
\boxed{\eta(x,y) = \frac{U_e}{\sqrt{2\xi}}\int_0^y \rho(x,\tilde{y})\,d\tilde{y}}
= \frac{\rho_e U_e}{\sqrt{2\xi}}\int_0^y \frac{\rho}{\rho_e}\,d\tilde{y}.
$$

With $\rho_e/\rho = T/T_e$, the inverse gives the physical wall distance once the temperature
profile is known (this is what [`eta2y`](../similarity_to_physical_coordinate_transform/index.md) evaluates):

$$
y = \frac{\sqrt{2\xi}}{\rho_e U_e}\int_0^\eta \frac{\rho_e}{\rho}\,d\tilde{\eta}
= \frac{\sqrt{2\xi}}{\rho_e U_e}\int_0^\eta \frac{T}{T_e}\,d\tilde{\eta}.
$$

$\xi$ depends on $x$ only. The prefactor of $\eta$ does not depend on $y$, so the Leibniz rule
gives $\partial\eta/\partial y$ directly. The streamwise derivative of $\eta$ contains the
density field, which is not known in advance; it is kept as the symbol $\eta_x$ and drops out
of the final equations:

$$
\frac{\partial\eta}{\partial x}
= \frac{d}{dx}\left(\frac{U_e}{\sqrt{2\xi}}\right)\int_0^y \rho\,d\tilde{y}
+ \frac{U_e}{\sqrt{2\xi}}\int_0^y \frac{\partial\rho}{\partial x}\,d\tilde{y}
\equiv \eta_x.
$$

$$
\begin{aligned}
\frac{\partial\xi}{\partial x} &= \rho_e U_e\mu_e, \\
\frac{\partial\xi}{\partial y} &= 0, \\
\frac{\partial\eta}{\partial y} &= \frac{\rho U_e}{\sqrt{2\xi}}, \\
\frac{\partial\eta}{\partial x} &\equiv \eta_x.
\end{aligned}
$$

For any function $F(\xi,\eta)$ the chain rule then reads

$$
\frac{\partial F}{\partial y} = \frac{\rho U_e}{\sqrt{2\xi}}\frac{\partial F}{\partial\eta},
\qquad
\frac{\partial F}{\partial x} = \rho_e U_e\mu_e\frac{\partial F}{\partial\xi} + \eta_x\frac{\partial F}{\partial\eta}.
$$

## Stream function and velocity components

A stream function defined through the mass fluxes satisfies continuity identically:

$$
\rho u = \frac{\partial\psi}{\partial y},\qquad \rho v = -\frac{\partial\psi}{\partial x}.
$$

Start from an amplitude $A(x)$ that is still to be fixed and a profile $f$ that may depend on
$\xi$, so that non-similar flows are included. Primes denote $\partial/\partial\eta$ at fixed
$\xi$:

$$
\psi(x,y) = A(x)\,f(\xi,\eta).
$$

The streamwise mass flux follows from the $y$ chain rule. The density appears on both sides
and cancels; this is the reason for the density weighting in $\eta$:

$$
\rho u = \frac{\partial\psi}{\partial y} = \frac{\rho U_e}{\sqrt{2\xi}}\frac{\partial}{\partial\eta}(Af)
= \frac{\rho U_e A}{\sqrt{2\xi}}f'
\quad\Rightarrow\quad
\frac{u}{U_e} = \frac{A(x)}{\sqrt{2\xi}}f'.
$$

Choosing the amplitude so that $f'$ is the velocity ratio gives

$$
A(x) = \sqrt{2\xi},\quad
\boxed{\psi(x,y) = \sqrt{2\xi}\,f(\xi,\eta)},\quad
\boxed{\frac{u}{U_e} = f'(\xi,\eta)}.
$$

The wall-normal mass flux follows from the $x$ chain rule, with the product rule for
$\partial(\sqrt{2\xi}f)/\partial\xi$:

$$
\begin{aligned}
\rho v &= -\frac{\partial\psi}{\partial x}
= -\rho_e U_e\mu_e\frac{\partial\psi}{\partial\xi} - \eta_x\frac{\partial\psi}{\partial\eta},
\\
\frac{\partial\psi}{\partial\xi} &= \frac{f}{\sqrt{2\xi}} + \sqrt{2\xi}\,\frac{\partial f}{\partial\xi},
\\
\frac{\partial\psi}{\partial\eta} &= \sqrt{2\xi}\,f',
\end{aligned}
$$

$$
\rho v = -\frac{\rho_e U_e\mu_e}{\sqrt{2\xi}}f
- \sqrt{2\xi}\,\rho_e U_e\mu_e\frac{\partial f}{\partial\xi}
- \sqrt{2\xi}\,\eta_x f'.
$$

Only the product $\rho v$ enters the convective terms, so $v$ itself is not needed. The
momentum equation needs the derivatives of $u = U_e f'$, where $U_e$ depends on $\xi$ only and
$(d\xi/dx)(dU_e/d\xi) = dU_e/dx$:

$$
\frac{\partial u}{\partial x}
= \frac{dU_e}{dx}f' + \rho_e U_e^2\mu_e\frac{\partial f'}{\partial\xi} + U_e\eta_x f'',
\qquad
\frac{\partial u}{\partial y} = \frac{\rho U_e^2}{\sqrt{2\xi}}f''.
$$

## Momentum equation

**Convective terms.** Multiplying out with $\rho u = \rho U_e f'$ and the $\rho v$ above:

$$
\rho u\frac{\partial u}{\partial x}
= \rho U_e\frac{dU_e}{dx}(f')^2 + \rho\rho_e U_e^3\mu_e f'\frac{\partial f'}{\partial\xi} + \rho U_e^2\eta_x f'f'',
$$

$$
\rho v\frac{\partial u}{\partial y}
= -\frac{\rho\rho_e U_e^3\mu_e}{2\xi}ff''
- \rho\rho_e U_e^3\mu_e f''\frac{\partial f}{\partial\xi}
- \rho U_e^2\eta_x f'f''.
$$

The two $\eta_x$ terms cancel, and the sum is

$$
\rho u\frac{\partial u}{\partial x} + \rho v\frac{\partial u}{\partial y}
= \rho U_e\frac{dU_e}{dx}(f')^2 - \frac{\rho\rho_e U_e^3\mu_e}{2\xi}ff''
+ \rho\rho_e U_e^3\mu_e\left(f'\frac{\partial f'}{\partial\xi} - f''\frac{\partial f}{\partial\xi}\right).
$$

**Viscous term.** The $y$ chain rule is applied twice; $\rho$ and $\mu$ stay inside the
$\eta$ derivative because they vary across the layer:

$$
\frac{\partial}{\partial y}\left(\mu\frac{\partial u}{\partial y}\right)
= \frac{\rho U_e}{\sqrt{2\xi}}\frac{U_e^2}{\sqrt{2\xi}}\frac{\partial}{\partial\eta}(\rho\mu f'')
= \frac{\rho U_e^3}{2\xi}(\rho\mu f'')'.
$$

Normalising $\rho\mu$ with its edge value defines the Chapman-Rubesin parameter
[^chapman_rubesin_1949], with $\rho/\rho_e = T_e/T$:

$$
\boxed{C = \frac{\rho\mu}{\rho_e\mu_e}} = \frac{T_e}{T}\frac{\mu(T)}{\mu_e},
\qquad
\frac{\partial}{\partial y}\left(\mu\frac{\partial u}{\partial y}\right)
= \frac{\rho\rho_e U_e^3\mu_e}{2\xi}(Cf'')'.
$$

For $\mu \propto T$, $C = 1$; for the Sutherland law $C$ falls below one where the gas is hot.

**Assembly.** The viscous term and the $ff''$ term carry the same factor
$\rho\rho_e U_e^3\mu_e/(2\xi)$ at every station: the $ff''$ term gets $\rho_e U_e\mu_e$ from
$d\xi/dx$, the viscous term gets $\rho_e\mu_e$ from $\rho\mu = \rho_e\mu_e C$. This is what the
integrand of $\xi$ was chosen for. Dividing by that factor and writing the pressure-gradient
coefficient as $\rho_e/\rho$ times the coefficient of $(f')^2$:

$$
\left(Cf''\right)' + ff''
+ \underbrace{\frac{2\xi}{\rho_e U_e^2\mu_e}\frac{dU_e}{dx}}_{\beta(x)}\left[\frac{\rho_e}{\rho} - (f')^2\right]
= 2\xi\left(f'\frac{\partial f'}{\partial\xi} - f''\frac{\partial f}{\partial\xi}\right).
$$

The coefficient is the Hartree parameter of the Levy-Lees transformation. With
$dU_e/d\xi = (dU_e/dx)/(\rho_e U_e\mu_e)$ it takes the same form as in incompressible flow:

$$
\boxed{\beta = \frac{2\xi}{U_e}\frac{dU_e}{d\xi}} = \frac{2\xi}{\rho_e U_e^2\mu_e}\frac{dU_e}{dx},
$$

$$
\boxed{\left(Cf''\right)' + ff'' + \beta\left[\frac{\rho_e}{\rho} - (f')^2\right]
= 2\xi\left(f'\frac{\partial f'}{\partial\xi} - f''\frac{\partial f}{\partial\xi}\right)}.
$$

Two things differ from the incompressible equation: $C$ in the viscous term, and the density
ratio $\rho_e/\rho = T/T_e$ in place of one in the pressure-gradient term. Hot gas near a heated
or adiabatic wall is light and is accelerated more by the same pressure gradient.

!!! note "Power-law edge velocity"
    $\beta$ is defined at each station by the formula above. For $U_e = U_1x^m$ it equals
    $2m/(m+1)$ only when $\rho_e\mu_e$ is constant along the surface. In compressible flow with
    $m \neq 0$ the edge temperature, and with it $\rho_e\mu_e$ and $M_e$, change along the surface.
    simbl takes $\beta$ as an input of the station.

## Energy equation

The total enthalpy is normalised with its constant edge value,

$$
S(\xi,\eta) = \frac{h_0}{h_{0,e}},\qquad h_{0,e} = c_pT_e + \frac{U_e^2}{2},
$$

so every derivative of $h_0$ is $h_{0,e}$ times the derivative of $S$:

$$
\frac{\partial h_0}{\partial x} = h_{0,e}\left(\rho_e U_e\mu_e\frac{\partial S}{\partial\xi} + \eta_x S'\right),
\qquad
\frac{\partial h_0}{\partial y} = h_{0,e}\frac{\rho U_e}{\sqrt{2\xi}}S'.
$$

**Convective terms.** The same steps as for the momentum equation give

$$
\rho u\frac{\partial h_0}{\partial x}
= h_{0,e}\left(\rho\rho_e U_e^2\mu_e f'\frac{\partial S}{\partial\xi} + \rho U_e\eta_x f'S'\right),
$$

$$
\rho v\frac{\partial h_0}{\partial y}
= h_{0,e}\left(-\frac{\rho\rho_e U_e^2\mu_e}{2\xi}fS' - \rho\rho_e U_e^2\mu_e S'\frac{\partial f}{\partial\xi} - \rho U_e\eta_x f'S'\right),
$$

and once more the $\eta_x$ terms cancel:

$$
\rho u\frac{\partial h_0}{\partial x} + \rho v\frac{\partial h_0}{\partial y}
= h_{0,e}\frac{\rho\rho_e U_e^2\mu_e}{2\xi}\left[-fS' + 2\xi\left(f'\frac{\partial S}{\partial\xi} - S'\frac{\partial f}{\partial\xi}\right)\right].
$$

**Conduction term.** With $\rho\mu = \rho_e\mu_e C$:

$$
\frac{\partial}{\partial y}\left(\frac{\mu}{Pr}\frac{\partial h_0}{\partial y}\right)
= h_{0,e}\frac{\rho U_e^2}{2\xi}\left(\frac{\rho\mu}{Pr}S'\right)'
= h_{0,e}\frac{\rho\rho_e U_e^2\mu_e}{2\xi}\left(\frac{C}{Pr}S'\right)'.
$$

**Viscous-work term.** With $\mu u\,\partial u/\partial y = (U_e^3/\sqrt{2\xi})\rho\mu f'f''$, one more
$y$ derivative, and $U_e^4 = h_{0,e}U_e^2\cdot U_e^2/h_{0,e}$ to expose the common factor:

$$
\begin{aligned}
\frac{\partial}{\partial y}\left[\left(1-\frac{1}{Pr}\right)\mu u\frac{\partial u}{\partial y}\right]
&= \frac{\rho\rho_e U_e^4\mu_e}{2\xi}\left[\left(1-\frac{1}{Pr}\right)Cf'f''\right]' \\
&= h_{0,e}\frac{\rho\rho_e U_e^2\mu_e}{2\xi}\frac{U_e^2}{h_{0,e}}\left[\left(1-\frac{1}{Pr}\right)Cf'f''\right]'.
\end{aligned}
$$

**Assembly.** All terms share the factor $h_{0,e}\rho\rho_e U_e^2\mu_e/(2\xi)$. Dividing by it:

$$
\boxed{\left(\frac{C}{Pr}S'\right)' + fS' + \frac{U_e^2}{h_{0,e}}\left[\left(1-\frac{1}{Pr}\right)Cf'f''\right]'
= 2\xi\left(f'\frac{\partial S}{\partial\xi} - S'\frac{\partial f}{\partial\xi}\right)}.
$$

The viscous-work coefficient depends on the local Mach number only, since
$c_pT_e = a_e^2/(\gamma-1)$:

$$
\frac{U_e^2}{h_{0,e}} = \frac{U_e^2}{c_pT_e + U_e^2/2} = \frac{(\gamma-1)M_e^2}{1+\frac{\gamma-1}{2}M_e^2}.
$$

It vanishes for $M_e\to 0$ and tends to 2 for $M_e\to\infty$.

## Closure and boundary conditions

The density ratio and $C$ are expressed through $f'$ and $S$. From $c_pT = h_0 - u^2/2$, divided
by $c_pT_e$:

$$
\begin{gathered}
\boxed{\frac{T}{T_e} = \left(1+\frac{\gamma-1}{2}M_e^2\right)S - \frac{\gamma-1}{2}M_e^2(f')^2},
\\
\frac{\rho_e}{\rho} = \frac{T}{T_e},\quad C = \frac{T_e}{T}\frac{\mu(T)}{\mu_e}.
\end{gathered}
$$

The wall is $\eta = 0$ at every station. No slip gives $f'(\xi,0) = 0$. With $\eta_x = 0$ at the
wall, no penetration requires $f + 2\xi\,\partial f/\partial\xi = 2\sqrt{\xi}\,\partial(\sqrt{\xi}f)/\partial\xi = 0$
at $\eta = 0$, so $f(\xi,0) = c/\sqrt{\xi}$; boundedness at the leading edge gives $c = 0$, and
the wall is the streamline $\psi = 0$. At the wall $u = 0$ and $h_0 = h_w$:

$$
\boxed{
\begin{aligned}
\eta = 0:&\quad f = 0,\quad f' = 0,\quad S = S_w\ \text{or}\ S' = 0; \\
\eta\to\infty:&\quad f'\to 1,\quad S\to 1
\end{aligned}
},
$$

$$
S_w = \frac{h_w}{h_{0,e}} = \frac{c_pT_w}{c_pT_e\left(1+\frac{\gamma-1}{2}M_e^2\right)} = \frac{T_w}{T_{0,e}}.
$$

For $Pr = 1$ and an adiabatic wall, $S\equiv 1$ solves the energy equation and its boundary
conditions, and the closure gives the Crocco-Busemann temperature profile.

## Total-enthalpy form of the problem

With the closure, the pressure-gradient bracket of the momentum equation factors:

$$
\frac{\rho_e}{\rho} - (f')^2
= \left(1+\frac{\gamma-1}{2}M_e^2\right)\left[S - (f')^2\right].
$$

The complete transformed problem, still exact, is

$$
\boxed{
\begin{aligned}
&\left(Cf''\right)' + ff'' + \left(1+\frac{\gamma-1}{2}M_e^2\right)\beta\left[S-(f')^2\right]
= 2\xi\left(f'\frac{\partial f'}{\partial\xi} - f''\frac{\partial f}{\partial\xi}\right),\\
&\left(\frac{C}{Pr}S'\right)' + fS' + \frac{(\gamma-1)M_e^2}{1+\frac{\gamma-1}{2}M_e^2}\left[\left(1-\frac{1}{Pr}\right)Cf'f''\right]'
= 2\xi\left(f'\frac{\partial S}{\partial\xi} - S'\frac{\partial f}{\partial\xi}\right),\\
&\frac{T}{T_e} = \left(1+\frac{\gamma-1}{2}M_e^2\right)S - \frac{\gamma-1}{2}M_e^2(f')^2,
\qquad C = \frac{T_e}{T}\frac{\mu(T)}{\mu_e},\\
&\eta = 0:\quad f = 0,\quad f' = 0,\quad S = \frac{T_w/T_e}{1+\frac{\gamma-1}{2}M_e^2}\ \text{or}\ S' = 0,\\
&\eta\to\infty:\quad f'\to 1,\quad S\to 1.
\end{aligned}
}
$$

The parameters are $\beta$, $M_e$, $T_w/T_e$ (or the adiabatic wall), $Pr$, $\gamma$ and the
viscosity law. The Mach number appears three times: next to $\beta$, in front of the viscous
work, and in the closure for $T/T_e$.

## Temperature form

simbl integrates the static-temperature ratio $\Theta = T/T_e$, for which $\rho_e/\rho = \Theta$
and $C$ follows from $\Theta$ directly. With the compressibility parameter

$$
\Theta = \frac{T}{T_e},\qquad \lambda = \frac{\gamma-1}{2}M_e^2,
$$

the closure links the two energy variables, and its $\eta$ derivative follows because
$\lambda$ depends on $\xi$ only:

$$
(1+\lambda)S = \Theta + \lambda(f')^2,
\qquad
(1+\lambda)S' = \Theta' + 2\lambda f'f''.
$$

The momentum equation in $\Theta$ is the transformed momentum equation with $\rho_e/\rho = \Theta$:

$$
\left(Cf''\right)' + ff'' + \beta\left[\Theta - (f')^2\right]
= 2\xi\left(f'\frac{\partial f'}{\partial\xi} - f''\frac{\partial f}{\partial\xi}\right).
$$

For the energy equation, write the viscous-work coefficient with $\lambda$, multiply by
$1+\lambda$ and replace $S$:

$$
\left(\frac{C}{Pr}S'\right)' + fS' + \frac{2\lambda}{1+\lambda}\left[\left(1-\frac{1}{Pr}\right)Cf'f''\right]'
= 2\xi\left(f'\frac{\partial S}{\partial\xi} - S'\frac{\partial f}{\partial\xi}\right).
$$

On the left-hand side the parts of conduction and viscous work that contain $Pr$ cancel:

$$
\begin{aligned}
&\left(\frac{C}{Pr}\Theta'\right)' + \cancel{2\lambda\left(\frac{C}{Pr}f'f''\right)'} + f\Theta' + 2\lambda ff'f'' \\
&\quad + 2\lambda\left(Cf'f''\right)' - \cancel{2\lambda\left(\frac{C}{Pr}f'f''\right)'},
\end{aligned}
$$

and with $(Cf'f'')' = f'(Cf'')' + C(f'')^2$ it becomes

$$
\left(\frac{C}{Pr}\Theta'\right)' + f\Theta' + 2\lambda f'\left[\left(Cf''\right)' + ff''\right] + 2\lambda C(f'')^2.
$$

On the right-hand side the $\xi$ derivative also acts on $\lambda$, because $M_e$ changes along
the surface. The edge total enthalpy is constant, so $c_p\,dT_e = -U_e\,dU_e$, and
$1+\lambda = h_{0,e}/(c_pT_e)$ gives

$$
2\xi\frac{d\lambda}{d\xi} = -(1+\lambda)\frac{2\xi}{T_e}\frac{dT_e}{d\xi}
= (1+\lambda)\underbrace{\frac{U_e^2}{c_pT_e}}_{2\lambda}\underbrace{\frac{2\xi}{U_e}\frac{dU_e}{d\xi}}_{\beta}
= 2\lambda(1+\lambda)\beta.
$$

Differentiating the closure with respect to $\xi$:

$$
\begin{aligned}
(1+\lambda)\frac{\partial S}{\partial\xi}
&= \frac{\partial\Theta}{\partial\xi} + 2\lambda f'\frac{\partial f'}{\partial\xi}
+ \frac{d\lambda}{d\xi}\left[(f')^2 - S\right],
\\
2\xi\frac{d\lambda}{d\xi}\left[(f')^2 - S\right]
&= 2\lambda\beta\underbrace{(1+\lambda)\left[(f')^2 - S\right]}_{(f')^2-\Theta}.
\end{aligned}
$$

The right-hand side times $1+\lambda$ is therefore

$$
2\xi\left(f'\frac{\partial\Theta}{\partial\xi} - \Theta'\frac{\partial f}{\partial\xi}\right)
+ 2\lambda f'\,2\xi\left(f'\frac{\partial f'}{\partial\xi} - f''\frac{\partial f}{\partial\xi}\right)
+ 2\lambda\beta f'\left[(f')^2 - \Theta\right],
$$

and the momentum equation replaces the middle term:

$$
\begin{aligned}
&2\xi\left(f'\frac{\partial\Theta}{\partial\xi} - \Theta'\frac{\partial f}{\partial\xi}\right)
+ 2\lambda f'\left[\left(Cf''\right)' + ff''\right] \\
&\quad + \cancel{2\lambda\beta f'\left[\Theta - (f')^2\right]}
+ \cancel{2\lambda\beta f'\left[(f')^2 - \Theta\right]}.
\end{aligned}
$$

The term $2\lambda f'[(Cf'')' + ff'']$ is on both sides. With $2\lambda = (\gamma-1)M_e^2$ the exact
energy equation in temperature form is

$$
\left(\frac{C}{Pr}\Theta'\right)' + f\Theta' + (\gamma-1)M_e^2C(f'')^2
= 2\xi\left(f'\frac{\partial\Theta}{\partial\xi} - \Theta'\frac{\partial f}{\partial\xi}\right).
$$

The pressure work does not appear: in the static-temperature equation it cancels against the
change of $T_e$ along the surface, $\rho u\,\Theta\,c_p\,dT_e/dx = u\,dp_e/dx$. At the wall
$f' = 0$, so $\Theta = (1+\lambda)S$ and $\Theta' = (1+\lambda)S'$; at the edge $\Theta\to 1$. The
problem in temperature form is

$$
\boxed{
\begin{aligned}
&\left(Cf''\right)' + ff'' + \beta\left[\Theta-(f')^2\right]
= 2\xi\left(f'\frac{\partial f'}{\partial\xi} - f''\frac{\partial f}{\partial\xi}\right),\\
&\left(\frac{C}{Pr}\Theta'\right)' + f\Theta' + (\gamma-1)M_e^2C(f'')^2
= 2\xi\left(f'\frac{\partial\Theta}{\partial\xi} - \Theta'\frac{\partial f}{\partial\xi}\right),\\
&C = \frac{1}{\Theta}\frac{\mu(T)}{\mu_e},\qquad T = T_e\Theta,\\
&\eta = 0:\quad f = 0,\quad f' = 0,\quad \Theta = \frac{T_w}{T_e}\ \text{or}\ \Theta' = 0,\\
&\eta\to\infty:\quad f'\to 1,\quad \Theta\to 1.
\end{aligned}
}
$$

The total-enthalpy and temperature forms are the same problem as long as the $\xi$ derivatives
are kept. They stop being equivalent once those derivatives are dropped with $\beta\neq 0$.

## Local similarity

At a general station the right-hand sides do not vanish, and $f$ and $S$ depend on $\xi$ as
well as on $\eta$. Exact similarity needs every coefficient to be independent of $\xi$. A
varying $U_e$ changes $T_e$ and $M_e$ along the surface, so a constant $\beta\neq 0$ is not
enough. Two cases are exact: $\beta = 0$ with a uniform edge state (flat plate, and the wedge
or cone with an attached shock), and the stagnation point, where $M_e\to 0$. Everywhere else
simbl uses local similarity [^cohen_reshotko_1956]: each station is solved as if it were
similar, with the local values of the coefficients, by neglecting

$$
\frac{\partial f}{\partial\xi}\approx 0,\qquad \frac{\partial S}{\partial\xi}\approx 0.
$$

The equations at a station are then

$$
\left(Cf''\right)' + ff'' + \beta(\xi)\left[\Theta - (f')^2\right] = 0,
$$

$$
\left(\frac{C}{Pr}S'\right)' + fS' + \frac{U_e^2(\xi)}{h_{0,e}}\left[\left(1-\frac{1}{Pr}\right)Cf'f''\right]' = 0,
$$

where the closure uses $M_e(\xi)$ and the wall condition uses $S_w(\xi)$ of the station. The
solution belongs to a family $f(\eta;\beta,M_e,S_w)$, $S(\eta;\beta,M_e,S_w)$ for given gas
properties; with the Sutherland law, $S_\mu/T_e$ is a further parameter.

### Energy variable

The approximation is made in $S$, not in $\Theta$. The two are not equivalent, because the
closure that links them contains $\lambda$, which changes along the surface. With
$\partial f/\partial\xi = \partial S/\partial\xi = 0$, the $\xi$ derivative of the closure is

$$
\frac{d\lambda}{d\xi}\,S = \frac{\partial\Theta}{\partial\xi} + \frac{d\lambda}{d\xi}(f')^2
\quad\Rightarrow\quad
\frac{\partial\Theta}{\partial\xi} = \frac{d\lambda}{d\xi}\left[S - (f')^2\right],
$$

and with $2\xi\,d\lambda/d\xi = 2\lambda(1+\lambda)\beta$:

$$
2\xi\frac{\partial\Theta}{\partial\xi}
= 2\lambda\beta\underbrace{(1+\lambda)\left[S - (f')^2\right]}_{\Theta - (f')^2}
= 2\lambda\beta\left[\Theta - (f')^2\right].
$$

A locally similar $S$ therefore has $\partial\Theta/\partial\xi\neq 0$ unless $\beta = 0$ or
$M_e\to 0$. In the temperature form this term stays, and the energy equation that simbl solves
is

$$
\boxed{\left(\frac{C}{Pr}\Theta'\right)' + f\Theta' + (\gamma-1)M_e^2C(f'')^2
= (\gamma-1)M_e^2\beta f'\left[\Theta - (f')^2\right]}.
$$

The reason for choosing $S$ is the exact solution for $Pr = 1$ and an adiabatic wall: $S\equiv 1$
for every $\beta$, so $T_{aw} = T_{0,e}$. Setting $\partial\Theta/\partial\xi = 0$ instead
(dropping the right-hand side above) violates this; for $\beta = 0.5$, $M_e = 1$, $Pr = 1$ it
gives an adiabatic-wall temperature above the stagnation temperature.

### Form evaluated by the solver

simbl integrates the momentum equation and the boxed energy equation, with the fluxes $Cf''$ and
$(C/Pr)\Theta'$ as unknowns (see the [reduction of order](reduction_of_order.md)). The boxed
equation is the local-similarity total-enthalpy equation in $\Theta$: multiplied by $1+\lambda$,
with $(1+\lambda)S = \Theta + \lambda(f')^2$, that equation reads

$$
\left(\frac{C}{Pr}\Theta'\right)' + 2\lambda\left(Cf'f''\right)' + f\left(\Theta' + 2\lambda f'f''\right) = 0,
$$

and with $(Cf'f'')' = f'(Cf'')' + C(f'')^2$ and the momentum equation,
$(Cf'')' + ff'' = -\beta[\Theta - (f')^2]$, it is the boxed equation above. The swept branch (see
[Falkner-Skan-Cooke](../falkner_skan_cooke/derivation.md)) integrates the total-enthalpy equation
in $S$ itself; for $\psi_p = 0$ its solution is the solution of these equations.

### Range of validity

The neglected terms carry the upstream history of the profiles. The approximation is good when
$\beta$, $M_e$ and $S_w$ change slowly with $\xi$. In compressible flow $M_e$ and $\beta$ are tied
together: by the relation for $d\lambda/d\xi$ above, $\lambda$ changes by the fraction
$(1+\lambda)\beta$ per unit change of $\ln\xi$. Strongly accelerated flow at high Mach number,
flow approaching separation, and a wall temperature that jumps along the surface call for a
non-similar (marching) solution of the transformed equations [^cebeci_2005].

[^levy_1954]: Levy, S. (1954). Effect of large temperature changes (including viscous heating) upon laminar boundary layers with variable free-stream velocity. *Journal of the Aeronautical Sciences*, 21(7), 459–474. DOI: [10.2514/8.3088](https://doi.org/10.2514/8.3088)
[^lees_1956]: Lees, L. (1956). Laminar heat transfer over blunt-nosed bodies at hypersonic flight speeds. *Jet Propulsion*, 26(4), 259–269. DOI: [10.2514/8.6977](https://doi.org/10.2514/8.6977)
[^chapman_rubesin_1949]: Chapman, D. R. & Rubesin, M. W. (1949). Temperature and velocity profiles in the compressible laminar boundary layer with arbitrary distribution of surface temperature. *Journal of the Aeronautical Sciences*, 16(9), 547–565. DOI: [10.2514/8.11853](https://doi.org/10.2514/8.11853)
[^cohen_reshotko_1956]: Cohen, C. B. & Reshotko, E. (1956). *Similar solutions for the compressible laminar boundary layer with heat transfer and pressure gradient*. NACA Report 1293.
[^cebeci_2005]: Cebeci, T. & Cousteix, J. (2005). *Modeling and Computation of Boundary-Layer Flows*, 2nd ed. Horizons Publishing, Long Beach, and Springer, Berlin. DOI: [10.1007/3-540-27624-6](https://doi.org/10.1007/3-540-27624-6)

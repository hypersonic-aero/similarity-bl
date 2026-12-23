# Derivation (Levy-Lees)

This page derives the equations of the `falkner_skan_cooke` branch from the
[boundary-layer equations of the infinite swept wing](../boundary_layer_equations/quasi_3d_equations.md)
with the Levy-Lees transformation. Continuity and chordwise momentum have the planar form, so the
[planar derivation](../falkner_skan/derivation.md) applies to them unchanged; what has to be added
is the $w$-momentum equation and the contribution of $w$ to the viscous work. The edge state
$U_e(x)$, $T_e(x)$, $\rho_e(x)$, $\mu_e(x)$, $M_e(x)$ and $\psi_p(x)$ may vary along the chord;
$W_e$ and $h_{0,e}$ are constant.

## Transformed coordinates and dependent variables

Two conditions fix the coordinates: $f'$ must be $u/U_e$, and in the chordwise momentum
equation the $ff''$ term and the viscous term must have a common factor at each station. Both involve only continuity and chordwise momentum, which are planar, so the
planar scalings apply, with the chordwise edge velocity $U_e$ (not $Q_e$):

$$
\begin{aligned}
\xi &= \int_0^x \rho_eU_e\mu_e\,d\tilde{x}, \\
\eta &= \frac{U_e}{\sqrt{2\xi}}\int_0^y \rho\,d\tilde{y}, \\
\psi &= \sqrt{2\xi}\,f(\xi,\eta), \\
\beta &= \frac{2\xi}{U_e}\frac{dU_e}{d\xi}.
\end{aligned}
$$

$w$ is divided by $W_e$, so that $g\to 1$ at the edge like $f'$, and $h_0$ by the
constant $h_{0,e}$:

$$
\begin{aligned}
u &= U_ef'(\xi,\eta), \\
w &= W_e\,g(\xi,\eta), \\
h_0 &= h_{0,e}\,S(\xi,\eta).
\end{aligned}
$$

The chain rule, the stream function and the wall-normal mass flux $\rho v$ are those of the
planar derivation.

## Momentum equations

The chordwise momentum equation has the planar terms, so its transformed form is the planar one:

$$
\left(Cf''\right)' + ff'' + \beta\left[\frac{\rho_e}{\rho} - (f')^2\right]
= 2\xi\left(f'\frac{\partial f'}{\partial\xi} - f''\frac{\partial f}{\partial\xi}\right).
$$

The spanwise momentum equation consists of convection and a viscous term:

$$
\underbrace{\rho u\frac{\partial w}{\partial x} + \rho v\frac{\partial w}{\partial y}}_{\text{convection}}
= \underbrace{\frac{\partial}{\partial y}\left(\mu\frac{\partial w}{\partial y}\right)}_{\text{viscous}}.
$$

**Convective terms.** $W_e$ is constant, so the derivatives of $w$ are $W_e$ times those of $g$:

$$
\frac{\partial w}{\partial x} = W_e\left(\rho_eU_e\mu_e\frac{\partial g}{\partial\xi} + \eta_xg'\right),
\qquad
\frac{\partial w}{\partial y} = W_e\frac{\rho U_e}{\sqrt{2\xi}}g'.
$$

$$
\rho u\frac{\partial w}{\partial x}
= W_e\left(\rho\rho_eU_e^2\mu_ef'\frac{\partial g}{\partial\xi} + \rho U_e\eta_xf'g'\right),
$$

$$
\rho v\frac{\partial w}{\partial y}
= W_e\left(-\frac{\rho\rho_eU_e^2\mu_e}{2\xi}fg' - \rho\rho_eU_e^2\mu_eg'\frac{\partial f}{\partial\xi} - \rho U_e\eta_xf'g'\right).
$$

The $\eta_x$ terms cancel:

$$
\rho u\frac{\partial w}{\partial x} + \rho v\frac{\partial w}{\partial y}
= W_e\frac{\rho\rho_eU_e^2\mu_e}{2\xi}\left[-fg' + 2\xi\left(f'\frac{\partial g}{\partial\xi} - g'\frac{\partial f}{\partial\xi}\right)\right].
$$

**Viscous term.** Two applications of the $y$ chain rule and $\rho\mu = \rho_e\mu_eC$ give

$$
\frac{\partial}{\partial y}\left(\mu\frac{\partial w}{\partial y}\right)
= W_e\frac{\rho U_e^2}{2\xi}\left(\rho\mu g'\right)'
= W_e\frac{\rho\rho_eU_e^2\mu_e}{2\xi}\left(Cg'\right)'.
$$

**Assembly.** Dividing by the common factor $W_e\rho\rho_eU_e^2\mu_e/(2\xi)$:

$$
\boxed{\left(Cg'\right)' + fg' = 2\xi\left(f'\frac{\partial g}{\partial\xi} - g'\frac{\partial f}{\partial\xi}\right)}.
$$

The equation is linear in $g$ and has no pressure-gradient term. Compressibility enters
through $C$ and through $f$. For $Pr = 1$ it is the total-enthalpy equation with $S$ replaced by
$g$.

## Energy equation

The [swept total-enthalpy equation](../boundary_layer_equations/quasi_3d_equations.md) has three
groups of terms:

$$
\underbrace{\rho u\frac{\partial h_0}{\partial x} + \rho v\frac{\partial h_0}{\partial y}}_{\text{convection}}
= \underbrace{\frac{\partial}{\partial y}\left(\frac{\mu}{Pr}\frac{\partial h_0}{\partial y}\right)}_{\text{conduction}}
+ \underbrace{\frac{\partial}{\partial y}\left[\left(1-\frac{1}{Pr}\right)\mu\frac{\partial}{\partial y}\left(\frac{u^2+w^2}{2}\right)\right]}_{\text{viscous work}}.
$$

Convection and conduction contain only $\rho u$, $\rho v$ and $h_0$, so they transform as in the
planar case:

$$
\rho u\frac{\partial h_0}{\partial x} + \rho v\frac{\partial h_0}{\partial y}
= h_{0,e}\frac{\rho\rho_eU_e^2\mu_e}{2\xi}\left[-fS' + 2\xi\left(f'\frac{\partial S}{\partial\xi} - S'\frac{\partial f}{\partial\xi}\right)\right],
$$

$$
\frac{\partial}{\partial y}\left(\frac{\mu}{Pr}\frac{\partial h_0}{\partial y}\right)
= h_{0,e}\frac{\rho\rho_eU_e^2\mu_e}{2\xi}\left(\frac{C}{Pr}S'\right)'.
$$

**Viscous-work term.** The two contributions to the kinetic-energy gradient are

$$
u\frac{\partial u}{\partial y} = \frac{\rho U_e}{\sqrt{2\xi}}U_e^2f'f'',
\qquad
w\frac{\partial w}{\partial y} = \frac{\rho U_e}{\sqrt{2\xi}}W_e^2gg',
$$

and with $U_e^2 = Q_e^2\cos^2\psi_p$, $W_e^2 = Q_e^2\sin^2\psi_p$ their sum is

$$
\frac{\partial}{\partial y}\left(\frac{u^2+w^2}{2}\right)
= \frac{\rho U_eQ_e^2}{\sqrt{2\xi}}\left(f'f''\cos^2\psi_p + gg'\sin^2\psi_p\right).
$$

One more $y$ derivative, $\rho\mu = \rho_e\mu_eC$, and the common factor of the other terms give

$$
\begin{aligned}
&\frac{\partial}{\partial y}\left[\left(1-\frac{1}{Pr}\right)\mu\frac{\partial}{\partial y}\left(\frac{u^2+w^2}{2}\right)\right] \\
&\quad = h_{0,e}\frac{\rho\rho_eU_e^2\mu_e}{2\xi}\frac{Q_e^2}{h_{0,e}}
\left[\left(1-\frac{1}{Pr}\right)C\left(f'f''\cos^2\psi_p + gg'\sin^2\psi_p\right)\right]'.
\end{aligned}
$$

**Assembly.** Dividing by $h_{0,e}\rho\rho_eU_e^2\mu_e/(2\xi)$:

$$
\boxed{
\begin{aligned}
&\left(\frac{C}{Pr}S'\right)' + fS'
+ \frac{Q_e^2}{h_{0,e}}\left[\left(1-\frac{1}{Pr}\right)C\left(f'f''\cos^2\psi_p + gg'\sin^2\psi_p\right)\right]' \\
&\quad = 2\xi\left(f'\frac{\partial S}{\partial\xi} - S'\frac{\partial f}{\partial\xi}\right)
\end{aligned}
}.
$$

$\cos^2\psi_p$ and $\sin^2\psi_p$ are the chordwise and spanwise shares of the edge kinetic
energy. The coefficient is the planar function of $M_e$, now with $M_e = Q_e/a_e$:

$$
\frac{Q_e^2}{h_{0,e}} = \frac{Q_e^2}{c_pT_e + Q_e^2/2} = \frac{(\gamma-1)M_e^2}{1+\frac{\gamma-1}{2}M_e^2}.
$$

## Closure and boundary conditions

From $c_pT = h_0 - (u^2+w^2)/2$, divided by $c_pT_e$, with $U_e^2/(2c_pT_e) = \frac{\gamma-1}{2}M_e^2\cos^2\psi_p$
and $W_e^2/(2c_pT_e) = \frac{\gamma-1}{2}M_e^2\sin^2\psi_p$:

$$
\begin{gathered}
\boxed{\frac{T}{T_e} = \left(1+\frac{\gamma-1}{2}M_e^2\right)S
- \frac{\gamma-1}{2}M_e^2\left[(f')^2\cos^2\psi_p + g^2\sin^2\psi_p\right]},
\\
\frac{\rho_e}{\rho} = \frac{T}{T_e},\quad C = \frac{T_e}{T}\frac{\mu(T)}{\mu_e}.
\end{gathered}
$$

The conditions on $f$ are the planar ones. At the wall $w = 0$ gives $g = 0$, and $u = w = 0$
gives $S = S_w = T_w/T_{0,e}$; at the edge $g\to 1$:

$$
\boxed{
\begin{aligned}
\eta = 0:&\quad f = 0,\quad f' = 0,\quad g = 0,\quad S = S_w\ \text{or}\ S' = 0; \\
\eta\to\infty:&\quad f'\to 1,\quad g\to 1,\quad S\to 1
\end{aligned}
}.
$$

## Total-enthalpy form of the problem

With $\rho_e/\rho = T/T_e$, the exact transformed problem is

$$
\boxed{
\begin{aligned}
&\left(Cf''\right)' + ff'' + \beta\left[\frac{T}{T_e} - (f')^2\right]
= 2\xi\left(f'\frac{\partial f'}{\partial\xi} - f''\frac{\partial f}{\partial\xi}\right),\\
&\left(Cg'\right)' + fg' = 2\xi\left(f'\frac{\partial g}{\partial\xi} - g'\frac{\partial f}{\partial\xi}\right),\\
&\left(\frac{C}{Pr}S'\right)' + fS'\\
&\quad + \frac{(\gamma-1)M_e^2}{1+\frac{\gamma-1}{2}M_e^2}\left[\left(1-\frac{1}{Pr}\right)C\left(f'f''\cos^2\psi_p + gg'\sin^2\psi_p\right)\right]'\\
&\quad = 2\xi\left(f'\frac{\partial S}{\partial\xi} - S'\frac{\partial f}{\partial\xi}\right),\\
&\frac{T}{T_e} = \left(1+\frac{\gamma-1}{2}M_e^2\right)S - \frac{\gamma-1}{2}M_e^2\left[(f')^2\cos^2\psi_p + g^2\sin^2\psi_p\right],\\
&C = \frac{T_e}{T}\frac{\mu(T)}{\mu_e},\\
&\eta = 0:\quad f = 0,\quad f' = 0,\quad g = 0,\quad S = \frac{T_w/T_e}{1+\frac{\gamma-1}{2}M_e^2}\ \text{or}\ S' = 0,\\
&\eta\to\infty:\quad f'\to 1,\quad g\to 1,\quad S\to 1.
\end{aligned}
}
$$

This is the compressible Falkner-Skan-Cooke problem [^liu_2021]. Compared with the
[planar problem](../falkner_skan/derivation.md), which it reduces to for $\psi_p = 0$, it has the
one additional parameter $\psi_p$. Unlike the planar case, the pressure-gradient bracket does not
factor; with $\cos^2\psi_p = 1 - \sin^2\psi_p$ in the closure,

$$
\frac{T}{T_e} - (f')^2
= \left(1+\frac{\gamma-1}{2}M_e^2\right)\left[S - (f')^2\right]
+ \frac{\gamma-1}{2}M_e^2\sin^2\psi_p\left[(f')^2 - g^2\right],
$$

which shows how $g$ enters the chordwise momentum equation when $\beta\neq 0$.

## Temperature form

The energy equation in $\Theta = T/T_e$ follows directly from the static-enthalpy equation of the
[swept wing](../boundary_layer_equations/quasi_3d_equations.md) with $h = c_pT_e\Theta$. $T_e$
depends on $x$, so the product rule gives an extra convective term:

$$
\rho u\frac{\partial h}{\partial x} + \rho v\frac{\partial h}{\partial y}
= c_pT_e\left(\rho u\frac{\partial\Theta}{\partial x} + \rho v\frac{\partial\Theta}{\partial y}\right)
+ \rho u\,\Theta\,c_p\frac{dT_e}{dx}.
$$

With $\rho\Theta = \rho_e$, $c_p\,dT_e/dx = -U_e\,dU_e/dx$ and the edge Euler relation, the extra
term is exactly the pressure work, and the two cancel:

$$
\underbrace{\rho\Theta}_{\rho_e}u\underbrace{c_p\frac{dT_e}{dx}}_{-U_e\,dU_e/dx}
= u\underbrace{\left(-\rho_eU_e\frac{dU_e}{dx}\right)}_{dp_e/dx} = u\frac{dp_e}{dx},
$$

$$
c_pT_e\left(\rho u\frac{\partial\Theta}{\partial x} + \rho v\frac{\partial\Theta}{\partial y}\right)
= \frac{\partial}{\partial y}\left(k\frac{\partial T}{\partial y}\right)
+ \mu\left(\frac{\partial u}{\partial y}\right)^2 + \mu\left(\frac{\partial w}{\partial y}\right)^2.
$$

The left-hand side transforms like the spanwise convection (with $c_pT_e$ in place of $W_e$ and
$\Theta$ in place of $g$), and conduction like the spanwise viscous term, with $k = \mu c_p/Pr$:

$$
c_pT_e\left(\rho u\frac{\partial\Theta}{\partial x} + \rho v\frac{\partial\Theta}{\partial y}\right)
= c_pT_e\frac{\rho\rho_eU_e^2\mu_e}{2\xi}\left[-f\Theta' + 2\xi\left(f'\frac{\partial\Theta}{\partial\xi} - \Theta'\frac{\partial f}{\partial\xi}\right)\right],
$$

$$
\frac{\partial}{\partial y}\left(k\frac{\partial T}{\partial y}\right)
= c_pT_e\frac{\rho\rho_eU_e^2\mu_e}{2\xi}\left(\frac{C}{Pr}\Theta'\right)'.
$$

The two dissipation terms are

$$
\begin{aligned}
\mu\left(\frac{\partial u}{\partial y}\right)^2
&= \mu\frac{\rho^2U_e^4}{2\xi}(f'')^2
= c_pT_e\frac{\rho\rho_eU_e^2\mu_e}{2\xi}\underbrace{\frac{U_e^2}{c_pT_e}}_{(\gamma-1)M_e^2\cos^2\psi_p}C(f'')^2,\\
\mu\left(\frac{\partial w}{\partial y}\right)^2
&= \mu\frac{\rho^2U_e^2W_e^2}{2\xi}(g')^2
= c_pT_e\frac{\rho\rho_eU_e^2\mu_e}{2\xi}\underbrace{\frac{W_e^2}{c_pT_e}}_{(\gamma-1)M_e^2\sin^2\psi_p}C(g')^2.
\end{aligned}
$$

Dividing by $c_pT_e\rho\rho_eU_e^2\mu_e/(2\xi)$ gives the exact temperature form:

$$
\boxed{
\begin{aligned}
&\left(\frac{C}{Pr}\Theta'\right)' + f\Theta' + (\gamma-1)M_e^2C\left[(f'')^2\cos^2\psi_p + (g')^2\sin^2\psi_p\right] \\
&\quad = 2\xi\left(f'\frac{\partial\Theta}{\partial\xi} - \Theta'\frac{\partial f}{\partial\xi}\right)
\end{aligned}
}.
$$

For $\psi_p = 0$ it is the planar equation.

## Local similarity

At a general station neither $\beta$ nor $\cos\psi_p$ vanishes, and the coefficients change along
the chord: with $\lambda = \frac{\gamma-1}{2}M_e^2$ and $1+\lambda = T_{0,e}/T_e$,

$$
2\xi\frac{d\lambda}{d\xi}
= (1+\lambda)\underbrace{\frac{U_e^2}{c_pT_e}}_{2\lambda\cos^2\psi_p}\underbrace{\frac{2\xi}{U_e}\frac{dU_e}{d\xi}}_{\beta}
= 2\lambda(1+\lambda)\beta\cos^2\psi_p,
$$

$$
2\xi\frac{d}{d\xi}\left(\cos^2\psi_p\right) = 2\beta\cos^2\psi_p\sin^2\psi_p.
$$

Both rates vanish only for $\beta = 0$ (swept flat plate) or $\cos\psi_p = 0$ (attachment line),
which are the exactly similar cases. Elsewhere simbl uses local similarity:

$$
\frac{\partial f}{\partial\xi}\approx 0,\quad \frac{\partial g}{\partial\xi}\approx 0,\quad \frac{\partial S}{\partial\xi}\approx 0,
$$

and the problem reduces to ordinary differential equations with the local $\beta$, $M_e$, $\psi_p$
and $\Theta_w$:

$$
\left(Cf''\right)' + ff'' + \beta\left[\Theta - (f')^2\right] = 0,
$$

$$
\left(Cg'\right)' + fg' = 0,
$$

$$
\left(\frac{C}{Pr}S'\right)' + fS'
+ \frac{2\lambda}{1+\lambda}\left[\left(1-\frac{1}{Pr}\right)C\left(f'f''\cos^2\psi_p + gg'\sin^2\psi_p\right)\right]' = 0.
$$

### Energy variable

As in the [planar case](../falkner_skan/derivation.md#energy-variable), the approximation is made in
$S$; in $\Theta$ it would not be equivalent. The closure links the two variables,

$$
(1+\lambda)S = \Theta + \lambda\cos^2\psi_p(f')^2 + \lambda\sin^2\psi_p\,g^2,
$$

and its coefficients change along the chord. $\lambda\sin^2\psi_p = W_e^2/(2c_pT_e)$ varies only
through $T_e$:

$$
\begin{aligned}
2\xi\frac{d}{d\xi}\left(\lambda\sin^2\psi_p\right)
&= -\lambda\sin^2\psi_p\frac{2\xi}{T_e}\frac{dT_e}{d\xi} \\
&= \lambda\sin^2\psi_p\underbrace{\frac{U_e^2}{c_pT_e}}_{2\lambda\cos^2\psi_p}\beta \\
&= 2\lambda\beta\cos^2\psi_p\left(\lambda\sin^2\psi_p\right),
\end{aligned}
$$

and $\lambda\cos^2\psi_p = \lambda - \lambda\sin^2\psi_p$ gives

$$
\begin{aligned}
2\xi\frac{d}{d\xi}\left(\lambda\cos^2\psi_p\right)
&= 2\lambda\beta\cos^2\psi_p\left(1 + \lambda - \lambda\sin^2\psi_p\right) \\
&= 2\lambda\beta\cos^2\psi_p\left(1 + \lambda\cos^2\psi_p\right).
\end{aligned}
$$

Differentiating the closure with $\partial f/\partial\xi = \partial g/\partial\xi = \partial S/\partial\xi = 0$
and multiplying by $2\xi$:

$$
2\xi\frac{\partial\Theta}{\partial\xi}
= 2\lambda\beta\cos^2\psi_p\Bigl[\underbrace{(1+\lambda)S - \lambda\cos^2\psi_p(f')^2 - \lambda\sin^2\psi_p\,g^2}_{\Theta} - (f')^2\Bigr],
$$

$$
2\xi\frac{\partial\Theta}{\partial\xi} = 2\lambda\beta\cos^2\psi_p\left[\Theta - (f')^2\right].
$$

It vanishes only for $M_e\to 0$, $\beta = 0$ or $\cos\psi_p = 0$. Keeping it in the temperature form
(with $\partial f/\partial\xi = 0$) gives the energy equation of a locally similar $S$ in $\Theta$:

$$
\boxed{
\begin{aligned}
&\left(\frac{C}{Pr}\Theta'\right)' + f\Theta' + (\gamma-1)M_e^2C\left[(f'')^2\cos^2\psi_p + (g')^2\sin^2\psi_p\right] \\
&\quad = (\gamma-1)M_e^2\beta\cos^2\psi_p\,f'\left[\Theta - (f')^2\right]
\end{aligned}
}.
$$

Setting $\partial\Theta/\partial\xi = 0$ instead would drop the right-hand side. For $\beta>0$ that
overpredicts the temperature: for $Pr = 1$ and an adiabatic wall the exact result is
$T_{aw} = T_{0,e}$, which the $S$ form reproduces and the $\Theta$ form does not.

### Form evaluated by the solver

The solver integrates the local-similarity total-enthalpy equation in $S$, as written at the start
of this section, with the fluxes $Cf''$, $Cg'$ and the energy flux as unknowns (see the
[reduction of order](reduction_of_order.md)); $\Theta$ follows from the closure. The boxed
temperature form is the same equation: multiplied by $1+\lambda$, with
$(1+\lambda)S' = \Theta' + 2\lambda\cos^2\psi_p f'f'' + 2\lambda\sin^2\psi_p gg'$, the parts of conduction
and viscous work that contain $Pr$ cancel,

$$
\begin{aligned}
&\left(\frac{C}{Pr}\Theta'\right)'
+ 2\left[C\left(\lambda\cos^2\psi_p f'f'' + \lambda\sin^2\psi_p\,gg'\right)\right]' \\
&\quad + f\left[\Theta' + 2\left(\lambda\cos^2\psi_p f'f'' + \lambda\sin^2\psi_p\,gg'\right)\right] = 0,
\end{aligned}
$$

and with $(Cf'f'')' = f'(Cf'')' + C(f'')^2$, $(Cgg')' = g(Cg')' + C(g')^2$ and the two momentum
equations, $(Cf'')' + ff'' = -\beta[\Theta - (f')^2]$ and $(Cg')' + fg' = 0$, it is the boxed
equation above. For $\psi_p = 0$ and $g = 0$ it is the energy equation of the
[`falkner_skan` branch](../falkner_skan/derivation.md#form-evaluated-by-the-solver), which
integrates it in $\Theta$.

### Range of validity

$\lambda$ changes by the fraction

$$
\frac{1}{\lambda}\frac{d\lambda}{d(\ln\xi)} = (1+\lambda)\beta\cos^2\psi_p
$$

per unit change of $\ln\xi$. Local similarity needs this rate to be small compared with one.
Sweep lowers it by $\cos^2\psi_p$; at high Mach number with finite $\beta$ it is not small, and a
locally similar solution indicates trends only.

[^liu_2021]: Liu, Z. (2021). Compressible Falkner–Skan–Cooke boundary layer on a flat plate. *Physics of Fluids*, 33(12), 126109. DOI: [10.1063/5.0075233](https://doi.org/10.1063/5.0075233)

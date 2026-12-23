# Mangler Transformation

The Mangler transformation [^mangler_1948] relates the boundary layer on a body of
revolution (a cone, an ogive, a blunt nose) to a planar boundary layer. This page
writes it in the Levy–Lees form [^levy_1954], in which the body radius is built
into the Levy–Lees coordinates, as done by Lees [^lees_1956]. The main result is that the transformed
[axisymmetric boundary-layer equations](axisymmetric_equations.md) are exactly the
planar Levy–Lees equations; the body shape enters only through the definitions of
the transformed coordinates and through the conversion back to physical variables.

!!! note
    simbl applies the Mangler transformation only to the sharp cone of the example at the end of
    this page: `eta2y` and `wall_quantities` take `body="cone"`. The baseflow mapping does not
    apply it (`geometry_transform='mangler'` raises `NotImplementedError`).

!!! warning
    The derivation assumes an axisymmetric body aligned with the oncoming stream and
    no swirl; under these conditions it maps the flow onto the planar
    (two-dimensional) equations. A body at incidence or a swirling flow has a
    crossflow and is outside its scope.

The starting point is the axisymmetric system with the index $j$ ($0$ planar,
$1$ axisymmetric) and the body radius $r_w(x)$, see
[axisymmetric boundary-layer equations](axisymmetric_equations.md). Only its
continuity equation differs from the [planar equations](2d_equations.md). The
planar derivation, which the steps below follow, is given in
[Falkner–Skan derivation](../falkner_skan/derivation.md).

## Transformed Coordinates and Stream Function

As in the planar case, the transformation has three parts: $\xi(x)$ along the wall,
$\eta$ built from the density-weighted distance from the wall, and a stream function.
Where $r_w$ belongs in these is what has to be found, so the two scalings are kept
as unknown functions of $x$ for now:

$$
\xi
=
\xi(x),
\qquad
\eta
=
G(x)\int_0^y\rho\,d\tilde{y}
$$

$G(x)$ scales the wall-normal coordinate and $d\xi/dx$ the streamwise one. They are
fixed by the two conditions of the planar case: $f'$ must equal $u/U_e$, which
gives $G$; and the viscous term and the $ff''$ term of the momentum equation must
carry the same factor at every station, which gives $d\xi/dx$. (In planar flow the
answers are $G=U_e/\sqrt{2\xi}$ and $d\xi/dx=\rho_eU_e\mu_e$.)

The coordinate derivatives are

$$
\begin{aligned}
\frac{\partial\xi}{\partial x}&=\frac{d\xi}{dx},
\\
\frac{\partial\xi}{\partial y}&=0,
\\
\frac{\partial\eta}{\partial y}&=\rho G,
\\
\frac{\partial\eta}{\partial x}&\equiv\eta_x
\end{aligned}
$$

so that, for any $F(\xi,\eta)$,

$$
\begin{aligned}
\frac{\partial F}{\partial y}
&=
\rho G\,
\frac{\partial F}{\partial\eta},
\\
\frac{\partial F}{\partial x}
&=
\frac{d\xi}{dx}\frac{\partial F}{\partial\xi}
+\eta_x\frac{\partial F}{\partial\eta}.
\end{aligned}
$$

The continuity equation contains the mass fluxes multiplied by $r_w^{\,j}$, and the
stream function is defined through these products:

$$
\rho ur_w^{\,j}
=
\frac{\partial\psi}{\partial y},
\qquad
\rho vr_w^{\,j}
=
-\frac{\partial\psi}{\partial x}
$$

Continuity then holds identically,

$$
\frac{\partial}{\partial x}\left(\frac{\partial\psi}{\partial y}\right)
+\frac{\partial}{\partial y}\left(-\frac{\partial\psi}{\partial x}\right)
=
\frac{\partial^2\psi}{\partial x\partial y}
-\frac{\partial^2\psi}{\partial y\partial x}
=
0
$$

For $j=1$, the difference of $\psi$ between two streamlines is the mass flow between
them per radian around the axis. The stream function takes the planar form

$$
\psi
=
\sqrt{2\xi}\,f(\xi,\eta)
$$

and the streamwise mass flux follows from the $y$ chain rule:

$$
\rho ur_w^{\,j}
=
\frac{\partial\psi}{\partial y}
=
\rho G\,
\frac{\partial}{\partial\eta}\left(\sqrt{2\xi}\,f\right)
=
\rho G\sqrt{2\xi}\,f'
$$

Dividing by $\rho U_er_w^{\,j}$,

$$
\frac{u}{U_e}
=
\underbrace{
\frac{G\sqrt{2\xi}}{U_er_w^{\,j}}
}_{\text{must be one}}
f'
$$

The condition $u/U_e=f'$ fixes the wall-normal scaling:

$$
\boxed{
G
=
\frac{U_er_w^{\,j}}{\sqrt{2\xi}}
}
$$

The factor $r_w^{\,j}$ comes from continuity: the fluid flows through a ring whose
circumference is proportional to $r_w$, and $r_w\,y$ plays the role of the planar
$y$. The $y$ chain rule becomes

$$
\frac{\partial F}{\partial y}
=
\frac{\rho U_er_w^{\,j}}{\sqrt{2\xi}}
\frac{\partial F}{\partial\eta}
$$

## Transformed Momentum Equation

The steps are those of the planar transformation; only the places where $r_w^{\,j}$
appears are shown. Applied to $u=U_ef'$, the $y$ chain rule gives

$$
\frac{\partial u}{\partial y}
=
\frac{\rho U_er_w^{\,j}}{\sqrt{2\xi}}
\frac{\partial}{\partial\eta}\left(U_ef'\right)
=
r_w^{\,j}\,\frac{\rho U_e^2}{\sqrt{2\xi}}f''
$$

**Convective terms.** From the stream function, $\rho v=-r_w^{-j}\,\partial\psi/\partial x$.
In $\rho v\,\partial u/\partial y$ the factor $r_w^{-j}$ of $\rho v$ cancels the
factor $r_w^{\,j}$ of $\partial u/\partial y$, and the $\eta_x$ terms cancel as in the
planar case. The convective terms are therefore unchanged:

$$
\rho u\frac{\partial u}{\partial x}
+\rho v\frac{\partial u}{\partial y}
=
\rho U_e\frac{dU_e}{dx}(f')^2
+\frac{\rho U_e^2}{2\xi}\frac{d\xi}{dx}
\left[
    -ff''
    +2\xi\left(
        f'\frac{\partial f'}{\partial\xi}
        -f''\frac{\partial f}{\partial\xi}
    \right)
\right]
$$

**Viscous term.** It contains two $y$ derivatives, each of which brings one factor
$r_w^{\,j}$:

$$
\frac{\partial}{\partial y}
\left(\mu\frac{\partial u}{\partial y}\right)
=
\underbrace{
\frac{\rho U_er_w^{\,j}}{\sqrt{2\xi}}
}_{\partial\eta/\partial y}
\frac{\partial}{\partial\eta}
\left(
    \mu\,r_w^{\,j}\,\frac{\rho U_e^2}{\sqrt{2\xi}}f''
\right)
=
r_w^{\,2j}\,\frac{\rho U_e^3}{2\xi}
\left(\rho\mu f''\right)'
$$

With the Chapman–Rubesin parameter, $\rho\mu=\rho_e\mu_eC$ [^chapman_1949],

$$
\frac{\partial}{\partial y}
\left(\mu\frac{\partial u}{\partial y}\right)
=
r_w^{\,2j}\,\frac{\rho\rho_eU_e^3\mu_e}{2\xi}
\left(Cf''\right)'
$$

**Streamwise scaling.** The factor of $ff''$ in the convective terms and the factor
of $(Cf'')'$ in the viscous term must agree at every station:

$$
\frac{\rho U_e^2}{2\xi}\frac{d\xi}{dx}
=
r_w^{\,2j}\,\frac{\rho\rho_eU_e^3\mu_e}{2\xi}
$$

which gives

$$
\boxed{
\frac{d\xi}{dx}
=
\rho_eU_e\mu_er_w^{\,2j}
}
$$

The factor $r_w^{\,2j}$ arises in the viscous term ($r_w^{\,j}$ per $y$ derivative)
and is absorbed into $\xi$. Any other choice of $\xi(x)$ would leave a factor that
varies along the body between the two terms, and the equation would not be the
planar one.

Integrating from the nose and inserting $G$, the transformed variables are

$$
\boxed{
\begin{aligned}
\xi
&=
\int_0^x\rho_eU_e\mu_er_w^{\,2j}\,d\tilde{x},
\\
\eta
&=
\frac{U_er_w^{\,j}}{\sqrt{2\xi}}\int_0^y\rho\,d\tilde{y},
\\
\psi
&=
\sqrt{2\xi}\,f(\xi,\eta)
\end{aligned}
}
$$

For $j=0$ they reduce to the planar Levy–Lees variables. With this $\xi$, all
terms of the momentum equation share the planar factor, and $\beta$ is defined
through $\xi$ exactly as before,

$$
\beta
=
\frac{2\xi}{U_e}\frac{dU_e}{d\xi}
$$

The transformed momentum equation is the planar one:

$$
\left(Cf''\right)'
+
ff''
+
\beta\left[\frac{\rho_e}{\rho}-(f')^2\right]
=
2\xi
\left(
    f'\frac{\partial f'}{\partial\xi}
    -
    f''\frac{\partial f}{\partial\xi}
\right)
$$

## Transformed Energy Equation

The energy equation behaves the same way. In convection, $r_w^{-j}$ from $\rho v$
and $r_w^{\,j}$ from $\partial h_0/\partial y$ cancel. Conduction and viscous work each involve a second
$y$ derivative and therefore $r_w^{\,2j}$, like the viscous term of the momentum
equation. With the same $d\xi/dx$, all terms share the factor $r_w^{\,2j}$, and with
$S=h_0/h_{0,e}$ the transformed energy equation is the planar one:

$$
\left(\frac{C}{Pr}S'\right)'
+
fS'
+
\frac{U_e^2}{h_{0,e}}
\left[
    \left(1-\frac{1}{Pr}\right)Cf'f''
\right]'
=
2\xi
\left(
    f'\frac{\partial S}{\partial\xi}
    -
    S'\frac{\partial f}{\partial\xi}
\right)
$$

The closure ($T/T_e$ from $S$ and $f'$, $\rho_e/\rho=T/T_e$, $C$ from the viscosity
law) is that of the planar problem as well.

## Boundary Conditions

The boundary conditions do not change. At the wall $f'=0$ and $\eta_x=0$; $\rho v$ at the
wall is a multiple of $f+2\xi\,\partial f/\partial\xi$, exactly as for the planar
layer, and no penetration with a regular solution at the nose gives
$f(\xi,0)=0$. The transformed conditions are

$$
\begin{aligned}
    \eta=0:
    &\quad
    f=0,
    \quad
    f'=0,
    \quad
    S=S_w
    \ \text{or}\
    S'=0,
    \\
    \eta\rightarrow\infty:
    &\quad
    f'\rightarrow1,
    \quad
    S\rightarrow1,
\end{aligned}
$$

with $S_w=h_w/h_{0,e}=T_w/T_{0,e}$. The complete transformed problem is the same for
planar and axisymmetric flow: if $\beta$, $M_e$, $T_e$ and the wall condition depend on
$\xi$ in the same way, the axisymmetric and the planar layer have identical $f$
and $S$.

## Wall Quantities and Physical Coordinate

$r_w$ comes back in the physical quantities, since $\partial\eta/\partial y$
carries $r_w^{\,j}$. With $\partial u/\partial y$ evaluated at $y=0$, the shear
stress on the wall is

$$
\tau_w
=
\mu_w\left.\frac{\partial u}{\partial y}\right|_w
=
\mu_w\,r_w^{\,j}\,\frac{\rho_wU_e^2}{\sqrt{2\xi}}f''(0)
=
\underbrace{\rho_w\mu_w}_{C_w\rho_e\mu_e}
\frac{U_e^2r_w^{\,j}}{\sqrt{2\xi}}f''(0)
$$

The wall heat flux follows from Fourier's law; at the wall $u=0$, so the
temperature gradient is $T_{0,e}S'(0)$ times $\partial\eta/\partial y$:

$$
q_w
=
-k_w\left.\frac{\partial T}{\partial y}\right|_w
=
-\frac{\mu_wc_p}{Pr}\,
\frac{\rho_wU_er_w^{\,j}}{\sqrt{2\xi}}\,T_{0,e}\,S'(0)
=
-\frac{1}{Pr}
\underbrace{\rho_w\mu_w}_{C_w\rho_e\mu_e}
\,
\underbrace{c_pT_{0,e}}_{h_{0,e}}
\frac{U_er_w^{\,j}}{\sqrt{2\xi}}\,S'(0)
$$

Inverting the definition of $\eta$ with $\rho_e/\rho=\Theta=T/T_e$ gives the physical
wall-normal coordinate (the planar inversion is described in
[Levy–Lees coordinate transform](../similarity_to_physical_coordinate_transform/levy_lees.md)).
Together:

$$
\boxed{
\begin{aligned}
    \tau_w
    &=
    C_w\rho_e\mu_e\frac{U_e^2r_w^{\,j}}{\sqrt{2\xi}}f''(0),
    \\
    q_w
    &=
    -\frac{C_w}{Pr}\,h_{0,e}\,\rho_e\mu_e
    \frac{U_er_w^{\,j}}{\sqrt{2\xi}}\,S'(0),
    \\
    y
    &=
    \frac{\sqrt{2\xi}}{\rho_eU_er_w^{\,j}}
    \int_0^\eta\Theta\,d\tilde{\eta}.
\end{aligned}
}
$$

Compared with planar flow, $1/\sqrt{2\xi}$ is replaced by $r_w^{\,j}/\sqrt{2\xi}$,
and $\xi$ itself contains $r_w^{\,2j}$. $c_f$ and $St$ pick up the same factor:

$$
c_f
=
\frac{2C_w\mu_er_w^{\,j}}{\sqrt{2\xi}}f''(0),
\qquad
St
=
\frac{C_w}{Pr}
\frac{\mu_er_w^{\,j}}{\sqrt{2\xi}}
\frac{S'(0)}{S_{aw}-S_w}
$$

## Example: Sharp Cone

On a sharp cone of half-angle $\theta_c$ at zero incidence in supersonic flow the
edge state is constant along the surface, so $\beta=0$ and the transformed problem
is the flat-plate problem. With $r_w=x\sin\theta_c$ ($x$ measured from the apex),

$$
\xi
=
\int_0^x\rho_eU_e\mu_e\left(\tilde{x}\sin\theta_c\right)^2d\tilde{x}
=
\rho_e\mu_eU_e\sin^2\theta_c
\underbrace{
\int_0^x\tilde{x}^2\,d\tilde{x}
}_{x^3/3}
=
\frac{\rho_e\mu_eU_e\sin^2\theta_c\,x^3}{3}
$$

The factor $r_w/\sqrt{2\xi}$ is then $\sqrt{3}$ times the flat-plate factor
$1/\sqrt{2\rho_e\mu_eU_ex}$, independent of $\theta_c$. At the same $x$, edge state
and wall condition,

$$
\boxed{
\frac{c_{f,\mathrm{cone}}}{c_{f,\mathrm{plate}}}
=
\frac{St_{\mathrm{cone}}}{St_{\mathrm{plate}}}
=
\sqrt{3},
\qquad
\frac{\delta_{\mathrm{cone}}}{\delta_{\mathrm{plate}}}
=
\frac{1}{\sqrt{3}}
}
$$

Equivalently, the cone layer at $x$ equals the flat-plate layer at $x/3$. The cone
and a wedge of the same half-angle in the same free stream have different edge
states, which must be taken from the respective inviscid solutions, and near the
apex the thin-layer condition $\delta\ll r_w$ fails.

[^mangler_1948]: Mangler, W. (1948). Zusammenhang zwischen ebenen und rotationssymmetrischen Grenzschichten in kompressiblen Flüssigkeiten. *Zeitschrift für Angewandte Mathematik und Mechanik*, 28(4), 97–103. <https://doi.org/10.1002/zamm.19480280401>
[^levy_1954]: Levy, S. (1954). Effect of large temperature changes (including viscous heating) upon laminar boundary layers with variable free-stream velocity. *Journal of the Aeronautical Sciences*, 21(7), 459–474.
[^lees_1956]: Lees, L. (1956). Laminar heat transfer over blunt-nosed bodies at hypersonic flight speeds. *Jet Propulsion*, 26(4), 259–269.
[^chapman_1949]: Chapman, D. R. & Rubesin, M. W. (1949). Temperature and velocity profiles in the compressible laminar boundary layer with arbitrary distribution of surface temperature. *Journal of the Aeronautical Sciences*, 16(9), 547–565.

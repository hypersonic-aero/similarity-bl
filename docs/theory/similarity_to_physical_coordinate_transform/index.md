# Similarity to Physical Coordinate Transform

The solver returns profiles as functions of the similarity variable $\eta$. Comparing them with
CFD or experiment needs the physical wall distance $y$. Both equation families use the
Levy-Lees variables, so the inverse of the Levy-Lees transformation maps $\eta$ to $y$ for both:
`simbl.transform.eta2y` and the CLI command `simbl eta2y` evaluate it.

!!! note "Other transformations"
    The Illingworth-Stewartson transformation leads to the same similarity variable, so it
    would give the same map from $\eta$ to $y$; simbl does not use it.

## Inverse map

The Levy-Lees similarity variable weights the wall distance with the density,

$$
\eta = \frac{\rho_eU_e}{\sqrt{2\xi}}\int_0^y\frac{\rho}{\rho_e}\,d\tilde{y},
\qquad
\xi = \int_0^x\rho_eU_e\mu_e\,d\tilde{x}.
$$

At constant pressure $\rho_e/\rho = T/T_e = \Theta$, and inverting the integral gives $y$ from the
temperature profile:

$$
y = \frac{\sqrt{2\xi}}{\rho_eU_e}\int_0^\eta\frac{\rho_e}{\rho}\,d\tilde{\eta}
= \frac{\sqrt{2\xi}}{\rho_eU_e}\int_0^\eta\frac{T}{T_e}\,d\tilde{\eta}.
$$

The hot gas near a heated or adiabatic wall stretches the profile in $y$. The length scale
$\sqrt{2\xi}/(\rho_eU_e)$ needs $\xi$, an integral over the edge state upstream of the station. The
[Levy-Lees page](levy_lees.md) gives the forms of $\xi$ that `eta2y` uses and when they are exact.
In the swept branch the scale uses the chordwise edge velocity $U_e$, not $Q_e$.

The integral thicknesses follow from the same scale. With $\rho u/(\rho_eU_e) = f'/\Theta$,

$$
\theta = \frac{\sqrt{2\xi}}{\rho_eU_e}\int_0^\infty f'(1-f')\,d\eta,
\qquad
\delta^* = \frac{\sqrt{2\xi}}{\rho_eU_e}\int_0^\infty\left(\Theta - f'\right)d\eta.
$$

The solution objects return the integrals in $\eta$ (`momentum_thickness()`, `displacement_thickness()`); the
momentum-thickness integrand does not contain $\Theta$, while the displacement thickness grows
with the density defect $\Theta - 1$.

| Page | Contents |
|---|---|
| [Levy-Lees](levy_lees.md) | Inverse map for a flat plate and a power-law edge; what `eta2y` computes |

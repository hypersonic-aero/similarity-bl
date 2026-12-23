# Local Similarity Along A Body

On a real body (a blunt nose, an ogive, a ramp) the inviscid edge velocity is not a power law
of $x$. Local similarity treats each station along the body as its own similarity problem,
with the local edge Mach number $M_e$, edge temperature $T_e$, Hartree parameter $\beta$
and, on a swept wing, edge-streamline angle $\psi_p$. This page derives how simbl forms the
local $\beta$ from an edge distribution, how it starts at the first station, and what the
approximation assumes. $\xi$ comes from the quadrature on the
[Levy-Lees](similarity_to_physical_coordinate_transform/levy_lees.md#xi-by-quadrature) page; the
file format and the commands are on the
[Edge Distribution (Local Similarity)](../user_guide/configuration/edge_distribution.md) page of the user
guide.

## The local $\beta$

The Hartree parameter of the Levy–Lees transformation is

$$
\boxed{
\beta = \frac{2\xi}{U_e}\frac{dU_e}{d\xi} = 2\,\frac{d\ln U_e}{d\ln\xi}
}.
$$

simbl forms it from the samples by second-order three-point differences of $\ln U_e$ on the
non-uniform grid of $\ln\xi$ (central inside, one-sided at both ends), over the stations with
$\xi > 0$. The form in $\ln\xi$ is exact for a power-law edge, where $\ln U_e$ is linear in
$\ln\xi$; differences of $U_e$ in $x$ are not, and put $\beta \approx 1$ at the first station
after a power-law start with $m = 0.1$, where $\beta = 0.18$.

### The first station

At the first station, $\xi = 0$ and $\beta$ is the limit of the local power law:

- $U_e(x_0) = 0$ (stagnation point or power-law start): $U_e \propto s^m$ and $r_w \propto s^j$
  near $x_0$, so with $\rho_e\mu_e$ constant there $\xi \propto s^{m+1+2j}$ and
  $$\beta_0 = \frac{2m}{m + 1 + 2j},$$
  with $m = \ln(U_{e,2}/U_{e,1})/\ln(s_2/s_1)$ from the first two stations after $x_0$. At a
  stagnation point, $U_e = U_1s$ gives $\beta_0 = 1$ on a planar body and $\beta_0 = 1/2$ on a
  body of revolution. There $M_e = 0$, which `SimilarityInputs` does not accept, so `simbl run`
  skips that station and lists it; the stations after it are solved.
- $U_e(x_0) > 0$ (sharp leading edge): $\beta_0 = 0$.

### Bias next to a sharp leading edge

Near a smooth sharp leading edge $\ln U_e$ is linear in
$\xi$, not in $\ln\xi$, and the one-sided difference at the first station after $x_0$
extrapolates over the large range of $\ln\xi$ near $\xi = 0$. There $\beta$ is biased. On the
edge of the [worked example](../user_guide/configuration/edge_distribution.md#worked-example), $\beta(x_1)$ is $-0.0195$ instead of $0.0078$ with 10 uniform
intervals, and $3.6\times10^{-5}$ instead of $4.7\times10^{-5}$ with 640: the error falls with
the spacing, but slowly (order 1.1 on the finest pairs) and stays a large fraction of the small
$\beta$ there. Elsewhere the error falls at second order ($3.7\times10^{-3}$, $2.3\times10^{-4}$,
$1.5\times10^{-5}$ for $x \ge 0.05$ m with 40, 160, 640 uniform intervals). The first stations
after a sharp leading edge carry the least accurate $\beta$; where it matters, give $\beta$ there
from the inviscid solution in the `beta` column.

### Noisy data

simbl does not smooth the samples. Differences amplify noise, and finer
spacing makes it worse. With the edge of the [worked example](../user_guide/configuration/edge_distribution.md#worked-example) and $U_e$ multiplied by $1 + \varepsilon
\mathcal N(0,1)$, the largest error of $\beta$ for $x \ge 0.05$ m is:

| $\varepsilon$ | 40 intervals | 160 | 640 |
|---|---|---|---|
| $10^{-5}$ | 0.004 | 0.013 | 0.031 |
| $10^{-4}$ | 0.010 | 0.090 | 1.04 |
| $10^{-3}$ | 0.24 | 3.0 | 7.0 |

An edge read from a CFD solution typically has relative noise of $10^{-4}$ to $10^{-3}$, so
$\beta$ formed from such data is not usable as it stands, while $\xi$ is (relative error
$3\times10^{-4}$ or less with $\varepsilon \le 10^{-3}$ and 160 intervals or more). Smooth $U_e$ before building the distribution, or give $\beta$
in the `beta` column; a given $\beta$ is used as given.

## What local similarity assumes

At each station the derivatives with respect to $\xi$ are dropped,
$\partial f/\partial\xi \approx 0$, $\partial S/\partial\xi \approx 0$ (and
$\partial g/\partial\xi \approx 0$ on a swept wing), while the local values of $\beta$, $M_e$,
$\psi_p$ and the wall condition are kept. Each station is then a member of the similarity
family $f(\eta;\beta,M_e,S_w)$; the energy equation is solved for $S$ (see
[Falkner-Skan Derivation](falkner_skan/derivation.md#local-similarity)). The neglected terms carry
the upstream history of the profiles, so the approximation needs $\beta$, $M_e$ and the wall
temperature to change slowly on the scale of $\ln\xi$. With
$\lambda = \tfrac{\gamma-1}{2}M_e^2$,

$$
\boxed{
\frac{1}{\lambda}\frac{d\lambda}{d\ln\xi} = (1+\lambda)\,\beta\cos^2\psi_p
},
$$

which should be small compared with one; at high Mach number and finite $\beta$ it is not, and
local similarity then shows trends only. It is least reliable in decelerating flow approaching
separation and after a change of the wall temperature, where a thermal layer starts anew; both
need a non-similar solution marched in $\xi$ [^cebeci_2005].

[^cebeci_2005]: Cebeci, T. & Cousteix, J. (2005). *Modeling and Computation of Boundary-Layer Flows*, 2nd ed. Horizons Publishing, Long Beach, and Springer, Berlin. DOI: [10.1007/3-540-27624-6](https://doi.org/10.1007/3-540-27624-6)

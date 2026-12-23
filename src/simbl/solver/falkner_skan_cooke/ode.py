"""ODE system for compressible Falkner-Skan-Cooke boundary layer equations

Infinite swept wing in the Levy-Lees variables (compressible Falkner-Skan-Cooke
problem; see also Liu (2021), Phys. Fluids 33, 126109), local similarity at fixed
total enthalpy (the xi-derivatives of f, g and S = h_0/h_0e are neglected). These are
the equations of the theory pages docs/theory/falkner_skan_cooke/derivation.md and
reduction_of_order.md:

    (C f'')' + f f'' + beta*(theta - f'^2) = 0
    (C g')' + f g' = 0
    (C/Pr S')' + [2 lambda/(1 + lambda) (1 - 1/Pr) C (f' f'' cos^2(psi_p) + g g' sin^2(psi_p))]'
        + f S' = 0

with the closure (1 + lambda) S = theta + lambda cos^2(psi_p) f'^2 + lambda sin^2(psi_p) g^2.
Multiplied by (1 + lambda) and written in theta, the energy equation is

    (C/Pr theta')' + 2[C(lambda cos^2(psi_p) f' f'' + lambda sin^2(psi_p) g g')]'
        + f [theta' + 2(lambda cos^2(psi_p) f' f'' + lambda sin^2(psi_p) g g')] = 0

and with the two momentum equations it equals

    (C/Pr theta')' + f theta' + (gamma-1)*M_e^2*C*[f''^2 cos^2(psi_p) + g'^2 sin^2(psi_p)]
        = (gamma-1)*M_e^2*beta*cos^2(psi_p)*f'*(theta - f'^2)

The derivatives act on the fluxes C f'', C g' and the total-enthalpy flux. The fluxes
themselves are unknowns of the first-order system, so that C enters only algebraically and
the viscosity law is never differentiated (no dmu/dT). The system of 7 first-order
equations (Y_k is stored in y[k]):

    Y_0 = f          Y_0' = Y_1
    Y_1 = f'         Y_1' = Y_2/C
    Y_2 = C f''      Y_2' = -Y_0*Y_2/C - beta*(theta - Y_1^2)
    Y_3 = g          Y_3' = Y_4/C
    Y_4 = C g'       Y_4' = -Y_0*Y_4/C
    Y_5 = S          Y_5' = S'
    Y_6 = C/Pr S' + 2 lambda/(1 + lambda) (1 - 1/Pr) C (f' f'' cos^2(psi_p) + g g' sin^2(psi_p))
                     Y_6' = -Y_0*S'

with C f' f'' = Y_1*Y_2, C g g' = Y_3*Y_4, and

    S'    = Pr/C * [Y_6 - 2 lambda/(1 + lambda) (1 - 1/Pr) (Y_1 Y_2 cos^2(psi_p) + Y_3 Y_4 sin^2(psi_p))]
    theta = (1 + lambda) Y_5 - lambda (Y_1^2 cos^2(psi_p) + Y_3^2 sin^2(psi_p))
    C     = mu(T_e theta)/(mu_e theta)   (simbl.solver.chapman_rubesin)

Where:
    f      = streamwise stream function
    f'     = u/U_e (streamwise velocity ratio)
    theta  = T/T_e (static-temperature ratio)
    S      = h_0/h_0e (total-enthalpy ratio)
    g      = w/W_e (crossflow velocity ratio)
    eta    = similarity coordinate

Edge conditions:
    M_e    = edge Mach number Q_e/a_e (total edge velocity)
    lambda = compressibility parameter (gamma-1)/2 * M_e^2
    psi_p  = edge-streamline angle, cos(psi_p) = U_e/Q_e
    Pr     = Prandtl number
    gamma  = specific heat ratio
    beta   = (2 xi/U_e) dU_e/dxi (Hartree parameter of the Levy-Lees transformation)

Note: theta is the temperature ratio and g the crossflow ratio; the symbol
of the shear stress is not used for the temperature.

    - C = rho*mu / (rho_e*mu_e) is the Chapman-Rubesin parameter
    - perfect gas: p = rho R T and p_e = rho_e R T_e
    - dp/dy = 0 implies p = p_e everywhere in the boundary layer
    - Therefore: rho/rho_e = 1/theta for perfect gas at constant pressure
    - C = mu/mu_e * rho/rho_e = mu/theta  (where mu = mu_local/mu_e)
"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import NDArray

from simbl.solver.chapman_rubesin import chapman_rubesin, chapman_rubesin_points

# imports only used in type annotations, not at runtime (improved performance)
# avoids circular imports between solver modules
if TYPE_CHECKING:
    from gas_models.transport import TransportModel

    from simbl.solver.inputs import SimilarityInputs


# --------------------------------------------------
# ODE system for Falkner-Skan-Cooke similarity equations
# --------------------------------------------------
def bl_ode(
    eta: float,
    y: NDArray[np.float64],
    problem: SimilarityInputs,
    visc_model: TransportModel,
    lam: float,
    cos2_psi_p: float,
) -> NDArray[np.float64]:
    """Compressible Falkner-Skan-Cooke ODE system in flux form (7 equations)

    Chordwise momentum, spanwise momentum and energy equations of the module docstring.

    lam and cos2_psi_p are loop-invariant (depend only on problem constants, not on eta
    or the state vector). They are precomputed once in build_solver_problem
    and passed in here so this function does not recompute them on every call.

    Args:
        eta (float): Similarity coordinate (independent variable).
        y (NDArray[np.float64]): State vector [Y_0, ..., Y_6] = [f, f', C f'', g, C g', S, Y_6].
        problem (SimilarityInputs): Physics specification (Mach, Pr, gamma, beta, temp_edge).
        visc_model (TransportModel): Viscosity model instance (from gas_models); only mu(T) is used.
        lam (float): Compressibility parameter lambda = (gamma-1)/2 * M_e^2, with M_e = Q_e/a_e.
        cos2_psi_p (float): cos^2(psi_p), psi_p the edge-streamline angle, cos(psi_p) = U_e/Q_e.

    Returns:
        NDArray[np.float64]: Derivatives [Y_0', ..., Y_6'].
    """

    # unpack state vector: f, f', the momentum fluxes C f'' and C g', g, S and the energy flux Y_6
    f, f_p, momentum_flux, g, crossflow_flux, s_ratio, energy_flux = y

    # closure: theta from S and the kinetic energy, then C from the viscosity law at T = T_e*theta
    sin2_psi_p = 1.0 - cos2_psi_p
    theta = (1.0 + lam) * s_ratio - lam * (cos2_psi_p * f_p**2 + sin2_psi_p * g**2)
    C = chapman_rubesin(theta, problem.temp_edge, visc_model)

    # S' from the energy flux: Y_6 less the viscous-work flux, times Pr/C
    work_coefficient = 2.0 * lam / (1.0 + lam) * (1.0 - 1.0 / problem.prandtl)
    work_flux = work_coefficient * (
        cos2_psi_p * f_p * momentum_flux + sin2_psi_p * g * crossflow_flux
    )
    s_p = problem.prandtl / C * (energy_flux - work_flux)

    # Initialize derivatives array
    dy = np.zeros(7)

    # chordwise (x) momentum
    # (C f'')' + f f'' + beta*(theta - f'^2) = 0, with f'' = Y_2/C
    dy[0] = f_p
    dy[1] = momentum_flux / C
    dy[2] = -f * momentum_flux / C - problem.beta * (theta - f_p**2)

    # spanwise (z) momentum, crossflow g = w/W_e
    # (C g')' + f g' = 0, with g' = Y_4/C
    dy[3] = crossflow_flux / C
    dy[4] = -f * crossflow_flux / C

    # energy, total-enthalpy form: Y_6' + f S' = 0
    dy[5] = s_p
    dy[6] = -f * s_p

    return dy


# --------------------------------------------------
# conversions between the state and the reported profile
# --------------------------------------------------
def state_to_profile(
    y: NDArray[np.float64],
    problem: SimilarityInputs,
    visc_model: TransportModel,
    lam: float,
    cos2_psi_p: float,
) -> NDArray[np.float64]:
    """Profile [f, f', f'', theta, theta', g, g'] from the state [Y_0, ..., Y_6]

    theta from the closure, f'' = Y_2/C, g' = Y_4/C, S' from Y_6 as in bl_ode, and
    theta' = (1 + lambda) S' - 2 lambda (f' f'' cos^2(psi_p) + g g' sin^2(psi_p)). Points
    whose state is not finite give NaN.

    Args:
        y (NDArray[np.float64]): State, shape (7,) or (7, n_points).
        problem (SimilarityInputs): Physics specification (Pr, temp_edge).
        visc_model (TransportModel): Viscosity model instance (from gas_models).
        lam (float): Compressibility parameter lambda = (gamma-1)/2 * M_e^2.
        cos2_psi_p (float): cos^2(psi_p).

    Returns:
        NDArray[np.float64]: Profile of the same shape.
    """
    # float array, one column per point: (7,) -> (7, 1), (7, n) stays
    state = np.asarray(y, dtype=np.float64)
    columns = state.reshape(7, -1)
    f, f_p, momentum_flux, g, crossflow_flux, s_ratio, energy_flux = columns
    sin2_psi_p = 1.0 - cos2_psi_p

    # theta from the closure, C at every point (NaN where the state is not finite)
    theta = (1.0 + lam) * s_ratio - lam * (cos2_psi_p * f_p**2 + sin2_psi_p * g**2)
    C = chapman_rubesin_points(theta, problem.temp_edge, visc_model)

    # f'' = Y_2/C, g' = Y_4/C
    f_pp = momentum_flux / C
    g_p = crossflow_flux / C

    # S' from the energy flux Y_6, then theta' from the derivative of the closure
    work_coefficient = 2.0 * lam / (1.0 + lam) * (1.0 - 1.0 / problem.prandtl)
    work_flux = work_coefficient * (
        cos2_psi_p * f_p * momentum_flux + sin2_psi_p * g * crossflow_flux
    )
    s_p = problem.prandtl / C * (energy_flux - work_flux)
    theta_p = (1.0 + lam) * s_p - 2.0 * lam * (cos2_psi_p * f_p * f_pp + sin2_psi_p * g * g_p)

    # profile [f, f', f'', theta, theta', g, g']
    profile = np.vstack([f, f_p, f_pp, theta, theta_p, g, g_p])

    # same shape as the input
    return profile.reshape(state.shape)


def profile_to_state(
    profile: NDArray[np.float64],
    problem: SimilarityInputs,
    visc_model: TransportModel,
    lam: float,
    cos2_psi_p: float,
) -> NDArray[np.float64]:
    """State [Y_0, ..., Y_6] from the profile [f, f', f'', theta, theta', g, g']

    The inverse of state_to_profile: S from the closure, Y_2 = C f'', Y_4 = C g',
    (1 + lambda) S' = theta' + 2 lambda (f' f'' cos^2(psi_p) + g g' sin^2(psi_p)), and Y_6 from
    its definition. Points whose profile is not finite give NaN.

    Args:
        profile (NDArray[np.float64]): Profile, shape (7,) or (7, n_points).
        problem (SimilarityInputs): Physics specification (Pr, temp_edge).
        visc_model (TransportModel): Viscosity model instance (from gas_models).
        lam (float): Compressibility parameter lambda = (gamma-1)/2 * M_e^2.
        cos2_psi_p (float): cos^2(psi_p).

    Returns:
        NDArray[np.float64]: State of the same shape.
    """
    # float array, one column per point: (7,) -> (7, 1), (7, n) stays
    values = np.asarray(profile, dtype=np.float64)
    columns = values.reshape(7, -1)
    f, f_p, f_pp, theta, theta_p, g, g_p = columns
    sin2_psi_p = 1.0 - cos2_psi_p

    # Chapman-Rubesin parameter at every point (NaN where the profile is not finite)
    C = chapman_rubesin_points(theta, problem.temp_edge, visc_model)

    # S and S' from the closure and its derivative
    kinetic_gradient = cos2_psi_p * f_p * f_pp + sin2_psi_p * g * g_p
    s_ratio = (theta + lam * (cos2_psi_p * f_p**2 + sin2_psi_p * g**2)) / (1.0 + lam)
    s_p = (theta_p + 2.0 * lam * kinetic_gradient) / (1.0 + lam)

    # energy flux Y_6: conduction (C/Pr) S' plus the viscous-work flux
    work_coefficient = 2.0 * lam / (1.0 + lam) * (1.0 - 1.0 / problem.prandtl)
    energy_flux = C / problem.prandtl * s_p + work_coefficient * C * kinetic_gradient

    # state [f, f', C f'', g, C g', S, Y_6]
    state = np.vstack([f, f_p, C * f_pp, g, C * g_p, s_ratio, energy_flux])

    # same shape as the input
    return state.reshape(values.shape)

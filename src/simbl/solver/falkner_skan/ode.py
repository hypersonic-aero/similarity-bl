"""ODE system for compressible Falkner-Skan similarity equations

Momentum and energy in Levy-Lees variables (see the theory docs):

    (C f'')' + f f'' + beta*(theta - f'^2) = 0
    (C/Pr theta')' + f theta' + (gamma-1)*M_e^2*C*f''^2 = (gamma-1)*M_e^2*beta*f'*(theta - f'^2)

State vector chosen in this form to avoid differentiation of the viscosity law:

    Y_0 = f               Y_0' = Y_1
    Y_1 = f'              Y_1' = Y_2/C
    Y_2 = C f''           Y_2' = -Y_0*Y_2/C - beta*(Y_3 - Y_1^2)
    Y_3 = theta           Y_3' = Pr*Y_4/C
    Y_4 = (C/Pr) theta'   Y_4' = -Pr*Y_0*Y_4/C - (gamma-1)*M_e^2*Y_2^2/C
                                 + (gamma-1)*M_e^2*beta*Y_1*(Y_3 - Y_1^2)

with C = mu(T_e Y_3)/(mu_e Y_3) from simbl.solver.chapman_rubesin.

Where:
    f     = stream function, f' = u/U_e
    theta = T/T_e (static-temperature ratio)
    eta   = Levy-Lees similarity coordinate
    C     = rho*mu/(rho_e*mu_e) = (mu/mu_e)/theta (Chapman-Rubesin parameter)
    M_e   = U_e/a_e (edge Mach number)
    Pr    = Prandtl number
    gamma = specific heat ratio
    beta  = (2 xi/U_e) dU_e/dxi (Hartree parameter of the Levy-Lees transformation)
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
# ODE system for Falkner-Skan similarity equations
# --------------------------------------------------
def bl_ode(
    eta: float,
    y: NDArray[np.float64],
    problem: SimilarityInputs,
    visc_model: TransportModel,
) -> NDArray[np.float64]:
    """Compressible boundary layer ODE system (5 equations)

    Args:
        eta (float): Similarity coordinate (independent variable).
        y (NDArray[np.float64]): State vector [Y_0, ..., Y_4] = [f, f', C f'', theta, (C/Pr) theta'].
        problem (SimilarityInputs): Physics specification (Mach, Pr, gamma, beta, temp_edge).
        visc_model (TransportModel): Viscosity model instance (from gas_models); only mu(T) is used.

    Returns:
        NDArray[np.float64]: Derivatives [Y_0', ..., Y_4'].
    """

    # unpack state vector: f, f', the momentum flux C f'', theta and the heat flux (C/Pr) theta'
    f, f_p, momentum_flux, theta, heat_flux = y

    # Chapman-Rubesin parameter from the viscosity law at T = T_e*theta (bounded for trial states)
    C = chapman_rubesin(theta, problem.temp_edge, visc_model)

    # (gamma-1)*M_e^2 = 2 lambda, the factor of the viscous dissipation and the pressure work
    two_lambda = (problem.gamma - 1.0) * problem.mach_edge**2

    # initialize derivatives array
    dy = np.zeros(5)

    # streamwise momentum
    # (C f'')' + f f'' + beta*(theta - f'^2) = 0, with f'' = Y_2/C
    dy[0] = f_p
    dy[1] = momentum_flux / C
    dy[2] = -f * momentum_flux / C - problem.beta * (theta - f_p**2)

    # energy, static-temperature form
    # (C/Pr theta')' + f theta' + (gamma-1)*M_e^2*C*f''^2 = (gamma-1)*M_e^2*beta*f'*(theta - f'^2),
    # with theta' = Pr*Y_4/C and C f''^2 = Y_2^2/C
    dy[3] = problem.prandtl * heat_flux / C
    dy[4] = (
        -problem.prandtl * f * heat_flux / C
        - two_lambda * momentum_flux**2 / C
        + two_lambda * problem.beta * f_p * (theta - f_p**2)
    )

    return dy


# --------------------------------------------------
# conversions between the state and the reported profile
# --------------------------------------------------
def state_to_profile(
    y: NDArray[np.float64],
    problem: SimilarityInputs,
    visc_model: TransportModel,
) -> NDArray[np.float64]:
    """Profile [f, f', f'', theta, theta'] from the state [Y_0, ..., Y_4]

    f'' = Y_2/C and theta' = Pr*Y_4/C, with C at theta = Y_3. Points whose state is not
    finite give NaN.

    Args:
        y (NDArray[np.float64]): State, shape (5,) or (5, n_points).
        problem (SimilarityInputs): Physics specification (Pr, temp_edge).
        visc_model (TransportModel): Viscosity model instance (from gas_models).

    Returns:
        NDArray[np.float64]: Profile of the same shape.
    """
    # float array, one column per point: (5,) -> (5, 1), (5, n) stays
    state = np.asarray(y, dtype=np.float64)
    columns = state.reshape(5, -1)

    # Chapman-Rubesin parameter at every point (NaN where the state is not finite)
    C = chapman_rubesin_points(columns[3], problem.temp_edge, visc_model)

    # f'' = Y_2/C, theta' = Pr Y_4/C; f, f', theta carry over (copy: columns is a view of y)
    profile = columns.copy()
    profile[2] = columns[2] / C
    profile[4] = problem.prandtl * columns[4] / C

    # same shape as the input
    return profile.reshape(state.shape)


def profile_to_state(
    profile: NDArray[np.float64],
    problem: SimilarityInputs,
    visc_model: TransportModel,
) -> NDArray[np.float64]:
    """State [Y_0, ..., Y_4] from the profile [f, f', f'', theta, theta']

    Y_2 = C f'' and Y_4 = (C/Pr) theta', with C at theta. Points whose profile is not
    finite give NaN.

    Args:
        profile (NDArray[np.float64]): Profile, shape (5,) or (5, n_points).
        problem (SimilarityInputs): Physics specification (Pr, temp_edge).
        visc_model (TransportModel): Viscosity model instance (from gas_models).

    Returns:
        NDArray[np.float64]: State of the same shape.
    """
    # float array, one column per point: (5,) -> (5, 1), (5, n) stays
    values = np.asarray(profile, dtype=np.float64)
    columns = values.reshape(5, -1)

    # Chapman-Rubesin parameter at every point (NaN where the profile is not finite)
    C = chapman_rubesin_points(columns[3], problem.temp_edge, visc_model)

    # Y_2 = C f'', Y_4 = (C/Pr) theta'; f, f', theta carry over (copy: columns is a view of profile)
    state = columns.copy()
    state[2] = C * columns[2]
    state[4] = C / problem.prandtl * columns[4]

    # same shape as the input
    return state.reshape(values.shape)

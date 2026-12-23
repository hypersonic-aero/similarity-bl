"""Falkner-Skan-Cooke solution dataclass and builder"""

# --------------------------------------------------
# load necessary modules
# --------------------------------------------------
from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import NDArray

# imports only used in type annotations, not at runtime (improved performance)
# avoids circular imports between solver modules
if TYPE_CHECKING:
    from simbl.solver.shooting import ShootingResult


# --------------------------------------------------
# solution dataclass
# --------------------------------------------------
@dataclass(frozen=True)
class FalknerSkanCookeSolution:
    """Container for Falkner-Skan-Cooke solution data

    Extends the 2D Falkner-Skan solution with crossflow profiles g(eta) and g'(eta),

    Attributes:
        eta (ndarray): Similarity coordinate
        f (ndarray): Stream function
        fp (ndarray): Velocity ratio u/U_e
        fpp (ndarray): Velocity gradient d^2f/deta^2
        theta (ndarray): Temperature ratio T/T_e
        thetap (ndarray): Temperature gradient dtheta/deta
        g (ndarray): Crossflow velocity ratio w/W_e; at psi_p = 0 (W_e = 0) its limit for psi_p -> 0
        gp (ndarray): Crossflow velocity gradient dg/deta
    """

    # grid
    eta: NDArray[np.float64]

    # streamwise velocity profiles
    f: NDArray[np.float64]
    fp: NDArray[np.float64]
    fpp: NDArray[np.float64]

    # crossflow velocity profiles (g = w/W_e)
    g: NDArray[np.float64]
    gp: NDArray[np.float64]

    # temperature profiles (theta = T/T_e)
    theta: NDArray[np.float64]
    thetap: NDArray[np.float64]

    # -- boundary layer thickness methods ---

    def delta99(self) -> float:
        """Boundary layer thickness in eta space.

        Returns the similarity coordinate eta at which u/U_e = 0.99. The
        physical thickness is y(eta99) = L * integral_0^eta99 theta d_eta, not
        eta99 * L, with L = sqrt(2 xi) / (rho_e U_e) of the Levy-Lees
        transformation. For a power-law edge with constant rho_e mu_e,
        L = sqrt(2 nu_e x / ((m + 1) U_e)) with m = beta / (2 - beta).
        simbl.transform.eta2y evaluates y(eta).

        Returns:
            eta value where fp(eta) = 0.99.
        """
        # interpolate to find the eta crossing u/u_e = 0.99
        return float(np.interp(0.99, self.fp, self.eta))

    def displacement_thickness(self) -> float:
        """Compressible displacement thickness in eta space.

        Computes integral_0^eta_max (theta - fp) d_eta, proportional to the
        physical displacement thickness delta*. To convert to physical units,
        multiply by L = sqrt(2 xi) / (rho_e U_e) of the Levy-Lees transformation,
        which is sqrt(2 nu_e x / ((m + 1) U_e)) for a power-law edge with constant
        rho_e mu_e (m = beta / (2 - beta)).

        For the incompressible limit (theta = 1 everywhere), this reduces to
        the standard form integral (1 - fp) d_eta.

        Returns:
            Dimensionless displacement thickness in eta space.
        """
        # integrate (theta - fp): compressible correction via density rho/rho_e = 1/theta
        # absorbs into dy/d_eta = theta * L, leaving (theta - fp) as the integrand
        delta_star = float(np.trapezoid(self.theta - self.fp, self.eta))

        return delta_star

    def momentum_thickness(self) -> float:
        """Compressible momentum thickness in eta space.

        Computes integral_0^eta_max fp * (1 - fp) d_eta, proportional to the
        physical momentum thickness. To convert to physical units,
        multiply by L = sqrt(2 xi) / (rho_e U_e) of the Levy-Lees transformation,
        which is sqrt(2 nu_e x / ((m + 1) U_e)) for a power-law edge with constant
        rho_e mu_e (m = beta / (2 - beta)).

        Note: the density weighting (rho/rho_e = 1/theta) cancels exactly with
        the dy/d_eta = theta * L factor, so the eta-space integrand is fp * (1 - fp)
        regardless of the level of compressibility.

        Returns:
            Dimensionless momentum thickness in eta space.
        """
        # integrate fp * (1 - fp) to get momentum thickness
        return float(np.trapezoid(self.fp * (1.0 - self.fp), self.eta))


# --------------------------------------------------
# solution builder
# --------------------------------------------------
def build_solution(result: ShootingResult) -> FalknerSkanCookeSolution:
    """Extract profiles from shooting result into solution dataclass

    Args:
        result (ShootingResult): Result of solve_similarity, whose 7-row solution array is the profile
            [f, f', f'', theta, theta', g, g'] formed from the fluxes of the integrated state

    Returns:
        FalknerSkanCookeSolution: Named solution profiles
            Contains:
            - eta: similarity coordinate
            - f, fp, fpp: stream function and velocity profiles
            - theta, thetap: temperature profile and gradient
            - g, gp: crossflow velocity profile and gradient
    """

    # map solution array rows to corresponding dataclass fields
    # profile rows: [f, fp, fpp, theta, thetap, g, gp] (solve_similarity converts the integrated state)
    return FalknerSkanCookeSolution(
        eta=result.eta,
        f=result.solution[0, :],
        fp=result.solution[1, :],
        fpp=result.solution[2, :],
        theta=result.solution[3, :],
        thetap=result.solution[4, :],
        g=result.solution[5, :],
        gp=result.solution[6, :],
    )

'''
Strength and viscous core of the tip vortex.

TipVortexStrength  bound circulation from the BEM thrust distribution
                   (Kutta-Joukowski); the tip vortex takes its peak
CoreRadius         core growth with wake age (Squire / Lamb-Oseen with an
                   eddy viscosity factor)
ALPHA_L, NU_AIR    Lamb-Oseen constant, kinematic viscosity of air

Units, frames and wake age: Aerodynamics.py, section 6.
'''
import numpy as np


ALPHA_L = 1.25643          # Lamb-Oseen constant
NU_AIR = 1.46e-5           # kinematic viscosity of air at sea level [m^2/s]


# ------------------------------------------------------------------------------
# Tip vortex strength and core
# ------------------------------------------------------------------------------
def TipVortexStrength(x, dCT, N):
    '''
    Bound circulation along the blade from the BEM thrust distribution,
    with Kutta-Joukowski dT = N rho (W r) Gamma dr:
        Gamma / (W R^2) = pi dCT/dx / (N x)
    The tip vortex takes the peak bound circulation (it rolls up the outboard
    part of the trailed vortex sheet).

    Returns (Gamma_hat(x), Gamma_hat_tip, x at the peak)
    '''
    x = np.asarray(x, dtype=float)
    gam = np.pi * np.asarray(dCT, dtype=float) / (int(N) * np.maximum(x, 1e-6))
    i = int(np.argmax(gam))
    return gam, max(float(gam[i]), 0.0), float(x[i])


def CoreRadius(age, Gamma, W, rc0, nu=NU_AIR, a1=2e-4):
    '''
    Viscous core radius [m] of the tip vortex at wake age age [rad]:
        r_c = sqrt(rc0^2 + 4 alpha_L delta nu age / W),  delta = 1 + a1 Gamma / nu
    Gamma [m^2/s], W [rad/s], rc0 = core radius at release [m];
    delta is the eddy viscosity factor (a1 ~ 1e-4 to 2e-4 from experiments).
    '''
    delta = 1.0 + a1 * abs(Gamma) / nu
    return np.sqrt(rc0 ** 2 + 4.0 * ALPHA_L * delta * nu * np.asarray(age, dtype=float) / W)

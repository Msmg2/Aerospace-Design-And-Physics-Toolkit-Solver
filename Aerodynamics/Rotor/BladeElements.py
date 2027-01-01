'''
Blade geometry and the loads of one blade element, shared by every rotor
model.

_check_speed    the rotor speed must be positive (every rotor model checks it)
_blade          radial stations, chord, twist and solidity of a linearly
                tapered, linearly twisted blade
_reynolds       blade Reynolds number per unit of U / (W R); MU_AIR is the sea
                level viscosity used when none is given
_axial_section  blade element in axial flow: angles, Cl, Cd, dCT/dx, dCQ/dx
_tip_loss       Prandtl tip loss factor F

Terminology, coefficients and the shaft frame: Aerodynamics.py, section 5.
'''
import numpy as np

from Common.Numerics import _trapz
from Airfoil.SectionLookup import SectionCoefficients


# ------------------------------------------------------------------------------
# Blade geometry and section loads
# ------------------------------------------------------------------------------
def _check_speed(W, where):
    '''
    The rotor speed W [rad/s] must be positive: every quantity is scaled by
    the tip speed W R, so a rotor at rest (or turning backwards) has no
    meaning here. where: the function name for the message.
    '''
    if not W > 0:
        raise ValueError('%s: the rotor speed must be positive (it is %g rpm)'
                         % (where, W * 60.0 / (2.0 * np.pi)))


def _blade(n, N, c, tap, twist, R, rcut):
    if R <= 0 or not (0.0 <= rcut < R):
        raise ValueError('Rotor: need R > 0 and 0 <= rcut < R')
    if c <= 0 or tap <= 0:
        raise ValueError('Rotor: chord c and taper tap must be positive')
    if int(N) < 1 or int(n) < 3:
        raise ValueError('Rotor: need N >= 1 blades and n >= 3 stations')
    r = np.linspace(rcut, R, int(n))
    s = (r - rcut) / (R - rcut)
    chord = c * (1.0 - (1.0 - tap) * s)
    return dict(r=r, x=r / R, chord=chord, twist=np.deg2rad(twist) * s,
                sigma_r=int(N) * chord / (np.pi * R),
                sigma=int(N) * _trapz(chord, r) / (np.pi * R ** 2))


MU_AIR = 1.789e-5            # dynamic viscosity of air at sea level [Pa s]


def _reynolds(airfoil, rho, WR, chord, mu_air):
    '''
    Reynolds number of every blade station per unit of U / (W R), i.e.
    rho W R c / mu_air, and whether the airfoil needs it (tabulated polars).
    '''
    re1 = rho * WR * chord / (MU_AIR if mu_air is None else mu_air)
    return re1, airfoil.get('kind') == 'table'


def _axial_section(lam, x, theta, sigma_r, airfoil, re1=None):
    '''
    Blade element in axial flow (no swirl): U_T = x, U_P = lam (both / W R)
        dCT/dx = sigma_r / 2 U^2 (Cl cos phi - Cd sin phi)
        dCQ/dx = sigma_r / 2 U^2 (Cl sin phi + Cd cos phi) x
    re1 : Reynolds number per unit U / (W R) at every station, for a
          tabulated airfoil (None: the airfoil does not depend on it)
    '''
    phi = np.arctan2(lam, x)
    alpha = theta - phi
    U2 = x ** 2 + lam ** 2
    Cl, Cd, _ = SectionCoefficients(airfoil, alpha, None if re1 is None else re1 * np.sqrt(U2))
    dCT = 0.5 * sigma_r * U2 * (Cl * np.cos(phi) - Cd * np.sin(phi))
    dCQ = 0.5 * sigma_r * U2 * (Cl * np.sin(phi) + Cd * np.cos(phi)) * x
    return phi, alpha, Cl, Cd, dCT, dCQ


def _tip_loss(N, x, phi):
    '''Prandtl tip loss F = 2/pi arccos(exp(-N/2 (1 - x) / (x sin phi)))'''
    f = 0.5 * N * (1.0 - x) / (np.maximum(x, 1e-6) * np.maximum(np.abs(np.sin(phi)), 1e-6))
    return 2.0 / np.pi * np.arccos(np.exp(-f))

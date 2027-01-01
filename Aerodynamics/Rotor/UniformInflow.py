'''
Design mode, model 'uniform': blade element theory with one uniform inflow
over the disk, taken from momentum theory (MomentumCode.AxialInflow) for the
thrust it produces. Solved by bisection, so it also works in descent and for
windmilling propellers.

Overview in Aerodynamics.py, section 5.
'''
import numpy as np

from MomentumCode import AxialInflow
from Common.Numerics import _trapz
from Airfoil.AirfoilModels import Airfoil
from Rotor.BladeElements import _check_speed, _blade, _reynolds, _axial_section
from Rotor.DesignResults import _design_results


# ------------------------------------------------------------------------------
# Design mode (axial flow)
# ------------------------------------------------------------------------------
def UniformInflow(W, theta, n, N, airfoil, c, twist, tap, R, rcut,
                  V=0.0, rho=1.225, a_sound=340.3, kappa=1.0, verbose=False, mu_air=None):
    '''
    Design mode: blade element theory with one uniform inflow over the disk,
    taken from momentum theory (MomentumCode.AxialInflow) for the thrust it
    produces. Solved by bisection on the inflow, so it also works in descent
    (vortex ring fit) and for windmilling propellers.

    kappa  : induced power factor applied to the induced inflow (1 = ideal)
    mu_air : dynamic viscosity of the air [Pa s] (None: sea level), for the
             blade Reynolds numbers a tabulated airfoil is looked up at

    Returns
    -------
    dict with CT, CL, CM, CX, CY, CQ (the latter four are 0 in axial flow),
    CP, T [N], Q [N m], P [W], FM, eta, J, kT, kQ, kP, CT_sigma, M_tip,
    radial distributions r, x, lam_r, alpha_r [deg], Cl_r, Cd_r, dCT, dCQ, F
    '''
    if airfoil is None:
        airfoil = Airfoil()
    _check_speed(W, 'UniformInflow')
    b = _blade(n, N, c, tap, twist, R, rcut)
    WR = W * R
    lam_c = V / WR
    th = np.deg2rad(theta) + b['twist']
    re1, tabulated = _reynolds(airfoil, rho, WR, b['chord'], mu_air)
    re1 = re1 if tabulated else None

    def residual(lam):
        CT = _trapz(_axial_section(np.full_like(b['x'], lam), b['x'], th,
                                   b['sigma_r'], airfoil, re1)[4], b['x'])
        return lam - AxialInflow(CT, lam_c, kappa)

    # residual grows with lam (more inflow -> less thrust -> less induced)
    lo, hi = lam_c - 0.5, lam_c + 0.5
    if residual(lo) > 0 or residual(hi) < 0:
        raise RuntimeError('UniformInflow: could not bracket the inflow')
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if residual(mid) < 0:
            lo = mid
        else:
            hi = mid
    lam = np.full_like(b['x'], 0.5 * (lo + hi))
    return _design_results('uniform', W, R, rho, a_sound, N, b, theta, V, lam,
                           np.ones_like(lam), airfoil, verbose, mu_air)

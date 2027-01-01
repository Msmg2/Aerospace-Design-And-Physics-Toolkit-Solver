'''
Design mode, blade element momentum theory (BEMT): each annulus has its own
inflow, from the thrust balance between momentum and blade element theory.

NonUniformInflow  param = 1: momentum inflow           (model 'bemt')
                  param = 2: + Prandtl tip loss         (model 'bemt_tip')

Overview in Aerodynamics.py, section 5.
'''
import warnings
import numpy as np

from Airfoil.AirfoilModels import Airfoil
from Rotor.BladeElements import _check_speed, _blade, _reynolds, _axial_section, _tip_loss
from Rotor.DesignResults import _design_results


# ------------------------------------------------------------------------------
# Design mode (axial flow)
# ------------------------------------------------------------------------------
def NonUniformInflow(W, th, n, N, airfoil, c, twist, tap, R, rcut, param=2,
                     V=0.0, rho=1.225, a_sound=340.3, verbose=False, mu_air=None):
    '''
    Design mode: blade element momentum theory (BEMT). Each annulus has its
    own inflow lam(x), from thrust balance between momentum and blade element:
        4 F lam (lam - lam_c) x = sigma_r / 2 U^2 (Cl cos phi - Cd sin phi)
    solved per station by bisection (exact angles, any airfoil model).

    param : 1 = momentum theory inflow (F = 1)
            2 = momentum theory + Prandtl tip loss
    th    : collective pitch at the root cutout [deg]

    Model assumptions
    -----------------
    * no swirl, annuli independent of each other
    * climb, hover and propellers only (descent: use UniformInflow); sections
      that would windmill beyond the momentum limit get lam = lam_c / 2
    '''
    if param not in (1, 2):
        raise ValueError('NonUniformInflow: param must be 1 or 2')
    if airfoil is None:
        airfoil = Airfoil()
    _check_speed(W, 'NonUniformInflow')
    b = _blade(n, N, c, tap, twist, R, rcut)
    x, sr = b['x'], b['sigma_r']
    WR = W * R
    lam_c = V / WR
    if lam_c < 0:
        raise ValueError('NonUniformInflow: descent (V < 0) is not supported, '
                         'use UniformInflow')
    pitch = np.deg2rad(th) + b['twist']
    re1, tabulated = _reynolds(airfoil, rho, WR, b['chord'], mu_air)
    re1 = re1 if tabulated else None

    def tip(lam):
        phi = np.arctan2(lam, x)
        return _tip_loss(N, x, phi) if param == 2 else np.ones_like(x)

    def g(lam):
        dCT = _axial_section(lam, x, pitch, sr, airfoil, re1)[4]
        return 4.0 * tip(lam) * lam * (lam - lam_c) * x - dCT

    lo = np.full_like(x, 0.5 * lam_c)
    hi = np.full_like(x, lam_c + 0.5)
    clamped = g(lo) > 0
    # widen the bracket where needed (e.g. the tip, where F = 0, only
    # balances once the blade itself stops lifting)
    for _ in range(12):
        short = g(hi) < 0
        if not np.any(short):
            break
        hi = np.where(short, lam_c + 2.0 * (hi - lam_c), hi)
    else:
        raise RuntimeError('NonUniformInflow: could not bracket the inflow')
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        low = g(mid) < 0
        lo = np.where(low, mid, lo)
        hi = np.where(low, hi, mid)
    lam = np.where(clamped, 0.5 * lam_c, 0.5 * (lo + hi))

    inner = clamped & (x > 0) & (x < 1)
    if np.any(inner):
        warnings.warn('NonUniformInflow: %d stations windmill beyond the momentum '
                      'theory limit; their inflow is clamped' % np.sum(inner))
    method = 'bemt' if param == 1 else 'bemt_tip'
    return _design_results(method, W, R, rho, a_sound, N, b, th, V, lam, tip(lam),
                           airfoil, verbose, mu_air)

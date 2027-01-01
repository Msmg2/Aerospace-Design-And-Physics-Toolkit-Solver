'''
Design mode, model 'momentum': momentum theory plus profile power, the
classical closed form (linear blade elements, one uniform inflow, no stall).

MomentumProfile  the model
KAPPA            its induced power factor (1.15)

It builds its own radial loads and passes them to _design_results: the
example to follow for a new model (WorkInProgress.py).
Overview in Aerodynamics.py, section 5.
'''
import numpy as np

from MomentumCode import AxialInflow
from Common.Numerics import _trapz
from Airfoil.AirfoilModels import Airfoil
from Airfoil.SectionLookup import _section, SectionDrag
from Rotor.BladeElements import _check_speed, _blade, _reynolds
from Rotor.DesignResults import _design_results


# ------------------------------------------------------------------------------
# Design mode (axial flow)
# ------------------------------------------------------------------------------
KAPPA = 1.15               # induced power factor of the momentum + profile power model


def MomentumProfile(W, theta, n, N, airfoil, c, twist, tap, R, rcut, V=0.0, rho=1.225,
                    a_sound=340.3, kappa=KAPPA, verbose=False, mu_air=None, method='momentum'):
    '''
    Design mode: momentum theory plus profile power, the classical closed
    form (hover, climb, propellers).

    Thrust from linear blade element theory with one uniform inflow
        dCT/dx = sigma_r a / 2 (theta_e x^2 - lam x),  theta_e = theta(x) - alpha_L0
    and the inflow from momentum theory, lam = lam_c + lam_i with
        CT = 2 lam_i lam                 (hover and climb; MomentumCode.AxialInflow
                                          also covers descent and negative thrust)
    which together give one equation for lam (a quadratic in hover and climb). Power
        CP = CT lam_c + kappa CT lam_i + INT sigma_r Cd x^3 / 2 dx
    (climb, induced and profile power); Cd = the airfoil drag at the mean
    lift coefficient 6 CT / sigma, a and alpha_L0 the airfoil's (for a polar
    table: the line fitted to it at the Reynolds number of 0.75 R).

    Model assumptions: small angles, no stall (the thrust keeps rising with
    the collective), no tip loss, no swirl; kappa (1.15 typical) stands for
    the losses of a real rotor against ideal momentum theory.
    Returns the same results dict as the other design-mode models.
    '''
    if airfoil is None:
        airfoil = Airfoil()
    _check_speed(W, 'MomentumProfile')
    b = _blade(n, N, c, tap, twist, R, rcut)
    x, sr = b['x'], b['sigma_r']
    WR = W * R
    lam_c = V / WR
    re1, _ = _reynolds(airfoil, rho, WR, b['chord'], mu_air)
    Re_75 = 0.75 * float(np.interp(0.75, x, re1))
    a, aL0 = (float(v) for v in _section(airfoil, Re_75)[:2])
    theta_e = np.deg2rad(theta) + b['twist'] - aL0
    C1 = _trapz(0.5 * sr * a * theta_e * x ** 2, x)          # CT = C1 - C2 lam
    C2 = _trapz(0.5 * sr * a * x, x)

    # in hover and climb this is the quadratic 2 lam^2 + (C2 - 2 lam_c) lam - C1 = 0;
    # bisection with AxialInflow also covers descent and negative thrust
    def residual(lam):
        return lam - AxialInflow(C1 - C2 * lam, lam_c)

    lo, hi = lam_c - 0.5, lam_c + 0.5
    if residual(lo) > 0 or residual(hi) < 0:
        raise RuntimeError('MomentumProfile: could not bracket the inflow')
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if residual(mid) < 0:
            lo = mid
        else:
            hi = mid
    lam = 0.5 * (lo + hi)
    CT = C1 - C2 * lam
    lam_i = lam - lam_c
    Cl_mean = 6.0 * CT / b['sigma']
    Cd = float(SectionDrag(airfoil, Cl_mean, Re_75))
    CP_i, CP_0 = kappa * CT * lam_i, Cd * _trapz(0.5 * sr * x ** 3, x)
    # radial loads consistent with the totals: lift linear in the angle, power
    # shared as the thrust (climb + induced) plus the profile drag
    lam_r = np.full_like(x, lam)
    phi = np.arctan2(lam_r, x)
    alpha = np.deg2rad(theta) + b['twist'] - phi
    Cl = a * (theta_e - lam / np.maximum(x, 1e-6))
    dCT = 0.5 * sr * a * (theta_e * x ** 2 - lam * x)
    dCQ = dCT * (lam_c + kappa * lam_i) + 0.5 * sr * Cd * x ** 3
    notes = ['momentum + profile power: CT = %.6f from linear blade elements (a = %.3f /rad, '
             'alpha_L0 = %.2f deg), lam_i = %.5f' % (CT, a, np.degrees(aL0), lam_i),
             'CP = %.7f = climb %.7f + induced (kappa %.2f) %.7f + profile %.7f (Cd %.4f at '
             'Cl_mean %.3f)' % (CT * lam_c + CP_i + CP_0, CT * lam_c, kappa, CP_i, CP_0, Cd, Cl_mean)]
    if method == 'wip':
        notes.insert(0, 'WORK IN PROGRESS model: it runs momentum theory + profile power for now')
    return _design_results(method, W, R, rho, a_sound, N, b, theta, V, lam_r, np.ones_like(x),
                           airfoil, verbose, mu_air,
                           loads=(phi, alpha, Cl, np.full_like(x, Cd), dCT, dCQ), notes=notes)

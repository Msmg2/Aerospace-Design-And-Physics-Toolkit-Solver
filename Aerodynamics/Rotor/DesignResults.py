'''
The results dict of every design-mode rotor model.

_design_results  integrates the radial loads (dCT, dCQ) into CT, CQ, T, Q, P,
                 the figure of merit and the propeller coefficients, keeps
                 the radial distributions, and prints the summary when
                 verbose. A model that computes its own loads passes them in
                 (loads=...); see MomentumProfile.py.

Overview in Aerodynamics.py, section 5.
'''
import warnings
import numpy as np

from MomentumCode import FigureOfMerit
from Common.Numerics import _trapz
from Airfoil.SectionLookup import ExtensionNote
from Rotor.ModelNames import DESIGN_MODELS
from Rotor.BladeElements import _reynolds, _axial_section


# ------------------------------------------------------------------------------
# Blade geometry and section loads
# ------------------------------------------------------------------------------
def _design_results(method, W, R, rho, a_sound, N, b, theta, V, lam, F, airfoil, verbose,
                    mu_air=None, loads=None, notes=()):
    '''
    Integrate the radial loads and build the design mode results dict.
    loads = (phi, alpha, Cl, Cd, dCT, dCQ) for a model that computes its own
    loads (default: blade element theory at the inflow lam, with a log note
    when a polar table is continued past an end without a stall, see
    ExtensionNote); notes: extra lines for the printout.
    '''
    x = b['x']
    th = np.deg2rad(theta) + b['twist']
    A, WR = np.pi * R ** 2, W * R
    re1, tabulated = _reynolds(airfoil, rho, WR, b['chord'], mu_air)
    if loads is None:
        loads = _axial_section(lam, x, th, b['sigma_r'], airfoil, re1 if tabulated else None)
        ExtensionNote(airfoil, loads[1], re1 * np.sqrt(x ** 2 + lam ** 2) if tabulated else None,
                      'Rotor: ')
    phi, alpha, Cl, Cd, dCT, dCQ = loads
    Re_r = re1 * np.sqrt(x ** 2 + lam ** 2)
    CT, CQ = _trapz(dCT, x), _trapz(dCQ, x)
    T, Q = CT * rho * A * WR ** 2, CQ * rho * A * WR ** 2 * R
    P = Q * W
    n_rps, D = W / (2.0 * np.pi), 2.0 * R
    x0 = x[0]
    M_tip = WR / a_sound
    if M_tip > 0.7:
        warnings.warn('Rotor: tip Mach number %.2f, compressibility is not modelled' % M_tip)

    res = dict(method=method, theta=theta,
               theta_75=theta + np.degrees(np.interp(0.75, x, b['twist'])),
               V=V, W=W, rpm=W * 60.0 / (2.0 * np.pi), R=R, N=int(N),
               CT=CT, CQ=CQ, CP=CQ, CL=0.0, CM=0.0, CX=0.0, CY=0.0,
               T=T, Q=Q, P=P, sigma=b['sigma'], CT_sigma=CT / b['sigma'],
               FM=FigureOfMerit(CT, CQ) if (V == 0 and CT > 0 and CQ > 0) else np.nan,
               eta=T * V / P if (V > 0 and P > 0 and T > 0) else np.nan,
               J=V / (n_rps * D), kT=T / (rho * n_rps ** 2 * D ** 4),
               kQ=Q / (rho * n_rps ** 2 * D ** 5), kP=P / (rho * n_rps ** 3 * D ** 5),
               lam_c=V / WR, lam_mean=2.0 * _trapz(lam * x, x) / (1.0 - x0 ** 2),
               M_tip=M_tip, tip_speed=WR,
               r=b['r'], x=x, lam_r=lam, alpha_r=np.degrees(alpha), phi_r=np.degrees(phi),
               Cl_r=Cl, Cd_r=Cd, dCT=dCT, dCQ=dCQ, F=F,
               Re_r=Re_r, Re_75=float(np.interp(0.75, x, Re_r)), airfoil=airfoil.get('name', ''))

    if verbose:
        print('Rotor design mode, %s (axial flow)' % DESIGN_MODELS[method])
        print('  R = %.4f m   N = %d   sigma = %.4f   rpm = %.0f   tip speed = %.1f m/s   M_tip = %.3f'
              % (R, N, b['sigma'], res['rpm'], WR, M_tip))
        print('  theta0 = %.3f deg (theta_75 = %.3f deg)   V = %.2f m/s   lam_c = %.5f   mean inflow = %.5f'
              % (theta, res['theta_75'], V, res['lam_c'], res['lam_mean']))
        print('  CT = %.6f   CQ = %.7f   CT/sigma = %.4f   FM = %.4f   eta = %.4f'
              % (CT, CQ, res['CT_sigma'], res['FM'], res['eta']))
        print('  T = %.3f N   Q = %.4f N m   P = %.2f W'
              % (T, Q, P))
        print('  propeller coefficients: J = %.4f   kT = %.5f   kQ = %.6f   kP = %.5f'
              % (res['J'], res['kT'], res['kQ'], res['kP']))
        print('  blade Reynolds number: %.3g at the root cutout, %.3g at 0.75 R, %.3g at the tip'
              % (Re_r[0], res['Re_75'], Re_r[-1]))
        for line in notes:
            print('  ' + line)
        if tabulated:
            print('  airfoil "%s": tabulated polars at Re = %s%s'
                  % (airfoil['name'], ', '.join('%.3g' % v for v in airfoil['Re']),
                     '' if airfoil['Re'][0] * 0.999 <= res['Re_75'] <= airfoil['Re'][-1] * 1.001
                     else '  (NOTE: the blade is outside this range; the nearest polar is used)'))
    return res

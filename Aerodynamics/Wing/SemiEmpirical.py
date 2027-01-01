'''
Closed-form (semi-empirical) wing estimates: DATCOM / Helmbold lift slope,
Nita-Scholz span efficiency, Schrenk lift distribution. Handles sweep, and
is quick (method 'semi_empirical').

_semi_empirical  any planform (as its equivalent trapezoid)
SemiEmpirical    the single-trapezoid call

It returns the "linear solution" dict described in the comment below.
Overview in Aerodynamics.py, section 4.
'''
import numpy as np

from Airfoil.SectionLookup import _section
from Wing.Planform import Trapezoid


# ------------------------------------------------------------------------------
# Wing methods
#
# Every method returns the same "linear solution" dict:
#   CL0, CLa          CL = CL0 + CLa * alpha            (alpha in rad)
#   CDi_coef          CDi = c0 + c1 * alpha + c2 * alpha^2
#   e                 span efficiency CLa^2 / (pi AR c2)
#   x_ac, Cm_ac       aerodynamic centre from root LE [m], Cm about it (ref MAC)
#   y, c              spanwise stations on the right half [m] and local chord
#   cl0, cla          local cl = cl0 + cla * alpha at those stations
# ------------------------------------------------------------------------------
def _semi_empirical(p, airfoil=None, M=0.0, Re=None, n=50):
    '''
    (p = Planform(...); see SemiEmpirical for the single-trapezoid call. A
    wing with several sections is treated as its equivalent trapezoid: same
    area and span, taper = tip / root chord, area-weighted sweep and dihedral,
    chord-weighted mean twist.)
    Closed-form estimates:
    * lift slope (DATCOM / Helmbold, as in Raymer):
        CLa = 2 pi A / (2 + sqrt(4 + (A beta/eta)^2 (1 + tan^2 L_c/2 / beta^2)))
        eta = a0 / (2 pi). Dihedral: S and b are projected, so the formula
        is applied to the unfolded wing, A = AR / cos(dihedral), and the
        result multiplied by cos(dihedral)
    * zero-lift angle: airfoil alpha_L0 minus the chord-weighted mean twist
        twist (1 + 2 lmb) / (3 (1 + lmb))
    * span efficiency (Nita & Scholz 2012, wing alone):
        e = 1 / (1 + f(lmb - dlmb) AR),  dlmb = -0.357 + 0.45 exp(-0.0375 L_c/4)
        f(x) = 0.0524 x^4 - 0.15 x^3 + 0.1659 x^2 - 0.0706 x + 0.0119
    * Cm_ac = Cm0 AR cos^2 L_c/4 / (AR + 2 cos L_c/4), x_ac at quarter MAC
    * spanwise lift: Schrenk approximation (mean of the planform and the
      elliptic chord); the twist only shifts it uniformly
    n : number of spanwise stations on one half (for the distribution)
    '''
    S, b, lmb = p['S'], p['b'], p['lmb']
    a0, aL0, Cm0, _ = _section(airfoil, Re)
    beta = np.sqrt(1.0 - M ** 2)
    eta = a0 / (2.0 * np.pi)
    AR = p['AR']
    tan_c2 = p['tan_sweep'](0.5)
    tan_c4 = p['tan_sweep'](0.25)

    cos_d = np.cos(np.deg2rad(p['dihedral']))
    A_u = AR / cos_d                              # unfolded aspect ratio
    CLa = cos_d * 2.0 * np.pi * A_u / (2.0 + np.sqrt(4.0 + (A_u * beta / eta) ** 2
                                                     * (1.0 + tan_c2 ** 2 / beta ** 2)))
    eps_mean = p['eps_mean']                      # = twist (1 + 2 lmb) / (3 (1 + lmb)) for one trapezoid
    CL0 = -CLa * (aL0 - eps_mean)

    L_c4 = np.degrees(np.arctan(abs(tan_c4)))
    x = lmb - (-0.357 + 0.45 * np.exp(-0.0375 * L_c4))
    f = 0.0524 * x ** 4 - 0.15 * x ** 3 + 0.1659 * x ** 2 - 0.0706 * x + 0.0119
    e = 1.0 / (1.0 + f * AR)
    k = np.pi * AR * e
    CDi_coef = (CL0 ** 2 / k, 2.0 * CL0 * CLa / k, CLa ** 2 / k)

    cos_c4 = np.cos(np.arctan(tan_c4))
    Cm_ac = Cm0 * AR * cos_c4 ** 2 / (AR + 2.0 * cos_c4)

    # Schrenk: c_s = (c + c_elliptic) / 2, local cl = CL c_s / c
    y = np.linspace(0.0, 0.5 * b, int(n))
    c = np.interp(y, p['y'], p['c'])
    c_ell = 4.0 * S / (np.pi * b) * np.sqrt(np.clip(1.0 - (2.0 * y / b) ** 2, 0.0, None))
    ratio = 0.5 * (c + c_ell) / c
    return dict(CL0=CL0, CLa=CLa, CDi_coef=CDi_coef, e=e,
                x_ac=p['x_le_mac'] + 0.25 * p['MAC'], Cm_ac=Cm_ac,
                y=y, c=c, cl0=CL0 * ratio, cla=CLa * ratio)


def SemiEmpirical(S, b, lmb, sweep=0.0, dihedral=0.0, twist=0.0, airfoil=None,
                  M=0.0, Re=None, n=50):
    '''Closed-form estimates (_semi_empirical) for a single-trapezoid wing.'''
    return _semi_empirical(Trapezoid(S, b, lmb, sweep, dihedral, twist), airfoil=airfoil, M=M, Re=Re, n=n)

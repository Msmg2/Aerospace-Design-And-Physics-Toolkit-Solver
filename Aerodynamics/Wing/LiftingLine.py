'''
Prandtl lifting line, solved with the symmetric Glauert series. Straight
wings with taper and twist; sweep and dihedral are ignored (method
'lifting_line').

_lifting_line  any planform (Planform.py)
LiftingLine    the single-trapezoid call (S, b, taper, ...)

It returns the "linear solution" dict described in the comment below, like
every linear wing method. NonlinearLiftingLine.py solves the same equation
on the same stations with the airfoil's own lift curve.
Overview in Aerodynamics.py, section 4.
'''
import warnings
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
def _lifting_line(p, airfoil=None, M=0.0, Re=None, n=50):
    '''
    (p = Planform(...); see LiftingLine for the single-trapezoid call.)
    Prandtl lifting line, solved with the symmetric Glauert series
        Gamma(theta) = 2 b V SUM A_k sin(k theta),  k = 1, 3, 5, ...
        y = (b/2) cos(theta)

    Model assumptions
    -----------------
    * straight lifting line: sweep and dihedral are ignored (warning)
    * section lift slope a0 / beta (Prandtl-Glauert)
    * aerodynamic centre at the quarter of the MAC; Cm_ac = airfoil Cm0
    n : number of spanwise stations on one half (= number of harmonics)
    '''
    if np.any(p['x_le'] != 0.0) or np.any(p['z'] != 0.0):
        warnings.warn('LiftingLine: sweep and dihedral are ignored by the lifting '
                      'line; use method="vlm" or "semi_empirical" for them')
    a0, aL0, Cm0, _ = _section(airfoil, Re)
    a = a0 / np.sqrt(1.0 - M ** 2)
    AR, b = p['AR'], p['b']

    k = np.arange(1, int(n) + 1)
    theta = k * np.pi / (2.0 * n)                 # (0, pi/2], pi/2 is the root
    y = 0.5 * b * np.cos(theta)
    c = np.interp(y, p['y'], p['c'])              # piecewise linear chord
    eps = np.interp(y, p['y'], p['twist'])        # local twist [rad]
    nn = 2 * k - 1                                # odd harmonics (symmetric load)

    # monoplane equation:  SUM A_n sin(n th) (1 + n mu / sin th) = mu (alpha + eps - aL0)
    mu = a * c / (4.0 * b)
    sin_nt = np.sin(np.outer(theta, nn))
    mat = sin_nt * (1.0 + np.outer(mu / np.sin(theta), nn))
    A_a = np.linalg.solve(mat, mu)                # per rad of alpha
    A_0 = np.linalg.solve(mat, mu * (eps - aL0))  # at alpha = 0

    CL0, CLa = np.pi * AR * A_0[0], np.pi * AR * A_a[0]
    CDi_coef = (np.pi * AR * np.sum(nn * A_0 ** 2),
                2.0 * np.pi * AR * np.sum(nn * A_0 * A_a),
                np.pi * AR * np.sum(nn * A_a ** 2))

    # local cl = 2 Gamma / (V c)
    cl0 = 4.0 * b * (sin_nt @ A_0) / c
    cla = 4.0 * b * (sin_nt @ A_a) / c
    order = np.argsort(y)                         # root -> tip
    return dict(CL0=CL0, CLa=CLa, CDi_coef=CDi_coef,
                e=CLa ** 2 / (np.pi * AR * CDi_coef[2]),
                x_ac=p['x_le_mac'] + 0.25 * p['MAC'], Cm_ac=Cm0,
                y=y[order], c=c[order], cl0=cl0[order], cla=cla[order])


def LiftingLine(S, b, lmb, sweep=0.0, dihedral=0.0, twist=0.0, airfoil=None,
                M=0.0, Re=None, n=50):
    '''Lifting line (_lifting_line) for a single-trapezoid wing: S, b of both sides, taper lmb.'''
    return _lifting_line(Trapezoid(S, b, lmb, sweep, dihedral, twist), airfoil=airfoil, M=M, Re=Re, n=n)

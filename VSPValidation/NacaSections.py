'''
The airfoils of the validation: NACA four-digit sections, the same in both programs.

AIRFOILS              the codes, chosen by the owner: two symmetric, four with camber
PLAIN, CAMBERED       the two kinds
numbers(code)         camber, its position and the thickness, as parts of the chord
name(code)            'NACA 2412'
surfaces(code)        the upper and the lower surface
line(code, m)         the camber line as OpenVSP divides it into m panels
thin_airfoil(x, z)    zero-lift angle and Cm0 of a line, by thin airfoil theory
panel_zero_lift(code, m)  zero-lift angle of the line cut into m panels, which is what a lattice with so
                      many panels sees: with 8 panels 0.4 deg less than the whole line of a NACA 4212
angles(code)          the two angles of attack a wing is run at: SET.ALPHAS from the zero-lift angle
properties(code)      what ADAPTS is given for the section, and the same numbers of the
                      NACA mean line of the textbook

One airfoil, two camber lines. The mean line of a NACA section is the line the thickness
is put on at right angles. OpenVSP does not use it: it divides the upper and the lower
surface into equal steps along the surface and joins the middle of each pair of points.
On a thin section this is the same line. On a section 12 % thick its zero-lift angle is
1 to 2 % larger. ADAPTS knows a section only by its zero-lift angle and Cm0, so it is
given those of the line OpenVSP uses; otherwise two different lines would be compared.
line() repeats OpenVSP's points within 0.005 % of the chord for all six airfoils.

Overview in VSPValidation.py.
'''
from functools import lru_cache

import numpy as np

import VspSettings as SET

AIRFOILS = ('0010', '0012', '2412', '4212', '2410', '4210')
PLAIN = tuple(c for c in AIRFOILS if c.startswith('00'))
CAMBERED = tuple(c for c in AIRFOILS if c not in PLAIN)
FINE = 4000                                                # panels that stand for the whole line


def numbers(code):
    '''(camber, position of the camber, thickness), parts of the chord'''
    return int(code[0]) / 100.0, int(code[1]) / 10.0, int(code[2:]) / 100.0


def name(code):
    return 'NACA %s' % code


def _mean_line(x, m, p):
    '''height and slope of the NACA mean line'''
    if m == 0.0:
        return 0.0 * x, 0.0 * x
    front, k = x < p, np.where(x < p, m / p ** 2, m / (1.0 - p) ** 2)
    return k * (np.where(front, 0.0, 1.0 - 2.0 * p) + 2.0 * p * x - x * x), 2.0 * k * (p - x)


def surfaces(code, n=40001):
    '''((x, z) of the upper surface, (x, z) of the lower one) from the nose to the trailing edge.'''
    m, p, t = numbers(code)
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n)))
    half = 5.0 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - 0.1015 * x ** 4)
    z, slope = _mean_line(x, m, p)
    a = np.arctan(slope)
    return (x - half * np.sin(a), z + half * np.cos(a)), (x + half * np.sin(a), z - half * np.cos(a))


@lru_cache(maxsize=None)
def line(code, m):
    '''(x, z) of the m + 1 points of the camber line in OpenVSP: equal steps along each surface, joined in the middle.'''
    ends = []
    for x, z in surfaces(code):
        s = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(z)))])
        at = np.linspace(0.0, s[-1], m + 1)
        ends.append(np.stack([np.interp(at, s, x), np.interp(at, s, z)]))
    x, z = 0.5 * (ends[0] + ends[1])
    return x, z


def thin_airfoil(slope, n=20000):
    '''(zero-lift angle [deg], Cm about the quarter chord) of a line; slope: a function of the chord fraction.'''
    th = (np.arange(n) + 0.5) * np.pi / n                  # x = (1 - cos th) / 2
    s = slope(0.5 * (1.0 - np.cos(th)))
    A0 = -np.mean(s)                                       # at zero angle of attack
    A1, A2 = (2.0 * np.mean(s * np.cos(k * th)) for k in (1, 2))
    return float(np.degrees(-(A0 + 0.5 * A1))), float(-0.25 * np.pi * (A1 - A2))


@lru_cache(maxsize=None)
def properties(code):
    '''
    dict(name, camber, at, tc, alpha_L0 [deg], Cm0: of the line OpenVSP uses, given to
    ADAPTS; mean_alpha_L0, mean_Cm0: of the NACA mean line).
    '''
    m, p, t = numbers(code)
    if m == 0.0:
        own = mean = (0.0, 0.0)
    else:
        x, z = line(code, FINE)
        own = thin_airfoil(lambda q: np.interp(q, 0.5 * (x[1:] + x[:-1]), np.diff(z) / np.diff(x)))
        mean = thin_airfoil(lambda q: _mean_line(q, m, p)[1])
    return dict(name=name(code), camber=m, at=p, tc=t, alpha_L0=own[0], Cm0=own[1], mean_alpha_L0=mean[0], mean_Cm0=mean[1])


@lru_cache(maxsize=None)
def panel_zero_lift(code, m):
    '''
    Zero-lift angle [deg] of the camber line in m straight panels, each with its vortex at 1/4 and its
    control point at 3/4 of its length. It goes to alpha_L0 of properties(code) only as 1 / m.
    '''
    q = np.stack(line(code, m), axis=1)
    d = np.diff(q, axis=0)
    vortex, point = q[:-1] + 0.25 * d, q[:-1] + 0.75 * d
    normal = np.stack([-d[:, 1], d[:, 0]], axis=1) / np.hypot(d[:, 0], d[:, 1])[:, None]
    r = point[:, None] - vortex[None]
    w = (r[..., 1] * normal[:, None, 0] - r[..., 0] * normal[:, None, 1]) / (2.0 * np.pi * np.sum(r * r, axis=2))
    along, up = (np.sum(np.linalg.solve(w, -normal[:, i])) for i in (0, 1))      # circulation in air along the chord, and across it
    return float(np.degrees(-np.arctan(along / up)))


def angles(code):
    '''
    The two angles of attack [deg] of a wing with this airfoil. ADAPTS's lattice is linear;
    VSPAERO's lift is not quite, on a wing with dihedral. Every wing is run around the
    angle at which its airfoil has no lift, so that all airfoils are compared in the same
    state (WingCases.CURVE_STUDY shows the difference it makes).
    '''
    return tuple(a + properties(code)['alpha_L0'] for a in SET.ALPHAS)

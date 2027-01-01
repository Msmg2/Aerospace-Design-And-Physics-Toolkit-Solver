'''
Wing planform geometry.

Planform        any number of straight-tapered sections, given at the
                breakpoints of one side: area, span, AR, MAC, sweep lines,
                dihedral, mean twist
Trapezoid       a single-trapezoid wing (S, b, taper, sweep, dihedral, twist)
_section_tan_d  dihedral slope of the section at a spanwise position (VLM)

Coordinate frame: origin at the leading edge of the root chord, x aft, y
right, z up. Overview in Aerodynamics.py, section 4.
'''
import numpy as np


# ------------------------------------------------------------------------------
# Planform and parasite drag
# ------------------------------------------------------------------------------
def Planform(y, c, x_le=None, z=None, twist=None):
    '''
    Planform of a symmetric wing with any number of straight-tapered
    sections, given at the section breakpoints of ONE side (root first):

    y     : spanwise positions [m], from 0 at the root to b/2 at the tip
    c     : chord at each breakpoint [m]
    x_le  : leading edge position [m] (default 0: unswept leading edge)
    z     : height [m] (default 0: no dihedral)
    twist : twist relative to the root [deg] (default 0), linear in between
    (c, x_le, z and twist: one value per position in y)

    A single trapezoid has two breakpoints (see Trapezoid). Returns a dict
    with the breakpoint arrays (twist in rad) and, for BOTH sides together:
    S, b, AR, c_root, c_tip, lmb = c_tip / c_root, MAC, y_mac, x_le_mac,
    tan_sweep(frac) (area-weighted sweep of the line at a chord fraction),
    dihedral [deg] (area-weighted), eps_mean (chord-weighted mean twist [rad]),
    tan_d (dihedral slope of each section).
    '''
    y = np.asarray(y, dtype=float)
    c = np.asarray(c, dtype=float)
    if y.size < 2 or y.size != c.size or y[0] != 0.0 or np.any(np.diff(y) <= 0.0):
        raise ValueError('Planform: y must start at 0 and increase, with one chord per station')
    if np.any(c <= 0.0):
        raise ValueError('Planform: every chord must be positive')
    x_le = np.zeros_like(y) if x_le is None else np.asarray(x_le, dtype=float)
    z = np.zeros_like(y) if z is None else np.asarray(z, dtype=float)
    eps = np.deg2rad(np.zeros_like(y) if twist is None else np.asarray(twist, dtype=float))
    for key, arr in (('x_le', x_le), ('z', z), ('twist', eps)):
        if arr.shape != y.shape:
            raise ValueError('Planform: %s needs one value per station (%d), not shape %s'
                             % (key, y.size, arr.shape))

    span = np.diff(y)                             # of each section, one side
    ca, cb = c[:-1], c[1:]
    S_k = 0.5 * (ca + cb) * span
    S, b = 2.0 * np.sum(S_k), 2.0 * y[-1]
    MAC = 2.0 / S * np.sum(span * (ca ** 2 + ca * cb + cb ** 2) / 3.0)
    y_mac = 2.0 / S * np.sum(span * (y[:-1] * (ca + cb) / 2.0 + span * (ca + 2.0 * cb) / 6.0))

    def mean(fa, fb):                             # 2/S INT f c dy for a piecewise linear f
        return 2.0 / S * np.sum(span * (fa * ca / 3.0 + fa * cb / 6.0 + fb * ca / 6.0 + fb * cb / 3.0))

    tan_le_k = np.diff(x_le) / span
    tan_d_k = np.diff(z) / span

    def tan_sweep(frac):
        # sweep of the line at a fraction frac of the local chord
        return np.sum(S_k * (tan_le_k + frac * (cb - ca) / span)) / np.sum(S_k)

    return dict(y=y, c=c, x_le=x_le, z=z, twist=eps, S=S, b=b, AR=b ** 2 / S,
                c_root=c[0], c_tip=c[-1], lmb=c[-1] / c[0], MAC=MAC, y_mac=y_mac,
                x_le_mac=mean(x_le[:-1], x_le[1:]), tan_sweep=tan_sweep,
                dihedral=np.degrees(np.arctan(np.sum(S_k * tan_d_k) / np.sum(S_k))),
                eps_mean=mean(eps[:-1], eps[1:]), tan_d=tan_d_k, sections=y.size - 1)


def Trapezoid(S, b, lmb, sweep=0.0, dihedral=0.0, twist=0.0):
    '''
    Planform of a single-trapezoid wing: area S and span b of both sides,
    taper ratio lmb, leading edge sweep, dihedral and tip twist [deg].
    '''
    c_root = 2.0 * S / (b * (1.0 + lmb))
    half = 0.5 * b
    return Planform([0.0, half], [c_root, lmb * c_root],
                    [0.0, half * np.tan(np.deg2rad(sweep))],
                    [0.0, half * np.tan(np.deg2rad(dihedral))], [0.0, twist])


def _section_tan_d(p, y):
    '''dihedral slope dz/dy of the section that holds the spanwise positions |y|'''
    i = np.clip(np.searchsorted(p['y'], np.abs(y), side='right') - 1, 0, p['sections'] - 1)
    return p['tan_d'][i]

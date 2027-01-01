'''
Cambered wings, compared on their own.

ADAPTS gives a cambered wing its camber as one number, the zero-lift angle of the
section: every panel is tilted by it, however many panels there are. VSPAERO bends
the panels along the mean line, so its camber depends on the number of chordwise
panels. Its lift and moment are therefore carried on to infinitely many panels
(they change in proportion to 1 / m) before they are compared.

camber_lattice(case, n, m)  a vortex lattice like ADAPTS's (the same layout, and
                            ADAPTS's own vortex segments), but with the camber line of
                            OpenVSP on every panel: it shows what the one number
                            leaves out
limit(m, values)            the value at infinitely many panels
compare(case, done, n, ms)  one cambered wing: ADAPTS, VSPAERO and that lattice

Overview in VSPValidation.py.
'''
import numpy as np

import AdaptsRun                                           # (puts ADAPTS's Aerodynamics folder on the path)
import VspRun
from NacaSections import line
from Wing.VortexLattice import _segment


def camber_lattice(case, n, m):
    '''
    (CL0, Cm_ac) of a wing without dihedral, at Mach 0, with n uniform strips on one
    side and the m panels of OpenVSP's camber line, each with its own slope (bound
    vortex at 1/4, control point at 3/4 of a panel). None for other wings.
    '''
    if any(case['z']) or case['mach']:
        return None, None
    y, c, x_le, twist = (np.asarray(case[k], dtype=float) for k in ('y', 'c', 'x_le', 'twist'))
    half = y[-1]
    ye = np.linspace(-half, half, 2 * n + 1)
    ym = 0.5 * (ye[:-1] + ye[1:])
    xl, zl = line(case['airfoil'], m)
    dx = np.diff(xl)

    def points(xi, yy):
        a = np.abs(yy)
        x = np.interp(a, y, x_le) + xi[:, None] * np.interp(a, y, c)
        return np.stack([x, np.broadcast_to(yy, x.shape), np.zeros_like(x)], axis=-1).reshape(-1, 3)
    front, back = xl[:-1] + 0.25 * dx, xl[:-1] + 0.75 * dx
    A, B, P = points(front, ye[:-1]), points(front, ye[1:]), points(back, ym)
    far, tol = np.array([1e6 * half, 0.0, 0.0]), 1e-9 * half
    w = (_segment(P, A + far, A, tol) + _segment(P, A, B, tol) + _segment(P, B, B + far, tol))
    tilt = (np.radians(np.interp(np.abs(ym), y, twist)) - np.arctan(np.diff(zl) / dx)[:, None]).ravel()
    aic = w[:, :, 0] * np.sin(tilt)[:, None] + w[:, :, 2] * np.cos(tilt)[:, None]
    G = np.linalg.solve(aic, -np.stack([np.sin(tilt), np.cos(tilt)], axis=1))
    S = np.sum((c[:-1] + c[1:]) * np.diff(y))
    mac = 2.0 / S * np.sum(np.diff(y) * (c[:-1] ** 2 + c[:-1] * c[1:] + c[1:] ** 2) / 3.0)
    lift = 2.0 * G * (B - A)[:, 1:2] / S                   # of every panel: at zero angle, per rad
    x = 0.5 * (A[:, :1] + B[:, :1])
    (CL0, CLa), (Cm0, Cma) = lift.sum(axis=0), -(lift * x).sum(axis=0) / mac
    return float(CL0), float(Cm0 - Cma / CLa * CL0)


def limit(m, values):
    '''The value at infinitely many chordwise panels, from the two finest meshes (error in proportion to 1/m).'''
    (m1, m2), (v1, v2) = m[-2:], values[-2:]
    return v2 + (v2 - v1) * m1 / (m2 - m1)


def compare(case, done, n, ms):
    '''
    One wing with one cambered airfoil. done: VspRun.run_sizes of its meshes (n strips, the
    chordwise panels ms). Returns dict(case, airfoil, label, n, m, adapts, vsp = dict(CL0,
    Cm_ac: a value per mesh, None where VSPAERO is not accepted), lattice = the
    same from camber_lattice (None where it cannot be used), limits, sizes, diff = ADAPTS against VSPAERO's limit
    and lattice_diff = ADAPTS against that of camber_lattice, both relative).
    '''
    ours = AdaptsRun.wing_numbers(case, n, ms[-1])
    keep = ('CL0', 'CLa', 'x_ac', 'Cm_ac')
    own = list(zip(*(camber_lattice(case, n, m) for m in ms)))
    vsp = dict(CL0=[a and a['CL0'] for a, _, _ in done], Cm_ac=[b and b['Cm_ac'] for _, b, _ in done])
    lattice = dict(CL0=list(own[0]), Cm_ac=list(own[1]))
    limits = {k: {q: limit(ms, v[q]) if None not in v[q][-2:] else None for q in v}
              for k, v in (('vsp', vsp), ('lattice', lattice))}
    return dict(case=case['wing'], airfoil=case['airfoil'], label=case['label'], n=n, m=list(ms), adapts={q: ours[q] for q in keep}, vsp=vsp, lattice=lattice,
                limits=limits, sizes=[VspRun.short(r) for _, _, r in done],
                diff={q: ours[q] / v - 1.0 for q, v in limits['vsp'].items() if v is not None},
                lattice_diff={q: ours[q] / v - 1.0 for q, v in limits['lattice'].items() if v is not None})

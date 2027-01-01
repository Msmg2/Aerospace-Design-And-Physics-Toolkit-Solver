'''
A vortex lattice of a whole aircraft with deflected controls: the second opinion on
VSPAERO's controls.

ADAPTS has no lattice with controls: it takes their effectiveness from a chart. So a large
difference does not say which program is right. This lattice does. It is made of ADAPTS's own
vortex segments (Wing.VortexLattice), and has the panels of the case in OpenVSP; every
surface feels all the others.

derivatives(case, controls, m)   the control derivatives, with the names and the axes of
                                 ControlRun.derivatives

* horseshoe vortices, bound at 1/4 and control point at 3/4 of a panel, trailing legs
  along x to infinity
* a control turns the normals of its panels about its own hinge line; the panels stay where
  they are (VSPAERO does the same). On a tapered surface the hinge line is swept, and the
  angle in the direction of flight is smaller by the cosine of its sweep
* camber: the slope of OpenVSP's camber line on every panel
* force: density x circulation x (air velocity x vortex), with the air velocity that all the
  other vortices make there, on the bound vortices and on the legs as far as the
  trailing edge. This holds the induced drag, which makes the yaw of the ailerons.

Overview in VSPValidation.py.
'''
import numpy as np

import AdaptsRun                                           # noqa: F401  (puts ADAPTS's Aerodynamics folder on the path)
from AircraftCases import STRIPS, parts, ref
from NacaSections import line
from Wing.VortexLattice import _segment

STEP = 1e-3                                                # [rad] deflection of the central difference
FAR = 1e4                                                  # [m] length of the trailing legs
X = np.array([1.0, 0.0, 0.0])


def _surface(s, m, hinges=()):
    '''
    The panels of one surface, rows from the leading edge, columns along the span: m equal
    ones, cut at the hinge lines (chord fractions) as OpenVSP cuts them. Bound
    vortex ends A, B, control points P, normals n, slope of the camber line, leading and
    trailing edge (nose, T) of every strip edge, and where the panel lies (chord fraction, span fraction, side).
    '''
    strips, fin = STRIPS[s['kind']], s['kind'] == 'vtail'
    f = np.linspace(0.0 if fin else -1.0, 1.0, strips * (1 if fin else 2) + 1)      # strip edges, parts of the half span
    fm = 0.5 * (f[:-1] + f[1:])

    def point(xi, g):
        u = np.abs(g)
        c, x, z = (s[k][0] + u * (s[k][1] - s[k][0]) for k in ('c', 'x_le', 'z'))
        y = g * s['y'][1]
        y, z = (0.0 * y, y) if fin else (y, z)
        return np.stack([s['at'][0] + x + xi * c, y, s['at'][1] + z], axis=-1)
    edge = np.arange(m + 1) / m
    edge = np.sort(np.concatenate([edge, [h for h in set(hinges) if np.min(np.abs(edge - h)) > 1e-6]]))
    size, middle = np.diff(edge), 0.5 * (edge[1:] + edge[:-1])
    A, B, P = (np.stack([point(e + d * w, g) for e, w in zip(edge, size)]) for d, g in ((0.25, f[:-1]), (0.25, f[1:]), (0.75, fm)))
    across = B[0] - A[0]
    n = np.stack([0.0 * across[:, 0], -across[:, 2], across[:, 1]], axis=-1)
    n /= np.linalg.norm(n, axis=-1)[:, None]
    if fin:
        n = -n                                             # (lift of a fin: to the right)
    xl, zl = line(s['airfoil'], m)
    camber = np.broadcast_to(-np.arctan(np.diff(zl) / np.diff(xl))[(middle * m).astype(int), None], (middle.size, fm.size))
    return dict(A=A, B=B, P=P, n=np.broadcast_to(n, P.shape), camber=camber, nose=point(0.0, f), T=point(1.0, f), xi=middle[:, None] + 0.0 * fm, span=np.abs(fm),
                side=np.sign(fm))


def _velocity(at, S):
    '''Velocity at the points from every horseshoe with unit strength: (points, horseshoes, 3).'''
    A, B = (np.concatenate([s[k].reshape(-1, 3) for s in S]) for k in ('A', 'B'))
    tol = 1e-9
    return _segment(at, A + FAR * X, A, tol) + _segment(at, A, B, tol) + _segment(at, B, B + FAR * X, tol)


def _legs(s):
    '''Middle and length of the pieces of the trailing legs on the surface: (rows, strip edges, ...).'''
    start = np.concatenate([s['A'], s['B'][:, -1:]], axis=1)
    end = np.concatenate([start[1:], s['T'][None]])
    return 0.5 * (start + end), (end - start)[..., 0]


def derivatives(case, controls, m):
    '''
    {name: dict(CL, CY, Cl, Cm, Cn)} per rad of every control, in stability axes. controls:
    from ControlCases.py; m: chordwise panels.
    '''
    R = ref(case)
    names, S = zip(*[(n, _surface(s, m, [1.0 - c['cf'] for c in controls if c['surface'] == n])) for n, s in parts(case)])
    a, cg = np.radians(case['alpha']), np.asarray(case['cg'], dtype=float)
    air = np.array([np.cos(a), 0.0, np.sin(a)])
    P, n = (np.concatenate([s[k].reshape(-1, 3) for s in S]) for k in ('P', 'n'))
    camber = np.concatenate([s['camber'].ravel() for s in S])
    turn = np.zeros((len(controls), camber.size, 3))       # how one rad of a control changes the normal of a panel
    for i, c in enumerate(controls):
        rows = []
        for name, s in zip(names, S):
            on = (s['xi'] > 1.0 - c['cf']) & (s['span'] > c['span0']) & (s['span'] < c['span1'])
            side = -s['side'] if c['kind'] == 'ailerons' else np.ones_like(s['side'])      # (right aileron up)
            hinge = np.diff(s['nose'] + (1.0 - c['cf']) * (s['T'] - s['nose']), axis=0)
            hinge /= np.linalg.norm(hinge, axis=1)[:, None]
            t = np.cross(s['n'][0], hinge)
            t *= np.sign(t[:, :1])                         # (trailing edge down, or to the left on the fin: more lift)
            rows.append(((on * side * (name == c['surface']))[..., None] * t).reshape(-1, 3))
        turn[i] = np.concatenate(rows)

    w = _velocity(P, S)                                    # at the control points
    middle, lengths, where = [], [], []
    for s in S:
        middle.append((0.5 * (s['A'] + s['B'])).reshape(-1, 3))
    for s in S:
        q, d = _legs(s)
        middle.append(q.reshape(-1, 3))
        lengths.append(d)
        where.append(q.shape[:2])
    at = np.concatenate(middle)
    v = np.concatenate([_velocity(p, S) for p in np.array_split(at, 4)])
    bound = np.concatenate([(s['B'] - s['A']).reshape(-1, 3) for s in S])

    def coefficients(normal):
        '''force and moment coefficients (aircraft axes) with these normals of the panels'''
        G = np.linalg.solve(np.einsum('ijk,ik->ij', w, normal), -(normal @ air))
        legs, i = [], 0
        for s, d, shape in zip(S, lengths, where):         # the legs of neighbouring strips cancel in part
            g = np.cumsum(G[i:i + s['camber'].size].reshape(s['camber'].shape), axis=0)
            i += s['camber'].size
            zero = np.zeros((g.shape[0], 1))
            legs.append(((np.hstack([zero, g]) - np.hstack([g, zero])) * d).ravel())
        vortex = np.concatenate([G[:, None] * bound, np.concatenate(legs)[:, None] * X])
        F = 2.0 * np.cross(air + np.einsum('ijk,j->ik', v, G), vortex) / R['S']
        M = np.cross(at - cg, F)
        return np.concatenate([F.sum(axis=0), M.sum(axis=0) / np.array([R['b'], R['c'], R['b']])])

    out, n0 = {}, n * np.cos(camber)[:, None] + X * np.sin(camber)[:, None]
    for c, t in zip(controls, turn):
        d = (coefficients(n0 + STEP * t) - coefficients(n0 - STEP * t)) / (2.0 * STEP)
        Cl, Cn = -d[3], -d[5]                              # Nelson's signs, body axes
        out[c['name']] = dict(CL=float(d[2] * np.cos(a) - d[0] * np.sin(a)), CY=float(d[1]), Cl=float(Cl * np.cos(a) + Cn * np.sin(a)),
                              Cm=float(d[4]), Cn=float(Cn * np.cos(a) - Cl * np.sin(a)))
    return out

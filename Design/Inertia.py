'''
Moments of inertia of the whole aircraft, from the weight build-up.

Every placed component of Main.run_weight keeps the mass and the CG it has
there; its mass is spread over its own shape as a cloud of point masses:
    wing-like surface   thin plate: points over the planform of each side,
                        each carrying the area around it (chord x strip width)
    body of revolution  thin shell: rings along its axis, each point carrying
                        the skin area around it (radius x length)
    multicopter frame   arm tubes as rods (points along each tube, mass by
                        tube length), the two hub plates as discs (or the
                        H-frame rectangles), the standoffs on a ring between
                        the plates, the motor mounts at the arm tips; the part
                        masses come from MulticopterFrame.Weight
    rotor, point mass   one point at its position
Each cloud is then moved so that its centroid lies exactly at the CG the
weight build-up gives the component (the two differ a little, because the
build-up weights its parts -- ribs, beams, frames -- differently), and the
inertia about the aircraft CG is the sum over every point of
    m (|d|^2 1 - d d^T),   d = point - CG.

Axes and signs: Nelson's body axes, origin at the CG, x forward, y right,
z down. They differ from the aircraft frame (x aft, y right, z up) by a half
turn about y, so Ixx, Iyy, Izz and Ixz are the same numbers in both. The
products of inertia follow Nelson (no minus sign):
    Ixx = SUM m (y^2 + z^2)   Iyy = SUM m (x^2 + z^2)   Izz = SUM m (x^2 + y^2)
    Ixz = SUM m x z           (positive when the mass ahead of the CG sits low)

Typed values (aircraft['inertia'], see Main.INERTIA) replace the computed
ones one by one.

Not included: the blades' own inertia (each rotor is a point at its hub), the
spin of the rotors (gyroscopic terms) and the shape of the point masses.

Inertia(aircraft, T, weight)  -> dict, see its docstring
inertia_text(result)          -> the lines of the Weight & CG log
'''
import numpy as np

import Geometry as GEO
import MulticopterFrame as MF
from WeightEstimate import FuselageRadius

KEYS = ('Ixx', 'Iyy', 'Izz', 'Ixz')
LABELS = dict(Ixx='Ixx (roll)', Iyy='Iyy (pitch)', Izz='Izz (yaw)', Ixz='Ixz (product)')

# number of points of each shape (a few thousand in all: quick enough for the
# live preview, and within 0.1 % of the exact plate and shell values)
N_SPAN, N_CHORD = 24, 6           # per section of a surface side
N_RINGS, N_AROUND = 40, 12        # per body
N_ARM, N_PLATE_R, N_PLATE_T = 16, 8, 24


def _stations(n):
    '''
    n points across 0..1 for n equal strips: the strip middles, spread about
    0.5 by 1 / sqrt(1 - 1/n^2) so that their second moment is exactly that of
    the uniform strip (1/12), not 1/12 (1 - 1/n^2)
    '''
    f = (np.arange(n) + 0.5) / n
    return f if n < 2 else 0.5 + (f - 0.5) / np.sqrt(1.0 - 1.0 / n ** 2)


# ------------------------------------------------------------------------------
# Shapes, in the component's own axes: (points (n, 3), weights (n,))
# ------------------------------------------------------------------------------
def plate_cloud(s, n_span=N_SPAN, n_chord=N_CHORD):
    '''One side of a wing-like surface as a thin plate (weights: area).'''
    p = GEO.planform(s)
    pts, w = [], []
    f = _stations(n_span)
    g = _stations(n_chord)
    for k in range(len(p['y']) - 1):
        dy = p['y'][k + 1] - p['y'][k]
        y = p['y'][k] + f * dy
        c = p['c'][k] + f * (p['c'][k + 1] - p['c'][k])
        x_le = p['x_le'][k] + f * (p['x_le'][k + 1] - p['x_le'][k])
        z = p['z'][k] + f * (p['z'][k + 1] - p['z'][k])
        X = x_le[:, None] + g[None, :] * c[:, None]
        pts.append(np.stack([X.ravel(), np.repeat(y, n_chord), np.repeat(z, n_chord)], axis=-1))
        w.append(np.repeat(c * dy / (n_span * n_chord), n_chord))
    return np.vstack(pts), np.concatenate(w)


def shell_cloud(b, n_rings=N_RINGS, n_around=N_AROUND):
    '''A body of revolution as a thin shell (weights: skin area).'''
    x = (np.arange(n_rings) + 0.5) / n_rings * b['L']
    r, dr = FuselageRadius(x, b['L'], b['D'], b['Ln'], b['Lt'], b.get('lmb_t', 0.0),
                           b.get('nose', 'parabolic'))
    t = 2.0 * np.pi * (np.arange(n_around) + 0.5) / n_around
    pts = np.stack([np.repeat(x, n_around), np.outer(r, np.cos(t)).ravel(),
                    np.outer(r, np.sin(t)).ravel()], axis=-1)
    w = np.repeat(r * np.sqrt(1.0 + dr ** 2) * b['L'] / n_rings / n_around, n_around)
    return pts, w


def _disc(radius, z, n_r=N_PLATE_R, n_t=N_PLATE_T):
    '''points and area weights of a disc in the plane z'''
    rr = (np.arange(n_r) + 0.5) / n_r * radius
    t = 2.0 * np.pi * (np.arange(n_t) + 0.5) / n_t
    pts = np.stack([np.outer(rr, np.cos(t)).ravel(), np.outer(rr, np.sin(t)).ravel(),
                    np.full(n_r * n_t, z)], axis=-1)
    return pts, np.repeat(rr * (radius / n_r) * (2.0 * np.pi / n_t), n_t)


def _rectangle(lx, ly, z, n=N_PLATE_R):
    '''points and area weights of an lx by ly rectangle centred in the plane z'''
    u = ((np.arange(n) + 0.5) / n - 0.5)
    X, Y = np.meshgrid(u * lx, u * ly)
    return (np.stack([X.ravel(), Y.ravel(), np.full(n * n, z)], axis=-1),
            np.full(n * n, lx * ly / n ** 2))


def frame_cloud(frame):
    '''
    The multicopter frame (frame axes): arms, plates, standoffs and motor
    mounts, each part with its mass from MulticopterFrame.Weight. Returns
    (points, masses) -- real masses here, not just weights.
    '''
    lay = MF.Layout(frame)
    _, _, rows = MF.Weight(frame)
    part = {name.split(' (')[0]: m for name, m, _ in rows}
    pts, m = [], []

    def put(points, weights, mass):
        if mass > 0 and np.sum(weights) > 0:
            pts.append(points)
            m.append(weights / np.sum(weights) * mass)

    f = (np.arange(N_ARM) + 0.5) / N_ARM
    arm_pts = [a['start'] + np.outer(f, a['tip'] - a['start']) for a in lay['arms']]
    arm_w = [np.full(N_ARM, a['tube'] / N_ARM) for a in lay['arms']]
    put(np.vstack(arm_pts), np.concatenate(arm_w), part.get('arms', 0.0))

    plates, weights = [], []
    for z in (0.5 * frame['stack_h'], -0.5 * frame['stack_h']):
        if frame.get('layout', 'even') == 'h':
            q, w = _rectangle(frame['hub_d'], frame['h_width'], z)
        else:
            q, w = _disc(0.5 * frame['hub_d'], z)
        plates.append(q)
        weights.append(w)
    put(np.vstack(plates), np.concatenate(weights), part.get('hub plates', 0.0))

    n_st = max(int(frame.get('n_standoff', 0)), 1)
    t = 2.0 * np.pi * (np.arange(n_st) + 0.5) / n_st
    ring = 0.35 * frame['hub_d'] * np.stack([np.cos(t), np.sin(t), 0.0 * t], axis=-1)
    put(ring, np.ones(n_st), part.get('standoffs', 0.0))

    tips = np.array([a['tip'] for a in lay['arms']])
    put(tips, np.ones(len(tips)), part.get('motor mounts', 0.0))
    if not pts:
        return np.zeros((1, 3)), np.ones(1)
    return np.vstack(pts), np.concatenate(m)


# ------------------------------------------------------------------------------
# The whole aircraft
# ------------------------------------------------------------------------------
def _tensor(points, masses, centre):
    d = points - centre
    r2 = np.sum(d ** 2, axis=1)
    return np.einsum('i,jk->jk', masses * r2, np.eye(3)) - np.einsum('i,ij,ik->jk', masses, d, d)


def _nelson(J):
    '''Ixx, Iyy, Izz and the products Ixz, Ixy, Iyz (Nelson's sign, body axes) from the tensor J (aircraft frame)'''
    return dict(Ixx=float(J[0, 0]), Iyy=float(J[1, 1]), Izz=float(J[2, 2]),
                Ixz=float(-J[0, 2]) + 0.0, Ixy=float(J[0, 1]) + 0.0, Iyz=float(J[1, 2]) + 0.0)


def Inertia(aircraft, T, weight, override=None):
    '''
    Moments of inertia about the CG of the aircraft (Nelson's body axes).

    aircraft : the design in the current format (Main.upgrade)
    T        : Geometry.transforms of it
    weight   : Main.run_weight results (rows: every placed component with its
               mass and CG, mirror images included; CG; W)
    override : dict(Ixx, Iyy, Izz, Ixz) [kg m^2]; a value that is not None
               replaces the computed one (default: aircraft['inertia'])

    Returns
    -------
    dict: Ixx, Iyy, Izz, Ixz [kg m^2] (used: typed or computed),
          computed = the same four as computed, typed = [keys typed in],
          Ixy, Iyz (computed; zero for a symmetric aircraft),
          k = radii of gyration {Ixx: m, ...} of the values used,
          parts = [dict(component, mass, Ixx, Iyy, Izz, Ixz)] about the
                  aircraft CG (mirror images added to their component),
          W [kg], CG [m] (aircraft frame)
    '''
    ac = aircraft
    CG = np.asarray(weight['CG'], dtype=float)
    shapes = {}                                   # row name -> (component, points (aircraft), weights)

    def placed(name, comp_T, pts, w, pair):
        air = comp_T['t'] + pts @ comp_T['R'].T
        if pair:
            shapes[name + ' (R)'] = (name, air, w)
            shapes[name + ' (L)'] = (name, GEO.mirror(air), w)
        else:
            shapes[name] = (name, air, w)

    if ac['design'] == 'multicopter':
        pts, m = frame_cloud(ac['frame'])
        shapes['frame'] = ('frame', T['body']['t'] + pts @ T['body']['R'].T, m)
    else:
        pts, w = shell_cloud(ac['fuselage'])
        shapes['fuselage'] = ('fuselage', T['body']['t'] + pts @ T['body']['R'].T, w)
    for name, s in ac['surfaces'].items():
        if s['include']:
            pts, w = plate_cloud(s)
            placed(name, T[name], pts, w, GEO.surface_pair(s, T[name]))
    for name, b in ac['bodies'].items():
        if b['include']:
            pts, w = shell_cloud(b)
            placed(name, T[name], pts, w, GEO.body_pair(b, T[name]))

    J = np.zeros((3, 3))
    parts = {}
    for row, m, p in weight['rows']:
        p = np.asarray(p, dtype=float)
        if m <= 0:
            continue
        if row in shapes and np.sum(shapes[row][2]) > 0:
            component, pts, w = shapes[row]
            masses = np.asarray(w, dtype=float) / np.sum(w) * m
            pts = pts + (p - masses @ pts / m)    # centroid moved onto the build-up CG
        else:
            component, pts, masses = row.split(' #')[0], p[None, :], np.array([m])
        Jc = _tensor(pts, masses, CG)
        J += Jc
        entry = parts.setdefault(component, dict(component=component, mass=0.0, J=np.zeros((3, 3))))
        entry['mass'] += m
        entry['J'] += Jc

    computed = _nelson(J)
    typed = dict(ac.get('inertia') or {}) if override is None else dict(override)
    used = {k: (float(typed[k]) if typed.get(k) is not None else computed[k]) for k in KEYS}
    W = float(weight['W'])
    return dict(used, computed={k: computed[k] for k in KEYS},
                typed=[k for k in KEYS if typed.get(k) is not None],
                Ixy=computed['Ixy'], Iyz=computed['Iyz'],
                k={k: float(np.sqrt(max(used[k], 0.0) / W)) for k in ('Ixx', 'Iyy', 'Izz')},
                parts=[dict(component=e['component'], mass=e['mass'],
                            **{k: v for k, v in _nelson(e['J']).items() if k in KEYS})
                       for e in parts.values()],
                W=W, CG=CG)


def check_override(values):
    '''
    The typed moments of inertia, checked: Ixx, Iyy, Izz positive (or None).
    Returns the dict with floats; raises ValueError.
    '''
    out = {}
    for k in KEYS:
        v = (values or {}).get(k)
        if v is None:
            out[k] = None
            continue
        v = float(v)
        if k != 'Ixz' and not v > 0:
            raise ValueError('Moments of inertia: %s must be positive (or blank for the computed value)' % k)
        out[k] = v
    return out


def inertia_text(I):
    '''Lines for the Weight & CG log.'''
    lines = ['Moments of inertia about the CG (body axes: x forward, y right, z down; '
             'Ixz = SUM m x z)']
    for k in KEYS:
        note = ('typed in (computed %.4g)' % I['computed'][k]) if k in I['typed'] else 'computed'
        extra = ('   radius of gyration %.3f m' % I['k'][k]) if k in I['k'] else ''
        lines.append('  %-14s %11.5g kg m^2   %s%s' % (LABELS[k], I[k], note, extra))
    lines.append('  by component (mirror images included; each about the aircraft CG):')
    lines.append('    %-16s %9s %11s %11s %11s %11s' % ('component', 'mass [kg]', 'Ixx', 'Iyy', 'Izz', 'Ixz'))
    for p in I['parts']:
        lines.append('    %-16s %9.4f %11.5g %11.5g %11.5g %11.4g'
                     % (p['component'], p['mass'], p['Ixx'], p['Iyy'], p['Izz'], p['Ixz']))
    Ixx, Iyy, Izz = I['Ixx'], I['Iyy'], I['Izz']
    if min(Ixx + Iyy - Izz, Iyy + Izz - Ixx, Izz + Ixx - Iyy) < -1e-9 * max(Ixx, Iyy, Izz):
        lines.append('  NOTE: these values break the triangle rule (e.g. Ixx + Iyy >= Izz) that every '
                     'real body obeys; check the typed values')
    return lines

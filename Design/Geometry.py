'''
Geometry of the aircraft components: where every component sits (position,
rotation, parent, symmetry), the planform of wing-like surfaces, and the
shapes the GUI draws. No analysis is done here.

Placement
---------
Every component has a position (x, y, z) [m] and rotation angles (rx, ry, rz)
[deg] about the x, y and z axes, applied in that order (R = Rz Ry Rx), like
the XForm tab of OpenVSP. Without a parent they are given in the aircraft
frame (origin at the nose tip of a fixed-wing design, +x aft, +y right, +z
up). With a parent they are given in the parent's own axes, so the component
moves and turns with its parent. The parent is the name of another component,
or 'body' for the main body (fuselage or multicopter frame).

Own axes of each component type
    body of revolution  origin at the nose tip, x along the axis towards the tail
    wing-like surface   origin at the root leading edge, x along the chord
                        (aft), y along the span, z up
    rotor group         z along the thrust. Rotation turns the thrust axis of
                        every rotor in the group; the hub positions are given
                        in the parent's axes and are not turned by it
    ducted fan group    as a rotor group: z along the thrust, a fan at each
                        position (the middle of its duct)
    multicopter frame   origin at the hub centre, x aft, y right, z up

Symmetry
--------
Symmetric = True adds a mirror image about the aircraft centre plane
(y -> -y). A component that already lies in the centre plane (a fin on the
centreline, a fuselage on the axis, a rotor at y = 0) is its own mirror image
and is not doubled.

Wing-like surfaces
------------------
A surface is given for ONE side: the first section by span, root chord, tip
chord, leading edge sweep, dihedral, tip twist and number of ribs; every
added section (surface['sections']) starts at the previous tip chord and has
its own span, tip chord, sweep, dihedral, tip twist and ribs.
'''
import numpy as np

from WeightEstimate import FuselageRadius
import MulticopterFrame as MF

TOL = 1e-6
MIRROR = np.array([1.0, -1.0, 1.0])
RESERVED = ('body', 'fuselage', 'frame', 'structure')


# ------------------------------------------------------------------------------
# Rotation and placement
# ------------------------------------------------------------------------------
def rotation(rx=0.0, ry=0.0, rz=0.0):
    '''Rotation matrix R = Rz Ry Rx for the angles rx, ry, rz [deg].'''
    a, b, c = np.deg2rad([rx, ry, rz])
    Rx = np.array([[1.0, 0.0, 0.0], [0.0, np.cos(a), -np.sin(a)], [0.0, np.sin(a), np.cos(a)]])
    Ry = np.array([[np.cos(b), 0.0, np.sin(b)], [0.0, 1.0, 0.0], [-np.sin(b), 0.0, np.cos(b)]])
    Rz = np.array([[np.cos(c), -np.sin(c), 0.0], [np.sin(c), np.cos(c), 0.0], [0.0, 0.0, 1.0]])
    R = Rz @ Ry @ Rx
    R[np.abs(R) < 1e-15] = 0.0                    # cos(90 deg) is exactly zero
    return R


def angles(R):
    '''Angles (rx, ry, rz) [deg] of a rotation matrix: the inverse of rotation().'''
    R = np.asarray(R, dtype=float)
    ry = np.arcsin(np.clip(-R[2, 0], -1.0, 1.0))
    if abs(np.cos(ry)) > 1e-9:
        rx, rz = np.arctan2(R[2, 1], R[2, 2]), np.arctan2(R[1, 0], R[0, 0])
    else:                                         # ry = +-90 deg: rx and rz are not unique
        rx, rz = np.arctan2(-R[1, 2], R[1, 1]), 0.0
    out = np.degrees([rx, ry, rz])
    return tuple(float(0.0 if abs(v) < 1e-9 else round(v, 9)) for v in out)


def main_body(aircraft):
    '''The main body dict of the design: the fuselage or the multicopter frame.'''
    return aircraft['frame'] if aircraft.get('design', 'fixed_wing') == 'multicopter' else aircraft['fuselage']


def components(aircraft):
    '''{id: (group, dict)} of every component: 'body' plus the named surfaces, bodies, rotor groups and fan groups.'''
    out = {'body': ('body', main_body(aircraft))}
    for group in ('surfaces', 'bodies', 'rotors', 'fans'):
        for name, c in aircraft.get(group, {}).items():
            if name in out or name in RESERVED:
                raise ValueError('The component name "%s" is used twice or is reserved; please rename it' % name)
            out[name] = (group, c)
    return out


def transforms(aircraft):
    '''
    Absolute placement of every component.

    Returns {id: dict(R, t, Rp, tp)} with id = 'body' or the component name:
      R, t   : own axes -> aircraft frame,  p = t + R @ p_own
      Rp, tp : the parent's transform (identity and zero without a parent)
    '''
    comps = components(aircraft)
    done = {}

    def solve(key, chain=()):
        if key in done:
            return done[key]
        if key in chain:
            raise ValueError('The parents form a loop: %s' % ' -> '.join(chain + (key,)))
        group, c = comps[key]
        parent = None if group == 'body' else c.get('parent')
        if parent in (None, ''):
            Rp, tp = np.eye(3), np.zeros(3)
        else:
            if parent not in comps:
                raise ValueError('"%s": its parent "%s" does not exist' % (key, parent))
            pt = solve(parent, chain + (key,))
            Rp, tp = pt['R'], pt['t']
        Rl = rotation(c.get('rx', 0.0), c.get('ry', 0.0), c.get('rz', 0.0))
        tl = np.array([c.get('x', 0.0), c.get('y', 0.0), c.get('z', 0.0)], dtype=float)
        done[key] = dict(R=Rp @ Rl, t=tp + Rp @ tl, Rp=Rp, tp=tp)
        return done[key]

    for key in comps:
        solve(key)
    return done


def local_placement(R, t, Rp, tp):
    '''
    Position (x, y, z) and angles (rx, ry, rz) to give a component so that it
    sits at the absolute placement (R, t) under a parent at (Rp, tp); used to
    keep a component in place when its parent is changed.
    '''
    xyz = Rp.T @ (np.asarray(t, dtype=float) - np.asarray(tp, dtype=float))
    xyz = tuple(float(0.0 if abs(v) < 1e-9 else round(v, 9)) for v in xyz)
    return xyz, angles(Rp.T @ R)


def mirror(points):
    '''Mirror image of points about the aircraft centre plane (y -> -y).'''
    return np.asarray(points, dtype=float) * MIRROR


def in_centre_plane(points, tol=TOL):
    '''True when all the points lie in the aircraft centre plane.'''
    return bool(np.all(np.abs(np.asarray(points, dtype=float)[..., 1]) < tol))


# ------------------------------------------------------------------------------
# Wing-like surfaces
# ------------------------------------------------------------------------------
def planform(s):
    '''
    One side of a wing-like surface in its own axes, at the section
    breakpoints (root first).

    Returns dict: y, x_le, z, c [m] and twist [deg] (arrays, one more than
    the number of sections), N (ribs per section), area and span of the side.
    '''
    sections = [dict(span=s['span'], c_tip=s['c_tip'], sweep=s.get('sweep', 0.0),
                     dihedral=s.get('dihedral', 0.0), twist=s.get('twist', 0.0), N=s.get('N', 2))]
    sections += list(s.get('sections') or [])
    if s['c_root'] <= 0:
        raise ValueError('Surface: the root chord must be positive')
    y, x, z, c, tw, N = [0.0], [0.0], [0.0], [float(s['c_root'])], [0.0], []
    for i, k in enumerate(sections, 1):
        if k['span'] <= 0 or k['c_tip'] <= 0:
            raise ValueError('Surface: span and tip chord of section %d must be positive' % i)
        if abs(k.get('sweep', 0.0)) >= 89.0 or abs(k.get('dihedral', 0.0)) >= 89.0:
            raise ValueError('Surface: sweep and dihedral of section %d must be within +-89 deg' % i)
        y.append(y[-1] + k['span'])
        x.append(x[-1] + k['span'] * np.tan(np.deg2rad(k.get('sweep', 0.0))))
        z.append(z[-1] + k['span'] * np.tan(np.deg2rad(k.get('dihedral', 0.0))))
        c.append(float(k['c_tip']))
        tw.append(float(k.get('twist', 0.0)))
        N.append(int(k.get('N', 2)))
    y, x, z, c, tw = (np.array(v) for v in (y, x, z, c, tw))
    return dict(y=y, x_le=x, z=z, c=c, twist=tw, N=N,
                area=float(np.sum(0.5 * (c[:-1] + c[1:]) * np.diff(y))), span=float(y[-1]))


def planform_centroid(s):
    '''
    Area [m^2] and centroid [m] (surface axes) of the planform of ONE side,
    the chord laid along x from the leading edge, z following the dihedral.
    Within a section everything is linear in y, so Simpson's rule is exact.
    Returns (area, np.array([x, y, z])).
    '''
    p = planform(s)
    A, M = 0.0, np.zeros(3)
    for k in range(len(p['y']) - 1):
        f = np.array([0.0, 0.5, 1.0])
        dy = p['y'][k + 1] - p['y'][k]
        y = p['y'][k] + f * dy
        c = p['c'][k] + f * (p['c'][k + 1] - p['c'][k])
        x = p['x_le'][k] + f * (p['x_le'][k + 1] - p['x_le'][k]) + 0.5 * c
        z = p['z'][k] + f * (p['z'][k + 1] - p['z'][k])
        w = np.array([1.0, 4.0, 1.0]) * dy / 6.0
        A += w @ c
        M += [w @ (g * c) for g in (x, y, z)]
    return float(A), M / A


def surface_totals(s, pair=True):
    '''
    Calculated values of a surface: area S, span b, aspect ratio AR, taper
    (tip / root chord) and mean aerodynamic chord MAC -- for both sides when
    it is a mirrored pair, else for the single panel.
    '''
    p = planform(s)
    k = 2.0 if pair else 1.0
    S, b = k * p['area'], k * p['span']
    ca, cb = p['c'][:-1], p['c'][1:]
    mac = np.sum(np.diff(p['y']) * (ca ** 2 + ca * cb + cb ** 2) / 3.0) / p['area']
    return dict(S=S, b=b, AR=b ** 2 / S, taper=float(p['c'][-1] / p['c'][0]), MAC=float(mac))


def surface_quads(s, T):
    '''Outline of every section of one side in the aircraft frame: (n_sections, 4, 3), corners LE root, TE root, TE tip, LE tip.'''
    p = planform(s)
    le = np.stack([p['x_le'], p['y'], p['z']], axis=-1)
    te = le + np.stack([p['c'], 0.0 * p['c'], 0.0 * p['c']], axis=-1)
    quads = np.stack([le[:-1], te[:-1], te[1:], le[1:]], axis=1)
    return T['t'] + quads @ T['R'].T


def surface_points(s, T, n_span=12, n_chord=5):
    '''Sample points spread over one side of a surface, in the aircraft frame: (n_span * n_chord, 3).'''
    p = planform(s)
    eta, f = np.meshgrid(np.linspace(0.02, 0.98, n_span), np.linspace(0.1, 0.9, n_chord))
    yb = eta.ravel() * p['span']
    local = np.stack([np.interp(yb, p['y'], p['x_le']) + f.ravel() * np.interp(yb, p['y'], p['c']),
                      yb, np.interp(yb, p['y'], p['z'])], axis=-1)
    return T['t'] + local @ T['R'].T


def surface_pair(s, T):
    '''True when the surface is a left / right pair: Symmetric is on and it does not lie in the centre plane.'''
    return bool(s.get('symmetric', True)) and not in_centre_plane(surface_quads(s, T))


# ------------------------------------------------------------------------------
# Bodies of revolution
# ------------------------------------------------------------------------------
def body_axis(b, T, n=2):
    '''n points along the axis of a body of revolution (nose to tail), aircraft frame.'''
    x = np.linspace(0.0, b['L'], n)
    return T['t'] + np.stack([x, 0.0 * x, 0.0 * x], axis=-1) @ T['R'].T


def body_pair(b, T):
    '''True when the body is a left / right pair.'''
    return bool(b.get('symmetric', True)) and not in_centre_plane(body_axis(b, T))


def body_grid(b, T, nx=41, nt=25):
    '''Surface points of a body of revolution in the aircraft frame: (nx, nt, 3).'''
    x = 0.5 * b['L'] * (1.0 - np.cos(np.linspace(0.0, np.pi, nx)))     # finer near the ends
    r, _ = FuselageRadius(x, b['L'], b['D'], b['Ln'], b['Lt'], b.get('lmb_t', 0.0), b.get('nose', 'parabolic'))
    th = np.linspace(0.0, 2.0 * np.pi, nt)
    local = np.stack([np.repeat(x[:, None], nt, axis=1), r[:, None] * np.cos(th), r[:, None] * np.sin(th)],
                     axis=-1)
    return T['t'] + local @ T['R'].T


def body_wetted_area(b, n=400):
    '''Wetted (lateral) area [m^2] of a body of revolution.'''
    x = np.linspace(0.0, b['L'], n)
    r, dr = FuselageRadius(x, b['L'], b['D'], b['Ln'], b['Lt'], b.get('lmb_t', 0.0), b.get('nose', 'parabolic'))
    f = 2.0 * np.pi * r * np.sqrt(1.0 + dr ** 2)
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(x)))


def body_wetted_centroid(b, n=400):
    '''Wetted area [m^2] of a body of revolution and its centroid [m] (body axes, on the axis).'''
    x = np.linspace(0.0, b['L'], n)
    r, dr = FuselageRadius(x, b['L'], b['D'], b['Ln'], b['Lt'], b.get('lmb_t', 0.0), b.get('nose', 'parabolic'))
    f = 2.0 * np.pi * r * np.sqrt(1.0 + dr ** 2)
    A = float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(x)))
    xc = float(np.sum(0.5 * (x[1:] * f[1:] + x[:-1] * f[:-1]) * np.diff(x))) / A
    return A, np.array([xc, 0.0, 0.0])


# ------------------------------------------------------------------------------
# Rotor groups
# ------------------------------------------------------------------------------
def rotor_hubs(rot, T):
    '''
    Hub position and thrust axis of every rotor of a group in the aircraft
    frame: [(hub (3,), axis (3,))]. Each listed position is followed by its
    mirror image when the group is symmetric and the hub is off the centre
    plane.
    '''
    axis = T['R'] @ np.array([0.0, 0.0, 1.0])
    out = []
    for p in rot.get('positions', []):
        hub = T['tp'] + T['Rp'] @ np.asarray(p, dtype=float)
        out.append((hub, axis))
        if rot.get('symmetric', True) and abs(hub[1]) > TOL:
            out.append((mirror(hub), mirror(axis)))
    return out


def hub_basis(axis):
    '''
    Rotor hub frame as the columns of a matrix: x_h in the disk plane
    pointing aft (up for a rotor whose axis lies along x), y_h, and z_h along
    the thrust. Aircraft frame point = hub + basis @ hub frame point.
    '''
    z = np.asarray(axis, dtype=float)
    z = z / np.linalg.norm(z)
    x = np.array([1.0, 0.0, 0.0]) - z[0] * z
    if np.linalg.norm(x) < 1e-6:
        x = np.array([0.0, 0.0, 1.0]) - z[2] * z
    x = x / np.linalg.norm(x)
    return np.stack([x, np.cross(z, x), z], axis=1)


def rotor_disk(hub, axis, R, n=72):
    '''Outline of a rotor disk in the aircraft frame: (n, 3).'''
    B = hub_basis(axis)
    t = np.linspace(0.0, 2.0 * np.pi, n)
    return np.asarray(hub) + R * (np.outer(np.cos(t), B[:, 0]) + np.outer(np.sin(t), B[:, 1]))


def duct_grid(hub, axis, R, L, nx=3, nt=37):
    '''
    The duct of a ducted fan as an open cylinder of radius R and length L,
    centred on the fan at hub along its axis, aircraft frame: (nx, nt, 3)
    (rows from the inlet, the end the thrust points to, to the exit).
    '''
    B = hub_basis(axis)
    s = np.linspace(0.5 * L, -0.5 * L, nx)
    t = np.linspace(0.0, 2.0 * np.pi, nt)
    ring = R * (np.outer(np.cos(t), B[:, 0]) + np.outer(np.sin(t), B[:, 1]))
    return np.asarray(hub) + ring[None, :, :] + s[:, None, None] * B[:, 2][None, None, :]


# ------------------------------------------------------------------------------
# Multicopter frame
# ------------------------------------------------------------------------------
def frame_tips(frame, T):
    '''Arm tips (motor axes) of the frame in the aircraft frame: (n_arms, 3).'''
    tips = np.array([arm['tip'] for arm in MF.Layout(frame)['arms']])
    return T['t'] + tips @ T['R'].T


def frame_shapes(frame, T):
    '''Plates (two outlines (n, 3)), arm tubes [(start, tip)] and tips of the frame, aircraft frame.'''
    lay = MF.Layout(frame)
    plates = []
    for z in (0.5 * frame['stack_h'], -0.5 * frame['stack_h']):
        local = np.column_stack([lay['plate'], np.full(len(lay['plate']), z)])
        plates.append(T['t'] + local @ T['R'].T)
    tubes = [(T['t'] + T['R'] @ arm['start'], T['t'] + T['R'] @ arm['tip']) for arm in lay['arms']]
    return plates, tubes, frame_tips(frame, T)


# ------------------------------------------------------------------------------
# Drawing data
# ------------------------------------------------------------------------------
def convex_hull(points):
    '''Convex hull of 2D points (Andrew's monotone chain): vertices in order, (m, 2).'''
    pts = np.unique(np.round(np.asarray(points, dtype=float).reshape(-1, 2), 9), axis=0)
    if len(pts) <= 2:
        return pts

    def half(seq):
        hull = []
        for p in seq:
            while len(hull) >= 2 and ((hull[-1][0] - hull[-2][0]) * (p[1] - hull[-2][1])
                                      - (hull[-1][1] - hull[-2][1]) * (p[0] - hull[-2][0])) <= 0:
                hull.pop()
            hull.append(p)
        return hull

    lower, upper = half(pts), half(pts[::-1])
    return np.array(lower[:-1] + upper[:-1])


def drawables(aircraft):
    '''
    Shapes of every included component in the aircraft frame, for the 2D
    views and the 3D model. Returns a list of dicts with
      name, type ('body', 'surface', 'rotor', 'fan', 'frame', 'mass')
      polys  : flat outlines [(n, 3)] (surface sections, rotor disks, plates,
               the hub disc of a fan)
      grids  : surfaces of revolution [(nx, nt, 3)] (bodies, the ducts of fans)
      lines  : segments [((3,), (3,), diameter)]
      points : [(3,)] (rotor hubs, arm tips, point masses)
    '''
    T = transforms(aircraft)
    out = []
    if aircraft.get('design', 'fixed_wing') == 'multicopter':
        plates, tubes, tips = frame_shapes(aircraft['frame'], T['body'])
        out.append(dict(name='frame', type='frame', polys=plates, grids=[],
                        lines=[(a, b, aircraft['frame']['arm_d']) for a, b in tubes], points=list(tips)))
    else:
        out.append(dict(name='fuselage', type='body', polys=[], lines=[], points=[],
                        grids=[body_grid(aircraft['fuselage'], T['body'])]))
    for name, s in aircraft.get('surfaces', {}).items():
        if s.get('include', True):
            q = surface_quads(s, T[name])
            polys = list(q) + (list(mirror(q)) if surface_pair(s, T[name]) else [])
            out.append(dict(name=name, type='surface', polys=polys, grids=[], lines=[], points=[]))
    for name, b in aircraft.get('bodies', {}).items():
        if b.get('include', True):
            g = body_grid(b, T[name])
            out.append(dict(name=name, type='body', polys=[], lines=[], points=[],
                            grids=[g] + ([mirror(g)] if body_pair(b, T[name]) else [])))
    for name, rot in aircraft.get('rotors', {}).items():
        if rot.get('include', True):
            hubs = rotor_hubs(rot, T[name])
            out.append(dict(name=name, type='rotor', grids=[], lines=[],
                            polys=[rotor_disk(h, a, rot['R']) for h, a in hubs],
                            points=[h for h, _ in hubs]))
    for name, fan in aircraft.get('fans', {}).items():
        if fan.get('include', True):
            hubs = rotor_hubs(fan, T[name])
            R = 0.5 * fan['D']
            out.append(dict(name=name, type='fan', lines=[],
                            grids=[duct_grid(h, a, R, max(fan['L'], 0.05 * R)) for h, a in hubs],
                            polys=[rotor_disk(h, a, R * fan['hub'], n=36) for h, a in hubs if fan['hub'] > 0],
                            points=[h for h, _ in hubs]))
    masses = [np.asarray(pm[2], dtype=float) for pm in aircraft.get('point_masses', [])]
    if masses:
        out.append(dict(name='point masses', type='mass', polys=[], grids=[], lines=[], points=masses))
    return out

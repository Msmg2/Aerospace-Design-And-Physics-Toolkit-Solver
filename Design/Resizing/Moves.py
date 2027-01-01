'''
Other sizes and places for the parts of a design. The aircraft dict (Main.py's format,
upgraded) is read and copied, never changed.

of_role(ac, role)      names of the included surfaces with a role
shift(ac, name, dx)    move a surface by dx [m] along the aircraft's x axis (in place: ac is a copy)
scale(ac, name, S, shape)
                       another area (and shape) of a surface, with its quarter chord kept in x;
                       surfaces that hang from it keep their place on it (share of span and chord)
build(ac, v, s)        a new design with the changes v (start()):
    S       area of all main wings together [m^2] (None = as it is)
    k, d    {'htail', 'vtail'}: factor on the area, and shift aft [m], of the tail surfaces
    dx      shift of the main wings [m], with whatever has them as parent
    x_mass  new x of the point mass s['mass'] (None = as it is)
    dr      shift of the hubs of every lift rotor [m]
    power   None, or other rotors and masses (Powertrain.changes): dict(masses, rotors)
tidy(ac, ac_0)         the changed lengths of a design rounded to 0.1 mm
measure(ac, x_cg, arm) areas, arms and tail volume ratios of a design, and the places the limits
                       look at

Rotors and bodies that hang from a wing move with it but keep their distances in metres
when its size changes. With the fuselage rule 'stretch' the body that carries a tail is
lengthened until the quarter chord of the tail's root lies over it again.
'''
import numpy as np

import Geometry as GEO
from StabilityModel.SurfaceGeometry import quarter_chords
from Resizing.TailVolume import volume
from SizingChart.WingShape import reshape, wing_numbers

TAIL_ROLES = ('htail', 'vtail')
KEYS = ('x', 'y', 'z', 'span', 'c_root', 'c_tip', 'sweep', 'L')     # the lengths a resizing changes


def start():
    '''the changes that change nothing'''
    return dict(S=None, k=dict(htail=1.0, vtail=1.0), d=dict(htail=0.0, vtail=0.0), dx=0.0, x_mass=None, dr=0.0, power=None)


def of_role(ac, role):
    return [n for n, s in ac['surfaces'].items() if s['include'] and s['role'] == role]


def ancestors(ac, name):
    '''the components a component hangs from, the nearest first (without the main body)'''
    out, comps = [], GEO.components(ac)
    while True:
        name = comps[name][1].get('parent')
        if name in (None, '', 'body'):
            return out
        out.append(name)


def carrier(ac, name):
    '''the body of revolution that carries a surface: 'body' (the fuselage), an extra body, or None (a wing, a frame)'''
    for a in ancestors(ac, name):
        if a in ac['bodies']:
            return a
        if a in ac['surfaces'] and ac['surfaces'][a]['role'] == 'wing':
            return None
    return None if ac['design'] == 'multicopter' else 'body'


def _tops(ac, names):
    '''the names that do not hang from another of them (these move, the others follow)'''
    return [n for n in names if not any(a in names for a in ancestors(ac, n))]


def _place(comp, T, dx):
    step = T['Rp'].T @ np.array([dx, 0.0, 0.0])
    for key, value in zip('xyz', step):
        if value:
            comp[key] = float(comp.get(key, 0.0) + value)


def shift(ac, name, dx, T=None):
    _place(ac['surfaces'][name], (T or GEO.transforms(ac))[name], dx)


def scale(ac, name, S, shape=None, T=None):
    '''S: area of both sides, as wing_numbers gives it;  T: the placements (a change of size turns nothing)'''
    old, T = ac['surfaces'][name], T or GEO.transforms(ac)
    new = reshape(old, S=S, **(shape or {}))
    ac['surfaces'][name] = new
    a, b = GEO.planform(old), GEO.planform(new)
    chord, span = new['c_root'] / old['c_root'], b['span'] / a['span']
    for s in ac['surfaces'].values():
        if s.get('parent') == name:
            s['x'], s['y'] = float(s['x'] * chord), float(s['y'] * span)
    shift(ac, name, quarter_chords(old, T[name])[1][0] - quarter_chords(new, T[name])[1][0], T)


def build(ac, v, s, shape=None):
    '''s: Main.RESIZE settings;  shape: dict(AR, taper, sweep) of the main wings (None = kept)'''
    new = dict(ac, fuselage=dict(ac['fuselage']), point_masses=list(ac['point_masses']),
               **{g: {n: dict(c) for n, c in ac[g].items()} for g in ('surfaces', 'bodies', 'rotors')})
    wings, T = of_role(ac, 'wing'), GEO.transforms(ac)      # (nothing is turned, so the axes stay)
    S_0 = {n: wing_numbers(ac['surfaces'][n])['S'] for n in ac['surfaces']}
    shape = {k: x for k, x in (shape or {}).items() if x is not None}
    if v['S'] is not None or shape:
        factor = 1.0 if v['S'] is None else v['S'] / sum(S_0[n] for n in wings)
        for n in sorted(wings, key=lambda n: len(ancestors(ac, n))):
            scale(new, n, factor * S_0[n], shape, T)
    for n in sorted((n for role in TAIL_ROLES for n in of_role(ac, role)), key=lambda n: len(ancestors(ac, n))):
        k = v['k'][ac['surfaces'][n]['role']]
        if k != 1.0:
            scale(new, n, k * S_0[n], None, T)
    if v['dx']:
        for n in _tops(ac, wings):
            shift(new, n, v['dx'], T)
    for role in TAIL_ROLES:
        if v['d'][role]:
            for n in _tops(ac, of_role(ac, role)):
                shift(new, n, v['d'][role], T)
    if v['dr']:
        for n in lift_groups(ac):
            step = T[n]['Rp'].T @ np.array([v['dr'], 0.0, 0.0])
            new['rotors'][n]['positions'] = [tuple(float(a + b) for a, b in zip(p, step)) for p in new['rotors'][n]['positions']]
    if v['power']:
        for n, r in v['power']['rotors'].items():
            new['rotors'][n] = dict(r, positions=new['rotors'][n]['positions'])
        masses = v['power']['masses']
        new['point_masses'] = [(n, masses.get(n, m), p, u) for n, m, p, u in new['point_masses']]
    if v['x_mass'] is not None:
        new['point_masses'] = [(n, m, (float(v['x_mass']), p[1], p[2]), u) if n == s['mass'] else (n, m, p, u)
                               for n, m, p, u in new['point_masses']]
    if s['fuselage'] == 'stretch':
        for body, extra in beyond(new, ac).items():
            block = new['fuselage'] if body == 'body' else new['bodies'][body]
            block['L'] = float(block['L'] + extra)
    return new


def tidy(ac, ac_0, digits=4):
    '''
    a copy of ac with every length that differs from ac_0 rounded; masses to 1 g and the rotors to 0.1 mm, 0.1 rpm and
    1 W, upwards, so that the thrust and the energy stay enough
    '''
    def up(x, step):
        return float(round(np.ceil(x / step - 1e-6) * step, 6))
    def rounded(new, old):
        return {k: float(round(v, digits)) if isinstance(v, float) and k in KEYS and v != old.get(k) else v for k, v in new.items()}
    out = dict(ac, fuselage=rounded(ac['fuselage'], ac_0['fuselage']))
    for g in ('surfaces', 'bodies'):
        out[g] = {n: rounded(c, ac_0[g][n]) for n, c in ac[g].items()}
    for n, c in out['surfaces'].items():
        if c.get('sections'):
            c['sections'] = [rounded(k, o) for k, o in zip(c['sections'], ac_0['surfaces'][n]['sections'])]
    out['rotors'] = {}
    for n, c in ac['rotors'].items():
        old, c = ac_0['rotors'][n], dict(c)
        if any(c[k] != old[k] for k in ('R', 'rpm', 'mass', 'P_max')):
            R = up(c['R'], 1e-4) if c['R'] != old['R'] else c['R']
            tip = c['R'] * c['rpm']
            c.update({k: float(round(c[k] * R / c['R'], 5)) for k in ('rcut', 'c')})
            c.update(R=R, rpm=c['rpm'] if c['rpm'] == old['rpm'] else up(tip / R, 0.1), mass=up(c['mass'], 1e-3))
            if c['P_max'] is not None:
                c['P_max'] = up(c['P_max'], 1.0)
        out['rotors'][n] = c
    out['rotors'] = {n: dict(c, positions=[p if tuple(p) == tuple(q) else tuple(float(round(x, digits)) for x in p)
                                           for p, q in zip(c['positions'], ac_0['rotors'][n]['positions'])]) for n, c in out['rotors'].items()}
    out['point_masses'] = [(new[0], new[1] if new[1] == old[1] else up(new[1], 1e-3),
                            tuple(new[2]) if tuple(new[2]) == tuple(old[2]) else tuple(float(round(x, digits)) for x in new[2]), new[3])
                           for new, old in zip(ac['point_masses'], ac_0['point_masses'])]
    return out


def lift_groups(ac):
    return [n for n, r in ac['rotors'].items() if r['include'] and r['role'] == 'lift' and r['positions']]


def root_places(ac, T, name):
    '''x of the leading edge, the quarter chord and the trailing edge of a surface's root [m]'''
    c = ac['surfaces'][name]['c_root']
    return [float((T[name]['t'] + T[name]['R'] @ np.array([f * c, 0.0, 0.0]))[0]) for f in (0.0, 0.25, 1.0)]


def _overhang(ac):
    '''{carrier: how far the quarter chord of a tail root lies behind its end [m] (below 0: over it)}'''
    out, T = {}, GEO.transforms(ac)
    for role in TAIL_ROLES:
        for n in of_role(ac, role):
            body = carrier(ac, n)
            if body is None:
                continue
            block = ac['fuselage'] if body == 'body' else ac['bodies'][body]
            root = T[n]['t'] + T[n]['R'] @ np.array([0.25 * ac['surfaces'][n]['c_root'], 0.0, 0.0])
            u = float((T[body]['R'].T @ (root - T[body]['t']))[0]) - block['L']
            out[body] = max(out.get(body, -np.inf), u)
    return out


def beyond(ac, ac_0):
    '''{carrier: length it lacks to carry its tails [m]}; an overhang the design ac_0 has already is allowed'''
    allowed = _overhang(ac_0)
    lacks = {body: u - max(allowed.get(body, 0.0), 0.0) for body, u in _overhang(ac).items()}
    return {body: x for body, x in lacks.items() if x > 1e-9}


def measure(ac, x_cg, arm='quarter'):
    '''
    dict(S (all main wings), b, c (MAC of the largest), AR, x4 (its quarter chord), x_LE, x_TE (its
    root), tails {'V_H', 'V_V': None or dict(S, b, arm, V, x4, x_LE)}, lift (mean x of the lift rotor
    hubs or None), L (fuselage length or None))
    '''
    T = GEO.transforms(ac)
    wings = {n: wing_numbers(ac['surfaces'][n]) for n in of_role(ac, 'wing')}
    if not wings:                                 # (a multicopter: only its rotors and its length)
        hubs = [hub[0] for n in lift_groups(ac) for hub, _ in GEO.rotor_hubs(ac['rotors'][n], T[n])]
        return dict(dict.fromkeys(('S', 'b', 'c', 'AR', 'x4', 'x_LE', 'x_TE', 'main')), tails=dict(V_H=None, V_V=None),
                    lift=float(np.mean(hubs)) if hubs else None, L=None if ac['design'] == 'multicopter' else float(ac['fuselage']['L']))
    main = max(wings, key=lambda n: wings[n]['S'])
    w = wings[main]
    S = sum(x['S'] for x in wings.values())
    x4 = float(quarter_chords(ac['surfaces'][main], T[main])[1][0])
    x_LE, _, x_TE = root_places(ac, T, main)
    out = dict(S=S, b=w['b'], c=w['MAC'], AR=w['AR'], x4=x4, x_LE=x_LE, x_TE=x_TE, main=main, tails={})
    for key, role, length in (('V_H', 'htail', w['MAC']), ('V_V', 'vtail', w['b'])):
        names = of_role(ac, role)
        parts = []
        for n in names:
            surf = ac['surfaces'][n]
            pair = GEO.surface_pair(surf, T[n])
            both = GEO.surface_totals(surf, pair)
            parts.append((both['S'], float(quarter_chords(surf, T[n])[1][0]), both['b'], root_places(ac, T, n)[0]))
        if not parts:
            out['tails'][key] = None
            continue
        S_t = sum(p[0] for p in parts)
        mean = sum(p[0] * p[1] for p in parts) / S_t
        l = mean - (x4 if arm == 'quarter' else x_cg)
        out['tails'][key] = dict(S=S_t, b=max(p[2] for p in parts), arm=l, V=volume(S_t, l, S, length), x4=mean,
                                 x_LE=min(p[3] for p in parts), names=names)
    hubs = [hub[0] for n in lift_groups(ac) for hub, _ in GEO.rotor_hubs(ac['rotors'][n], T[n])]
    out['lift'] = float(np.mean(hubs)) if hubs else None
    out['L'] = None if ac['design'] == 'multicopter' else float(ac['fuselage']['L'])
    return out

'''
The fuselage and the bodies (booms, pods) of the stability model.

Each body gives
  a pitching couple   Multhopp's strip method in the main wing's upwash and
                      downwash (StabilityCharts.Multhopp): Cm0 at zero wing
                      lift and Cm_alpha per rad of the wing's angle from zero
                      lift. The body is cut into segments of about 0.4 local
                      wing chord ahead of the wing, the wing chord, and ten
                      segments behind it; a body outside the wing's span
                      sees no upwash. Skipped for a body more than 25 deg from
                      the x axis.
  a yawing couple     Raymer's Cn_beta (StabilityCharts.BodyEmpirical)
  a rolling couple    the fuselage only: the DATCOM wing-position Cl_beta
  drag                its zero-lift drag area at its wetted-area centroid
A pair counts twice. The multicopter frame, if the design has one, gives
drag only.

body_items(aircraft, T, wings, panels, ref, drag_areas, notes) -> (bodies, flow)

Overview in AircraftStability.py.
'''
import numpy as np

import Geometry as GEO
from WeightEstimate import FuselageRadius
from Common.Numerics import _trapz
from StabilityModel.Axes import MIRROR
from StabilityModel.SurfaceGeometry import wing_section_at
from StabilityCharts.Multhopp import lamb_k2_k1, multhopp_moment
from StabilityCharts.BodyEmpirical import body_yaw_moment, wing_position_dihedral


def tail_flow(wings, panels):
    '''
    The wing's flow at the tail for the body and propeller terms: dict(tail_x
    (mean x of the horizontal tails' aerodynamic centres in a downwash, or
    None) [m], deda (their mean d eps / d alpha), alpha_zl (aircraft angle at
    which the largest main wing gives no lift) [rad]).
    '''
    htails = [p for p in panels if p['group'] == 'htail' and p['eps']]
    W0 = max(wings, key=lambda w: w['S'])
    return dict(tail_x=float(np.mean([p['r'][0] for p in htails])) if htails else None,
                deda=float(np.mean([sum(e['deda'] for e in p['eps']) for p in htails])) if htails else 0.0,
                alpha_zl=float(W0['alpha0'] - W0['incidence']))


def body_items(aircraft, T, wings, panels, ref, drag_areas, notes):
    '''
    Model items of the main body and every included body.

    wings, panels : Wings.main_wings and Tails.surface_panels items
    ref           : dict(S, b, c) the reference area, span and chord
    drag_areas    : {name: zero-lift drag area D/q [m^2]} (a pair counts both)
    notes         : a list that receives the remarks for the log

    Returns (bodies, flow) -- bodies = [dict(name, group 'body', count,
    volume [m^3], f [m^2], r (wetted centroid) [m] (and r_mirror), Cm0,
    Cm_alpha (per rad), Cn_beta, Cl_beta (per rad), multhopp (rows), ...)],
    flow = tail_flow(wings, panels).
    '''
    ac = aircraft
    S = ref['S']
    W0 = max(wings, key=lambda w: w['S'])
    flow = tail_flow(wings, panels)
    fus = ac['fuselage'] if ac['design'] != 'multicopter' else None
    found = [('fuselage', fus, T['body'], False)] if fus is not None else []
    found += [(name, b, T[name], GEO.body_pair(b, T[name])) for name, b in ac['bodies'].items() if b['include']]
    bodies = []
    for name, b, Tb, pair in found:
        axis = Tb['R'][:, 0]
        count = 2 if pair else 1
        s = np.linspace(0.0, b['L'], 201)
        rad, _ = FuselageRadius(s, b['L'], b['D'], b['Ln'], b['Lt'], b.get('lmb_t', 0.0), b.get('nose', 'parabolic'))
        vol = float(_trapz(np.pi * rad ** 2, s))
        _, cen = GEO.body_wetted_centroid(b)
        item = dict(name=name, group='body', count=count, volume=vol, f=float((drag_areas or {}).get(name, 0.0)),
                    r=Tb['t'] + Tb['R'] @ cen, Cm0=0.0, Cm_alpha=0.0, Cl_beta=0.0,
                    Cn_beta=body_yaw_moment(vol, S, ref['b']) * count)
        if pair:
            item['r_mirror'] = item['r'] * MIRROR
        if abs(axis[0]) < 0.9:
            notes.append('%s: its axis is more than 25 deg from the x axis; no Multhopp moment' % name)
        else:
            item.update(_multhopp(b, Tb, axis, W0, flow, ref, count))
        if name == 'fuselage':                    # the wing's height: root quarter chord below the axis
            item['z_w'] = float(Tb['t'][2] - W0['root_c4'][2])
            item['Cl_beta'] = wing_position_dihedral(W0['AR'], item['z_w'], b['D'], ref['b'])
        bodies.append(item)
    if fus is None:
        bodies.append(dict(name='frame', group='body', count=1, volume=0.0,
                           f=float((drag_areas or {}).get('frame', 0.0)), r=T['body']['t'].copy(), Cm0=0.0,
                           Cm_alpha=0.0, Cl_beta=0.0, Cn_beta=0.0))
    return bodies, flow


def _multhopp(b, Tb, axis, W0, flow, ref, count):
    '''the Multhopp terms of one body (see the module notes)'''
    x_nose = float(Tb['t'][0])
    x_end = float((Tb['t'] + Tb['R'] @ np.array([b['L'], 0.0, 0.0]))[0])
    sec = wing_section_at(W0, abs(Tb['t'][1]))
    pieces = [x_nose]
    if sec is None:                               # outside the wing's span: no upwash or downwash
        x_le = x_te = None
        c_loc = W0['pd']['c'][0]
        pieces += list(np.linspace(x_nose, x_end, 13)[1:])
    else:
        x_le, x_te, c_loc = sec
        if x_le > x_nose:                         # segments of about 0.4 chord ahead of the wing
            n_f = max(2, int(np.ceil((min(x_le, x_end) - x_nose) / (0.4 * c_loc))))
            pieces += list(np.linspace(x_nose, min(x_le, x_end), n_f + 1)[1:])
        if x_te > pieces[-1] and x_le < x_end:
            pieces.append(min(x_te, x_end))
        if x_end > pieces[-1] + 1e-9:             # and ten behind it
            pieces += list(np.linspace(pieces[-1], x_end, 11)[1:])
    edges = np.unique(np.round(pieces, 12))
    ds = np.clip((edges - x_nose) / axis[0], 0.0, b['L'])
    widths = 2.0 * FuselageRadius(ds, b['L'], b['D'], b['Ln'], b['Lt'], b.get('lmb_t', 0.0),
                                  b.get('nose', 'parabolic'))[0]
    tail_x = flow['tail_x']
    if x_te is None:
        l_h = 1.0
    else:
        l_h = (tail_x - x_te) if (tail_x is not None and tail_x > x_te) else max(x_end - x_te, 1e-6)
    k21 = lamb_k2_k1(b['L'] / b['D'])
    angle0 = float(np.degrees(flow['alpha_zl'] + np.arctan2(-axis[2], axis[0])))
    m = multhopp_moment(edges, widths, x_le, x_te, c_loc, l_h, flow['deda'], k21, angle0, ref['S'], ref['c'])
    return dict(Cm0=m['Cm0'] * count, Cm_alpha=m['Cm_alpha'] * count, k2_k1=k21, multhopp=m, angle0=angle0,
                l_h=l_h)

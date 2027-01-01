'''
The propellers of the stability model, and their slipstreams.

Every rotor of a group with role 'propulsion' is an item at its hub: its
thrust along the axis (set by the trim; d T / d V, filled in after the trim
from the BEM rotor, see StaticAnalysis.Static), and its normal force
(StabilityCharts.PropellerNormalForce) from the crossflow at the hub. The
crossflow in the pitch plane is scaled by the wing's flow field at the hub
(upwash): Nelson's Fig. 2.13 ahead of the wing (curve (b) within one chord,
curve (a) further ahead, as Gudmundsson's eqs. 24-104 and 24-105), and
x / l_h (1 - d eps / d alpha) behind the wing's trailing edge (eq. 24-106).
Lift rotors are taken as stopped in wing-borne flight and give no force.

The slipstream: Main.run_wake finds the share of every surface's sample
points inside each propeller wake (its 'interactions'); that share of the
panel gets the higher dynamic pressure (1 + w / V)^2, with the wake's
velocity w scaled to the propeller's present thrust by momentum theory
(StaticAnalysis.Loads).

propeller_items(aircraft, T, W0, flow) -> [propeller]
slipstream(wake, panels) -> [dict(panel, target, source, group, fraction, w, T_ref, V_ref, A)]

Overview in AircraftStability.py.
'''
import numpy as np

import Geometry as GEO
from StabilityModel.Axes import unit
from StabilityModel.SurfaceGeometry import wing_section_at
from StabilityCharts.Multhopp import upwash_gradient
from StabilityCharts.PropellerNormalForce import propeller_side_force_factor


def propeller_items(aircraft, T, W0, flow):
    '''
    Model items of every propeller. W0: the largest main wing item;
    flow: Bodies.tail_flow (tail_x, deda).

    Item: name ('group #i'), group_name, group 'power', r (hub) [m], axis
    (thrust direction), R, D [m], A (disc area) [m^2], blades, n [rev/s],
    SFF, upwash (d beta / d alpha at the hub), where (text), dTdV (None
    until set).
    '''
    out = []
    for name, rot in aircraft['rotors'].items():
        if not rot['include'] or rot['role'] != 'propulsion':
            continue
        R, D = rot['R'], 2.0 * rot['R']
        chord = [rot['c'] * (1.0 - (1.0 - rot['tap']) * max(x * R - rot['rcut'], 0.0) / (R - rot['rcut']))
                 for x in (0.3, 0.6, 0.9)]
        SFF = propeller_side_force_factor(chord[0], chord[1], chord[2], D)
        for i, (hub, axis) in enumerate(GEO.rotor_hubs(rot, T[name])):
            hub = np.asarray(hub, dtype=float)
            g, where = upwash_at(hub, W0, flow)
            out.append(dict(name='%s #%d' % (name, i + 1), group_name=name, group='power', r=hub,
                            axis=unit(axis), R=R, D=D, A=np.pi * R ** 2, blades=int(rot['N']),
                            n=rot['rpm'] / 60.0, SFF=SFF, upwash=g, where=where, dTdV=None))
    return out


def upwash_at(point, W0, flow):
    '''(d beta / d alpha, description) of the wing's flow field at a point (aircraft frame)'''
    sec = wing_section_at(W0, abs(point[1]))
    if sec is None:
        return 1.0, 'outside the wing span'
    x_le, x_te, c = sec
    if point[0] < x_le:
        x = (x_le - point[0]) / c
        return upwash_gradient(x, next_to_wing=x < 1.0), '%.2f chords ahead of the wing' % x
    if point[0] > x_te:
        tail_x = flow['tail_x']
        l_h = (tail_x - x_te) if (tail_x is not None and tail_x > x_te) else 1.0
        return min((point[0] - x_te) / l_h, 1.0) * (1.0 - flow['deda']), 'behind the wing'
    return 1.0, 'at the wing'


def slipstream(wake, panels):
    '''The share of every surface panel inside a propeller wake (Main.run_wake 'interactions').'''
    out = []
    for it in (wake or {}).get('interactions', []):
        if it.get('direction') != 'aft':          # lift rotors are stopped in wing-borne flight
            continue
        group = it['source'].split(' #')[0]
        wres = (wake.get('rotors') or {}).get(group)
        if wres is None:
            continue
        target = it['target']
        base, side = (target[:-4], target[-2]) if target.endswith((' (R)', ' (L)')) else (target, '')
        for k, p in enumerate(panels):
            if p['name'] == base and p['side'] == side:
                out.append(dict(panel=k, target=target, source=it['source'], group=group,
                                fraction=float(it['fraction']), w=float(it['w']), T_ref=float(wres['op']['T']),
                                V_ref=float(wres['op']['V']), A=np.pi * float(wres['op']['R']) ** 2))
    return out

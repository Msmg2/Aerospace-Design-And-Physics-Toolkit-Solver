'''
The tails and the other wing-like surfaces of the stability model: one panel
per side (a single fin on the centre plane: one panel), with

  eta        the dynamic pressure ratio: the surface's own 'eta', or 0.9
             behind the main wing and 1.0 otherwise (tail_eta)
  downwash   at a horizontal tail behind a main wing: d eps / d alpha
             (DATCOM or the simple formula, StabilityCharts.Downwash), kept
             as eps = k CL_w with k = (d eps / d alpha) / CL_a,w
  sidewash   at a vertical tail: Nelson's eta_v (1 + d sigma / d beta)
             (StabilityCharts.Downwash.fin_sidewash) gives d sigma / d beta
             with the default eta of the fin, so that the product is
             Nelson's value when eta is not typed in
  control    elevator on a horizontal tail, rudder on a vertical tail:
             tau from the chord fraction (Nelson Fig. 2.21) and K_b, the
             share of the side's area within the control's span; sign so that
             a positive elevator gives more lift and a positive rudder a side
             force to the right (Nelson)

tail_eta(surface, behind) -> eta
surface_panels(aircraft, T, aero, wings, S, downwash, notes) -> [panel]

Overview in AircraftStability.py.
'''
import numpy as np

import Geometry as GEO
from StabilityModel.Axes import MIRROR, unit, axial_mirror
from StabilityModel.SurfaceGeometry import planform_data, span_fraction, quarter_chords, tail_distances
from StabilityCharts.ControlEffectiveness import flap_effectiveness
from StabilityCharts.Downwash import downwash_gradient, fin_sidewash

CONTROL_KINDS = {'wing': 'ailerons', 'htail': 'elevator', 'vtail': 'rudder'}
ETA_BEHIND = 0.9                  # default tail dynamic pressure ratio behind the main wing


def tail_eta(s, behind):
    '''Dynamic pressure ratio of a surface: its own 'eta', or 0.9 behind the main wing, 1.0 otherwise.'''
    if s.get('eta') is not None:
        return float(s['eta'])
    return ETA_BEHIND if behind else 1.0


def surface_panels(aircraft, T, aero, wings, S, downwash, notes):
    '''
    The panels of every included surface other than the main wings.

    aero     : {name: SurfaceAero results};  wings: Wings.main_wings items
    S        : reference area [m^2];  downwash: 'datcom' or 'simple'
    notes    : a list that receives the remarks for the log

    Panel: name, group (role), side ('R', 'L' or ''), S (this side) [m^2], a,
    alpha0 [rad], r (aerodynamic centre) [m], n, c, couple_axis (unit vectors),
    MAC, Cm_ac, CD0, kd, eta, eta_typed, behind, rates (True), sidewash
    (d sigma / d beta), F_side (Nelson's eta_v (1 + d sigma / d beta)), z_w,
    eps = [dict(wing, a_w, deda, k, l_H, h_H)], control (or None), AR.
    '''
    ac = aircraft
    x_wing = min(w['t'][0] for w in wings)        # root leading edge of the foremost main wing
    W0 = max(wings, key=lambda w: w['S'])
    fus = ac['fuselage'] if ac['design'] != 'multicopter' else None
    panels = []
    for name, s in ac['surfaces'].items():
        if not s['include'] or s['role'] == 'wing' or name not in aero:
            continue
        r, R, t = aero[name], T[name]['R'], T[name]['t']
        pair = GEO.surface_pair(s, T[name])
        pd = planform_data(s)
        behind = bool(t[0] > x_wing)
        area = 0.5 * float(r['S'])                # each side (a single panel: its own area)
        n_own = unit(np.array([0.0, -pd['tan_dihedral'], 1.0]))
        point = t + R @ np.array([r['x_ac'], pd['y_mac'], pd['z_mac']])
        sides = [('R' if pair else '', point, R @ n_own, R[:, 0].copy(), R[:, 1].copy())]
        if pair:
            sides.append(('L', point * MIRROR, sides[0][2] * MIRROR, sides[0][3] * MIRROR,
                          axial_mirror(sides[0][4])))

        eps = []
        if s['role'] == 'htail':
            tail_c4 = quarter_chords(s, T[name], pd)[1]
            for w in wings:
                l_H, h_H = tail_distances(w['root_c4'], tail_c4)
                deda = downwash_gradient(downwash, w['a'], w['AR'], w['taper'], w['sweep_c4'], w['b'], l_H, h_H)
                if deda > 0:
                    eps.append(dict(wing=w['name'], a_w=w['a'], deda=deda, k=deda / w['a'] * w['S'] / S,
                                    l_H=l_H, h_H=h_H))

        sidewash, F_side, z_w = 0.0, None, None
        if s['role'] == 'vtail':
            if fus is not None:
                z_w = float(T['body']['t'][2] - W0['root_c4'][2])
                F_side = fin_sidewash(area * (2 if pair else 1), S, W0['sweep_c4'], z_w, fus['D'], W0['AR'])
            else:
                F_side = fin_sidewash(area * (2 if pair else 1), S, W0['sweep_c4'], 0.0, 1.0, W0['AR'])
            sidewash = F_side / (ETA_BEHIND if behind else 1.0) - 1.0

        control = None
        ctl = s.get('control')
        if ctl and s['role'] in ('htail', 'vtail'):
            control = dict(kind=CONTROL_KINDS[s['role']], cf=float(ctl['cf']), tau=flap_effectiveness(ctl['cf']),
                           Kb=span_fraction(pd, ctl['span0'] * pd['span'], ctl['span1'] * pd['span']),
                           d_max=float(ctl['d_max']))
        elif ctl and s['role'] == 'other':
            notes.append('%s: a control surface on an "Other surface" has no kind (the role sets it); '
                         'left out' % name)
        for side, pt, n, c, axis in sides:
            ctl_side = None
            if control is not None:
                sign = 1.0 if control['kind'] == 'elevator' else float(np.sign(n[1]) or 1.0)
                ctl_side = dict(control, sign=sign)
            panels.append(dict(name=name, group=s['role'], side=side, S=area, a=float(r['CL_alpha']),
                               alpha0=float(np.radians(r['alpha_L0'])), r=pt, n=n, c=c, couple_axis=axis,
                               MAC=float(r['MAC']), Cm_ac=float(r['Cm_ac']), CD0=float(r['CD0']),
                               kd=1.0 / (np.pi * float(r['e']) * float(r['AR'])), eta=tail_eta(s, behind),
                               eta_typed=s.get('eta'), behind=behind, rates=True, sidewash=sidewash,
                               F_side=F_side, z_w=z_w, eps=eps, control=ctl_side, AR=float(r['AR'])))
    return panels

'''
The flight condition, the mission and the loading cases of a design worked out from the spec part
(Docs/Parameter_Sheet_Plan.md, Stage 2).

first_flight(e)        a first flight condition (the spec's cruise speed, else 15 m/s; its altitude, else 120 m)
                       for the neutral point
flight_and_mission(e)  cruise speed: the spec's, else 1.6 x the stall speed sqrt(2 m g / (rho S CL_max)) with the
                       CL_max of the polar (1.2 when it has none); the mission of the layout from the cruise speed and
                       altitude and the range (two cruise legs of range / 2) or the endurance (the loiter fills it)
                       (neither: two legs of 10 km and a loiter of 5 min); the powertrain: pack energy of the battery,
                       motor 0.82, ESC 0.95, 10 W for the avionics, reserve 0.2, extra drag area 0.002 m2 +
                       0.002 m2 per lift rotor (stopped propellers, mounts, antennas)
loading_cases(e)       "No payload" (with a payload) and "Battery 3 cm aft"
'''
import math

import Main
from Sheet import Typical as TY

SEG = ('kind', 'name', 'h', 'V', 'rate', 'time', 'dist')


def first_flight(e):
    V = e.spec.get('cruise_speed', 15.0)
    h = e.spec.get('cruise_altitude', TY.CRUISE_ALTITUDE)
    e.an['flight'] = dict(e.an['flight'], V=V, h=h)


def _mark_list(e, part, d, rule):
    for k, v in d.items():
        if (part, k) not in e.typed:
            e.marks[(part, k)] = ('estimated', rule)


def _segments(e, V, h, dist, loiter):
    seg = Main.segment
    quad = e.layout == 'quadplane'
    out = []
    if quad:
        out += [seg('hover', 'Take-off hover', time=20.0), seg('vclimb', 'Vertical climb', h=30.0, rate=2.0),
                seg('transition', 'Transition', V=V, time=10.0), seg('climb', 'Climb', h=h, V=V, rate=2.0)]
    else:
        out += [seg('climb', 'Climb', h=h, V=V, rate=1.5)]
    if dist:
        out.append(seg('cruise', 'Cruise out', V=V, dist=dist))
    if loiter:
        out.append(seg('loiter', 'Loiter', V=V, time=loiter))
    if dist:
        out.append(seg('cruise', 'Cruise back', V=V, dist=dist))
    if quad:
        out += [seg('descent', 'Descent', h=30.0, V=V, rate=2.0), seg('transition', 'Back-transition', V=0.0, time=10.0),
                seg('vdescent', 'Vertical descent', h=0.0, rate=1.0), seg('hover', 'Landing hover', time=20.0)]
    else:
        out.append(seg('descent', 'Descent', h=0.0, V=V, rate=2.0))
    return out


def _fixed_time(segs):
    '''time [s] of the segments that are not the loiter (climbs and descents at their rate, cruises at their speed)'''
    t, h = 0.0, 0.0
    for s in segs:
        if s['time'] is not None and s['kind'] != 'loiter':
            t += s['time']
        elif s['kind'] in ('vclimb', 'climb', 'descent', 'vdescent'):
            t += abs(s['h'] - h) / s['rate']
        elif s['kind'] == 'cruise':
            t += s['dist'] * 1000.0 / s['V']
        if s['h'] is not None:
            h = s['h']
    return t


def flight_and_mission(e):
    s = e.spec
    up = e.design()
    W = Main.run_weight(up)['W']
    h = s.get('cruise_altitude', TY.CRUISE_ALTITUDE)
    if 'cruise_speed' in s:
        V, why = s['cruise_speed'], 'spec: cruise_speed'
    else:
        aero = Main.run_aero(up, dict(e.an['flight']))['aircraft']
        CL_max = aero.get('CL_max')
        if CL_max is None or not math.isfinite(CL_max) or CL_max <= 0:
            CL_max = TY.CL_MAX
        _, _, rho, _, _ = Main.AE.ISA(h)
        V_s = math.sqrt(2 * W * Main.G / (rho * aero['S_ref'] * CL_max))
        V = round(TY.STALL_MARGIN * V_s, 1)
        why = '%.1f x the stall speed %.3g m/s (CL_max %.2f, %.3g kg)' % (TY.STALL_MARGIN, V_s, CL_max, W)
    e.put('flight', 'V', V, why, 'spec' if 'cruise_speed' in s else 'estimated')
    e.put('flight', 'h', h, 'spec: cruise_altitude' if 'cruise_altitude' in s else 'typical %.0f m' % TY.CRUISE_ALTITUDE,
          'spec' if 'cruise_altitude' in s else 'estimated')
    e.put('flight', 'alpha', [-4.0, 14.0, 1.0], '')
    V, h = e.get('flight', 'V'), e.get('flight', 'h')
    if 'range' in s:
        dist, how = round(s['range'] / 2, 3), 'spec: range, two cruise legs'
    elif 'endurance' in s:
        dist, how = 0.0, 'spec: endurance'
    else:
        dist, how = TY.LEG_KM, 'no range or endurance in the spec: two legs of %.0f km and a loiter of %.0f min' % (
            TY.LEG_KM, TY.LOITER_S / 60)
    loiter = 0.0 if 'range' in s and 'endurance' not in s else TY.LOITER_S
    segs = _segments(e, V, h, dist, loiter or None)
    if 'endurance' in s:
        loiter = max(s['endurance'] * 60.0 - _fixed_time(segs), 0.0)
        how += ': the loiter fills %.0f min' % s['endurance']
        segs = _segments(e, V, h, dist, round(loiter, 0) or None)
        if loiter <= 0:
            e.note('the endurance %.3g min is shorter than the climbs, cruises and descents of the mission' % s['endurance'])
    e.an['mission']['segments'] = segs
    for i, seg in enumerate(segs):
        _mark_list(e, 'segment %d' % (i + 1), seg, '%s mission: %s' % (e.layout.replace('_', ' '), how))
    cells, mah = s.get('battery') or (4, 5000.0)
    mass, wh = TY.battery_mass(cells, mah)
    n_lift = _lifts(e)
    for key, value, rule in (('battery_mass', None, ''),
                             ('e_spec', round(wh / mass, 1), 'the battery: %.0f Wh in %.3g kg' % (wh, mass)),
                             ('reserve', 0.2, 'typical reserve'), ('eta_motor', 0.82, 'typical small motor'),
                             ('eta_esc', 0.95, 'typical ESC'), ('P_aux', 10.0, 'typical avionics power'),
                             ('f_extra', round(0.002 + 0.002 * n_lift, 4),
                              '0.002 m2 + 0.002 m2 for each of %d lift rotors (stopped propellers, mounts, antennas)' % n_lift),
                             ('h0', 0.0, ''),
                             ('transition', 'hover', '')):
        e.put('mission', key, value, rule)


def _lifts(e):
    if e.layout != 'quadplane' or 'lift' not in e.ac['rotors']:
        return 0
    up = e.design()
    T = Main.GEO.transforms(up)
    return len(Main.GEO.rotor_hubs(up['rotors']['lift'], T['lift']))


def loading_cases(e):
    cases = []
    if e.point('payload'):
        cases.append(Main.loading_case('No payload', 'payload', present=False))
    b = e.point('battery')
    if b:
        cases.append(Main.loading_case('Battery 3 cm aft', 'battery', x=round(b[1][0] + 0.03, 4)))
    if not any(p.startswith('loading case') for p, _ in e.typed):
        e.ac['loading_cases'] = cases
        for i, c in enumerate(cases):
            _mark_list(e, 'loading case %d' % (i + 1), c, 'the payload taken out, and the battery 3 cm aft, for the CG sweep')

'''
The before / after table, the notes and the log of Main.run_resize.

table(res)      [(value, before, after, wanted)] as texts
notes(res)      [text] what the user should look at in the new design
report(res)     the text of the log
'''
import numpy as np

from Resizing.Powertrain import point_mass
from Resizing.Targets import (ARMS, BATTERIES, FUSELAGE_RULES, MARGIN_AT, MOVES, ROTOR_BY, ROTOR_MASSES, TAIL_RULES, TAILS,
                              TARGETS)
from SizingChart.Requirements import AXES, REQUIREMENTS


# words in the reasons of a conflict: what helps
HELP = [(('margin', 'tail', 'wing'), 'a longer tail arm, smaller tail volumes, a higher wing loading, lighter tails, a mass further forward'),
        (('battery', 'rotors', 'propellers'), 'a shorter mission, more Wh per kg, a lighter payload, more room for the rotors, lighter motors')]


def _num(v, form):
    return '-' if v is None or not np.isfinite(v) else form % v


def _needed(p):
    '''(what the chart needs at the design, what the design has) on the axis shown; (None, None) without a curve'''
    c = p.get('chart') or {}
    d = c.get('design')
    if not d or not d.get('needs'):
        return None, None
    if c['column'] == 'TW_static':
        return d['needs'][d['by']], d['value']
    # (on the other axes the design has another value on every curve: that of the most demanding one)
    return d['needs'][d['by']], d['has'].get(d['by'])


def _power_rows(res, row):
    '''the rows of the battery, the mission, the propellers and the lift rotors'''
    b, s, rows = res['before'], res['settings'], []

    def mass(name):
        def of(p):
            n = point_mass(p['ac'], name)
            return next((float(m) for k, m, _, _ in p['ac']['point_masses'] if k == n), None)
        return of

    def flown(f):
        return lambda p: None if not p.get('power') else f(p['power']['mission'])
    if point_mass(b['ac'], 'payload') and s['payload'] is not None:
        rows.append(row('Payload [kg]', mass('payload'), '%.3f', '%g' % s['payload']))
    if point_mass(b['ac'], 'battery'):
        rows.append(row('Battery [kg]', mass('battery'), '%.3f'))
    if b.get('power'):
        size = s['battery'] if 'battery' in res['sized'] else 'keep'
        rows += [row('Mission: range [km]', flown(lambda m: m['dist']), '%.2f', '%g' % s['range'] if size == 'range' else ''),
                 row('Mission: flight time [min]', flown(lambda m: m['t_total'] / 60.0), '%.1f', '%g' % s['endurance'] if size == 'endurance' else ''),
                 row('Mission: energy used [Wh]', flown(lambda m: m['E_used']), '%.0f'),
                 row('Mission: charge at landing [%]', flown(lambda m: 100.0 * m['soc_end']), '%.1f', '%.1f' % (100.0 * res['reserve']) if size != 'keep' else ''),
                 row('Mission: largest C-rate [1/h]', flown(lambda m: m['C_max']), '%.1f', '' if s['C_max'] is None else '<= %g' % s['C_max'])]
    for role, word in (('propulsion', 'Propeller'), ('lift', 'Lift rotor')):
        groups = [n for n, r in b['ac']['rotors'].items() if r['include'] and r['role'] == role and r['positions']]
        for n in groups if b.get('power') or role in res['sized'] else ():
            name = '%s%s' % (word, ' %s' % n if len(groups) > 1 else '')

            def of(key, factor=1.0, n=n):
                return lambda p: factor * p['ac']['rotors'][n][key]
            rows += [row(name + ' diameter [m]', of('R', 2.0), '%.4f'), row(name + ' rpm', of('rpm'), '%.0f'),
                     row(name + ' mass with motor, each [kg]', of('mass'), '%.3f')]
        if groups and b.get('power'):
            rows.append(row('Shaft power a %s motor needs [W]' % ('propeller' if role == 'propulsion' else 'lift rotor'),
                            lambda p, role=role: None if not p.get('power') else p['power']['motors'].get(role), '%.0f'))
            if role == 'propulsion':
                rows.append(row('Thrust needed [% of the largest there]', lambda p: None if not p.get('power') else 100.0 * p['power'].get('used', np.nan), '%.1f'))
    return rows


def table(res):
    b, a, s = res['before'], res['after'], res['settings']
    points, winged = [b, a], b['geo']['S'] is not None

    def row(name, f, form, want=''):
        return (name,) + tuple('-' if p is None else _num(f(p), form) for p in points) + (want,)
    want = {k: '' if s[k] is None else '%g' % s[k] for k in ('V_H', 'V_V')}
    margin = '' if s['SM'] is None else '%.1f' % (100.0 * s['SM'])
    rows = [row('Mass [kg]', lambda p: p['mass'], '%.3f'),
            row('CG x [m]', lambda p: p['CG'][0], '%.4f')]
    power = _power_rows(res, row)
    hover = []
    if b.get('hover'):
        hover = [row('Hover T/W', lambda p: (p.get('hover') or {}).get('TW'), '%.3f', '' if 'lift' not in res['sized'] else '%g' % res['TW_hover']),
                 row('Most loaded lift rotor [% of its largest thrust]', lambda p: 100.0 * (p.get('hover') or {}).get('share', np.nan), '%.0f')]
    if not winged:
        return rows + power + hover
    rows += [row('W/S [N/m²]', lambda p: p['WS'], '%.1f', '' if res['WS'] is None else '%.1f' % res['WS']),
            row('Wing area [m²]', lambda p: p['geo']['S'], '%.3f'),
            row('Wing span [m]', lambda p: p['geo']['b'], '%.3f'),
            row('Wing MAC [m]', lambda p: p['geo']['c'], '%.4f'),
            row('Wing root x [m]', lambda p: p['geo']['x_LE'], '%.4f')]
    for key, word in (('V_H', 'Horizontal tail'), ('V_V', 'Vertical tail')):
        if b['geo']['tails'][key] is None:
            continue

        def of(p, what, key=key):
            return p['geo']['tails'][key][what]
        rows += [row(word + ' area [m²]', lambda p, of=of: of(p, 'S'), '%.3f'),
                 row(word + ' root x [m]', lambda p, of=of: of(p, 'x_LE'), '%.4f'),
                 row(word + ' arm [m]', lambda p, of=of: of(p, 'arm'), '%.3f'),
                 row(word + ' volume %s' % key, lambda p, of=of: of(p, 'V'), '%.4f', want[key])]
    if s['move'] == 'mass':
        rows.append(row('%s x [m]' % s['mass'], lambda p: next((float(q[0]) for n, _, q, _ in p['ac']['point_masses'] if n == s['mass']), None), '%.4f'))
    if b['geo']['lift'] is not None:
        rows.append(row('Centre of the lift rotors x [m]', lambda p: p['geo']['lift'], '%.4f'))
    if b['geo']['L'] is not None:
        rows.append(row('Fuselage length [m]', lambda p: p['geo']['L'], '%.3f'))
    rows.append(row('Neutral point x [m]', lambda p: p['x_np'], '%.4f'))
    rows.append(row('Static margin, design CG [% MAC]', lambda p: 100.0 * p['SM_design'], '%.2f', margin if s['margin_at'] == 'design' else ''))
    if b['SM_cases']:
        rows.append(row('Static margin, most aft case [% MAC]', lambda p: 100.0 * min([p['SM_design']] + list(p['SM_cases'].values())), '%.2f',
                        margin if s['margin_at'] == 'cases' else ''))
    rows.append(row('Angle of attack to trim [deg]', lambda p: p['alpha'], '%.2f'))
    if b['elevator']:
        rows.append(row('Elevator to trim [deg]', lambda p: p['de'], '%.2f'))
    if _needed(b)[0] is not None:
        axis = AXES[b['chart']['axis']]
        rows.append(row('%s needed by the requirements' % axis, lambda p: _needed(p)[0], '%.4f'))
        rows.append(row('%s of the propellers' % axis, lambda p: _needed(p)[1], '%.4f'))
    return rows + power + hover


def notes(res):
    a, b, s, out = res['after'], res['before'], res['settings'], []
    a = a or b
    need, has = _needed(a)
    if need is not None and has is not None and np.isfinite(has) and has < need * (1.0 - 1e-3):
        out.append('the propellers give a %s of %.4f, the requirements need %s'
                   % (AXES[a['chart']['axis']], has, '%.4f' % need if np.isfinite(need) else 'more than any propeller of this kind gives'))
    missed = [r['name'].lower() for r in ((a.get('chart') or {}).get('rows') or []) if r['kind'] == 'WS' and a['WS'] > r['need'] * 1.003]
    if missed:
        out.append('the wing loading is too high for the ' + ' and the '.join(missed))
    if a.get('hover'):
        if not a['hover']['ok']:
            out.append('the lift rotors cannot balance the new CG in hover: move them, or let the wing and the lift rotors move together')
        elif a['hover']['share'] > 1.0 + 1e-3:
            out.append('in hover the most loaded lift rotor needs %.0f %% of its largest thrust' % (100.0 * a['hover']['share']))
    if any(v is not None for v in a['ac']['inertia'].values()):
        out.append('typed moments of inertia stay as they are')
    p = a.get('power')
    if p:
        if p['enlarged']:
            out.append('the propellers are too weak for the mission (%s): its power is that of larger ones' % p['critical'])
        if 'battery' in res['sized'] and p['battery'][1] == 'power':
            out.append('the battery is sized by its largest C-rate, not by the energy')
        stalled = [x['name'] for x in p['mission']['segments'] if 'WING STALLED' in x['note']]
        if stalled:
            out.append('the wing stalls in the mission (%s): fly these segments faster' % ', '.join(stalled))
        if s['propulsion'] != 'none' and p['critical'] and 'propulsion' in res['sized']:
            out.append('the propellers are sized by: %s' % p['critical'])
        for role, word in (('propulsion', 'propellers'), ('lift', 'lift rotors')):
            for n, r in a['ac']['rotors'].items():
                if r['include'] and r['role'] == role and r['P_max'] is not None and p['motors'].get(role, 0.0) > r['P_max'] * 1.002:
                    out.append('a motor of the %s "%s" needs %.0f W, more than its largest shaft power of %.0f W' % (word, n, p['motors'][role], r['P_max']))
    if a['geo']['S'] is None:
        return out
    half, moved = 0.5 * a['geo']['b'], abs(a['geo']['b'] - b['geo']['b']) > 1e-6
    for name, r in a['ac']['rotors'].items():
        if moved and r['include'] and r.get('parent') == a['geo']['main'] and any(abs(p[1]) > half for p in r['positions']):
            out.append('rotors %s now sit outside the wing they are attached to' % name)
    return out


def share_text(res):
    '''what has given way in a conflict, as the end of a sentence'''
    s = res['settings']
    if res['share'] >= 1.0:
        return ''
    if res['share'] <= 0.0:
        return ', with the tails as they are' if s['gives'] != 'share' else ', with the present margin and tails'
    return ': %s %.0f %% of the way from the present to the wanted value' % (
        'the tail volumes have gone' if s['gives'] != 'share' else 'all targets have gone', 100.0 * res['share'])


def report(res):
    s, a, winged = res['settings'], res['after'], res['before']['geo']['S'] is not None
    print('Resizing the design (Design/AircraftSizing.py)')
    if res['WS'] is not None:
        print('  wing area for W/S = %.2f N/m^2 (%s point of the chart)' % (res['WS'], res['WS_from']))
    elif winged:
        print('  wing area kept')
    for key in TARGETS if winged else ():
        if s[key] is None:
            print('  %s: no target' % TARGETS[key][0])
        elif key == 'SM':
            print('  static margin %.1f %% of the MAC at the %s: %s%s' % (100.0 * s[key], MARGIN_AT[s['margin_at']][0].lower() + MARGIN_AT[s['margin_at']][1:]
                                                                        if s['margin_at'] == 'cases' else MARGIN_AT[s['margin_at']],
                                                                        MOVES[s['move']][0].lower() + MOVES[s['move']][1:],
                                                                        ' (%s)' % s['mass'] if s['move'] == 'mass' else ''))
        else:
            rule = TAIL_RULES[s[TAILS[key]]]
            print('  %s %g, arm from the %s: %s' % (TARGETS[key][0].lower(), s[key], ARMS[s['arm']] if s['arm'] == 'cg' else ARMS[s['arm']].lower(),
                                                    rule[0].lower() + rule[1:]))
    if winged:
        print('  fuselage: %s' % (FUSELAGE_RULES[s['fuselage']][0].lower() + FUSELAGE_RULES[s['fuselage']][1:]))
    if 'battery' in res['sized']:
        goal = {'range': ' of %g km' % (s['range'] or 0), 'endurance': ' of %g min' % (s['endurance'] or 0)}.get(s['battery'], '')
        text = BATTERIES[s['battery']]
        print('  battery: %s%s, reserve %.0f %%%s' % (text[0].lower() + text[1:], goal, 100.0 * res['reserve'],
                                                       '' if s['C_max'] is None else ', at most %g C' % s['C_max']))
    for role, key, word in (('propulsion', 'prop_by', 'propellers'), ('lift', 'lift_by', 'lift rotors')):
        if role in res['sized']:
            by, mass = ROTOR_BY[s[key]], ROTOR_MASSES[s['rotor_mass']]
            print('  %s: %s%s, mass %s' % (word, by[0].lower() + by[1:], '' if s['rotor_rule'] == 'match' else ', only grow',
                                           mass[0].lower() + mass[1:]))
    if res['ok']:
        print('\n  Every target is met (%d passes, %d designs).' % (res['passes'], res['designs']))
    else:
        print('\n  NOT ALL TARGETS CAN BE MET (%d passes, %d designs)' % (res['passes'], res['designs']))
        for r in res['reasons']:
            print('    - %s' % r)
        for words, text in HELP:
            if any(w in r for w in words for r in res['reasons']):
                print('  What helps: %s.' % text)
        if a is not None:
            print('  Shown is the closest design%s. It can%s be applied.' % (share_text(res), '' if res['applies'] else 'not'))
    if a is not None:
        print('\n  %-48s %12s %12s %10s' % ('', 'before', 'after', 'wanted'))
    else:
        print('\n  %-48s %12s %12s %10s' % ('', 'now', '', 'wanted'))
    for r in table(res):
        print('  %-48s %12s %12s %10s' % r)
    for w in res['notes']:
        print('  NOTE: %s' % w)

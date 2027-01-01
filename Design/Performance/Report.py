'''
The log of Main.run_performance (printed), and the rows of its results table.

report(res)          the text
table(res)           [(group, name, value (text), remark)], for the log and the GUI
'''
import numpy as np

from Performance.TakeOff import METHODS


def _num(v, form='%.1f', unit=''):
    if v is None or np.isnan(v):
        return '-'
    if np.isinf(v):
        return 'no limit found'
    return (form % v) + (' ' + unit if unit else '')


def table(res):
    s, lv, cl, pr, tn = res['settings'], res['level'], res['climb'], res['profile'], res['turn']
    rows = []

    def row(group, name, value, remark=''):
        rows.append((group, name, value, remark))
    lim, g = lv['limits'], 'Level flight at %.0f m' % res['h']
    row(g, 'Stall speed', _num(lim['V_stall'], '%.2f', 'm/s'), 'clean, CL_max %.3f' % res['CL_max']['clean'])
    row(g, 'Maximum speed', _num(lim['V_max'], '%.2f', 'm/s'),
        lim['reason'] or ('limited by the motor power' if lim['limited'] else
                          {'fans': 'full throttle of the fans', 'both': 'full power of the propellers and fans'}.get(
                              res.get('pushers'), 'full collective of the propellers')))
    if lim['ok'] and not lim['stall']:
        row(g, 'Lowest speed', _num(lim['V_min'], '%.2f', 'm/s'), 'below it the thrust is too small')
    row(g, 'Best lift to drag ratio', _num(lv['LD'], '%.2f'), 'at %s' % _num(lv['V_LD'], '%.2f', 'm/s'))
    row(g, 'Least shaft power', _num(lv['P_min'], '%.0f', 'W'), 'at %s' % _num(lv['V_P'], '%.2f', 'm/s'))
    if cl:
        g = 'Climb at %.0f m' % res['h']
        row(g, 'Best rate of climb', _num(cl['rate_max'], '%.2f', 'm/s'), 'at %s' % _num(cl['V_Y'], '%.2f', 'm/s'))
        row(g, 'Steepest climb', _num(np.degrees(cl['gamma_max']), '%.2f', 'deg'), 'at %s' % _num(cl['V_X'], '%.2f', 'm/s'))
        row(g, 'Service ceiling', _num(pr['service'], '%.0f', 'm'), 'best climb falls to %g m/s' % s['roc_service'])
        row(g, 'Absolute ceiling', _num(pr['absolute'], '%.0f', 'm'), 'no climb left')
    if tn and tn['ok']:
        g = 'Level turn at %.0f m' % res['h']
        i = int(np.nanargmax(tn['n']))
        row(g, 'Largest load factor', _num(tn['n'][i], '%.2f'), 'at %.1f m/s, limited by the %s' % (tn['V'][i], tn['by'][i]))
        for name, key, i in (('Tightest turn', 'tightest', tn['tightest']), ('Fastest turn', 'fastest', tn['fastest'])):
            if i is not None:
                row(g, name, _num(tn['radius'][i], '%.1f', 'm') if key == 'tightest' else _num(tn['rate'][i], '%.1f', 'deg/s'),
                    'at %.1f m/s, n = %.2f' % (tn['V'][i], tn['n'][i]))
    for key, name, parts in (('take_off', 'Take-off', (('s_run', 'ground run'), ('s_rotate', 'rotation'),
                                                       ('s_transition', 'transition'), ('s_climb', 'climb'))),
                             ('landing', 'Landing', (('s_approach', 'approach'), ('s_flare', 'flare'),
                                                     ('s_free', 'free roll'), ('s_brake', 'braking')))):
        r, g = res[key], '%s at %.0f m' % (name, s['h_runway'])
        if not r['ok']:
            row(g, name, 'not possible', r['reason'])
            continue
        row(g, 'Ground run', _num(r['ground'], '%.1f', 'm'), 'wheels on the ground; %s' % METHODS[r['method']].lower())
        row(g, 'Total over %g m' % s['h_obst'], _num(r['total'], '%.1f', 'm'),
            ', '.join('%s %.1f' % (label, r[k]) for k, label in parts))
        if key == 'take_off':
            row(g, 'Lift-off speed', _num(r['V_LOF'], '%.2f', 'm/s'), '1.1 x the stall speed, CL_max %.3f; climbs away at %.1f deg'
                % (res['CL_max']['take-off'], r['gamma']))
        else:
            row(g, 'Approach speed', _num(r['V_A'], '%.2f', 'm/s'), 'touch-down at %.2f m/s, CL_max %.3f'
                % (r['V_TD'], res['CL_max']['landing']))
    hv = res['hover']
    if hv:
        row('Hover at %.0f m' % s['h_runway'], 'Largest thrust to weight', _num(hv['TW'], '%.2f'),
            hv['reason'] or '%d lift rotors, %.0f N together' % (hv['count'], hv['T']))
    return rows


def report(res):
    s = res['settings']
    print('Performance of the design (Design/AircraftSizing.py; Gudmundsson, General Aviation Aircraft Design)')
    print('  mass %.3f kg, wing area %.3f m^2, W/S = %.2f N/m^2, static thrust %s, T/W = %s'
          % (res['mass'], res['S'], res['WS'], _num(res['T_static'], '%.1f', 'N'), _num(res['TW'], '%.3f')))
    p = res['parabola']
    print('  drag at %.1f m/s: CD = %.5f + %.5f CL^2 (from the polar)' % (p['V'], p['CD0'], p['k']))
    if res['rated']:
        print('  the motors of the propellers give at most %.0f W together' % res['rated'])
    print('  ground: friction %g rolling, %g braking; obstacle %g m; %s' % (s['mu_roll'], s['mu_brake'], s['h_obst'],
                                                                          METHODS[s['method']].lower()))
    last = None
    for group, name, value, remark in table(res):
        if group != last:
            print('\n  [%s]' % group)
            last = group
        print('    %-26s %16s  %s' % (name, value, remark))

'''
The log of Main.run_sizing (printed), and the rows of its results tables.

requirement_table(res)   [(name, asked for, needed, given at the point, met, this design)]
point_table(res)         [(name, this design, suggested, chosen)]
report(res)              the text
'''
import numpy as np

from SizingChart.Requirements import AXES, BASES, DISTANCES, DRAG_RULES, REQUIREMENTS

UNITS = {'TW_static': '-', 'TW': '-', 'PW': 'W/N'}


def _num(v, form='%.4f'):
    return '-' if v is None or not np.isfinite(v) else form % v


def _name(key, s):
    name = REQUIREMENTS[key][0]
    if key == 's_to':
        name += ' (%s)' % DISTANCES[s['to_kind']].lower()
    if key == 's_ldg':
        name += ' (%s)' % DISTANCES[s['ldg_kind']].lower()
    return name


def requirement_table(res):
    s, rows = res['settings'], []
    for r in res['rows']:
        asked = ('%g %s' % (r['typed'], r['unit'])).strip()
        if r['kind'] == 'WS':
            need, gives = 'W/S <= %s' % _num(r['need'], '%.1f'), _num(res['at']['WS'], '%.1f')
        else:
            need, gives = '%s >= %s' % (AXES[res['axis']], _num(r['need'])), _num(res['at']['value'])
        rows.append((_name(r['key'], s), asked, need, gives, 'yes' if r['met'] else 'NO', 'yes' if r['met_now'] else 'no'))
    h = res['hover']
    if h:
        given = '-' if h['has'] is None else 'not known' if not np.isfinite(h['has']) else '%.3f' % h['has']
        rows.append((_name('TW_hover', s), '%g' % h['TW'], 'lift rotors %.0f N' % h['need'], given, 'yes' if h['ok'] else 'NO',
                     'yes' if h['ok'] else 'no'))
    return rows


def point_table(res):
    points = [res['design'], res['suggested'], res['chosen']]
    W, axis = res['W'], AXES[res['axis']]

    def row(name, f, form):
        return (name,) + tuple('-' if p is None else _num(f(p), form) for p in points)

    def force(p):
        '''value x weight (a point set by a W/S limit alone has no value)'''
        return None if p['value'] is None else p['value'] * W
    rows = [row('W/S [N/m²]', lambda p: p['WS'], '%.1f'),
            row('Wing area [m²]', lambda p: p['S'], '%.3f'),
            row('Span [m]', lambda p: p['span'], '%.3f'),
            row('%s [%s]' % (axis, UNITS[res['column']]), lambda p: p['value'], '%.4f'),
            row('Lowest %s that meets all [%s]' % (axis, UNITS[res['column']]), lambda p: p['needs'][p['by']] if p['needs'] else np.nan, '%.4f')]
    if res['column'] == 'TW_static':
        rows.append(row('Static thrust [N]', force, '%.1f'))
    elif res['column'] == 'PW':
        rows.append(row('Shaft power [W]', force, '%.0f'))
    else:
        rows.append(row('Thrust at the condition [N]', force, '%.1f'))
    rows.append(('Set by',) + tuple('-' if p is None or p['by'] is None else REQUIREMENTS[p['by']][0] for p in points))
    return rows


def report(res):
    s = res['settings']
    print('T/W against W/S (Design/AircraftSizing.py; Gudmundsson, General Aviation Aircraft Design, section 3.2)')
    print('  mass %.3f kg (kept), aspect ratio %.2f, %s' % (res['mass'], res['AR'], DRAG_RULES[s['drag_rule']][0].lower() + DRAG_RULES[s['drag_rule']][1:]
                                                          if s['drag_rule'] == 'size' else DRAG_RULES[s['drag_rule']]))
    print('  axis %s%s' % (AXES[res['axis']], ', ' + BASES[s['basis']].lower() if res['axis'] == 'TW' else ', shaft power at the condition of each requirement'))
    if not res['keys']:
        print('  No requirement is given.')
        return
    if res['reason']:
        print('  %s' % res['reason'])
    if res['rows'] or res['hover']:
        print('\n  %-48s %12s %22s %10s %5s %12s' % ('requirement', 'asked', 'needs', 'point', 'met', 'design now'))
        for r in requirement_table(res):
            print('  %-48s %12s %22s %10s %5s %12s' % r)
    print('\n  %-34s %22s %22s %22s' % ('point', 'this design', 'suggested', 'chosen'))
    for r in point_table(res):
        print('  %-34s %22s %22s %22s' % r)
    for w in res['warnings']:
        print('  NOTE: %s' % w)

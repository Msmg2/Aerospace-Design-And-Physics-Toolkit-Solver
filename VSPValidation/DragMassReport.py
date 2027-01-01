'''
The tables and plot data of Stage 2 in the Validation Report.

write(s)   from the stored results of the stage (DragMassStage.py); returns the
           numbers the text quotes

Overview in VSPValidation.py; how a table is written: VspTables.py.
'''
import numpy as np

import VspSettings as SET
from DragMassStage import FREE, GROUPS, SAME, verdict
from VspTables import NOT, case_name, csv, num, pct, table

UNITS = {'m^2': 'm$^2$', 'm^3': 'm$^3$', 'kg/m^3': 'kg/m$^3$', 'm^2/s': 'm$^2$/s', 'kg m^2': 'kg\\,m$^2$'}
EQUATION = {'HOERNER': 'Hoerner', 'DATCOM': 'DATCOM', 'TORENBEEK': 'Torenbeek', 'KROO': 'Kroo', 'SHEVELL': 'Shevell', 'COVERT': 'Covert',
            'EDET_CONV': 'EDET', 'JENKINSON_WING': 'Jenkinson', 'SCHEMENSKY_4_SERIES_AF': 'Schemensky', 'HOERNER_STREAMBODY': 'Hoerner',
            'JENKINSON_FUSE': 'Jenkinson', 'SCHEMENSKY_FUSE': 'Schemensky'}


def text(label):
    '''a case or quantity for LaTeX'''
    return case_name(label.replace(' %', '\\,\\%'))


def unit(u):
    return UNITS.get(u, u)


def value(v):
    '''a number with five significant digits, whatever its size'''
    if v == 0.0:
        return '$0$'
    e = int(np.floor(np.log10(abs(v))))
    if e < -4 or e > 5:
        return '$%.4f \\times 10^{%d}$' % (v / 10.0 ** e, e)
    return '$%.*f$' % (max(0, 4 - e), v)


def _state(i):
    ok = verdict(i)[0]
    return 'Pass' if ok else 'Above 1\\,\\%' if ok is False else 'No limit' if not i['limited'] else 'Not accepted'


def _items(name, items, caption, label, how=False, size='footnotesize'):
    rows, last = [], None
    for i in items:
        rows.append([text(i['case']) if i['case'] != last else '', text(i['quantity']) + (' [%s]' % unit(i['unit']) if i['unit'] else ''),
                     value(i['adapts']), value(i['vsp']), pct(i['diff'])] + ([i['how']] if how else []) + [_state(i)])
        last = i['case']
    table(name, '@{}llccc%sl@{}' % ('l' if how else ''), ['Case', 'Quantity', 'ADAPTS', 'OpenVSP', 'Diff. [\\%]']
          + (['Part of'] if how else []) + ['Result'], rows, caption, label, size=size)


def write(s):
    '''Every table and plot file of the stage.'''
    items = s['items']
    by = {g: [i for i in items if i['group'] == g] for g in GROUPS}
    limited = [i for i in items if i['limited']]
    v = [verdict(i)[0] for i in limited]

    rows = []
    for free in (False, True):
        rows.append('\\multicolumn{6}{@{}l}{\\emph{%s}} \\\\' % ('Compared only, there is no limit' if free else 'The limit of 1\\,\\% applies'))
        for g, name in GROUPS.items():
            if (g in FREE) != free:
                continue
            own = by[g]
            top = max(own, key=lambda i: abs(i['diff']))
            inside = sum(abs(i['diff']) <= SET.LIMIT for i in own)
            rows.append([text(name), '%d' % len(own), '%d' % inside,
                         ('\\textbf{%d}' if not free and inside < len(own) else '%d') % (len(own) - inside), pct(top['diff']),
                         '%s: %s' % (text(top['case']), text(top['quantity']).lower())])
        rows.append('\\addlinespace')
    table('drag_groups', '@{}>{\\raggedright\\arraybackslash}p{0.24\\linewidth}cccc>{\\raggedright\\arraybackslash}p{0.36\\linewidth}@{}',
          ['Group', 'Values', 'Within 1\\,\\%', 'Above', 'Largest [\\%]', 'Largest in'], rows[:-1],
          'Stage 2, by group: how many values were compared, and the largest difference.', 'tab:val-drag-groups', size='footnotesize')

    # atmosphere: one line per altitude
    rows = []
    for h in sorted({i['h'] for i in by['atmosphere']}):
        own = {i['quantity']: i for i in by['atmosphere'] if i['h'] == h}
        rows.append(['%g' % h] + [value(own[q]['adapts']) for q in ('Temperature', 'Pressure', 'Density', 'Speed of sound', 'Kinematic viscosity')]
                    + [pct(max((i['diff'] for i in own.values()), key=abs), 3)])
    table('atmosphere', '@{}rcccccc@{}', ['Altitude [m]', '$T$ [K]', '$p$ [Pa]', '$\\rho$ [kg/m$^3$]', '$a$ [m/s]', '$\\nu$ [m$^2$/s]',
                                         'Largest diff. [\\%]'], rows,
          'The standard atmosphere in ADAPTS, and its largest difference from OpenVSP\'s in any of the five quantities.',
          'tab:val-atmosphere', size='footnotesize')

    _items('drag_chain', by['drag'], 'Parasite drag from speed, altitude and shape, with ADAPTS\'s form factor typed into OpenVSP.',
           'tab:val-drag-chain')
    _items('skin_mass', by['skin'], 'Mass and CG of a skin of 1.6\\,kg/m$^2$ around a wing 12\\,\\% thick (one side) and around bodies.',
           'tab:val-skin', how=True)
    _items('aircraft', by['aircraft'], 'An aircraft of a wing, a tail, a fin, a fuselage, two pods and two point masses, none touching another.',
           'tab:val-aircraft', how=True)

    # inertia: plate and shell side by side
    rows = []
    for a in by['shell']:
        b = [i for i in by['plate'] if (i['case'], i['quantity']) == (a['case'], a['quantity'])][0]
        rows.append([text(a['case']) if a['quantity'] == 'Roll' else '', a['quantity'], value(a['adapts']), value(b['vsp']), pct(b['diff']),
                     value(a['vsp']), pct(a['diff']), _state(a)])
    table('wing_inertia', '@{}llcccccl@{}', ['Wing', 'Axis', 'ADAPTS', 'OpenVSP, thin', 'Diff. [\\%]', 'OpenVSP, 12\\,\\% thick', 'Diff. [\\%]',
                                              'Result, thick'], rows,
          'Moments of inertia of a wing about its own CG, per kg [m$^2$]: against a thin wing, and against the skin of a wing '
          '12\\,\\% thick.', 'tab:val-wing-inertia', size='footnotesize')

    # form factors
    for kind, key, name, head in (('wing', 'tc', 'factors_wing', 'Thickness [\\%]'), ('body', 'fineness', 'factors_body', 'Length / diameter')):
        own = [i for i in by['factors'] if key in i]
        equations = list(own[0]['each'])
        table(name, '@{}r' + 'c' * (len(equations) + 2) + '@{}', [head, 'ADAPTS'] + [EQUATION[e] for e in equations] + ['ADAPTS against mean'],
              [['%g' % (100 * i[key] if kind == 'wing' else i[key]), num(i['adapts'], 3)] + [num(i['each'][e], 3) for e in equations]
               + [pct(i['diff'], 1)] for i in own],
              'Form factor of a %s in ADAPTS and by every formula of OpenVSP. ADAPTS\'s own is the one called %s.'
              % ('wing without sweep' if kind == 'wing' else 'body of revolution', EQUATION[SAME[kind]]),
              'tab:val-factors-' + kind, size='footnotesize')
        csv('drag_' + name, [key, 'adapts', 'low', 'high', 'mean'],
            [[float(100 * i[key] if kind == 'wing' else i[key]), i['adapts'], min(i['each'].values()), max(i['each'].values()), i['vsp']] for i in own])

    # plots: wetted area against thickness, friction against Reynolds number, dihedral
    S = [i for i in by['planform'] if i['case'] == 'Base wing' and i['quantity'] == 'Area'][0]['adapts']
    csv('drag_wetted', ['tc', 'adapts', 'openvsp'], [[100 * i['tc'], i['adapts'] / S, i['vsp'] / S] for i in by['wetted'] if 'tc' in i])
    for name, pick in (('turbulent0', lambda i: i['lam'] == 0.0 and i['M'] == 0.0), ('turbulent5', lambda i: i['lam'] == 0.0 and i['M'] == 0.5),
                       ('laminar', lambda i: i['lam'] == 1.0)):
        csv('drag_friction_' + name, ['Re', 'adapts', 'openvsp'], [[i['Re'], 1e3 * i['adapts'], 1e3 * i['vsp']] for i in by['friction'] if pick(i)])

    # every number
    rows, last, group = [], None, None
    for i in (i for g in GROUPS for i in by[g]):
        if i['group'] != group:
            rows += (['\\addlinespace'] if group else []) + ['\\multicolumn{6}{@{}l}{\\emph{%s}} \\\\*' % text(GROUPS[i['group']])]
            group, last = i['group'], None
        rows.append([text(i['case']) if i['case'] != last else '', text(i['quantity']) + (' [%s]' % unit(i['unit']) if i['unit'] else '')
                     + (' at $Re = %s$' % ('%.0e' % i['Re']).replace('e+0', ' \\times 10^') if 'Re' in i else ''),
                     value(i['adapts']), value(i['vsp']), pct(i['diff']), _state(i)])
        last = i['case']
    table('drag_all', '@{}>{\\raggedright\\arraybackslash}p{0.27\\linewidth}>{\\raggedright\\arraybackslash}p{0.25\\linewidth}cccl@{}',
          ['Case', 'Quantity', 'ADAPTS', 'OpenVSP', 'Diff. [\\%]', 'Result'], rows, 'Stage 2, every comparison.', 'tab:val-drag-all', long=True,
          size='scriptsize')

    def find(group, case, quantity):
        return [i for i in by[group] if case in i['case'] and i['quantity'] == quantity][0]
    hidden = by['hidden'][0]
    low = [i['diff'] for i in by['factors'] if 'tc' in i]
    fat = [i for i in by['factors'] if 'fineness' in i]
    return dict(valDragDate=s['date'], valDragRuns='%d' % s['settings']['runs'], valDragValues='%d' % len(limited), valDragPassed='%d' % v.count(True),
                valDragFailed='%d' % v.count(False), valDragNotAccepted='%d' % sum(not i['accepted'] for i in items),
                valMeasured='%g' % (100 * s['settings']['measured']),
                valWetDihedral='%.1f' % abs(100 * find('wetted', 'Dihedral 10', 'Wetted area')['diff']),
                valMassDihedral='%.1f' % abs(100 * find('skin', 'Dihedral 10', 'Mass of one side')['diff']),
                valWetThick='%.2f' % abs(100 * find('wetted', '24 %', 'Wetted area')['diff']),
                valPitchLow='%.1f' % min(abs(100 * i['diff']) for i in by['shell'] if i['quantity'] == 'Pitch'),
                valPitchHigh='%.1f' % max(abs(100 * i['diff']) for i in by['shell'] if i['quantity'] == 'Pitch'),
                valAircraftLargest='%.2f' % max(abs(100 * i['diff']) for i in by['aircraft']),
                valFactorSame='%.2f' % max(abs(100 * i['diff']) for i in by['factor']),
                valFactorWingLow='%.0f' % min(abs(100 * d) for d in low), valFactorWingHigh='%.0f' % max(abs(100 * d) for d in low),
                valFactorShort='%.0f' % (100 * fat[0]['diff']), valFactorSix='%.0f' % (100 * fat[1]['diff']),
                valMixed='%.0f' % max(abs(100 * i['diff']) for i in by['mixed']), valHidden='%.1f' % (100 * hidden['diff']),
                valHiddenArea='%.2f' % (hidden['whole'] - hidden['vsp']), valNone=NOT)

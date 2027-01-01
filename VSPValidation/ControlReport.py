'''
The tables and plot data of Stage 4 (controls) in the Validation Report.

write(s, old)   from the stored results of the stage (ControlStage.py), and
                results/before_corrections.json: ADAPTS before the corrections of STAB-6 and STAB-7.
                Returns the numbers the text quotes

Overview in VSPValidation.py; how a table is written: VspTables.py.
'''
import numpy as np

import AdaptsControls as ADA
import ControlCases as CASES
import ControlStage as STAGE
import NelsonCharts
from NacaSections import AIRFOILS
from VspTables import MEANING, NOT, SYMBOL, case_name, csv, num, pct, table

DERIVATIVES = tuple(CASES.NAMES[k] for k in CASES.NAMES if k[0] != 'flap')        # Cl_da, Cn_da, CL_de, ...
FROM = {v: k for k, v in CASES.NAMES.items()}
TEMPLATE = dict(ailerons='a25', elevator='e35', rudder='r35')
FIGURES = {'2.21': 'Flap effectiveness', '3.12': 'Yaw factor of the ailerons', '3.11': 'Dihedral effect (Stage 3)'}
CHART_USE = {'2.21': 'all controls', '3.12': '$C_{n\\delta_a}$', '3.11': '$C_{l\\beta}$'}


def _gap(c, q):
    '''ADAPTS against VSPAERO of a control, relative, or None (no result, or near zero)'''
    return c['adapts'][q] / c['vsp'][q] - 1.0 if c['vsp'] and abs(c['vsp'][q]) >= STAGE.NEAR_ZERO else None


def _cell(c, q):
    '''the same for a table: per cent, 0 for a value near zero, a dash without a result'''
    return NOT if not c['vsp'] else '0' if _gap(c, q) is None else pct(_gap(c, q), 0)


def _range(values, digits=0):
    '''"-33 to -31" of differences'''
    v = [100 * x for x in values if x is not None]
    if not v:
        return NOT
    a, b = ('%+.*f' % (digits, x) for x in (min(v), max(v)))
    return '$%s$' % a if a == b else '$%s$ to $%s$' % (a, b)


def write(s, old):
    '''Every table and plot file of the stage.'''
    def of(case, control, airfoil=AIRFOILS[0]):
        return STAGE.find(s, case, control, airfoil)[1]

    def has(case, control, airfoil):
        return any(c['name'] == control and c['vsp'] for r in s['results'] if (r['case'], r['airfoil']) == (case, airfoil) for c in r['controls'])

    def gaps(case, control, q):
        return [_gap(c, q) for r in s['results'] if r['case'] == case for c in r['controls'] if c['name'] == control]
    base = CASES.ADDED

    # the whole aircraft: value, gap, and the factors it is made of
    parts, rows = STAGE.split(s), []
    for d in DERIVATIVES:
        kind, q = FROM[d]
        c, p = of(base, TEMPLATE[kind]), parts.get(d)
        rows.append([SYMBOL[d], MEANING[d], num(c['adapts'][q]), num(c['vsp'][q]), pct(old['base'][AIRFOILS[0]][d] / c['vsp'][q] - 1.0, 0), _cell(c, q)] + (['$%.2f$' % p[k] for k in ('chart', 'surface', 'together')] if p else [NOT] * 3))
    table('ctrl_base', '@{}llccccccc@{}', ['', 'Meaning', 'ADAPTS', 'VSPAERO', '\\multicolumn{2}{c}{Diff. [\\%]}', '\\multicolumn{3}{c}{ADAPTS over VSPAERO, as a product of} \\\\\n & & & & before & now & flap chart & other formulas & effect on each other'],
          rows, 'The controls of the whole aircraft (NACA 0010, 2\\degr), per radian: ailerons of 25\\,\\% chord from 55 to 95\\,\\% of the span, elevator and rudder of 35\\,\\% chord over the whole span. Before: before the two corrections.',
          'tab:val-ctrl-base', size='footnotesize')

    # by airfoil, and by aircraft
    table('ctrl_airfoils', '@{}ll' + 'c' * len(AIRFOILS) + '@{}', ['', 'Meaning'] + ['NACA %s' % a for a in AIRFOILS],
          [[SYMBOL[d], MEANING[d]] + [_cell(of(base, TEMPLATE[FROM[d][0]], a), FROM[d][1]) for a in AIRFOILS] for d in DERIVATIVES],
          'The controls of the whole aircraft at 2\\degr\\ with every airfoil on the wing: ADAPTS against VSPAERO in per cent.', 'tab:val-ctrl-airfoils', size='footnotesize')
    rows = []
    for n in ('wing', 'wing_d4', 'wing_s25', 'wing_ar6', 'wing_ar4', 'tail', 'fin') + CASES.FULL:
        case, own = CASES.CASES[n], []
        for d in DERIVATIVES:
            kind, q = FROM[d]
            seen = any(has(n, TEMPLATE[kind], a) for a in AIRFOILS)
            own.append('' if TEMPLATE[kind] not in [c['name'] for _, c in case['controls']] else _range(gaps(n, TEMPLATE[kind], q)).replace(NOT, '0' if seen else NOT))
        rows.append([case_name(case['label'])] + own)
    table('ctrl_cases', '@{}l' + 'c' * len(DERIVATIVES) + '@{}', ['Aircraft'] + [SYMBOL[d] for d in DERIVATIVES], rows,
          'Every aircraft with the controls of the template: ADAPTS against VSPAERO in per cent, smallest and largest over the airfoils that VSPAERO has a result for. 0: near zero.', 'tab:val-ctrl-cases', size='footnotesize')

    # effectiveness of a flap
    flaps, curve = {a: STAGE.find(s, 'flaps', 'f25', a)[0] for a in AIRFOILS}, []
    tail, fin = STAGE.find(s, 'tail', 'e35')[0], STAGE.find(s, 'fin', 'r35')[0]
    rows = []
    for cf in CASES.CURVE:
        n = 'f%.0f' % (100 * cf)
        wing = [of('flaps', n, a)['vsp']['CL'] / flaps[a]['state']['CL_alpha'] for a in AIRFOILS if has('flaps', n, a)]
        t = of('tail', n.replace('f', 'e'))['vsp']['CL'] / tail['state']['CL_alpha'] if cf in CASES.CHORDS else None
        f = -of('fin', n.replace('f', 'r'))['vsp']['CY'] / fin['state']['CY_beta'] if cf in CASES.CHORDS else None
        ours = ADA.tau(cf)
        printed = float(np.interp(cf, list(NelsonCharts.FLAP) + [0.70], list(NelsonCharts.FLAP.values()) + [0.80]))
        curve.append([cf, ours, printed, ADA.thin_airfoil(cf), float(np.mean(wing)), t if t else 'nan', f if f else 'nan'])
        rows.append(['%.0f\\,\\%%' % (100 * cf), num(ours, 3), num(printed, 3), num(ADA.thin_airfoil(cf), 3), num(np.mean(wing), 3), num(t, 3), num(f, 3), pct(ours / np.mean(wing) - 1.0, 0)])
    table('ctrl_tau', '@{}lccccccc@{}', ['Chord of the flap', 'ADAPTS', 'Printed chart', 'Thin airfoil', '\\multicolumn{3}{c}{VSPAERO}', 'ADAPTS against \\\\\n & & & theory & wing & tail & fin & the wing [\\%]'], rows,
          'Flap effectiveness: change of the angle of attack that does the same as one degree of a flap over the whole span. Wing: mean of the six airfoils.', 'tab:val-ctrl-tau', size='footnotesize')
    csv('ctrl_tau', ['cf', 'adapts', 'printed', 'theory', 'wing', 'tail', 'fin'], curve)
    csv('ctrl_tau_curves', ['cf', 'adapts', 'theory'], [[float(x), ADA.tau(x), ADA.thin_airfoil(x)] for x in np.linspace(0.0, 0.8, 81)])

    # by chord and span, each surface alone
    rows = []
    for case, names, qs in (('wing', CASES.AILERONS, ('Cl', 'Cn')), ('tail', CASES.ELEVATORS, ('CL', 'Cm')), ('fin', CASES.RUDDERS, ('CY', 'Cn'))):
        for n in names:
            c = of(case, n)
            rows.append([case_name(c['label'].replace(' % ', '\\,\\% ').replace(' %,', '\\,\\%,'))] + sum([[num(c['adapts'][q]), num(c['vsp'] and c['vsp'][q]), _range(gaps(case, n, q))] for q in qs], []))
        rows.append('\\addlinespace')
    table('ctrl_alone', '@{}lcccccc@{}', ['Control', '\\multicolumn{3}{c}{Roll, lift or side force}', '\\multicolumn{3}{c}{Yaw, pitch or yaw moment} \\\\\n & ADAPTS & VSPAERO & Diff. [\\%] & ADAPTS & VSPAERO & Diff. [\\%]'], rows[:-1],
          'Controls of other chords and spans, on the wing, the tail and the fin alone. Values with the NACA 0010; differences: smallest and largest over the airfoils (the fin has the NACA 0010 only).',
          'tab:val-ctrl-alone', size='footnotesize')

    # yaw of the ailerons
    def ends(v):
        a, b = '$%.3f$' % max(v), '$%.3f$' % min(v)
        return a if a == b else '%s to %s' % (a, b)
    yaws, rows = STAGE.yaw(s), []
    for case in ('wing', 'wing_ar6', 'wing_ar4', 'wing_s25', 'wing_d4', base):
        own = [y for y in yaws if y['case'] == case and y['control'] == 'a25']
        rows.append([case_name(CASES.CASES[case]['label']), '$%.3f$' % old['yaw'][case]['a25']['ratio']] + ['$%.3f$' % np.mean([y[k] for y in own]) for k in ('adapts', 'theory')]
                    + [ends([y[k] for y in own]) for k in ('vsp', 'lattice')] + ['$%.2f$' % np.mean([y['adapts'] / y['vsp'] for y in own])])
    table('ctrl_yaw', '@{}lcccccc@{}', ['Aircraft', 'ADAPTS before', 'ADAPTS now', 'NACA TN 589', 'VSPAERO', 'Lattice', 'Now over VSPAERO'], rows,
          'Yaw of the ailerons over lift times roll, $C_{n\\delta_a} / (C_L C_{l\\delta_a})$ (25\\,\\% chord, 55 to 95\\,\\% of the span; range over the six airfoils).', 'tab:val-ctrl-yaw', size='footnotesize')
    line = [y for y in yaws if y['control'] == 'a25' and y['case'] in ('wing',) + tuple(n for n in CASES.FULL if n.startswith(base))]
    names = {(r['case'], r['airfoil']): r['name'] for r in s['results']}
    csv('ctrl_yaw', ['CL', 'vspaero', 'CLa', 'adapts', 'before'], sorted([[y['CL'], y['ratio'], y['CL_adapts'], y['adapts_ratio'], old['yaw'][names[y['case'], y['airfoil']]]['a25']['Cn_over_Cl']] for y in line]))

    # adding up
    rows = []
    for a in AIRFOILS:
        own = {i['quantity']: i for i in s['items'] if i['what'] == 'adding' and i['airfoil'] == a}
        rows.append(['NACA %s' % a] + [x for d in ('CL_de', 'Cm_de', 'CY_dr', 'Cl_dr', 'Cn_dr') for x in ((num(own[d]['vsp']), pct(own[d]['diff'])) if d in own else (NOT, NOT))])
    table('ctrl_adding', '@{}l' + 'cc' * 5 + '@{}', ['Airfoil'] + ['\\multicolumn{2}{c}{%s}' % SYMBOL[d] for d in ('CL_de', 'Cm_de', 'CY_dr', 'Cl_dr')] + ['\\multicolumn{2}{c}{%s} \\\\\n %s' % (
          SYMBOL['Cn_dr'], '& VSPAERO & [\\%] ' * 5)], rows, 'Adding up: VSPAERO\'s force on the tail and on the fin, and where it acts, typed into ADAPTS. VSPAERO\'s value and the difference of ADAPTS.',
          'tab:val-ctrl-adding', size='footnotesize')

    # trim
    rows, more = [], []
    for a in AIRFOILS:
        own = [t for t in s['trim'] if t['airfoil'] == a]
        for t in own:
            v, x = t['vsp'], t['mixed']
            rows.append(['NACA %s' % a if t is own[0] else '', '$%+.1f$' % t['shift'], '$%.2f$' % t['adapts']['alpha'], '$%.2f$' % v['alpha'] if v else NOT, '$%.2f$' % t['adapts']['elevator'], '$%.2f$' % v['elevator'] if v else NOT,
                         '$%.2f$' % x['elevator'] if x else NOT])
            if v:
                more.append((t, t['adapts']['elevator'] - v['elevator'], x['elevator'] - v['elevator'], t['adapts']['elevator'] / v['elevator']))
        rows.append('\\addlinespace')
    table('ctrl_trim', '@{}lcccccc@{}', ['Airfoil', 'CG [m]', '\\multicolumn{2}{c}{Angle of attack [\\degr]}', '\\multicolumn{3}{c}{Elevator angle [\\degr]} \\\\\n & & ADAPTS & VSPAERO & ADAPTS & VSPAERO & ADAPTS with VSPAERO\'s elevator'], rows[:-1],
          'Level flight at a lift coefficient of %g: the angle of attack and the elevator angle (negative: trailing edge up).' % CASES.TRIM_CL, 'tab:val-ctrl-trim', size='footnotesize')
    for a in ('0010', '4212'):
        csv('ctrl_trim_%s' % a, ['cg', 'adapts', 'vspaero', 'mixed'], [[t['shift'], t['adapts']['elevator'], t['vsp']['elevator'], t['mixed']['elevator']] for t in s['trim'] if t['airfoil'] == a and t['vsp']])

    # is VSPAERO right? as it comes, with the missing halves, against the lattice
    rows, worst = [], {}
    for kind, q in ((k, q) for k in ('flap', 'ailerons', 'elevator', 'rudder') for q in CASES.VALUES[k]):
        own = [(r, c) for r in s['results'] for c in r['controls'] if c['kind'] == kind and c['vsp']]
        raw, own = [c['raw'][q] / c['lattice'][q] - 1.0 for _, c in own], [c['vsp'][q] / c['lattice'][q] - 1.0 for _, c in own]
        worst[kind, q] = own
        name = '$C_{L\\delta}$ of a flap' if kind == 'flap' else SYMBOL[CASES.NAMES[kind, q]]
        rows.append([name, '%d' % len(own), _range(raw, 1), _range(own, 1), pct(np.mean(np.abs(own)), 1).replace('+', ''), '%d' % sum(abs(x) <= 0.01 for x in own)])
    table('ctrl_reference', '@{}lccccc@{}', ['Quantity', 'Values', 'As VSPAERO gives it [\\%]', 'With the missing halves [\\%]', 'Mean size [\\%]', 'Within 1\\,\\%'], rows,
          'VSPAERO against the second lattice on the same panels, all cases and airfoils: the smallest and the largest difference.', 'tab:val-ctrl-reference', size='footnotesize')

    # trends and panels
    t, rows, last = STAGE.trends(s), [], None
    for i in t:
        rows.append([case_name(i['what'].replace(' %', '\\,\\%')) if i['what'] != last else '', SYMBOL[i['quantity']], '$%+.4f$' % i['adapts'], '$%+.4f$' % i['vsp'] if i['vsp'] is not None else NOT,
                     NOT if i['same'] is None else 'Same' if i['same'] else '\\textbf{Opposite}'])
        last = i['what']
    table('ctrl_trends', '@{}llccl@{}', ['Changed', 'Derivative', 'Change in ADAPTS', 'Change in VSPAERO', 'Direction'], rows,
          'What a change of a control or of the aircraft does in both programs.', 'tab:val-ctrl-trends', size='footnotesize')
    finer = []
    for p in s['panels']:
        kind, first = CASES.CONTROLS[p['name']]['kind'], [c for r in s['results'] if r['airfoil'] == AIRFOILS[0] and r['case'] in ('tail', 'flaps') for c in r['controls'] if c['name'] == p['name']][0]
        finer += [(p['name'], first['lattice'][q] / p['finest'][q] - 1.0, first['vsp'][q] / p['vsp'][q] - 1.0 if p['vsp'] and first['vsp'] else None) for q in CASES.MAIN[kind]]

    # the charts
    rows = []
    for f, name in FIGURES.items():
        own, was = ([i for i in t if i['case'] == f] for t in ([i for i in s['items'] if i['what'] == 'chart'], old['charts']))
        rows.append(['Fig.~%s' % f, name, CHART_USE[f], '%d' % len(own)] + [x for t in (was, own) for x in ('%d' % sum(STAGE.verdict(i)[0] for i in t), _range([i['diff'] for i in t], 1))])
    table('ctrl_charts', '@{}lllccccc@{}', ['Chart', 'Subject', 'Used for', 'Points', '\\multicolumn{2}{c}{Before the correction}', '\\multicolumn{2}{c}{Now} \\\\\n & & & & within 1\\,\\% & difference [\\%] & within 1\\,\\% & difference [\\%]'], rows,
          'The charts of Nelson that ADAPTS holds as tables, against the printed page.', 'tab:val-ctrl-charts', size='footnotesize')
    now = {(i['case'], i['label']): i for i in s['items'] if i['what'] == 'chart'}
    digits = {f: 6 if f == '3.11' else 4 for f in FIGURES}
    table('ctrl_corrected', '@{}llcccc@{}', ['Point of the chart', 'Page', 'Printed', 'ADAPTS before', 'Diff. [\\%]', 'Now [\\%]'],
          [[case_name(i['label'].replace(' %', '\\,\\%')), 'Fig.~%s' % i['case'], num(i['vsp'], digits[i['case']]), num(i['adapts'], digits[i['case']]), pct(i['diff'], 1), pct(now[i['case'], i['label']]['diff'], 1)]
           for i in old['charts'] if not STAGE.verdict(i)[0]],
          'Failed before the correction of the charts, and the same points now.', 'tab:val-ctrl-corrected', long=True, size='footnotesize')

    # every number
    rows = []
    for n, case in CASES.CASES.items():
        for a in AIRFOILS if n != 'fin' else AIRFOILS[:1]:
            r = [r for r in s['results'] if (r['case'], r['airfoil']) == (n, a)][0]
            for c in r['controls']:
                first = c is r['controls'][0]
                rows.append([case_name(case['label']) if first and a == AIRFOILS[0] else '', a if first else '', case_name(c['label'].replace(' % ', '\\,\\% ').replace(' %,', '\\,\\%,').replace(', whole span', ''))]
                            + [x for q in (CASES.VALUES[c['kind']] + (None, None))[:3] for x in ((num(c['adapts'][q]), num(c['vsp'] and c['vsp'][q]), _cell(c, q)) if q else ('', '', ''))])
        rows.append('\\addlinespace')
    head = ['Aircraft', 'NACA', 'Control', '\\multicolumn{3}{c}{$C_L$, $C_l$ or $C_Y$}', '\\multicolumn{3}{c}{$C_m$, $C_n$ or $C_l$}', '\\multicolumn{3}{c}{$C_n$ of a rudder} \\\\\n & & ' + '& A & V & [\\%] ' * 3]
    table('ctrl_all', '@{}>{\\raggedright\\arraybackslash}p{0.10\\linewidth}c>{\\raggedright\\arraybackslash}p{0.20\\linewidth}' + 'c' * 9 + '@{}', head, rows[:-1],
          'Stage 4, every control per radian. A: ADAPTS, V: VSPAERO. First column of numbers: lift of a flap or an elevator, roll of ailerons, side force of a rudder.', 'tab:val-ctrl-all', long=True,
          size='tiny', gap=2.0)

    values = STAGE.pairs(s)
    out = sum(len(CASES.VALUES[c['kind']]) for r in s['results'] for c in r['controls'] if not c['vsp'])
    signs = [(r, c, q) for r, c, q in values if c['adapts'][q] * c['vsp'][q] < 0.0]
    up, area = ([i for i in s['items'] if i['what'] == w] for w in ('adding', 'area'))
    spread = [c['spread'] for r in s['results'] for c in r['controls'] if c['vsp']]
    solved = [y for y in yaws if y['case'] == 'wing']
    was_yaw = [old['yaw'][names['wing', y['airfoil']]][y['control']]['ratio'] / y['vsp'] for y in solved]
    first = [_gap(dict(vsp=of(base, 'a25')['vsp'], adapts=dict(Cn=old['base'][AIRFOILS[0]]['Cn_da'])), 'Cn')]
    area_ok = [i for i in area if STAGE.verdict(i)[0]]
    lost = [(r, c) for r in s['results'] for c in r['controls'] if not c['vsp']]
    table('ctrl_lost', '@{}lclccc@{}', ['Aircraft', 'NACA', 'Control', 'ADAPTS', 'Second lattice', 'Diff. [\\%]'],
          [[case_name(r['label']), r['airfoil'], SYMBOL[CASES.NAMES[c['kind'], q]], num(c['adapts'][q]), num(c['lattice'][q]), pct(c['adapts'][q] / c['lattice'][q] - 1.0, 0)] for r, c in lost for q in CASES.MAIN[c['kind']]],
          'Controls for which no model size of VSPAERO counts, with the second lattice in its place (the controls of the template).', 'tab:val-ctrl-lost', long=True, size='footnotesize')
    lost_roll = [c['adapts']['Cl'] / c['lattice']['Cl'] - 1.0 for _, c in lost if c['kind'] == 'ailerons']
    check = [t for t in s['trim'] if t['check'] and t['slope']]

    def at(d, digits=0):
        return '%.*f' % (digits, abs(100 * _gap(of(base, TEMPLATE[FROM[d][0]]), FROM[d][1])))
    same = [i['same'] for i in t if i['same'] is not None]
    share = [i for i in up if i['quantity'] == 'CL_de' and i['airfoil'] == AIRFOILS[0]]
    whole = of(base, 'e35')['vsp']['CL']
    big = max(more, key=lambda m: abs(m[1]))
    return dict(valCtrlDate=s['date'], valCtrlCases='%d' % len(s['results']), valCtrlControls='%d' % sum(len(r['controls']) for r in s['results']),
                valCtrlAccepted='%d' % sum(bool(c['vsp']) for r in s['results'] for c in r['controls']), valCtrlOut='%d' % out,
                valCtrlSpread='%.1f' % (100 * max(spread)), valCtrlValues='%d' % len(values), valCtrlSigns='%d' % len(signs),
                valCtrlAddCount='%d' % len(up), valCtrlAddWorst='%.2f' % max(abs(100 * i['diff']) for i in up), valCtrlAreaCount='%d' % len(area), valCtrlAreaOut='%d' % (len(area) - len(area_ok)), valCtrlAreaBest='%.2f' % max(abs(100 * i['diff']) for i in area_ok),
                valCtrlLost='%d' % len(lost), valCtrlLostRoll=_range(lost_roll),
                valCtrlAreaWorst='%.2f' % max(abs(100 * i['diff']) for i in area), valCtrlTrends='%d' % len(same), valCtrlTrendsSame='%d' % same.count(True),
                valCtrlClda=at('Cl_da'), valCtrlCnda=at('Cn_da'), valCtrlCLde=at('CL_de'), valCtrlCmde=at('Cm_de'), valCtrlCYdr=at('CY_dr'), valCtrlCndr=at('Cn_dr'), valCtrlCldr=at('Cl_dr'),
                valCtrlWingShare='%.0f' % (100 * (1.0 - share[0]['vsp'] / whole)) if share else NOT,
                valCtrlYawLow='%.1f' % min(was_yaw), valCtrlYawHigh='%.1f' % max(was_yaw), valCtrlCndaWas='%.0f' % (100 * first[0]),
                valCtrlYawNowLow='%.0f' % (100 * min(y['adapts'] / y['vsp'] - 1.0 for y in solved)), valCtrlYawNowHigh='%.0f' % (100 * max(y['adapts'] / y['vsp'] - 1.0 for y in solved)),
                valCtrlChartWas='%d' % sum(not STAGE.verdict(i)[0] for i in old['charts']), valCtrlChartWorst='%.1f' % max(abs(100 * i['diff']) for i in now.values()),
                valCtrlForceWorst='%.1f' % (100 * max(abs(x) for k, v in worst.items() if k[1] in CASES.MAIN[k[0]] for x in v)),
                valCtrlForceInside='%d' % sum(abs(x) <= 0.01 for k, v in worst.items() if k[1] in CASES.MAIN[k[0]] for x in v),
                valCtrlForceCount='%d' % sum(len(v) for k, v in worst.items() if k[1] in CASES.MAIN[k[0]]), valCtrlYawMean='%.0f' % (100 * np.mean(np.abs(worst['ailerons', 'Cn']))), valCtrlYawWorst='%.0f' % (100 * max(abs(x) for x in worst['ailerons', 'Cn'])),
                valCtrlTrimMost='%.1f' % abs(big[1]), valCtrlTrimMixed='%.1f' % max(abs(m[2]) for m in more), valCtrlTrimRatioLow='%.0f' % (100 * (min(m[3] for m in more if abs(m[0]['vsp']['elevator']) > 1.0) - 1.0)),
                valCtrlTrimRatioHigh='%.0f' % (100 * (max(m[3] for m in more if abs(m[0]['vsp']['elevator']) > 1.0) - 1.0)),
                valCtrlTrimCheck='%.2f' % max(abs(np.degrees(t['check']['Cm'] / t['slope'])) for t in check), valCtrlTrimCheckLift='%.1f' % max(abs(100 * (t['check']['CL'] / CASES.TRIM_CL - 1.0)) for t in check),
                valCtrlTrimChecks='%d' % len(check),
                valCtrlLarge='%.0f' % (100 * (max(x['ratio'] for x in s['large']) - 1.0)) if s['large'] else NOT, valCtrlLargeAngle='%g' % max(CASES.DEFLECTIONS),
                valCtrlPanels='%.1f' % (100 * max(abs(x) for n, x, _ in finer if n != 'f10')), valCtrlPanelsSmall='%.1f' % (100 * max(abs(x) for n, x, _ in finer if n == 'f10')),
                valCtrlChartPoints='%d' % sum(i['what'] == 'chart' for i in s['items']), valCtrlChartOut='%d' % sum(i['what'] == 'chart' and not STAGE.verdict(i)[0] for i in s['items']),
                valCtrlTauLow='%.0f' % -min(100 * (r[1] / r[4] - 1.0) for r in curve), valCtrlTauHigh='%.0f' % -max(100 * (r[1] / r[4] - 1.0) for r in curve))

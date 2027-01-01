'''
The tables and plot data of the six airfoils in the Validation Report.

write(s, s2)   from the stored results of Stages 1 and 2; returns the numbers the text quotes
of(s, code)    the results of Stage 1 with one airfoil

Overview in VSPValidation.py; how a table is written: VspTables.py.
'''
import numpy as np

import VspSettings as SET
from NacaSections import AIRFOILS, CAMBERED, PLAIN
from VspTables import NOT, case_name, csv, mesh, num, pct, table
from WingStage import verdict

SHOWN = ('CLa', 'strip', 'strip_inner', 'x_ac')                     # compared on the same panels with every airfoil
ZERO = ('CL0', 'Cm_ac')                                    # of a cambered wing, at infinitely many panels
FIGURE = (('base', 'camber_base'), ('ar2.5', 'camber_short'))   # wing, plot file: lift at zero angle against the panels
FOIL = '2412'                                              # the airfoil of that figure


def of(s, code):
    return [r for r in s['results'] if r['airfoil'] == code]


def _top(values):
    return pct(max(values, key=abs)) if values else NOT


def _bold(v):
    '''a difference, bold when it is above the limit'''
    if v is None:
        return NOT
    text = pct(v, 1)
    return text if abs(v) <= SET.LIMIT else '\\textbf{%s}' % text.replace('$', '').replace('-', '--')


def write(s, s2):
    '''Every table and plot file of the airfoils.'''
    foils, labels = s['airfoils'], {c['name']: case_name(c['label']) for c in s['cases']}
    order = [c['name'] for c in s['cases']]
    bent = {(r['case'], r['airfoil']): r for r in s['camber']}

    table('airfoils', '@{}lcccccccc@{}',
          ['Airfoil', 'Camber', 'at', 'Thickness', '\\multicolumn{2}{c}{Given to ADAPTS}', '\\multicolumn{2}{c}{NACA mean line} \\\\\n & [\\%] & [\\%] & [\\%] & '
           '$\\alpha_{L0}$ [\\degr] & $C_{m0}$ & $\\alpha_{L0}$ [\\degr] & $C_{m0}$'],
          [[q['name'], '%g' % (100 * q['camber']), '%g' % (100 * q['at']) if q['camber'] else NOT, '%g' % (100 * q['tc']), num(q['alpha_L0'], 3),
            num(q['Cm0'], 4), num(q['mean_alpha_L0'], 3), num(q['mean_Cm0'], 4)] for q in (foils[a] for a in AIRFOILS)],
          'The six airfoils, in per cent of the chord, and their zero-lift angle and moment by thin airfoil theory: of the camber line '
          'OpenVSP uses, which ADAPTS is given, and of the mean line in the textbook.', 'tab:val-airfoils', size='footnotesize')

    # one line per airfoil
    rows, passed, count = [], 0, 0
    for a in AIRFOILS:
        own = [r for r in of(s, a) if verdict(r)[0] is not None]
        zero = [bent[(c, a)]['diff'] for c in order] if a in CAMBERED else []
        ok = sum(verdict(r)[0] for r in own)
        passed, count = passed + ok, count + len(own)
        rows.append([foils[a]['name'], '%d' % len(of(s, a)), '%d' % ok] + [_top([r['diff'][q] for r in own if q in r['diff']]) for q in SHOWN]
                    + [('%d of %d' % (sum(abs(z[q]) <= SET.LIMIT for z in zero if q in z), sum(q in z for z in zero))) if zero else NOT for q in ZERO])
    table('airfoil_quantities', '@{}lcccccccc@{}',
          ['Airfoil', 'Compared', 'Within 1\\,\\%', '\\multicolumn{4}{c}{Largest difference [\\%]}',
           '\\multicolumn{2}{c}{At zero angle, within 1\\,\\%} \\\\\n & & & Lift slope & One strip & Not at the tip & Aero. centre & Lift & Moment'], rows,
          'Stage 1 by airfoil: 20 wings on three meshes each. Lift slope, strips and aerodynamic centre are compared on the same panels; the lift and '
          'the moment a cambered wing has at zero angle, at infinitely many panels.', 'tab:val-airfoil-quantities', size='footnotesize')

    # wing by airfoil
    rows, group = [], None
    for c in s['cases']:
        if group not in (None, c['group']):
            rows.append('\\addlinespace')
        group = c['group']
        rows.append([labels[c['name']]] + [_top([r['diff']['CLa'] for r in of(s, a) if r['case'] == c['name'] and r['diff']]) for a in AIRFOILS])
    table('airfoil_slope', '@{}l' + 'c' * len(AIRFOILS) + '@{}', ['Wing'] + ['NACA %s' % a for a in AIRFOILS], rows,
          'Lift slope: the largest difference over the three meshes, in per cent, for every wing with every airfoil.', 'tab:val-airfoil-slope', size='footnotesize')
    rows, group = [], None
    for c in s['cases']:
        if group not in (None, c['group']):
            rows.append('\\addlinespace')
        group = c['group']
        rows.append([labels[c['name']]] + [_bold(bent[(c['name'], a)]['diff'].get(q)) for q in ZERO for a in CAMBERED])
    n = len(CAMBERED)
    table('airfoil_zero', '@{}l' + 'c' * (2 * n) + '@{}',
          ['Wing', '\\multicolumn{%d}{c}{$C_L$ at $0\\degr$ [\\%%]}' % n, '\\multicolumn{%d}{c}{$C_m$ at zero lift [\\%%]} \\\\\n & ' % n + ' & '.join(CAMBERED * 2)],
          rows, 'Wings with camber at zero angle: ADAPTS against VSPAERO, both at infinitely many panels. Bold: above 1\\,\\%. A dash: VSPAERO gave no loads that count.',
          'tab:val-airfoil-zero', size='footnotesize')

    # what the one number leaves out: against the lattice with the camber line on every panel
    rows = []
    for c in ('base', 'ar4', 'ar2.5', 'sweep30'):
        for a in ('2412', '4212'):
            r = bent[(c, a)]
            for q, sym in (('CL0', '$C_L$ at $0\\degr$'), ('Cm_ac', '$C_m$ at zero lift')):
                first = q == 'CL0'
                rows.append([labels[c] if first and a == '2412' else '', foils[a]['name'] if first else '', sym, num(r['adapts'][q]), num(r['limits']['vsp'][q]),
                             pct(r['diff'].get(q), 1), num(r['limits']['lattice'][q]), pct(r['lattice_diff'].get(q), 1)])
        rows.append('\\addlinespace')
    table('camber', '@{}lllccccc@{}', ['Wing', 'Airfoil', 'Quantity', 'ADAPTS', 'VSPAERO', 'ADAPTS off by [\\%]', 'Camber on every panel', 'ADAPTS off by [\\%]'],
          rows[:-1], 'Four wings with camber: ADAPTS against VSPAERO and against a lattice with the camber line on every panel, both carried on to infinitely '
          'many chordwise panels.', 'tab:val-camber', size='footnotesize')

    # every number
    rows, last = [], None
    for c in order:
        for a in AIRFOILS[1:]:
            for r in (r for r in of(s, a) if r['case'] == c):
                ok, _ = verdict(r)
                v, w, d = r['vsp'], r['loads'], r['diff'] or {}
                if last not in (None, c):
                    rows.append('\\addlinespace')
                rows.append([labels[c] if c != last else '', a, mesh(r['n'], r['m']), num(r['adapts']['CLa']), num(v and v['CLa']), pct(d.get('CLa')),
                             num(r['adapts']['x_ac']), num(w and w['x_ac']), pct(d.get('strip')),
                             ('Pass' if w else 'Lift only') if ok else 'Above' if ok is False else 'Not judged'])
                last = c
    table('airfoil_all', '@{}>{\\raggedright\\arraybackslash}p{0.17\\linewidth}cccccccc l@{}',
          ['Case', 'NACA', 'Panels', '\\multicolumn{2}{c}{$C_{L\\alpha}$ [1/rad]}', 'Diff. [\\%]', '\\multicolumn{2}{c}{Aero. centre [MAC]}',
           'Worst strip [\\%]', 'Result \\\\\n & & & ADAPTS & VSPAERO & & ADAPTS & VSPAERO & &'], rows,
          'Stage 1, every comparison with the other five airfoils on the same panels. \\emph{Lift only}: the lift passed, and VSPAERO gave no loads that count.',
          'tab:val-airfoil-all', long=True, size='scriptsize', gap=2.4)
    rows = []
    for c in order:
        for a in CAMBERED:
            r = bent[(c, a)]
            v, w = r['limits']['vsp'], r['limits']['lattice']
            rows.append([labels[c] if a == CAMBERED[0] else '', a] + [x for q in ZERO for x in (
                num(r['adapts'][q]), num(v[q]), pct(r['diff'].get(q)), num(w[q]))])
        rows.append('\\addlinespace')
    table('camber_all', '@{}>{\\raggedright\\arraybackslash}p{0.17\\linewidth}ccccccccc@{}',
          ['Wing', 'NACA', '\\multicolumn{4}{c}{$C_L$ at $0\\degr$}', '\\multicolumn{4}{c}{$C_m$ at zero lift} \\\\\n & & ' + ' & '.join(
              ['ADAPTS & VSPAERO & Diff. [\\%] & Lattice'] * 2)], rows[:-1],
          'Stage 1, wings with camber at infinitely many chordwise panels. Lattice: the one with the camber line on every panel; it is written for wings '
          'without dihedral at Mach 0.', 'tab:val-camber-all', long=True, size='scriptsize')

    # plots: against the panels, and against the aspect ratio
    for c, name in FIGURE:
        r = bent[(c, FOIL)]
        csv(name, ['inv_m', 'vspaero', 'lattice', 'adapts'],
            [[1.0 / m, v if v is not None else 'nan', w, r['adapts']['CL0']] for m, v, w in zip(r['m'], r['vsp']['CL0'], r['lattice']['CL0'])]
            + [[0.0, r['limits']['vsp']['CL0'], r['limits']['lattice']['CL0'], r['adapts']['CL0']]])
    ar = [(c['name'], float(2 * c['y'][-1] / np.mean(c['c']))) for c in s['cases'] if c['group'] == 'Aspect ratio']
    csv('camber_aspect', ['AR'] + ['foil%s' % a for a in CAMBERED], [[x] + [float(100 * bent[(n, a)]['diff']['CL0']) for a in CAMBERED] for n, x in ar])
    csv('airfoil_lift', ['i', 'airfoil', 'adapts', 'vspaero'],
        [[i, a, bent[('base', a)]['adapts']['CL0'] if a in CAMBERED else 0.0, bent[('base', a)]['limits']['vsp']['CL0'] if a in CAMBERED else 0.0]
         for i, a in enumerate(AIRFOILS)])

    # how straight VSPAERO's lift curve is
    rows, last = [], None
    for i in s['curve']:
        rows.append([labels[i['wing']] if i['case'] != last else '', foils[i['airfoil']]['name'] if i['case'] != last else '', '$%.1f$' % i['middle'], num(i['CL'], 2),
                     num(i['adapts']), num(i['vsp']), pct(i['diff'])])
        last = i['case']
    table('curve', '@{}llccccc@{}', ['Wing', 'Airfoil', 'Middle angle [\\degr]', 'Lift coefficient there', 'ADAPTS', 'VSPAERO', 'Diff. [\\%]'], rows,
          'Lift slope [1/rad] from two angles 4\\degr\\ apart, at different lift, on $10 \\times 20$ panels.', 'tab:val-curve', size='footnotesize')

    # Stage 2
    items = [i for i in s2['items'] if i['group'] == 'airfoils']
    names = list(dict.fromkeys(i['quantity'] for i in items))
    pick = {(i['airfoil'], i['quantity']): i for i in items}
    table('airfoil_shapes', '@{}l' + 'c' * len(AIRFOILS) + '@{}', ['Quantity'] + ['NACA %s' % a for a in AIRFOILS],
          [[q] + [_bold(pick[(a, q)]['diff']) if pick[(a, q)]['accepted'] else NOT for a in AIRFOILS] for q in names],
          'Stage 2, the base wing with every airfoil: ADAPTS against OpenVSP in per cent; the CG in per cent of the mean chord (along the span: of the half span). '
          'Bold: above 1\\,\\%.', 'tab:val-airfoil-shapes', size='footnotesize')

    def gaps(q, wings=order, codes=CAMBERED):
        return [abs(100 * bent[(c, a)]['diff'][q]) for c in wings for a in codes if q in bent[(c, a)]['diff']]
    lattice = [abs(r['limits']['lattice'][q] / r['limits']['vsp'][q] - 1.0) for r in s['camber'] for q in ZERO
               if r['limits']['lattice'][q] is not None and r['limits']['vsp'][q] is not None]
    slopes = [abs(100 * r['diff']['CLa']) for r in s['results'] if r['diff']]
    thick = [abs(abs(bent[(c, a)]['diff']['CL0']) - abs(bent[(c, b)]['diff']['CL0'])) for c in order for a, b in (('2412', '2410'), ('4212', '4210'))]
    high = [abs(1000 * pick[(a, 'CG height')]['vsp']) for a in CAMBERED]
    pitch = [abs(100 * pick[(a, 'Pitch inertia')]['diff']) for a in AIRFOILS]
    curve = {(i['case'], abs(i['CL']) > 0.1): abs(100 * i['diff']) for i in s['curve']}
    strips = [r['diff'] for r in s['results'] if r['diff'] and 'strip' in r['diff']]
    return dict(valStripFailed='%d' % sum(abs(x['strip']) > SET.LIMIT for x in strips), valStripInner='%.2f' % (100 * max(x['strip_inner'] for x in strips)),
                valStripWorst='%.1f' % (100 * max(abs(x['strip']) for x in strips)),
                valCurvePlain='%.1f' % curve[('dihedral10', True)], valCurveBent='%.1f' % curve[('dihedral10_4212', True)],
                valMachMoment='%.0f' % max(gaps('Cm_ac', ['mach05'])),
                valFoilCompared='%d' % len(s['results']), valFoilPassed='%d' % passed, valFoilJudged='%d' % count, valFoilSlope='%.2f' % max(slopes),
                valCamberBase='%.1f' % max(gaps('CL0', ['base'], ('2412', '2410'))), valCamberBaseFront='%.1f' % max(gaps('CL0', ['base'], ('4212', '4210'))),
                valCamberShort='%.1f' % max(gaps('CL0', ['ar2.5'])), valCamberShortFront='%.1f' % max(gaps('CL0', ['ar2.5'], ('4212', '4210'))),
                valCamberWorst='%.1f' % max(gaps('CL0')), valSweepMomentMid='%.1f' % max(gaps('Cm_ac', ['sweep30'])),
                valSweepMoment='%.0f' % (100 * max(bent[('sweep45', a)]['lattice_diff']['Cm_ac'] for a in CAMBERED)), valCamberCheck='%.1f' % (100 * max(lattice)),
                valThickEffect='%.2f' % (100 * max(thick)), valPlainFoils='%d' % len(PLAIN),
                valSkinHeightLow='%.0f' % min(high), valSkinHeightHigh='%.0f' % max(high),
                valPitchFoilLow='%.1f' % min(pitch), valPitchFoilHigh='%.1f' % max(pitch),
                valAirfoilValues='%d' % len(items), valAirfoilPassed='%d' % sum(abs(i['diff']) <= SET.LIMIT for i in items))

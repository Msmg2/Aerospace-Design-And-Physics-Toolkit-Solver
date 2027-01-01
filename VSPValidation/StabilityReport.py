'''
The tables and plot data of Stage 3 (stability) in the Validation Report.

write(s, old)   from the stored results of the stage (StabilityStage.py), and
                results/before_corrections.json (ControlReport.py); returns the numbers the
                text quotes

Overview in VSPValidation.py; how a table is written: VspTables.py.
'''
import numpy as np

import StabilityStage as STAGE
from AircraftCases import AIRCRAFT, CG, MESH_STUDY, REF, SURFACES
from AircraftRun import NAMES
from NacaSections import AIRFOILS, CAMBERED
from VspTables import MEANING, NOT, SYMBOL, case_name, csv, num, pct, table

FULL = 'base'
WITH_TAIL = ('wing_tail', 'base', 'base_a0', 'base_a5', 'base_fore', 'base_aft', 'swept', 'template')
SMALL = 0.03                                               # below this part of the largest of its kind a percentage says nothing
KIND = {q: kind for kind in STAGE.KINDS for q in kind}


def gap(r, q, digits=0):
    '''the difference of a derivative for a table: per cent, 'sign', or a dash for a value near zero'''
    if r['vsp'] is None:
        return NOT
    a, v = r['adapts'][q], r['vsp'][q]
    top = max(abs(r['vsp'][k]) for k in KIND[q])
    if max(abs(a), abs(v)) < SMALL * top or top < 1e-2:
        return '0'
    if a * v < 0.0 and min(abs(a), abs(v)) > STAGE.SMALL * top:
        return 'sign'
    return pct(a / v - 1.0, digits) if abs(v) > SMALL * top else 'large'


def write(s, old):
    '''Every table and plot file of the stage.'''
    find = lambda c, a=AIRFOILS[0]: STAGE.find(s, c, a)    # noqa: E731
    base, parts = find(FULL), STAGE.split(s)

    # the whole aircraft: value, gap and where it comes from
    rows = []
    for q in NAMES:
        p = parts[q]
        rows.append([SYMBOL[q], MEANING[q], num(p['adapts']), num(p['vsp']), gap(base, q)] + [pct(p[k] / p['vsp'], 0) for k in ('wing', 'tail', 'fin', 'together')])
    table('stab_base', '@{}llccccccc@{}',
          ['', 'Meaning', 'ADAPTS', 'VSPAERO', 'Diff. [\\%]', '\\multicolumn{4}{c}{Of this from [\\%]} \\\\\n & & & & & the wing & the tail & the fin & their effect on each other'], rows,
          'The whole aircraft (wing, tail and fin, NACA 0010, 2\\degr): derivatives per radian, the difference, and the part of it that is already there when the '
          'wing, the tail and the fin stand alone.', 'tab:val-stab-base', size='footnotesize')
    csv('stab_base', ['i', 'name', 'wing', 'tail', 'fin', 'together', 'total'],
        [[i, '{%s}' % MEANING[q].capitalize()] + [float(100 * parts[q][k] / parts[q]['vsp']) for k in ('wing', 'tail', 'fin', 'together')]
         + [float(100 * (parts[q]['adapts'] / parts[q]['vsp'] - 1.0))] for i, q in enumerate(NAMES)])

    # by airfoil and by aircraft
    table('stab_airfoils', '@{}ll' + 'c' * len(AIRFOILS) + '@{}', ['', 'Meaning'] + ['NACA %s' % a for a in AIRFOILS],
          [[SYMBOL[q], MEANING[q]] + [gap(find(FULL, a), q) for a in AIRFOILS] for q in NAMES],
          'The whole aircraft at 2\\degr\\ with every airfoil on the wing: ADAPTS against VSPAERO in per cent.', 'tab:val-stab-airfoils', size='footnotesize')
    table('stab_cases', '@{}l' + 'c' * len(NAMES) + '@{}', ['Aircraft'] + [SYMBOL[q] for q in NAMES],
          [[case_name(c['label'])] + [gap(find(n), q) for q in NAMES] for n, c in AIRCRAFT.items()],
          'Every aircraft with the NACA 0010: ADAPTS against VSPAERO in per cent. \\emph{sign}: opposite sign. \\emph{large}: VSPAERO\'s value is nearly zero and ADAPTS\'s is not. '
          '0: both are nearly zero. A dash: no result of VSPAERO that counts.', 'tab:val-stab-cases', size='footnotesize')

    # neutral point
    rows, worst = [], []
    for c in WITH_TAIL:
        cells = []
        for a in AIRFOILS:
            r = find(c, a)
            if r['vsp'] is None:
                cells.append(NOT)
                continue
            d = (STAGE.neutral_point(r['adapts'], r['cg']) - STAGE.neutral_point(r['vsp'], r['cg'])) / REF['c']
            worst.append(abs(100 * d))
            cells.append(pct(d, 1))
        r = find(c)
        margin = ['$%.1f$' % (-100 * r[k]['Cm_alpha'] / r[k]['CL_alpha']) if r[k] else NOT for k in ('adapts', 'vsp')]
        rows.append([case_name(AIRCRAFT[c]['label'])] + margin + cells)
    table('stab_neutral', '@{}l' + 'c' * (2 + len(AIRFOILS)) + '@{}',
          ['Aircraft', '\\multicolumn{2}{c}{Static margin [\\% MAC]}', '\\multicolumn{%d}{c}{Neutral point, difference [\\%% MAC]} \\\\\n & ADAPTS & VSPAERO & ' % len(AIRFOILS)
           + ' & '.join(AIRFOILS)], rows,
          'Static margin (NACA 0010), and how far ADAPTS\'s neutral point lies behind VSPAERO\'s, for every airfoil.', 'tab:val-stab-neutral', size='footnotesize')

    # adding up, and the downwash
    rows, last = [], None
    keys = sorted(dict.fromkeys((i['case'], i['airfoil']) for i in s['adding_up']), key=lambda k: STAGE.ADDED.index(k[0]))      # (the airfoils keep their order)
    for c, a in keys:
        own = [i for i in s['adding_up'] if (i['case'], i['airfoil']) == (c, a)]
        m = {i['shift']: i for i in own if i['quantity'] == 'Cm_alpha'}
        cl = [i for i in own if i['quantity'] == 'CL_alpha'][0]
        rows.append([case_name(cl['label']) if c != last else '', a, num(cl['adapts']), num(cl['vsp']), pct(cl['diff'])] + [pct(m[x]['diff']) for x in STAGE.SHIFTS]
                    + [num(m[0.0]['adapts']), num(m[0.0]['vsp'])])
        last = c
    table('stab_adding', '@{}lcccccccccc@{}'.replace('cccccccccc', 'ccccccccc'),
          ['Aircraft', 'NACA', '\\multicolumn{3}{c}{$C_{L\\alpha}$: ADAPTS, VSPAERO, diff.\\ [\\%]}', '\\multicolumn{3}{c}{$C_{m\\alpha}$, diff.\\ [\\%], CG at}',
           '\\multicolumn{2}{c}{$C_{m\\alpha}$, middle CG} \\\\\n & & & & & $-0.1$\\,m & $0$ & $+0.1$\\,m & ADAPTS & VSPAERO'], rows,
          'Adding up: VSPAERO\'s lift and position of the wing and the tail typed into ADAPTS, and the totals of the two programs.', 'tab:val-stab-adding', size='footnotesize')
    table('stab_downwash', '@{}lcccc@{}', ['Aircraft', 'NACA', 'ADAPTS', 'VSPAERO', 'Diff. [\\%]'],
          [[case_name(d['label']), d['airfoil'], num(d['adapts'], 3), num(d['vsp'], 3), pct(d['adapts'] / d['vsp'] - 1.0, 1) if d['vsp'] else NOT] for d in sorted(s['downwash'], key=lambda d: STAGE.ADDED.index(d['case']))],
          'Downwash at the tail, $d\\varepsilon / d\\alpha$: the DATCOM formula in ADAPTS, and VSPAERO\'s from the lift of the tail behind the wing and alone.',
          'tab:val-stab-downwash', size='footnotesize')

    # trends
    rows, last, t = [], None, STAGE.trends(s)
    for i in t:
        rows.append([case_name(i['what']) if i['what'] != last else '', SYMBOL[i['quantity']], '$%+.4f$' % i['adapts'], '$%+.4f$' % i['vsp'] if i['vsp'] is not None else NOT,
                     NOT if i['same'] is None else 'Same' if i['same'] else '\\textbf{None in ADAPTS}' if i['flat'] else '\\textbf{Opposite}'])
        last = i['what']
    table('stab_trends', '@{}llccl@{}', ['Changed', 'Derivative', 'Change in ADAPTS', 'Change in VSPAERO', 'Direction'], rows,
          'What a change of the aircraft does to a derivative in both programs. The airfoil is the NACA 0010 unless it is what changes.', 'tab:val-stab-trends', size='footnotesize')

    # lift and moment of the state
    rows = []
    for c in ('base_a0', 'base', 'base_a5'):
        for q, sym in (('CL', '$C_L$'), ('Cm', '$C_m$')):
            rows.append(['%g\\degr' % AIRCRAFT[c]['alpha'] if q == 'CL' else '', sym] + [
                '%s / %s' % (num(find(c, a)['adapts'][q], 3), num(find(c, a)['vsp'][q], 3)) if find(c, a)['vsp'] else '%s / %s' % (num(find(c, a)['adapts'][q], 3), NOT)
                for a in AIRFOILS])
    table('stab_state', '@{}ll' + 'c' * len(AIRFOILS) + '@{}', ['Angle', ''] + ['NACA %s' % a for a in AIRFOILS], rows,
          'Lift and pitching moment of the whole aircraft, ADAPTS / VSPAERO.', 'tab:val-stab-state', size='footnotesize')

    # the same aircraft on other meshes
    rows = []
    for n, _ in MESH_STUDY:
        for i in (i for i in s['mesh'] if i['case'] == n):
            v = i['vsp']
            rows.append(['NACA %s' % (n.split('_')[1] if '_' in n else AIRFOILS[0]), '%d' % i['m']] + [num(v[q], 3) if v else NOT for q in NAMES])
        rows.append('\\addlinespace')
    table('stab_mesh', '@{}lc' + 'c' * len(NAMES) + '@{}', ['Airfoil', 'Panels'] + [SYMBOL[q] for q in NAMES], rows[:-1],
          'VSPAERO alone: the derivatives of the whole aircraft with different numbers of chordwise panels.', 'tab:val-stab-mesh', size='scriptsize')

    # every number
    rows = []
    for n, c in AIRCRAFT.items():
        for a in AIRFOILS:
            if a != AIRFOILS[0] and not find(n)['wing']:
                continue
            r = find(n, a)
            rows.append([case_name(c['label']) if a == AIRFOILS[0] else '', a, 'A'] + [num(r['adapts'][q], 3) for q in ('CL',) + NAMES])
            rows.append(['', '', 'V'] + [num(r['vsp'][q], 3) if r['vsp'] else NOT for q in ('CL',) + NAMES])
        rows.append('\\addlinespace')
    table('stab_all', '@{}>{\\raggedright\\arraybackslash}p{0.12\\linewidth}cc' + 'c' * (1 + len(NAMES)) + '@{}', ['Aircraft', 'NACA', '', '$C_L$'] + [SYMBOL[q] for q in NAMES], rows[:-1],
          'Stage 3, every derivative per radian. A: ADAPTS, V: VSPAERO.', 'tab:val-stab-all', long=True, size='tiny', gap=1.9)

    # plots: pitch stiffness against the CG, dihedral effect against the dihedral
    csv('stab_cg', ['cg', 'adapts', 'vspaero'], [[float(100 * (r['cg'][0] - (0.9 + _le_mac())) / REF['c']), r['adapts']['Cm_alpha'], r['vsp']['Cm_alpha'] if r['vsp'] else 'nan']
                                                 for r in (find(c) for c in ('base_fore', 'base', 'base_aft'))])
    csv('stab_dihedral', ['dihedral', 'adapts', 'vspaero'], [[x, r['adapts']['Cl_beta'], r['vsp']['Cl_beta'] if r['vsp'] else 'nan']
                                                             for x, r in ((0.0, find('wing')), (4.0, find('wing_d4')), (8.0, find('wing_d8')))])
    for q in ('Cl_r', 'Cn_p'):
        rows = sorted([[r['adapts']['CL'], r['adapts'][q], r['vsp']['CL'], r['vsp'][q]] for r in s['results'] if r['vsp'] and r['case'] in ('base_a0', 'base', 'base_a5')])
        csv('stab_%s' % q, ['CL', 'adapts', 'CLv', 'vspaero'], rows)

    wrong, n = STAGE.signs(s)
    f, up = s['fin'], s['adding_up']
    ok = [r for r in s['results'] if r['vsp']]
    turned = [r for r in ok if r['angles']]                # (from angles around the case, AngleSweep.py)
    spread, wide = ([r['spread'][q] / max(abs(r['vsp'][k]) for k in KIND[q]) for r in some for q in NAMES if max(abs(r['vsp'][k]) for k in KIND[q]) > 1e-2]
                    for some in ([r for r in ok if not r['angles']], turned))
    wash = [abs(d['adapts'] / d['vsp'] - 1.0) for d in s['downwash'] if d['vsp']]
    camber = max(abs(find(FULL, a)['adapts']['CL_alpha'] / find(FULL, a)['vsp']['CL_alpha'] - 1.0) for a in AIRFOILS if find(FULL, a)['vsp'])

    def at(q):
        return '%.0f' % abs(100 * (base['adapts'][q] / base['vsp'][q] - 1.0))

    def signed(q, a):
        r = find(FULL, a)
        return '$%+.0f$' % (100 * (r['adapts'][q] / r['vsp'][q] - 1.0))
    same = [i['same'] for i in t if i['same'] is not None]
    return dict(valStabDate=s['date'], valStabCases='%d' % len(s['results']), valStabAccepted='%d' % len(ok), valStabOut='%d' % (len(s['results']) - len(ok)),
                valStabSigns='%d' % n, valStabSignsWrong='%d' % len(wrong), valStabTrends='%d' % len(same), valStabTrendsSame='%d' % same.count(True),
                valStabAddWorst='%.2f' % max(abs(100 * i['diff']) for i in up), valStabAddCount='%d' % len(up), valStabNeutral='%.1f' % max(worst),
                valStabNeutralBase='%.1f' % abs(100 * (STAGE.neutral_point(base['adapts'], CG) - STAGE.neutral_point(base['vsp'], CG)) / REF['c']),
                valStabLift='%.1f' % (100 * camber), valStabWashLow='%.0f' % (100 * min(wash)), valStabWashHigh='%.0f' % (100 * max(wash)),
                valStabFinMirror='%.2f' % abs(100 * (f['adapts'] / f['mirrored'] - 1.0)), valStabFinAlone='%.0f' % (100 * (f['adapts'] / f['alone'] - 1.0)),
                valStabFinA='%.2f' % f['adapts'], valStabFinB='%.2f' % f['alone'], valStabSpread='%.1f' % (100 * max(spread)), valStabAngles='%d' % len(turned), valStabAngleSpread='%.0f' % (100 * max(wide, default=0.0)),
                valStabCY=at('CY_beta'), valStabCn=at('Cn_beta'), valStabClp=at('Cl_p'), valStabCnr=at('Cn_r'), valStabCLq=at('CL_q'), valStabCmq=at('Cm_q'),
                valStabClbWas='$%+.0f$' % (100 * (old['Cl_beta']['base 0010'] / base['vsp']['Cl_beta'] - 1.0)), valStabClbPlain=signed('Cl_beta', AIRFOILS[0]), valStabClbFront=signed('Cl_beta', '4212'), valStabCnpPlain=signed('Cn_p', AIRFOILS[0]),
                valStabCnpFront=signed('Cn_p', '4212'),
                valStabCma='%.1f' % abs(100 * (base['adapts']['Cm_alpha'] / base['vsp']['Cm_alpha'] - 1.0)), valStabBent='%d' % len(CAMBERED),
                valStabRuns='%d' % sum(len(r['runs']) for r in s['results']))


def _le_mac():
    '''leading edge of the wing's MAC behind that of its root [m] (straight leading edge)'''
    w = SURFACES['wing 4']
    return float(np.interp(0.0, w['y'], w['x_le']))

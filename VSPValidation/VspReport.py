'''
The tables and plot data of the Validation Report, from the stored results.

write(stages)   stages: {results file: its contents or None}; writes
                  Documentation/tex/chapters/validation/generated/*.tex   whole tables, and
                                              numbers.tex: the numbers the text quotes
                  Documentation/tex/plots/val_*.csv                       plot data

Nothing in those files is typed by hand, so the report always shows the results that
are stored; its text is in chapters/validation/v0*.tex. Build the report with
Documentation/tex/build.ps1 -Doc validation.

Overview in VSPValidation.py.
'''
import os

import numpy as np

import AirfoilReport
import ControlReport
import DragMassReport
import EffectReport
import LatticeReport
import RotorReport
import StabilityReport
import StoredReport
import VspFailures
import VspSettings as SET
from NacaSections import AIRFOILS
from VspTables import GENERATED, NOT, PLOTS, case_name, csv, mesh, num, pct, table, tex
from WingStage import QUANTITIES, verdict

# the stages of Docs/VSP_Validation_Plan.md: number, name, results file, whether it has a pass limit
PLAN = ((1, 'Wings, vortex lattice', 'stage1_wings', 'Yes, 1\\,\\%'),
        (2, 'Drag, geometry, atmosphere and mass', 'stage2_drag_mass', 'Yes, 1\\,\\%'),
        (3, 'Stability', 'stage3_stability', 'No, compared'),
        (4, 'Controls', 'stage4_controls', 'No, compared'),
        (5, 'What the gaps do to the aircraft', 'stage5_effect', 'No, compared'),
        (6, 'Propellers and rotors', 'stage6_rotors', 'Coding checks 1\\,\\%; rest compared'),
        (7, 'Permanent checks in \\file{Validation.py}', 'stage7_checks', 'As in the stages'))
SPAN_LOADS = (('base', 20, 20), ('sweep45', 20, 20), ('washout3', 10, 20), ('all', 10, 20))


# ------------------------------------------------------------------------------
# Overview
# ------------------------------------------------------------------------------
def overview(stages):
    '''the state of every stage of the plan'''
    rows = []
    for no, name, key, limit in PLAN:
        s = stages.get(key)
        state = 'Done, %s' % s['date'] if s else 'Not run yet'
        rows.append(['%d' % no, name, limit, state])
    table('status', '@{}clll@{}', ['Stage', 'Subject', 'Pass limit', 'State'], rows,
           'The stages of the validation and their state.', 'tab:val-status')


# ------------------------------------------------------------------------------
# Stage 1
# ------------------------------------------------------------------------------
def wings(s):
    '''The wings with the NACA 0010; the other airfoils are in AirfoilReport.py.'''
    labels = {c['name']: case_name(c['label']) for c in s['cases']}
    order = [c['name'] for c in s['cases']]
    results = AirfoilReport.of(s, AIRFOILS[0])
    judged = [r for r in results if verdict(r)[0] is not None]
    numbers = dict(valDate=s['date'], valVsp=s['openvsp'].replace('OpenVSP ', ''), valWingCases='%d' % len(order),
                   valWingComparisons='%d' % len(results), valWingPassed='%d' % sum(verdict(r)[0] is True for r in results),
                   valWingFailed='%d' % sum(verdict(r)[0] is False for r in results),
                   valWingNotJudged='%d' % (len(results) - len(judged)),
                   valWingNoLoads='%d' % sum(r['loads'] is None for r in judged),
                   valSpanA='%g' % s['settings']['spans'][0], valSpanB='%g' % s['settings']['spans'][1],
                   valSettled='%g' % (100 * s['settings']['settled']), valLimit='%g' % (100 * s['settings']['limit']))

    # one line per quantity
    rows = []
    for q, (name, how) in QUANTITIES.items():
        v = [(abs(r['diff'][q]), r) for r in judged if q in r['diff']]
        if not v:
            continue
        top, where = max(v, key=lambda t: t[0])
        inside = sum(a <= SET.LIMIT for a, _ in v)
        numbers['valMax' + {'CL0': 'ZeroLift'}.get(q, q.replace('_', ''))] = '%.2f' % (100 * top)     # (letters only)
        rows.append([name, how, '%d' % len(v), '%d' % inside, '%.2f\\,\\%%' % (100 * np.mean([a for a, _ in v])),
                     '%.2f\\,\\%%' % (100 * top), '%s, %s' % (labels[where['case']], mesh(where['n'], where['m']))])
    table('wing_quantities', '@{}>{\\raggedright\\arraybackslash}p{0.17\\linewidth}>{\\raggedright\\arraybackslash}'
           'p{0.13\\linewidth}cccc>{\\raggedright\\arraybackslash}p{0.24\\linewidth}@{}',
           ['Quantity', 'Difference', 'Compared', 'Within 1\\,\\%', 'Mean', 'Largest', 'Largest in'], rows,
           'Stage 1, by quantity: size of the differences between ADAPTS and VSPAERO on the same panels (NACA 0010).',
           'tab:val-wing-quantities', size='footnotesize')

    # one line per case: the largest difference over the meshes
    rows, group = [], None
    for c in s['cases']:
        own = [r for r in judged if r['case'] == c['name']]
        if group not in (None, c['group']):
            rows.append('\\addlinespace')
        group = c['group']
        cells = []
        for q in QUANTITIES:
            v = [r['diff'][q] for r in own if q in r['diff']]
            cells.append(pct(max(v, key=abs)) if v else NOT)
        ok = [verdict(r)[0] for r in results if r['case'] == c['name']]
        rows.append([labels[c['name']]] + cells + ['Pass' if all(ok) else 'Above 1\\,\\%' if False in ok else 'Not judged'])
    table('wing_cases', '@{}lcccccl@{}', ['Case', '$C_{L\\alpha}$', 'Worst strip', '$C_L$ at $0\\degr$', 'Aero. centre',
                                           '$C_m$ at $C_L = 0$', 'Result'], rows,
           'Stage 1, by case: the largest difference over the three meshes, in per cent (aerodynamic centre: per cent of '
           'the mean chord). Airfoil NACA 0010.', 'tab:val-wing-cases', size='footnotesize')

    # every number, for the appendix
    rows, last = [], None
    for r in results:
        if last not in (None, r['case']):
            rows.append('\\addlinespace')
        ok, bad = verdict(r)
        v, w, d = r['vsp'], r['loads'], r['diff'] or {}
        rows.append([labels[r['case']] if r['case'] != last else '', mesh(r['n'], r['m']),
                     num(r['adapts']['CLa']), num(v and v['CLa']), pct(d.get('CLa')), num(r['adapts']['x_ac']),
                     num(w and w['x_ac']), pct(d.get('strip')),
                     ('Pass' if w else 'Pass, lift only') if ok else 'Above' if ok is False else 'Not judged'])
        last = r['case']
    table('wing_all', '@{}lcccccccl@{}',
           ['Case', 'Panels', '\\multicolumn{2}{c}{$C_{L\\alpha}$ [1/rad]}', 'Diff. [\\%]',
            '\\multicolumn{2}{c}{Aero. centre [MAC]}', 'Worst strip [\\%]', 'Result \\\\\n & & ADAPTS & VSPAERO & & ADAPTS & '
            'VSPAERO & &'], rows,
           'Stage 1, every comparison with the NACA 0010: lift slope, aerodynamic centre (VSPAERO after the quarter panel) and worst strip.',
           'tab:val-wing-all', long=True, size='scriptsize')
    rows, last = [], None
    for r in results:
        if not r['diff'] or 'CL0' not in r['diff']:
            continue
        w, d = r['loads'], r['diff']
        rows.append([labels[r['case']] if r['case'] != last else '', mesh(r['n'], r['m']), num(r['adapts']['CL0'], 5),
                     num(r['vsp']['CL0'], 5), pct(d['CL0']), num(r['adapts']['Cm_ac'], 5), num(w and w['Cm_ac'], 5),
                     pct(d.get('Cm_ac'))])
        last = r['case']
    table('wing_zero', '@{}>{\\raggedright\\arraybackslash}p{0.27\\linewidth}ccccccc@{}',
           ['Case', 'Panels', '\\multicolumn{2}{c}{$C_L$ at $0\\degr$}', 'Diff. [\\%]', '\\multicolumn{2}{c}{$C_m$ at zero lift}',
            'Diff. [\\%] \\\\\n & & ADAPTS & VSPAERO & & ADAPTS & VSPAERO &'], rows,
           'Stage 1, wings that lift at zero angle because of their twist (NACA 0010). The difference in the moment is a part of the largest moment of the '
           'stage.', 'tab:val-wing-zero', size='footnotesize')

    # plots: differences by case, span loads
    pick = {(r['case'], r['n'], r['m']): r for r in results}
    meshes = [tuple(m) for m in s['settings']['meshes']]
    rows = []
    for i, c in enumerate(order):
        d = [pick[(c,) + m]['diff'] or {} for m in meshes]
        rows.append([i, '{%s}' % labels[c].replace(',', '{,}')] + [100 * x[q] if q in x else 'nan'
                                                                  for q in ('CLa', 'strip', 'x_ac') for x in d])
    csv('wing_differences', ['i', 'case'] + ['%s_%dx%d' % (q, *m) for q in ('CLa', 'strip', 'xac') for m in meshes], rows)
    a = np.radians(2.0)
    for name, n, m in SPAN_LOADS:
        r = pick.get((name, n, m))
        if not r or not r['loads']:
            raise ValueError('report: no accepted loads for the span load plot of %s %dx%d' % (name, n, m))
        half = [c for c in s['cases'] if c['name'] == name][0]['y'][-1]
        o, v = r['adapts'], r['loads']
        csv('span_%s' % name, ['eta', 'adapts', 'vspaero'],
             [[y / half, o0 + oa * a, v0 + va * a]
              for y, o0, oa, v0, va in zip(o['y'], o['cl0'], o['cla'], v['cl0'], v['cla'])])

    # why VSPAERO is scaled
    for k, st in enumerate(s['size_study']):
        ref = st['runs'][-2]['CLa']
        csv('size_%s' % st['case'], ['span', 'wake', 'surface'],
             [[r['span'], 100 * (r['CLa'] / ref - 1.0), 100 * (r['CLa_surface'] / ref - 1.0)] for r in st['runs']])
        numbers['valSizeWorst' + 'AB'[k]] = '%.1f' % (100 * max(abs(r['CLa'] / ref - 1.0) for r in st['runs']))

    # induced drag
    rows, spread, both = [], [], []
    for r in judged:
        if (r['n'], r['m']) != (10, 20):
            continue
        d, lo, hi = r['diff'], r['vsp']['CDi_wake'], r['loads'] and r['loads']['CDi_surface']
        rows.append([labels[r['case']], num(1e4 * r['adapts']['CDi'], 2), num(1e4 * lo, 2), pct(d['CDi_wake'], 1),
                     num(1e4 * hi, 2) if hi else NOT, pct(d.get('CDi_surface'), 1)])
        if hi:
            spread.append(abs(hi / lo - 1.0))
            both.append(abs(d['CDi_surface']))
    table('induced', '@{}lccccc@{}', ['Case', 'ADAPTS', 'VSPAERO, wake', 'Diff. [\\%]', 'VSPAERO, surface', 'Diff. [\\%]'], rows,
           'Induced drag at 2\\degr, $C_{D_i} \\times 10^4$, on $10 \\times 20$ panels. Reported, not judged.', 'tab:val-induced',
           size='footnotesize')
    numbers.update(valDragSpread='%.0f' % (100 * max(spread)), valDragSurface='%.1f' % (100 * max(both)))

    # inside ADAPTS
    rows, worst = [], 0.0
    for d in s['defaults']:
        e = {q: d['default'][q] / d['fine'][q] - 1.0 for q in ('CLa', 'CDi')}
        x = d['default']['x_ac'] - d['fine']['x_ac']
        worst = max(worst, abs(e['CLa']), abs(x))
        rows.append([labels[d['case']], num(d['default']['CLa']), num(d['fine']['CLa']), pct(e['CLa']), pct(x), pct(e['CDi'])])
    table('defaults', '@{}lccccc@{}', ['Case', '$C_{L\\alpha}$, $20 \\times 6$', '$C_{L\\alpha}$, $40 \\times 16$', 'Diff. [\\%]',
                                        'Aero. centre [\\% MAC]', 'Induced drag [\\%]'], rows,
           'ADAPTS\'s default panels ($20 \\times 6$, cosine spacing) against fine ones.', 'tab:val-defaults', size='footnotesize')
    numbers['valDefaultWorst'] = '%.2f' % (100 * worst)
    rows, ends = [], {k: [] for k in ('lifting_line', 'semi_empirical')}
    for d in s['methods']:
        e = {k: d[k] / d['vlm'] - 1.0 for k in ends}
        for k in ends:
            ends[k].append(e[k])
        rows.append([labels[d['case']], num(d['vlm']), num(d['lifting_line']), pct(e['lifting_line'], 1),
                     num(d['semi_empirical']), pct(e['semi_empirical'], 1)])
    table('methods', '@{}lccccc@{}', ['Case', 'Vortex lattice', 'Lifting line', 'Diff. [\\%]', 'Semi-empirical', 'Diff. [\\%]'],
           rows, 'Lift slope [1/rad] of ADAPTS\'s other wing methods against its vortex lattice on fine panels.',
           'tab:val-methods', size='footnotesize')
    straight = [e for e, d in zip(ends['lifting_line'], s['methods']) if not d['case'].startswith(('sweep', 'cranked', 'all'))]
    numbers.update(valLineLow='%.0f' % (100 * min(straight)), valLineHigh='%.0f' % (100 * max(straight)),
                   valLineSwept='%.0f' % (100 * max(ends['lifting_line'])),
                   valSemiLow='%.0f' % (100 * min(ends['semi_empirical'])), valSemiHigh='%.0f' % (100 * max(ends['semi_empirical'])))
    ar = [(c['name'], 2 * c['y'][-1] / np.mean(c['c'])) for c in s['cases'] if c['group'] == 'Aspect ratio']
    by = {d['case']: d for d in s['methods']}
    csv('lift_aspect', ['AR', 'vlm', 'lifting_line', 'semi_empirical', 'vspaero'],
         [[float(x), pick[(n, 20, 20)]['adapts']['CLa'], by[n]['lifting_line'], by[n]['semi_empirical'],
           pick[(n, 20, 20)]['vsp']['CLa']] for n, x in ar])
    csv('lift_sweep', ['sweep', 'vlm', 'lifting_line', 'semi_empirical', 'vspaero'],
         [[float(x), pick[(n, 20, 20)]['adapts']['CLa'], by[n]['lifting_line'], by[n]['semi_empirical'],
           pick[(n, 20, 20)]['vsp']['CLa']] for n, x in (('base', 0), ('sweep15', 15), ('sweep30', 30), ('sweep45', 45))])
    return numbers


def avl(t):
    '''the numbers of the comparison with the result of AVL that OpenVSP ships (results/trials.json)'''
    return dict(valAvlLift='%.2f' % abs(100 * (t['avl']['CLa']['adapts'] / t['avl']['CLa']['avl'] - 1)), valAvlStrip='%.2f' % (100 * t['avl']['worst_strip']))


def write(stages):
    '''Every table and plot file of the report. stages: {results file: contents or None}.'''
    need, records = ('stage1_wings', 'stage2_drag_mass', 'stage3_stability', 'stage4_controls', 'stage5_effect', 'stage6_rotors', 'stage1_first_rules'), ('trials', 'before_corrections', 'stage6_turning', 'stage7_checks', 'stability_lattice')
    if not all(stages.get(k) for k in need + records):
        raise FileNotFoundError('the report needs %s in results/' % ', '.join(k + '.json' for k in need + records))
    os.makedirs(GENERATED, exist_ok=True)
    os.makedirs(PLOTS, exist_ok=True)
    overview(stages)
    numbers = dict(wings(stages['stage1_wings']), **avl(stages['trials']))
    numbers.update(AirfoilReport.write(stages['stage1_wings'], stages['stage2_drag_mass']))
    numbers.update(DragMassReport.write(stages['stage2_drag_mass']))
    numbers.update(StabilityReport.write(stages['stage3_stability'], stages['before_corrections']))
    numbers.update(ControlReport.write(stages['stage4_controls'], stages['before_corrections']))
    numbers.update(EffectReport.write(stages['stage5_effect']))
    numbers.update(RotorReport.write(stages['stage6_rotors'], stages['stage6_turning']))
    numbers.update(LatticeReport.write(stages['stage3_stability'], stages['stage5_effect'], stages['stability_lattice']))
    numbers.update(StoredReport.write(stages['stage7_checks']))
    numbers.update(VspFailures.write(*(stages[k] for k in need)))
    tex('numbers', ['\\newcommand{\\%s}{%s}' % kv for kv in sorted(numbers.items())])
    print('Report tables written to %s' % GENERATED)

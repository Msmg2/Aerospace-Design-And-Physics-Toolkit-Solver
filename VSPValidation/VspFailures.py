'''
The part of the Validation Report that lists what did not pass: every value above
1 %, every quantity that was not judged, every run of VSPAERO that was rejected, and
the differences that were above 1 % before the rules were complete.

write(stage1, ..., stage6, first)
                             writes these tables and returns the numbers the text quotes
  count_table                  how many values passed and failed, group by group
  limit_table                  above 1 % where the limit applies
  drag_table                   induced drag on every mesh, against both values of VSPAERO
  rejected_table               the runs whose loads were rejected
  first_table                  above 1 % under the earlier rules, and the same values now
SHAPE_CAUSES                   the cause of the failures of Stage 2

first: results/stage1_first_rules.json, a record of the first two runs of Stage 1.

Overview in VSPValidation.py.
'''
import ControlStage
import DragMassStage
import EffectStage
import RotorCases
import RotorStage
import StabilityStage
import VspSettings as SET
from NacaSections import AIRFOILS, CAMBERED, PLAIN
from VspTables import NOT, SYMBOL, case_name, mesh, num, pct, table
from WingStage import QUANTITIES, verdict

WIDE = '>{\\raggedright\\arraybackslash}p{%.2f\\linewidth}'

SHAPE_CAUSES = {'wetted': 'Model: area of the projection', 'skin': 'Model: area of the projection', 'shell': 'Model: the wing as a flat plate',
                'Pitch inertia': 'Model: the wing as a flat plate', 'CG height': 'Model: the skin around a straight chord'}
HINGE = 'OpenVSP: puts the hinge line up to 0.6\\,\\% of the chord too far forward on this camber line'
STATIONS = 'Numerical: the default of 40 blade stations'
PARTS = (('Stage 2, geometry and wetted area', ('planform', 'wetted', 'bodies')), ('Stage 2, atmosphere and friction', ('atmosphere', 'friction')),
         ('Stage 2, parasite drag and form factor', ('drag', 'factor')), ('Stage 2, mass and CG of the skin', ('skin',)),
         ('Stage 2, moments of inertia', ('plate', 'shell')), ('Stage 2, a whole aircraft', ('aircraft',)),
         ('Stage 2, form factor against every formula', ('factors',)), ('Stage 2, partly laminar friction', ('mixed',)),
         ('Stage 2, wetted area of parts that overlap', ('hidden',)), ('Stage 2, the base wing with six airfoils', ('airfoils',)))


def _count(values):
    inside = sum(abs(v) <= SET.LIMIT for v in values)
    return len(values), inside, len(values) - inside


def count_table(s, s2, s3, s4, s5, s6):
    '''How many values were compared, within 1 %, above it and not judged. Returns the numbers of it the text quotes.'''
    judged = [r for r in s['results'] if verdict(r)[0] is not None]

    def panels(codes):
        own = [r for r in judged if r['airfoil'] in codes]
        return [r['diff'][q] for r in own for q in QUANTITIES if q in r['diff']], sum(2 + ('CL0' in r['diff']) for r in own if not r['loads'])   # strip, centre, moment
    plain, bent = panels(PLAIN), panels(CAMBERED)
    camber = [v for r in s['camber'] for v in r['diff'].values()]
    camber_out = sum(q not in r['diff'] for r in s['camber'] for q in ('CL0', 'Cm_ac'))
    first = [r for r in judged if r['airfoil'] == AIRFOILS[0]]
    groups = [                                             # (name, limit, differences, not judged)
        ('Stage 1, NACA %s' % ' and '.join(PLAIN), True) + plain, ('Stage 1, the four airfoils with camber, lift slope and strips', True) + bent,
        ('Stage 1, the same, lift and moment at zero angle', True, camber, camber_out)]
    for label, parts in PARTS:
        own = [i for i in s2['items'] if i['group'] in parts]
        groups.append((label, own[0]['limited'], [i['diff'] for i in own if i['accepted']], sum(not i['accepted'] for i in own)))
    stability = [r['adapts'][q] / r['vsp'][q] - 1.0 for r in s3['results'] if r['vsp'] for q in r['spread'] if abs(r['vsp'][q]) > 1e-4]
    controls = [c['adapts'][q] / c['vsp'][q] - 1.0 for _, c, q in ControlStage.pairs(s4)]
    controls_out = sum(len(c['adapts']) for r in s4['results'] for c in r['controls'] if not c['vsp'])
    adding_out = 5 * sum(r['state'] is None for r in s4['results'] if r['case'] == ControlStage.CASES.ADDED)
    lost = sum(r['vsp'] is None for r in s5['results'])
    rotor = {w: [i['diff'] for i in s6['items'] if i['what'] == w] for w in ('equations', 'stations', 'narrow')}
    hover = [RotorCases.rotor_form(m['adapts']['kT'], 0.0)[0] / m['CT'] - 1.0 for m in s6['measured']]
    propeller = [r for r in RotorStage.pick(s6, 'propeller')]
    groups += [
        ('Stage 6, the blade equations solved in another way', True, rotor['equations'], 0),
        ('Stage 6, the same with the default blade stations', True, rotor['stations'], 0),
        ('Stage 6, very narrow blades against a lattice', True, rotor['narrow'], 0),
        ('Stage 6, thrust and power of the propeller', False, RotorStage.pairs(s6), 3 * len(propeller) - len(RotorStage.pairs(s6))),
        ('Stage 6, thrust of the measured rotor in hover', False, hover, 0),
        ('Stage 5, the modes by a second way', True, [i['diff'] for i in s5['items']], 2 * len(s5['results']) - len(s5['items'])),
        ('Stage 4, adding up the force of the controls', True, [i['diff'] for i in s4['items'] if i['what'] == 'adding'], adding_out),
        ('Stage 4, area of the controls', True, [i['diff'] for i in s4['items'] if i['what'] == 'area'], 0),
        ('Stage 4, charts against the printed page', True, [i['diff'] for i in s4['items'] if i['what'] == 'chart'], 0),
        ('Stage 3, adding up the surfaces', True, [i['diff'] for i in s3['adding_up']], 4 * sum(d['vsp'] is None for d in s3['downwash'])),
        ('Stage 1, induced drag against the surface', False,
         [r['diff']['CDi_surface'] for r in first if 'CDi_surface' in r['diff']], sum(r['loads'] is None for r in first)),
        ('Stage 1, induced drag against the wake', False, [r['diff']['CDi_wake'] for r in first], 0),
        ('Stage 1, lifting line and semi-empirical method', False,
         [d[k] / d['vlm'] - 1.0 for d in s['methods'] for k in ('lifting_line', 'semi_empirical')], 0),
        ('Stage 3, stability derivatives, lift and moment', False, stability, 15 * sum(r['vsp'] is None for r in s3['results'])),
        ('Stage 4, controls', False, controls, controls_out),
        ('Stage 5, modes and control of the aircraft', False, EffectStage.pairs(s5), len(EffectStage.RELATIVE) * lost)]
    rows, total = [], {}
    for limited in (True, False):
        rows.append('\\multicolumn{5}{@{}l}{\\emph{%s}} \\\\' % (
            'The limit of 1\\,\\% applies' if limited else 'Compared only, there is no limit'))
        for label, has, values, out in sorted(groups, key=lambda g: g[0][:7]):
            if has == limited:
                n, inside, above = _count(values)
                total[limited] = [a + b for a, b in zip(total.get(limited, [0] * 4), (n, inside, above, out))]
                rows.append([label, '%d' % n, '%d' % inside, '\\textbf{%d}' % above if above and limited else '%d' % above,
                             '%d' % out if out else NOT])
        rows.append('\\addlinespace')
    table('count', '@{}lcccc@{}', ['Values compared', 'Number', 'Within 1\\,\\%', 'Above 1\\,\\%', 'Not judged'], rows[:-1],
          'Passed and failed at a glance. Every quantity of every case is one value.', 'tab:val-count')
    n, inside, above, out = total[True]
    return dict(valCountPlain='%d' % len(plain[0]), valCountPlainOut='%d' % plain[1], valCountPanels='%d' % len(plain[0] + bent[0]),
                valCountPanelsAbove='%d' % _count(plain[0] + bent[0])[2], valCountPanelsOut='%d' % (plain[1] + bent[1]),
                valCountCamber='%d' % len(camber), valCountCamberInside='%d' % _count(camber)[1],
                valCountCamberAbove='%d' % _count(camber)[2], valCountCamberOut='%d' % camber_out, valCountControl='%d' % len(controls),
                valCountControlAbove='%d' % _count(controls)[2], valCountLimited='%d' % n, valCountInside='%d' % inside,
                valCountAbove='%d' % above, valCountOut='%d' % out, valCountStability='%d' % len(stability),
                valCountStabilityAbove='%d' % _count(stability)[2])


def limit_table(s, s2, s3, s4, s5, s6):
    '''Every value above 1 % where the limit applies, but those of the wings with camber (they are in AirfoilReport.py).'''
    rows = []
    labels = {c['name']: case_name(c['label']) for c in s['cases']}
    for r in s['results']:
        for q in verdict(r)[1]:
            tip = q == 'strip' and r['diff']['tip_is_worst']
            rows.append(['%s, NACA %s, %s' % (labels[r['case']], r['airfoil'], mesh(r['n'], r['m'])), QUANTITIES.get(q, (q,))[0], NOT, NOT,
                         pct((r['diff'] or {}).get(q), 1), 'Strip at the tip, VSPAERO' if tip else 'Not looked into yet'])
    for i in s2['items']:
        if DragMassStage.verdict(i)[0] is False:
            label = i['case'].replace(' %', '\\,\\%').replace(', 12\\,\\% thick', '')
            rows.append(['%s: %s' % (dict(wetted='Areas', skin='Skin', shell='Inertia', airfoils='Base wing').get(i['group'], i['group']), case_name(label)), i['quantity'],
                         num(i['adapts']), num(i['vsp']), pct(i['diff'], 1), SHAPE_CAUSES.get(i['quantity'] if i['group'] == 'airfoils' else i['group'], 'Not looked into yet')])
    for i in s3['adding_up']:
        if not StabilityStage.verdict(i)[0]:
            rows.append(['Adding up: %s, NACA %s' % (case_name(i['label']), i['airfoil']), SYMBOL[i['quantity']], num(i['adapts']), num(i['vsp']),
                         pct(i['diff'], 1), 'Not looked into yet'])
    out = [i for i in s4['items'] if not ControlStage.verdict(i)[0]]
    for i in out:
        if i['what'] != 'area':
            chart = i['what'] == 'chart'
            digits = 6 if chart and i['case'] == '3.11' else 4
            rows.append(['%s: %s' % ('Chart' if chart else 'Adding up', case_name(i['label'].replace(' %', '\\,\\%'))) + ('' if chart else ', NACA %s' % i['airfoil']), SYMBOL.get(i['quantity'], i['quantity']), num(i['adapts'], digits),
                         num(i['vsp'], digits), pct(i['diff'], 1), 'Error: chart read inaccurately' if chart else 'Not looked into yet'])
    for i in s5['items']:
        if not EffectStage.verdict(i)[0]:
            rows.append(['Modes by a second way: %s, NACA %s' % (case_name(i['label']), i['airfoil']), 'Root', NOT, NOT, pct(i['diff'], 1), 'Not looked into yet'])
    for i in s6['items']:
        if not RotorStage.verdict(i)[0]:
            rows.append(['Blade equations, %s' % {'propeller': 'propeller at %g\\,m/s' % i['V'], 'rotor': 'lift rotor', 'measured': 'measured rotor at %g\\degr' % i['pitch']}[i['blade']], {'kT': 'Thrust $k_T$', 'kP': 'Power $k_P$'}[i['quantity']], num(i['adapts'], 5),
                         num(i['second'], 5), pct(i['diff'], 1), STATIONS if i['what'] == 'stations' else 'Not looked into yet'])
    for a in AIRFOILS:                                     # (one line for all controls with an airfoil: they have one cause)
        own = [i['diff'] for i in out if i['what'] == 'area' and i['airfoil'] == a]
        if own:
            rows.append(['Areas of %d controls, NACA %s' % (len(own), a), 'Area', NOT, NOT, '%s to %s' % (pct(max(own), 1), pct(min(own), 1)), HINGE if a.startswith('4') else 'Not looked into yet'])
    table('failed_limit', '@{}' + WIDE % 0.26 + WIDE % 0.13 + 'ccc' + WIDE % 0.19 + '@{}', ['Case', 'Quantity', 'ADAPTS', 'Reference', 'Diff. [\\%]', 'Cause'], rows,
          'Failed: every value above 1\\,\\% where the limit applies, except the lift and moment of cambered wings at zero angle.', 'tab:val-failed-limit',
          long=True, size='footnotesize')


def drag_table(s):
    '''Induced drag on every mesh, against VSPAERO's surface and wake. Returns the largest differences.'''
    labels = {c['name']: case_name(c['label']) for c in s['cases']}
    meshes = [tuple(m) for m in s['settings']['meshes']]
    pick = {(r['case'], r['n'], r['m']): r['diff'] or {} for r in s['results'] if r['airfoil'] == AIRFOILS[0]}
    rows = [[labels[c['name']]] + [pct(pick[(c['name'],) + m].get(q), 1) for q in ('CDi_surface', 'CDi_wake') for m in meshes]
            for c in s['cases']]
    head = ['Case', '\\multicolumn{3}{c}{Against the surface [\\%]}', '\\multicolumn{3}{c}{Against the wake [\\%]} \\\\\n & '
            + ' & '.join([mesh(*m) for m in meshes] * 2)]
    table('failed_drag', '@{}lcccccc@{}', head, rows,
          'Induced drag of ADAPTS against VSPAERO\'s two values, on every mesh (NACA 0010).', 'tab:val-failed-drag', size='footnotesize')

    def top(q, some):
        return '%.1f' % (100 * max(abs(pick[(c['name'],) + m][q]) for c in s['cases'] for m in some if q in pick[(c['name'],) + m]))
    return dict(valDragSurfaceAll=top('CDi_surface', meshes), valDragWakeAll=top('CDi_wake', meshes),
                valDragSurfaceFine=top('CDi_surface', [(20, 20)]))


def _rejected(r, low, high):
    '''the runs of a comparison whose loads do not count'''
    return [z for z in r['sizes'] if z.get('error') or not low <= z['tip'] <= high]


def rejected_table(s):
    '''The comparisons in which loads of VSPAERO were rejected. Returns the number of runs and of rejected ones.'''
    low, high = s['settings']['clean']
    labels = {c['name']: case_name(c['label']) for c in s['cases']}
    rows = []
    for r in (r for r in s['results'] if r['airfoil'] == AIRFOILS[0]):
        out = _rejected(r, low, high)
        if out:
            good = [z for z in r['sizes'] if z not in out]
            rows.append([labels[r['case']], mesh(r['n'], r['m']), ', '.join('%g (%s)' % (z['span'], 'error' if z.get('error') else '$%+.1f$' % (100 * z['tip']))
                                                                          for z in sorted(out, key=lambda z: z['span'])),
                         ', '.join('%g' % z['span'] for z in good) or NOT, 'Yes' if r['loads'] else '\\textbf{No}'])
    table('rejected', '@{}lc' + WIDE % 0.36 + 'cc@{}',
          ['Wing', 'Panels', 'Rejected sizes: span (lift of the surface above the wake, \\%)', 'Good sizes', 'Loads judged'], rows,
          'NACA 0010: runs of VSPAERO whose loads were rejected, because the surface and the wake gave a different lift.', 'tab:val-rejected',
          long=True, size='footnotesize')
    rows, runs, bad, lost = [], 0, 0, 0
    for a in AIRFOILS:
        own = [r for r in s['results'] if r['airfoil'] == a]
        n, out = sum(len(r['sizes']) for r in own), sum(len(_rejected(r, low, high)) for r in own)
        none = [r for r in own if not r['loads']]
        runs, bad, lost = runs + n, bad + out, lost + len(none)
        rows.append(['NACA %s' % a, '%d' % n, '%d' % out, '%d' % len(own), '%d' % len(none), '%d' % len({r['case'] for r in none})])
    table('rejected_airfoils', '@{}lccccc@{}', ['Airfoil', 'Runs', 'Rejected', 'Comparisons', 'Without loads', 'On so many wings'], rows,
          'Runs of VSPAERO by airfoil, and the comparisons for which no model size gave loads that count.', 'tab:val-rejected-airfoils', size='footnotesize')
    return dict(valRuns='%d' % runs, valRunsRejected='%d' % bad, valRunsNoLoads='%d' % lost)


def first_table(s, first):
    '''What was above 1 % before the rules were complete, and the same value now.'''
    labels = {c['name']: case_name(c['label']) for c in s['cases']}
    now = {(r['case'], r['n'], r['m']): r['diff'] or {} for r in s['results'] if r['airfoil'] == AIRFOILS[0]}
    rows, last = [], None
    for v in first['values']:
        if v['version'] != last:
            rows.append('\\multicolumn{6}{@{}l}{\\emph{%s}} \\\\' % first['versions'][str(v['version'])])
            last = v['version']
        rows.append([labels[v['case']], mesh(v['n'], v['m']), QUANTITIES[v['quantity']][0].split(',')[0], pct(v['difference'], 1),
                     v['cause'], pct(now[(v['case'], v['n'], v['m'])].get(v['quantity'])).replace(NOT, 'not judged')])
    table('first_rules', '@{}lcl' + 'c' + WIDE % 0.30 + 'c@{}',
          ['Wing', 'Panels', 'Quantity', 'Then [\\%]', 'Traced to', 'Now [\\%]'], rows,
          'Wings without camber: what was above 1\\,\\% before the rules for VSPAERO and the definitions were complete.',
          'tab:val-first-rules', long=True, size='footnotesize')
    bent = first['cambered_around_0']
    return dict(valFirstAbove='%d' % len({(v['case'], v['n'], v['m']) for v in first['values'] if v['version'] == 1}),
                valFirstBentAbove='%d' % bent['above'], valFirstBentCount='%d' % bent['compared'], valFirstBentWorst='%.1f' % (100 * bent['largest']))


def write(s, s2, s3, s4, s5, s6, first):
    '''Every table of what did not pass. Returns the numbers the text quotes.'''
    numbers = count_table(s, s2, s3, s4, s5, s6)
    limit_table(s, s2, s3, s4, s5, s6)
    numbers.update(drag_table(s))
    numbers.update(rejected_table(s))
    numbers.update(first_table(s, first))
    return numbers

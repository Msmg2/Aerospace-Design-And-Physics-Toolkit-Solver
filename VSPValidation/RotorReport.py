'''
The tables and plot data of Stage 6 (propellers and rotors) in the Validation Report.

write(s, turning)   from the stored results of the stage (RotorStage.py) and of VSPAERO's turning blades
                    (RotorTrials.py); returns the numbers the text quotes
turn(t)             thrust of a trial with turning blades: mean and swing of every turn

Overview in VSPValidation.py; how a table is written: VspTables.py.
'''
import numpy as np

import RotorCases as CASES
import RotorStage as STAGE
from AdaptsRotor import MODELS
from NacaSections import AIRFOILS
from VspTables import NOT, csv, num, pct, table

PLAIN = STAGE.PLAIN
NAMES = {'propeller': 'Propeller', 'rotor': 'Lift rotor', 'measured': 'Measured rotor'}
WHO = (('adapts', 'ADAPTS'), ('real', 'ADAPTS, template\'s airfoil data'), ('vsp', 'VSPAERO, steady mode'), ('lattice', 'Second lattice, measured wake'))


def _j(case):
    '''advance ratio V / (n D)'''
    b = CASES.BLADES[case['blade']]
    return case['V'] / (b['rpm'] / 60.0 * 2.0 * b['R'])


def turn(t):
    v = np.array(t['kT'])[:t['steps'] * t['turns']].reshape(t['turns'], t['steps'])
    return v.mean(axis=1), np.ptp(v, axis=1)


def _ends(values, digits=1):
    '''"+8 to +11" in per cent'''
    v = [100.0 * x for x in values if x is not None]
    a, b = ('$%+.*f$' % (digits, x) for x in (min(v), max(v)))
    return a if a == b else '%s to %s' % (a, b)


def _section_lift(r, b):
    '''(r / R, section lift) of a hovering rotor from its thrust along the blade'''
    x, d = np.array(r['x']), np.array(r['dkT'])
    ok = x > 0.0
    return x[ok], 8.0 * b['R'] * d[ok] / (b['N'] * np.pi ** 2 * x[ok] ** 2 * b['c'])


def write(s, turning):
    '''Every table and plot file of the stage.'''
    blades, few = s['settings']['blades'], s['settings']['strips'][0]
    ok = [r for r in STAGE.pick(s, 'propeller') if r['vsp']]
    plain = [r for r in STAGE.pick(s, 'propeller', PLAIN)]

    # the blades
    rows = [[NAMES[k], '%d' % b['N'], '%g' % (2 * b['R']), '%g' % b['rcut'], '%g' % b['c'], '%g' % (b['c'] * b['tap']), '$%g$' % b['twist'], '%g' % b['rpm'],
             ', '.join('%g' % v for v in CASES.SPEEDS) if k == 'propeller' else '0',
             '%g' % CASES.PITCH[k] if k in CASES.PITCH else ', '.join('%d' % p for p in CASES.MEASURED)] for k, b in blades.items()]
    table('rotor_blades', '@{}lccccccccc@{}', ['', 'Blades', 'Diameter', 'Cutout', 'Root chord', 'Tip chord', 'Twist', 'Speed', 'Flight speed', 'Pitch at the root \\\\\n & & [m] & [m] & [m] & [m] & [\\degr] & [1/min] & [m/s] & [\\degr]'], rows,
          'The propeller and the rotors of Stage~6, the same in both programs. Chord and twist change linearly from the cutout to the tip. The pitch is counted from the zero-lift angle of the airfoil.', 'tab:val-rotor-blades', size='footnotesize')

    # does the steady mode settle
    short, long = s['settings']['nodes']

    def run(r, nodes):
        '''the run of a result with few strips at the large size'''
        return [x for x in r['runs'] if (x['strips'], x['D'], x['nodes']) == (few, s['settings']['spans'][1], nodes)][0]
    base = {b: run([r for r in s['results'] if r['blade'] == b and r['airfoil'] == PLAIN and r['V'] == (CASES.BASE_SPEED if b == 'propeller' else 0.0)][0], short) for b in STAGE.STUDIED}
    rows = []
    settings = {'size': s['settings']['spans'][1], 'nodes': short, 'iterations': None, 'strips': few, 'panels': s['settings']['panels']}
    for what, (label, _, values) in STAGE.STUDY.items():
        for i, v in enumerate(values):
            cells = []
            for b in STAGE.STUDIED:
                x = [x for x in s['study'][b] if x['what'] == what and x['value'] == v][0]
                cells += [pct(x[q] / base[b][q] - 1.0) if x[q] else NOT for q in ('kT', 'kP')]
            usual = '%g' % settings[what] if settings[what] else '10; 20'
            rows.append([label if i == 0 else '', usual if i == 0 else '', '%g' % v] + cells)
        rows.append('\\addlinespace')
    table('rotor_settle', '@{}lcccccc@{}', ['Setting', 'Usual', 'Changed to', '\\multicolumn{2}{c}{Propeller, %g\\,m/s}' % CASES.BASE_SPEED, '\\multicolumn{2}{c}{Lift rotor, hover} \\\\\n & & & Thrust & Power & Thrust & Power'], rows[:-1],
          'VSPAERO\'s steady mode: change of thrust and power [\\%] when one setting is changed (NACA 0012).', 'tab:val-rotor-settle', size='footnotesize')

    # turning blades
    steady = {(r['blade'], r['pitch'], r['V']): run(r, long) for r in s['results'] if r['airfoil'] == PLAIN}
    rows, compared = [], {(r['blade'], r['V'], r['steps']): r for r in s['turning']}
    for t in turning['trials']:
        mean, _ = turn(t)
        c = compared[t['blade'], t['V'], t['steps']]
        other, at = steady.get((t['blade'], t['pitch'], t['V'])), c['same_thrust']
        rows.append([NAMES[t['blade']], '%g' % t['V'], '%g' % (360.0 / t['steps']), '%d' % t['turns'], num(mean[-1]), '%.1f\\,\\%%' % (100 * c['swing']) if c['settled'] else '\\textbf{%.0f\\,\\%%}' % (100 * c['swing']), num(other['kT']) if other and 'kT' in other else NOT,
                     *((pct(c['gap'][0], 1), pct(at['gap'], 1)) if at else (NOT, NOT))])
    table('rotor_turning', '@{}lcccccccc@{}', ['', 'Flight', 'Step', 'Turns', '\\multicolumn{2}{c}{Thrust $k_T$, last turn}', 'Steady', '\\multicolumn{2}{c}{ADAPTS against it [\\%]} \\\\\n & speed [m/s] & [\\degr] & & mean & swing & mode & thrust & power, same thrust'], rows,
          'VSPAERO\'s turning blades (NACA 0012, %d strips): the last turn, the steady mode with as many strips, and ADAPTS at the same pitch and at the same thrust. Bold: it does not settle.' % turning['strips'], 'tab:val-rotor-turning', size='footnotesize')
    for name, blade, V in (('hover', 'measured', 0.0), ('climb', 'measured', 1.0), ('hover_lift', 'rotor', 0.0), ('climb_lift', 'rotor', 1.0)):
        t = [t for t in turning['trials'] if (t['blade'], t['V']) == (blade, V)][0]
        csv('rotor_%s' % name, ['turn', 'kT'], [[(i + 1.0) / t['steps'], v] for i, v in enumerate(t['kT']) if i >= t['steps'] // 2])

    # the second lattice
    rows = [[NAMES[r['blade']], r['airfoil'], '%g' % r['V'], '%.1f' % r['pitch'], num(r['vsp'][0], 5), num(r['lattice'][0], 5), pct(r['diff'][0]), num(r['vsp'][1], 5), num(r['lattice'][1], 5), pct(r['diff'][1])] for r in s['lattice']]
    table('rotor_second', '@{}lccccccccc@{}', ['', 'NACA', 'Flight', 'Pitch', '\\multicolumn{3}{c}{Thrust $k_T$}', '\\multicolumn{3}{c}{Power $k_P$} \\\\\n & & speed [m/s] & [\\degr] & VSPAERO & Lattice & Diff. [\\%] & VSPAERO & Lattice & Diff. [\\%]'], rows,
          'VSPAERO\'s steady mode against the second lattice, on the same panels (%d strips, %d along the chord) and with the same kind of wake.' % (few, s['settings']['panels']), 'tab:val-rotor-second', size='footnotesize')
    rows = [['%g' % r['V'], '%.2f' % r['radius'], num(r['fixed'][0], 5), num(r['free'][0], 5), pct(r['diff'][0], 1), num(r['fixed'][1], 5), num(r['free'][1], 5), pct(r['diff'][1], 1)] for r in s['free']]
    table('rotor_free', '@{}cccccccc@{}', ['Flight', 'Smallest radius', '\\multicolumn{3}{c}{Thrust $k_T$}', '\\multicolumn{3}{c}{Power $k_P$} \\\\\nspeed [m/s] & of the free wake & fixed & free & Diff. [\\%] & fixed & free & Diff. [\\%]'], rows,
          'The second lattice with a wake of fixed radius, as in VSPAERO\'s steady mode, and with one that is free to contract (propeller, NACA 0012).', 'tab:val-rotor-free', size='footnotesize')

    # the propeller
    rows = []
    for r in plain:
        v, at = r['vsp'], r.get('same_thrust')
        eta = [_j(r) * x['kT'] / x['kP'] if x else None for x in (r['adapts'], v)]
        rows.append(['%g' % r['V'], '%.2f' % _j(r), num(r['adapts']['kT']), num(v and v['kT']), pct(v and r['gap']['kT'], 1), num(r['adapts']['kP']), num(v and v['kP']), pct(v and r['gap']['kP'], 1), num(eta[0], 3), num(eta[1], 3),
                     pct(at and at['gap'], 1), '$%+.1f$' % at['turn'] if at else NOT])
    table('rotor_propeller', '@{}cccccccccccc@{}', ['Speed', '$J$', '\\multicolumn{3}{c}{Thrust $k_T$}', '\\multicolumn{3}{c}{Power $k_P$}', '\\multicolumn{2}{c}{Efficiency}',
                                                  '\\multicolumn{2}{c}{At VSPAERO\'s thrust} \\\\\n{}[m/s] & & ADAPTS & VSP. & Diff. [\\%] & ADAPTS & VSP. & Diff. [\\%] & ADAPTS & VSP. & power [\\%] & pitch [\\degr]'], rows,
          'The propeller with the NACA 0012, without drag: ADAPTS (blade element momentum theory with tip loss) and VSPAERO at the same pitch, and the power and pitch ADAPTS gives for the thrust of VSPAERO.', 'tab:val-rotor-propeller', size='footnotesize')
    rows = []
    for a in AIRFOILS:
        own = [STAGE.pick(s, 'propeller', a, V)[0] for V in CASES.SPEEDS]
        rows.append([a] + [pct(r['gap']['kT'] if r['vsp'] else None, 1) for r in own] + [pct(r['same_thrust']['gap'] if r.get('same_thrust') else None, 1) for r in own])
    table('rotor_airfoils', '@{}l' + 'c' * 2 * len(CASES.SPEEDS) + '@{}', ['NACA', '\\multicolumn{%d}{c}{Thrust at the same pitch [\\%%]}' % len(CASES.SPEEDS), '\\multicolumn{%d}{c}{Power at the same thrust [\\%%]} \\\\\n & ' % len(CASES.SPEEDS)
                                                                         + ' & '.join(['%g m/s' % V for V in CASES.SPEEDS] * 2)], rows,
          'ADAPTS against VSPAERO on the propeller, with every airfoil.', 'tab:val-rotor-airfoils', size='footnotesize')
    csv('rotor_propeller', ['J', 'kT', 'kTv', 'kP', 'kPv'], [[_j(r), r['adapts']['kT'], r['vsp']['kT'], r['adapts']['kP'], r['vsp']['kP']] for r in plain if r['vsp']])
    here = STAGE.pick(s, 'propeller', PLAIN, CASES.BASE_SPEED)[0]
    csv('rotor_loads_adapts', ['x', 'dkT'], [list(p) for p in zip(here['adapts']['x'], here['adapts']['dkT'])])
    csv('rotor_loads_vsp', ['x', 'dkT'], [list(p) for p in zip(here['vsp']['x'], here['vsp']['dkT'])])

    # narrow blades
    rows = [[r['airfoil'] if r['chord'] == 1.0 else '', '1' if r['chord'] == 1.0 else '1/%d' % round(1.0 / r['chord']), num(r['adapts'][0], 5), num(r['lattice'][0], 5), pct(r['diff'][0]), num(r['adapts'][1], 5), num(r['lattice'][1], 5), pct(r['diff'][1])] for r in s['chord']]
    table('rotor_chord', '@{}llcccccc@{}', ['NACA', 'Chord', '\\multicolumn{3}{c}{Thrust $k_T$}', '\\multicolumn{3}{c}{Power $k_P$} \\\\\n & & ADAPTS & Lattice & Diff. [\\%] & ADAPTS & Lattice & Diff. [\\%]'], rows,
          'ADAPTS against the second lattice with ever narrower blades (parts of the propeller\'s chord; %g\\,m/s).' % CASES.BASE_SPEED, 'tab:val-rotor-chord', size='footnotesize')
    csv('rotor_chord', ['chord', 'thrust', 'power'], [[r['chord'], 100 * r['diff'][0], 100 * r['diff'][1]] for r in s['chord'] if r['airfoil'] == PLAIN])
    csv('rotor_chord_camber', ['chord', 'thrust', 'power'], [[r['chord'], 100 * r['diff'][0], 100 * r['diff'][1]] for r in s['chord'] if r['airfoil'] == STAGE.BENT])
    rows = [['%d' % r['panels'], '$%.2f$' % r['zero_lift'], num(r['adapts'][0], 5), num(r['vsp'][0], 5), pct(r['diff'][0], 1), num(r['adapts'][1], 5), num(r['vsp'][1], 5), pct(r['diff'][1], 1)] for r in s['camber']]
    table('rotor_camber', '@{}cccccccc@{}', ['Panels', 'Zero-lift', '\\multicolumn{3}{c}{Thrust $k_T$}', '\\multicolumn{3}{c}{Power $k_P$} \\\\\n & angle [\\degr] & ADAPTS & VSPAERO & Diff. [\\%] & ADAPTS & VSPAERO & Diff. [\\%]'], rows,
          'The propeller with the NACA %s at %g\\,m/s and more panels along the chord: ADAPTS is given the zero-lift angle of the camber line in so many panels. VSPAERO with %d strips.' % (STAGE.BENT, CASES.BASE_SPEED, few), 'tab:val-rotor-camber', size='footnotesize')

    # the measured rotor
    rows = []
    for i, (who, label) in enumerate((('CT', 'Measured'),) + WHO):
        cells = []
        for m in s['measured']:
            CT = m['CT'] if who == 'CT' else CASES.rotor_form(m[who]['kT'], 0.0)[0] if m[who] else None
            cells += [num(CT, 5), NOT if who == 'CT' or CT is None else pct(CT / m['CT'] - 1.0, 0), NOT if who in ('CT', 'real') or CT is None else num(CASES.merit(m[who]['kT'], m[who]['kP']), 2)]
        rows.append([label] + cells)
    head = ['', *('\\multicolumn{3}{c}{Pitch %d\\degr}' % m['pitch'] for m in s['measured'])]
    head[-1] += ' \\\\\n & ' + ' & '.join(['$C_T$ & Diff. [\\%] & $M$'] * len(s['measured']))
    table('rotor_measured', '@{}l' + 'ccc' * len(s['measured']) + '@{}', head, rows,
          'The rotor that was measured in hover: thrust, its difference from the measurement, and the figure of merit $M$ without drag (it was not measured).', 'tab:val-rotor-measured', size='footnotesize')
    mid = [m for m in s['measured'] if m['pitch'] == 8.0][0]
    csv('rotor_lift_measured', ['x', 'cl'], [list(p) for p in zip(CASES.MEASURED_AT, mid['cl'])])
    for who, data in (('adapts', mid['adapts']), ('vsp', mid['vsp']), ('lattice', mid['lattice'])):
        if data:
            x, cl = _section_lift(data, blades['measured'])
            csv('rotor_lift_%s' % who, ['x', 'cl'], [[a, b] for a, b in zip(x.tolist(), cl.tolist()) if a > 0.25])
    lift = {}
    for who, data in (('vsp', mid['vsp']), ('lattice', mid['lattice'])):
        x, cl = _section_lift(data, blades['measured'])
        lift[who] = [float(np.interp(at, x, cl) / m - 1.0) for at, m in zip(CASES.MEASURED_AT, mid['cl'])]
    lift['adapts'] = [float(np.interp(at, mid['adapts']['x'], mid['adapts']['cl']) / m - 1.0) for at, m in zip(CASES.MEASURED_AT, mid['cl'])]

    # the lift rotor with every airfoil
    rows = [[r['airfoil'], num(r['adapts']['kT']), num(r['vsp'] and r['vsp']['kT']), pct(r['vsp'] and r['gap']['kT'], 1), num(CASES.merit(r['adapts']['kT'], r['adapts']['kP']), 2), num(r['vsp'] and CASES.merit(r['vsp']['kT'], r['vsp']['kP']), 2)] for r in STAGE.pick(s, 'rotor')]
    table('rotor_hover', '@{}lccccc@{}', ['NACA', '\\multicolumn{3}{c}{Thrust $k_T$}', '\\multicolumn{2}{c}{Figure of merit} \\\\\n & ADAPTS & VSPAERO & Diff. [\\%] & ADAPTS & VSPAERO'], rows,
          'The lift rotor in hover: ADAPTS and VSPAERO\'s steady mode, whose wake does not contract. Shown for completeness; VSPAERO is no reference here.', 'tab:val-rotor-hover', size='footnotesize')

    # the four models of ADAPTS
    ref = {(r['blade'], r['pitch'], r['V']): r['vsp']['kT'] for r in s['results'] if r['airfoil'] == PLAIN and r['vsp'] and r['blade'] == 'propeller'}
    ref.update({('measured', float(p), 0.0): CASES.MEASURED[p]['CT'] * np.pi ** 3 / 4.0 for p in CASES.MEASURED})
    rows = []
    for m, label in MODELS.items():
        cells = []
        for r in s['models']:
            a = ref.get((r['blade'], r['pitch'], r['V']))
            cells += [num(r[m][0]), num(r[m][1])] + ([pct(r[m][0] / a - 1.0, 0)] if a else [])
        rows.append([label] + cells)
    head = [''] + ['\\multicolumn{%d}{c}{%s}' % (3 if (r['blade'], r['pitch'], r['V']) in ref else 2, {'propeller': 'Propeller, %g\\,m/s' % r['V'], 'rotor': 'Lift rotor', 'measured': 'Measured rotor, 8\\degr'}[r['blade']]) for r in s['models']]
    head[-1] += ' \\\\\n & ' + ' & '.join('$k_T$ & $k_P$' + (' & Diff. [\\%]' if (r['blade'], r['pitch'], r['V']) in ref else '') for r in s['models'])
    table('rotor_models', '@{}l' + ''.join('ccc' if (r['blade'], r['pitch'], r['V']) in ref else 'cc' for r in s['models']) + '@{}', head, rows,
          'The four rotor models of ADAPTS, NACA 0012 without drag. Difference of the thrust from VSPAERO (propeller) and from the measurement (measured rotor).', 'tab:val-rotor-models', size='footnotesize')

    # judged values
    rows, last = [], None
    label = {'equations': 'Equations, %d stations' % s['settings']['fine'], 'stations': 'The same, %d (default)' % s['settings']['stations'], 'narrow': 'Narrow blade, lattice'}
    items = sorted(s['items'], key=lambda i: list(label).index(i['what']))
    for a, b in zip(items[::2], items[1::2]):
        if last not in (None, a['what']):
            rows.append('\\addlinespace')
        good = [abs(i['diff']) <= s['settings']['limit'] for i in (a, b)]
        cells = ['\\textbf{%s}' % pct(i['diff']) if not g else pct(i['diff']) for i, g in zip((a, b), good)]
        rows.append([label[a['what']] if a['what'] != last else '', NAMES[a['blade']] + (', NACA %s, chord 1/%d' % (a['airfoil'], round(1.0 / a['chord'])) if 'chord' in a else ''), '%g' % a['V'], '%g' % a['pitch'], num(a['adapts'], 5), cells[0], num(b['adapts'], 5), cells[1], 'Pass' if all(good) else '\\textbf{Above}'])
        last = a['what']
    table('rotor_judged', '@{}llccccccl@{}', ['Check', 'Blade', 'Speed', 'Pitch', '$k_T$', 'Diff. [\\%]', '$k_P$', 'Diff. [\\%]', 'Result'], rows,
          'Is the blade element method coded correctly? ADAPTS against its own equations solved in another way, and against the second lattice with very narrow blades. The limit of 1\\,\\% applies.', 'tab:val-rotor-judged', long=True, size='scriptsize')

    # every number
    rows, last = [], None
    for r in s['results']:
        if last not in (None, (r['blade'], r['airfoil'])):
            rows.append('\\addlinespace')
        new = last != (r['blade'], r['airfoil'])
        last, v, at = (r['blade'], r['airfoil']), r['vsp'], r.get('same_thrust')
        rows.append([NAMES[r['blade']] if new else '', r['airfoil'] if new else '', '%g' % r['V'], '%.2f' % r['pitch'], num(r['adapts']['kT'], 5), num(v and v['kT'], 5), pct(v and r['gap']['kT'], 1), num(r['adapts']['kP'], 5), num(v and v['kP'], 5), pct(v and r['gap']['kP'], 1),
                     pct(at and at['gap'], 1), '$%+.2f$' % at['turn'] if at else NOT])
    table('rotor_all', '@{}llcccccccccc@{}', ['', 'NACA', 'Speed', 'Pitch', '\\multicolumn{3}{c}{Thrust $k_T$}', '\\multicolumn{3}{c}{Power $k_P$}', '\\multicolumn{2}{c}{At VSPAERO\'s thrust} \\\\\n & & [m/s] & [\\degr] & ADAPTS & VSPAERO & Diff. & ADAPTS & VSPAERO & Diff. & power & pitch'], rows,
          'Stage~6, every case, differences in per cent. VSPAERO: steady mode, extended to infinitely many strips; for the hovering rotors its wake is not the right one.', 'tab:val-rotor-all', long=True, size='scriptsize', gap=2.2)

    # the numbers of the text
    good, by = [r for r in ok if r.get('same_thrust')], {w: [i['diff'] for i in s['items'] if i['what'] == w] for w in label}
    trial = {(t['blade'], t['V'], t['steps']): turn(t) for t in turning['trials']}
    climb = [r for r in s['turning'] if r['V'] == 1.0]
    steps = [trial['propeller', CASES.BASE_SPEED, n][0][-1] for n in (10, 20, 40)]
    checked = [r for r in s['lattice'] if r['blade'] == 'propeller']
    top = lambda v: '%.1f' % (100 * max(abs(x) for x in v))           # noqa: E731
    CT = {who: [CASES.rotor_form(m[who]['kT'], 0.0)[0] / m['CT'] - 1.0 for m in s['measured'] if m[who]] for who, _ in WHO}
    merit = {who: [CASES.merit(m[who]['kT'], m[who]['kP']) for m in s['measured'] if m[who]] for who in ('adapts', 'vsp', 'lattice')}
    wide = s['chord'][0]
    low, high = (lambda v: '%.0f' % (100 * min(v))), (lambda v: '%.0f' % (100 * max(v)))
    return dict(valRotorDate=s['date'], valRotorCases='%d' % len(s['results']), valRotorPropeller='%d' % len(STAGE.pick(s, 'propeller')),
                valRotorEquations='%.2f' % (100 * max(map(abs, by['equations']))), valRotorStations='%.1f' % (100 * max(map(abs, by['stations']))), valRotorStationsAbove='%d' % sum(abs(d) > s['settings']['limit'] for d in by['stations']), valRotorStationsCount='%d' % len(by['stations']),
                valRotorNarrow='%.1f' % (100 * max(map(abs, by['narrow']))), valRotorWideThrust='%.0f' % (100 * wide['diff'][0]),
                valRotorSecondThrust=top([r['diff'][0] for r in checked]), valRotorSecondPower=top([r['diff'][1] for r in checked]),
                valRotorFreeThrust=_ends([r['diff'][0] for r in s['free']]), valRotorFreePower=_ends([r['diff'][1] for r in s['free']]),
                **{'valRotorStep' + n: '%.4f' % v for n, v in zip('ABC', steps)}, valRotorSwing='%.0f' % (100 * trial['measured', 0.0, 16][1][-1] / trial['measured', 0.0, 16][0][-1]), valRotorSwingLift='%.0f' % (100 * trial['rotor', 0.0, 16][1][-1] / trial['rotor', 0.0, 16][0][-1]),
                valRotorClimbThrust=_ends([r['gap'][0] for r in climb], 0), valRotorClimbPower=_ends([r['same_thrust']['gap'] for r in climb], 0),
                valRotorMeasuredLow=low(CT['adapts']), valRotorMeasuredHigh=high(CT['adapts']), valRotorRealLow=low(CT['real']), valRotorRealHigh=high(CT['real']), valRotorVsp=_ends(CT['vsp'], 0), valRotorLatticeLow=low(CT['lattice']), valRotorLatticeHigh=high(CT['lattice']),
                valRotorMeritOurs='%.2f to %.2f' % (min(merit['adapts']), max(merit['adapts'])), valRotorMeritLattice='%.2f to %.2f' % (min(merit['lattice']), max(merit['lattice'])), valRotorMeritVsp='%.2f to %.2f' % (min(merit['vsp']), max(merit['vsp'])),
                valRotorLiftOurs=_ends(lift['adapts'], 0), valRotorLiftLattice=_ends(lift['lattice'], 0),
                valRotorAirfoilSpread='%.4f' % max(max(g) - min(g) for V in CASES.SPEEDS for g in [[r['adapts']['kT'] - r['vsp']['kT'] for r in ok if r['V'] == V]] if len(g) > 1),
                **{'valRotorAt%sThrust' % name: _ends([r['gap']['kT'] for r in ok if r['V'] == V], 0) for name, V in zip(('Five', 'Ten', 'Fifteen', 'Twenty', 'TwentyFive'), CASES.SPEEDS)},
                **{'valRotorAt%sSame' % name: _ends([r['same_thrust']['gap'] for r in good if r['V'] == V], 0) for name, V in zip(('Five', 'Ten', 'Fifteen', 'Twenty', 'TwentyFive'), CASES.SPEEDS)},
                valRotorModes='%.0f' % (100 * (steps[-1] / run(here, long)['kT'] - 1.0)), valRotorSecondHover=top([r['diff'][0] for r in s['lattice'] if r['blade'] == 'rotor']),
                valRotorCamberGap=_ends([r['diff'][0] for r in s['camber']], 2),
                valRotorRetries='%d' % sum(x['iterations'] > 20 for r in s['results'] for x in r['runs']))

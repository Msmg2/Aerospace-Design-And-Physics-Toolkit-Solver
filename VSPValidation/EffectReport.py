'''
The tables and plot data of Stage 5 (what the gaps do to the aircraft) in the Validation Report.

write(s)        from the stored results of the stage (EffectStage.py); returns the numbers the text
                quotes
grouped(s)      the changed levels, the flight phases of a mode put together

Overview in VSPValidation.py; how a table is written: VspTables.py.
'''
import numpy as np

import EffectStage as STAGE
import ModeCases as CASES
from AircraftRun import NAMES
from NacaSections import AIRFOILS
from VspTables import MEANING, NOT, SYMBOL, case_name, csv, num, pct, table

# the numbers of EffectStage.outcome: name, unit, digits, whether their difference is given in per cent
NUMBERS = {'SM': ('Static margin', '\\% MAC', 1, False), 'MM': ('Manoeuvre margin', '\\% MAC', 1, False),
           'sp_wn': ('Short period, $\\omega_n$', 'rad/s', 2, True), 'sp_zeta': ('Short period, $\\zeta$', '--', 3, True),
           'ph_wn': ('Phugoid, $\\omega_n$', 'rad/s', 3, True), 'ph_zeta': ('Phugoid, $\\zeta$', '--', 4, False),
           'dr_wn': ('Dutch roll, $\\omega_n$', 'rad/s', 2, True), 'dr_zeta': ('Dutch roll, $\\zeta$', '--', 3, True),
           'roll_tau': ('Roll, time constant $\\tau$', 's', 3, True), 'spiral': ('Spiral, root', '1/s', 4, False),
           'roll_rate': ('Roll rate, full ailerons', '\\degr/s', 0, True), 'sideslip': ('Sideslip held by the full rudder', '\\degr', 1, True),
           'elevator_g': ('Elevator for one $g$ more', '\\degr', 2, True)}
# short headings in two lines: the mode, and its number
SHORT = {'SM': ('Static', 'margin'), 'sp_wn': ('Short', 'p. $\\omega_n$'), 'sp_zeta': ('Short', 'p. $\\zeta$'), 'ph_wn': ('Phug.', '$\\omega_n$'), 'ph_zeta': ('Phug.', '$\\zeta$'), 'dr_wn': ('Dutch', 'r. $\\omega_n$'),
         'dr_zeta': ('Dutch', 'r. $\\zeta$'), 'roll_tau': ('Roll', '$\\tau$'), 'spiral': ('Spiral', 'root'), 'roll_rate': ('Roll', 'rate'), 'elevator_g': ('Elev.', 'per $g$')}
CASE_COLUMNS = ('sp_wn', 'sp_zeta', 'ph_wn', 'dr_wn', 'dr_zeta', 'roll_tau', 'roll_rate', 'elevator_g')
assert {k for k, v in NUMBERS.items() if v[3]} == set(STAGE.RELATIVE)
LEVEL = {None: NOT, 1: '1', 2: '2', 3: '3', 4: 'none'}     # (4: worse than Level 3)


def _head(first, keys):
    '''the heading of a table: the names of the first columns, and those of SHORT in two lines'''
    return first + [SHORT[k][0] for k in keys[:-1]] + ['%s \\\\\n %s& %s' % (SHORT[keys[-1]][0], '& ' * (len(first) - 1), ' & '.join(SHORT[k][1] for k in keys))]


def _value(v, k):
    return NOT if v is None else '$%.*f$' % (NUMBERS[k][2], v)


def _gap(r, k):
    '''ADAPTS against VSPAERO: relative, or the plain difference where a relative one says nothing; None without both'''
    if not r['vsp']:
        return None
    a, v = r['adapts']['numbers'][k], r['vsp']['numbers'][k]
    return None if a is None or v is None else a / v - 1.0 if NUMBERS[k][3] else a - v


def _show(r, k):
    d = _gap(r, k)
    return NOT if d is None else pct(d, 0) if NUMBERS[k][3] else '$%+.*f$' % (NUMBERS[k][2], d)


def _ends(values, relative=True, digits=0):
    '''"-9 to +4" of differences'''
    v = [(100.0 if relative else 1.0) * x for x in values if x is not None]
    if not v:
        return NOT
    a, b = ('$%+.*f$' % (digits, x) if float('%.*f' % (digits, x)) else '$0$' for x in (min(v), max(v)))
    return a if a == b else '%s to %s' % (a, b)


def _double(root):
    '''time to double [s] of a spiral root, negative: time to half'''
    return float(np.log(2.0) / root)


def _damping(result):
    '''zeta omega_n of the Dutch roll [rad/s]'''
    return result['numbers']['dr_zeta'] * result['numbers']['dr_wn']


def grouped(s):
    '''[(result, family, 'A, B, C', level in ADAPTS, in VSPAERO, sure, needed)] of the changed levels'''
    out = []
    for r in s['results']:
        for x in (r['changes'] if r['vsp'] else ()):
            if out and out[-1][0] is r and (out[-1][1], out[-1][3:6]) == (x['family'], (x['adapts'], x['vsp'], x['sure'])):
                out[-1] = out[-1][:2] + (out[-1][2] + ', ' + x['category'],) + out[-1][3:6] + ([q for q in x['needed'] if q in out[-1][6]],)
            else:
                out.append((r, x['family'], x['category'], x['adapts'], x['vsp'], x['sure'], x['needed']))
    return out


def write(s):
    '''Every table and plot file of the stage.'''
    find = lambda c, a=AIRFOILS[0]: STAGE.find(s, c, a)    # noqa: E731
    ok, order = [r for r in s['results'] if r['vsp']], list(CASES.CONDITIONS)
    category = CASES.FLIGHT['category']

    # the conditions
    rows = []
    for c in order:
        r, own = find(c), [r for r in ok if r['condition'] == c]
        rows.append([case_name(r['label']), '%g' % r['V'], '$%.2f$' % r['CL'], _ends([find(c, a)['alpha'] for a in AIRFOILS], False, 1), _ends([find(c, a)['elevator'] for a in AIRFOILS], False, 1), '%d of %d' % (len(own), len(AIRFOILS))])
    table('effect_conditions', '@{}lccccc@{}', ['Aircraft and flight', 'Speed [m/s]', '$C_L$', 'Angle of attack [\\degr]', 'Elevator [\\degr]', 'VSPAERO counts'], rows,
          'The conditions of Stage~5 in level flight at sea level, trimmed by ADAPTS. Angles: smallest and largest over the six airfoils.', 'tab:val-effect-conditions', size='footnotesize')

    # two aircraft in full
    for c, name in (('base', 'base aircraft at 20\\,m/s'), ('complete', 'complete lift + cruise template')):
        r, rows = find(c), []
        for k, (what, unit, _, _) in NUMBERS.items():
            seen = r['vsp']['range'][k] if r['vsp'] else None
            rows.append([what, unit, _value(r['adapts']['numbers'][k], k), _value(r['vsp']['numbers'][k], k), '%s to %s' % tuple(_value(v, k) for v in seen) if seen else NOT, _show(r, k) + (' \\%' if NUMBERS[k][3] and _gap(r, k) is not None else '')])
        table('effect_%s' % c, '@{}llcccc@{}', ['', 'Unit', 'ADAPTS', 'With VSPAERO\'s', 'Single runs of', 'Difference \\\\\n & & & derivatives & VSPAERO &'], rows,
              'The %s, NACA 0010: with ADAPTS\'s derivatives and with VSPAERO\'s. Single runs: what each run of VSPAERO on its own would give.' % name, 'tab:val-effect-%s' % c, size='footnotesize')

    # every condition: range over the airfoils
    rows = [[case_name(find(c)['label']), _ends([_gap(r, 'SM') for r in ok if r['condition'] == c], False, 1).replace(' to ', '\\,/\\,')]
            + [_ends([_gap(r, k) for r in ok if r['condition'] == c]).replace(' to ', '\\,/\\,') for k in CASE_COLUMNS] for c in order]
    table('effect_cases', '@{}l' + 'c' * (1 + len(CASE_COLUMNS)) + '@{}', _head(['Aircraft and flight'], ('SM',) + CASE_COLUMNS), rows,
          'ADAPTS\'s derivatives against VSPAERO\'s in every condition: smallest\\,/\\,largest difference over the airfoils, in per cent (static margin: in \\% of the MAC). A dash: the mode does not exist in this aircraft.', 'tab:val-effect-cases', size='footnotesize')

    # levels: ADAPTS / VSPAERO
    rows = []
    for c in order:
        for a in AIRFOILS:
            r = find(c, a)
            cells = []
            for f in STAGE.MODES:
                x, y = STAGE.level(r['adapts'], f, category), STAGE.level(r['vsp'], f, category) if r['vsp'] else None
                text = '%s / %s' % (LEVEL[x], LEVEL[y])
                cells.append('\\textbf{%s}' % text if r['vsp'] and x != y else text)
            rows.append([case_name(r['label']) if a == AIRFOILS[0] else '', a] + cells)
        rows.append('\\addlinespace')
    table('effect_levels', '@{}lc' + 'c' * len(STAGE.MODES) + '@{}', ['Aircraft and flight', 'NACA'] + [f[0].upper() + f[1:] for f in STAGE.MODES], rows[:-1],
          'Levels of flying qualities (Class~%s, Category~%s), ADAPTS / with VSPAERO\'s derivatives. Bold: they differ. None: worse than Level~3.' % (CASES.FLIGHT['fq_class'], category), 'tab:val-effect-levels', long=True, size='footnotesize')

    # what changes a level
    groups = grouped(s)
    rows, last = [], None
    for r, f, k, a, b, sure, needed in groups:
        here = (r['condition'], r['airfoil'])
        rows.append([case_name(r['label']) if last is None or here[0] != last[0] else '', r['airfoil'] if here != last else '', f[0].upper() + f[1:], k, LEVEL[a], LEVEL[b], 'Yes' if sure else 'No', ', '.join(SYMBOL[q] for q in needed) or 'several together'])
        last = here
    table('effect_changes', '@{}>{\\raggedright\\arraybackslash}p{0.19\\linewidth}cllccc>{\\raggedright\\arraybackslash}p{0.24\\linewidth}@{}', ['Aircraft and flight', 'NACA', 'Mode', 'Category', 'ADAPTS', 'VSPAERO', 'Sure', 'Decisive derivatives'], rows,
          'Every level that differs. Sure: no single run of VSPAERO gives ADAPTS\'s level. Decisive: with ADAPTS\'s value of this one derivative, ADAPTS\'s level comes back.', 'tab:val-effect-changes', long=True, size='footnotesize')

    # what a correction would do
    left = {k: [sum(r['left'][k][i] for r in ok) for i in (0, 1)] for k in ok[0]['left']}
    names = sorted(left, key=lambda k: (k.count('+') + bool(k), sum(left[k]), left[k][0]))
    single = [k for k in names if k and '+' not in k]
    best = {n: [k for k in names if k.count('+') + bool(k) == n][0] for n in (2, 3, 4)}
    chosen = [''] + sorted(single) + [best[n] for n in best] + ['+'.join(STAGE.ITEMS)]
    rows = []
    for k in chosen:
        if k in (best[2], sorted(single)[0]):
            rows.append('\\addlinespace')
        what = 'None (ADAPTS as it is)' if not k else 'All five' if k == chosen[-1] else k.replace('+', ', ')
        rows.append([what, ', '.join(SYMBOL[q] for i in STAGE.ITEMS for q in STAGE.ITEMS[i] if i in k.split('+')) if k != chosen[-1] else 'all of these', '%d' % left[k][0], '%d' % left[k][1], '%d' % sum(left[k])])
    table('effect_left', '@{}l>{\\raggedright\\arraybackslash}p{0.36\\linewidth}ccc@{}', ['Items corrected', 'Derivatives taken from VSPAERO', 'Too good', 'Too poor', 'Levels that differ'], rows,
          'Levels of ADAPTS that would still differ from VSPAERO\'s if open items of the bug tracker were corrected. Of two, three and four items, the best choice is shown.', 'tab:val-effect-left', size='footnotesize')

    # each derivative alone
    for key, r in (('base %s' % AIRFOILS[0], find('base')), ('complete %s' % AIRFOILS[0], find('complete'))):
        if key not in s['causes']:
            continue
        columns = [k for k in ('SM', 'sp_wn', 'sp_zeta', 'ph_wn', 'ph_zeta', 'dr_wn', 'dr_zeta', 'roll_tau', 'spiral') if r['adapts']['numbers'][k] is not None]
        rows = []
        for q in NAMES + ('all',):
            n = r['vsp']['numbers'] if q == 'all' else s['causes'][key][q]
            cells = []
            for k in columns:
                a, v = r['adapts']['numbers'][k], n[k]
                d = None if v is None else v / a - 1.0 if NUMBERS[k][3] else v - a
                small = d is not None and abs(d) < (0.005 if NUMBERS[k][3] else 0.5 * 10.0 ** -NUMBERS[k][2])
                cells.append(NOT if d is None else '' if small else pct(d, 0) if NUMBERS[k][3] else '$%+.*f$' % (NUMBERS[k][2], d))
            if q == 'all':
                rows.append('\\midrule')
            rows.append((['All together', ''] if q == 'all' else [SYMBOL[q], MEANING[q]]) + cells)
        name = key.split()[0]
        table('effect_causes_%s' % name, '@{}ll' + 'c' * len(columns) + '@{}', _head(['', 'Meaning'], columns), rows,
              'What changes when one derivative of ADAPTS is replaced by VSPAERO\'s (%s, NACA 0010). In per cent; but static margin in \\%% of the MAC, spiral root in 1/s and $\\zeta$ of the phugoid as they are. Empty: no change.'
              % ('base aircraft' if name == 'base' else 'complete template'), 'tab:val-effect-causes-%s' % name, size='footnotesize')

    # the dihedral effect
    study = {(d['wing'], d['airfoil'], d['above']): d for d in s['dihedral']}
    rows = [[case_name(d['label']), d['airfoil'], num(d['CL'], 2), num(d['Cl_beta']), num(d['spread'], 4), '$%+.2f$' % d['slope'] if d['slope'] else '$0$'] for d in s['dihedral']]
    table('effect_dihedral', '@{}lccccc@{}', ['Wing', 'NACA', '$C_L$', '$C_{l\\beta}$', 'Scatter', 'Sideways slope of the camber surface [\\degr]'], rows,
          'VSPAERO\'s dihedral effect $C_{l\\beta}$ of a wing alone, with and without lift, camber and taper. In ADAPTS it is zero for every flat wing.', 'tab:val-effect-dihedral', size='footnotesize')

    def rolls(wing, airfoil, above=0.0):
        return study[wing, airfoil, above]['Cl_beta']
    bent = {w: rolls(w, '4212') for w in ('taper', 'rectangular')}

    # every number
    rows = []
    for c in order:
        for a in AIRFOILS:
            r = find(c, a)
            for who, tag in (('adapts', 'A'), ('vsp', 'V')):
                rows.append([case_name(r['label']) if a == AIRFOILS[0] and who == 'adapts' else '', a if who == 'adapts' else '', tag] + [_value(r[who]['numbers'][k], k) if r[who] else NOT for k in NUMBERS])
        rows.append('\\addlinespace')
    head = ['Aircraft', 'NACA', '', 'SM', 'MM', '\\multicolumn{2}{c}{Short period}', '\\multicolumn{2}{c}{Phugoid}', '\\multicolumn{2}{c}{Dutch roll}', 'Roll', 'Spiral', 'Roll rate', 'Sideslip',
            'Elev./$g$ \\\\\n & & & \\% & \\% & $\\omega_n$ & $\\zeta$ & $\\omega_n$ & $\\zeta$ & $\\omega_n$ & $\\zeta$ & $\\tau$ & root & \\degr/s & \\degr & \\degr']
    table('effect_all', '@{}>{\\raggedright\\arraybackslash}p{0.11\\linewidth}cc' + 'c' * len(NUMBERS) + '@{}', head, rows[:-1],
          'Stage 5, every condition. A: ADAPTS\'s derivatives, V: VSPAERO\'s. Frequencies in rad/s, $\\tau$ in s, the spiral root in 1/s.', 'tab:val-effect-all', long=True, size='tiny', gap=1.9)

    # plots: the Dutch roll among the limits, and the short period
    for f, x in (('Dutch roll', 'dr'), ('short period', 'sp')):
        csv('effect_%s' % x, ['wn', 'zeta', 'wnv', 'zetav'], [[r[who]['numbers'][x + k] for who in ('adapts', 'vsp') for k in ('_wn', '_zeta')] for r in ok
                                                             if all(r[who]['numbers'][x + '_wn'] is not None for who in ('adapts', 'vsp'))])

    changed, n = STAGE.level_changes(s)
    items = {w: [i['diff'] for i in s['items'] if i['what'] == w] for w in ('ADAPTS', 'VSPAERO')}
    by = {f: [g for g in groups if g[1] == f] for f in STAGE.MODES}
    base, flight = find('base'), {}

    def span(k, some=ok):
        v = [100 * d for d in (_gap(r, k) for r in some) if d is not None]
        return min(v), max(v)
    for name, k in (('Tau', 'roll_tau'), ('Dutch', 'dr_wn'), ('Short', 'sp_wn'), ('ShortDamping', 'sp_zeta'), ('DutchDamping', 'dr_zeta'), ('Phugoid', 'ph_wn'), ('Rate', 'roll_rate'), ('PerG', 'elevator_g')):
        lo, hi = span(k)
        flight.update({'valEffect%sLow' % name: '$%+.0f$' % lo, 'valEffect%sHigh' % name: '$%+.0f$' % hi})
    margin = [abs(_gap(r, 'SM')) for r in ok]
    worse = [(r, x) for r, x in changed if x['vsp'] > x['adapts']]
    pick = {**{'Now': '', 'All': chosen[-1], 'Two': best[2]}, **{'Item' + 'ABCDE'[i]: k for i, k in enumerate(STAGE.ITEMS)}}
    return dict(flight, **{'valEffectLeft%s' % n: '%d' % sum(left[k]) for n, k in pick.items()}, **{'valEffectGood%s' % n: '%d' % left[k][0] for n, k in pick.items()},
                valEffectBestTwo=best[2].replace('+', ' and '), valEffectDate=s['date'], valEffectConditions='%d' % len(order), valEffectCases='%d' % len(s['results']), valEffectAccepted='%d' % len(ok), valEffectOut='%d' % (len(s['results']) - len(ok)),
                valEffectRuns='%d' % sum(len(r['runs']) for r in s['results']), valEffectMass='%.1f' % s['settings']['mass'], valEffectLevels='%d' % n, valEffectChanged='%d' % len(changed),
                valEffectSure='%d' % sum(x['sure'] for _, x in changed), valEffectWorse='%d' % len(worse), valEffectBetter='%d' % (len(changed) - len(worse)), valEffectMargin='%.1f' % max(margin),
                valEffectOwn='%.3f' % (100 * max(items['ADAPTS'])), valEffectTheirs='%.3f' % (100 * max(items['VSPAERO'])), valEffectOwnCount='%d' % len(items['ADAPTS']), valEffectTheirsCount='%d' % len(items['VSPAERO']),
                valEffectTwoWays='%d' % len(s['items']),
                **{'valEffect%s' % w: '%d' % sum(len(g[2].split(', ')) for g in by[f]) for w, f in (('ChangedShort', 'short period'), ('ChangedPhugoid', 'phugoid'), ('ChangedDutch', 'Dutch roll'), ('ChangedRoll', 'roll'), ('ChangedSpiral', 'spiral'))},
                valEffectBaseTau=_show(base, 'roll_tau'), valEffectBaseDutch=_show(base, 'dr_wn'), valEffectBaseShort=_show(base, 'sp_wn'), valEffectBaseSM=num(abs(_gap(base, 'SM')), 1),
                valEffectSpiralOurs='%.0f' % _double(base['adapts']['numbers']['spiral']), valEffectSpiralTheirs='%.0f' % _double(base['vsp']['numbers']['spiral']),
                valEffectPhugoidOurs=num(base['adapts']['numbers']['ph_zeta'], 4), valEffectPhugoidTheirs=num(base['vsp']['numbers']['ph_zeta'], 4),
                valEffectSMComplete='%.1f' % -find('complete')['adapts']['numbers']['SM'], valEffectSMTheirs='%.1f' % -find('complete')['vsp']['numbers']['SM'],
                valEffectCamber='%.3f' % bent['taper'], valEffectCamberFlat='%.3f' % bent['rectangular'], valEffectCamberTaper='%.3f' % (bent['taper'] - bent['rectangular']),
                valEffectCamberSlope='%.1f' % -study['taper', '4212', 0.0]['slope'], valEffectCamberExpected='%.3f' % (study['taper', '4212', 0.0]['slope'] * rolls('dihedral', AIRFOILS[0]) / 4.0),
                valEffectLiftTaper='%.3f' % -(rolls('taper', AIRFOILS[0], 4.0) / study['taper', AIRFOILS[0], 4.0]['CL']), valEffectLiftFlat='%.3f' % -(rolls('rectangular', AIRFOILS[0], 4.0) / study['rectangular', AIRFOILS[0], 4.0]['CL']),
                valEffectSigmaOurs='%.2f' % _damping(base['adapts']), valEffectSigmaTheirs='%.2f' % _damping(base['vsp']),
                valEffectSpiralPoor='%d' % sum(x['family'] == 'spiral' and x['adapts'] > x['vsp'] for _, x in changed), valEffectSpiralGood='%d' % sum(x['family'] == 'spiral' and x['adapts'] < x['vsp'] for _, x in changed),
                valEffectShortWorst='%.0f' % -span('sp_wn')[0], valEffectDutchFast='%.0f' % span('dr_wn')[1],
                **{'valEffectDutchSwept%s' % n: '%.0f' % v for n, v in zip(('Low', 'High'), span('dr_zeta', [r for r in ok if r['condition'] == 'swept']))})

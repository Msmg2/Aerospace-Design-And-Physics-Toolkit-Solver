'''
Who is right, VSPAERO or ADAPTS's formulas: the tables of the second lattice (StabilityLattice.py) in the
Validation Report.

derivative_gaps(s3, lattice)    {derivative: [(ADAPTS, VSPAERO: relative differences from the lattice)]} of
                                every aircraft of Stage 3, without values that are nearly zero
mode_gaps(s5, lattice)          the same for the numbers of Stage 5: [(ADAPTS from VSPAERO, ADAPTS and VSPAERO from
                                the lattice)]
level_votes(s5, lattice)        whose level the lattice gives where ADAPTS and VSPAERO differ
write(s3, s5, lattice)          the tables; returns the numbers the text quotes

Overview in VSPValidation.py; how a table is written: VspTables.py.
'''
import numpy as np

from AircraftRun import NAMES
from StabilityReport import FULL, KIND, SMALL
from StabilityStage import find
from VspTables import MEANING, NOT, SYMBOL, num, pct, table

MODES = (('roll_tau', 'Roll time constant'), ('dr_wn', 'Dutch roll frequency'), ('dr_zeta', 'Dutch roll damping ratio'), ('spiral', 'Spiral root'), ('sp_wn', 'Short period frequency'),
         ('sp_zeta', 'Short period damping ratio'), ('ph_wn', 'Phugoid frequency'))


def _pairs(s3, lattice):
    '''[(result of Stage 3, derivatives of the lattice)] where VSPAERO counts'''
    by = {(r['case'], r['airfoil']): r['values'] for r in lattice['results']}
    return [(r, by[r['case'], r['airfoil']]) for r in s3['results'] if r['vsp']]


def derivative_gaps(s3, lattice):
    out = {q: [] for q in NAMES}
    for r, d in _pairs(s3, lattice):
        for q in NAMES:
            top = max(abs(d[k]) for k in KIND[q])
            if abs(d[q]) > SMALL * top and top > 1e-2:
                out[q].append((r['adapts'][q] / d[q] - 1.0, r['vsp'][q] / d[q] - 1.0))
    return out


def mode_gaps(s5, lattice):
    by, out = {(m['condition'], m['airfoil']): m['numbers'] for m in lattice['modes']}, {k: [] for k, _ in MODES}
    for r in s5['results']:
        if r['vsp']:
            for k in out:
                a, v, d = r['adapts']['numbers'][k], r['vsp']['numbers'][k], by[r['condition'], r['airfoil']][k]
                if None not in (a, v, d):
                    out[k].append((a / v - 1.0, a / d - 1.0, v / d - 1.0))
    return out


def level_votes(s5, lattice):
    '''dict(differ, vsp, adapts: with how many of the levels that differ the lattice agrees; by mode: {family: [vsp, adapts, neither]})'''
    by, modes = {(m['condition'], m['airfoil']): {(f, c): v for f, c, v in m['levels']} for m in lattice['modes']}, {}
    for r in s5['results']:
        for x in r.get('changes') or []:
            here = by[r['condition'], r['airfoil']][x['family'], x['category']]
            modes.setdefault(x['family'], [0, 0, 0])[0 if here == x['vsp'] else 1 if here == x['adapts'] else 2] += 1
    total = np.sum(list(modes.values()), axis=0)
    return dict(differ=int(total.sum()), vsp=int(total[0]), adapts=int(total[1]), modes=modes)


WING_METHODS = {'lifting_line': 'Lifting line (default)', 'semi_empirical': 'Semi-empirical', 'vlm': 'Vortex lattice'}


def _size(values):
    return 100.0 * float(np.median(np.abs(values)))


def write(s3, s5, lattice):
    base = find(s3, FULL)
    d = [r['values'] for r in lattice['results'] if (r['case'], r['airfoil']) == (FULL, base['airfoil'])][0]
    gaps, rows = derivative_gaps(s3, lattice), []
    for q in NAMES:
        a, v = zip(*gaps[q])
        rows.append([SYMBOL[q], MEANING[q], num(base['adapts'][q]), num(base['vsp'][q]), num(d[q]), pct(base['adapts'][q] / d[q] - 1.0, 0), pct(base['vsp'][q] / d[q] - 1.0, 1), '%.0f' % _size(a), '%.1f' % _size(v)])
    table('lattice_base', '@{}llccccccc@{}',
          ['', 'Meaning', 'ADAPTS', 'VSPAERO', 'Lattice', '\\multicolumn{2}{c}{From the lattice [\\%]}', '\\multicolumn{2}{c}{Every aircraft [\\%]} \\\\\n & & & & & ADAPTS & VSPAERO & ADAPTS & VSPAERO'], rows,
          'Three ways to the derivatives: the formulas of ADAPTS, VSPAERO, and a lattice made of ADAPTS\'s own vortices. Left: wing, tail and fin, NACA 0010, 2\\degr. Right: the typical size of the difference from the lattice over every aircraft and airfoil (half are smaller).',
          'tab:val-lattice-base', size='footnotesize')

    rows, modes = [], mode_gaps(s5, lattice)
    for k, name in MODES:
        x = 100.0 * np.abs(np.array(modes[k]))
        rows.append([name, '%d' % len(x)] + ['%.1f' % m for m in x.mean(axis=0)])
    table('lattice_modes', '@{}lcccc@{}', ['', 'Aircraft', 'ADAPTS from VSPAERO', 'ADAPTS from the lattice', 'VSPAERO from the lattice'], rows,
          'Modes of Stage 5 with the three sets of derivatives: mean size of the difference in per cent, over every condition and airfoil.', 'tab:val-lattice-modes', size='footnotesize')

    votes = level_votes(s5, lattice)
    rows = [[f, '%d' % sum(n)] + ['%d' % i if i else NOT for i in n] for f, n in sorted(votes['modes'].items(), key=lambda t: -sum(t[1]))]
    table('lattice_levels', '@{}lcccc@{}', ['Mode', 'Levels that differ', 'Lattice gives VSPAERO\'s', 'ADAPTS\'s', 'another'], rows,
          'Flying-quality levels that differ between ADAPTS and VSPAERO, and which of the two the lattice gives.', 'tab:val-lattice-levels', size='footnotesize')

    table('lattice_methods', '@{}lcccc@{}', ['Wing method', 'Slope of the tail', 'Slope of the fin', '$C_{n\\beta}$', 'Static margin [\\% MAC]'],
          [[WING_METHODS[m['method']], num(m['tail'], 2), num(m['fin'], 2), num(m['Cn_beta']), num(100 * m['SM'], 1)] for m in lattice['methods']],
          'The lift + cruise template in ADAPTS with each of its wing methods: lift slopes per radian, weathercock stability and static margin.', 'tab:val-lattice-methods', size='footnotesize')

    def at(name, foil, q):
        return [(r['vsp'] or {}).get(q) for r in s3['results'] if (r['case'], r['airfoil']) == (name, foil)][0], [r['values'][q] for r in lattice['results'] if (r['case'], r['airfoil']) == (name, foil)][0]
    (v0, d0), (v4, d4) = at('wing', '0010', 'Cl_beta'), at('wing', '4212', 'Cl_beta')
    x = {k: 100.0 * np.abs(np.array(v)).mean(axis=0) for k, v in modes.items()}
    line, vlm = lattice['methods'][0], lattice['methods'][-1]
    study = {(w['wing'], w['airfoil'], w['above']): w['Cl_beta'] for w in lattice['dihedral']}
    return dict(valLatDate=lattice['date'], valLatCases='%d' % len(_pairs(s3, lattice)), valLatRoll='%.1f' % _size([v for _, v in gaps['Cl_p']]), valLatRollOurs='%.0f' % _size([a for a, _ in gaps['Cl_p']]),
                valLatWorst='%.0f' % max(_size([v for _, v in g]) for g in gaps.values()), valLatFin='%.1f' % abs(100 * (at('fin', '0010', 'Cn_beta')[0] / at('fin', '0010', 'Cn_beta')[1] - 1.0)),
                valLatDihedral='%.1f' % abs(100 * (base['vsp']['Cl_beta'] / d['Cl_beta'] - 1.0)), valLatCamberV='$%+.4f$' % (v4 - v0), valLatCamberL='$%+.4f$' % (d4 - d0),
                valLatDiffer='%d' % votes['differ'], valLatForVsp='%d' % votes['vsp'], valLatForUs='%d' % votes['adapts'],
                valLatRollTime='%.0f' % x['roll_tau'][0], valLatRollTimeV='%.0f' % x['roll_tau'][2], valLatDutch='%.0f' % x['dr_wn'][0], valLatDutchL='%.0f' % x['dr_wn'][1], valLatDutchV='%.0f' % x['dr_wn'][2],
                valLatMethodFin='%.0f' % (100 * (line['Cn_beta'] / vlm['Cn_beta'] - 1.0)), valLatMethodMargin='%.1f' % (100 * (line['SM'] - vlm['SM'])),
                valLatBentTaper='$%+.4f$' % study['taper', '4212', 0.0], valLatBentFlat='$%+.4f$' % study['rectangular', '4212', 0.0],
                valLatDutchFor='%d' % votes['modes']['Dutch roll'][0], valLatDutchAgainst='%d' % votes['modes']['Dutch roll'][1])

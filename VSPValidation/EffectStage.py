'''
Stage 5: what the gaps between ADAPTS and VSPAERO do to the aircraft: static margin, modes,
flying-quality levels and control, with each airfoil.

run_stage(folder, names, say)   every condition of ModeCases.ALL; returns the results
ours(case)                      an aircraft in ADAPTS: model, trim and derivatives, and the derivatives
                                without friction and elevator that are compared with VSPAERO
swapped(static, gap, only)      the same trim with VSPAERO's derivatives (or only some of them)
outcome(model, static)          the numbers and levels an aircraft is described by
scatter(o, gap, vsp, runs)      the same from each single run of VSPAERO: how sure its answer is
second_routes(...)              the judged values: ADAPTS's modes by another way (ModeCheck.py)
causes(o, gap)                  each of VSPAERO's derivatives alone: what it changes
changes(o, gap, first, ...)     every level that is different with VSPAERO's derivatives, and which of
                                them are the reason
left_over(o, gap, theirs)       how many of these levels are left when some open items of the tracker
                                are corrected
level_changes(stage)            the changes of all conditions, and how many levels were compared
pairs(stage)                    the differences of all numbers of the aircraft
verdict(item), show(stage)      whether a judged value passes; prints the results

VSPAERO gives derivatives, no modes. So its derivatives go through ADAPTS's own mode calculation, next
to ADAPTS's. Both have the same trim, mass, inertia and friction. VSPAERO is run at angles
around that of the trim (AngleSweep.py), without the elevator angle. What it does not give stays as in ADAPTS: the derivatives with speed, the
drag with the angle of attack, and the terms from the lag of the downwash. The gap
VSPAERO less ADAPTS is found for the wing, tail and fin alone, and added to the aircraft; so it can
also be added to the complete template with its fuselage and propellers.

Control derivatives: the ratio VSPAERO over ADAPTS of Stage 4 (its second lattice where VSPAERO
gave nothing); so the results of Stage 4 are needed.

Overview in VSPValidation.py.
'''
import contextlib
import copy
import datetime
import io
import itertools
import json
import os

import numpy as np

import AdaptsAircraft as ADA
import AngleSweep
import AircraftRun as RUN
import AircraftStability as STB
import DihedralStudy
import Main
import ModeCases as CASES
import ModeCheck
import VspRun
import VspSettings as SET
from AircraftCases import AIRCRAFT, CHORDWISE, REF, has_wing, with_airfoil
from DynamicAnalysis.FlyingQualities import rate
from DynamicAnalysis.StateSpace import dimensional, lateral_matrices, stability_inertia
from NacaSections import AIRFOILS, properties

DEG = np.pi / 180.0
CONTROL = ('CL_de', 'Cm_de', 'Cl_da', 'Cn_da', 'CY_dr', 'Cl_dr', 'Cn_dr')
WHERE = {'CL_de': ('e35', 'CL'), 'Cm_de': ('e35', 'Cm'), 'Cl_da': ('a25', 'Cl'), 'Cn_da': ('a25', 'Cn'), 'CY_dr': ('r35', 'CY'), 'Cl_dr': ('r35', 'Cl'), 'Cn_dr': ('r35', 'Cn')}
FAMILY = {'short period': 'short period', 'pitch subsidence': 'short period', 'pitch divergence': 'short period', 'phugoid': 'phugoid', 'speed subsidence': 'phugoid',
          'speed divergence': 'phugoid', 'Dutch roll': 'Dutch roll', 'roll': 'roll', 'spiral': 'spiral', 'roll-spiral oscillation': 'spiral'}
RELATIVE = ('sp_wn', 'sp_zeta', 'ph_wn', 'dr_wn', 'dr_zeta', 'roll_tau', 'roll_rate', 'sideslip', 'elevator_g')      # the numbers whose difference is given in per cent
# the open items of Docs/Bug_Tracker.md and the derivatives each of them is about
ITEMS = {'STAB-1': ('CY_beta', 'Cn_beta', 'CY_r', 'Cn_r'), 'STAB-2': ('CL_q', 'Cm_q'), 'STAB-3': ('Cl_p',), 'STAB-4': ('Cl_beta',), 'STAB-5': ('CY_p', 'Cn_p')}
MODES = ('short period', 'phugoid', 'Dutch roll', 'roll', 'spiral')


def _template(case, V):
    '''the lift + cruise template, complete, with the airfoil of the case on its wing: (model, static)'''
    ac = Main.upgrade(Main.template('lift_cruise'))
    q = properties(case['airfoil'])
    w = ac['surfaces']['wing']
    w['airfoil_name'] = None
    w['airfoil'] = dict(w['airfoil'], a0=2.0 * np.pi, alpha_L0=q['alpha_L0'], Cm0=q['Cm0'], tc=q['tc'])
    with contextlib.redirect_stdout(io.StringIO()):
        r = Main.run_stability(ac, dict(Main.FLIGHT, V=V, h=CASES.FLIGHT['h']))
    return r['model'], r['static']


def ours(c):
    '''dict(case, model, static, plain): static at the trim of a condition; plain: the 13 derivatives as VSPAERO has them (with its few panels)'''
    mass, _ = CASES.body()
    case = dict(with_airfoil(CASES.aircraft(c), c['airfoil']), name=c['name'], case=c['condition'], label=c['label'], cg=list(c['cg']))
    if c['condition'] == 'complete':
        model, static = _template(case, c['V'])
        case['cg'] = [float(v) for v in static['cg']]
    else:
        model = ADA.model(dict(case, alpha=0.0), CASES.controls(case['surfaces']), friction=True, speed=c['V'], panels=None)
        for p in model['panels']:
            if p['group'] == 'vtail':                      # (the rudder without the loss of dynamic pressure at the fin, as in Stage 4)
                p['control'] = dict(p['control'], tau=p['control']['tau'] / p['eta'])
        static = STB.static_analysis(model, case['cg'], mass * STB.G, c['V'], curves=False)
    case['alpha'] = float(static['trim']['alpha'] / DEG)
    return dict(case=case, model=model, static=static, plain=ADA.derivatives(case))


def swapped(static, gap, only=None):
    '''static with the gaps {name: VSPAERO less ADAPTS} added to its derivatives; only: these names'''
    out = dict(static, derivatives=copy.deepcopy(static['derivatives']))
    d = out['derivatives']
    for q, v in gap.items():
        if only is not None and q not in only:
            continue
        d[q]['total'] += v
        if q in ('CL_alpha', 'CL_q', 'CL_de'):             # (the force along z, which the equations of motion use)
            d['CZ' + q[2:]]['total'] -= v
    # neutral point and manoeuvre point as in StaticAnalysis.Static
    slope = static['dCma_dh'] + (d['CL_alpha']['total'] - static['derivatives']['CL_alpha']['total'])
    h_n = static['h_cg'] - d['Cm_alpha']['total'] / slope
    h_m = h_n - d['Cm_q']['total'] / (2.0 * static['mu'] - d['CL_q']['total'])
    out.update(SM=float(h_n - static['h_cg']), MM=float(h_m - static['h_cg']), dCma_dh=float(slope))
    return out


def outcome(model, static):
    '''
    dict(modes: [dict(name, family, re, im, levels)], numbers): numbers in SI units and degrees, None
    where a mode is split into two real roots.
    '''
    mass, I = CASES.body()
    dyn = STB.dynamic_analysis(model, static, mass, I, CASES.FLIGHT['fq_class'], CASES.FLIGHT['category'], responses=False)
    found = dyn['long']['modes'] + dyn['lat']['modes']
    modes = [dict(name=m['name'], family=FAMILY.get(m['name'].rstrip(' 2')), re=float(m['lam'].real), im=float(m['lam'].imag), omega_n=m['omega_n'], zeta=m['zeta'],
                  levels={k: rate(m, CASES.FLIGHT['fq_class'], k)['level'] for k in CASES.FLIGHT['categories']}) for m in found]
    by = {m['name']: m for m in modes}
    d, V = {k: v['total'] for k, v in static['derivatives'].items()}, static['V']
    n = dict(SM=100.0 * static['SM'], MM=100.0 * static['MM'])
    for key, name in (('sp', 'short period'), ('ph', 'phugoid'), ('dr', 'Dutch roll')):
        m = by.get(name)
        n[key + '_wn'], n[key + '_zeta'] = (m['omega_n'], m['zeta']) if m else (None, None)
    n['roll_tau'] = -1.0 / by['roll']['re'] if 'roll' in by and by['roll']['re'] < 0 else None
    n['spiral'] = by['spiral']['re'] if 'spiral' in by else None
    # control: steady roll with full ailerons, sideslip held by the full rudder, elevator per g in a pull-up
    ref = model['ref']
    full = {k: CASES.CONTROLS[k]['d_max'] for k in CASES.CONTROLS}
    n['roll_rate'] = -d['Cl_da'] / d['Cl_p'] * full['wing'] * 2.0 * V / ref['b']
    n['sideslip'] = -d['Cn_dr'] / d['Cn_beta'] * full['fin'] if d['Cn_beta'] > 0 else None
    CW, rate_q = static['W'] / (0.5 * ref['rho'] * V * V * ref['S']), STB.G * ref['c'] / (2.0 * V * V)
    A = np.array([[d['CL_alpha'], d['CL_de']], [d['Cm_alpha'], d['Cm_de']]])
    n['elevator_g'] = float(np.linalg.solve(A, [CW - d['CL_q'] * rate_q, -d['Cm_q'] * rate_q])[1] / DEG)
    return dict(modes=modes, numbers={k: None if v is None else float(v) for k, v in n.items()})


def _roots(result):
    return [z for m in result['modes'] for z in ([complex(m['re'], m['im'])] + ([complex(m['re'], -m['im'])] if m['im'] else []))]


def _control_gaps(controls, c, static):
    '''{control derivative: VSPAERO less ADAPTS} from the ratios of Stage 4'''
    name = {'base': 'full_base', 'swept': 'full_swept', 'template': 'full_template'}[c['aircraft']]
    r = [r for r in controls['results'] if r['case'] == name and r['airfoil'] == c['airfoil']][0]
    out = {}
    for q in CONTROL:
        k, coefficient = WHERE[q]
        x = [x for x in r['controls'] if x['name'] == k][0]
        out[q] = static['derivatives'][q]['total'] * ((x['vsp'] or x['lattice'])[coefficient] / x['adapts'][coefficient] - 1.0)
    return out


def second_routes(o, first, folder, c, runs):
    '''The judged values of one condition: the roots of ADAPTS, and those of VSPAERO's lateral derivatives, each by a second route.'''
    mass, I = CASES.body()
    out = []

    def put(what, pairs):
        z, n, diff = max(pairs, key=lambda t: t[2])
        out.append(dict(what=what, case=c['condition'], airfoil=c['airfoil'], label=c['label'], adapts=[z.real, z.imag], second=[n.real, n.imag], diff=diff))
    put('ADAPTS', ModeCheck.compare(_roots(first), ModeCheck.flight_roots(o['model'], o['static'], mass, I)[0]))
    good = AngleSweep.good(runs)
    if good:                                               # the clean run nearest to the trim, at its own angle
        n = min(good, key=lambda r: abs(r['step']))
        f, case = AngleSweep.folder_of(folder, o['case'], CHORDWISE, n['step'], n['span']), dict(o['case'], alpha=o['case']['alpha'] + n['step'])
        rho, V = o['model']['ref']['rho'], c['V']
        s = stability_inertia(I['Ixx'], I['Iyy'], I['Izz'], I['Ixz'], case['alpha'] * DEG)
        d = dimensional({q: n[q] for q in RUN.NAMES}, 0.5 * rho * V * V, REF['S'], REF['c'], REF['b'], mass, V, s)
        A, _ = lateral_matrices(d, V, STB.G, s)
        put('VSPAERO', ModeCheck.compare(np.linalg.eigvals(A), ModeCheck.body_roots(f, case, V, rho, REF['S'], REF['b'], mass, I)))
    return out


def causes(o, gap):
    '''{derivative: numbers} with only this derivative taken from VSPAERO'''
    return {q: outcome(o['model'], swapped(o['static'], gap, (q,)))['numbers'] for q in gap}


def levels(result):
    '''{(family, category): level}'''
    return {(f, k): level(result, f, k) for f in MODES for k in CASES.FLIGHT['categories']}


def scatter(o, gap, vsp, runs):
    '''
    What each single clean run of VSPAERO would give: (numbers: {name: [smallest, largest]},
    levels: {(family, category): the levels found}).
    '''
    each = [outcome(o['model'], swapped(o['static'], dict(gap, **{q: one[q] - o['plain'][q] for q in RUN.NAMES}))) for one in AngleSweep.one_by_one(runs, vsp)]
    numbers = {}
    for k in each[0]['numbers']:
        v = [e['numbers'][k] for e in each if e['numbers'][k] is not None]
        numbers[k] = [min(v), max(v)] if v else None
    found = [levels(e) for e in each]
    return numbers, {k: sorted({f[k] for f in found if f[k] is not None}) for k in found[0]}


def changes(o, gap, first, theirs, seen):
    '''
    [dict(family, category, adapts, vsp: the levels, sure: no single run of VSPAERO gives ADAPTS's
    level, alone: the derivatives that give VSPAERO's level when only they are changed, needed: those without
    which ADAPTS's level comes back)]
    '''
    a, b = levels(first), levels(theirs)
    if a == b:
        return []
    alone = {q: levels(outcome(o['model'], swapped(o['static'], gap, (q,)))) for q in gap}
    without = {q: levels(outcome(o['model'], swapped(o['static'], gap, tuple(x for x in gap if x != q)))) for q in gap}
    return [dict(family=k[0], category=k[1], adapts=a[k], vsp=b[k], sure=a[k] not in seen[k], alone=[q for q in gap if alone[q][k] == b[k]],
                 needed=[q for q in gap if without[q][k] == a[k]]) for k in a if a[k] != b[k]]


def left_over(o, gap, theirs):
    '''
    {'STAB-1+STAB-4': [levels better than VSPAERO's, levels poorer]} that are left when these items take
    VSPAERO's derivatives, for every choice of items
    '''
    goal, out = levels(theirs), {}
    for n in range(len(ITEMS) + 1):
        for some in itertools.combinations(ITEMS, n):
            here = levels(outcome(o['model'], swapped(o['static'], gap, tuple(q for i in some for q in ITEMS[i]))))
            both = [(here[k], goal[k]) for k in goal if here[k] is not None and goal[k] is not None]
            out['+'.join(some)] = [sum(a < b for a, b in both), sum(a > b for a, b in both)]
    return out


def find(stage, condition, airfoil=AIRFOILS[0]):
    return [r for r in stage['results'] if r['condition'] == condition and r['airfoil'] == airfoil][0]


def run_stage(folder, names=None, say=print):
    '''
    Every condition (or those in names). folder: for OpenVSP's files. Returns dict(stage, title, date,
    openvsp, settings, results, items: the judged values, causes, dihedral: the study of DihedralStudy.py).
    '''
    openvsp = VspRun.version(os.path.join(folder, 'version'))      # (first: it stops here when OpenVSP is missing)
    path = os.path.join(SET.RESULTS, 'stage4_controls.json')
    if not os.path.isfile(path):
        raise RuntimeError('Stage 5 needs the results of Stage 4 (stage4_controls.json)')
    with open(path, encoding='utf-8') as f:
        controls = json.load(f)
    todo = [c for c in CASES.ALL if names is None or c['condition'] in names]
    own = [ours(c) for c in todo]
    assert all(has_wing(o['case']) and o['case']['surfaces'] == AIRCRAFT[c['aircraft']]['surfaces'] for c, o in zip(todo, own))
    say('  %d trims in ADAPTS done' % len(own))
    done = AngleSweep.around([(o['case'], CHORDWISE) for o in own], folder, say)
    results, items, why = [], [], {}
    for c, o, (vsp, spread, runs) in zip(todo, own, done):
        first = outcome(o['model'], o['static'])
        tr = o['static']['trim']
        r = dict(condition=c['condition'], airfoil=c['airfoil'], label=c['label'], V=c['V'], cg=o['case']['cg'][0], alpha=o['case']['alpha'], CL=tr['CL'],
                 elevator=float(tr['de'] / DEG), adapts=first, vsp=None, gap=None, derivatives={q: o['static']['derivatives'][q]['total'] for q in RUN.NAMES + CONTROL},
                 runs=[{q: x[q] for q in ('span', 'step', 'tip_alpha', 'tip_q', 'zero', 'drag_beta', 'error') if q in x} for x in runs])
        if vsp:
            gap = dict({q: vsp[q] - o['plain'][q] for q in RUN.NAMES}, **_control_gaps(controls, c, o['static']))
            theirs = outcome(o['model'], swapped(o['static'], gap))
            numbers, seen = scatter(o, gap, vsp, runs)
            r.update(gap=gap, theirs={q: vsp[q] for q in RUN.NAMES}, spread=spread, vsp=dict(theirs, range=numbers), changes=changes(o, gap, first, theirs, seen), left=left_over(o, gap, theirs))
            if c['airfoil'] in (AIRFOILS[0], '4212') and c['condition'] in ('base', 'complete'):
                why['%s %s' % (c['condition'], c['airfoil'])] = causes(o, gap)
        items += second_routes(o, first, folder, c, runs)
        results.append(r)
    mass, I = CASES.body()
    return dict(stage=5, title='What the gaps do to the aircraft', date=datetime.date.today().isoformat(), openvsp=openvsp,
                settings=dict(flight=CASES.FLIGHT, mass=mass, inertia=I, limit=SET.LIMIT, angles=SET.ANGLE_RUNS, wanted=SET.ANGLES_WANTED, controls=CASES.CONTROLS), results=results, items=items, causes=why,
                dihedral=DihedralStudy.run(folder, say) if names is None else [])


# ------------------------------------------------------------------------------
# What the results say
# ------------------------------------------------------------------------------
def level(result, family, category):
    '''the worst level of the modes of a family (4: below Level 3), or None'''
    v = [m['levels'][category] for m in result['modes'] if m['family'] == family and m['levels'][category] is not None]
    return max(v) if v else None


def level_changes(stage):
    '''[(result, change)] of every level that differs, and how many were compared'''
    ok = [r for r in stage['results'] if r['vsp']]
    n = sum(level(r['adapts'], f, k) is not None for r in ok for f in MODES for k in CASES.FLIGHT['categories'])
    return [(r, x) for r in ok for x in r['changes']], n


def pairs(stage):
    '''the relative difference of ADAPTS and VSPAERO in every number that both have'''
    both = [(r['adapts']['numbers'][k], r['vsp']['numbers'][k]) for r in stage['results'] if r['vsp'] for k in RELATIVE]
    return [a / v - 1.0 for a, v in both if a is not None and v is not None]


def verdict(item):
    '''(passed, [quantity]) of a judged value'''
    ok = item['diff'] <= SET.LIMIT
    return ok, [] if ok else ['roots of %s' % item['what']]


def show(stage):
    '''Print every result.'''
    for r in stage['results']:
        print('\n%s, NACA %s: alpha %.2f deg, CL %.3f, elevator %.1f deg%s' % (r['label'], r['airfoil'], r['alpha'], r['CL'], r['elevator'], '' if r['vsp'] else ', VSPAERO NOT ACCEPTED'))
        for who in ('adapts', 'vsp'):
            if r[who]:
                print('  %-7s %s' % (who, '  '.join('%s %s' % (k, '-' if v is None else '%.3g' % v) for k, v in r[who]['numbers'].items())))
                print('          %s' % '  '.join('%s %s' % (m['name'], '/'.join('-' if v is None else '%d' % v for v in m['levels'].values())) for m in r[who]['modes']))
    for i in stage['items']:
        if not verdict(i)[0]:
            print('  ABOVE: second route of %s, %s, NACA %s: %s %s %.2f %%' % (i['what'], i['label'], i['airfoil'], i['adapts'], i['second'], 100 * i['diff']))
    print('\nSecond routes: %d values, largest difference %.3f %%' % (len(stage['items']), 100 * max(i['diff'] for i in stage['items'])))
    out, n = level_changes(stage)
    print('Levels: %d of %d differ' % (len(out), n))
    ok = [r for r in stage['results'] if r['vsp']]
    left = {k: [sum(r['left'][k][i] for r in ok) for i in (0, 1)] for k in (ok[0]['left'] if ok else ())}
    print('Left with these items corrected: %s' % ', '.join('%s %d+%d' % (k or 'none', *v) for k, v in sorted(left.items(), key=lambda t: sum(t[1]))[:12]))
    for r, x in out:
        print('  %-34s NACA %s %-12s %s: ADAPTS %s, VSPAERO %s %-8s alone: %-34s needed: %s' % (r['label'], r['airfoil'], x['family'], x['category'], x['adapts'], x['vsp'],
                                                                                           '' if x['sure'] else 'not sure', ' '.join(x['alone']) or '-', ' '.join(x['needed']) or '-'))

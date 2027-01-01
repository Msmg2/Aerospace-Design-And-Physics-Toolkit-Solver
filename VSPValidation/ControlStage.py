'''
Stage 4: elevator, ailerons and rudder in both programs, with each airfoil.

run_stage(folder, names, say)   every case of ControlCases.ALL; returns the results
settle(runs, control)           the derivatives of VSPAERO that count, and their spread
adding_up(...)                  VSPAERO's force on the tail and the fin typed into ADAPTS: this has
                                to reach 1 %
trims(...)                      the elevator angle for level flight in both programs
split(stage, airfoil)           where the gap of a control comes from: the flap chart, the other
                                formulas, and the effect of the surfaces on each other
trends(stage)                   whether both programs change in the same direction
verdict(item)                   (passed, [quantity]) of a value that is judged
show(stage)                     prints the results

Judged at 1 %: the area of every control, the adding up, and the charts ADAPTS holds against the
printed page (NelsonCharts.py). The derivatives themselves come from Nelson's charts and strip
theory in ADAPTS and from the flow in VSPAERO, so they are compared without a limit. A second lattice (ControlLattice.py) checks VSPAERO's side of the
comparison on the same panels.

Overview in VSPValidation.py.
'''
import datetime
import os
from concurrent.futures import ThreadPoolExecutor

import AdaptsControls as ADA
import ControlCases as CASES
import ControlLattice
import ControlRun as RUN
import NelsonCharts
import VspRun
import VspSettings as SET
from AdaptsAircraft import derivatives as aircraft_derivatives
from AircraftCases import ref
from NacaSections import AIRFOILS, CAMBERED

STATE = ('CL', 'Cm', 'CL_alpha', 'Cm_alpha', 'CY_beta')
NEAR_ZERO = 5e-4                                           # below this a derivative has no difference in per cent
CHECK_SPANS = (60.0, 40.0)                                 # sizes of the runs at the trim: the first that is clean
LATTICES = 2                                               # at the same time (each needs 1 GB)


def settle(runs, control):
    '''
    (values, raw, spread, the run) of a control: the mean of the two clean runs of different size
    that agree best, half their difference (relative, in its main coefficients) and the
    first of them. Where only one run is clean, it counts when another size has the same lift (side
    force) in the wake, which the fault at the tip strip does not reach: the rule of Stage 1.
    Ailerons have no such force. Nones when neither is met within SET.CONTROL_REPEATS.
    '''
    name, kind = control['name'], control['kind']
    done = [r for r in runs if 'error' not in r]
    good, best = [r for r in done if r['controls'][name]['clean']], None

    def apart(a, b, coefficients):
        x, y = (r['controls'][name]['values'] for r in (a, b))
        return max(abs(x[q] / y[q] - 1.0) for q in coefficients)
    for j, b in enumerate(good):
        for a in good[:j]:
            d = apart(a, b, CASES.MAIN[kind])
            if d <= SET.CONTROL_REPEATS and (best is None or d < best[0]):
                best = d, a, b
    if best is None and len(good) == 1 and kind in CASES.WAKE:
        d = min([apart(good[0], r, CASES.WAKE[kind]) for r in done if r is not good[0]], default=1.0)
        if d <= SET.CONTROL_REPEATS:
            best = d, good[0], good[0]
    if best is None:
        return None, None, None, None
    d, a, b = best

    def mean(which):
        x, y = (r['controls'][control['name']][which] for r in (a, b))
        return {q: 0.5 * (x[q] + y[q]) for q in RUN.AXES}
    return mean('values'), mean('raw'), 0.5 * d, a


def _one(job):
    case, layer, m, span, folder = job
    try:
        VspRun.run(RUN.script(case, layer, m, span), folder, makes=('case.history', 'case.lod', 'case.vspgeom'))
    except Exception as e:                                 # one failed run must not stop the others
        return '%s: %s' % (type(e).__name__, e)


def _read(case, span, folders, errors):
    try:
        if any(errors):
            raise RuntimeError('; '.join(e for e in errors if e))
        return dict(RUN.derivatives(folders, case), areas=RUN.areas(folders, case, span), span=span, folders=folders)
    except Exception as e:
        return dict(error='%s: %s' % (type(e).__name__, e), span=span)


def _run_all(cases, folder, say):
    '''[runs] of [(case, m)]: two sizes, and more one by one where a control does not settle.'''
    runs = [[] for _ in cases]
    sizes = [SET.CONTROL_SPANS_CAMBER if c['airfoil'] in CAMBERED else SET.CONTROL_SPANS for c, _ in cases]
    for k in range(1, max(map(len, sizes))):
        todo = [(i, s) for i, (c, _) in enumerate(cases) if any(settle(runs[i], x)[0] is None for _, x in c['controls']) for s in sizes[i][0 if k == 1 else k:k + 1]]
        if not todo:
            continue
        jobs = []
        for i, s in todo:
            c, m = cases[i]
            jobs += [(i, s, (c, layer, m, s, os.path.join(folder, f))) for layer, f in zip(RUN.layers(c), RUN.folder_names(c, s, m))]
        with ThreadPoolExecutor(SET.WORKERS) as pool:
            errors = list(pool.map(_one, [j for _, _, j in jobs]))
        for i, s in todo:
            own = [(j[-1], e) for (n, t, j), e in zip(jobs, errors) if (n, t) == (i, s)]
            runs[i].append(_read(cases[i][0], s, *map(list, zip(*own))))
        say('  %d runs with controls done, %d cases' % (len(jobs), len({i for i, _ in todo})))
    return runs


def _lattice(job):
    case, m = job
    return ControlLattice.derivatives(case, [dict(c, surface=s) for s, c in case['controls']], m)


def added(case, surface, control, share):
    '''The items of one control: VSPAERO's force on its surface, and its place, typed into ADAPTS.'''
    ours = ADA.typed_in(case, surface, control, share)
    return [dict(what='adding', case=case['case'], airfoil=case['airfoil'], label=case['label'], quantity=CASES.NAMES[control['kind'], q], adapts=ours[q], vsp=share[q],
                 diff=ours[q] / share[q] - 1.0) for q in CASES.VALUES[control['kind']]]


def adding_up(case, run):
    '''[(items, dict(name, control, share))] of the tail and the fin of one aircraft'''
    out = []
    for s, c in case['controls']:
        if c['kind'] == 'ailerons':                        # (one number in ADAPTS: nothing to add up)
            continue
        share = RUN.shares(run['folders'], case, run['span'], c['name'])
        out.append((added(case, s, c, share), dict(name=case['name'], control=c['name'], share=share)))
    return out


def _vsp_trim(state, power, shift, chord, start):
    '''(angle of attack, elevator [rad]) for CL and no moment, from VSPAERO's lift and moment at the angle start'''
    d = [state[q] for q in STATE[:4]]
    Cm, Cma, Cmd = d[1] + shift / chord * d[0], d[3] + shift / chord * d[2], power['Cm'] + shift / chord * power['CL']
    r = CASES.TRIM_CL - d[0]
    det = d[2] * Cmd - power['CL'] * Cma
    return start + (r * Cmd + power['CL'] * Cm) / det, (-d[2] * Cm - r * Cma) / det


def trims(results, folder):
    '''
    The elevator angle for level flight at CASES.TRIM_CL: ADAPTS, VSPAERO (its lift and moment
    are straight lines in alpha and the elevator), and ADAPTS with VSPAERO's elevator. check: the lift and
    moment VSPAERO gives in a run at the angles it is said to be trimmed at (None: no clean run).
    '''
    out, jobs = [], []
    for r in results:
        if r['case'] != CASES.ADDED:
            continue
        case = [c for c in CASES.ALL if c['name'] == r['name']][0]
        s, c = [(s, c) for s, c in case['controls'] if c['kind'] == 'elevator'][0]
        v = [x for x in r['controls'] if x['name'] == c['name']][0]
        for dx in CASES.SHIFTS:
            moved = dict(case, cg=[case['cg'][0] + dx] + case['cg'][1:])
            item = dict(airfoil=case['airfoil'], shift=dx, adapts=ADA.trim(moved, s, c, CASES.TRIM_CL), vsp=None, mixed=None, check=None)
            if v['vsp'] and r['state']:
                R = ref(case)
                a, d = _vsp_trim(r['state'], v['vsp'], dx, R['c'], case['alpha'] * RUN.np.pi / 180.0)
                power = v['vsp']['CL'], v['vsp']['Cm'] + dx / R['c'] * v['vsp']['CL']
                item.update(vsp=dict(alpha=float(RUN.np.degrees(a)), elevator=float(RUN.np.degrees(d))), mixed=ADA.trim(moved, s, c, CASES.TRIM_CL, power))
                item['slope'] = power[1]
                raw = v['raw']['Cm'] + dx / R['c'] * v['raw']['CL']      # the run lacks the halves at the ends: turned a little more
                for span in CHECK_SPANS:
                    name = os.path.join(folder, 'trim_%s_%g_%g' % (case['name'], dx, span))
                    jobs.append((item, RUN.deflected(moved, (s, c), CASES.panels(case), span, item['vsp']['alpha'], item['vsp']['elevator'] * power[1] / raw), name))
            out.append(item)
    with ThreadPoolExecutor(SET.WORKERS) as pool:
        for (item, _, name), ok in zip(jobs, pool.map(_plain, [j[1:] for j in jobs])):
            x = RUN.state(name) if ok else None
            if x and item['check'] is None and SET.CLEAN_STABILITY[0] <= x['tip'] <= SET.CLEAN_STABILITY[1]:
                item['check'] = x
    return out


def _plain(job):
    try:
        VspRun.run(*job)
        return True
    except RuntimeError:
        return False


def _large(folder, span):
    '''The lift of the tail alone at real elevator angles, over that of the small step: [dict(angle, ratio)].'''
    case = CASES.CASES['tail']
    pair = [(s, c) for s, c in case['controls'] if c['name'] == 'e35'][0]
    angles = (0.0, 0.1) + CASES.DEFLECTIONS
    names = [os.path.join(folder, 'large_%g' % a) for a in angles]
    with ThreadPoolExecutor(SET.WORKERS) as pool:
        ok = list(pool.map(_plain, [(RUN.deflected(case, pair, CASES.CHORDWISE, span, 0.0, a), n) for a, n in zip(angles, names)]))
    if not all(ok):
        return []
    CL = [RUN.state(n)['CL'] for n in names]
    small = (CL[1] - CL[0]) / angles[1]
    return [dict(angle=a, ratio=(v - CL[0]) / a / small) for a, v in zip(angles[2:], CL[2:])]


def run_stage(folder, names=None, say=print):
    '''
    Every case (or the aircraft in names). folder: for OpenVSP's files. Returns dict(stage,
    title, date, openvsp, settings, results, items: the judged values, typed: VSPAERO's forces that go into
    them, trim, large, panels).
    '''
    openvsp = VspRun.version(os.path.join(folder, 'version'))      # (first: it stops here when OpenVSP is missing)
    cases = [c for c in CASES.ALL if names is None or c['case'] in names]
    finer = [CASES.CASES['tail']] if names is None else []
    done = _run_all([(c, CASES.panels(c)) for c in cases] + [(c, CASES.FINER) for c in finer], folder, say)
    with ThreadPoolExecutor(LATTICES) as pool:
        second = list(pool.map(_lattice, [(c, CASES.panels(c)) for c in cases]))
    say('  %d lattices done' % len(second))

    results, items, typed = [], NelsonCharts.compare() if names is None else [], []
    for case, runs, own in zip(cases, done, second):
        ok = [r for r in runs if 'error' not in r]
        ours = aircraft_derivatives(case, panels=CASES.panels(case))
        r = dict(name=case['name'], case=case['case'], airfoil=case['airfoil'], label=case['label'], alpha=case['alpha'], adapts={q: ours[q] for q in STATE}, state=None,
                 span=None, controls=[], runs=[dict(span=x['span'], error=x['error']) if 'error' in x else dict(
                     span=x['span'], tips={n: v['tip'] for n, v in x['controls'].items()}, clean={n: v['clean'] for n, v in x['controls'].items()}) for x in runs])
        for s, c in case['controls']:
            values, raw, spread, run = settle(runs, c)
            pick = CASES.VALUES[c['kind']]
            item = dict({q: c[q] for q in ('name', 'label', 'kind', 'cf', 'span0', 'span1')}, surface=s, adapts=ADA.derivatives(case, s, c), vsp=values, raw=raw, spread=spread,
                        lattice={q: own[c['name']][q] for q in RUN.AXES}, K=ADA.yaw_factor(case, c) if c['kind'] == 'ailerons' else None)
            r['controls'].append(item)
            if run and r['state'] is None:
                r['state'], r['span'] = {q: run['state'][q] for q in STATE}, run['span']
                if case['case'] == CASES.ADDED:
                    for own_items, one in adding_up(case, run):
                        items += own_items
                        typed.append(one)
            if ok:                                         # the area does not depend on the solution
                a, v = ADA.area(s, c), ok[0]['areas'][c['name']]
                items.append(dict(what='area', case=case['case'], airfoil=case['airfoil'], label=case['label'], quantity=c['label'], adapts=a, vsp=v, diff=a / v - 1.0))
            assert set(pick) <= set(RUN.AXES)
        results.append(r)
    panels = []
    for case, runs in zip(finer, done[len(cases):]):
        coarse, fine = _lattice((case, CASES.FINER)), _lattice((case, 2 * CASES.FINER))
        for s, c in case['controls']:
            panels.append(dict(name=c['name'], label=c['label'], vsp=settle(runs, c)[0], lattice=coarse[c['name']], finest=fine[c['name']]))
    wing = CASES.CASES['flaps']
    fine = _lattice((wing, 2 * CASES.CHORDWISE)), _lattice((wing, 3 * CASES.CHORDWISE))
    panels += [dict(name=c['name'], label=c['label'], vsp=None, lattice=fine[0][c['name']], finest=fine[1][c['name']]) for _, c in wing['controls']]
    trim, large = ([], []) if names is not None and CASES.ADDED not in names else (trims(results, folder), _large(folder, SET.CONTROL_SPANS[0]))
    return dict(stage=4, title='Controls', date=datetime.date.today().isoformat(), openvsp=openvsp,
                settings=dict(spans=SET.CONTROL_SPANS, spans_camber=SET.CONTROL_SPANS_CAMBER, clean=SET.CLEAN_STABILITY, repeats=SET.CONTROL_REPEATS, limit=SET.LIMIT,
                              chordwise=CASES.CHORDWISE, finer=CASES.FINER, lift=CASES.TRIM_CL), results=results, items=items, typed=typed, trim=trim, large=large, panels=panels)


# ------------------------------------------------------------------------------
# What the results say
# ------------------------------------------------------------------------------
def find(stage, case, control, airfoil=AIRFOILS[0]):
    '''(the result of a case, that of one of its controls)'''
    r = [r for r in stage['results'] if r['case'] == case and r['airfoil'] == (airfoil if case != 'fin' else AIRFOILS[0])][0]
    return r, [c for c in r['controls'] if c['name'] == control][0]


def pairs(stage):
    '''(result, control, coefficient) of every value both programs have, but those near zero'''
    return [(r, c, q) for r in stage['results'] for c in r['controls'] if c['vsp'] for q in CASES.VALUES[c['kind']] if abs(c['vsp'][q]) >= NEAR_ZERO]


def split(stage, airfoil=AIRFOILS[0], case=CASES.ADDED):
    '''
    {control derivative: dict(adapts, vsp, factors: [(what, ratio)])} of an aircraft: ADAPTS over VSPAERO
    as a product. chart: Nelson's effectiveness over that of a control on the surface alone;
    surface: what the formulas make of it, over the surface alone in VSPAERO; together: the
    surface alone over the surface in the aircraft, both in VSPAERO. None without VSPAERO.
    '''
    _, flap = find(stage, 'flaps', 'f25', airfoil)
    wing, a = find(stage, 'wing', 'a25', airfoil)
    tail, e = find(stage, 'tail', 'e35')
    fin, r = find(stage, 'fin', 'r35')
    whole = {k: find(stage, case, k, airfoil)[1] for k in ('a25', 'e35', 'r35')}
    if not all(x['vsp'] for x in [flap, a, e, r] + list(whole.values())):
        return None
    flaps = find(stage, 'flaps', 'f25', airfoil)[0]
    seen = dict(a25=flap['vsp']['CL'] / flaps['state']['CL_alpha'], e35=e['vsp']['CL'] / tail['state']['CL_alpha'], r35=-r['vsp']['CY'] / fin['state']['CY_beta'])
    out = {}
    for name, own in (('a25', a), ('e35', e), ('r35', r)):
        c = whole[name]
        for q in CASES.VALUES[c['kind']]:
            chart = ADA.tau(c['cf']) / seen[name]
            if (c['kind'], q) == ('ailerons', 'Cn'):       # (it holds the lift of the wing: not in these factors)
                continue
            whole_ratio = c['adapts'][q] / c['vsp'][q]
            together = own['vsp'][q] / c['vsp'][q]
            out[CASES.NAMES[c['kind'], q]] = dict(adapts=c['adapts'][q], vsp=c['vsp'][q], chart=chart, surface=whole_ratio / chart / together, together=together, total=whole_ratio)
    return out


def yaw(stage):
    '''
    [dict(...)] of every pair of ailerons: Cn_da / (CL Cl_da) in ADAPTS (its K), VSPAERO, the lattice and
    lifting-line theory; CL: that of VSPAERO.
    '''
    out = []
    for r in stage['results']:
        for c in r['controls']:
            if c['kind'] == 'ailerons' and c['vsp'] and abs(r['state']['CL']) > 0.01:      # (not at zero lift)
                CL, R = r['state']['CL'], ref([x for x in CASES.ALL if x['name'] == r['name']][0])
                AR = R['b'] ** 2 / R['S']
                out.append(dict(case=r['case'], airfoil=r['airfoil'], label=r['label'], control=c['name'], CL=CL, CL_adapts=r['adapts']['CL'], AR=AR, adapts=c['K'],
                                vsp=c['vsp']['Cn'] / (CL * c['vsp']['Cl']), lattice=c['lattice']['Cn'] / (CL * c['lattice']['Cl']),
                                theory=NelsonCharts.yaw_theory(AR, c['span0']), ratio=c['vsp']['Cn'] / c['vsp']['Cl'], adapts_ratio=c['adapts']['Cn'] / c['adapts']['Cl']))
    return out


TRENDS = (                                                 # what is changed, (case, control, airfoil) from and to, coefficient
    ('Chord 20 to 50 %', ('wing', 'a20'), ('wing', 'a50'), 'Cl'), ('Chord 20 to 50 %', ('tail', 'e20'), ('tail', 'e50'), 'Cm'), ('Chord 20 to 50 %', ('fin', 'r20'), ('fin', 'r50'), 'Cn'),
    ('Ailerons from 55 to 30 % span', ('wing', 'a25'), ('wing', 'a25_long'), 'Cl'), ('Ailerons moved to the tip', ('wing', 'a25'), ('wing', 'a25_tip'), 'Cl'),
    ('Elevator only outside 40 % span', ('tail', 'e35'), ('tail', 'e35_outer'), 'Cm'), ('Rudder only outside 40 % span', ('fin', 'r35'), ('fin', 'r35_outer'), 'Cn'),
    ('Aspect ratio 8.3 to 4', ('wing', 'a25'), ('wing_ar4', 'a25'), 'Cl'), ('Sweep 0 to 25 deg', ('wing', 'a25'), ('wing_s25', 'a25'), 'Cl'),
    ('Sweep 0 to 25 deg', ('wing', 'a25'), ('wing_s25', 'a25'), 'Cn'), ('Angle 0 to 5 deg', ('full_base_a0', 'a25'), ('full_base_a5', 'a25'), 'Cn'),
    ('NACA 0010 to 4210', ('wing', 'a25'), ('wing', 'a25', '4210'), 'Cn'))


def trends(stage):
    '''[dict(what, quantity, adapts, vsp: the change in each program, same)] of TRENDS; vsp and same None when not accepted.'''
    out = []
    for what, a, b, q in TRENDS:
        (_, x), (_, y) = find(stage, *a), find(stage, *b)
        ours = y['adapts'][q] - x['adapts'][q]
        theirs = y['vsp'][q] - x['vsp'][q] if x['vsp'] and y['vsp'] else None
        out.append(dict(what=what, quantity=CASES.NAMES[x['kind'], q], adapts=ours, vsp=theirs, same=None if theirs is None else bool(ours * theirs > 0.0)))
    return out


def verdict(item):
    '''(passed, [quantity]) of a judged value'''
    ok = abs(item['diff']) <= SET.LIMIT
    return ok, [] if ok else [item['quantity']]


def show(stage):
    '''Print every result.'''
    for r in stage['results']:
        print('\n%s, NACA %s: %d sizes%s' % (r['label'], r['airfoil'], len(r['runs']), '' if r['state'] else ', NOTHING ACCEPTED'))
        for c in r['controls']:
            print('  %-42s %s' % (c['label'], 'NOT ACCEPTED' if not c['vsp'] else '   '.join('%s %+.4f/%+.4f %+.1f %% (lattice %+.2f %%)' % (
                q, c['adapts'][q], c['vsp'][q], 100 * (c['adapts'][q] / c['vsp'][q] - 1), 100 * (c['vsp'][q] / c['lattice'][q] - 1)) for q in CASES.VALUES[c['kind']])))
    bad = [i for i in stage['items'] if not verdict(i)[0]]
    print('\nJudged at 1 %%: %d values, %d above' % (len(stage['items']), len(bad)))
    for i in bad:
        print('  ABOVE: %s, NACA %s, %s: %.5f %.5f %+.2f %%' % (i['label'], i['airfoil'], i['quantity'], i['adapts'], i['vsp'], 100 * i['diff']))
    for t in stage['trim']:
        v, x, k = t['vsp'], t['mixed'], t['check']
        print('  trim, NACA %s, CG %+.1f m: elevator %.2f deg, VSPAERO %s, ADAPTS with its elevator %s; run at these angles: %s' % (
            t['airfoil'], t['shift'], t['adapts']['elevator'], v and '%.2f' % v['elevator'], x and '%.2f' % x['elevator'], k and 'CL %.4f Cm %+.5f tip %+.4f' % (k['CL'], k['Cm'], k['tip'])))
    for x in stage['large']:
        print('  elevator at %g deg: %.3f of the lift per degree of a small angle' % (x['angle'], x['ratio']))
    for t in trends(stage) if len(stage['results']) == len(CASES.ALL) else []:
        print('  %-34s %-6s %+.4f  %s  %s' % (t['what'], t['quantity'], t['adapts'], t['vsp'] and '%+.4f' % t['vsp'], t['same']))

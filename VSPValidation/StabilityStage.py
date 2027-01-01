'''
Stage 3: the stability derivatives of wings, tails and whole aircraft in both programs,
with each airfoil on the wing.

run_stage(folder, names, say)   every case of AircraftCases.ALL; returns the results
settle(runs)                    the derivatives of VSPAERO that count, and their spread
adding_up(...)                  VSPAERO's loads of every surface typed into ADAPTS, and the
                                totals compared: this has to reach 1 %
split(stage, airfoil)           where the gap of a whole aircraft comes from: the wing, the
                                tail, the fin (each alone) and what they do to each other
trends(stage)                   whether both programs change in the same direction
verdict(item)                   (passed or None, [quantity]) of a value of adding_up
show(stage)                     prints the results

ADAPTS builds these derivatives from textbook formulas, VSPAERO from the flow around the
whole aircraft. Their difference is reported without a limit; only the adding up, which
tests the code and not the formulas, is judged.

Overview in VSPValidation.py.
'''
import datetime
import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import AdaptsAircraft as ADA
import AngleSweep
import AircraftCases as CASES
import AircraftRun as RUN
import AdaptsRun
import VspRun
import VspSettings as SET
from NacaSections import AIRFOILS

KINDS = (('CL_alpha', 'CL_q'), ('Cm_alpha', 'Cm_q'), ('CY_beta', 'CY_p', 'CY_r'), ('Cl_beta', 'Cl_p', 'Cl_r'), ('Cn_beta', 'Cn_p', 'Cn_r'))
STATE = ('CL', 'Cm')                                       # of the flight state itself
PARTS = dict(wing='wing_d4', tail='tail', fin='fin')       # the cases whose sum is the aircraft 'base'
ADDED = ('base', 'wing_tail', 'swept', 'template')         # cases of the adding-up check; the first with every airfoil
SHIFTS = (-0.1, 0.0, 0.1)                                  # [m] CG positions of the check
SMALL = 0.02                                               # a derivative below this part of the largest of its kind has no sign to compare


def settle(runs):
    '''
    (values, spread) of a case from its runs {name: value}: the mean of the two clean
    runs of different size that agree best, and half their difference. (None, None)
    when no two agree within SET.REPEATS.
    '''
    good, best = [r for r in runs if 'error' not in r and RUN.clean(r)], None
    for j, b in enumerate(good):
        for a in good[:j]:
            size = {q: max(abs(a[k]) + abs(b[k]) for k in kind) / 2.0 for kind in KINDS for q in kind}
            apart = max(abs(a[q] - b[q]) / size[q] for q in size if size[q] > 1e-2)
            if apart <= SET.REPEATS and (best is None or apart < best[0]):
                best = (apart, a, b)
    if best is None:
        return None, None
    _, a, b = best
    return {q: 0.5 * (a[q] + b[q]) for q in RUN.NAMES + STATE}, {q: 0.5 * abs(a[q] - b[q]) for q in RUN.NAMES + STATE}


def _one(job):
    case, m, span, folder = job
    try:
        VspRun.run(RUN.script(case, m, span), folder, makes=('case.history',))
        return dict(RUN.derivatives(folder, case), span=span)
    except Exception as e:                                 # one failed run must not stop the others
        return dict(error='%s: %s' % (type(e).__name__, e), span=span)


def _run_all(cases, folder, say):
    '''
    [(values, spread, runs)] of [(case, m)]: two sizes, and more one by one where they do not
    settle; at last, angles around the one of the case (AngleSweep.py).
    '''
    runs = [[] for _ in cases]
    for spans in (SET.STABILITY_SPANS,) + tuple((s,) for s in SET.MORE_STABILITY_SPANS):
        todo = [(i, s) for i in range(len(cases)) if settle(runs[i])[0] is None for s in spans]
        if not todo:
            break
        with ThreadPoolExecutor(SET.WORKERS) as pool:
            for (i, _), r in zip(todo, pool.map(_one, [cases[i] + (s, os.path.join(folder, '%s_%d_%g' % (cases[i][0]['name'], cases[i][1], s)))
                                                       for i, s in todo])):
                runs[i].append(r)
        say('  %d stability runs done' % len(todo))
    out = [settle(r) + (r,) for r in runs]
    left = [i for i, o in enumerate(out) if o[0] is None]
    for i, (v, s, r) in zip(left, AngleSweep.around([cases[i] for i in left], folder, say) if left else ()):
        out[i] = (v, s, runs[i] + r)
    return out


def _loads(job):
    '''The loads of every surface of a case from the first clean size, or None.'''
    case, folder = job
    for span in SET.LOAD_SPANS:
        f, a = os.path.join(folder, 'loads_%s_%g' % (case['name'], span)), case['alpha']
        try:
            VspRun.run(RUN.script(case, CASES.CHORDWISE, span, alphas=(a - 1.0, a + 1.0)), f)
            r = RUN.surface_loads(f, case, span)
        except RuntimeError:
            continue
        if SET.CLEAN_STABILITY[0] <= r['tip'] <= SET.CLEAN_STABILITY[1]:
            return dict(r, span=span)
    return None


def adding_up(case, loads, tail):
    '''The items of one case: lift slope, and pitch stiffness at three CG positions. Also the downwash.'''
    m, deda = ADA.typed_in(case, loads, tail)
    v, out = loads['total'], []
    for dx in SHIFTS:
        d = ADA.derivatives(dict(case, cg=[case['cg'][0] + dx] + case['cg'][1:]), m)
        theirs = v['Cm_alpha'] + dx / CASES.REF['c'] * v['CZ_alpha']
        out.append(dict(case=case['case'], airfoil=case['airfoil'], label=case['label'], quantity='Cm_alpha', shift=dx, adapts=d['Cm_alpha'], vsp=theirs,
                        diff=d['Cm_alpha'] / theirs - 1.0))
    out.insert(0, dict(out[0], quantity='CL_alpha', shift=0.0, adapts=d['CL_alpha'], vsp=v['CL_alpha'], diff=d['CL_alpha'] / v['CL_alpha'] - 1.0))
    return out, deda


def neutral_point(d, cg):
    '''[m] from the nose'''
    return cg[0] - d['Cm_alpha'] / d['CL_alpha'] * CASES.REF['c']


def find(stage, case, airfoil=AIRFOILS[0]):
    '''the result of a case'''
    return [r for r in stage['results'] if r['case'] == case and r['airfoil'] == (airfoil if r['wing'] else AIRFOILS[0])][0]


def split(stage, airfoil=AIRFOILS[0]):
    '''
    {derivative: dict(adapts, vsp, wing, tail, fin, together)} of the aircraft 'base': the
    gap ADAPTS less VSPAERO in the wing, the tail and the fin alone, and in what is left,
    their effect on each other (downwash, sidewash and upwash). None without VSPAERO.
    '''
    whole, own = find(stage, 'base', airfoil), {p: find(stage, c, airfoil) for p, c in PARTS.items()}
    if whole['vsp'] is None or any(r['vsp'] is None for r in own.values()):
        return None
    out = {}
    for q in RUN.NAMES:
        gap = {p: r['adapts'][q] - r['vsp'][q] for p, r in own.items()}
        out[q] = dict(adapts=whole['adapts'][q], vsp=whole['vsp'][q], together=whole['adapts'][q] - whole['vsp'][q] - sum(gap.values()), **gap)
    return out


def signs(stage):
    '''[(result, derivative)] that has the opposite sign in the two programs, and how many were compared.'''
    wrong, n = [], 0
    for r in stage['results']:
        if r['vsp'] is None:
            continue
        for kind in KINDS:
            top = max(abs(r['vsp'][k]) for k in kind)
            for q in kind:
                if min(abs(r['vsp'][q]), abs(r['adapts'][q])) > SMALL * top and top > 1e-2:
                    n += 1
                    if r['vsp'][q] * r['adapts'][q] < 0.0:
                        wrong.append((r, q))
    return wrong, n


TRENDS = (                                                 # what is changed, from, to, derivative
    ('CG 0.20 m aft', ('base_fore', '0010'), ('base_aft', '0010'), 'Cm_alpha'), ('CG 0.20 m aft', ('base_fore', '0010'), ('base_aft', '0010'), 'Cm_q'),
    ('CG 0.20 m aft', ('base_fore', '0010'), ('base_aft', '0010'), 'Cn_beta'),
    ('Dihedral 0 to 4 deg', ('wing', '0010'), ('wing_d4', '0010'), 'Cl_beta'), ('Dihedral 4 to 8 deg', ('wing_d4', '0010'), ('wing_d8', '0010'), 'Cl_beta'),
    ('Sweep 0 to 25 deg', ('wing', '0010'), ('wing_s25', '0010'), 'CL_alpha'), ('Sweep 0 to 25 deg', ('wing', '0010'), ('wing_s25', '0010'), 'Cl_beta'),
    ('Sweep 0 to 25 deg', ('wing', '0010'), ('wing_s25', '0010'), 'Cn_p'), ('Tail added', ('wing_d4', '0010'), ('wing_tail', '0010'), 'Cm_alpha'),
    ('Tail added', ('wing_d4', '0010'), ('wing_tail', '0010'), 'Cm_q'), ('Fin added', ('wing_d4', '0010'), ('wing_fin', '0010'), 'Cn_beta'),
    ('Fin added', ('wing_d4', '0010'), ('wing_fin', '0010'), 'Cn_r'), ('Angle 0 to 2 deg', ('base_a0', '0010'), ('base', '0010'), 'Cl_r'),
    ('Angle 0 to 2 deg', ('base_a0', '0010'), ('base', '0010'), 'Cn_p'), ('NACA 0010 to 2410', ('base', '0010'), ('base', '2410'), 'Cl_r'),
    ('NACA 0010 to 2410', ('base', '0010'), ('base', '2410'), 'Cn_p'), ('NACA 0010 to 4210', ('base', '0010'), ('base', '4210'), 'Cl_r'),
    ('NACA 0010 to 4210', ('base', '0010'), ('base', '4210'), 'Cn_p'))


def trends(stage):
    '''
    [dict(what, quantity, adapts, vsp: the change in each program, same: in the same direction,
    flat: ADAPTS does not change)] of TRENDS; vsp and same None when not accepted.
    '''
    out = []
    for what, a, b, q in TRENDS:
        a, b = find(stage, *a), find(stage, *b)
        ours = b['adapts'][q] - a['adapts'][q]
        theirs = b['vsp'][q] - a['vsp'][q] if a['vsp'] and b['vsp'] else None
        flat = theirs is not None and abs(ours) < SMALL * abs(theirs)
        out.append(dict(what=what, quantity=q, adapts=ours, vsp=theirs, flat=flat, same=None if theirs is None else bool(ours * theirs > 0.0 and not flat)))
    return out


def verdict(item):
    '''(passed, [quantity]) of a value of the adding-up check'''
    ok = abs(item['diff']) <= SET.LIMIT
    return ok, [] if ok else [item['quantity']]


def show(stage):
    '''Print every result.'''
    for r in stage['results']:
        n = sum('error' not in x and RUN.clean(x) for x in r['runs'])
        print('\n%s, NACA %s: %d of %d runs clean%s' % (r['label'], r['airfoil'], n, len(r['runs']), '' if r['vsp'] else ', NOT ACCEPTED'))
        if r['vsp']:
            print('  ' + '  '.join('%s %.4f/%.4f' % (q, r['adapts'][q], r['vsp'][q]) for q in STATE + RUN.NAMES))
    print('\nAdding up VSPAERO\'s own loads (has to be within 1 %)')
    for i in stage['adding_up']:
        print('  %-30s NACA %s  %-8s CG %+.1f m  %8.4f %8.4f  %+.2f %%%s' % (i['label'], i['airfoil'], i['quantity'], i['shift'], i['adapts'], i['vsp'],
                                                                           100 * i['diff'], '' if verdict(i)[0] else '  ABOVE'))
    for d in stage['downwash']:
        print('  downwash, %s, NACA %s: ADAPTS %.4f  VSPAERO %s' % (d['label'], d['airfoil'], d['adapts'], d['vsp']))
    f = stage['fin']
    print('Fin with its mirror image: ADAPTS %.4f  VSPAERO %.4f; standing alone, VSPAERO %.4f' % (f['adapts'], f['mirrored'], f['alone']))
    wrong, n = signs(stage)
    print('Signs: %d of %d the same; not: %s' % (n - len(wrong), n, ', '.join('%s %s %s' % (r['case'], r['airfoil'], q) for r, q in wrong)))
    for t in trends(stage):
        print('  %-22s %-9s %+.4f  %s  %s' % (t['what'], t['quantity'], t['adapts'], t['vsp'] and '%+.4f' % t['vsp'], t['same']))


def run_stage(folder, names=None, say=print):
    '''
    Every case (or the aircraft in names). folder: for OpenVSP's files. Returns
    dict(stage, title, date, openvsp, settings, results, adding_up, typed: VSPAERO's loads that go into it,
    downwash, fin, mesh).
    '''
    openvsp = VspRun.version(os.path.join(folder, 'version'))      # (first: it stops here when OpenVSP is missing)
    cases = [c for c in CASES.ALL if names is None or c['case'] in names]
    by = {c['name']: c for c in CASES.ALL}
    study = [(by[n], m) for n, ms in CASES.MESH_STUDY for m in ms] if names is None else []
    done = _run_all([(c, CASES.CHORDWISE) for c in cases] + study, folder, say)
    keep = ('span', 'step', 'tip_alpha', 'tip_q', 'tip_beta', 'zero', 'drag_beta', 'error') + RUN.NAMES
    results = [dict(case=c['case'], airfoil=c['airfoil'], label=c['label'], wing=CASES.has_wing(c), alpha=c['alpha'], cg=c['cg'], adapts=ADA.derivatives(c),
                    vsp=v, spread=s, angles=v is not None and settle([r for r in runs if 'step' not in r])[0] is None, runs=[{q: r[q] for q in keep if q in r} for r in runs]) for c, (v, s, runs) in zip(cases, done)]
    mesh = [dict(case=c['name'], m=m, vsp=v) for (c, m), (v, _, _) in zip(study, done[len(cases):])]

    # the loads of every surface: the adding-up check and the downwash
    chosen = [c for c in cases if c['case'] == ADDED[0] or (c['case'] in ADDED and c['airfoil'] == AIRFOILS[0])]
    tails = {n: dict(by['tail'], name='tail_' + n.replace(' ', '_'), surfaces=[n]) for n in ('tail', 'tail of the template')}
    with ThreadPoolExecutor(SET.WORKERS) as pool:
        loads = list(pool.map(_loads, [(c, folder) for c in list(tails.values()) + chosen]))
    slope = {n: (v['parts'][n]['CL'][1] - v['parts'][n]['CL'][0]) / (v['alphas'][1] - v['alphas'][0]) for n, v in zip(tails, loads)}
    added, wash, typed = [], [], []
    for c, v in zip(chosen, loads[len(tails):]):
        ours = ADA.downwash(c)['deda']
        if v is None:
            wash.append(dict(case=c['case'], airfoil=c['airfoil'], label=c['label'], adapts=ours, vsp=None))
            continue
        typed.append(dict(name=c['name'], loads=v, tail=slope[[n for n in c['surfaces'] if n in slope][0]]))
        items, deda = adding_up(c, v, typed[-1]['tail'])
        added += items
        wash.append(dict(case=c['case'], airfoil=c['airfoil'], label=c['label'], adapts=ours, vsp=deda, span=v['span']))

    # the fin: ADAPTS takes the lift slope of the fin with its mirror image
    f = CASES.SURFACES['fin']
    lift, _, _ = VspRun.run_sizes([(dict(f, name='fin_mirrored'), CASES.STRIPS['vtail'], CASES.CHORDWISE)], folder, say)[0]
    area = 0.5 * (f['c'][0] + f['c'][1]) * f['y'][1]
    alone = [r for c, r in zip(cases, results) if c['name'] == 'fin']
    fin = dict(adapts=AdaptsRun.wing_numbers(f, CASES.STRIPS['vtail'], CASES.CHORDWISE)['CLa'], mirrored=lift and lift['CLa'],
               alone=-alone[0]['vsp']['CY_beta'] * CASES.REF['S'] / area if alone and alone[0]['vsp'] else float('nan'))
    return dict(stage=3, title='Stability', date=datetime.date.today().isoformat(), openvsp=openvsp,
                settings=dict(spans=SET.STABILITY_SPANS, more_spans=SET.MORE_STABILITY_SPANS, clean=SET.CLEAN_STABILITY,
                              zero=SET.ZERO, drag_beta=SET.DRAG_BETA, repeats=SET.REPEATS, limit=SET.LIMIT, chordwise=CASES.CHORDWISE, strips=CASES.STRIPS, ref=CASES.REF),
                results=results, adding_up=added, typed=typed, downwash=wash, fin=fin, mesh=mesh)


def largest(stage, q):
    '''(smallest, largest) relative difference of a derivative over the cases with a whole aircraft'''
    v = [r['adapts'][q] / r['vsp'][q] - 1.0 for r in stage['results'] if r['vsp'] and r['case'].startswith('base')]
    return float(np.min(v)), float(np.max(v))

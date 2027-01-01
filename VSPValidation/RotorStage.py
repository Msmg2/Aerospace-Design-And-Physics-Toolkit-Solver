'''
Stage 6: a propeller and a hovering rotor in ADAPTS and in VSPAERO.

run_stage(folder, names, say)   everything; returns dict(stage, title, date, openvsp, settings, results,
                                study, lattice, chord, free, measured, models, items)
  results    every case: ADAPTS, VSPAERO, ADAPTS at VSPAERO's thrust, and the gaps
  study      does VSPAERO settle: one setting changed at a time, propeller and rotor
  lattice    VSPAERO against RotorLattice.py with the same panels and the same kind of wake
  chord      ADAPTS against the lattice with ever narrower blades: the gap of the theory has to vanish
  camber     the propeller with a cambered airfoil and more panels along the chord, in both programs
  free       what the contraction of the wake does, which VSPAERO's steady mode leaves out
  measured   the rotor that was measured in hover: measurement, ADAPTS, VSPAERO, lattice
  models     ADAPTS's four rotor models
  turning    ADAPTS against VSPAERO's turning blades, from the stored trial of RotorTrials.py: the
             last turn, in the same state (also the slow climb, in which the rotors settle)
  items      the values the limit of 1 % applies to: the equations of ADAPTS solved in another way, with
             many blade stations and with the default number, and the narrowest blades
pairs, verdict, show            as in the other stages

VSPAERO is the reference for the propeller only. In hover its steady mode gives the wrong wake (it does
not contract), and its turning blades do not settle (RotorTrials.py): there the measurement is the
reference, and VSPAERO is shown next to it.

Overview in VSPValidation.py.
'''
import datetime
import json
import os
from concurrent.futures import ThreadPoolExecutor

import AdaptsRotor as ADAPTS
import RotorCases as CASES
import RotorLattice as LATTICE
import RotorRun as RUN
import VspRun
import VspSettings as SET
from NacaSections import AIRFOILS

FINE = 400                                                 # blade stations of ADAPTS in every comparison with another method
KEEP = 7                                                   # one station of so many is stored
SWING = 0.01                                               # turning blades have settled when the thrust swings less in the last turn
LONGER = 3                                                 # so many times the iterations, where the wake was still moving
NARROW = (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125)                   # chord / chord of the propeller
JUDGED_NARROW = (0.0625, 0.03125)
STUDY = {'size': ('Model size (diameter)', 'D', (2.0, 10.0, 30.0, 60.0, 200.0, 400.0)), 'nodes': ('Length of the wake (nodes of 18 deg)', 'nodes', (32, 128, 256)),
         'iterations': ('Iterations of the wake', 'iterations', (5, 40)), 'strips': ('Strips of a blade', 'strips', (24, 36)), 'panels': ('Panels along the chord', 'panels', (12, 16))}
STUDIED = ('propeller', 'rotor')
CAMBER_PANELS = (8, 12, 16)
BENT = '4212'                                              # the airfoil with the most camber
PLAIN = '0012'                                             # the airfoil of the studies: that of the measured rotor


def _base(blade):
    return CASES.find(blade, PLAIN, V=CASES.BASE_SPEED if blade == 'propeller' else 0.0)


def _options(case, **other):
    '''the settings of a run, those in other changed'''
    return dict(dict(case=case, D=SET.ROTOR_SPANS[1], strips=SET.ROTOR_STRIPS[0], panels=SET.ROTOR_PANELS, nodes=SET.ROTOR_NODES[0], iterations=SET.ROTOR_ITERATIONS[case['blade']]), **other)


def _name(j):
    return '%s_%g_%d_%d_%d_%d' % (j['case']['name'], j['D'], j['strips'], j['panels'], j['nodes'], j['iterations'])


def _all(jobs, folder, say):
    '''{name: result} of these runs, each made once; the long ones first'''
    unique = {_name(j): dict(j, folder=os.path.join(folder, _name(j))) for j in jobs}
    order = sorted(unique, key=lambda n: -unique[n]['strips'] * unique[n]['nodes'] * unique[n]['iterations'] * unique[n]['panels'])
    done = {}
    with ThreadPoolExecutor(SET.WORKERS) as pool:
        for i, (n, r) in enumerate(zip(order, pool.map(RUN.one, [unique[n] for n in order])), 1):
            done[n] = r
            if i % 10 == 0:
                say('  %d of %d OpenVSP runs done' % (i, len(order)))
    return done


def _vspaero(todo, folder, say):
    '''the runs of VSPAERO: [(result, why, runs)] of the cases, the studies {blade: [(what, value, run)]}, {panels: run} with camber'''
    few, many = SET.ROTOR_STRIPS
    small, large = SET.ROTOR_SPANS
    short, long = SET.ROTOR_NODES
    jobs = [(('case', i), _options(c, D=D, strips=s, nodes=n)) for i, c in enumerate(todo) for D, s, n in ((small, few, short), (large, few, short), (large, many, short), (large, few, long))]
    for blade in STUDIED:
        c = _base(blade)
        if c in todo:
            jobs += [((blade, what, v), _options(c, **{key: v})) for what, (_, key, values) in STUDY.items() for v in values]
    c = CASES.find('propeller', BENT, V=CASES.BASE_SPEED)
    if c in todo:
        jobs += [(('camber', m), _options(c, panels=m)) for m in CAMBER_PANELS]
    done = _all([j for _, j in jobs], folder, say)
    runs = [[(j, done[_name(j)]) for key, j in jobs if key == ('case', i)] for i in range(len(todo))]
    study = {b: [dict(what=k[1], value=float(k[2]), kT=r.get('kT'), kP=r.get('kP'), error=r.get('error')) for k, r in ((key, done[_name(j)]) for key, j in jobs) if k[0] == b] for b in STUDIED}
    camber = {k[1]: done[_name(j)] for k, j in jobs if k[0] == 'camber'}
    # a wake that was still moving is found again with more iterations
    moving = [[dict(j, iterations=LONGER * j['iterations']) if 'error' not in r and RUN.moves(r) > SET.ROTOR_STILL else None for j, r in own] for own in runs]
    more = [j for own in moving for j in own if j]
    if more:
        say('  %d runs again, with %d times as many iterations of the wake' % (len(more), LONGER))
        again = _all(more, folder, say)
        runs = [[(k, again[_name(k)]) if k else (j, r) for k, (j, r) in zip(new, own)] for new, own in zip(moving, runs)]
    runs = [[r for _, r in own] for own in runs]
    return [RUN.settle(r) + (r,) for r in runs], study, camber


def _gap(a, b):
    return a / b - 1.0


def _at(case, kT):
    '''what ADAPTS says of the power and the pitch at the thrust kT; None where it cannot give it'''
    try:
        r = ADAPTS.at_thrust(case, kT, stations=FINE)
    except ValueError:
        return None
    return dict(kP=r['kP'], pitch=r['pitch'], turn=r['pitch'] - case['pitch'])


def turning():
    '''[dict(blade, V, steps, vsp: [kT, kP] of the last turn, swing, settled, adapts, gap, same_thrust)], [] without the trial'''
    path = os.path.join(SET.RESULTS, 'stage6_turning.json')
    if not os.path.isfile(path):
        return []
    with open(path, encoding='utf-8') as f:
        trials = json.load(f)['trials']
    out = []
    for t in trials:
        case = dict(CASES.find(t['blade'], t['airfoil'], pitch=t['pitch']), V=t['V'])
        kT, kP = t['kT'][-t['steps']:], t['kP'][-t['steps']:]
        v = [sum(x) / len(x) for x in (kT, kP)]
        swing = (max(kT) - min(kT)) / v[0]
        a = ADAPTS.numbers(case, stations=FINE)
        r = dict(blade=t['blade'], V=t['V'], steps=t['steps'], turns=t['turns'], vsp=v, swing=swing, settled=swing < SWING, adapts=[a['kT'], a['kP']], gap=[_gap(x, y) for x, y in zip((a['kT'], a['kP']), v)])
        at = _at(case, v[0]) if r['settled'] else None
        out.append(dict(r, same_thrust=at and dict(at, gap=_gap(at['kP'], v[1]))))
    return out


def run_stage(folder, names=None, say=print):
    '''Every case, or those of the blades in names. folder: for OpenVSP's files.'''
    openvsp = VspRun.version(os.path.join(folder, 'version'))
    todo = [c for c in CASES.CASES if names is None or c['blade'] in names]
    ours = [ADAPTS.numbers(c, stations=FINE) for c in todo]
    say('  %d cases in ADAPTS done' % len(todo))

    # the second lattice: the same wake as VSPAERO's, narrow blades, a free wake, the measured wake
    propeller = _base('propeller')
    same = [c for c in todo if c['blade'] != 'propeller' or c['airfoil'] == PLAIN or c['V'] == CASES.BASE_SPEED]
    narrow = [(CASES.find('propeller', a, V=CASES.BASE_SPEED), dict(blade=dict(c=k * CASES.BLADES['propeller']['c']), strips=n)) for a in (PLAIN, BENT) for k in NARROW for n in SET.ROTOR_STRIPS]
    free = [c for c in todo if c['blade'] == 'propeller' and c['airfoil'] == PLAIN and c['V'] in (CASES.SPEEDS[0], CASES.BASE_SPEED, CASES.SPEEDS[-1])]
    tested = [c for c in todo if c['blade'] == 'measured']
    jobs = [(c, {}) for c in same] + narrow + [(c, dict(wake='free')) for c in free] + [(c, dict(wake='measured', turns=4, strips=SET.ROTOR_STRIPS[1])) for c in tested]
    second = LATTICE.many(jobs)
    say('  %d runs of the second lattice done' % len(jobs))
    cut = [len(same), len(same) + len(narrow), len(same) + len(narrow) + len(free)]
    second = [second[:cut[0]], second[cut[0]:cut[1]], second[cut[1]:cut[2]], second[cut[2]:]]

    done, study, bent = _vspaero(todo, folder, say)
    results = []
    for c, o, (v, why, runs) in zip(todo, ours, done):
        r = dict({k: c[k] for k in ('name', 'blade', 'airfoil', 'pitch', 'V')}, adapts=o, vsp=v, why=why,
                 runs=[{k: x[k] for k in ('D', 'strips', 'nodes', 'iterations', 'kT', 'kP', 'error') if k in x} for x in runs])
        if v:
            r['gap'] = {q: _gap(o[q], v[q]) for q in ('kT', 'kP')}
            r['same_thrust'] = at = _at(c, v['kT'])
            if at:
                at['gap'] = _gap(at['kP'], v['kP'])
        results.append(r)

    lattice = []
    for c, r in zip(same, second[0]):
        x = [w for w in done[todo.index(c)][2] if w.get('nodes') == SET.ROTOR_NODES[1] and 'error' not in w]      # (the long wake: the lattice's is endless)
        if x:
            lattice.append(dict({k: c[k] for k in ('blade', 'airfoil', 'pitch', 'V')}, move=r['move'], tip=r['tip'], lattice=[r['kT'], r['kP']], vsp=[x[0]['kT'], x[0]['kP']],
                                diff=[_gap(x[0][q], r[q]) for q in ('kT', 'kP')]))
    chord = []
    few, many = SET.ROTOR_STRIPS
    for (c, o), b, f in zip(narrow[::2], second[1][::2], second[1][1::2]):
        k, a = o['blade']['c'] / CASES.BLADES['propeller']['c'], ADAPTS.numbers(c, stations=FINE, blade=o['blade'])
        r = dict(f, **{q: f[q] + few / (many - few) * (f[q] - b[q]) for q in ('kT', 'kP')})      # (infinitely many strips, as for VSPAERO)
        chord.append(dict(airfoil=c['airfoil'], chord=round(k, 6), adapts=[a['kT'], a['kP']], lattice=[r['kT'], r['kP']], diff=[_gap(a[q], r[q]) for q in ('kT', 'kP')], x=r['x'], dkT=r['dkT'], x_adapts=a['x'], dkT_adapts=a['dkT']))
    camber = []
    for m, r in bent.items():
        c = dict(CASES.find('propeller', BENT, V=CASES.BASE_SPEED), panels=m)
        a = ADAPTS.numbers(c, stations=FINE)
        camber.append(dict(panels=m, zero_lift=ADAPTS.zero_lift(c), adapts=[a['kT'], a['kP']], vsp=[r['kT'], r['kP']], diff=[_gap(a[q], r[q]) for q in ('kT', 'kP')]))
    contracted = [dict(V=c['V'], move=r['move'], free=[r['kT'], r['kP']], radius=min(r['tip'][2]), fixed=[f['kT'], f['kP']], diff=[_gap(r[q], f[q]) for q in ('kT', 'kP')])
                  for c, r in zip(free, second[2]) for f in [second[0][same.index(c)]]]
    measured = []
    for c, r in zip(tested, second[3]):
        a, v = ours[todo.index(c)], done[todo.index(c)][0]
        measured.append(dict(pitch=c['pitch'], CT=CASES.MEASURED[int(c['pitch'])]['CT'], cl=CASES.MEASURED[int(c['pitch'])]['cl'], adapts=a, **{who: {q: x[q] for q in ('kT', 'kP')} for who, x in (('default', ADAPTS.numbers(c)), ('real', ADAPTS.numbers(c, real=True, stations=FINE)))},
                             vsp=v and {k: v[k] for k in ('kT', 'kP', 'x', 'dkT')}, lattice={k: r[k] for k in ('kT', 'kP', 'x', 'dkT')}))
    models = [dict(blade=c['blade'], V=c['V'], pitch=c['pitch'], **{m: [x['kT'], x['kP']] for m in ADAPTS.MODELS for x in [ADAPTS.numbers(c, model=m, stations=FINE)]})
              for c in ([propeller] if propeller in todo else []) + [c for c in todo if c['airfoil'] == PLAIN and c['blade'] == 'rotor' or c['blade'] == 'measured' and c['pitch'] == 8.0]]

    for x in ours + chord:                                 # (the loads of 400 stations are not stored)
        for k in ('x', 'cl', 'alpha', 'dkT') if 'cl' in x else ('x_adapts', 'dkT_adapts'):
            x[k] = x[k][::KEEP] + ([] if (len(x[k]) - 1) % KEEP == 0 else x[k][-1:])
    items = []
    for c, o in zip(todo, ours):
        if c['airfoil'] == PLAIN:                          # (the airfoil enters ADAPTS through its zero-lift angle only)
            z, few = ADAPTS.second(c), ADAPTS.numbers(c)
            items += [dict(what=w, blade=c['blade'], V=c['V'], pitch=c['pitch'], quantity=q, adapts=x[q], second=z[q], diff=_gap(x[q], z[q])) for w, x in (('equations', o), ('stations', few)) for q in ('kT', 'kP')]
    items += [dict(what='narrow', blade='propeller', V=propeller['V'], pitch=propeller['pitch'], airfoil=r['airfoil'], chord=r['chord'], quantity=q, adapts=r['adapts'][i], second=r['lattice'][i], diff=r['diff'][i])
              for r in chord if r['chord'] in JUDGED_NARROW for i, q in enumerate(('kT', 'kP'))]
    return dict(stage=6, title='Propellers and rotors', date=datetime.date.today().isoformat(), openvsp=openvsp,
                settings=dict(limit=SET.LIMIT, spans=SET.ROTOR_SPANS, strips=SET.ROTOR_STRIPS, panels=SET.ROTOR_PANELS, nodes=SET.ROTOR_NODES, settled=SET.ROTOR_SETTLED, still=SET.ROTOR_STILL,
                              stations=ADAPTS.STATIONS, fine=FINE, blades=CASES.BLADES, core=LATTICE.CORE),
                results=results, study=study, lattice=lattice, chord=chord, camber=camber, free=contracted, measured=measured, models=models, turning=turning(), items=items)


# ------------------------------------------------------------------------------
# What the results say
# ------------------------------------------------------------------------------
def pick(stage, blade, airfoil=None, V=None):
    return [r for r in stage['results'] if r['blade'] == blade and airfoil in (None, r['airfoil']) and V in (None, r['V'])]


def spread_of_airfoils(stage):
    '''largest difference between the six airfoils in ADAPTS at the same angle from zero lift (relative)'''
    out = 0.0
    for r in stage['results']:
        if r['blade'] != 'measured':
            out = max(out, *(abs(r['adapts'][q] / pick(stage, r['blade'], AIRFOILS[0], r['V'])[0]['adapts'][q] - 1.0) for q in ('kT', 'kP')))
    return out


def pairs(stage):
    '''the relative differences of ADAPTS and VSPAERO for the propeller: thrust and power at the same pitch, power at the same thrust'''
    ok = [r for r in pick(stage, 'propeller') if r['vsp']]
    return [r['gap'][q] for r in ok for q in ('kT', 'kP')] + [r['same_thrust']['gap'] for r in ok if r['same_thrust']]


def verdict(item):
    '''(passed, [quantity]) of a judged value'''
    ok = abs(item['diff']) <= SET.LIMIT
    return ok, [] if ok else [item['quantity']]


def show(stage):
    '''Print every result.'''
    for r in stage['results']:
        v, at = r['vsp'], r.get('same_thrust')
        print('  %-10s NACA %s V %4.1f pitch %6.2f: ADAPTS kT %.5f kP %.5f' % (r['blade'], r['airfoil'], r['V'], r['pitch'], r['adapts']['kT'], r['adapts']['kP'])
              + (', VSPAERO kT %.5f kP %.5f, gap %+.1f %% %+.1f %%, at its thrust: power %s' % (v['kT'], v['kP'], 100 * r['gap']['kT'], 100 * r['gap']['kP'],
                                                                                             '%+.1f %%, pitch %+.2f deg' % (100 * at['gap'], at['turn']) if at else 'not reached') if v else ', VSPAERO NOT ACCEPTED: %s' % r['why']))
    for blade, runs in stage['study'].items():
        for x in runs:
            print('  study %-10s %-10s %6g: kT %s kP %s' % (blade, x['what'], x['value'], x['kT'] and '%.5f' % x['kT'], x['kP'] and '%.5f' % x['kP']))
    for r in stage['lattice']:
        print('  VSPAERO against the lattice, %-10s NACA %s V %4.1f pitch %5.2f: %+.2f %% %+.2f %% (wake moved %.5f)' % (r['blade'], r['airfoil'], r['V'], r['pitch'], 100 * r['diff'][0], 100 * r['diff'][1], r['move']))
    for r in stage['chord']:
        print('  NACA %s, chord x %.4f: ADAPTS against the lattice %+.2f %% %+.2f %%' % (r['airfoil'], r['chord'], 100 * r['diff'][0], 100 * r['diff'][1]))
    for r in stage['camber']:
        print('  NACA %s, %d panels: zero lift at %.3f deg, ADAPTS kT %.5f, VSPAERO %.5f, %+.2f %%' % (BENT, r['panels'], r['zero_lift'], r['adapts'][0], r['vsp'][0], 100 * r['diff'][0]))
    for r in stage['free']:
        print('  free wake, V %4.1f: %+.2f %% %+.2f %% (radius %.3f, moved %.5f)' % (r['V'], 100 * r['diff'][0], 100 * r['diff'][1], r['radius'], r['move']))
    for r in stage['measured']:
        print('  measured rotor, %2d deg: CT %.5f' % (r['pitch'], r['CT']) + ''.join(', %s %.5f (%+.0f %%, merit %.3f)' % (
            who, CT, 100 * _gap(CT, r['CT']), CASES.merit(r[who]['kT'], r[who]['kP'])) for who in ('adapts', 'real', 'vsp', 'lattice') if r[who] for CT in [CASES.rotor_form(r[who]['kT'], 0.0)[0]]))
    for r in stage['models']:
        print('  models, %-10s V %4.1f: %s' % (r['blade'], r['V'], '  '.join('%s %.5f %.5f' % (m, *r[m]) for m in ADAPTS.MODELS)))
    for r in stage['turning']:
        print('  turning blades, %-10s V %4.1f, %d steps a turn: kT %.5f, swing %.1f %%, ADAPTS %+.1f %% %+.1f %%%s' % (r['blade'], r['V'], r['steps'], r['vsp'][0], 100 * r['swing'], 100 * r['gap'][0], 100 * r['gap'][1],
                                                                                                    ', at the same thrust: power %+.1f %%, pitch %+.2f deg' % (100 * r['same_thrust']['gap'], r['same_thrust']['turn']) if r['same_thrust'] else ', DOES NOT SETTLE'))
    for i in stage['items']:
        if not verdict(i)[0]:
            print('  ABOVE: %s, %s V %g pitch %.1f, %s: %+.2f %%' % (i['what'], i['blade'], i['V'], i['pitch'], i['quantity'], 100 * i['diff']))
    print('Judged: %d of %d within %g %%; airfoils in ADAPTS: %.1g apart' % (sum(verdict(i)[0] for i in stage['items']), len(stage['items']), 100 * SET.LIMIT, spread_of_airfoils(stage)))

'''
Stage 1: the wing cases in both programs, compared.

run_stage(folder, names, say)   runs every case and returns the stage's results
differences(ours, lift, loads, lifts)
                                the differences of one case and mesh
compare(case, n, m, ours, lift, loads)
                                the same, and whether OpenVSP built the wing that was asked for
verdict(result)                 passed or not, and which quantities are above 1 %
show(stage)                     prints every result and the count of passes
QUANTITIES                      what is judged at 1 %, with its wording

Overview in VSPValidation.py.
'''
import datetime
import os

import numpy as np

import AdaptsRun
import CamberCheck as CAM
import VspRun
import VspSettings as SET
from NacaSections import AIRFOILS, CAMBERED, angles, properties
from VspScript import wing_script
from WingCases import ALL, CASES, CAMBER_MESHES, CURVE_STUDY, MESHES, SIZE_SPANS, SIZE_STUDY

# key: (name, how the difference is taken)
QUANTITIES = {
    'CLa': ('Lift slope', 'relative'),
    'strip': ('Lift slope of the strips, worst strip', 'relative'),
    'CL0': ('Lift at zero angle', 'relative'),
    'x_ac': ('Aerodynamic centre', 'part of the MAC'),
    'Cm_ac': ('Moment at zero lift', 'part of the largest one of the stage'),
}


def differences(ours, lift, loads, lifts):
    '''
    The differences ADAPTS - VSPAERO of one case and mesh. From the run lift
    (VspRun.settle): CLa, CL0 (lifts: only for a wing without camber that lifts at zero angle;
    a cambered one is compared in CamberCheck.py) and the induced drag of the wake. From the run loads, when
    there is one: the worst strip, whether it is the one at the tip, the worst of the others
    (strip_inner), the aerodynamic centre, the moment at zero lift and the induced drag of the surface.
    '''
    d = dict(CLa=ours['CLa'] / lift['CLa'] - 1.0, CDi_wake=ours['CDi'] / lift['CDi_wake'] - 1.0)
    if lifts:
        d['CL0'] = ours['CL0'] / lift['CL0'] - 1.0
    if loads:
        strip = np.asarray(ours['cla']) / np.asarray(loads['cla']) - 1.0
        d.update(strip=float(strip[np.argmax(np.abs(strip))]), tip_is_worst=bool(np.argmax(np.abs(strip)) == strip.size - 1),
                 strip_inner=float(np.max(np.abs(strip[:-1]))), x_ac=ours['x_ac'] - loads['x_ac'],
                 CDi_surface=ours['CDi'] / loads['CDi_surface'] - 1.0)
        if lifts:
            d['Cm_ac_raw'] = ours['Cm_ac'] - loads['Cm_ac']
    return d


def compare(case, n, m, ours, lift, loads):
    '''
    The differences, and the check that OpenVSP built the wing that was asked for (geometry: largest
    position or chord error of the strips, part of the root chord).
    '''
    d = differences(ours, lift, loads, case['airfoil'] not in CAMBERED and abs(ours['CL0']) > 1e-3)
    g = AdaptsRun.geometry(case, n)
    err = [np.abs(np.asarray(lift['y']) - g['y']), np.abs(np.asarray(lift['c']) - g['c'])]
    if not any(case['twist']):                             # (twist moves the trailing edge, where the strips are given)
        err += [np.abs(np.asarray(lift['x_te']) - g['x_te']), np.abs(np.asarray(lift['z']) - g['z'])]
    d['geometry'] = float(max(e.max() for e in err) / case['c'][0])
    return d


def verdict(result):
    '''
    (passed, [the quantities above the limit]) of one result. passed is None
    when there is nothing to judge: VSPAERO's lift did not settle (diff None), or
    OpenVSP built another wing than was asked for (['geometry']). Quantities that
    need accepted loads are left out where there are none (result['loads'] None).
    '''
    d = result['diff']
    if d is None:
        return None, []
    if d['geometry'] > SET.SHAPE:
        return None, ['geometry']
    bad = [q for q in QUANTITIES if q in d and abs(d[q]) > SET.LIMIT]
    return not bad, bad


def show(stage):
    '''Print every result of a stage.'''
    print('%-18s %-5s %6s %9s %9s %9s %9s %9s %9s   %s'
          % ('wing', 'NACA', 'panels', 'CLa %', 'strip %', 'CL0 %', 'x_ac %MAC', 'Cm_ac %', 'geom %', ''))
    for r in stage['results']:
        d = r['diff']
        ok, bad = verdict(r)
        cells = ['%9.3f' % (100.0 * d[q]) if d and q in d else '%9s' % '-'
                 for q in ('CLa', 'strip', 'CL0', 'x_ac', 'Cm_ac', 'geometry')]
        note = ('ok' + ('' if r['loads'] else ' (lift only: no accepted loads)') if ok else 'ABOVE 1 %: ' + ', '.join(bad) if ok is False else
                'NOT JUDGED: OpenVSP built another shape' if bad else 'NOT JUDGED: VSPAERO did not settle')
        errors = [s['error'] for s in r['sizes'] if s['error']]
        print('%-18s %-5s %6s %s   %s' % (r['case'], r['airfoil'], '%dx%d' % (r['n'], r['m']), ' '.join(cells),
                                          note + ('  (%s)' % errors[0] if errors else '')))
    for a in AIRFOILS:
        n = [verdict(r)[0] for r in stage['results'] if r['airfoil'] == a]
        if n:
            print('NACA %s: %d comparisons on the same panels: %d within 1 %%, %d above, %d not judged' % (
                a, len(n), n.count(True), n.count(False), n.count(None)))
    for r in stage['camber']:
        for q in ('CL0', 'Cm_ac'):
            a, b = r['limits']['vsp'][q], r['limits']['lattice'][q]
            print('camber, %-5s %-22s %-5s ADAPTS %8.5f   VSPAERO %s   camber on every panel %s'
                  % (r['airfoil'], r['label'], q, r['adapts'][q], '%8.5f (%+.2f %%)' % (a, 100 * r['diff'][q]) if a is not None
                     else 'not accepted      ', '%8.5f (%+.2f %%)' % (b, 100 * r['lattice_diff'][q]) if b is not None else '-'))


def _short(numbers):
    '''the numbers of a wing without those of its strips'''
    return numbers and {k: v for k, v in numbers.items() if not isinstance(v, list)}


def curve_study(folder, by_name, n=10, m=20):
    '''[dict(case, wing, airfoil, middle [deg], CL, vsp, adapts, diff)]: the lift slope of VSPAERO around several angles.'''
    out, span = [], SET.SPANS[0]
    for name, middles in CURVE_STUDY:
        c = by_name[name]
        for a in middles:
            pair = angles(c['airfoil']) if a is None else tuple(a + x for x in SET.ALPHAS)
            f = os.path.join(folder, 'curve_%s_%g' % (name, sum(pair) / 2.0))
            VspRun.run(wing_script(c, n, m, span, pair), f)
            p, q = VspRun.polar(f)
            slope, ours = (q['CLiw'] - p['CLiw']) / np.radians(pair[1] - pair[0]), AdaptsRun.wing_numbers(c, n, m)['CLa']
            out.append(dict(case=name, wing=c['wing'], airfoil=c['airfoil'], middle=sum(pair) / 2.0, CL=0.5 * (p['CLiw'] + q['CLiw']), vsp=slope,
                            adapts=ours, diff=ours / slope - 1.0))
    return out


def run_stage(folder, names=None, say=print):
    '''
    Every wing of WingCases (or those in names) with every airfoil in both programs:
    without camber on MESHES, with camber on CAMBER_MESHES. folder: a new folder for
    OpenVSP's files. Returns dict(stage, title, date, openvsp, settings, airfoils, cases,
    results (one per wing, airfoil and mesh), camber (one per wing and cambered
    airfoil), size_study, curve, defaults, methods). The strips are kept of the NACA 0010; of the others
    only the lift slopes in VSPAERO, which StoredCheck.py needs.
    '''
    openvsp = VspRun.version(os.path.join(folder, 'version'))      # (first: it stops here when OpenVSP is missing)
    cases = [c for c in CASES if names is None or c['name'] in names]
    runs = [c for c in ALL if names is None or c['wing'] in names]
    jobs = [(c, n, m) for c in runs for n, m in (CAMBER_MESHES if c['airfoil'] in CAMBERED else MESHES)]
    done = VspRun.run_sizes(jobs, folder, say)
    results, by_case = [], {}
    for (case, n, m), (lift, loads, tried) in zip(jobs, done):
        ours, whole = AdaptsRun.wing_numbers(case, n, m), case['airfoil'] == AIRFOILS[0]
        diff = compare(case, n, m, ours, lift, loads) if lift else None
        results.append(dict(case=case['wing'], airfoil=case['airfoil'], n=n, m=m, adapts=ours if whole else _short(ours),
                            vsp=lift if whole else _short(lift),
                            loads=loads if whole or not loads else dict(_short(loads), cla=[round(v, 7) for v in loads['cla']]), sizes=VspRun.short(tried), diff=diff))
        by_case.setdefault(case['name'], []).append((lift, loads, tried))
    # the moment at zero lift can be close to nothing: its difference is taken as part of the stage's largest one
    own = [r for r in results if r['diff'] and 'Cm_ac_raw' in r['diff']]
    top = max([abs(r['adapts']['Cm_ac']) for r in own] or [1.0])
    for r in own:
        r['diff']['Cm_ac'] = r['diff']['Cm_ac_raw'] / top

    camber = [CAM.compare(c, by_case[c['name']], CAMBER_MESHES[0][0], [m for _, m in CAMBER_MESHES]) for c in runs if c['airfoil'] in CAMBERED]

    by_name = {c['name']: c for c in ALL}
    size_study = [] if names else [
        dict(case=c, n=n, m=m, runs=VspRun.short(VspRun.run_spans((by_name[c], n, m), SIZE_SPANS, folder)))
        for c, n, m in SIZE_STUDY]
    curve = [] if names else curve_study(folder, by_name)

    # inside ADAPTS: the default panels against fine ones, and the other wing methods against the fine lattice
    defaults, methods = [], []
    for c in cases:
        fine, own = AdaptsRun.wing_numbers(c, 40, 16, 'cosine'), AdaptsRun.wing_numbers(c, 20, 6, 'cosine')
        keys = ('CLa', 'CL0', 'x_ac', 'CDi')
        defaults.append(dict(case=c['name'], default={q: own[q] for q in keys}, fine={q: fine[q] for q in keys}))
        methods.append(dict(case=c['name'], vlm=fine['CLa'], **AdaptsRun.other_methods(c)))
    return dict(stage=1, title='Wings', date=datetime.date.today().isoformat(),
                openvsp=openvsp,
                settings=dict(spans=SET.SPANS, more_spans=SET.MORE_SPANS, settled=SET.SETTLED, same=SET.SAME, clean=SET.CLEAN,
                              alphas=SET.ALPHAS, convergence=SET.CONVERGENCE, limit=SET.LIMIT, shape=SET.SHAPE,
                              meshes=MESHES, camber_meshes=CAMBER_MESHES),
                airfoils={a: dict(properties(a), angles=angles(a)) for a in AIRFOILS},
                cases=cases, results=results, camber=camber, size_study=size_study, curve=curve, defaults=defaults,
                methods=methods)

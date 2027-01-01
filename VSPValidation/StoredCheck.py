'''
Stage 7: ADAPTS as it is now against the stored results of OpenVSP, without OpenVSP.

Validation.py calls this file (group "OpenVSP (stored results)"), so every run of the suite repeats
the comparisons of Stages 1 to 6: ADAPTS's side is calculated again, OpenVSP's comes from results/.

missing()          the results files that are not there
groups(stages)     [group] of these stages (all of them without an argument)
checks(group)      one or two checks of a group: dict(name, passed, detail)
                     within    what was within 1 % when the report was written still is (only where
                               the limit applies; what was above it is known, Appendix B of the report)
                     as before every difference from OpenVSP is still that of the report
run_stage, verdict, show   as in the other stages; run_stage also runs the test of StoredProof.py

A group is dict(stage, name, limited: the limit of 1 % applies, kind: as in Validation.py, source, unit,
pairs: [(label, difference in the report, difference now)]). Differences are relative to
OpenVSP's value (0.01 is 1 %), unless the unit is another one.

The second check fails after every change of ADAPTS that moves one of its numbers by more than HOLD
of the larger of the two values (OpenVSP's can be nearly zero), also after a wanted one. Then the stage has to be run again (python VSPValidation.py --stage N,
needs OpenVSP) and the report built, so that the report never shows numbers ADAPTS no longer gives.

Not repeated: what does not depend on ADAPTS (VSPAERO against the second lattices, its studies), and the
other wing methods of ADAPTS against its own lattice.

Overview in VSPValidation.py.
'''
import datetime
import json
import os
import time

import numpy as np

import AdaptsAircraft
import AdaptsControls
import AdaptsRotor
import AdaptsRun
import AircraftCases
import ControlCases
import ControlStage
import DragMassStage
import EffectStage
import ModeCases
import ModeCheck
import NelsonCharts
import RotorCases
import RotorStage
import StabilityStage
import VspSettings as SET
import WingCases
import WingStage
from NacaSections import CAMBERED

HOLD = 5e-4                                                # a difference has moved when it changes by more than 0.05 % of the larger value
FILES = {1: 'stage1_wings', 2: 'stage2_drag_mass', 3: 'stage3_stability', 4: 'stage4_controls', 5: 'stage5_effect', 6: 'stage6_rotors'}
REPORT = 'VSPAERO (OpenVSP %s), Stage %d of the Validation Report'
DERIVATIVES = {'Lift, pitch and pitch rate derivatives': ('CL_alpha', 'Cm_alpha', 'CL_q', 'Cm_q'), 'Sideslip derivatives': ('CY_beta', 'Cl_beta', 'Cn_beta'),
               'Roll rate derivatives': ('CY_p', 'Cl_p', 'Cn_p'), 'Yaw rate derivatives': ('CY_r', 'Cl_r', 'Cn_r')}
SHAPES = {'Atmosphere and friction': ('atmosphere', 'friction'), 'Areas, spans and wetted areas': ('planform', 'wetted', 'bodies'), 'Parasite drag and form factor': ('drag', 'factor'),
          'Mass and CG of the skin': ('skin',), 'Moments of inertia': ('plate', 'shell'), 'A whole aircraft: mass, CG, inertia': ('aircraft',), 'The base wing with six airfoils': ('airfoils',)}
FREE_SHAPES = {'Form factor against the mean of all formulas, partly laminar friction, overlapping parts': DragMassStage.FREE}


def missing():
    return [f + '.json' for f in FILES.values() if not os.path.isfile(os.path.join(SET.RESULTS, f + '.json'))]


def load(stage):
    '''the stored results of a stage'''
    with open(os.path.join(SET.RESULTS, FILES[stage] + '.json'), encoding='utf-8') as f:
        return json.load(f)


def _group(s, name, pairs, limited=False, kind='cross', source=None, unit='%'):
    return dict(stage=s['stage'], name=name, limited=limited, kind=kind, unit=unit, source=source or REPORT % (s['openvsp'].replace('OpenVSP ', ''), s['stage']), pairs=pairs)


def _foil(r):
    return 'NACA %s' % r['airfoil']


# ------------------------------------------------------------------------------
# The stages
# ------------------------------------------------------------------------------
def wings(s):
    by = {(c['wing'], c['airfoil']): c for c in WingCases.ALL}
    judged = [r for r in s['results'] if WingStage.verdict(r)[0] is not None]
    need = {(r['case'], r['airfoil'], r['n'], r['m']) for r in judged} | {(r['case'], r['airfoil'], r['n'], r['m'][-1]) for r in s['camber']}
    now = {k: AdaptsRun.wing_numbers(by[k[:2]], *k[2:]) for k in sorted(need, key=lambda k: (k[0], k[2:], k[1]))}      # (the airfoils of a wing one after the other: same_panels)
    top = max(abs(r['adapts']['Cm_ac']) for r in s['results'] if r['diff'] and 'Cm_ac_raw' in r['diff'])
    pairs = {q: [] for q in WingStage.QUANTITIES}
    drag = []
    for r in judged:
        d = WingStage.differences(now[r['case'], r['airfoil'], r['n'], r['m']], r['vsp'], r['loads'], 'CL0' in r['diff'])
        if 'Cm_ac_raw' in d:
            d['Cm_ac'] = d['Cm_ac_raw'] / top
        label = '%s, %s, %d x %d' % (r['case'], _foil(r), r['n'], r['m'])
        for q in pairs:
            if q in r['diff']:
                pairs[q].append((label, r['diff'][q], d[q]))
        if r['airfoil'] not in CAMBERED:
            drag += [('%s, %s' % (label, q), r['diff'][q], d[q]) for q in ('CDi_surface', 'CDi_wake') if q in r['diff']]
    for q, (name, _) in WingStage.QUANTITIES.items():
        yield _group(s, 'Wings, ' + name[0].lower() + name[1:], pairs[q], True)
    camber = []
    for r in s['camber']:
        ours = now[r['case'], r['airfoil'], r['n'], r['m'][-1]]
        camber += [('%s, %s, %s' % (r['case'], _foil(r), q), d, ours[q] / r['limits']['vsp'][q] - 1.0) for q, d in r['diff'].items()]
    yield _group(s, 'Cambered wings, lift and moment at zero angle', camber, True)
    yield _group(s, 'Wings, induced drag', drag)


def shapes(s):
    items = list(zip(s['items'], DragMassStage.compare(s['raw'])))
    for a, b in items:
        assert (a['group'], a['case'], a['quantity'], a['vsp']) == (b['group'], b['case'], b['quantity'], b['vsp'])
    for limited, names in ((True, SHAPES), (False, FREE_SHAPES)):
        for name, parts in names.items():
            yield _group(s, name, [('%s, %s' % (a['case'], a['quantity']), a['diff'], b['diff']) for a, b in items if a['group'] in parts and a['accepted']], limited)


def stability(s):
    by = {(c['case'], c['airfoil']): c for c in AircraftCases.ALL}
    named = {c['name']: c for c in AircraftCases.ALL}
    chord, pairs, point = AircraftCases.REF['c'], {n: [] for n in DERIVATIVES}, []
    for r in s['results']:
        if not r['vsp']:
            continue
        d, v, label = AdaptsAircraft.derivatives(by[r['case'], r['airfoil']]), r['vsp'], '%s, %s' % (r['case'], _foil(r))
        for name, some in DERIVATIVES.items():
            pairs[name] += [('%s, %s' % (label, q), r['adapts'][q] / v[q] - 1.0, d[q] / v[q] - 1.0) for q in some if abs(v[q]) > 1e-4]
        if r['wing']:
            then, here, theirs = (StabilityStage.neutral_point(x, r['cg']) / chord for x in (r['adapts'], d, v))
            point.append((label, then - theirs, here - theirs))
    for name in DERIVATIVES:
        yield _group(s, name, pairs[name])
    yield _group(s, 'Neutral point', point, unit='% of the mean chord')
    added = [i for t in s['typed'] for i in StabilityStage.adding_up(named[t['name']], t['loads'], t['tail'])[0]]
    yield _group(s, 'Stability model with VSPAERO\'s loads typed in: the sums', [('%s, %s, %s, CG %+g m' % (a['case'], _foil(a), a['quantity'], a['shift']), a['diff'], b['diff']) for a, b in zip(s['adding_up'], added)], True)
    wash = [(d, AdaptsAircraft.downwash(by[d['case'], d['airfoil']])['deda']) for d in s['downwash'] if d['vsp']]
    yield _group(s, 'Downwash at the tail', [('%s, %s' % (d['case'], _foil(d)), d['adapts'] / d['vsp'] - 1.0, w / d['vsp'] - 1.0) for d, w in wash])


def controls(s):
    by, pairs, area = {c['name']: c for c in ControlCases.ALL}, {}, {}
    for r in s['results']:
        case = by[r['name']]
        for (surface, c), x in zip(case['controls'], r['controls']):
            label = '%s, %s, %s' % (r['case'], _foil(r), c['name'])
            area[r['case'], r['airfoil'], c['label']] = AdaptsControls.area(surface, c)
            if x['vsp']:
                d = AdaptsControls.derivatives(case, surface, c)
                pairs.setdefault(c['kind'], []).extend(('%s, %s' % (label, q), x['adapts'][q] / x['vsp'][q] - 1.0, d[q] / x['vsp'][q] - 1.0)
                                                      for q in ControlCases.VALUES[c['kind']] if abs(x['vsp'][q]) >= ControlStage.NEAR_ZERO)
    for kind, name in (('ailerons', 'Ailerons'), ('elevator', 'Elevator'), ('rudder', 'Rudder'), ('flap', 'Flaps over the whole span')):
        yield _group(s, name + ', derivatives', pairs[kind])
    yield _group(s, 'Area of the controls', [('%s, %s, %s' % (i['case'], _foil(i), i['quantity']), i['diff'], area[i['case'], i['airfoil'], i['quantity']] / i['vsp'] - 1.0)
                                             for i in s['items'] if i['what'] == 'area'], True)
    added = [i for t in s['typed'] for surface, c in by[t['name']]['controls'] if c['name'] == t['control'] for i in ControlStage.added(by[t['name']], surface, c, t['share'])]
    yield _group(s, 'Stability model with VSPAERO\'s force on a control typed in: the sums',
                 [('%s, %s, %s' % (a['case'], _foil(a), a['quantity']), a['diff'], b['diff']) for a, b in zip([i for i in s['items'] if i['what'] == 'adding'], added)], True)
    yield _group(s, 'Charts against the printed page', [('%s, %s' % (a['quantity'], a['label']), a['diff'], b['diff']) for a, b in zip([i for i in s['items'] if i['what'] == 'chart'], NelsonCharts.compare())],
                 True, 'published', 'Nelson (1998), Figs. 2.21, 3.11 and 3.12, measured on the page')
    trim = []
    for t in s['trim']:
        if t['vsp']:
            case = [c for c in ControlCases.ALL if (c['case'], c['airfoil']) == (ControlCases.ADDED, t['airfoil'])][0]
            surface, c = [(a, b) for a, b in case['controls'] if b['kind'] == 'elevator'][0]
            here = AdaptsControls.trim(dict(case, cg=[case['cg'][0] + t['shift']] + case['cg'][1:]), surface, c, ControlCases.TRIM_CL)
            trim.append(('%s, CG %+g m' % (_foil(t), t['shift']), t['adapts']['elevator'] - t['vsp']['elevator'], here['elevator'] - t['vsp']['elevator']))
    yield _group(s, 'Elevator for level flight', trim, unit='deg')


def effect(s):
    by, ratios = {(c['condition'], c['airfoil']): c for c in ModeCases.ALL}, load(4)
    mass, I = ModeCases.body()
    roots, numbers, margin, level = [], [], [], []
    judged = {(i['case'], i['airfoil']): i['diff'] for i in s['items'] if i['what'] == 'ADAPTS'}
    for r in s['results']:
        c, label = by[r['condition'], r['airfoil']], '%s, %s' % (r['condition'], _foil(r))
        o = EffectStage.ours(c)
        first = EffectStage.outcome(o['model'], o['static'])
        roots.append((label, judged[r['condition'], r['airfoil']], max(t[2] for t in ModeCheck.compare(EffectStage._roots(first), ModeCheck.flight_roots(o['model'], o['static'], mass, I)[0]))))
        if not r['vsp']:
            continue
        gap = dict({q: v - o['plain'][q] for q, v in r['theirs'].items()}, **EffectStage._control_gaps(ratios, c, o['static']))
        theirs = EffectStage.outcome(o['model'], EffectStage.swapped(o['static'], gap))
        for k in EffectStage.RELATIVE:
            a, v = r['adapts']['numbers'][k], r['vsp']['numbers'][k]
            if a is not None and v is not None:
                x, y = first['numbers'][k], theirs['numbers'][k]
                numbers.append(('%s, %s' % (label, k), a / v - 1.0, float('nan') if x is None or y is None else x / y - 1.0))
        margin.append((label, 0.01 * (r['adapts']['numbers']['SM'] - r['vsp']['numbers']['SM']), 0.01 * (first['numbers']['SM'] - theirs['numbers']['SM'])))
        then = {(x['family'], x['category']): x['vsp'] - x['adapts'] for x in r['changes']}
        a, b = EffectStage.levels(first), EffectStage.levels(theirs)
        level += [('%s, %s, category %s' % (label, *k), float(then.get(k, 0)), float(b[k] - a[k])) for k in a if a[k] is not None and b[k] is not None]
    yield _group(s, 'Modes by a second calculation', roots, True, source='The full nonlinear equations of motion, linearised (Stage 5 of the Validation Report)')
    yield _group(s, 'Modes, control power, elevator per g', numbers)
    yield _group(s, 'Static margin', margin, unit='% of the mean chord')
    yield _group(s, 'Flying-quality levels', level, unit='levels')


def rotors(s):
    by, F = {c['name']: c for c in RotorCases.CASES}, RotorStage.FINE
    propeller = [r for r in RotorStage.pick(s, 'propeller') if r['vsp']]
    pitch, power = [], []
    for r in propeller:
        o, label = AdaptsRotor.numbers(by[r['name']], stations=F), '%s, %g m/s' % (_foil(r), r['V'])
        pitch += [('%s, %s' % (label, q), r['gap'][q], o[q] / r['vsp'][q] - 1.0) for q in ('kT', 'kP')]
        if r['airfoil'] == RotorStage.PLAIN and r.get('same_thrust'):
            power.append((label, r['same_thrust']['gap'], AdaptsRotor.at_thrust(by[r['name']], r['vsp']['kT'], stations=F)['kP'] / r['vsp']['kP'] - 1.0))
    items = {w: [] for w in ('equations', 'stations', 'narrow')}
    second = {}
    for i in s['items']:
        c = [c for c in RotorCases.CASES if (c['blade'], c['V'], c['pitch']) == (i['blade'], i['V'], i['pitch']) and c['airfoil'] == i.get('airfoil', RotorStage.PLAIN)] or \
            [RotorCases.find('propeller', i.get('airfoil', RotorStage.PLAIN), V=i['V'])]
        q, label = i['quantity'], '%s, %g m/s, %g deg, %s' % (i['blade'], i['V'], i['pitch'], i['quantity'])
        if i['what'] == 'narrow':
            o, ref = AdaptsRotor.numbers(c[0], stations=F, blade=dict(c=i['chord'] * RotorCases.BLADES['propeller']['c'])), i['second']
            label += ', %s, chord x %g' % (_foil(i), i['chord'])
        else:
            o = AdaptsRotor.numbers(c[0], stations=F if i['what'] == 'equations' else AdaptsRotor.STATIONS)
            ref = second.setdefault(c[0]['name'], AdaptsRotor.second(c[0]))[q]
        items[i['what']].append((label, i['diff'], o[q] / ref - 1.0))
    yield _group(s, 'Propeller, thrust and power at the same pitch', pitch)
    yield _group(s, 'Propeller, power at the same thrust', power)
    turning = []
    for r in s['turning']:
        if r['settled']:                                   # (the pitch: that of the case the trial was made with)
            at = 8.0 if r['blade'] == 'measured' else None
            o = AdaptsRotor.numbers(dict(RotorCases.find(r['blade'], RotorStage.PLAIN, pitch=at), V=r['V']), stations=F)
            turning += [('%s, %g m/s, %d steps, %s' % (r['blade'], r['V'], r['steps'], q), r['gap'][k], o[q] / r['vsp'][k] - 1.0) for k, q in enumerate(('kT', 'kP'))]
    yield _group(s, 'Propeller and rotors against turning blades', turning)
    equations = 'The same equations solved in another way (Stage 6 of the Validation Report)'
    yield _group(s, 'Blade element equations, %d stations' % F, items['equations'], True, source=equations)
    yield _group(s, 'Blade element equations, default of %d stations' % AdaptsRotor.STATIONS, items['stations'], True, source=equations)
    yield _group(s, 'Very narrow blades', items['narrow'], True, source='A vortex lattice with its wake (Stage 6 of the Validation Report)')
    hover = []
    for m in s['measured']:
        c = RotorCases.find('measured', pitch=m['pitch'])
        for real, then in ((False, m['adapts']), (True, m['real'])):
            hover.append(('%g deg%s' % (m['pitch'], ', airfoil data of the template' if real else ''),
                          *(RotorCases.rotor_form(x['kT'], 0.0)[0] / m['CT'] - 1.0 for x in (then, AdaptsRotor.numbers(c, real=real, stations=F)))))
    yield _group(s, 'Thrust of a rotor measured in hover', hover, kind='published', source='Caradonna & Tung, NASA TM 81232 (1981), Figs. 3 to 5')
    models = []
    for r in s['models']:
        ref = {'propeller': [x['vsp']['kT'] for x in propeller if x['airfoil'] == RotorStage.PLAIN and x['V'] == r['V']], 'measured': [m['CT'] * np.pi ** 3 / 4.0 for m in s['measured'] if m['pitch'] == r['pitch']]}.get(r['blade'])
        if ref:
            c = [c for c in RotorCases.CASES if (c['blade'], c['V'], c['pitch'], c['airfoil']) == (r['blade'], r['V'], r['pitch'], RotorStage.PLAIN)][0]
            models += [('%s, %s' % (r['blade'], n), r[n][0] / ref[0] - 1.0, AdaptsRotor.numbers(c, model=n, stations=F)['kT'] / ref[0] - 1.0) for n in AdaptsRotor.MODELS]
    yield _group(s, 'Thrust of the four rotor models', models)


STAGES = {1: wings, 2: shapes, 3: stability, 4: controls, 5: effect, 6: rotors}


def groups(stages=tuple(STAGES)):
    with AdaptsRun.same_panels():
        return [g for n in stages for g in STAGES[n](load(n))]


# ------------------------------------------------------------------------------
# What they say
# ------------------------------------------------------------------------------
def judge(g):
    '''dict(n, inside: within the limit in the report, known: above it there, over: [(label, now)] above it only now, moved: [(label, then, now)], typical: the size half of the differences stay below, apart: how many are not zero)'''
    now = [b for _, _, b in g['pairs']]
    return dict(n=len(now), inside=sum(abs(a) <= SET.LIMIT for _, a, _ in g['pairs']), known=sum(abs(a) > SET.LIMIT for _, a, _ in g['pairs']),
                over=[(t, b) for t, a, b in g['pairs'] if abs(a) <= SET.LIMIT and not abs(b) <= SET.LIMIT], moved=[(t, a, b) for t, a, b in g['pairs'] if not abs(b - a) <= HOLD * max(1.0, abs(1.0 + a))],
                typical=float(np.median(np.abs(now))) if now else None, apart=sum(b != 0 for b in now))


def size(unit, j):
    '''how large the differences of a group are, in words'''
    if unit == 'levels':
        return '%d of %d differ' % (j['apart'], j['n'])
    return '%.2g %s' % (max(0.001, j['typical'] * (100.0 if unit[0] == '%' else 1.0)), unit)


def checks(g):
    j, out = judge(g), []
    if g['limited']:
        t = '%d values within 1 %%' % j['inside'] + (', %d known above it' % j['known'] if j['known'] else '') if not j['over'] else \
            '%d of %d now ABOVE 1 %%, e.g. %s: %+.2f %%' % (len(j['over']), j['inside'], j['over'][0][0], 100 * j['over'][0][1])
        out.append(dict(name='Stage %d: %s, within 1 %%' % (g['stage'], g['name']), passed=bool(j['inside']) and not j['over'], detail=t))
    worst = max(j['moved'], key=lambda m: abs(m[2] - m[1]), default=None)
    t = (size(g['unit'], j) if g['unit'] == 'levels' else '%d differences, half of them below %s' % (j['n'], size(g['unit'], j))) if j['n'] and not worst else 'nothing was compared' if not worst else '%d of %d MOVED, most in %s: %+.4g in the report, now %+.4g (meant? run stage %d again)' % (
        len(j['moved']), j['n'], *worst, g['stage'])
    out.append(dict(name='Stage %d: %s, as in the report' % (g['stage'], g['name']), passed=bool(j['n']) and not worst, detail=t))
    return out


def run_stage(folder, names=None, say=print):
    '''Every group, and the test of the checks (StoredProof.py). OpenVSP and the folder are not used.'''
    import StoredProof                                     # (it changes ADAPTS for a moment: only here)
    t = time.time()
    done = groups()
    seconds = time.time() - t
    say('  %d values calculated again in %.0f s' % (sum(len(g['pairs']) for g in done), seconds))
    out = [dict({k: g[k] for k in ('stage', 'name', 'limited', 'kind', 'source', 'unit')}, **judge(g), checks=checks(g)) for g in done]
    return dict(stage=7, title='Keeping it', date=datetime.date.today().isoformat(), seconds=seconds, settings=dict(limit=SET.LIMIT, hold=HOLD), groups=out, proof=StoredProof.run(done, say))


def verdict(group):
    '''(passed, [the checks that failed])'''
    bad = [c['name'] for c in group['checks'] if not c['passed']]
    return not bad, bad


def show(stage):
    for g in stage['groups']:
        for c in g['checks']:
            print('  %s  %-100s %s' % ('PASS' if c['passed'] else 'FAIL', c['name'], c['detail']))
    for p in stage['proof']:
        print('  %-90s %s' % (p['what'], 'caught by %d checks: %s' % (len(p['caught']), '; '.join(p['caught'][:3])) if p['caught'] else 'NOT CAUGHT'))


if __name__ == '__main__':
    for q in groups():
        for r in checks(q):
            print('%s  %-100s %s' % ('PASS' if r['passed'] else 'FAIL', r['name'], r['detail']))

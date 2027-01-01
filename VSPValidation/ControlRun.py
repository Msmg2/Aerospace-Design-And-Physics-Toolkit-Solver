'''
Controls in OpenVSP: a case of ControlCases.py as a script, and its control derivatives.

layers(case)                      the runs a case takes, each a list of controls: those of the case,
                                  and the short ones that make up for what VSPAERO leaves out
script(case, layer, m, span)      the stability run of a case with the controls of a layer
derivatives(folders, case)        what the runs say (a folder for each layer): dict(state:
                                  AircraftRun.derivatives, controls: {name: dict(values, raw, tip, clean)})
areas(folders, case, span)        {name: area of the control in OpenVSP's mesh [m^2]}
shares(folders, case, span, name) the force and moment of a control on its own surface alone
deflected(case, control, m, span, alpha, angle)
                                  the script of a run with one control really deflected;
                                  state(folder): its lift and moment

How VSPAERO treats a control: it turns the normals of its panels about the hinge line. In a
stability run every control is one more solution, with 0.1 deg.

What it leaves out (OpenVSP 3.57.1): the first and the last strip of a control get half of
the deflection, except where the control ends at a free tip. A control one strip wide does
nothing at all. On 10 to 20 strips this is 3 to 17 % of the control. It was found by solving for
the deflection of every strip from its load, and it shrinks in proportion to the width of the strips.
The missing halves are added here, with VSPAERO's own numbers: a control two strips wide is half of
each of the two, so half of its effect stands for the missing half at that end. With that, VSPAERO
and the lattice of ControlLattice.py agree on the same panels.

Several controls on one surface can be in one run, also over each other: each has a solution
of its own (checked: 0.1 %). Not so on a surface that is not flat and level: a fin, a wing with
dihedral, a cambered wing. There the cuts of controls that lie over each other spoil OpenVSP's
mesh (3 to 35 %). Such controls are put into different runs, the layers.

Overview in VSPValidation.py.
'''
import glob
import os

import numpy as np

import VspSettings as SET
from AircraftCases import STRIPS, SURFACES, parts, ref
from AircraftRun import clean, derivatives as state_derivatives, history, script as aircraft_script
from ControlCases import panels
from NacaSections import numbers
from VspRun import polar, raw_strips

STEP = np.radians(0.1)                                     # VSPAERO's own step of a control
GAINS = dict(flap=(1, -1), elevator=(1, -1), ailerons=(-1, -1), rudder=(-1,))        # right and left side, for ADAPTS's signs
AXES = ('CL', 'CY', 'Cl', 'Cm', 'Cn')


def _ends(surface, control):
    '''The two-strip controls at the ends that are not free: a tip, and the root of a fin.'''
    kind, width = SURFACES[surface]['kind'], 2.0 / STRIPS[SURFACES[surface]['kind']]
    a, b = control['span0'], control['span1']
    out = []
    if not (kind == 'vtail' and a == 0.0):
        out.append((a, a + width))
    if b < 1.0:
        out.append((b - width, b))
    return [dict(kind=control['kind'], cf=control['cf'], span0=round(p, 6), span1=round(q, 6)) for p, q in out]


def _key(surface, c):
    return surface, c['kind'], c['cf'], round(c['span0'], 6), round(c['span1'], 6)


def _clash(p, q, curved):
    '''whether two controls cannot be in one run: over each other on a surface that is not flat and level'''
    (s, a), (t, b) = p, q
    return s == t and s in curved and a['span0'] < b['span1'] and b['span0'] < a['span1']


def layers(case):
    '''[[(surface, control)]]: every control and every end of one, each once'''
    curved = [n for n, s in parts(case) if s['kind'] == 'vtail' or any(s['z']) or numbers(s['airfoil'])[0]]
    out, seen = [[]], set()
    for s, c in case['controls']:
        for p in [c] + _ends(s, c):
            if _key(s, p) not in seen:
                seen.add(_key(s, p))
                room = [layer for layer in out if not any(_clash((s, p), q, curved) for q in layer)]
                if not room:
                    out.append([])
                    room = out[-1:]
                room[0].append((s, p))
    return out


def _lines(case, layer, angle=None):
    '''The script lines of the controls of a layer and their groups. angle: a deflection of them all [deg].'''
    index = {n: 's%d' % i for i, (n, _) in enumerate(parts(case))}
    L, own = [], {}
    for k, (s, c) in enumerate(layer):
        g = index[s]
        own[g] = own.get(g, 0) + 1
        L.append('    string c%d = AddSubSurf( %s, SS_CONTROL, 0 ); SetSubSurfName( %s, c%d, "CTL%02dX" ); Update();' % (k, g, g, k, k))
        for name, v in (('EtaFlag', 1), ('EtaStart', c['span0']), ('EtaEnd', c['span1']), ('Length_C_Start', c['cf']), ('Length_C_End', c['cf'])):
            L.append('    SetParmVal( %s, "%s", "SS_Control_%d", %.12g );' % (g, name, own[g], v))
        L.append('    Update();')
    L.append('    string box = FindContainer( "VSPAEROSettings", 0 );')
    for k, (s, c) in enumerate(layer):                     # a group for each, its two sides found by name
        L += ['    { int n = CreateVSPAEROControlSurfaceGroup(); array<string> @a = GetAvailableCSNameVec( n ); array<int> pick;',
              '      for ( int i = 0; i < int( a.size() ); i++ ) { if ( a[i].findFirst( "CTL%02dX" ) >= 0 ) pick.push_back( i + 1 ); }' % k,
              '      AddSelectedToCSGroup( pick, n ); Update();']
        for i, v in enumerate(GAINS[c['kind']]):
            L.append('      SetParmVal( FindParm( box, "Surf_" + c%d + "_%d_Gain", "ControlSurfaceGroup_%d" ), %d );' % (k, i, k, v))
        if angle is not None:
            L.append('      SetParmVal( FindParm( box, "DeflectionAngle", "ControlSurfaceGroup_%d" ), %.12g );' % (k, angle))
        L.append('    }')
    return L + ['    Update();']


def script(case, layer, m, span):
    return aircraft_script(case, m, span, shape=_lines(case, layer))


def deflected(case, control, m, span, alpha, angle):
    '''control: (surface, control)'''
    return aircraft_script(case, m, span, alphas=(alpha,), shape=_lines(case, [control], angle))


def state(folder):
    '''dict(CL: from the wake, Cm, tip) of a run at one angle'''
    p = polar(folder)[0]
    return dict(CL=p['CLiw'], Cm=p['CMiy'], tip=p['CLi'] / p['CLiw'] - 1.0 if abs(p['CLiw']) > 1e-4 else 0.0)


def _solutions(folder, n):
    '''the change of every column with one rad of each of the n controls of a run'''
    rows = history(folder)
    if len(rows) != 7 + n:                                 # the state, alpha, beta, three rates, Mach
        raise RuntimeError('VSPAERO: %d solutions, not %d' % (len(rows), 7 + n))
    return [{q: (r[q] - rows[0][q]) / STEP for q in rows[0] if q[:2] in ('CF', 'CM', 'CL')} for r in rows[7:]]


def _whole(case, values):
    '''{control: its value with the missing halves} from {_key: value}'''
    return {c['name']: values[_key(s, c)] + 0.5 * sum(values[_key(s, e)] for e in _ends(s, c)) for s, c in case['controls']}


def _drag(folder):
    '''whether the induced drag of the surface is that of the wake (SET.CLEAN_DRAG)'''
    r = history(folder)[0]
    return abs(r['CDi'] - r['CDiw']) <= SET.CLEAN_DRAG[0] * abs(r['CDiw']) + SET.CLEAN_DRAG[1]


def derivatives(folders, case):
    '''
    The derivatives per rad in stability axes (as in AircraftRun.py). values: with the
    missing halves; raw: as VSPAERO gives them; tip: how far the lift (the side force of a
    rudder) of the surface is from that of the wake, the largest of the control and its ends;
    clean: whether they count. The lift, and the side force of a rudder, are those of the wake.
    '''
    a, states, solved, good, tip_alpha = np.radians(case['alpha']), [], {}, {}, {}
    for folder, layer in zip(folders, layers(case)):
        states.append(state_derivatives(folder, case))
        for (s, c), x in zip(layer, _solutions(folder, len(layer))):
            solved[_key(s, c)], good[_key(s, c)], tip_alpha[_key(s, c)] = x, clean(states[-1], sideslip=False) and _drag(folder), states[-1]['tip_alpha']

    def turned(x, side):
        Cl, Cn = -x['CMix'], -x['CMiz']
        return np.array([x['CLiw'], x[side], Cl * np.cos(a) + Cn * np.sin(a), x['CMiy'], Cn * np.cos(a) - Cl * np.sin(a)])
    values, tips = {}, {}
    for k, x in solved.items():
        values[k] = turned(x, 'CFiwy' if k[1] == 'rudder' else 'CFiy')
        body, wake = (x['CFiy'], x['CFiwy']) if k[1] == 'rudder' else (x['CLi'], x['CLiw'])
        tips[k] = body / wake - 1.0 if k[1] != 'ailerons' and abs(wake) > 1e-4 else 0.0
    whole, (lo, hi) = _whole(case, values), SET.CLEAN_STABILITY
    out = {}
    for s, c in case['controls']:
        own = [_key(s, p) for p in [c] + _ends(s, c)]
        tip = max((tips[k] for k in own), key=abs)
        out[c['name']] = dict(values=dict(zip(AXES, map(float, whole[c['name']]))), raw=dict(zip(AXES, map(float, values[_key(s, c)]))), tip=float(tip),
                              clean=bool(all(good[k] for k in own) and lo <= tip <= hi and (c['kind'] != 'ailerons' or min(tip_alpha[k] for k in own) >= SET.CLEAN_AILERONS)))
    return dict(state=states[0], controls=out)


def areas(folders, case, span):
    '''Both sides of every control, from the panels OpenVSP marks as belonging to it.'''
    names, out = {_key(s, c): c['name'] for s, c in case['controls']}, {}
    for folder, layer in zip(folders, layers(case)):
        with open(os.path.join(folder, 'case.vspgeom')) as f:
            L = f.read().split('\n')
        n, m = (int(v) for v in L[2].split()[:2])
        X = np.array([[float(v) for v in t.split()[:3]] for t in L[3:3 + n]])
        faces = [[int(v) - 1 for v in t.split()[1:1 + int(t.split()[0])]] for t in L[4 + n:4 + n + m]]

        def area(p):
            return 0.5 * np.linalg.norm(sum(np.cross(p[i] - p[0], p[i + 1] - p[0]) for i in range(1, len(p) - 1)))
        for k, (s, c) in enumerate(layer):
            if _key(s, c) in names:
                total = 0.0
                for tag in glob.glob(os.path.join(folder, 'case.*CTL%02dX.tag' % k)):
                    with open(tag) as f:
                        total += sum(area(X[faces[int(v) - 1]]) for v in f.read().split()[1:])
                out[names[_key(s, c)]] = float(total * (ref(case)['b'] / span) ** 2)
    return out


def shares(folders, case, span, name):
    '''
    The part of a control's effect that acts on its own surface, per rad, from the loads of the
    strips: dict(CL, CY, Cl, Cm, Cn: stability axes, as ADAPTS counts them; x, z: [m] where that
    force acts). The strips are written with five decimals only; over all of them that is 0.1 %.
    '''
    R, a = ref(case), np.radians(case['alpha'])
    k, surface = span / R['b'], [s for s, c in case['controls'] if c['name'] == name][0]
    i = 0
    for n, s in parts(case):
        j = slice(i, i + STRIPS[s['kind']] * (1 if s['kind'] == 'vtail' else 2))
        i = j.stop
        if n == surface:
            own = j

    def total(q):
        w = q['dArea'][own] / (k * k * R['S'])
        F = [float(np.sum(q[c][own] * w)) for c in ('Cxi', 'Cyi', 'Czi')]
        M = [float(np.sum(q[c][own] * w * q['Chord'][own])) / k / v for c, v in (('Cmxi', R['b']), ('Cmyi', R['c']), ('Cmzi', R['b']))]
        height = float(np.sum(q['Cxi'][own] * w * (q['Zavg'][own] / k - case['cg'][2]))) / R['c']
        return np.array(F + M + [height])
    values = {}
    for folder, layer in zip(folders, layers(case)):
        Q = raw_strips(folder)
        first = total(Q[0])
        values.update({_key(s, c): (total(q) - first) / STEP for (s, c), q in zip(layer, Q[7:])})
    x, y, z, l, m, n, height = _whole(case, values)[name]
    Cl, Cn = -l, -n
    out = dict(CL=z * np.cos(a) - x * np.sin(a), CY=y, Cl=Cl * np.cos(a) + Cn * np.sin(a), Cm=m, Cn=Cn * np.cos(a) - Cl * np.sin(a))
    if abs(z) > abs(y):
        at = dict(x=case['cg'][0] - (m - height) / z * R['c'], z=None)
    else:                                                  # Nelson's signs: Cn = -(x - cg) CY, Cl = (z - cg) CY
        at = dict(x=case['cg'][0] - Cn / y * R['b'], z=case['cg'][2] + Cl / y * R['b'])
    return {q: v if v is None else float(v) for q, v in dict(out, **at).items()}


def folder_names(case, span, m=None):
    '''a folder for every layer'''
    m = m or panels(case)
    return ['%s_%d_%g_%d' % (case['name'], m, span, i) for i in range(len(layers(case)))]

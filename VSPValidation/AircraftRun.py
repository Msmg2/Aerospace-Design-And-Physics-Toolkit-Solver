'''
Stability derivatives of an aircraft from VSPAERO.

script(case, m, span)     the OpenVSP script of a case of AircraftCases.py: m chordwise
                          panels, scaled so that the wing's span is span units
history(folder)           every solution of a stability run: [{column: value}]
derivatives(folder, case) the derivatives, in ADAPTS's axes and signs, and what they
                          say about VSPAERO itself
clean(run)                whether that run counts (the rule in VspSettings.py)
surface_loads(folder, case, span)
                          the lift, drag and pitching moment of every surface in a run at two
                          angles (script with alphas), from the loads of its strips

VSPAERO's stability run solves the flow at the given state and again with a small
change of alpha, beta and each rate. It writes twelve digits of every solution into
case.history; the differences are taken here, of the inviscid forces only. The lift and
the side force with sideslip are those of the wake: the fault at the tip strip
(VspSettings.py) does not reach them. The moments, and the side force with a rate, are
known from the surface only.

Axes. VSPAERO's forces, moments and rates are along the axes of the aircraft (body
axes). ADAPTS's derivatives are in stability axes, with x along the flight path: at an
angle of attack both the moments and the rates have to be turned. Without it the yaw
with roll rate would hold a part of the roll damping, which is ten times as large.
Signs are Nelson's: x forward, y right, z down.

Overview in VSPValidation.py.
'''
import os

import numpy as np

import VspSettings as SET
from VspRun import polar, raw_strips
from AircraftCases import MACH, STRIPS, parts, ref
from NacaSections import numbers
from VspScript import run_lines, sections

VINF = 100.0
STEP_ANGLE, STEP_RATE = np.radians(0.01), 0.01             # VSPAERO's own steps [rad], [rad/s]
NAMES = ('CL_alpha', 'Cm_alpha', 'CL_q', 'Cm_q', 'CY_beta', 'Cl_beta', 'Cn_beta', 'CY_p', 'Cl_p', 'Cn_p', 'CY_r', 'Cl_r', 'Cn_r')


def _wing(g, surface, m, k):
    '''
    Script lines of one surface as an OpenVSP wing, scaled by k. VSPAERO's lift acts at the
    front edge of a panel, ADAPTS's at a quarter of it: every chord is moved aft by a
    quarter panel, c / (4 m), so that the vortices of both programs lie in the same place.
    '''
    aft = [v / (4.0 * m) for v in surface['c']]
    (s,) = sections(dict(surface, x_le=[x + a - aft[0] for x, a in zip(surface['x_le'], aft)]), STRIPS[surface['kind']])      # (every surface is one trapezoid)
    fin = surface['kind'] == 'vtail'
    L = ['    string %s = AddGeom( "WING" ); Update();' % g]

    def put(group, **values):
        return ['    SetParmVal( %s, "%s", "%s", %.12g );' % (g, n, group, v) for n, v in values.items()]
    L.append('    SetDriverGroup( %s, 1, SPAN_WSECT_DRIVER, ROOTC_WSECT_DRIVER, TIPC_WSECT_DRIVER );' % g)
    L += put('XSec_1', Span=k * s['span'], Root_Chord=k * s['c0'], Tip_Chord=k * s['c1'], Sweep=s['sweep'], Sweep_Location=0.0,
             Dihedral=s['dihedral'], Twist=0.0, SectTess_U=s['strips'] + 1, InCluster=1.0, OutCluster=1.0)
    L += put('Shape', Tess_W=2 * m + 1) + put('WingGeom', LECluster=1.0, TECluster=1.0)
    camber, where, thick = numbers(surface['airfoil'])
    for i in (0, 1):
        L += put('XSecCurve_%d' % i, ThickChord=thick, Camber=camber, CamberLoc=where or 0.4)
    if fin:
        L += put('Sym', Sym_Planar_Flag=0)
    x, z = surface['at']
    return L + put('XForm', X_Rel_Location=k * (x + aft[0]), Z_Rel_Location=k * z, X_Rel_Rotation=90.0 if fin else 0.0) + ['    Update();']


def script(case, m, span, alphas=None, shape=()):
    '''
    The OpenVSP script of a case: the shape, the panels and one stability run; or, with
    alphas (two angles, deg), a run at these angles for the loads of every surface.
    shape: more lines after the surfaces 's0', 's1', ... (the controls, ControlRun.py).
    '''
    R = ref(case)
    k = span / R['b']
    L = ['void main()', '{']
    for i, (_, s) in enumerate(parts(case)):
        L += _wing('s%d' % i, s, m, k)
    L += list(shape) + ['    SetVSP3FileName( "case.vsp3" ); Update();']
    L += run_lines(k * k * R['S'], span, k * R['c'], MACH, alphas=alphas or (case['alpha'],), cg=[k * v for v in case['cg']],
                   more=[] if alphas else [('int', 'UnsteadyType', 'STABILITY_DEFAULT'), ('double', 'Vinf', '%g' % VINF)])
    return '\n'.join(L + ['    while ( GetNumTotalErrors() > 0 ) { ErrorObj e = PopLastError(); Print( "ERROR " + e.GetErrorString() ); }',
                          '}']) + '\n'


def history(folder):
    '''Every solution of the run: its state and its forces.'''
    head, state, rows = None, {}, []
    with open(os.path.join(folder, 'case.history')) as f:
        for t in (ln.split() for ln in f):
            if len(t) == 3 and (t[0].endswith('_') or t[0].endswith('Rate')):
                state[t[0]] = float(t[1])
            elif t[:2] == ['Iter', 'Mach']:
                head = t
            elif head and len(t) >= len(head) - 3 and t[0].isdigit():
                rows.append(dict(state, **{k: float('nan') if 'nan' in v else float(v) for k, v in zip(head, t)}))
    return rows


def derivatives(folder, case):
    '''
    dict of NAMES in stability axes (per rad, rates as p b / 2V, q c / 2V, r b / 2V)
    and of
      CL, Cm             the lift and the pitching moment of the state
      tip_alpha, tip_q   how far the lift of the surface differs from that of the
                         wake, for alpha and for the pitch rate (relative)
      tip_beta           the same for the side force with sideslip (absolute)
      zero               the largest derivative that has to be zero by symmetry
      drag_beta          the change of the induced drag with sideslip, also zero by symmetry
    '''
    rows = history(folder)
    base = rows[0]
    b, c = base['Bref_'], base['Cref_']
    steps = {'alpha': ('AoA_', STEP_ANGLE), 'beta': ('Beta_', STEP_ANGLE), 'p': ('Roll__Rate', STEP_RATE * b / 2.0 / VINF),
             'q': ('Pitch_Rate', STEP_RATE * c / 2.0 / VINF), 'r': ('Yaw___Rate', STEP_RATE * b / 2.0 / VINF)}
    d = {}
    for v, (key, h) in steps.items():
        moved = [r for r in rows[1:] if abs(r[key] - base[key]) > 1e-9]
        if len(moved) != 1:
            raise RuntimeError('VSPAERO: %d solutions with a change of %s' % (len(moved), v))
        d[v] = {q: (moved[0][q] - base[q]) / h for q in base if q[:2] in ('CF', 'CM', 'CL', 'CD')}
    a = np.radians(case['alpha'])
    turn = np.array([[np.cos(a), 0.0, np.sin(a)], [0.0, 1.0, 0.0], [-np.sin(a), 0.0, np.cos(a)]])      # body to stability axes

    def moment(v):                                         # Nelson's signs, stability axes
        return turn @ np.array([-d[v]['CMix'], d[v]['CMiy'], -d[v]['CMiz']])
    # a rate about a stability axis is the sum of two about body axes: p_b = p cos a - r sin a, r_b = p sin a + r cos a
    M = {v: moment(v) for v in d}
    Mp, Mr = np.cos(a) * M['p'] + np.sin(a) * M['r'], np.cos(a) * M['r'] - np.sin(a) * M['p']
    Yp, Yr = np.cos(a) * d['p']['CFiy'] + np.sin(a) * d['r']['CFiy'], np.cos(a) * d['r']['CFiy'] - np.sin(a) * d['p']['CFiy']
    out = dict(CL_alpha=d['alpha']['CLiw'], Cm_alpha=M['alpha'][1], CL_q=d['q']['CLiw'], Cm_q=M['q'][1],
               CY_beta=d['beta']['CFiwy'], Cl_beta=M['beta'][0], Cn_beta=M['beta'][2],
               CY_p=Yp, Cl_p=Mp[0], Cn_p=Mp[2], CY_r=Yr, Cl_r=Mr[0], Cn_r=Mr[2])

    def tip(v):
        wake = d[v]['CFiwz']
        return d[v]['CFiz'] / wake - 1.0 if abs(wake) > 1e-2 else 0.0
    zero = [d['beta']['CLi'], M['alpha'][0], M['alpha'][2], M['beta'][1], M['p'][1], M['r'][1], M['q'][0], M['q'][2]]
    return dict({k: float(v) for k, v in out.items()}, CL=float(base['CLiw']), Cm=float(base['CMiy']), tip_alpha=float(tip('alpha')), tip_q=float(tip('q')),
                tip_beta=float(d['beta']['CFiy'] - d['beta']['CFiwy']), zero=float(max(abs(z) for z in zero)),
                drag_beta=float(d['beta']['CDi']))


def clean(run, sideslip=True):
    '''
    Whether VSPAERO's surface and wake give the same lift in this run, and the zeros are zero. sideslip=False: without
    the rule on the drag with sideslip, which is about the lateral derivatives and not about controls (Stage 4).
    '''
    lo, hi = SET.CLEAN_STABILITY
    return lo <= run['tip_alpha'] <= hi and lo <= run['tip_q'] <= hi and run['zero'] <= SET.ZERO and (not sideslip or abs(run['drag_beta']) <= SET.DRAG_BETA)


def surface_loads(folder, case, span):
    '''
    The loads of every surface in a run at two angles: dict(tip, total, parts).
      tip      how far the lift slope of the surface is from that of the wake (relative)
      total    CL_alpha, CZ_alpha and Cm_alpha of the aircraft
      parts    {surface: dict(CL, CD, CZ, Cm: at both angles, x: [m] where its lift acts)}
    Coefficients on the aircraft's area and chord, moments about the CG of the case. Cm and
    x are without the moment of the chordwise force at its height: ADAPTS adds that itself.
    '''
    R = ref(case)
    k = span / R['b']
    P, a = polar(folder), None
    parts_, order = {}, parts(case)
    a = [np.radians(p['AoA']) for p in P]
    for p, q in zip(P, raw_strips(folder)):
        w, i = q['dArea'] / (k * k * R['S']), 0
        for n, s in order:                                 # (the strips come surface by surface)
            j = slice(i, i + STRIPS[s['kind']] * (1 if s['kind'] == 'vtail' else 2))
            i = j.stop
            CX, CZ = (float(np.sum(q[c][j] * w[j])) for c in ('Cxi', 'Czi'))
            Cm = float(np.sum(q['Cmyi'][j] * w[j] * q['Chord'][j])) / k / R['c']         # (a strip's moment is on its own chord)
            Cm -= float(np.sum(q['Cxi'][j] * w[j] * (q['Zavg'][j] / k - case['cg'][2]))) / R['c']
            t = np.radians(p['AoA'])
            parts_.setdefault(n, []).append(dict(CL=CZ * np.cos(t) - CX * np.sin(t), CD=CZ * np.sin(t) + CX * np.cos(t), CZ=CZ, Cm=Cm))
        if i != w.size:
            raise RuntimeError('%s: VSPAERO made %d strips, not %d' % (case['name'], w.size, i))
    h = a[1] - a[0]

    def slope(q):
        return (P[1][q] - P[0][q]) / h
    out = {n: {q: [float(x[q]) for x in v] for q in v[0]} for n, v in parts_.items()}
    for v in out.values():
        dz = v['CZ'][1] - v['CZ'][0]
        v['x'] = case['cg'][0] - (v['Cm'][1] - v['Cm'][0]) / dz * R['c'] if abs(dz) > 1e-6 else None
    return dict(tip=slope('CLi') / slope('CLiw') - 1.0, total=dict(CL_alpha=slope('CLi'), CZ_alpha=slope('CFiz'), Cm_alpha=slope('CMiy')),
                alphas=a, parts=out)

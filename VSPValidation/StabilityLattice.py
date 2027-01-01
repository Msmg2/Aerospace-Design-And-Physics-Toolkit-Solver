'''
Stages 3 and 5: who is right, VSPAERO or the formulas of ADAPTS? A second lattice for the stability
derivatives, without OpenVSP.

    python StabilityLattice.py     every aircraft of Stage 3 and every condition of Stage 5, with every
                                   airfoil; writes results/stability_lattice.json, in about two minutes

ADAPTS solves the flow around a wing with its vortex lattice, but takes the stability derivatives from
formulas and charts. Here the whole aircraft is solved with the same vortex segments
(Wing.VortexLattice). Where the result is VSPAERO's, a gap comes from the formula.

derivatives(case, m)     the thirteen derivatives of AircraftRun.NAMES, in ADAPTS's axes and signs
by_method()              what ADAPTS's own choice of wing method does to the stability of the template
run(say)                 all cases, and the modes and levels of Stage 5 with these derivatives (as
                         Stage 5 does with VSPAERO's); the tables are made by LatticeReport.py

* vortex rings on OpenVSP's panels, which follow the camber line; front side at a quarter of a panel,
  control point at three quarters
* the wake leaves the trailing edge along the wind, also in sideslip. This matters: with a wake straight
  back the dihedral effect of a wing with lift is far off
* force: density x circulation x (air velocity x vortex) on every segment on a surface, with the
  velocity all the vortices and the rotation make there
* flat plates without thickness at Mach 0, no friction, no fuselage, like VSPAERO here (its Mach
  number is 0.06). So it shows whether a formula fits the flow it stands for, not what a real aircraft does

Overview in VSPValidation.py.
'''
import contextlib
import datetime
import io
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import AdaptsRun                                           # noqa: F401  (puts ADAPTS's Aerodynamics folder on the path)
import VspGuard
import VspSettings as SET
from AircraftCases import ALL, CHORDWISE, STRIPS, parts, ref
from AircraftRun import NAMES
from NacaSections import line
from Wing.VortexLattice import _segment

NAME = 'stability_lattice'
STEP, SIDE = 1e-3, 1e-2                                    # [rad] steps of the angle of attack and the rates, and of the sideslip
FAR, TOL = 1e4, 1e-9                                       # [m] length of the wake; no velocity on the line of a segment itself


# ------------------------------------------------------------------------------
# One aircraft
# ------------------------------------------------------------------------------
def _surface(s, m):
    '''dict(N: the corners of the rings (m + 1 rows, the last at the trailing edge), P: control points, n: normals)'''
    strips, fin = STRIPS[s['kind']], s['kind'] == 'vtail'
    f = np.linspace(0.0 if fin else -1.0, 1.0, strips * (1 if fin else 2) + 1)      # strip edges, parts of the half span
    x, z = line(s['airfoil'], m)
    u = np.abs(f)
    c, x0, z0 = (s[k][0] + u * (s[k][1] - s[k][0]) for k in ('c', 'x_le', 'z'))
    across, up = f * s['y'][1], z0 + z[:, None] * c        # (along the span; height)
    E = np.stack([s['at'][0] + x0 + x[:, None] * c, up if fin else np.broadcast_to(across, up.shape), s['at'][1] + (across + 0.0 * up if fin else up)], axis=-1)
    N = np.concatenate([E[:-1] + 0.25 * np.diff(E, axis=0), E[-1:]])
    Q = E[:-1] + 0.75 * np.diff(E, axis=0)
    n = np.cross(E[1:, 1:] - E[:-1, :-1], E[:-1, 1:] - E[1:, :-1])                   # (the diagonals of a panel)
    return dict(N=N, P=0.5 * (Q[:, 1:] + Q[:, :-1]), n=n / np.linalg.norm(n, axis=-1)[..., None])


def _velocity(at, S, wind):
    '''Velocity at the points from every ring of strength 1, those at the trailing edge with their wake: (points, rings, 3).'''
    out = []
    for s in S:
        a, b, d, c = (q.reshape(-1, 3) for q in (s['N'][:-1, :-1], s['N'][:-1, 1:], s['N'][1:, :-1], s['N'][1:, 1:]))
        v = _segment(at, a, b, TOL) + _segment(at, b, c, TOL) + _segment(at, d, a, TOL)
        k = s['N'].shape[1] - 1                            # (the last row: open at the back, with its wake)
        v[:, :-k] += _segment(at, c[:-k], d[:-k], TOL)
        v[:, -k:] += _segment(at, c[-k:], c[-k:] + FAR * wind, TOL) + _segment(at, d[-k:] + FAR * wind, d[-k:], TOL)
        out.append(v)
    return np.concatenate(out, axis=1)


def _segments(S):
    '''the segments on the surfaces: middle, vector, and the matrix that turns ring strengths into theirs'''
    middle, vector, turn, i, total = [], [], [], 0, sum(s['P'].shape[0] * s['P'].shape[1] for s in S)
    for s in S:
        N, (m, k) = s['N'], s['P'].shape[:2]
        ring = i + np.arange(m * k).reshape(m, k)
        i += m * k
        for a, b, plus, minus in ((N[:-1, :-1], N[:-1, 1:], ring, np.vstack([np.full((1, k), -1), ring[:-1]])),      # along the span
                                  (N[:-1], N[1:], np.hstack([np.full((m, 1), -1), ring]), np.hstack([ring, np.full((m, 1), -1)]))):      # along the chord
            middle.append(0.5 * (a + b).reshape(-1, 3))
            vector.append((b - a).reshape(-1, 3))
            t = np.zeros((plus.size, total + 1))           # (the last column stands for "no ring")
            t[np.arange(plus.size), plus.ravel()] += 1.0
            t[np.arange(plus.size), minus.ravel()] -= 1.0
            turn.append(t[:, :-1])
    return np.concatenate(middle), np.concatenate(vector), np.concatenate(turn)


def derivatives(case, m=CHORDWISE):
    '''{name: value} per rad, rates as pb/2V, qc/2V and rb/2V; m: chordwise panels'''
    R, S = ref(case), [_surface(s, m) for _, s in parts(case)]
    cg, size = np.asarray(case['cg'], dtype=float), np.array([R['b'], R['c'], R['b']])
    P, n = (np.concatenate([s[k].reshape(-1, 3) for s in S]) for k in ('P', 'n'))
    at, vector, turn = _segments(S)
    a0 = np.radians(case['alpha'])
    c0, s0 = np.cos(a0), np.sin(a0)
    # the rotations in the axes of the aircraft (x back, y right, z up): roll and yaw about the stability axes
    axis = dict(p=-2.0 / R['b'] * np.array([c0, 0.0, s0]), q=2.0 / R['c'] * np.array([0.0, 1.0, 0.0]), r=2.0 / R['b'] * np.array([s0, 0.0, -c0]))

    def air(alpha, beta):
        return np.array([np.cos(alpha) * np.cos(beta), -np.sin(beta), np.sin(alpha) * np.cos(beta)])

    def lattice(beta):
        w = air(a0, beta)
        return np.einsum('ijk,ik->ij', _velocity(P, S, w), n), np.concatenate([_velocity(p, S, w) for p in np.array_split(at, 4)])

    def loads(L, alpha=a0, beta=0.0, **rate):
        turning = sum(v * axis[k] for k, v in rate.items()) if rate else np.zeros(3)

        def flow(x):
            return air(alpha, beta) - np.cross(turning, x - cg)
        G = np.linalg.solve(L[0], -np.einsum('ik,ik->i', n, flow(P)))
        F = 2.0 * np.cross(flow(at) + np.einsum('ijk,j->ik', L[1], G), (turn @ G)[:, None] * vector) / R['S']
        f, M = F.sum(axis=0), np.cross(at - cg, F).sum(axis=0) / size
        return dict(CL=f[2] * np.cos(alpha) - f[0] * np.sin(alpha), CY=f[1], Cl=-M[0] * c0 - M[2] * s0, Cm=M[1], Cn=-M[2] * c0 + M[0] * s0)      # (Nelson's signs)

    def slope(name, up, down, step):
        return {'%s_%s' % (k, name): float((up[k] - down[k]) / (2.0 * step)) for k in up}
    L = lattice(0.0)
    out = slope('alpha', loads(L, alpha=a0 + STEP), loads(L, alpha=a0 - STEP), STEP)
    for k in axis:
        out.update(slope(k, loads(L, **{k: STEP}), loads(L, **{k: -STEP}), STEP))
    side = loads(lattice(SIDE), beta=SIDE)                 # (the other side is the mirror image)
    out.update({k + '_beta': float(side[k] / SIDE) for k in ('CY', 'Cl', 'Cn')})
    return {q: out[q] for q in NAMES}


# ------------------------------------------------------------------------------
# All of them
# ------------------------------------------------------------------------------
def many(cases):
    '''derivatives(case) of every case, in processes with one thread each'''
    for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[k] = '1'                                # (read by the new processes)
    with ProcessPoolExecutor(SET.WORKERS, initializer=VspGuard.step_back) as pool:
        return list(pool.map(derivatives, cases))


def by_method():
    '''[dict(method, tail, fin: lift slope per rad, Cn_beta, SM)] of the lift + cruise template; the first is the default (WING-6)'''
    import EffectStage                                     # noqa: F401  (puts Main on the path)
    import Main
    out = []
    for method in ('lifting_line', 'semi_empirical', 'vlm'):
        ac = Main.upgrade(Main.template('lift_cruise'))
        ac['solvers'] = dict(ac.get('solvers') or {}, aero=method)
        with contextlib.redirect_stdout(io.StringIO()):
            r = Main.run_stability(ac, dict(Main.FLIGHT))
        slope = {p['group']: p['a'] for p in r['model']['panels']}
        out.append(dict(method=method, tail=slope['htail'], fin=slope['vtail'], Cn_beta=float(r['static']['derivatives']['Cn_beta']['total']), SM=float(r['static']['SM'])))
    assert out[0]['method'] == Main.SOLVERS['aero']
    return out


def run(say=print):
    '''
    dict(date, seconds, results: [dict(case, airfoil, values)], modes: [dict(condition, airfoil, values, numbers, levels)],
    dihedral: [dict(wing, airfoil, above, Cl_beta)], the wings of DihedralStudy.py, methods: by_method())
    '''
    import DihedralStudy
    import EffectStage as EFFECT                           # (it reads the templates of ADAPTS: not in the pool's processes)
    import ModeCases
    t = time.time()
    own = [EFFECT.ours(c) for c in ModeCases.ALL]
    say('  %d trims in ADAPTS done' % len(own))
    done = many(ALL + [o['case'] for o in own])
    say('  %d aircraft solved in %.0f s' % (len(done), time.time() - t))
    modes = []
    for c, o, d in zip(ModeCases.ALL, own, done[len(ALL):]):
        gap = dict({q: d[q] - o['plain'][q] for q in NAMES}, **{q: 0.0 for q in EFFECT.CONTROL})
        x = EFFECT.outcome(o['model'], EFFECT.swapped(o['static'], gap))
        modes.append(dict(condition=c['condition'], airfoil=c['airfoil'], values=d, numbers=x['numbers'], levels=[[*k, v] for k, v in EFFECT.levels(x).items()]))
    study = [dict(wing=w, airfoil=a, above=up, Cl_beta=derivatives(DihedralStudy.case(w, a, up))['Cl_beta']) for w, a, up in DihedralStudy.CASES]
    return dict(date=datetime.date.today().isoformat(), seconds=time.time() - t, panels=CHORDWISE, dihedral=study, methods=by_method(),
                results=[dict(case=c['case'], airfoil=c['airfoil'], values=d) for c, d in zip(ALL, done)], modes=modes)


if __name__ == '__main__':
    data = run()
    with open(os.path.join(SET.RESULTS, NAME + '.json'), 'w', encoding='utf-8') as file:
        json.dump(data, file, indent=1)

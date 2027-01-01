'''
A vortex lattice of a propeller or rotor with its wake: the second opinion on VSPAERO, as
ControlLattice.py is for the controls.

ADAPTS's blade element method and VSPAERO differ by 10 % and more, so a third calculation has to
say which one is off. This one shares nothing with either of them but the shape of the blade.

numbers(case, ...)    dict(kT, kP, x, dkT, tip: path of the tip filament, move: how far the wake still moved)
many(jobs)            several of them at the same time, each in a process of its own; jobs: [(case, options)]

* the blade: strips x panels on OpenVSP's camber line, vortices at 1/4 and control points at 3/4 of a
  panel; its trailing vortices follow the blade to the trailing edge
* the wake: every trailing vortex moves with the air and with the velocity of all vortices, in
  steps of 360 / steps degrees. After some turns it goes on as a helix. It is found by
  repetition: loads, velocities, new wake, until it stays where it is
    wake 'fixed radius'   it moves along the axis only: the model of VSPAERO's steady mode
    wake 'free'           it contracts as well
    wake 'measured'       it is laid where Caradonna and Tung measured it (RotorCases.WAKE): the vortices outboard
                          of the largest circulation go into the tip vortex, the others lie on the inner sheet of
                          Landgrebe's formula
* the force: circulation x air velocity at every vortex of the blade

Lengths in tip radii, speeds in tip speeds, density 1.

Overview in VSPValidation.py.
'''
import math
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import VspGuard
import VspSettings as SET
from NacaSections import line
from RotorCases import BLADES, WAKE, WAKE_AGE

CORE = 0.02                                                # core radius of the wake vortices; VSPAERO's is the same
ROLL_UP = 45.0                                             # [deg] age at which the tip vortex is rolled up ('measured')
FAR_STEP = math.pi / 6.0                                   # [rad] step of the helix behind the last turn
CHUNK = 4                                                  # points at a time: the arrays stay in the processor's cache (160 take 20 times as long)


def _velocity(P, A, B, G, core):
    '''
    Velocity at the points P (n, 3) of the straight vortices A -> B (m, 3) of the strengths G; with G None that of
    every vortex with unit strength (n, m, 3).
    '''
    AB = B - A
    grow = core ** 2 * np.einsum('ij,ij->i', AB, AB) + 1e-30
    out = []
    for i in range(0, len(P), CHUNK):
        ax, ay, az = np.moveaxis(P[i:i + CHUNK, None, :] - A[None], -1, 0)
        bx, by, bz = ax - AB[:, 0], ay - AB[:, 1], az - AB[:, 2]
        cx, cy, cz = ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx
        ra, rb = np.sqrt(ax * ax + ay * ay + az * az) + 1e-30, np.sqrt(bx * bx + by * by + bz * bz) + 1e-30
        k = (AB[:, 0] * (ax / ra - bx / rb) + AB[:, 1] * (ay / ra - by / rb) + AB[:, 2] * (az / ra - bz / rb)) \
            / (4.0 * math.pi * (cx * cx + cy * cy + cz * cz + grow))
        if G is None:
            out.append(np.stack([k * cx, k * cy, k * cz], axis=-1))
        else:
            k = k * G
            out.append(np.stack([np.sum(k * c, axis=1) for c in (cx, cy, cz)], axis=-1))
    return np.concatenate(out)


def _turn(X, a):
    '''X turned about the axis by a, the way the wake lies behind the blade'''
    c, s = np.cos(a), np.sin(a)
    return np.stack([X[..., 0], c * X[..., 1] - s * X[..., 2], s * X[..., 1] + c * X[..., 2]], axis=-1)


def _blade(b, pitch, airfoil, strips, panels):
    '''corners (panels + 1, strips + 1, 3) of the blade along +y; x along the axis, the way the air goes'''
    x0 = b['rcut'] / b['R']
    r = np.linspace(x0, 1.0, strips + 1)
    s = (r - x0) / (1.0 - x0)
    c, t = b['c'] / b['R'] * (1.0 - (1.0 - b['tap']) * s), np.radians(pitch + b['twist'] * s)
    xi, up = (v[:, None] for v in line(airfoil, panels))
    return np.stack([c * ((xi - 0.25) * np.sin(t) - up * np.cos(t)), np.broadcast_to(r, (panels + 1, strips + 1)), c * ((xi - 0.25) * np.cos(t) + up * np.sin(t))], axis=-1)


def _measured_wake(te, ages, w, edge):
    '''the wake 'measured' (see above); te: trailing edge, w: an entry of WAKE, edge: radius of the largest circulation'''
    deg, k = np.degrees(ages), math.sqrt(w['CT'] / 2.0)
    last = (w['z'][-1] - w['z'][-2]) / (WAKE_AGE[-1] - WAKE_AGE[-2])
    zt = np.interp(deg, WAKE_AGE, w['z']) + last * np.maximum(deg - WAKE_AGE[-1], 0.0)
    rt = np.interp(deg, WAKE_AGE, w['r'])
    outer = k * np.where(ages < math.pi, 2.2 * ages, 2.2 * math.pi + 2.7 * (ages - math.pi))      # Landgrebe's sheet at the tip
    inner = k * 5.73 / 128.0 * 18.0 * np.maximum(ages - 0.5 * math.pi, 0.0)                       # and at the axis, blade without twist
    r0, a0 = np.hypot(te[:, 1], te[:, 2]), np.arctan2(te[:, 2], te[:, 1])
    roll = np.clip(deg / ROLL_UP, 0.0, 1.0)[:, None]
    tip = r0 >= edge
    r = np.where(tip, r0 + roll * (rt[:, None] - r0), r0 * rt[:, None])
    z = np.where(tip, zt[:, None], inner[:, None] + (outer - inner)[:, None] * r0)
    p = a0 + ages[:, None]
    return np.stack([te[:, 0] + z, r * np.cos(p), r * np.sin(p)], axis=-1)


def numbers(case, wake='fixed radius', blade=None, strips=12, panels=8, steps=20, turns=5, far=10, relax=0.4, most=30, still=2e-4):
    '''
    blade: other values of the blade, e.g. dict(c=...); steps per turn, turns of the wake that is found, turns of the
    helix behind it; relax: the part of a move that is made; most: repetitions; still: the wake has settled when it moves less.
    '''
    b = dict(BLADES[case['blade']], **(blade or {}))
    N, m, n, core = b['N'], panels, strips, CORE
    along = case['V'] / (b['rpm'] * math.pi / 30.0 * b['R'])
    M = _blade(b, case['pitch'], case['airfoil'], n, m)
    Q = M[:-1] + 0.25 * (M[1:] - M[:-1])                   # the bound vortices (m, n + 1, 3)
    P = M[:-1] + 0.75 * (M[1:] - M[:-1])
    P = 0.5 * (P[:, 1:] + P[:, :-1]).reshape(m * n, 3)     # control points
    up = np.cross(Q[:, 1:] - Q[:, :-1], M[1:, 1:] + M[1:, :-1] - M[:-1, 1:] - M[:-1, :-1]).reshape(m * n, 3)
    up /= np.linalg.norm(up, axis=1)[:, None]
    te, end = M[-1], np.concatenate([Q[1:], M[-1:]])       # Q -> end: the trailing vortices on the blade
    turned = [2.0 * math.pi * k / N for k in range(N)]
    d, K = 2.0 * math.pi / steps, steps * turns
    ages = np.arange(K + 1) * d
    middle = 0.5 * (M[0, 1:, 1] + M[0, :-1, 1])

    def air(X):
        return np.stack([np.full(len(X), along), -X[:, 2], X[:, 1]], axis=-1)

    def whole(X):
        '''the wake and the helix that continues it, with the pitch and the radius of its last turn'''
        pitch = (X[-1, :, 0] - X[-1 - steps, :, 0]) / (2.0 * math.pi)
        r = np.mean(np.hypot(X[-steps:, :, 1], X[-steps:, :, 2]), axis=0)
        a0, a = np.arctan2(X[-1, :, 2], X[-1, :, 1]), np.arange(1, 12 * far + 1)[:, None] * FAR_STEP
        return np.concatenate([X, np.stack([X[-1, :, 0] + pitch * a, r * np.cos(a0 + a), r * np.sin(a0 + a)], axis=-1)])

    def influence(at, W):
        '''velocity at the points of every panel's vortex with unit strength (points, m, n, 3)'''
        out = 0.0
        for t in turned:
            p = _turn(at, -t)
            bound = _velocity(p, Q[:, :-1].reshape(-1, 3), Q[:, 1:].reshape(-1, 3), None, 1e-6).reshape(-1, m, n, 3)
            legs = _velocity(p, Q.reshape(-1, 3), end.reshape(-1, 3), None, 1e-6).reshape(-1, m, n + 1, 3)
            legs = np.cumsum(legs[:, ::-1], axis=1)[:, ::-1]
            behind = np.concatenate([_velocity(q, W[:-1].reshape(-1, 3), W[1:].reshape(-1, 3), None, core).reshape(len(q), -1, n + 1, 3).sum(axis=1)
                                     for q in np.array_split(p, max(1, len(p) // 24))])
            legs = legs + behind[:, None]
            out = out + _turn(bound + legs[:, :, 1:] - legs[:, :, :-1], t)
        return out

    def trailing(G):
        '''strength of the trailing vortices (they gather what the panels before them leave behind)'''
        g, zero = np.cumsum(G, axis=0), np.zeros((m, 1))
        return np.hstack([zero, g]) - np.hstack([g, zero])

    def circulation(W):
        A = np.einsum('ijkl,il->ijk', influence(P, W), up).reshape(m * n, m * n)
        return np.linalg.solve(A, -np.einsum('ij,ij->i', air(P), up)).reshape(m, n)

    if wake == 'measured':
        w, edge = WAKE[int(round(case['pitch']))], 0.85
        for _ in range(3):                                 # (where the circulation is largest follows from the wake)
            X = _measured_wake(te, ages, w, edge)
            G = circulation(whole(X))
            edge = float(middle[np.argmax(G.sum(axis=0))])
        move = 0.0
    else:
        X = np.stack([_turn(te + np.array([along + 0.05 * (0.5 if a < math.pi else 1.0), 0.0, 0.0]) * a, a) for a in ages])
        for _ in range(most):
            W = whole(X)
            G = circulation(W)
            A = np.concatenate([W[:-1].reshape(-1, 3), Q[:, :-1].reshape(-1, 3), Q.reshape(-1, 3)])
            B = np.concatenate([W[1:].reshape(-1, 3), Q[:, 1:].reshape(-1, 3), end.reshape(-1, 3)])
            leave = trailing(G)
            strength = np.concatenate([np.broadcast_to(leave[-1], (len(W) - 1, n + 1)).ravel(), G.ravel(), leave.ravel()])
            v = sum(_turn(_velocity(_turn(X.reshape(-1, 3), -t), A, B, strength, core), t) for t in turned).reshape(X.shape)
            if wake == 'fixed radius':
                v = v * np.array([1.0, 0.0, 0.0])
            new = [te]
            for k in range(K):                             # from node to node: turned on, and moved with the mean velocity
                new.append(_turn(new[-1], d) + d * (0.5 * (_turn(v[k], d) + v[k + 1]) + np.array([along, 0.0, 0.0])))
            new = np.stack(new)
            move = float(np.sqrt(np.mean((new - X)[:2 * steps] ** 2)))
            X = X + relax * (new - X)
            if move < still:
                break
        G = circulation(whole(X))

    at = np.concatenate([0.5 * (Q[:, 1:] + Q[:, :-1]).reshape(-1, 3), 0.5 * (Q + end).reshape(-1, 3)])
    vortex = np.concatenate([(G[..., None] * (Q[:, 1:] - Q[:, :-1])).reshape(-1, 3), (trailing(G)[..., None] * (end - Q)).reshape(-1, 3)])
    F = np.cross(np.einsum('ijkl,jk->il', influence(at, whole(X)), G) + air(at), vortex)
    CT, CP = -N / math.pi * np.sum(F[:, 0]), N / math.pi * np.sum(F[:, 2] * at[:, 1] - F[:, 1] * at[:, 2])
    along_blade = -N / math.pi * F[:m * n, 0].reshape(m, n).sum(axis=0) / np.diff(M[0, :, 1])
    r = np.hypot(X[:, -1, 1], X[:, -1, 2])
    return dict(kT=float(CT * math.pi ** 3 / 4.0), kP=float(CP * math.pi ** 4 / 4.0), x=middle.tolist(), dkT=(along_blade * math.pi ** 3 / 4.0).tolist(), move=move,
                settled=bool(move < still), tip=[np.degrees(ages).tolist(), (X[:, -1, 0] - te[-1, 0]).tolist(), r.tolist()])


def _one(job):
    return numbers(job[0], **job[1])


def many(jobs):
    '''numbers(case, **options) of every job, in processes with one thread each'''
    for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[k] = '1'                                # (read by the new processes)
    with ProcessPoolExecutor(min(SET.WORKERS, len(jobs)), initializer=VspGuard.step_back) as pool:
        return list(pool.map(_one, jobs))


if __name__ == '__main__':
    from RotorCases import MEASURED, find, merit
    base = find('propeller', V=15.0)
    todo = [('fixed radius', base, {}), ('free', base, dict(wake='free')), ('chord / 8', base, dict(blade=dict(c=0.005)))] \
        + [('measured %d deg' % p, find('measured', pitch=p), dict(wake='measured', turns=4)) for p in MEASURED]
    for (name, c, o), r in zip(todo, many([(c, o) for _, c, o in todo])):
        print('%-18s kT %.5f kP %.5f merit %.3f move %.5f' % (name, r['kT'], r['kP'], merit(r['kT'], r['kP']), r['move']))

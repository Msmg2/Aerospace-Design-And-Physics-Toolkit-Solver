'''
The modes of the hover model: found block by block, named by what moves, with
Padfield's approximations.

blocks(A, scale, tol)
    Near hover the motions often do not affect each other at all (heave, yaw,
    pitch with surge, roll with sway). The states are split into the groups
    that do, so that two motions with nearly the same roots (pitch and roll of
    a quadcopter) are not mixed at random by the eigenvalue routine.
hover_modes(A, v_ref)
    One mode per complex pair or real root (Modes.modes of every block), with
    its numbers and its shape in du/v, dv/v, dw/v (v = v_ref, the hover induced
    velocity) and the angles dphi, dtheta, dpsi = dr / lambda; fastest first in
    every family
Names: the family whose states take the largest part in the mode, by the
    participation factors |V_ik W_ki| (right times left eigenvector: they do not
    depend on the units and add up to about 1),
        heave (w)   pitch (u, q, theta)   roll (v, p, phi)   yaw (r)
    and "oscillation" for a pair, "subsidence" or "divergence" for a real root.
    The pitch and roll oscillations are the hover "phugoids".
approximations(A)
    Padfield, Helicopter Flight Dynamics (2nd ed.), Section 4.3.2:
        pitch oscillation   lambda^2 - (Xu + g Mu / Mq^2) lambda - g Mu / Mq = 0
                            (eq. 4.130)
        pitch subsidence    Mq      heave   Zw   (Table 4.5)
    and the same for roll with Yv, -Lv, Lp, and Nr for yaw.

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import G
from DynamicAnalysis.Modes import modes as find_modes

FAMILIES = ('heave', 'pitch', 'roll', 'yaw')
MEMBERS = {'heave': (2,), 'pitch': (0, 4, 7), 'roll': (1, 3, 6), 'yaw': (5,)}      # their states
LONG_FAMILIES = ('heave', 'pitch')
LABELS = ('Δu/v', 'Δv/v', 'Δw/v', 'Δφ', 'Δθ', 'Δψ')


def blocks(A, scale, tol=1e-6):
    '''the groups of states that affect each other: [[index]]; scale: a typical size of every state'''
    n = len(A)
    S = np.abs(A) * scale[None, :] / scale[:, None]
    linked = S > tol * np.max(S)
    left, out = set(range(n)), []
    while left:
        group, todo = set(), [min(left)]
        while todo:
            i = todo.pop()
            if i in group:
                continue
            group.add(i)
            todo += [j for j in left if (linked[i, j] or linked[j, i]) and j not in group]
        left -= group
        out.append(sorted(group))
    return out


def _display(index, v_ref):
    def display(v, lam):
        x = np.zeros(8, dtype=complex)
        x[index] = v
        yaw = x[5] / lam if abs(lam) > 1e-9 else x[5]
        return dict(zip(LABELS, (x[0] / v_ref, x[1] / v_ref, x[2] / v_ref, x[6], x[7], yaw)))
    return display


def _participation(dec, k, index):
    '''the share of every family in mode k of a block's decomposition'''
    p = np.zeros(8)
    p[index] = np.abs(dec['V'][:, k] * dec['W'][k, :])
    return {fam: float(np.sum(p[list(states)]) / np.sum(p)) for fam, states in MEMBERS.items()}


def hover_modes(A, v_ref):
    '''See the module notes. [dict(name, family, lam, pair, states, vector (8,), shape, numbers ...)]'''
    scale = np.array([v_ref] * 3 + [1.0] * 5)
    found = []
    for index in blocks(A, scale):
        if len(index) == 1 and index[0] in (6, 7):        # (an angle nothing acts on)
            continue
        block, dec = find_modes(A[np.ix_(index, index)], _display(index, v_ref))
        for m in block:
            vec = np.zeros(8, dtype=complex)
            vec[index] = m['vector']
            share = _participation(dec, m['index'], index)
            m.update(vector=vec, states=index, share=share, family=max(share, key=share.get))
            found.append(m)
    found.sort(key=lambda m: (FAMILIES.index(m['family']), -m['omega_n']))
    seen = {}
    for m in found:
        kind = 'oscillation' if m['pair'] else ('subsidence' if m['sigma'] < 0 else 'divergence')
        name = '%s %s' % (m['family'], kind)
        seen[name] = seen.get(name, 0) + 1
        m['name'] = name if seen[name] == 1 else '%s %d' % (name, seen[name])
    return found


def _quadratic(damping, stiffness):
    '''roots of lambda^2 + damping lambda + stiffness, the upper member first'''
    r = np.roots([1.0, damping, stiffness])
    return [complex(x) for x in sorted(r, key=lambda x: (-x.imag, x.real))]


def approximations(A):
    '''{mode name: [approximate roots]} from the entries of A (see the module notes)'''
    Xu, Mu, Mq, Yv, Lv, Lp = A[0, 0], A[4, 0], A[4, 4], A[1, 1], A[3, 1], A[3, 3]
    out = {'heave subsidence': [complex(A[2, 2])], 'yaw subsidence': [complex(A[5, 5])]}
    for fam, X, M, D in (('pitch', Xu, Mu, Mq), ('roll', Yv, -Lv, Lp)):
        out['%s subsidence' % fam] = [complex(D)]
        if D != 0:
            out['%s oscillation' % fam] = _quadratic(-(X + G * M / D ** 2), -G * M / D)
    return out

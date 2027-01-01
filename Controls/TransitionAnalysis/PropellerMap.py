'''
The propellers in forward flight, from standstill to the highest speed: power,
largest thrust and the change of the thrust with the speed.

PropellerMap(groups, V_max, air)
    groups: [dict(name, count, W [rad/s], model, blade)], the propulsion groups;
    every propeller gives the same thrust
    .power(T, V)      shaft power [W] of all propellers at the total thrust T [N]
    .largest(V)       the largest total thrust [N] over the collective
    .full(V, limits)  thrust and shaft power at full power, at most the largest power of the
                      motors (Design/Performance/Thrust.py)
    .slope(T, V)      d(thrust of one propeller) / dV [N s/m] at the collective that
                      gives T: the thrust falls as the aircraft speeds up
A propeller that gives no thrust is stopped: no power.

Thrust and power come from the design-mode BEM model of the group (axial flow at
the flight speed, its rpm held) on a grid of speeds (D_V) and collectives (THETAS),
interpolated with cubics. The row of a speed is computed when it is first needed.

Overview in AircraftStability.py.
'''
import warnings

import numpy as np

import BEM
from TransitionAnalysis.RotorMap import _lagrange

D_THETA, D_V = 2.0, 3.0                           # deg, m/s
THETAS = np.arange(2.0, 48.1, D_THETA)


class PropellerMap:
    '''See the module notes.'''

    def __init__(self, groups, V_max, air):
        self.groups, self.rho0 = groups, air[0]
        self.count = sum(g['count'] for g in groups)
        self.V = np.arange(0.0, V_max + 3.0 * D_V + 1e-9, D_V)
        self.air = tuple(air)
        shape = (self.V.size, THETAS.size)
        self.tables = [(np.full(shape, np.nan), np.full(shape, np.nan)) for _ in groups]
        self.have = np.zeros(self.V.size, dtype=bool)

    def _fill(self, i):
        '''compute the row of the speed V[i]'''
        self.have[i] = True
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            for g, (T, P) in zip(self.groups, self.tables):
                for j, th in enumerate(THETAS):
                    r = BEM.Design(g['model'], g['W'], th, V=self.V[i], rho=self.air[0], a_sound=self.air[1],
                                   mu_air=self.air[2], **g['blade'])
                    T[i, j], P[i, j] = r['T'], r['P']

    def _rows(self, V):
        '''[(thrust, power over THETAS)] of every group at the speed V'''
        x = V / D_V
        i = int(np.clip(np.floor(x), 0, self.V.size - 3))
        if i == 0:                                # (the first cell: a cubic through the first four speeds)
            w, rows = _lagrange(np.array([x - 1.0]))[0], slice(0, 4)
        else:
            w, rows = _lagrange(np.array([x - i]))[0], slice(i - 1, i + 3)
        for k in range(rows.start, rows.stop):
            if not self.have[k]:
                self._fill(k)
        return [(w @ T[rows], w @ P[rows]) for T, P in self.tables]

    def _theta(self, T_row, T, top=None):
        '''
        the collective [deg] on the rising part of the thrust curve that gives T, or None (the same for
        a row of powers, up to the node top)
        '''
        top = int(np.nanargmax(T_row)) if top is None else top
        above = np.nonzero(T_row[:top + 1] >= T)[0]
        if above.size == 0:
            return None
        i = int(above[0])
        if i == 0:
            return float(THETAS[0])
        lo, hi = max(i - 2, 0), min(i + 2, THETAS.size)
        nodes, vals = THETAS[lo:hi], T_row[lo:hi] - T
        th = np.interp(0.0, vals[i - 1 - lo:i + 1 - lo], nodes[i - 1 - lo:i + 1 - lo])
        for _ in range(8):                        # Newton on the cubic through the four nodes
            f, d = _poly(nodes, vals, th)
            if d <= 0:
                break
            step = f / d
            th = float(np.clip(th - step, THETAS[i - 1], THETAS[i]))
            if abs(step) < 1e-10:
                break
        return float(th)

    def _at(self, row, th):
        i = int(np.clip(np.floor((th - THETAS[0]) / D_THETA), 1, THETAS.size - 3))
        return float(_poly(THETAS[i - 1:i + 3], row[i - 1:i + 3], th)[0])

    def largest(self, V, rho=None):
        return sum(g['count'] * float(np.nanmax(T)) for g, (T, _) in zip(self.groups, self._rows(V))) * self._k(rho)

    def full(self, V, limits=None, rho=None):
        '''
        (thrust [N], shaft power [W], limited) of all propellers at full power: the largest
        thrust over the collective or, where one propeller would then take more than its
        group's entry of limits ({name: shaft power [W] or None}), the thrust at that power
        (limited is True)
        '''
        k, T_all, P_all, limited = self._k(rho), 0.0, 0.0, False
        for g, (T_row, P_row) in zip(self.groups, self._rows(V)):
            top = int(np.nanargmax(T_row))
            T, P, most = T_row[top], P_row[top], (limits or {}).get(g['name'])
            if most is not None and k * P > most:
                T, P, limited = self._at_power(T_row, P_row, top, most / k), most / k, True
            if T <= 0:                            # (too fast for this propeller: it is stopped)
                continue
            T_all, P_all = T_all + g['count'] * k * T, P_all + g['count'] * k * P
        return float(T_all), float(P_all), limited

    def _at_power(self, T_row, P_row, top, P):
        '''the thrust at the power P, on the collectives up to that of the largest thrust (node top)'''
        if P_row[0] >= P:                         # (more than P even at the lowest collective)
            return 0.0
        return self._at(T_row, self._theta(P_row, P, top))

    def _k(self, rho):
        return 1.0 if rho is None else rho / self.rho0

    def power(self, T, V, rho=None):
        '''nan when the propellers cannot give the thrust T'''
        if T <= 1e-9:
            return 0.0
        k, out = self._k(rho), 0.0
        for g, (T_row, P_row) in zip(self.groups, self._rows(V)):
            th = self._theta(T_row, T / self.count / k)
            if th is None:
                return float('nan')
            out += g['count'] * k * self._at(P_row, th)
        return out

    def slope(self, T, V, rho=None):
        if T <= 1e-9:
            return 0.0
        k, out = self._k(rho), []
        h = 0.02 * max(V, 1.0)
        for g, (T_row, _) in zip(self.groups, self._rows(V)):
            th = self._theta(T_row, T / self.count / k)
            if th is None:                        # (out of reach: the power is kept, as in Stage 1)
                out.append(-T / self.count / max(V, 1.0) * g['count'])
                continue
            i = self.groups.index(g)
            up, down = self._at(self._rows(V + h)[i][0], th), self._at(self._rows(max(V - h, 0.0))[i][0], th)
            out.append(k * (up - down) / (h + min(h, V)) * g['count'])
        return sum(out) / self.count


def _poly(x, y, at):
    '''(value, slope) at a point of the polynomial through the points (x, y)'''
    v = d = 0.0
    n = len(x)
    for i in range(n):
        others = [j for j in range(n) if j != i]
        den = np.prod([x[i] - x[j] for j in others])
        fac = [at - x[j] for j in others]
        v += y[i] * np.prod(fac) / den
        d += y[i] * sum(np.prod(fac[:k] + fac[k + 1:]) for k in range(n - 1)) / den
    return float(v), float(d)

'''
Who holds the aircraft in balance during the transition: the lift rotors or the
control surfaces.

A demand is a lift L [N] and three moments m = (roll, pitch, yaw) [N m] about the
CG (Nelson's body axes). Allocation.split turns it into the thrust of every rotor and
the deflections of the ailerons, elevator and rudder, by one of three rules
(CONTROL_RULES):
    'blend'     the surfaces take the share s of every moment, which grows smoothly
                from 0 at the speed V_0 to 1 at V_1
    'rotors'    s = 0 while the lift rotors turn
    'surfaces'  s = 1: the surfaces take what their largest deflection allows
What the surfaces cannot give goes to the rotors. When a rotor would drop below
a quarter of the mean thrust, its side's excess goes the other way, to the
surfaces, as far as they can take it. Once the lift rotors are stopped the
surfaces do everything (their largest deflection is then only reported).

Allocation(rotors, airframe, rule, V_0, V_1)
    .share(V)                       s
    .split(L, m, V, power, on, least)   (T (n,), surf (3,)); least: LiftRotors.least
    .command(V, power, on)          the linear version, for small commands on top
                                    of a trim: (dT/dcommand (n, 4), dsurf/dcommand
                                    (3, 4)) for the commands lift, roll, pitch, yaw

The rotors' part uses P, the smallest thrusts that make a demand (the
pseudo-inverse of the thrusts' force and moments, the torque that goes with the
thrust included, as HoverAnalysis.Stabiliser.mixer).

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import cross

CONTROL_RULES = {'blend': 'Blended with speed', 'rotors': 'Lift rotors until they stop',
                 'surfaces': 'Control surfaces first'}
FLOOR = 0.25                                      # least thrust of a rotor / the mean thrust


def smooth(t):
    '''0 to 1 with zero slope at both ends'''
    t = min(max(t, 0.0), 1.0)
    return t * t * (3.0 - 2.0 * t)


class Allocation:
    '''See the module notes.'''

    def __init__(self, rotors, airframe, rule='blend', V_0=0.0, V_1=1.0, T_each=1.0):
        if rule not in CONTROL_RULES:
            raise ValueError('Transition: the control rule must be one of %s' % ', '.join(CONTROL_RULES))
        self.rotors, self.airframe, self.rule = rotors, airframe, rule
        self.V_0, self.V_1 = float(V_0), float(V_1)
        n = rotors.n
        E = np.zeros((4, n))
        torque = 1e-6
        for i, g in enumerate(rotors.group):
            Q, dQ = rotors.groups[g].torque(T_each, rotors.air, 0.0, False)
            torque = max(torque, abs(dQ), Q / T_each)
            E[:, i] = [-rotors.a[i, 2], *(cross(rotors.r[i], rotors.a[i]) - rotors.s[i] * dQ * rotors.a[i])]
        size = np.array([1.0, rotors.arm, rotors.arm, torque])
        self.P = np.linalg.pinv(E / size[:, None], rcond=1e-6) / size[None, :]
        got = E @ self.P
        self.rotors_can = np.array([abs(got[j, j] - 1.0) < 1e-6 and all(
            abs(got[i, j]) * size[j] / size[i] < 1e-6 for i in range(4) if i != j) for j in range(1, 4)])
        self.P[:, 1:] *= self.rotors_can

    def share(self, V, on=True):
        '''the surfaces' share of every moment (3,)'''
        if not on:
            s = 1.0
        elif self.rule == 'blend':
            s = smooth((V - self.V_0) / max(self.V_1 - self.V_0, 1e-9))
        else:
            s = 1.0 if self.rule == 'surfaces' else 0.0
        s = np.where(self.airframe.has, s, 0.0)
        return np.where(self.rotors_can, s, self.airframe.has * 1.0) if on else s

    def _surfaces(self, m, power, clip=True):
        safe = np.where(np.abs(power) > 1e-9, power, np.inf)
        d = m / safe
        return np.clip(d, -self.airframe.d_max, self.airframe.d_max) if clip else d

    def split(self, L, m, V, power, on=True, least=0.0):
        '''See the module notes. power: the moment per rad of each surface (Airframe.power_of).'''
        if not on:
            return np.zeros(self.rotors.n), self._surfaces(m, power, clip=False)
        surf = self._surfaces(self.share(V) * m, power)
        base = self.P[:, 0] * L
        dT = self.P[:, 1:] @ (m - surf * power)
        T = base + dT
        floor = np.maximum(FLOOR * max(L, 0.0) / self.rotors.n, least)
        if self.airframe.winged and np.any(T < floor) and np.any(self.airframe.has):
            falling = dT < 0
            k = min(1.0, float(np.min(np.where(falling, np.maximum(base - floor, 0.0) / np.where(falling, -dT, 1.0), np.inf))))
            more = self._surfaces(surf * power + (1.0 - k) * (m - surf * power) * self.airframe.has, power)
            surf = more
            T = base + self.P[:, 1:] @ (m - surf * power)
        return T, surf

    def command(self, V, power, on=True):
        '''See the module notes.'''
        s = self.share(V, on)
        s = np.where(np.abs(power) > 1e-9, s, 0.0)
        surf = np.zeros((3, 4))
        surf[:, 1:] = np.diag(s / np.where(np.abs(power) > 1e-9, power, np.inf))
        T = np.zeros((self.rotors.n, 4))
        if on:
            T[:, 0] = self.P[:, 0]
            T[:, 1:] = self.P[:, 1:] * (1.0 - s)
        return T, surf

    def available(self, power, on=True):
        '''which of the commands lift, roll, pitch, yaw exist at this speed'''
        surf = self.airframe.has & (np.abs(power) > 1e-9)
        return np.concatenate([[on], (self.rotors_can | surf) if on else surf])

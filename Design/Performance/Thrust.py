'''
The thrust a design has at full power.

Propulsion(pmap, limits)
    The propellers, from a PropellerMap (Controls/TransitionAnalysis/PropellerMap.py) made
    at sea level: at a fixed speed of rotation thrust and power follow the air density.
    .full(V, rho)        thrust, shaft power, and whether the motors limit them
    .needed(T, V, rho)   shaft power [W] at the thrust T [N] (nan: out of reach)
    .table(V_to, rho)    the same over the speed, for the chart
hover_thrust(rotor, air, P_max)
    the largest thrust of one lift rotor (HoverRotor) in hover
CombinedMap(*maps)
    several maps as one (the propellers' PropellerMap and the fans' EDF.FanMap): their full thrust
    added, a thrust shared in proportion to each one's full thrust at that speed

Full power is the largest thrust over the collective at the group's speed of rotation, or
less when one rotor would then take more than its largest shaft power (rotors, P_max).
'''
import numpy as np

import Aerodynamics as AE


class Propulsion:
    '''See the module notes. limits: {group: largest shaft power of one rotor [W], or None}'''

    STEP = 0.5                                    # [m/s] of table()

    def __init__(self, pmap, limits=None):
        self.map, self.limits = pmap, dict(limits or {})
        self.rho_0 = AE.ISA(0.0)[2]
        own = [self.limits.get(g['name']) for g in pmap.groups]
        # the largest power of all motors together (None: at least one group has no limit)
        self.rated = None if any(p is None for p in own) else float(sum(g['count'] * p for g, p in zip(pmap.groups, own)))
        self.any_limit = any(p is not None for p in own)
        self._tables = {}
        self.V_none = float(self.map.V[-3])       # from this speed on there is no thrust (found on the way)

    def full(self, V, rho=None):
        if V >= self.V_none:
            return dict(T=0.0, P=0.0, limited=False)
        T, P, limited = self.map.full(V, self.limits, rho)
        if T <= 0:
            self.V_none = float(V)
        return dict(T=T, P=P, limited=limited)

    def static(self):
        '''thrust [N] at standstill at sea level'''
        return self.full(0.0, self.rho_0)['T']

    def needed(self, T, V, rho=None):
        return self.map.power(T, V, rho)

    def table(self, V_to, rho):
        '''(V, T, P) arrays from standstill to at least V_to, every STEP m/s'''
        key = round(rho, 9)
        V, T, P = self._tables.get(key, (np.zeros(0),) * 3)
        n = int(np.ceil(V_to / self.STEP)) + 2
        if V.size < n:
            new = np.arange(V.size, n) * self.STEP
            found = [self.full(v, rho) for v in new]
            V, T, P = (np.concatenate([a, b]) for a, b in ((V, new), (T, [f['T'] for f in found]), (P, [f['P'] for f in found])))
            self._tables[key] = V, T, P
        return self._tables[key]


class CombinedMap:
    '''See the module notes. Every map has groups, V, full(V, limits, rho) and power(T, V, rho).'''

    def __init__(self, *maps):
        self.maps = maps
        self.groups = [g for m in maps for g in m.groups]
        self.count = sum(g['count'] for g in self.groups)
        self.V = max((m.V for m in maps), key=lambda v: v[-3])

    def full(self, V, limits=None, rho=None):
        found = [m.full(V, limits, rho) for m in self.maps]
        return float(sum(f[0] for f in found)), float(sum(f[1] for f in found)), any(f[2] for f in found)

    def power(self, T, V, rho=None, limits=None):
        '''shaft power [W] at the total thrust T [N]; each map at the same share of its full thrust (nan: out of reach)'''
        if T <= 1e-9:
            return 0.0
        tops = [max(m.full(V, limits, rho)[0], 0.0) for m in self.maps]
        total = sum(tops)
        if total <= 0.0 or T > total * (1.0 + 1e-9):
            return float('nan')
        share = min(T / total, 1.0)
        return float(sum(m.power(share * t, V, rho) for m, t in zip(self.maps, tops) if t > 0.0))


def hover_thrust(rotor, air, P_max=None):
    '''
    dict(T [N], P [W], limited) of one HoverRotor in hover at its largest thrust: over the
    collective sweep, or at its highest speed of rotation; at most the shaft power P_max [W].
    T is inf when neither the speed nor the power has a limit.
    '''
    T = rotor.thrust_limit(air)
    if rotor.control == 'rpm':                    # (the collective held: T goes with W^2, P with W^3)
        T_0, Q_0 = rotor.axial(rotor.theta, rotor.W, air, 0.0)
        P_0 = Q_0 * rotor.W
        W = np.inf if rotor.rpm_max is None else rotor.rpm_max * np.pi / 30.0
        limit = np.inf if P_max is None else rotor.W * (P_max / P_0) ** (1.0 / 3.0)
        if not np.isfinite(min(W, limit)):
            return dict(T=np.inf, P=np.nan, limited=False)
        r = min(W, limit) / rotor.W
        return dict(T=T_0 * r ** 2, P=P_0 * r ** 3, limited=bool(limit < W))

    def power(t):
        return rotor.torque(t, air)[0] * rotor.W
    top = T * (1.0 - 1e-9)
    P = power(top)
    if P_max is None or P <= P_max:
        return dict(T=T, P=P, limited=False)
    lo, hi = 1e-3 * T, top
    if power(lo) >= P_max:
        return dict(T=0.0, P=float(P_max), limited=True)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if power(mid) < P_max else (lo, mid)
        if hi - lo < 1e-9 * T:
            break
    return dict(T=0.5 * (lo + hi), P=float(P_max), limited=True)

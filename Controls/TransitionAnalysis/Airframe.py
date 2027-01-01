'''
The airframe (everything but the lift rotors) in forward flight: its force and
moment about the CG in Nelson's body axes, at any velocity from hover to cruise.

WingedAirframe(model, cg, CL_max, Cd_plate)
    The stability model of Stage 1 (StabilityModel.Build), its forces from
    StaticAnalysis.Loads. A copy of the model, in which every surface also gets
    its stall (Loads.stalled_section), since in the transition the angle of
    attack can be anything.
DragAirframe(items, cg, rho)
    A design without a main wing (a multicopter): only drag, q f along the air
    at the middle of every part. items = [(name, group, f [m^2], point [m])]
Both give
    .wrench(v, om, adot, surf, T, ref)   (F, M, parts {component: (F, M)}); surf =
        (da, de, dr) [rad]; T: thrust of all propellers [N]; ref: None, or the
        trim (alpha, V, dT/dV) the linear terms refer to
    .power_of(v, om, surf, T)            moment per rad of each control about its
        own axis: roll by the ailerons, pitch by the elevator, yaw by the rudder
    .d_max, .has                         largest deflections [rad], which exist
    .has_props, .at(cg), .in_air(rho), .blown(blow)
    .stall_use(v)                        lift coefficient of the main wing / CL_max

Below V_LOW the airframe gives no force (nothing but the propellers' thrust). The propellers'
slipstream on the tails fades in up to V_SLIP: its strength follows the thrust, but its
direction is taken from the flight velocity, which means nothing near standstill.

Overview in AircraftStability.py.
'''
import copy

import numpy as np

from StabilityModel.Axes import cross, to_nelson
from StaticAnalysis.Loads import loads, stalled_section
from StaticAnalysis.Trim import control_limit

V_LOW = 1e-6                                      # m/s
V_SLIP = 4.0                                      # m/s
CONTROLS = ('ailerons', 'elevator', 'rudder')     # of the roll, pitch and yaw axes
KEYS = ('da', 'de', 'dr')


def air_angles(v):
    '''(speed, angle of attack, sideslip) of the velocity v in Nelson's body axes'''
    V = float(np.linalg.norm(v))
    if V < V_LOW:
        return V, 0.0, 0.0
    return V, float(np.arctan2(v[2], v[0])), float(np.arcsin(np.clip(v[1] / V, -1.0, 1.0)))


class WingedAirframe:
    '''See the module notes.'''

    winged = True

    def __init__(self, model, cg, CL_max, Cd_plate=2.0):
        self.model = dict(model)
        self.model['panels'] = [dict(p, stall=dict(CL_max=float(CL_max[p['name']]), Cd_plate=float(Cd_plate)))
                                if p['name'] in CL_max else dict(p) for p in model['panels']]
        self.model['wings'] = [p for p in self.model['panels'] if p['group'] == 'wing']
        self.cg = np.asarray(cg, dtype=float)
        limits = [control_limit(model, k) for k in CONTROLS]
        self.has = np.array([l is not None for l in limits])
        self.d_max = np.radians([l or 0.0 for l in limits])
        self.has_props = bool(model['props'])
        self.main = max(self.model['wings'], key=lambda w: w['S'])
        self.S = model['ref']['S']

    def at(self, cg):
        out = copy.copy(self)
        out.cg = np.asarray(cg, dtype=float)
        return out

    def in_air(self, rho):
        out = copy.copy(self)
        out.model = dict(self.model, ref=dict(self.model['ref'], rho=float(rho)))
        return out

    def blown(self, blow):
        '''the airframe with the wakes blow = {panel index: [(share, velocity)]} on its panels'''
        if not blow:
            return self
        out = copy.copy(self)
        panels = [dict(p, blow=blow[k]) if k in blow else p for k, p in enumerate(self.model['panels'])]
        out.model = dict(self.model, panels=panels, wings=[p for p in panels if p['group'] == 'wing'])
        return out

    def _model(self, slope, V):
        if not self.model['props']:
            return self.model
        slip = self.model['slipstream']
        if slip and V < V_SLIP:
            t = V / V_SLIP
            slip = [dict(s, fraction=s['fraction'] * t * t * (3.0 - 2.0 * t)) for s in slip]
        return dict(self.model, slipstream=slip, props=[dict(p, dTdV=slope) for p in self.model['props']])

    def wrench(self, v, om, adot=0.0, surf=(0.0, 0.0, 0.0), T=0.0, ref=None):
        V, alpha, beta = air_angles(v)
        V = max(V, V_LOW)
        a_ref, V_ref, slope = ref if ref is not None else (alpha, V, 0.0)
        state = dict(V=V, alpha=alpha, beta=beta, p=om[0], q=om[1], r=om[2], alphadot=adot, da=surf[0], de=surf[1],
                     dr=surf[2], T=T, alpha_ref=a_ref, V_ref=max(V_ref, V_LOW))
        _, _, parts = loads(self._model(slope, V), self.cg, state, parts=True)
        parts = {k: (to_nelson(F), to_nelson(M)) for k, (F, M) in parts.items()}
        return sum(p[0] for p in parts.values()), sum(p[1] for p in parts.values()), parts

    def power_of(self, v, om, surf=(0.0, 0.0, 0.0), T=0.0):
        out = np.zeros(3)
        for i in range(3):
            if self.has[i]:
                h = 0.5 * self.d_max[i]
                up, down = [0.0] * 3, [0.0] * 3
                up[i], down[i] = h, -h
                out[i] = (self.wrench(v, om, 0.0, up, T)[1][i] - self.wrench(v, om, 0.0, down, T)[1][i]) / (2.0 * h)
        return out

    def stall_use(self, v):
        _, alpha, _ = air_angles(v)
        w = self.main
        air = np.array([np.cos(alpha), 0.0, np.sin(alpha)])
        return float(w['a'] * (np.arctan2(air @ w['n'], air @ w['c']) - w['alpha0']) / w['stall']['CL_max'])

    def alpha_at(self, use):
        '''the angle of attack [rad] where the main wing's linear lift coefficient is use times CL_max'''
        w = self.main
        return float(use * w['stall']['CL_max'] / w['a'] + w['alpha0'] - w['incidence'])

    def groups(self):
        out = {'power': 'power'}
        out.update({p['name']: p['group'] for p in self.model['panels']})
        out.update({b['name']: 'body' for b in self.model['bodies']})
        return out


class DragAirframe:
    '''See the module notes.'''

    winged, has_props = False, False

    def __init__(self, items, cg, rho):
        self.items, self.cg, self.rho = items, np.asarray(cg, dtype=float), float(rho)
        self.has, self.d_max = np.zeros(3, dtype=bool), np.zeros(3)

    def at(self, cg):
        out = copy.copy(self)
        out.cg = np.asarray(cg, dtype=float)
        return out

    def in_air(self, rho):
        out = copy.copy(self)
        out.rho = float(rho)
        return out

    def blown(self, blow):
        return self

    def wrench(self, v, om, adot=0.0, surf=(0.0, 0.0, 0.0), T=0.0, ref=None):
        parts = {}
        for name, _, f, point in self.items:
            r = to_nelson(point - self.cg)
            u = v + cross(om, r)
            F = -0.5 * self.rho * f * float(np.linalg.norm(u)) * u
            parts[name] = (F, cross(r, F))
        zero = np.zeros(3)
        return (sum((p[0] for p in parts.values()), zero), sum((p[1] for p in parts.values()), zero), parts)

    def power_of(self, v, om, surf=(0.0, 0.0, 0.0), T=0.0):
        return np.zeros(3)

    def stall_use(self, v):
        return 0.0

    def groups(self):
        return {name: group for name, group, _, _ in self.items}

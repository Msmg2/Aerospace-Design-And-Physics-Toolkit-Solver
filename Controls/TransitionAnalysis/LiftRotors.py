'''
All lift rotors of a design in forward flight: the force and moment of each
about the CG at any motion of the aircraft.

LiftRotors(rotors, groups, cg, air)
    rotors, groups: as HoverAnalysis.HoverTrim.hover_trim (dicts with name,
    group, hub, axis, spin; {name: HoverRotor}); air: (rho, a_sound, mu_air)
    .wrench(c, v, om, blow)   (F (n, 3), M (n, 3), loads) at the controls c (deg of
                              collective, or rpm), the velocity v and rates om
                              of the CG, Nelson's body axes
    .control_for(T, v, om, blow, guess)   the controls that give the thrusts T
    .limits(v, om, blow)      the largest thrusts
    .least(v, om, blow)       the smallest thrusts of rotors controlled by their speed: the
                              advance ratio must stay below MU_MAX, so in fast flight they
                              cannot turn slower and unload further (0 for the others)
    .at(cg), .in_air(air)     the same rotors about another CG, in other air

Every hub moves at v + omega x r through air that itself moves at blow (the
wakes of the other rotors, TransitionAnalysis.Wakes; None = still). The part along
the thrust axis is the axial flow Vz, the rest the in-plane speed U, whose
direction e gives the in-plane force -H e - s Y (a x e) and the hub moment
s roll e - pitch (a x e), with s the direction of rotation (as
HoverDynamics.rotor_wrench). Turning the airframe about the axis changes the
speed of the blades through the air, and the spinning rotor resists being turned.

Overview in AircraftStability.py.
'''
import copy

import numpy as np

from HoverAnalysis.HoverTrim import place
from TransitionAnalysis.RotorMap import RotorMap, MU_MAX

RPM = 2.0 * np.pi / 60.0


def cross3(a, b):
    '''cross products of two arrays of 3-vectors (rows)'''
    return np.stack([a[..., 1] * b[..., 2] - a[..., 2] * b[..., 1], a[..., 2] * b[..., 0] - a[..., 0] * b[..., 2],
                     a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]], axis=-1)


class LiftRotors:
    '''See the module notes.'''

    def __init__(self, rotors, groups, cg, air, maps=None):
        self.rotors, self.groups, self.air = rotors, groups, tuple(air)
        self.maps = maps if maps is not None else {name: RotorMap(g, air) for name, g in groups.items()}
        self.names = [r['name'] for r in rotors]
        self.n = len(rotors)
        self.group = [r['group'] for r in rotors]
        self.members = {name: np.array([i for i, g in enumerate(self.group) if g == name], dtype=int) for name in groups}
        self.s = np.array([float(r['spin']) for r in rotors])
        self.W0 = np.array([groups[g].W for g in self.group])
        self.theta0 = np.array([groups[g].theta for g in self.group])
        self.by_rpm = np.array([groups[g].control == 'rpm' for g in self.group])
        self.R = np.array([groups[g].R for g in self.group])
        self._place(cg)

    def _place(self, cg):
        self.cg = np.asarray(cg, dtype=float)
        placed = place(self.rotors, self.cg)
        self.r = np.array([p['r'] for p in placed]).reshape(-1, 3)
        self.a = np.array([p['a'] for p in placed]).reshape(-1, 3)
        self.arm = max(float(np.max(np.linalg.norm(self.r, axis=1))), 1e-6) if self.n else 1.0

    def at(self, cg):
        out = copy.copy(self)
        out._place(cg)
        return out

    def in_air(self, air):
        out = copy.copy(self)
        out.air = tuple(air)
        return out

    # --- the flow at the hubs and the controls --------------------------------------
    def flow(self, v, om, blow=None):
        '''(axial speed Vz, in-plane speed U, in-plane velocity U e) of every hub'''
        vh = v + cross3(np.broadcast_to(om, self.r.shape), self.r)
        if blow is not None:
            vh = vh - blow
        Vz = np.sum(vh * self.a, axis=1)
        Vp = vh - Vz[:, None] * self.a
        return Vz, np.linalg.norm(Vp, axis=1), Vp

    def theta_speed(self, c):
        '''(collective [deg], speed [rad/s]) at the controls c'''
        c = np.asarray(c, dtype=float)
        return np.where(self.by_rpm, self.theta0, c), np.where(self.by_rpm, c * RPM, self.W0)

    def _loads(self, theta, W, U, Vz):
        out = {}
        for name, i in self.members.items():
            if i.size:
                for k, x in self.maps[name].loads(theta[i], W[i], U[i], Vz[i], self.air[0]).items():
                    out.setdefault(k, np.zeros(self.n))[i] = x
        return out

    def wrench(self, c, v, om, blow=None):
        '''See the module notes. loads: T, Q, H, Y ... (per m/s of U for the last four), W, theta, U, Vz, mu, P [W].'''
        Vz, U, Vp = self.flow(v, om, blow)
        theta, W = self.theta_speed(c)
        L = self._loads(theta, W + self.s * (self.a @ om), U, Vz)
        side = cross3(self.a, Vp)
        f = -L['H'][:, None] * Vp - (self.s * L['Y'])[:, None] * side
        F = L['T'][:, None] * self.a + f
        M = (cross3(self.r, F) - (self.s * L['Q'])[:, None] * self.a + (self.s * L['roll'])[:, None] * Vp
             - L['pitch'][:, None] * side)
        I = np.array([self.maps[g].I_rotor for g in self.group])
        M = M - cross3(np.broadcast_to(om, self.a.shape), (I * W * self.s)[:, None] * self.a)
        L.update(W=W, theta=theta, U=U, Vz=Vz, P=L['Q'] * W, H=L['H'] * U, Y=L['Y'] * U, roll=L['roll'] * U,
                 pitch=L['pitch'] * U)
        return F, M, L

    def control_for(self, T, v, om, blow=None, guess=None):
        '''
        The controls (deg, or rpm) that give the thrusts T [N] in this motion.
        ValueError when a rotor cannot (the message names it).
        '''
        T = np.asarray(T, dtype=float)
        Vz, U, _ = self.flow(v, om, blow)
        spin = self.s * (self.a @ om)
        c = np.array(guess if guess is not None else np.where(self.by_rpm, self.W0 / RPM, 16.0), dtype=float)
        low = np.where(self.by_rpm, self._slowest(U) / RPM, np.array([self.maps[g].theta[1] for g in self.group]))
        high = np.where(self.by_rpm, 3.0 * self.W0 / RPM, np.array([self.maps[g].theta[-2] for g in self.group]))
        c = np.clip(c, low, high)
        scale = np.maximum(np.abs(T), 0.02 * np.max(np.abs(T)) + 1e-6)
        h = np.where(self.by_rpm, 1.0, 0.02)

        def thrust(c):
            theta, W = self.theta_speed(c)
            return self._loads(theta, W + spin, U, Vz)['T']
        for it in range(40):
            left = thrust(c) - T
            if np.max(np.abs(left) / scale) < 1e-9:
                return c
            if it % 3 == 0:
                inner = np.where(c + h > high, -h, h)
                slope = (thrust(c + inner) - T - left) / inner
                slope = np.where(slope > 0, slope, np.nan)
            step = np.clip(-left / slope, -0.25 * (high - low), 0.25 * (high - low))
            step = np.where(np.isfinite(step), step, -0.1 * (high - low) * np.sign(left))    # (past the largest thrust)
            c = np.clip(c + step, low, high)
        i = int(np.argmax(np.abs(left) / scale))
        if np.max(np.abs(left) / scale) < 1e-6:
            return c
        raise ValueError('%s cannot give %.1f N there' % (self.names[i], T[i]))

    def _slowest(self, U):
        '''the lowest speeds [rad/s] at the in-plane speeds U'''
        return np.maximum(U / (0.98 * MU_MAX * self.R), 0.02 * self.W0)

    def least(self, v, om, blow=None):
        '''See the module notes.'''
        if not np.any(self.by_rpm):
            return np.zeros(self.n)
        Vz, U, _ = self.flow(v, om, blow)
        T = self._loads(self.theta0, np.where(self.by_rpm, self._slowest(U), self.W0), U, Vz)['T']
        return np.where(self.by_rpm, np.maximum(T, 0.0), 0.0)

    def limits(self, v, om, blow=None):
        '''the largest thrust of every rotor [N] (inf when a highest rpm is not known)'''
        Vz, U, _ = self.flow(v, om, blow)
        out = np.zeros(self.n)
        for name, i in self.members.items():
            if i.size:
                out[i] = self.maps[name].thrust_limit(U[i], Vz[i], self.air[0])
        return out

    def control_slopes(self, c, v, om, blow=None):
        '''d T / d control of every rotor'''
        h = np.where(self.by_rpm, 1.0, 0.02)
        Vz, U, _ = self.flow(v, om, blow)
        up, down = (self._loads(*self.theta_speed(c + d), U, Vz)['T'] for d in (h, -h))
        return (up - down) / (2.0 * h)

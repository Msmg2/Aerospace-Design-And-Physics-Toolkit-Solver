'''
The wakes of the lift rotors on the other rotors and on the surfaces (an option,
off by default).

WakeModel(rotors, clouds, blades, nu, settings)
    clouds: {panel index: (points (P, 3) [m, aircraft frame], area of each)}
    blades: {group: dict(model (wake model), c_tip, twist)}; nu: kinematic viscosity
    .velocities(vehicle, trim)  -> dict(hubs (n, 3) [m/s, Nelson axes], panels
        {panel index: [(share, velocity (3,) [m/s, aircraft frame])]}, notes)

Every rotor gets its prescribed tip vortex wake (RotorWake.PrescribedWake) at the thrust,
the advance ratio and the axial flow of the trim, with the blade loading of its hover
scaled to that thrust. Its velocity at the points of the other rotors' disks and of
the surfaces is the Biot-Savart velocity of the vortices (RotorWake.WakeVelocity), the mean
over PHASES blade positions. It is a downwash inside the wake and also behind the rotor
outside of it, as behind a wing: the wake of a front rotor passes below the rear one, which
still flies in its downwash. The wake of a rotor that turns clockwise is the mirror image. At
least the last LENGTH radii of the wake's path are kept (a wake cut short gives a false upwash
beside a hovering rotor).
Every disk and every panel gets one number, the mean downwash over its points: the disk
as if it climbed through that air, the panel as a change of its angle of attack. (A strip of
a wing inside a wake does not take the full local angle: the lift of the whole span levels
it out. The mean leaves out the download of a hovering rotor on a small surface right under
it; the hover analysis has that as its own option.)

The trim is then solved again with these velocities, twice (Forward.trim_with_wakes). In
the equations of motion they are held at their trim values. The wakes do not change
each other's path, and there is no roll-up.

Overview in AircraftStability.py.
'''
import warnings

import numpy as np

import BEM
import Geometry as GEO
import RotorWake as RW
from StabilityModel.Axes import to_nelson

RINGS, SPOKES = (0.35, 0.7, 0.93), 8              # points on a disk (rings of about equal areas)
PHASES, STEP, LENGTH = 2, 20.0, 10.0              # blade positions; wake age step [deg]; wake length / R
SMALL = 0.02                                      # a velocity below this share of the induced one is left out


class WakeModel:
    '''See the module notes.'''

    def __init__(self, rotors, clouds, blades, nu, settings):
        self.rotors, self.clouds, self.blades, self.nu, self.settings = rotors, clouds, blades, nu, settings
        a = np.linspace(0.0, 2.0 * np.pi, SPOKES, endpoint=False)
        rr, tt = (v.ravel() for v in np.meshgrid(RINGS, a))
        self.bases = [GEO.hub_basis(np.asarray(r['axis'], dtype=float)) for r in rotors.rotors]
        self.hubs = [np.asarray(r['hub'], dtype=float) for r in rotors.rotors]
        self.disks = [hub + R * (np.outer(rr * np.cos(tt), B[:, 0]) + np.outer(rr * np.sin(tt), B[:, 1]))
                      for hub, R, B in zip(self.hubs, rotors.R, self.bases)]
        # every target point in one array, and where each target starts
        self.points = np.concatenate(self.disks + [pts for pts, _ in clouds.values()])
        sizes = [len(d) for d in self.disks] + [len(pts) for pts, _ in clouds.values()]
        self.slices = np.split(np.arange(len(self.points)), np.cumsum(sizes)[:-1])
        self.loading = {}

    def _loading(self, g):
        '''the BEM results of a group in hover, for the shape of its blade loading'''
        if g not in self.loading:
            h = self.rotors.groups[g]
            T = float(np.mean([h.axial(h.theta, h.W, self.rotors.air, 0.0)[0], 0.4 * h._collectives(self.rotors.air, 0.0)[2]]))
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                self.loading[g] = BEM.DesignTrim(T, h.model, h.W, V=0.0, rho=self.rotors.air[0], a_sound=self.rotors.air[1],
                                                 mu_air=self.rotors.air[2], **h.blade)
        return self.loading[g]

    def _wake(self, i, T, W, U, Vz):
        '''the prescribed wake of rotor i, or None'''
        g = self.rotors.group[i]
        h, b, s, op = self.rotors.groups[g], self.blades[g], self.settings, self._loading(g)
        WR = W * h.R
        CT = T / (self.rotors.air[0] * h.A * WR ** 2)
        lam = Vz / WR + np.sqrt(0.5 * max(CT, 0.0)) / max(1.0, U / np.sqrt(max(T, 1e-9) / (2.0 * self.rotors.air[0] * h.A)))
        turns = float(np.clip(LENGTH / (2.0 * np.pi * max(np.hypot(U / WR, lam), 1e-3)), 3.0, 30.0))
        try:
            return RW.PrescribedWake(CT, op['sigma'], op['x'], op['dCT'] * CT / op['CT'], h.blade['N'], h.R, b['c_tip'],
                                     b['twist'], W, mu=U / WR, lam_fs=Vz / WR, turns=turns, dpsi=STEP, rc0_c=s['rc0_c'],
                                     nu=self.nu, a1=s['a1'], model=b['model'])
        except (ValueError, RuntimeError):
            return None

    def velocities(self, vehicle, trim):
        '''See the module notes; None when the lift rotors are stopped.'''
        if not trim['on']:
            return None
        rot, n = self.rotors, self.rotors.n
        _, W = rot.theta_speed(trim['c'])
        Vz, U, _ = rot.flow(trim['v'], np.zeros(3), trim['hub_blow'])
        down, notes = np.zeros(len(self.points)), []
        hubs, panels = np.zeros((n, 3)), {}
        for i in range(n):
            wake = self._wake(i, float(trim['T'][i]), float(W[i]), float(U[i]), float(Vz[i])) if trim['T'][i] > 0 else None
            if wake is None:
                notes.append('%s: no wake at this thrust and speed' % rot.names[i])
                continue
            others = np.concatenate([s for j, s in enumerate(self.slices) if j != i])
            q = (self.points[others] - self.hubs[i]) @ self.bases[i] / wake['R']
            phases = np.arange(PHASES) * 2.0 * np.pi / wake['N'] / PHASES
            turn = np.array([1.0, rot.s[i], 1.0])
            v = np.mean([RW.WakeVelocity(wake, q * turn, ph) for ph in phases], axis=0) * turn * wake['WR']
            own = wake['lam_i'] * wake['WR']
            down[others] -= (v @ self.bases[i].T)[:, 2]
            for j, s in enumerate(self.slices[:n]):
                if j != i:
                    w = -float(np.mean(v[np.searchsorted(others, s), 2]))
                    if abs(w) > SMALL * own:
                        notes.append('%s blows on %s: %.2f m/s down through its disk' % (rot.names[i], rot.names[j], w))
        for j in range(n):
            hubs[j] = to_nelson(np.array([0.0, 0.0, -np.mean(down[self.slices[j]])]))
        for (k, (_, area)), s in zip(self.clouds.items(), self.slices[n:]):
            w, p = float(area @ down[s] / np.sum(area)), vehicle.airframe.model['panels'][k]
            panels[k] = [(1.0, np.array([0.0, 0.0, -w]))]
            if abs(w) > 0.05:
                notes.append('%s%s: %.2f m/s of downwash on average' % (p['name'], ' (%s)' % p['side'] if p['side'] else '', w))
        return dict(hubs=hubs, panels=panels, notes=notes)

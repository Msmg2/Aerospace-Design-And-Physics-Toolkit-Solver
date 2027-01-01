'''
A lift rotor near hover: its thrust, torque and slopes, from the BEM models.

HoverRotor(...)                   one group of identical rotors
    .setting(T, air, Vz)          the collective [deg] and speed [rad/s] that
                                  give the thrust T, by the group's control:
                                  'collective' (speed held, as Main.run_rotor)
                                  or 'rpm' (collective held at theta)
    .thrust_limit(air, Vz)        the largest thrust: the highest value of the
                                  collective sweep, or the thrust at rpm_max
                                  (inf when no rpm_max is given)
    .coefficients(T, air, Vz)     everything the linear model needs, see below

The slopes
----------
Axial flow, from the design-mode model of the group (BEM.Design):
    T_V, Q_V   with the axial speed Vz (positive in climb). At hover they are
               taken from the climb side (second-order one-sided differences):
               the descent side is an empirical vortex-ring fit or not
               supported, and its slope at Vz = 0 is not that of the climb side
    T_c, Q_c   with the control (per deg of collective, or per rpm)
    T_W, Q_W   with the speed of the blades through the air (a yaw rate adds to
               it or takes from it)
Edgewise flow, from the simulator (BEM.Simulation) at a small in-plane speed U:
    H_U, Y_U   in-plane force, downstream and to the side
    l_U, m_U   hub roll and pitch moments (zero when nu_beta = 1)
    They grow in proportion to U near hover; T and Q change with U^2, so their
    slopes are zero. The simulator has no tip loss, so at the same collective
    its thrust differs a little from the design mode's: its forces and moments
    are taken per unit of its own thrust and multiplied by the trim thrust.

Model assumptions: quasi-steady (the inflow and the flapping follow the motion
at once), the motor holds the speed against the airframe, no motor lag, no
rotor on rotor interference, no ground effect; the flapping due to the
airframe's own pitch and roll rates is left out.

Overview in AircraftStability.py.
'''
import warnings

import numpy as np

import BEM
from Airfoil.SectionLookup import LiftSlope

CONTROLS_HOVER = {'collective': 'Collective pitch (speed held)', 'rpm': 'Rotor speed (collective held)'}
SLOPES = ('T_V', 'Q_V', 'T_c', 'Q_c', 'T_W', 'Q_W', 'H_U', 'Y_U', 'l_U', 'm_U')
RPM = 2.0 * np.pi / 60.0                          # rad/s per rpm


def _cubic(nodes, values, x):
    '''the polynomial through the points (nodes, values) at x'''
    return sum(values[i] * np.prod((x - np.delete(nodes, i)) / (nodes[i] - np.delete(nodes, i)))
               for i in range(len(nodes)))


def _root(f, lo, hi, f_lo, f_hi, tol, guess=None, max_iter=80):
    '''
    root of f between lo and hi (f_lo, f_hi of opposite sign): secant steps from
    guess while they stay inside, otherwise regula falsi (Illinois variant)
    '''
    if guess is not None:
        x, slope, last = guess, (f_hi - f_lo) / (hi - lo), None
        for _ in range(8):
            if not lo < x < hi or slope == 0:
                break
            fx = f(x)
            if abs(fx) <= tol:
                return x
            if last is not None and x != last[0]:
                slope = (fx - last[1]) / (x - last[0])
            last = x, fx
            x = x - fx / slope if slope != 0 else lo
    side = 0
    x = lo
    for _ in range(max_iter):
        x = hi - f_hi * (hi - lo) / (f_hi - f_lo)
        fx = f(x)
        if abs(fx) <= tol or abs(hi - lo) < 1e-12 * max(1.0, abs(hi)):
            return x
        if fx * f_hi > 0:
            hi, f_hi = x, fx
            if side == -1:
                f_lo *= 0.5
            side = -1
        else:
            lo, f_lo = x, fx
            if side == 1:
                f_hi *= 0.5
            side = 1
    return x


class HoverRotor:
    '''
    name     : of the group;  W : rotor speed [rad/s];  theta : collective [deg]
    control  : 'collective' or 'rpm' (CONTROLS_HOVER)
    blade    : dict(n, N, airfoil, c, twist, tap, R, rcut) for BEM
    model    : design-mode model;  inflow : simulator inflow
    gamma, nu_beta : Lock number, flap frequency / rotor speed
    sweep    : collectives of the thrust limit [deg];  rpm_max : None = unknown
    air (every method): (rho, a_sound, mu_air)
    '''

    NODE = 1.0                                    # deg between the collectives of the interpolated slopes (they
                                                  # turn sharply where the blade starts to stall)
    STEPS = 24                                    # azimuth steps of the simulator here (within 2e-4 of 144 steps)

    def __init__(self, name, W, theta, control, blade, model, inflow, gamma=8.0, nu_beta=1.0,
                 sweep=np.arange(0.0, 40.1, 2.0), rpm_max=None):
        if control not in CONTROLS_HOVER:
            raise ValueError('rotor %s: the hover control must be one of %s' % (name, ', '.join(CONTROLS_HOVER)))
        self.name, self.W, self.theta, self.control = name, float(W), float(theta), control
        self.blade, self.model, self.inflow = dict(blade), model, inflow
        self.gamma, self.nu_beta = float(gamma), float(nu_beta)
        self.sweep, self.rpm_max = np.asarray(sweep, dtype=float), rpm_max
        self.R = float(blade['R'])
        self.A = np.pi * self.R ** 2
        self.tabulated = blade['airfoil'].get('kind') == 'table'
        self._axial, self._scan, self._slopes = {}, {}, {}

    # --- the BEM models -----------------------------------------------------------
    def axial(self, theta, W, air, Vz):
        '''
        (T [N], Q [N m]) in axial flow at the collective theta [deg] and speed
        W [rad/s]. They are remembered per rho W^2: without Reynolds number
        effects this depends only on the collective and the climb ratio.
        '''
        key = (round(theta, 10), round(Vz / (W * self.R), 12)) + ((round(W, 9),) + air if self.tabulated else ())
        scale = air[0] * W ** 2
        if key not in self._axial:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                r = BEM.Design(self.model, W, theta, V=Vz, rho=air[0], a_sound=air[1], mu_air=air[2], **self.blade)
            self._axial[key] = (float(r['T']) / scale, float(r['Q']) / scale)
        t, q = self._axial[key]
        return t * scale, q * scale

    def _simulate(self, theta, W, air, Vz):
        '''[H, Y, roll / R, pitch / R] per unit of thrust and of advance ratio'''
        U = 0.005 * W * self.R
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            s = BEM.Simulation(W, (theta, 0.0, 0.0), V=float(np.hypot(U, Vz)),
                               alpha_s=-float(np.degrees(np.arctan2(Vz, U))), rho=air[0], a_sound=air[1],
                               mu_air=air[2], inflow=self.inflow, gamma=self.gamma, nu_beta=self.nu_beta,
                               n_psi=self.STEPS, **self.blade)
        if not s['T'] > 0:
            raise ValueError('rotor %s: the simulator gives no thrust at a collective of %.2f deg' % (self.name, theta))
        mu = U / (W * self.R)
        return np.array([s['H'], s['Y'], s['roll'] / self.R, s['pitch'] / self.R]) / (s['T'] * mu)

    def slopes(self, theta, W, air, Vz=0.0, exact=True):
        '''
        dict of SLOPES at the collective theta [deg] and speed W [rad/s],
        remembered in a form without the density and the speed. exact False
        interpolates over the collective (a cubic through four multiples of
        NODE), for the sweeps.
        '''
        rho, R = air[0], self.R
        where = (round(Vz / (W * R), 9),) + (((round(W, 6),) + air) if self.tabulated else ())
        # what every slope is proportional to: T_V, Q_V, T_c, Q_c, T_W, Q_W; H_U, Y_U, l_U, m_U
        size = np.array([rho * W, rho * W, rho * W ** 2, rho * W ** 2, rho * W, rho * W] + [rho * W] * 4)

        def at(th):
            key = (round(th, 9),) + where
            if key not in self._slopes:
                T0, Q0 = self.axial(th, W, air, Vz)
                if not T0 > 0:
                    raise ValueError('rotor %s: no thrust at a collective of %.2f deg' % (self.name, th))
                dV = 0.02 * float(np.sqrt(T0 / (2.0 * rho * self.A)))
                if Vz >= dV:
                    up, down = self.axial(th, W, air, Vz + dV), self.axial(th, W, air, Vz - dV)
                    V = [(u - d) / (2.0 * dV) for u, d in zip(up, down)]
                else:                             # (at hover: from the climb side, see the module notes)
                    one, two = self.axial(th, W, air, Vz + dV), self.axial(th, W, air, Vz + 2.0 * dV)
                    V = [(-3.0 * a + 4.0 * b - c) / (2.0 * dV) for a, b, c in zip((T0, Q0), one, two)]
                up, down = self.axial(th + 0.05, W, air, Vz), self.axial(th - 0.05, W, air, Vz)
                c = [(u - d) / 0.1 for u, d in zip(up, down)]
                dW = 0.002 * W
                up, down = self.axial(th, W + dW, air, Vz), self.axial(th, W - dW, air, Vz)
                s = [(u - d) / (2.0 * dW) for u, d in zip(up, down)]
                edge = self._simulate(th, W, air, Vz) * T0 / (W * R) * np.array([1.0, 1.0, R, R])
                self._slopes[key] = np.concatenate([V, c, s, edge]) / size
            return self._slopes[key]
        if exact or (round(theta, 9),) + where in self._slopes:
            return dict(zip(SLOPES, (at(theta) * size).tolist()))
        nodes = self.NODE * (np.floor(theta / self.NODE) + np.arange(-1.0, 3.0))
        try:
            values = [at(th) for th in nodes]
        except (ValueError, RuntimeError):        # a node beyond the rotor's range: this collective itself
            return dict(zip(SLOPES, (at(theta) * size).tolist()))
        return dict(zip(SLOPES, (_cubic(nodes, values, theta) * size).tolist()))

    # --- thrust <-> control ---------------------------------------------------------
    def _collectives(self, air, Vz):
        '''the thrust over the collective: (grid, T, largest T over the sweep, Q)'''
        key = (round(Vz, 10),) + air
        if key not in self._scan:
            grid = np.unique(np.concatenate([np.arange(-10.0, 45.1, 2.0), self.sweep]))
            T, Q = np.array([self.axial(th, self.W, air, Vz) for th in grid]).T
            inside = (grid >= self.sweep.min() - 1e-9) & (grid <= self.sweep.max() + 1e-9)
            self._scan[key] = grid, T, float(np.nanmax(T[inside])), Q
        return self._scan[key]

    def thrust_limit(self, air, Vz=0.0):
        '''the largest thrust of one rotor [N]; inf when it is not known (control rpm without rpm_max)'''
        if self.control == 'collective':
            return self._collectives(air, Vz)[2]
        if self.rpm_max is None:
            return np.inf
        return self.axial(self.theta, self.rpm_max * RPM, air, Vz)[0]

    def setting(self, T, air, Vz=0.0):
        '''(collective [deg], speed [rad/s]) that give the thrust T [N]; ValueError when out of reach'''
        if not T > 0:
            raise ValueError('rotor %s: hover needs a thrust above 0 (it is %.2f N)' % (self.name, T))
        tol = 1e-8 * T
        if self.control == 'collective':
            grid, T_grid = self._collectives(air, Vz)[:2]
            above = np.nonzero(T_grid >= T)[0]
            if above.size == 0:
                raise ValueError('rotor %s: needs %.2f N, its largest thrust is %.2f N' % (self.name, T, np.nanmax(T_grid)))
            i = int(above[0])
            if i == 0:
                raise ValueError('rotor %s: gives more than %.2f N even at %g deg collective' % (self.name, T, grid[0]))
            near = slice(max(i - 2, 0), i + 2)     # first guess: a cubic through the thrusts around it
            t, g = T_grid[near], grid[near]
            guess = None
            if np.all(np.diff(t) > 0):
                guess = float(_cubic(t, g, T))
            theta = _root(lambda th: self.axial(th, self.W, air, Vz)[0] - T, grid[i - 1], grid[i],
                          T_grid[i - 1] - T, T_grid[i] - T, tol, guess)
            return float(theta), self.W
        limit = self.thrust_limit(air, Vz)
        if T > limit:
            raise ValueError('rotor %s: needs %.2f N, it gives %.2f N at its highest speed (%g rpm)'
                             % (self.name, T, limit, self.rpm_max))

        def left(W):
            return self.axial(self.theta, W, air, Vz)[0] - T
        lo = hi = self.W
        f_lo = f_hi = left(self.W)
        for _ in range(40):                       # widen until the thrust is bracketed
            if f_lo > 0:
                lo *= 0.8
                f_lo = left(lo)
            elif f_hi < 0:
                hi *= 1.25
                f_hi = left(hi)
            else:
                break
        else:
            raise ValueError('rotor %s: no speed gives %.2f N at the collective %g deg' % (self.name, T, self.theta))
        if f_lo == 0 or f_hi == 0:
            return self.theta, lo if f_lo == 0 else hi
        return self.theta, float(_root(left, lo, hi, f_lo, f_hi, tol))

    def torque(self, T, air, Vz=0.0, exact=True):
        '''
        the torque [N m] at the thrust T, and its slope with the thrust (the
        control changing); exact False reads both off the collective sweep
        '''
        if not exact and self.control == 'collective':
            _, T_grid, _, Q_grid = self._collectives(air, Vz)
            above = np.nonzero(T_grid >= T)[0]
            i = int(above[0]) if above.size else 0
            near = slice(max(i - 2, 0), i + 2)
            if i > 0 and np.all(np.diff(T_grid[near]) > 0):
                Q = [float(_cubic(T_grid[near], Q_grid[near], T * f)) for f in (1.0, 1.001)]
                return Q[0], (Q[1] - Q[0]) / (0.001 * T)
        theta, W = self.setting(T, air, Vz)
        T0, Q0 = self.axial(theta, W, air, Vz)
        if self.control == 'collective':
            T1, Q1 = self.axial(theta + 0.05, W, air, Vz)
        else:
            T1, Q1 = self.axial(theta, 1.002 * W, air, Vz)
        return Q0, (Q1 - Q0) / (T1 - T0) if T1 != T0 else 0.0

    # --- the linear model -------------------------------------------------------------
    def coefficients(self, T, air, Vz=0.0, exact=True):
        '''
        dict(T, Q, theta, W, rpm, control (value: deg or rpm), T_max, v_h
        (hover induced velocity sqrt(T / 2 rho A)), I_rotor [kg m^2], and the
        slopes T_V, Q_V [per m/s], T_c, Q_c [per deg or rpm], T_W, Q_W [per
        rad/s], H_U, Y_U [N s/m], l_U, m_U [N s]) at the thrust T [N].
        '''
        theta, W = self.setting(T, air, Vz)
        s = self.slopes(theta, W, air, Vz, exact)
        if self.control == 'rpm':
            s.update(T_c=s['T_W'] * RPM, Q_c=s['Q_W'] * RPM)
        b = self.blade
        c_75 = b['c'] * (1.0 - (1.0 - b['tap']) * (0.75 * self.R - b['rcut']) / (self.R - b['rcut']))
        I_rotor = b['N'] * air[0] * self._lift_slope(W, air, c_75) * c_75 * self.R ** 4 / self.gamma
        return dict(T=float(T), Q=self.axial(theta, W, air, Vz)[1], theta=theta, W=W, rpm=W / RPM,
                    control=theta if self.control == 'collective' else W / RPM, T_max=self.thrust_limit(air, Vz),
                    v_h=float(np.sqrt(T / (2.0 * air[0] * self.A))), I_rotor=float(I_rotor), **s)

    def _lift_slope(self, W, air, c_75):
        '''the section lift slope the simulator turns the Lock number into the blade inertia with'''
        Re = air[0] * W * self.R * c_75 / air[2]
        return LiftSlope(self.blade['airfoil'], 0.75 * Re)

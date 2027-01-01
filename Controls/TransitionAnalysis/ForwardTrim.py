'''
Trim in forward flight, from hover through the transition to wing-borne flight:
steady straight flight at the speed V along a path climbing at the angle gamma,
without sideslip (or, with accel, speeding up along it).

Vehicle(rotors, airframe, props, mass, inertia, air)   what is flown
Rules(attitude, alpha, control, V_stop, V_0, V_1, ...) how it is flown
trim_at(vehicle, rules, V, gamma, accel, blow, start)

Unknowns and equations
----------------------
Six equations: no net force and moment. Six unknowns: the lift L of the lift rotors,
the three moment demands (which Allocation.split turns into rotor thrusts and
surface deflections), the bank angle, and one of
    the pitch attitude       a multicopter tilts to overcome the drag ('tilt')
    the propellers' thrust   the attitude is then free, and set by a rule
The attitude rules (ATTITUDE_RULES), for designs with propellers and a wing:
    'hold'    the angle of attack alpha
    'level'   the pitch attitude of the hover, whatever the speed
    'power'   the attitude that needs the least shaft power (searched)
With 'hold' and 'power' the attitude leaves its hover value gradually and is reached at V_ramp:
at zero speed there is no angle of attack to hold. How a point is flown (mode):
    'tilt'    no propeller thrust: the attitude does the pushing (no propellers,
              zero speed, or the rule would need the propellers to brake)
    'rule'    as above
    'idle'    the wing would lift more than the weight at the rule's attitude: the lift
              rotors idle at IDLE of the weight (more when they are controlled by their
              speed, see LiftRotors.least) and the attitude follows from the lift
    'wing'    at V_stop and above: the lift rotors stopped, as Stages 1 and 2

stop_speed(vehicle, rules, V_stall, V_max)
    The speed the lift rotors stop at: 1.2 times the stall speed, or later, when
    the wing (at the rule's attitude) first carries the weight; inf when it never does.

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import G
from HoverAnalysis.HoverDynamics import inertia_tensor
from HoverAnalysis.HoverTrim import gravity
from TransitionAnalysis.Allocation import Allocation, smooth

ATTITUDE_RULES = {'hold': 'Hold an angle of attack', 'level': 'Fuselage level', 'power': 'Lowest shaft power'}
MODES = {'tilt': 'tilting', 'rule': 'wing and lift rotors', 'idle': 'lift rotors idling', 'wing': 'on the wing'}
IDLE = 0.02                                       # thrust of idling lift rotors / weight
MARGIN = 1.2                                      # rotor stop speed / stall speed


class Vehicle:
    '''rotors: LiftRotors; airframe: Airframe; props: PropellerMap or None; mass [kg]; inertia: dict; air: (rho, a, mu)'''

    def __init__(self, rotors, airframe, props, mass, inertia, air):
        self.rotors, self.airframe, self.props = rotors, airframe, props
        self.mass, self.W, self.air, self.rho = float(mass), float(mass) * G, tuple(air), float(air[0])
        self.inertia = inertia
        self.J = inertia_tensor(inertia)
        self.J_inv = np.linalg.inv(self.J)

    def changed(self, mass=None, cg=None, inertia=None, air=None):
        '''the same aircraft with another mass, CG, inertia or in other air'''
        rotors, airframe, air = self.rotors, self.airframe, self.air if air is None else tuple(air)
        if cg is not None:
            rotors, airframe = rotors.at(cg), airframe.at(cg)
        if air != self.air:
            rotors, airframe = rotors.in_air(air), airframe.in_air(air[0])
        return Vehicle(rotors, airframe, self.props, self.mass if mass is None else mass,
                       self.inertia if inertia is None else inertia, air)


class Rules:
    '''How the transition is flown (see the module notes); angles in rad.'''

    def __init__(self, attitude='hold', alpha=np.radians(6.0), control='blend', V_stop=np.inf, V_0=None, V_1=None,
                 theta_hover=0.0, alpha_max=np.radians(12.0)):
        if attitude not in ATTITUDE_RULES:
            raise ValueError('Transition: the attitude rule must be one of %s' % ', '.join(ATTITUDE_RULES))
        self.attitude, self.alpha, self.control = attitude, float(alpha), control
        self.V_stop, self.theta_hover, self.alpha_max = float(V_stop), float(theta_hover), float(alpha_max)
        far = self.V_stop if np.isfinite(self.V_stop) else 20.0
        self.V_0 = 0.5 * far if V_0 is None else float(V_0)
        self.V_1 = far if V_1 is None else float(V_1)
        if not self.V_1 > self.V_0 >= 0:
            raise ValueError('Transition: the control blending must end at a higher speed than it starts')
        self.V_ramp = 0.5 * far

    def with_(self, **changes):
        keys = dict(attitude=self.attitude, alpha=self.alpha, control=self.control, V_stop=self.V_stop, V_0=self.V_0,
                    V_1=self.V_1, theta_hover=self.theta_hover, alpha_max=self.alpha_max)
        out = Rules(**{**keys, **changes})
        out.V_ramp = self.V_ramp if 'V_stop' not in changes else out.V_ramp
        return out

    def theta(self, V, gamma, alpha=None):
        '''the pitch attitude [rad] the rule asks for (alpha: instead of the held one)'''
        if self.attitude == 'level':
            return self.theta_hover
        a = self.alpha if alpha is None else alpha
        return self.theta_hover + (a + gamma - self.theta_hover) * smooth(V / self.V_ramp)


def path_velocity(V, gamma, phi, theta):
    '''the velocity (Nelson body axes) at the speed V climbing at gamma, without sideslip, and the angle of attack'''
    a, b = np.sin(theta), np.cos(phi) * np.cos(theta)
    alpha = np.arccos(np.clip(np.sin(gamma) / np.hypot(a, b), -1.0, 1.0)) - np.arctan2(b, a)
    return V * np.array([np.cos(alpha), 0.0, np.sin(alpha)]), float(alpha)


def idle_lift(vehicle, least):
    '''the thrust [N] of the idling lift rotors together'''
    return max(IDLE * vehicle.W, 1.3 * float(np.sum(least)))


class _Point:
    '''one trim point being solved: the residual and the state of the last evaluation'''

    def __init__(self, vehicle, alloc, V, gamma, accel, blow, mode, theta, on):
        self.v, self.alloc, self.V, self.gamma, self.accel, self.mode = vehicle, alloc, V, gamma, accel, mode
        self.theta, self.on = theta, on
        blow = blow or {}
        self.hub_blow = blow.get('hubs')
        self.airframe = vehicle.airframe.blown(blow.get('panels'))
        self.arm = max(vehicle.rotors.arm, 1e-3)
        self.c = None
        self.power = np.zeros(3)
        self.least, self.idle = 0.0, IDLE * vehicle.W

    def unpack(self, z):
        '''(L, moment demands, bank, pitch, propeller thrust) of the scaled unknowns'''
        W, m = self.v.W, z[1:4] * self.v.W * self.arm
        L = z[0] * W
        theta, T = self.theta, 0.0
        if self.mode == 'tilt':
            theta = z[5]
        elif self.mode == 'rule':
            T = z[5] * W
        else:                                     # idle, wing: L is known, z[0] is the attitude
            L, theta, T = self.idle, z[0], z[5] * W
        return L, m, z[4], theta, T

    def state(self, z):
        L, m, phi, theta, T = self.unpack(z)
        vel, alpha = path_velocity(self.V, self.gamma, phi, theta)
        thrust, surf = self.alloc.split(L, m, self.V, self.power, self.on, self.least)
        return dict(L=L, m=m, phi=phi, theta=theta, T_prop=T, v=vel, alpha=alpha, T=thrust, surf=surf)

    def residual(self, z):
        s, veh, zero = self.state(z), self.v, np.zeros(3)
        F, M, _ = self.airframe.wrench(s['v'], zero, 0.0, s['surf'], s['T_prop'])
        if self.on:
            T = np.where(veh.rotors.by_rpm, np.maximum(s['T'], self.least), s['T'])     # (while still iterating)
            self.c = veh.rotors.control_for(T, s['v'], zero, self.hub_blow, self.c)
            Fr, Mr, _ = veh.rotors.wrench(self.c, s['v'], zero, self.hub_blow)
            F, M = F + Fr.sum(axis=0), M + Mr.sum(axis=0)
        F = F + veh.W * gravity(s['phi'], s['theta'])
        if self.accel:
            F = F - veh.mass * self.accel * s['v'] / max(self.V, 1e-6)
        return np.concatenate([F / veh.W, M / (veh.W * self.arm)])

    def surface_power(self, z):
        '''the surfaces' effectiveness and the least rotor thrusts at the present state, once per step'''
        s = self.state(z)
        if self.on and np.any(self.v.rotors.by_rpm):
            self.least = self.v.rotors.least(s['v'], np.zeros(3), self.hub_blow)
            self.idle = idle_lift(self.v, self.least)
        self.power = self.airframe.power_of(s['v'], np.zeros(3), s['surf'], s['T_prop'])


def _solve(pt, z, active, max_iter=40):
    '''Newton's method on the active equations and unknowns: (z, residual, converged)'''
    rows = np.array([0, 1, 2] + [3 + a for a in range(3) if active[a]])
    cols = np.array([0] + [1 + a for a in range(3) if active[a]] + [4, 5])
    limit = np.array([0.4, 0.4, 0.4, 0.4, 0.15, 0.15 if pt.mode == 'tilt' else 0.4])
    if pt.mode in ('idle', 'wing'):
        limit[0] = 0.1
    for it in range(max_iter):
        pt.surface_power(z)
        r = pt.residual(z)
        if np.max(np.abs(r[rows])) < 1e-9:
            return z, r, True
        J = np.zeros((rows.size, cols.size))
        for k, j in enumerate(cols):
            e = np.zeros(6)
            e[j] = 1e-5
            J[:, k] = (pt.residual(z + e) - r)[rows] / 1e-5
        step = np.zeros(6)
        step[cols] = np.linalg.pinv(J, rcond=1e-10) @ -r[rows]
        z = z + step * min(1.0, float(np.min(limit / np.maximum(np.abs(step), 1e-12))))
        if np.max(np.abs(step)) < 1e-11:
            break
    r = pt.residual(z)
    return z, r, bool(np.max(np.abs(r[rows])) < 1e-6)


def _attempt(vehicle, alloc, V, gamma, accel, blow, mode, theta, on, start):
    '''solve one mode; dict with the state, or ok False and the reason'''
    pt = _Point(vehicle, alloc, V, gamma, accel, blow, mode, theta, on)
    W = vehicle.W
    if start is not None and start.get('ok') and start['mode'] == mode:
        z, pt.c = start['z'].copy(), start['c']
    else:
        z = np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        if start is not None and start.get('ok'):
            z = np.concatenate([[start['L'] / W], start['m'] / (W * pt.arm), [start['phi'], start['T_prop'] / W]])
            if on and start['c'] is not None:
                pt.c = start['c']
        if mode in ('idle', 'wing'):
            z[0] = start['theta'] if start is not None and start.get('ok') else theta
        elif not z[0] > 0:
            z[0] = 0.5
        if mode == 'tilt':
            z[5] = start['theta'] if start is not None and start.get('ok') else theta
    pt.power = np.ones(3)
    v0, _ = path_velocity(V, gamma, 0.0, theta if mode != 'tilt' else z[5])
    pt.power = pt.airframe.power_of(v0, np.zeros(3))
    active = alloc.available(pt.power, on)[1:]
    try:
        z, r, good = _solve(pt, z, active)
    except ValueError as err:
        return dict(ok=False, reason=str(err), mode=mode)
    if not good:
        return dict(ok=False, mode=mode, reason='no balance found' if on else 'the wing cannot carry the weight at this speed')
    s = pt.state(z)
    left = np.where(active, 0.0, r[3:] * W * pt.arm)
    return dict(s, ok=True, reason='', mode=mode, z=z, c=pt.c if on else None, left=left, power_of=pt.power, on=on,
                hub_blow=pt.hub_blow, airframe=pt.airframe, active=active, idle=pt.idle, least=pt.least)


def shaft_power(vehicle, tr):
    '''(lift rotors, propellers) [W] at a trim'''
    P = 0.0
    if tr['on']:
        P = float(np.sum(np.maximum(vehicle.rotors.wrench(tr['c'], tr['v'], np.zeros(3), tr['hub_blow'])[2]['P'], 0.0)))
    return P, vehicle.props.power(tr['T_prop'], tr['V'], vehicle.rho) if vehicle.props else 0.0


def trim_at(vehicle, rules, V, gamma=0.0, accel=0.0, blow=None, start=None, alloc=None, on=None):
    '''
    The trim at the speed V [m/s] and path angle gamma [rad]. start: a trim at a
    nearby point (quicker); blow: Wakes.wake_velocities; on: whether the lift rotors turn
    (None: below V_stop).

    Returns dict(ok, reason, mode, V, gamma, alpha, theta, phi [rad], v (3,), L, T (n,)
    [N], c (n,) (controls), T_max (n,), T_prop, T_prop_max [N], surf (3,) [rad],
    m (3,), left (3,) (moments nothing can balance) [N m], P_lift, P_prop [W],
    share (of the weight on the lift rotors), stall (wing CL / CL_max), over (limits that
    are passed), power_of, on, ...).
    '''
    veh = vehicle
    on = (V < rules.V_stop) if on is None else on
    if alloc is None:
        alloc = Allocation(veh.rotors, veh.airframe, rules.control, rules.V_0, rules.V_1, veh.W / max(veh.rotors.n, 1))
    pushed = veh.airframe.has_props and veh.props is not None
    theta, best = rules.theta(V, gamma), None

    def attempt(mode, th=theta):
        return _attempt(veh, alloc, V, gamma, accel, blow, mode, th, on, start)
    if not on:
        tr = attempt('wing') if pushed else dict(ok=False, mode='wing', reason='no propellers: the lift rotors cannot stop')
        if tr['ok'] and tr['T_prop'] < 0:
            tr = dict(ok=False, mode='wing', reason='the propellers would have to brake: the path is steeper than a glide')
    elif not pushed or V < 1e-6:
        tr = attempt('tilt')
    else:
        if rules.attitude == 'power' and V > 0:
            theta, best = _least_power(veh, rules, alloc, V, gamma, accel, blow, start, on)
        tr = attempt('rule', theta)
        if veh.airframe.winged and (not tr['ok'] or tr['L'] < tr['idle']):
            idling = attempt('idle', theta)       # (only when the wing then lifts less than at the rule's attitude)
            if tr['ok'] or (idling['ok'] and idling['theta'] <= theta + 1e-6):
                tr = idling
        if tr['ok'] and tr['T_prop'] < 0:
            tr = attempt('tilt', theta)
    tr.update(V=float(V), gamma=float(gamma), accel=float(accel), alloc=alloc, rules=rules, best=best)
    if not tr['ok']:
        return tr
    return _finish(veh, tr)


def _least_power(veh, rules, alloc, V, gamma, accel, blow, start, on):
    '''the pitch attitude [rad] of the lowest total shaft power (golden section over the angle of attack)'''
    lo = min(rules.theta_hover - gamma, 0.0) - np.radians(6.0) * smooth(V / rules.V_ramp)
    hi = max(rules.alpha_max, np.radians(2.0))
    kept = {'start': start}
    near = start.get('best') if start is not None and start.get('ok') else None
    if near is not None and abs(start['V'] - V) < 1e-6:    # (a neighbour at the same speed: look close to its answer)
        lo, hi = max(lo, near - np.radians(2.5)), min(hi, near + np.radians(2.5))
        if hi - lo < np.radians(1.0):
            lo, hi = hi - np.radians(1.0), hi

    def cost(alpha):
        tr = _attempt(veh, alloc, V, gamma, accel, blow, 'rule', alpha + gamma, on, kept['start'])
        if not tr['ok']:
            return 1e12 * (1.0 + abs(alpha))
        kept['start'] = tr
        tr['V'] = V
        # (outside what the propellers and the lift rotors can do: a growing penalty)
        bad = max(-tr['T_prop'], 0.0) + max(tr['idle'] - tr['L'], 0.0)
        P = sum(shaft_power(veh, dict(tr, T_prop=max(tr['T_prop'], 0.0))))
        return (P if np.isfinite(P) else 1e9) + 1e3 * bad
    g = 0.5 * (np.sqrt(5.0) - 1.0)
    a, b = lo, hi
    x1, x2 = b - g * (b - a), a + g * (b - a)
    f1, f2 = cost(x1), cost(x2)
    while b - a > np.radians(0.2):
        if f1 <= f2:
            b, x2, f2 = x2, x1, f1
            x1 = b - g * (b - a)
            f1 = cost(x1)
        else:
            a, x1, f1 = x1, x2, f2
            x2 = a + g * (b - a)
            f2 = cost(x2)
    best = 0.5 * (a + b)
    return rules.theta_hover + (best + gamma - rules.theta_hover) * smooth(V / (0.5 * rules.V_ramp)), best


def _finish(veh, tr):
    '''the limits, the power and what is passed'''
    zero, over = np.zeros(3), []
    if tr['on']:
        if np.min(tr['T']) <= 0:
            return dict(tr, ok=False, reason='%s would have to push down' % veh.rotors.names[int(np.argmin(tr['T']))])
        tr['T_max'] = veh.rotors.limits(tr['v'], zero, tr['hub_blow'])
        i = int(np.argmax(tr['T'] / tr['T_max']))
        if tr['T'][i] > tr['T_max'][i] * (1.0 + 1e-9):
            return dict(tr, ok=False, reason='%s needs %.1f N, its largest thrust there is %.1f N'
                                             % (veh.rotors.names[i], tr['T'][i], tr['T_max'][i]))
        _, _, tr['loads'] = veh.rotors.wrench(tr['c'], tr['v'], zero, tr['hub_blow'])
    else:
        tr['T_max'], tr['loads'] = np.full(veh.rotors.n, np.nan), None
    tr['T_prop_max'] = veh.props.largest(tr['V'], veh.rho) if veh.props else 0.0
    if tr['T_prop'] > tr['T_prop_max'] * (1.0 + 1e-9):
        return dict(tr, ok=False, reason='the propellers would need %.1f N, they give at most %.1f N at this speed'
                                         % (tr['T_prop'], tr['T_prop_max']))
    tr['P_lift'], tr['P_prop'] = shaft_power(veh, tr)
    tr['share'] = float(-(np.sum(tr['T'][:, None] * veh.rotors.a, axis=0) @ gravity(tr['phi'], tr['theta'])) / veh.W) if tr['on'] else 0.0
    tr['stall'] = veh.airframe.stall_use(tr['v']) if tr['V'] > 1e-3 else 0.0
    if tr['stall'] > 1.0:
        over.append('the wing is stalled')
    for name, d, top, has in zip(('ailerons', 'elevator', 'rudder'), tr['surf'], veh.airframe.d_max, veh.airframe.has):
        if has and abs(d) > top * (1.0 + 1e-6):
            over.append('%s at %.1f deg, the limit is %.0f deg' % (name, np.degrees(d), np.degrees(top)))
    if tr['on'] and np.max(np.abs(tr['surf'])) > 0:
        for name, d, top, has in zip(('ailerons', 'elevator', 'rudder'), tr['surf'], veh.airframe.d_max, veh.airframe.has):
            if has and abs(d) >= top * (1.0 - 1e-6):
                over.append('%s at its limit of %.0f deg' % (name, np.degrees(top)))
    tr['over'] = over
    return tr


def stop_speed(vehicle, rules, V_stall, V_max, typed=None):
    '''See the module notes. (speed [m/s] or inf, why (text))'''
    if typed is not None:
        return float(typed), 'typed in'
    if not (vehicle.airframe.winged and vehicle.airframe.has_props and vehicle.props):
        return np.inf, 'no wing or no propellers: the lift rotors never stop'
    low = MARGIN * V_stall
    held = {'hold': rules.alpha, 'level': rules.theta_hover, 'power': rules.alpha_max}[rules.attitude]
    start = [None]

    def spare(V):
        '''the held angle of attack minus the one the wing alone needs'''
        tr = trim_at(vehicle, rules, V, on=False, start=start[0])
        if not tr['ok']:
            return None
        start[0] = tr
        return held - tr['alpha']
    s = spare(low)
    if s is not None and s >= 0:
        return low, '%.1f times the stall speed' % MARGIN
    grid = np.linspace(low, max(V_max, 1.05 * low), 8)[1:]
    last = low
    for V in grid:
        s = spare(V)
        if s is not None and s >= 0:
            a, b = last, float(V)
            for _ in range(30):
                mid = 0.5 * (a + b)
                s = spare(mid)
                a, b = (a, mid) if s is not None and s >= 0 else (mid, b)
                if b - a < 1e-3:
                    break
            return b, 'the wing carries the weight at the attitude of the rule from here'
        last = float(V)
    return np.inf, 'the wing does not carry the weight below %.1f m/s at the attitude of the rule' % V_max

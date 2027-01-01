'''
The transition flown in time: hover, acceleration, cruise, deceleration, hover.

fly_transition(vehicle, rules, points, settings, hover_gains) -> dict of time histories
    points: Forward.forward_sweep results, the trims the pilot (here an autopilot)
    follows; they must reach the target speed.

The aircraft is the nonlinear model (ForwardDynamics.forces and rates_of_change), so it need
not follow the plan: a rotor or a surface at its limit, too little drag to brake or a height
loss show up. The autopilot
    speed     asks for the acceleration of the settings plus K_V times the speed error; the
              propellers give the force (0 to their largest thrust). When they cannot give
              it all, the aircraft speeds up more slowly: pitching down would help, but the
              wing would then not be ready when the lift rotors stop. They cannot brake, so
              slowing down is helped by pitching up while the lift rotors turn, at most
              TILT; on the wing alone only the drag slows it down. A multicopter does all of
              it by tilting
    height    holds the height of the start: with the lift, or, once the lift rotors are
              stopped, with the pitch attitude
    attitude  the trim's attitude at the present speed plus the above, held by the attitude and
              rate feedback of the stabiliser; bank and yaw rate are held at zero
Moments and lift go to the rotors and surfaces as in the trim (Allocation.split). The lift
rotors stop when the speed passes V_stop and start again below it. Motors, propellers and
surfaces follow their commands at once; the rotors' wakes on other parts are left out.

Integration: midpoint rule with DT; the commands change once per step.

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import G
from TransitionAnalysis.ForwardDynamics import forces, rates_of_change
from TransitionAnalysis.ForwardTrim import idle_lift

DT = 0.04                                         # s
K_V = 0.8                                         # 1/s, speed error -> acceleration
W_H = 0.8                                         # rad/s, frequency of the height hold (critically damped)
TILT = np.radians(8.0)                            # largest pitch-up for braking with lift rotors and wing
TILT_ROTOR = np.radians(20.0)                     # and of a multicopter
CLIMB_MAX = np.radians(4.0)                       # largest path angle the wing-borne height hold asks for
KEEP = 5                                          # every KEEP-th step is recorded
RESTARTS = 3                                      # so many restarts of the lift rotors while speeding up end the flight
PHASES = {'accelerate': 'speeding up', 'cruise': 'cruise', 'decelerate': 'slowing down', 'hover': 'hover'}


class _Plan:
    '''the trims against the speed, separately with the lift rotors turning and stopped'''

    def __init__(self, points, gains):
        self.rows = {}
        for on in (True, False):
            ok = [p for p in points if p['ok'] and p['trim']['on'] == on]
            if ok:
                V = np.array([p['V'] for p in ok])
                val = np.array([[p['trim']['theta'], p['trim']['L'], *p['trim']['m'], p['trim']['T_prop'], *p['trim']['power_of'],
                                 *[g[k] for k in ('K_phi', 'K_p', 'K_theta', 'K_q', 'K_r')],
                                 min(max(p['authority']['lift']['max'], 0.0), 1e9) if on else 0.0]
                                for p, g in ((p, gains(p)) for p in ok)])
                self.rows[on] = V, val

    def at(self, V, on):
        V_grid, val = self.rows[on]
        i = int(np.clip(np.searchsorted(V_grid, V) - 1, 0, max(len(V_grid) - 2, 0)))
        if len(V_grid) == 1:
            r = val[0]
        else:
            t = np.clip((V - V_grid[i]) / (V_grid[i + 1] - V_grid[i]), 0.0, 1.0)
            r = (1.0 - t) * val[i] + t * val[i + 1]
        return dict(theta=r[0], L=r[1], m=r[2:5], T_prop=r[5], power=r[6:9], K=r[9:14], spare=r[14])


def fly_transition(vehicle, rules, points, settings, hover_gains=None):
    '''
    settings: sim_V (target speed [m/s]), sim_accel [m/s^2], sim_hold (time at the target
    speed [s]) of Main.TRANSITION. points: with the gains of the stabiliser (forward_point's
    gains; suggested ones when it is off); hover_gains: used instead when settings gains = 'hover'.

    Returns dict(ok, reason, t, V, h (height change), x, theta, alpha, gamma [deg], q [deg/s], L, T (k, n), T_max (k, n),
    T_prop, surf (k, 3) [deg], P_lift, P_prop [W], phase (k,), stops [(t, 'stop' or 'start')],
    E_lift, E_prop [Wh], notes, V_target, V_stop).
    '''
    veh = vehicle
    rot = veh.rotors
    V_end = float(settings['sim_V'])
    good = [p for p in points if p['ok']]
    out = dict(ok=False, reason='', V_target=V_end, V_stop=rules.V_stop, notes=[])
    if not good or good[0]['V'] > 1e-6:
        return dict(out, reason='the design cannot hover, so there is nothing to start from')
    # the trims must reach the target speed without a gap
    reach = 0.0
    for p in points:
        if not p['ok']:
            break
        reach = p['V']
    if reach < V_end - 1e-6:
        why = next(p['reason'] for p in points if not p['ok']) if any(not p['ok'] for p in points) else 'the speeds end there'
        return dict(out, reason='no trim above %.1f m/s: %s' % (reach, why))
    accel = float(settings['sim_accel'])
    if not (accel > 0 and V_end > 0):
        return dict(out, reason='the target speed and the acceleration must be positive')

    def gains(p):
        return hover_gains if hover_gains is not None and settings['gains'] == 'hover' else p['gains']
    plan = _Plan([p for p in points if p['V'] <= V_end + 5.0], gains)
    winged = veh.airframe.has_props and veh.props is not None
    alloc = good[0]['trim']['alloc']

    x = np.concatenate([np.zeros(6), [good[0]['trim']['phi'], good[0]['trim']['theta']]])
    x[:3] = good[0]['trim']['v']
    c = good[0]['trim']['c'].copy()
    zero = np.zeros(3)
    h, s, t, on, phase, V_ref, adot, brake = 0.0, 0.0, 0.0, True, 'accelerate', 0.0, 0.0, 0.0
    until, stops, log, short = None, [], [], {}
    d_max = veh.airframe.d_max
    T_c = rot.control_slopes(c, x[:3], zero)
    limits = rot.limits(x[:3], zero)
    least = rot.least(x[:3], zero)
    t_max = 2.0 * V_end / accel + float(settings['sim_hold']) + 90.0
    k = 0
    while t < t_max:
        v, om, phi, theta = x[:3], x[3:6], x[6], x[7]
        V = float(np.linalg.norm(v))
        climb = float(v[0] * np.sin(theta) - (v[1] * np.sin(phi) + v[2] * np.cos(phi)) * np.cos(theta))
        forward = float(v[0] * np.cos(theta) + v[2] * np.sin(theta))     # along the ground (no sideslip)

        # the phases
        if phase == 'accelerate' and forward > V_end - 0.3:
            phase, until = 'cruise', t + float(settings['sim_hold'])
        elif phase == 'cruise' and t >= until:
            phase = 'decelerate'
        elif phase == 'decelerate' and forward < 0.3:
            phase, until = 'hover', t + 5.0
        elif phase == 'hover' and t >= until:
            break
        want = {'accelerate': accel, 'decelerate': -accel}.get(phase, 0.0)
        aim = {'accelerate': V_end, 'cruise': V_end, 'decelerate': 0.0, 'hover': 0.0}[phase]
        V_ref = float(np.clip(V_ref + want * DT, max(forward - 1.0, 0.0), forward + 1.0))
        V_ref = min(V_ref, V_end)
        if abs(V_ref - aim) < 1e-9 or phase in ('cruise', 'hover'):
            want, V_ref = 0.0, aim if abs(aim - forward) < 1.0 else V_ref

        # the lift rotors stop and start
        if on and winged and V >= rules.V_stop:
            on = False
            stops.append((t, 'stop'))
        elif not on and V < rules.V_stop - 0.2:
            on = True
            stops.append((t, 'start'))
            c = None
            if phase == 'accelerate' and sum(what == 'start' for _, what in stops) >= RESTARTS:
                return _done(veh, dict(out, reason='the lift rotors keep stopping and starting at %.1f m/s: without them the '
                                                   'aircraft slows down again, so they stop too early' % V), log, stops, short)
        p = plan.at(forward, on) if on in plan.rows else plan.at(forward, not on)

        # speed
        push = veh.mass * (want + K_V * (V_ref - forward))
        T_prop, tilt = 0.0, 0.0
        if winged:
            top = veh.props.largest(V, veh.rho)
            T_prop = float(np.clip(p['T_prop'] + push, 0.0, top))
            if p['T_prop'] + push > top:
                short['the propellers are at their largest thrust'] = short.get('the propellers are at their largest thrust', 0.0) + DT
            missing = p['T_prop'] + push - T_prop
            if on:
                brake += DT / 0.5 * (-missing / max(p['L'], 0.3 * veh.W) - brake)
                tilt = float(np.clip(brake, 0.0, TILT))
        else:
            tilt = float(np.clip(-np.arctan(push / veh.W), -TILT_ROTOR, TILT_ROTOR))
        theta_ref = p['theta'] + tilt

        # height
        if on:
            L = p['L'] + veh.mass * (-W_H ** 2 * h - 2.0 * W_H * climb)
            if not winged:
                L = L * np.cos(p['theta']) / np.cos(theta_ref)
            L = float(np.clip(L, idle_lift(veh, least), p['L'] + p['spare'] if np.isfinite(p['spare']) else 3.0 * veh.W))
        else:
            L = 0.0
            ask = float(np.clip((-W_H ** 2 * h - 2.0 * W_H * climb) / G * 1.0, -CLIMB_MAX, CLIMB_MAX))
            theta_ref = p['theta'] + ask

        # attitude
        K = p['K']
        m = p['m'] + np.array([-K[0] * phi - K[1] * om[0], -K[2] * (theta - theta_ref) - K[3] * om[1], -K[4] * om[2]])
        T, surf = alloc.split(L, m, V, p['power'], on, least)
        surf = np.clip(surf, -d_max, d_max)
        if on:
            if k % KEEP == 0 or c is None:
                limits, least = rot.limits(v, zero), rot.least(v, zero)
            T = np.clip(T, np.minimum(least, 0.97 * limits), 0.97 * limits)
            if c is None:
                try:
                    c = rot.control_for(T, v, zero)
                except ValueError as err:
                    return _done(veh, dict(out, reason='the lift rotors cannot start at %.1f m/s: %s' % (V, err)), log, stops, short)
                T_c = rot.control_slopes(c, v, zero)
            else:                                 # one Newton step per time step, from the last controls
                if k % KEEP == 0:
                    T_c = np.maximum(rot.control_slopes(c, v, zero), 0.05 * np.abs(T_c))
                Vz, U, _ = rot.flow(v, zero)
                now = rot._loads(*rot.theta_speed(c), U, Vz)['T']
                c = c + np.clip((T - now) / T_c, -3.0 if not rot.by_rpm.any() else -300.0, 3.0 if not rot.by_rpm.any() else 300.0)
            for name, use in zip(rot.names, T / limits):
                if use > 0.95:
                    short['%s at its largest thrust' % name] = short.get('%s at its largest thrust' % name, 0.0) + DT
        for name, d, top_d, has in zip(('ailerons', 'elevator', 'rudder'), surf, d_max, veh.airframe.has):
            if has and abs(d) > 0.98 * top_d:
                short['the %s at the largest deflection' % name] = short.get('the %s at the largest deflection' % name, 0.0) + DT
        if winged and V > 2.0 and veh.airframe.stall_use(v) > 1.0:
            short['the wing is stalled'] = short.get('the wing is stalled', 0.0) + DT

        # one step of the midpoint rule
        def change(z):
            parts, L_now = forces(veh, z[:3], z[3:6], c, surf, T_prop, on, adot)
            F, M = (sum(q[i] for q in parts.values()) for i in (0, 1))
            return rates_of_change(veh, F, M, z[:3], z[3:6], z[6], z[7]), L_now
        try:
            d1, now = change(x)
            d2, _ = change(x + 0.5 * DT * d1)
        except ValueError as err:
            return _done(veh, dict(out, reason='it goes wrong after %.1f s: %s' % (t, err)), log, stops, short)
        if k % KEEP == 0:
            a = float(np.degrees(np.arctan2(v[2], v[0]))) if V > 0.5 else np.nan
            log.append((t, V if forward >= 0 else -V, h, s, np.degrees(theta), a, np.degrees(np.arctan2(climb, max(forward, 1e-9))) if V > 0.5 else 0.0,
                        np.degrees(om[1]), L, T if on else np.zeros(rot.n), limits if on else np.full(rot.n, np.nan), T_prop,
                        np.degrees(surf), float(np.sum(np.maximum(now['P'], 0.0))) if on else 0.0,
                        veh.props.power(T_prop, V, veh.rho) if winged else 0.0, phase))
        V2 = v[0] ** 2 + v[2] ** 2
        adot = float((v[0] * d2[2] - v[2] * d2[0]) / V2) if V2 > 1.0 else 0.0
        x = x + DT * d2
        h, s, t, k = h + DT * climb, s + DT * forward, t + DT, k + 1
        if abs(x[7]) > np.radians(60.0) or abs(x[6]) > np.radians(60.0) or abs(h) > 200.0:
            return _done(veh, dict(out, reason='the aircraft is lost after %.1f s at %.1f m/s (pitch %.0f°, bank %.0f°, height %+.0f m)'
                                               % (t, V, np.degrees(x[7]), np.degrees(x[6]), h)), log, stops, short)
    else:
        return _done(veh, dict(out, reason='not finished after %.0f s (still %s)' % (t_max, PHASES[phase])), log, stops, short)
    return _done(veh, dict(out, ok=True), log, stops, short)


def _done(veh, out, log, stops, short):
    '''the lists of the log as arrays, the energy and the remarks'''
    keys = ('t', 'V', 'h', 'x', 'theta', 'alpha', 'gamma', 'q', 'L', 'T', 'T_max', 'T_prop', 'surf', 'P_lift', 'P_prop', 'phase')
    out.update({key: np.array([row[i] for row in log]) for i, key in enumerate(keys)}, stops=stops)
    t = out['t']
    for key in ('lift', 'prop'):
        P = np.nan_to_num(out['P_' + key])
        out['E_' + key] = float(np.sum(0.5 * (P[1:] + P[:-1]) * np.diff(t)) / 3600.0) if t.size > 1 else 0.0
    out['notes'] = ['%s for %.1f s' % (what, dt) for what, dt in short.items() if dt > 0.1]
    if t.size:
        i = int(np.argmax(np.abs(out['h'])))
        out['h_worst'] = float(out['h'][i])
        out['notes'].append('largest height error %+.2f m at %.1f s (%.1f m/s)' % (out['h'][i], t[i], out['V'][i]))
    return out

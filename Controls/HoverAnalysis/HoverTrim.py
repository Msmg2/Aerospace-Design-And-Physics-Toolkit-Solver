'''
Hover trim: the thrust of every lift rotor and the attitude that hold the
aircraft still (or in a steady vertical climb).

place(rotors, cg)            the rotors in Nelson's body axes about the CG
hover_trim(rotors, groups, mass, cg, air, climb, exact)
    Unknowns: the thrust of every rotor, the bank and pitch angles. Equations:
    no net force and no net moment, the torque of every rotor on the airframe
    included. More unknowns than equations: the solution nearest to equal
    thrusts and a level attitude (least squares), as MulticopterFrame.
    HoverBalance, which leaves the torques out. When the rotors cannot balance
    the yawing moment (for example three rotors), it is left over and reported
    and the other five equations are met.
limits_along(trim, trim_2)   how far a change can go before a rotor stops or
                             reaches its largest thrust

A rotor is a dict(name, group, hub, axis (aircraft frame), spin (+1
counter-clockwise from above, -1), download = [(k, point)]): k is the download
of its wake on a surface as a fraction of its thrust, acting at point against
the thrust axis.

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import G, cross, to_nelson


def place(rotors, cg):
    '''copies of the rotors with r (hub about the CG), a (thrust axis) and down = [(k, r)], Nelson's body axes'''
    out = []
    for rot in rotors:
        a = to_nelson(np.asarray(rot['axis'], dtype=float))
        out.append(dict(rot, r=to_nelson(np.asarray(rot['hub'], dtype=float) - cg), a=a / np.linalg.norm(a),
                        down=[(float(k), to_nelson(np.asarray(p, dtype=float) - cg))
                              for k, p in rot.get('download', ())]))
    return out


def gravity(phi, theta):
    '''the direction of gravity in body axes'''
    return np.array([-np.sin(theta), np.cos(theta) * np.sin(phi), np.cos(theta) * np.cos(phi)])


def thrust_arm(rot):
    '''force and moment per newton of thrust, the download included'''
    F, M = rot['a'].copy(), cross(rot['r'], rot['a'])
    for k, p in rot['down']:
        F = F - k * rot['a']
        M = M - k * cross(p, rot['a'])
    return F, M


def _solve(placed, groups, W, air, climb, with_yaw, exact):
    '''the trim iterations: (T, phi, theta, residual (6,) with moments / arm, arm)'''
    n = len(placed)
    arm = max(np.max([np.linalg.norm(r['r']) for r in placed]), 1e-6)
    unit = np.array([thrust_arm(r)[0] for r in placed]), np.array([thrust_arm(r)[1] for r in placed])
    z = np.concatenate([np.full(n, 1.0 / n), [0.0, 0.0]])        # thrusts / W, bank, pitch

    def axial_speed(phi, theta):
        v = -climb * gravity(phi, theta)
        return [float(v @ r['a']) for r in placed]

    def torques(T, Vz):
        found = {}                                # (rotors at one thrust share the answer)
        out = []
        for r, t, v in zip(placed, T, Vz):
            key = (r['group'], round(max(t, 1e-3 * W / n), 9), round(v, 12))
            if key not in found:
                found[key] = groups[key[0]].torque(key[1], air, key[2], exact)
            out.append(found[key])
        return np.array(out).T

    def residual(z, Q):
        T = z[:n] * W
        F = T @ unit[0] + W * gravity(z[n], z[n + 1])
        M = T @ unit[1] - sum(r['spin'] * q * r['a'] for r, q in zip(placed, Q))
        return np.concatenate([F / W, M / (W * arm)])
    rows = slice(0, 6 if with_yaw else 5)
    for _ in range(30):
        T = z[:n] * W
        Vz = axial_speed(z[n], z[n + 1])
        Q, slope = torques(T, Vz)
        r0 = residual(z, Q)
        J = np.zeros((6, n + 2))
        for i, rot in enumerate(placed):
            J[:3, i] = unit[0][i]
            J[3:, i] = (unit[1][i] - rot['spin'] * slope[i] * rot['a']) / arm
        for j, d in ((n, (1e-6, 0.0)), (n + 1, (0.0, 1e-6))):
            J[:3, j] = (gravity(z[n] + d[0], z[n + 1] + d[1]) - gravity(z[n], z[n + 1])) / 1e-6
        step = np.linalg.pinv(J[rows], rcond=1e-9) @ -r0[rows]
        z = z + step
        if np.max(np.abs(step)) < 1e-9:
            break
    T = z[:n] * W
    return T, z[n], z[n + 1], residual(z, torques(T, axial_speed(z[n], z[n + 1]))[0]), arm


def hover_trim(rotors, groups, mass, cg, air, climb=0.0, exact=True, slopes=True):
    '''
    rotors : see the module notes;  groups : {name: HoverRotor}
    mass [kg], cg (3,) [m, aircraft frame], air (rho, a_sound, mu_air)
    climb  : steady vertical climb speed [m/s] (0 = hover)
    exact  : False interpolates the torques and the slopes over the collective
             (sweeps); slopes False leaves the slopes out (only the thrusts)

    Returns dict(ok, reason (text, '' when ok), rotors (placed, each with T [N],
    and with slopes c = its HoverRotor.coefficients), T (n,), phi, theta [rad],
    v0 (3,) [m/s, body axes], yaw_left [N m], climb, cg, mass, W [N]).
    '''
    cg = np.asarray(cg, dtype=float)
    W = mass * G
    placed = place(rotors, cg)
    out = dict(ok=False, reason='', rotors=placed, T=np.full(len(placed), np.nan), phi=0.0, theta=0.0,
               v0=np.array([0.0, 0.0, -climb]), yaw_left=0.0, climb=float(climb), cg=cg, mass=float(mass), W=W)
    if not placed:
        return dict(out, reason='no lift rotors')
    if climb < 0:
        return dict(out, reason='descent is not covered')
    for rot in placed:
        if sum(k for k, _ in rot['down']) >= 1.0:
            return dict(out, reason='the download of %s on the surfaces is as large as its thrust (its wake lands on a '
                                    'surface, or the drag coefficient is too high)' % rot['name'])
    try:
        T, phi, theta, res, arm = _solve(placed, groups, W, air, climb, True, exact)
        if np.max(np.abs(res)) > 1e-6:
            T, phi, theta, res, arm = _solve(placed, groups, W, air, climb, False, exact)
    except ValueError as err:
        return dict(out, reason=str(err))
    out.update(T=T, phi=float(phi), theta=float(theta), v0=-climb * gravity(phi, theta))
    if np.max(np.abs(res[:5])) > 1e-6:
        return dict(out, reason='the lift rotors cannot balance the aircraft (too few of them, or all in one line)')
    if np.min(T) <= 0:
        return dict(out, reason='%s would have to push down: the CG lies outside the lift rotors'
                                % placed[int(np.argmin(T))]['name'])
    out['yaw_left'] = float(res[5] * W * arm)
    for rot, t in zip(placed, T):
        rot['T'] = float(t)
        rot['Vz'] = float(out['v0'] @ rot['a'])
        rot['T_max'] = groups[rot['group']].thrust_limit(air, rot['Vz'])
        if t > rot['T_max'] * (1.0 + 1e-9):
            return dict(out, reason='%s needs %.1f N, its largest thrust is %.1f N' % (rot['name'], t, rot['T_max']))
    if slopes:
        try:
            found = {}
            for rot in placed:
                key = (rot['group'], round(rot['T'], 8), round(rot['Vz'], 12))
                if key not in found:
                    found[key] = groups[key[0]].coefficients(key[1], air, key[2], exact)
                rot['c'] = found[key]
        except (ValueError, RuntimeError) as err:
            return dict(out, reason=str(err))
    return dict(out, ok=True)


def limits_along(T, T_2, T_max, share=0.98):
    '''
    The rotor thrusts T become T_2 when some quantity grows by 1. Returns
    (down, up): how much it can fall and grow, linearly, before a thrust
    reaches 0 or T_max, times share.
    '''
    slope = np.asarray(T_2, dtype=float) - T
    up, down = np.inf, np.inf
    for t, s, top in zip(T, slope, T_max):
        if s > 1e-12:
            up, down = min(up, (top - t) / s), min(down, t / s)
        elif s < -1e-12:
            up, down = min(up, t / -s), min(down, (top - t) / -s)
    return share * down, share * up

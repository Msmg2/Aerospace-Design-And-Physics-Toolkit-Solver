'''
The rigid-body motion about a trim in forward flight: the nonlinear equations,
their numerical Jacobian and its breakdown by part of the aircraft.

States x = (u, v, w, p, q, r, phi, theta) as in hover (HoverAnalysis.HoverDynamics),
Nelson's body axes. Commands: lift [N], roll, pitch, yaw [N m] (Allocation.command
shares them between the lift rotors and the surfaces) and the propellers' thrust [N].

forces(vehicle, state)       every part's force and moment: {part: (F, M)}
linearise_forward(vehicle, trim)
    A and B by central differences at the trim (the AE695 pattern), with the
    share of every group of parts (PARTS) in A.
    The downwash reaches the tail late, so the forces also depend on the rate of
    the angle of attack, itself part of dx/dt. With n = d(dx/dt)/d(alpha-dot)
    and alpha-dot = g dx/dt this makes A = (I - n g)^-1 A_0; at every speed it
    then gives the same roots as Nelson's matrices of Stage 2 when the lift
    rotors are stopped. The parts are multiplied by the same matrix, so they
    still add up to A.
    Held at the trim: the collectives (or speeds), the surfaces, the propellers'
    collective (their thrust changes with the speed) and the wakes' velocities.
FORWARD_DERIVATIVES          the named entries of A

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import G, cross
from HoverAnalysis.HoverDynamics import STATES
from HoverAnalysis.HoverTrim import gravity

COMMANDS = ('lift', 'roll', 'pitch', 'yaw', 'thrust')
COMMAND_UNITS = ('N', 'N m', 'N m', 'N m', 'N')
PARTS = {'rotors': 'Lift rotors', 'wing': 'Main wing', 'htail': 'Horizontal tail', 'vtail': 'Vertical tail',
         'other': 'Other surfaces', 'body': 'Bodies', 'power': 'Propellers', 'inertia': 'Inertia and gravity'}
# (name, equation, state, unit, meaning, sign of a stable or damping value: -1, +1 or None)
FORWARD_DERIVATIVES = (
    ('Xu', 'u', 'u', '1/s', 'speed damping', -1),
    ('Zw', 'w', 'w', '1/s', 'heave damping', -1),
    ('Mu', 'q', 'u', 'rad/(m s)', 'pitch with forward speed', None),
    ('Mw', 'q', 'w', 'rad/(m s)', 'pitch stiffness', -1),
    ('Mq', 'q', 'q', '1/s', 'pitch damping', -1),
    ('Yv', 'v', 'v', '1/s', 'side force with sideslip', -1),
    ('Lv', 'p', 'v', 'rad/(m s)', 'dihedral effect', -1),
    ('Nv', 'r', 'v', 'rad/(m s)', 'weathercock stiffness', 1),
    ('Lp', 'p', 'p', '1/s', 'roll damping', -1),
    ('Nr', 'r', 'r', '1/s', 'yaw damping', -1),
    ('Xw', 'u', 'w', '1/s', 'forward force with vertical speed', None),
    ('Zu', 'w', 'u', '1/s', 'vertical force with speed', None),
    ('Zq', 'w', 'q', 'm/(s rad)', 'vertical force with pitch rate', None),
    ('Lr', 'p', 'r', '1/s', 'roll with yaw rate', None),
    ('Np', 'r', 'p', '1/s', 'yaw with roll rate', None))


def forces(vehicle, v, om, c, surf, T_prop, on, adot=0.0, blow=None, airframe=None, ref=None):
    '''
    {part: (F, M)}: 'rotors' and every component of the airframe by name (Nelson's
    body axes, about the CG), and the rotors' loads (or None). v, om: velocity and
    rates; c: the rotors' controls; surf: (da, de, dr) [rad]; T_prop [N]; blow: the air
    velocity at the hubs; airframe: with its wakes; ref: see Airframe.wrench.
    '''
    _, _, parts = (airframe or vehicle.airframe).wrench(v, om, adot, surf, T_prop, ref)
    loads = None
    if on:
        F, M, loads = vehicle.rotors.wrench(c, v, om, blow)
        parts = dict(parts, rotors=(F.sum(axis=0), M.sum(axis=0)))
    return parts, loads


def rates_of_change(vehicle, F, M, v, om, phi, theta):
    '''dx/dt (8,) under the force F and moment M (without gravity)'''
    dv = F / vehicle.mass + G * gravity(phi, theta) - cross(om, v)
    dom = vehicle.J_inv @ (M - cross(om, vehicle.J @ om))
    p, q, r = om
    turn = q * np.sin(phi) + r * np.cos(phi)
    return np.concatenate([dv, dom, [p + np.tan(theta) * turn, q * np.cos(phi) - r * np.sin(phi)]])


def _trim_forces(vehicle, tr, x, dc=0.0, dsurf=0.0, dT=0.0, adot=0.0):
    return forces(vehicle, x[:3], x[3:6], None if tr['c'] is None else tr['c'] + dc, tr['surf'] + dsurf, tr['T_prop'] + dT,
                  tr['on'], adot, tr['hub_blow'], tr['airframe'], tr['ref'])[0]


def linearise_forward(vehicle, tr):
    '''
    tr: a ForwardTrim.trim_at result (ok). Returns dict(A (8, 8), B (8, 5), parts {group:
    (8, 8)}, residual (largest |dx/dt| at the trim), J, J_inv, T_c (d thrust / d control
    of every rotor, or None), commands (which exist)).
    '''
    veh = vehicle
    slope = veh.props.slope(tr['T_prop'], tr['V'], veh.rho) if veh.props else 0.0
    tr['ref'] = (tr['alpha'], max(tr['V'], 1e-3), slope)
    x0 = np.concatenate([tr['v'], np.zeros(3), [tr['phi'], tr['theta']]])
    groups = dict(veh.airframe.groups(), rotors='rotors')
    # (near hover a smaller speed step: the airframe's force grows with the square of the speed)
    steps = np.array([1e-2 if tr['V'] > 1.0 else 1e-4] * 3 + [1e-3] * 3 + [1e-5] * 2)
    shares = {}

    def change(parts_up, parts_down, h):
        '''{group: the change of dx/dt per unit}, from the parts' forces'''
        out = {}
        for name in parts_up:
            dF, dM = ((parts_up[name][k] - parts_down[name][k]) / h for k in (0, 1))
            col = np.concatenate([dF / veh.mass, veh.J_inv @ dM, [0.0, 0.0]])
            g = groups[name]
            out[g] = out.get(g, 0.0) + col
        return out
    for j, h in enumerate(steps):
        e = np.zeros(8)
        e[j] = h
        if j < 6:
            for g, col in change(_trim_forces(veh, tr, x0 + e), _trim_forces(veh, tr, x0 - e), 2.0 * h).items():
                shares.setdefault(g, np.zeros((8, 8)))[:, j] = col
        up, down = x0 + e, x0 - e
        zero = np.zeros(3)
        shares.setdefault('inertia', np.zeros((8, 8)))[:, j] = (
            rates_of_change(veh, zero, zero, up[:3], up[3:6], up[6], up[7])
            - rates_of_change(veh, zero, zero, down[:3], down[3:6], down[6], down[7])) / (2.0 * h)

    # the late downwash: L = (I - n g)^-1
    L = np.eye(8)
    V2 = float(x0[0] ** 2 + x0[2] ** 2)
    if veh.airframe.winged and V2 > 0.25:
        h = 0.01
        n = sum(change(_trim_forces(veh, tr, x0, adot=h), _trim_forces(veh, tr, x0, adot=-h), 2.0 * h).values())
        g = np.zeros(8)
        g[0], g[2] = -x0[2] / V2, x0[0] / V2
        L = np.linalg.inv(np.eye(8) - np.outer(n, g))
    parts = {g: L @ P for g, P in shares.items()}

    # the commands
    B = np.zeros((8, 5))
    dT, dsurf = tr['alloc'].command(tr['V'], tr['power_of'], tr['on'])
    T_c = veh.rotors.control_slopes(tr['c'], tr['v'], np.zeros(3), tr['hub_blow']) if tr['on'] else None
    size = 1e-3 * veh.W * np.array([1.0, veh.rotors.arm, veh.rotors.arm, veh.rotors.arm])
    for j in range(4):
        h = size[j]
        dc = dT[:, j] / T_c * h if tr['on'] else 0.0
        if np.any(dc != 0) or np.any(dsurf[:, j] != 0):
            B[:, j] = sum(change(_trim_forces(veh, tr, x0, dc, dsurf[:, j] * h),
                                 _trim_forces(veh, tr, x0, -dc, -dsurf[:, j] * h), 2.0 * h).values())
    if veh.props:
        h = 1e-3 * veh.W
        B[:, 4] = sum(change(_trim_forces(veh, tr, x0, dT=h), _trim_forces(veh, tr, x0, dT=-h), 2.0 * h).values())
    F, M = (sum(f[k] for f in _trim_forces(veh, tr, x0).values()) for k in (0, 1))
    left = rates_of_change(veh, F, M - tr['left'], x0[:3], x0[3:6], x0[6], x0[7])
    return dict(A=sum(parts.values()), B=L @ B, parts=parts, residual=float(np.max(np.abs(left))), J=veh.J, J_inv=veh.J_inv,
                T_c=T_c, commands=dict(zip(COMMANDS[:4], tr['alloc'].available(tr['power_of'], tr['on']))))


def forward_derivatives(lin):
    '''{name: dict(total, parts {group: value}, unit, meaning, sign)} of the FORWARD_DERIVATIVES'''
    out = {}
    for name, eq, st, unit, meaning, sign in FORWARD_DERIVATIVES:
        i, j = STATES.index(eq), STATES.index(st)
        out[name] = dict(total=float(lin['A'][i, j]), parts={k: float(P[i, j]) for k, P in lin['parts'].items()},
                         unit=unit, meaning=meaning, sign=sign)
    return out

'''
The rigid-body motion about hover: the nonlinear equations, their numerical
Jacobian and the breakdown of the stability derivatives.

States x = (u, v, w, p, q, r, phi, theta): velocities [m/s] and rates [rad/s]
in Nelson's body axes (x forward, y right, z down), bank and pitch [rad]. The
heading does not enter the equations. Controls: one per lift rotor, the change
of its collective [deg] or of its speed [rpm].

    m (dV/dt + omega x V) = F + m g (direction of gravity)
    J domega/dt + omega x J omega = M

rotor_wrench(rotor, v, omega, dc, effects)
    Force and moment of one rotor about the CG. The hub moves at v + omega x r:
    its speed along the thrust axis changes T and Q, its speed U in the disk
    plane gives the in-plane force (H against the motion, Y to the side) and
    the hub moments; turning the airframe about the axis changes the speed of
    the blades through the air; the spinning rotor resists being turned. The
    side force, the rolling hub moment and the torque change sign with the
    direction of rotation.
equations(x, dc, trim, J)     dx/dt of the nonlinear model
linearise(trim, J)
    A and B by central differences of the equations at the trim (the AE695
    pattern), and the share of every effect (EFFECTS) in A, which add up to it
DERIVATIVES                   the named entries of A

Not included: the drag of the airframe (it grows with the square of the speed,
so its slope at hover is zero), propellers (stopped) and wings (no flow).

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import G, cross
from HoverAnalysis.HoverTrim import gravity, thrust_arm

STATES = ('u', 'v', 'w', 'p', 'q', 'r', 'phi', 'theta')
STATE_UNITS = ('m/s', 'm/s', 'm/s', 'rad/s', 'rad/s', 'rad/s', 'rad', 'rad')
EFFECTS = {'thrust': 'Thrust with axial speed', 'inplane': 'In-plane rotor forces', 'hub': 'Hub moments',
           'torque': 'Torque and blade speed', 'gyro': 'Spinning rotors', 'body': 'Inertia and gravity'}
ROTOR_EFFECTS = ('thrust', 'inplane', 'hub', 'torque', 'gyro')

# (name, equation, state, unit, meaning, sign of a stable or damping value: -1, +1 or None)
DERIVATIVES = (
    ('Xu', 'u', 'u', '1/s', 'drag damping, forward', -1),
    ('Yv', 'v', 'v', '1/s', 'drag damping, sideways', -1),
    ('Zw', 'w', 'w', '1/s', 'heave damping', -1),
    ('Mu', 'q', 'u', 'rad/(m s)', 'pitch with forward speed', None),
    ('Lv', 'p', 'v', 'rad/(m s)', 'roll with sideways speed', None),
    ('Mq', 'q', 'q', '1/s', 'pitch damping', -1),
    ('Lp', 'p', 'p', '1/s', 'roll damping', -1),
    ('Nr', 'r', 'r', '1/s', 'yaw damping', -1),
    ('Mw', 'q', 'w', 'rad/(m s)', 'pitch with vertical speed', None),
    ('Zq', 'w', 'q', 'm/(s rad)', 'heave with pitch rate', None),
    ('Xq', 'u', 'q', 'm/(s rad)', 'surge with pitch rate', None),
    ('Yp', 'v', 'p', 'm/(s rad)', 'sway with roll rate', None),
    ('Nv', 'r', 'v', 'rad/(m s)', 'yaw with sideways speed', None),
    ('Lr', 'p', 'r', '1/s', 'roll with yaw rate', None),
    ('Np', 'r', 'p', '1/s', 'yaw with roll rate', None))


def inertia_tensor(I):
    '''the inertia tensor in Nelson's body axes from dict(Ixx, Iyy, Izz, Ixz[, Ixy, Iyz]) (products without a minus sign)'''
    Ixy, Iyz, Ixz = I.get('Ixy', 0.0), I.get('Iyz', 0.0), I['Ixz']
    return np.array([[I['Ixx'], -Ixy, -Ixz], [-Ixy, I['Iyy'], -Iyz], [-Ixz, -Iyz, I['Izz']]], dtype=float)


def rotor_wrench(rot, v, om, dc=0.0, effects=ROTOR_EFFECTS):
    '''(F, M) of one trimmed rotor (HoverTrim.hover_trim) at the CG velocity v, rates om and control change dc'''
    c, a, s = rot['c'], rot['a'], rot['spin']
    vh = v + cross(om, rot['r'])
    Vz = float(vh @ a)
    Vp = vh - Vz * a                              # in the disk plane; the air flows along -Vp
    dV, dW = Vz - rot['Vz'], s * float(om @ a)
    T, Q = c['T'] + c['T_c'] * dc, c['Q'] + c['Q_c'] * dc
    if 'thrust' in effects:
        T += c['T_V'] * dV
    if 'torque' in effects:
        T += c['T_W'] * dW
        Q += c['Q_V'] * dV + c['Q_W'] * dW
    F1, M1 = thrust_arm(rot)
    F, M = T * F1, T * M1 - s * Q * a
    side = cross(a, Vp)
    if 'inplane' in effects:
        f = -c['H_U'] * Vp - s * c['Y_U'] * side
        F, M = F + f, M + cross(rot['r'], f)
    if 'hub' in effects:
        M = M + s * c['l_U'] * Vp - c['m_U'] * side
    if 'gyro' in effects:
        M = M - cross(om, c['I_rotor'] * c['W'] * s * a)
    return F, M


def equations(x, dc, trim, J, J_inv, effects=ROTOR_EFFECTS):
    '''dx/dt (8,) of the nonlinear rigid-body model; x: the full states (not changes), dc (n,)'''
    v, om, phi, theta = x[:3], x[3:6], x[6], x[7]
    F, M = np.zeros(3), np.zeros(3)
    for rot, d in zip(trim['rotors'], dc):
        f, mo = rotor_wrench(rot, v, om, d, effects)
        F, M = F + f, M + mo
    M = M - np.array([0.0, 0.0, trim['yaw_left']])           # (a yaw the rotors cannot balance is taken out)
    dv = F / trim['mass'] + G * gravity(phi, theta) - cross(om, v)
    dom = J_inv @ (M - cross(om, J @ om))
    p, q, r = om
    dphi = p + np.tan(theta) * (q * np.sin(phi) + r * np.cos(phi))
    return np.concatenate([dv, dom, [dphi, q * np.cos(phi) - r * np.sin(phi)]])


def trim_state(trim):
    return np.concatenate([trim['v0'], np.zeros(3), [trim['phi'], trim['theta']]])


def linearise(trim, inertia):
    '''
    trim: a hover_trim result with slopes; inertia: dict(Ixx, Iyy, Izz, Ixz).
    Returns dict(A (8, 8), B (8, n), parts {effect: (8, 8)}, residual (largest
    |dx/dt| at the trim), J).
    '''
    J = inertia_tensor(inertia)
    J_inv = np.linalg.inv(J)
    x0, n = trim_state(trim), len(trim['rotors'])
    zero = np.zeros(n)
    steps = np.array([1e-2] * 3 + [1e-3] * 3 + [1e-5] * 2)

    def jacobian(effects):
        A = np.zeros((8, 8))
        for j, h in enumerate(steps):
            e = np.zeros(8)
            e[j] = h
            A[:, j] = (equations(x0 + e, zero, trim, J, J_inv, effects)
                       - equations(x0 - e, zero, trim, J, J_inv, effects)) / (2.0 * h)
        return A
    A = jacobian(ROTOR_EFFECTS)
    body = jacobian(())
    parts = {k: jacobian((k,)) - body for k in ROTOR_EFFECTS}
    parts['body'] = body
    B = np.zeros((8, n))
    for i, rot in enumerate(trim['rotors']):
        h = 1e-2 if abs(rot['c']['control']) < 100 else 1.0  # deg, or rpm
        e = np.zeros(n)
        e[i] = h
        B[:, i] = (equations(x0, e, trim, J, J_inv) - equations(x0, -e, trim, J, J_inv)) / (2.0 * h)
    return dict(A=A, B=B, parts=parts, J=J, J_inv=J_inv,
                residual=float(np.max(np.abs(equations(x0, zero, trim, J, J_inv)))))


def named_derivatives(lin):
    '''{name: dict(total, parts {effect: value}, unit, meaning, sign)} of the DERIVATIVES'''
    out = {}
    for name, eq, st, unit, meaning, sign in DERIVATIVES:
        i, j = STATES.index(eq), STATES.index(st)
        out[name] = dict(total=float(lin['A'][i, j]), parts={k: float(P[i, j]) for k, P in lin['parts'].items()},
                         unit=unit, meaning=meaning, sign=sign)
    return out

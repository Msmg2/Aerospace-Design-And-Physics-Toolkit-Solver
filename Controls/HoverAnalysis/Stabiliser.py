'''
The four commands of a hovering aircraft and a simple attitude stabiliser.

AXES = lift [N, up], roll, pitch, yaw [N m]

mixer(trim, lin)
    How the rotors make each command: E (4, n) the force and moments per unit
    of every rotor's control, P (n, 4) its pseudo-inverse (the smallest control
    changes that give a command), available = which commands the rotors can give
    on their own, B = lin B P: the control matrix of the commands
authority(trim, mix)
    The largest command of each axis alone before a rotor stops or reaches its
    largest thrust (linear; inf when no largest thrust is known), and the
    angular (or vertical) acceleration it gives
stabilise(lin, mix, settings, auth)
    Attitude and rate feedback
        roll  = -K_phi dphi - K_p p     pitch = -K_theta dtheta - K_q q
        yaw   = -K_r r
    controller 'off'        no feedback
               'typed'      the gains of the settings (None = 0)
               'suggested'  gains that give the attitude, taken alone, the
                            frequency wn and the damping zeta, and the yaw rate
                            the time constant tau_yaw:
                                K_theta = I wn^2,  K_q = I (2 zeta wn + Mq)
                                K_r = I (1 / tau_yaw + Nr)     (at least 0)
                            with I the effective inertia of the axis
    The motors and sensors are taken to act at once.

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import cross
from HoverAnalysis.HoverTrim import thrust_arm

AXES = ('lift', 'roll', 'pitch', 'yaw')
AXIS_UNITS = ('N', 'N m', 'N m', 'N m')
GAINS = ('K_phi', 'K_p', 'K_theta', 'K_q', 'K_r')
CONTROLLERS = {'off': 'Off (bare airframe)', 'typed': 'On, gains typed in', 'suggested': 'On, suggested gains'}


def mixer(trim, lin):
    '''See the module notes.'''
    n = len(trim['rotors'])
    E = np.zeros((4, n))
    for i, rot in enumerate(trim['rotors']):
        F1, M1 = thrust_arm(rot)
        c = rot['c']
        M = c['T_c'] * M1 - rot['spin'] * c['Q_c'] * rot['a']
        E[:, i] = [-c['T_c'] * F1[2], *M]
    arm = max(np.max([np.linalg.norm(r['r']) for r in trim['rotors']]), 1e-6)
    torque = np.max([r['c']['Q'] / r['c']['T'] for r in trim['rotors']])
    size = np.array([1.0, arm, arm, torque])      # so that yaw, always small, is not taken for zero
    P = np.linalg.pinv(E / size[:, None], rcond=1e-6) / size[None, :]
    got = E @ P
    ok = [abs(got[j, j] - 1.0) < 1e-6 and all(abs(got[i, j]) * size[j] / size[i] < 1e-6 for i in range(4) if i != j)
          for j in range(4)]
    P = P * np.array(ok, dtype=float)[None, :]
    return dict(E=E, P=P, available=dict(zip(AXES, ok)), B=lin['B'] @ P)


def authority(trim, mix, J_inv):
    '''{axis: dict(max, accel, limited_by)} see the module notes; the lift command is upwards'''
    out = {}
    for j, axis in enumerate(AXES):
        if not mix['available'][axis]:
            out[axis] = dict(max=0.0, accel=0.0, limited_by='the rotors cannot give it')
            continue
        best, by = np.inf, 'no limit known'
        for sign in ((1.0,) if axis == 'lift' else (1.0, -1.0)):
            for rot, dc in zip(trim['rotors'], sign * mix['P'][:, j]):
                dT = rot['c']['T_c'] * dc
                room = (rot['T_max'] - rot['T']) if dT > 0 else rot['T']
                if abs(dT) > 1e-12 and room / abs(dT) < best:
                    best = room / abs(dT)
                    by = '%s at %s' % (rot['name'], 'its largest thrust' if dT > 0 else 'zero thrust')
        gain = 1.0 / trim['mass'] if axis == 'lift' else J_inv[j - 1, j - 1]
        out[axis] = dict(max=float(best), accel=float(best * gain), limited_by=by)
    return out


def suggested_gains(lin, wn, zeta, tau_yaw):
    '''the gains [N m/rad, N m s/rad] of the module notes'''
    A, Ji = lin['A'], lin['J_inv']
    out = {}
    for att, rate, i in (('K_phi', 'K_p', 0), ('K_theta', 'K_q', 1)):
        I = 1.0 / Ji[i, i]
        out[att] = float(I * wn ** 2)
        out[rate] = float(max(I * (2.0 * zeta * wn + A[3 + i, 3 + i]), 0.0))
    out['K_r'] = float(max((1.0 / tau_yaw + A[5, 5]) / Ji[2, 2], 0.0))
    return out


def stabilise(lin, mix, settings, auth):
    '''
    settings: controller, the five GAINS (typed), wn [rad/s], zeta, tau_yaw [s].
    Returns None when off, else dict(controller, gains, K (4, 8), A (closed
    loop), skipped = axes the rotors cannot command, saturates = {'roll',
    'pitch': attitude error [deg] that asks for the largest moment}).
    '''
    kind = settings['controller']
    if kind not in CONTROLLERS:
        raise ValueError('Hover: the stabiliser must be one of %s' % ', '.join(CONTROLLERS))
    if kind == 'off':
        return None
    if kind == 'typed':
        gains = {k: float(settings[k] or 0.0) for k in GAINS}
    else:
        if not (settings['wn'] > 0 and settings['zeta'] > 0 and settings['tau_yaw'] > 0):
            raise ValueError('Hover: the target frequency, damping and yaw time constant must be positive')
        gains = suggested_gains(lin, settings['wn'], settings['zeta'], settings['tau_yaw'])
    K = np.zeros((4, 8))
    K[1, 6], K[1, 3] = gains['K_phi'], gains['K_p']
    K[2, 7], K[2, 4] = gains['K_theta'], gains['K_q']
    K[3, 5] = gains['K_r']
    saturates = {axis: float(np.degrees(auth[axis]['max'] / gains[k])) if gains[k] > 0 else np.inf
                 for axis, k in (('roll', 'K_phi'), ('pitch', 'K_theta'))}
    return dict(controller=kind, gains=gains, K=K, A=lin['A'] - mix['B'] @ K,
                skipped=[a for a in ('roll', 'pitch', 'yaw') if not mix['available'][a]], saturates=saturates)

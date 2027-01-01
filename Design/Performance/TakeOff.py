'''
Take-off from a runway (Gudmundsson, General Aviation Aircraft Design, chapter 18).

    ground run    from rest to V_LOF = 1.1 V_S, level attitude:
                      a = g (T / W - D / W - mu (1 - L / W))
                  'steps'    s = integral of V / a dV with the thrust at every speed
                  'formula'  s = V_LOF^2 / (2 a), a at V_LOF / sqrt(2)      (eq. 18-22)
    rotation      a set time at V_LOF
    transition    an arc flown at 1.15 V_S with 0.9 CL_max up to the climb angle at full power
    climb         straight on to the obstacle's height

METHODS                          the two ways of the ground run
average_run(V, a)                the formula
stepped_run(V, accel)            the integral: (V, s, t) from rest
arc(V, share, gamma, height, g)  radius, distance and height of an arc, for the transition and
                                 (upside down) for the flare; arrays are welcome
climb_out(V_S, gamma, h_obst)    transition and climb together; arrays are welcome
take_off(plane, settings)        everything, for an Airplane
V_S is the stall speed with the take-off flaps. The ground effect is left out.
'''
import numpy as np

from Performance.Airplane import G

METHODS = {'steps': 'Step by step', 'formula': 'Textbook formula'}
LIFT_OFF, FLY = 1.1, 1.15                         # x V_S: lift-off and transition speeds
CL_SHARE = 0.9                                    # of CL_max, in the transition and the flare


def average_run(V, a):
    '''distance [m] from rest to V at the acceleration a [m/s^2] (that at V / sqrt(2))'''
    return V ** 2 / (2.0 * a)


def stepped_run(V, accel, n=40):
    '''
    (speeds, distances, times), n steps of the speed from rest to V, Simpson's rule in every step.
    accel: function (speed) -> acceleration [m/s^2]. Slowing down works too: accel is then the
    deceleration, and the distances are counted from the end.
    '''
    v = np.linspace(0.0, V, n + 1)
    mid = 0.5 * (v[1:] + v[:-1])
    a, am = np.array([accel(x) for x in v]), np.array([accel(x) for x in mid])
    if min(a.min(), am.min()) <= 0:
        return v, np.full(n + 1, np.nan), np.full(n + 1, np.nan)
    h = V / n / 6.0
    s = np.cumsum(h * (v[:-1] / a[:-1] + 4.0 * mid / am + v[1:] / a[1:]))
    t = np.cumsum(h * (1.0 / a[:-1] + 4.0 / am + 1.0 / a[1:]))
    return v, np.concatenate([[0.0], s]), np.concatenate([[0.0], t])


def arc(V, share, gamma, height, g=G):
    '''
    An arc at the speed V [m/s] whose lift is share x the weight: dict(R, s, h) = radius,
    distance along the ground and height up to the angle gamma [rad], or up to the height [m]
    when that is reached first.
    '''
    R = V ** 2 / (g * (share - 1.0))
    h = R * (1.0 - np.cos(gamma))
    low = np.clip(R - height, -R, R)
    return dict(R=R, s=np.where(h <= height, R * np.sin(gamma), np.sqrt(np.maximum(R ** 2 - low ** 2, 0.0))),
                h=np.minimum(h, height))


def climb_out(V_S, gamma, h_obst, g=G):
    '''
    From the end of the rotation to the obstacle: dict(R, s_transition, h_transition, s_climb).
    The distance is nan when the climb angle gamma [rad] is not positive.
    '''
    a = arc(FLY * V_S, CL_SHARE * FLY ** 2, np.maximum(gamma, 0.0), h_obst, g)
    with np.errstate(divide='ignore', invalid='ignore'):
        s_climb = np.where(a['h'] < h_obst, (h_obst - a['h']) / np.tan(gamma), 0.0)
        s_climb = np.where(np.asarray(gamma) > 0, s_climb, np.nan)
    return dict(R=a['R'], s_transition=a['s'], h_transition=a['h'], s_climb=s_climb)


def take_off(plane, s, method=None):
    '''
    plane: Airplane;  s: Main.PERFORMANCE settings;  method: METHODS (None: s['method'])

    Returns dict(ok, reason, method, V_S, V_LOF [m/s], T_W = thrust / weight at V_LOF / sqrt(2),
    s_run, s_rotate, s_transition, s_climb, ground (wheels on the ground), total [m], t_run [s],
    gamma [deg], R, h_transition [m], CL, CD (while rolling), V, s, t (arrays of the ground run)).
    '''
    method = method or s['method']
    h, mu = float(s['h_runway']), float(s['mu_roll'])
    V_S = plane.stall_speed(h, 'take-off')
    V_LOF = LIFT_OFF * V_S
    out = dict(ok=False, reason='', method=method, V_S=V_S, V_LOF=V_LOF)
    if plane.propulsion is None:
        return dict(out, reason='the design has no propellers')
    CL, CD = plane.ground(V_LOF / np.sqrt(2.0), h, 'take-off', s['CL_ground'])
    k = 0.5 * plane.rho(h) * plane.S / plane.W

    def accel(V):
        q = k * V ** 2                            # dynamic pressure x area / weight
        return G * (plane.thrust(V, h)['T'] / plane.W - q * CD - mu * max(1.0 - q * CL, 0.0))
    v, x, t = stepped_run(V_LOF, accel)
    a = accel(V_LOF / np.sqrt(2.0))
    if method == 'formula':
        s_run, t_run = (average_run(V_LOF, a), V_LOF / a) if a > 0 else (np.nan, np.nan)
    else:
        s_run, t_run = float(x[-1]), float(t[-1])
    out.update(CL=CL, CD=CD, V=v, s=x, t=t, T_W=plane.thrust(V_LOF / np.sqrt(2.0), h)['T'] / plane.W)
    if not np.isfinite(s_run):
        return dict(out, reason='the thrust does not overcome the drag and the friction on the ground')
    V = FLY * V_S
    angle = (plane.thrust(V, h)['T'] - plane.drag(V, h, config='take-off')) / plane.W
    gamma = float(np.arcsin(np.clip(angle, -1.0, 1.0)))
    s_rotate = V_LOF * float(s['t_rotate'])
    out.update(s_run=float(s_run), t_run=float(t_run), s_rotate=s_rotate, ground=float(s_run + s_rotate), gamma=np.degrees(gamma))
    if not gamma > 0:
        return dict(out, reason='it cannot climb away at %.1f m/s: the drag is larger than the thrust' % V)
    air = {key: float(v) for key, v in climb_out(V_S, gamma, float(s['h_obst'])).items()}
    return dict(out, **air, ok=True, total=out['ground'] + air['s_transition'] + air['s_climb'])

'''
Landing on a runway (Gudmundsson, General Aviation Aircraft Design, chapter 23).

    approach      straight down from the obstacle at V_A = 1.3 V_S (set) and a set angle
    flare         an arc with 0.9 CL_max at the mean of V_A and V_TD, down to the runway
    free roll     a set time at the touch-down speed V_TD = 1.1 V_S
    braking       from V_TD to rest, level attitude:
                      deceleration = g (D / W - T / W + mu (1 - L / W))
                  'formula'  s = V_TD^2 / (2 a), a at V_TD / sqrt(2)        (eq. 23-16)
                  'steps'    s = integral of V / a dV (the methods of TakeOff.py)

air_part(V_S, ratio, gamma, h_obst)   approach and flare; arrays are welcome
landing(plane, settings)              everything, for an Airplane
V_S is the stall speed with the landing flaps. T is a set share of the static thrust (0 =
propellers stopped, negative = reverse). The ground effect is left out.
'''
import numpy as np

from Performance.Airplane import G
from Performance.TakeOff import CL_SHARE, arc, average_run, stepped_run

TOUCH = 1.1                                       # x V_S: touch-down speed


def air_part(V_S, ratio, gamma, h_obst, g=G):
    '''
    dict(s_approach, s_flare, h_flare, R [m]): the approach at ratio x V_S on the path angle gamma
    [rad] and the flare, from the obstacle's height h_obst [m] to the runway
    '''
    mean = 0.5 * (ratio + TOUCH)                  # (the flare slows down from V_A to V_TD)
    a = arc(mean * V_S, CL_SHARE * mean ** 2, gamma, h_obst, g)
    return dict(R=a['R'], s_flare=a['s'], h_flare=a['h'], s_approach=np.maximum(h_obst - a['h'], 0.0) / np.tan(gamma))


def landing(plane, s, method=None):
    '''
    plane: Airplane;  s: Main.PERFORMANCE settings;  method: TakeOff.METHODS (None: s['method'])

    Returns dict(ok, reason, method, V_S, V_A, V_TD [m/s], s_approach, s_flare, s_free, s_brake,
    ground (wheels on the ground), total [m], h_flare, R [m], t_brake [s], CL, CD (while rolling),
    V, s, t (arrays of the braking, counted back from the stop)).
    '''
    method = method or s['method']
    h, mu, gamma = float(s['h_runway']), float(s['mu_brake']), np.radians(float(s['gamma_app']))
    V_S = plane.stall_speed(h, 'landing')
    V_TD = TOUCH * V_S
    CL, CD = plane.ground(V_TD / np.sqrt(2.0), h, 'landing', s['CL_ground'])
    k = 0.5 * plane.rho(h) * plane.S / plane.W
    push = float(s['idle']) * plane.thrust(0.0, h)['T'] / plane.W

    def slowing(V):
        q = k * V ** 2
        return G * (q * CD - push + mu * max(1.0 - q * CL, 0.0))
    v, x, t = stepped_run(V_TD, slowing)
    if method == 'formula':
        a = slowing(V_TD / np.sqrt(2.0))
        s_brake, t_brake = (average_run(V_TD, a), V_TD / a) if a > 0 else (np.nan, np.nan)
    else:
        s_brake, t_brake = float(x[-1]), float(t[-1])
    out = dict(ok=False, reason='', method=method, V_S=V_S, V_A=float(s['V_app']) * V_S, V_TD=V_TD, CL=CL, CD=CD, V=v, s=x, t=t)
    if not np.isfinite(s_brake):
        return dict(out, reason='the brakes do not stop it (thrust larger than drag and friction)')
    air = {key: float(q) for key, q in air_part(V_S, float(s['V_app']), gamma, float(s['h_obst'])).items()}
    s_free = V_TD * float(s['t_free'])
    ground = s_free + float(s_brake)
    return dict(out, **air, ok=True, s_free=s_free, s_brake=float(s_brake), t_brake=float(t_brake), ground=ground,
                total=ground + air['s_approach'] + air['s_flare'])

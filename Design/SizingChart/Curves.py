'''
The curves of the T/W against W/S chart as plain formulas (Gudmundsson, General Aviation
Aircraft Design, section 3.2). Everything here works in any consistent set of units (g is
an argument) and with arrays.

thrust_level(WS, q, CD0, k, ...)      level flight, turn and climb          (eqs. 3-2, 3-7, 3-10, 3-11)
thrust_run(WS, s, ...)                take-off run in the distance s        (eq. 3-1)
take_off_total(WS, TW, ...)           take-off distance over an obstacle at the thrust TW
thrust_total(WS, s, ...)              the thrust that gives the distance s, by halving
wing_loading_stall(V, rho, CL_max)    the largest W/S for a stall speed
landing_total(WS, ...)                landing distance                      (eq. 3-13)
wing_loading_landing(s, distance)     the largest W/S for a distance, by halving

    TW    thrust / weight at the condition of the curve
    WS    weight / wing area
    CD0   zero-lift drag coefficient of the wing (or of the whole aircraft: f_W = 0)
    f_W   drag area of everything that does not grow with the wing / weight
'''
import numpy as np

from Performance.Airplane import G
from Performance.Landing import TOUCH, air_part
from Performance.TakeOff import FLY, LIFT_OFF, climb_out


def thrust_level(WS, q, CD0, k, f_W=0.0, n=1.0, sin_gamma=0.0):
    '''
    drag / weight at the dynamic pressure q and the load factor n, plus the sine of the climb
    angle (the lift of a climb is W cos(gamma); the textbook takes W)
    '''
    return sin_gamma + q * CD0 / WS + q * f_W + k * n ** 2 * (1.0 - sin_gamma ** 2) * WS / q


def _ground(WS, CD0, k, f_W, CL):
    '''drag coefficient while rolling'''
    return CD0 + f_W * WS + k * CL ** 2


def thrust_run(WS, s, rho, CL_max, CL, CD, mu, g=G):
    '''TW at V_LOF / sqrt(2) for a ground run of the length s; CL, CD while rolling. inf when s <= 0'''
    half = 0.5 * LIFT_OFF ** 2 / CL_max           # dynamic pressure at V_LOF / sqrt(2) / (W/S)
    with np.errstate(divide='ignore'):
        run = np.where(np.asarray(s) > 0, LIFT_OFF ** 2 * WS / (g * rho * CL_max * np.where(np.asarray(s) > 0, s, 1.0)), np.inf)
    return run + half * (CD - mu * CL) + mu


def take_off_total(WS, TW, rho, CL_max, CL, mu, h_obst, t_rotate, CD0, k, f_W=0.0, ratio=1.0, air=None, g=G):
    '''
    (ground, total) distances of a take-off with the thrust / weight TW at V_LOF / sqrt(2); ratio: the
    thrust at 1.15 V_S over that at V_LOF / sqrt(2); air: dict(CD0, k, f_W) of the climb when they
    are others than on the ground. nan where the thrust is too small.
    '''
    V_S = np.sqrt(2.0 * WS / (rho * CL_max))
    V_LOF, half = LIFT_OFF * V_S, 0.5 * LIFT_OFF ** 2 / CL_max
    a = g * (TW - half * (_ground(WS, CD0, k, f_W, CL) - mu * CL) - mu)
    a = np.where(a > 0, a, np.nan)
    ground = V_LOF ** 2 / (2.0 * a) + V_LOF * t_rotate
    q = 0.5 * rho * (FLY * V_S) ** 2
    s = TW * ratio - thrust_level(WS, q, **(air or dict(CD0=CD0, k=k, f_W=f_W)))
    up = climb_out(V_S, np.arcsin(np.clip(np.nan_to_num(s, nan=-1.0), -1.0, 1.0)), h_obst, g)
    return ground, ground + up['s_transition'] + up['s_climb']


def thrust_total(WS, s, steps=60, most=20.0, **kw):
    '''TW at V_LOF / sqrt(2) for the total distance s (take_off_total's arguments in kw); inf when out of reach'''
    WS = np.asarray(WS, dtype=float)
    lo, hi = np.zeros_like(WS), np.full_like(WS, most)
    reached = take_off_total(WS, hi, **kw)[1] <= s
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        ok = take_off_total(WS, mid, **kw)[1] <= s     # (nan: not enough thrust)
        lo, hi = np.where(ok, lo, mid), np.where(ok, mid, hi)
    return np.where(reached, hi, np.inf)


def wing_loading_stall(V, rho, CL_max):
    return 0.5 * rho * V ** 2 * CL_max


def landing_total(WS, rho, CL_max, CL, mu, h_obst, V_app, gamma, t_free, CD0, k, f_W=0.0, push=0.0, g=G):
    '''
    (ground, total) landing distances: the approach at V_app x V_S on the angle gamma [rad], the
    flare, the free roll of t_free, the braking (friction mu). push: thrust / weight then.
    '''
    V_S = np.sqrt(2.0 * WS / (rho * CL_max))
    V_TD, half = TOUCH * V_S, 0.5 * TOUCH ** 2 / CL_max
    a = g * (half * (_ground(WS, CD0, k, f_W, CL) - mu * CL) + mu - push)
    ground = V_TD * t_free + V_TD ** 2 / (2.0 * np.where(a > 0, a, np.nan))
    air = air_part(V_S, V_app, gamma, h_obst, g)
    return ground, ground + air['s_approach'] + air['s_flare']


def wing_loading_landing(s, distance, lo=1e-3, hi=1e5, steps=80):
    '''the largest W/S whose landing distance (a function of W/S) is at most s; 0 when even the smallest is too long'''
    if not distance(lo) <= s:
        return 0.0
    for _ in range(steps):
        mid = np.sqrt(lo * hi)
        lo, hi = (mid, hi) if distance(mid) <= s else (lo, mid)
    return float(lo)

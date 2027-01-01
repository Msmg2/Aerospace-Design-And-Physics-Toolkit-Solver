'''
Steady climb at full power, and the ceilings.

climb_at(plane, V, h)              rate of climb and climb angle at one speed
climb_curve(plane, h)              over the speed, with the speeds of the best rate and angle
climb_profile(plane, h_0, rate)    the best rate over the altitude, the service and the
                                   absolute ceiling, the time to climb
(plane: Airplane)

    sin(gamma) = (T - D) / W,   L = W cos(gamma),   rate = V sin(gamma)
The drag is that of the lift L, so gamma is found by repetition.
'''
import numpy as np

from Performance.LevelFlight import best_near, crossing, speed_limits

SLOWEST = 1.1                                     # x the stall speed: the slowest climb looked at
H_TOP = 20000.0                                   # [m] the end of the standard atmosphere (Aerodynamics.ISA)


def climb_at(plane, V, h, config='clean'):
    '''dict(rate [m/s], gamma [rad], T, D [N]) at full power and the speed V'''
    T, s = plane.thrust(V, h)['T'], 0.0
    for _ in range(30):
        D = plane.drag(V, h, plane.W * np.sqrt(1.0 - s ** 2), config)
        new = float(np.clip((T - D) / plane.W, -1.0, 1.0))
        if abs(new - s) < 1e-12:
            break
        s = new
    return dict(rate=V * new, gamma=float(np.arcsin(new)), T=T, D=D)


def climb_curve(plane, h, n=31):
    '''
    dict(V, rate, gamma (arrays), V_Y, rate_max (the best rate), V_X, gamma_max (the steepest
    climb), h, slowest [m/s]); the speeds run from SLOWEST x stall to the highest level speed
    '''
    limits = speed_limits(plane, h)
    low = SLOWEST * limits['V_stall']
    high = limits['V_max'] if limits['ok'] else 1.6 * low
    V = np.linspace(low, max(high, 1.05 * low), n)
    found = [climb_at(plane, v, h) for v in V]
    rate, gamma = np.array([f['rate'] for f in found]), np.array([f['gamma'] for f in found])
    V_Y, rate_max = best_near(V, rate)
    V_X, gamma_max = best_near(V, gamma)
    return dict(V=V, rate=rate, gamma=gamma, V_Y=V_Y, rate_max=rate_max, V_X=V_X, gamma_max=gamma_max, h=h, slowest=low)


def climb_profile(plane, h_0, rate_service, step=750.0, n=21):
    '''
    dict(h, rate, V_Y (arrays, from the runway up), service, absolute [m] (inf: above H_TOP;
    nan: not reached even at the runway), t [s] = the time from the runway to every h)
    '''
    kept = {}

    def best(h):
        if h not in kept:
            c = climb_curve(plane, h, n)
            kept[h] = c['rate_max'], c['V_Y']
        return kept[h][0]
    h = [h_0]
    while best(h[-1]) > 0 and h[-1] < H_TOP:
        h.append(min(h[-1] + step, H_TOP))

    def ceiling(rate):
        if best(h[0]) < rate:
            return np.nan
        for a, b in zip(h, h[1:]):
            if best(b) < rate:
                return float(crossing(lambda x: best(x) - rate, a, b, 12))
        return np.inf
    service, absolute = ceiling(rate_service), ceiling(0.0)
    top = absolute if np.isfinite(absolute) else h[-1]
    levels = np.linspace(h_0, max(top, h_0 + 1.0), 17) if np.isfinite(top) else np.array([h_0])
    rate = np.array([best(x) for x in levels])
    V_Y = np.array([kept[x][1] for x in levels])
    # the time: the rate falls almost in a straight line, so the integral of dh / rate between two
    # levels is taken with the logarithm of a straight line
    t = np.full(levels.size, np.nan)
    t[0] = 0.0
    for i in range(1, levels.size):
        a, b = rate[i - 1], rate[i]
        if not (a > 0 and b > 1e-3):
            break
        t[i] = t[i - 1] + (levels[i] - levels[i - 1]) * (np.log(a / b) / (a - b) if abs(a - b) > 1e-9 * a else 1.0 / a)
    return dict(h=levels, rate=rate, V_Y=V_Y, service=service, absolute=absolute, t=t)

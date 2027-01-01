'''
Level flight: the speeds at which the propellers can hold the aircraft up, and the
drag and power over the speed.

speed_limits(plane, h, share)  lowest and highest speed in level flight, with a share of the
                               full thrust
level_curve(plane, h)          drag, thrust, power needed and available over the speed, the
                               speeds of the best L/D and of the least shaft power
(plane: Airplane)
'''
import numpy as np

FASTEST = 10.0                                    # x the stall speed: the search for the highest speed ends here


def crossing(f, lo, hi, steps=45):
    '''the point between lo and hi where f changes sign, by halving (f(lo) and f(hi) differ in sign)'''
    up = f(lo) < 0
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if (f(mid) < 0) == up else (lo, mid)
    return 0.5 * (lo + hi)


def best_near(x, y):
    '''(x, y) of the largest y: the parabola through the largest of the points and its neighbours'''
    i = int(np.nanargmax(y))
    if not 0 < i < len(x) - 1 or not np.all(np.isfinite(y[i - 1:i + 2])):
        return float(x[i]), float(y[i])
    c = np.polyfit(x[i - 1:i + 2] - x[i], y[i - 1:i + 2], 2)
    if c[0] >= 0:
        return float(x[i]), float(y[i])
    d = float(np.clip(-c[1] / (2.0 * c[0]), x[i - 1] - x[i], x[i + 1] - x[i]))
    return float(x[i] + d), float(np.polyval(c, d))


def speed_limits(plane, h, share=1.0):
    '''
    dict(ok, V_min, V_max [m/s], stall: V_min is the stall speed, limited: the motors limit the
    thrust at V_max, V_stall, reason)
    '''
    V_s = plane.stall_speed(h)
    out = dict(ok=False, V_min=np.nan, V_max=np.nan, stall=True, limited=False, V_stall=V_s, reason='')
    if plane.propulsion is None:
        return dict(out, reason='the design has no propellers')

    def spare(V):
        return share * plane.thrust(V, h)['T'] - plane.drag(V, h)
    step = 0.05 * V_s
    V, s = V_s, spare(V_s)
    if s < 0:                                     # too slow for the thrust: look for a faster speed
        D = plane.drag(V, h)
        while s < 0 and V < FASTEST * V_s:
            low, V, last = V, V + step, D
            s, D = spare(V), plane.drag(V, h)
            if D > last and s < -0.3 * D:         # (the drag rises and the thrust is far below it)
                break
        if s < 0:
            return dict(out, reason='the propellers cannot overcome the drag at any speed')
        out.update(stall=False, V_min=crossing(spare, low, V))
    else:
        out['V_min'] = V_s
    while s >= 0:
        if V > FASTEST * V_s:
            return dict(out, reason='no highest speed below %.0f m/s' % V)
        low, V = V, V + step
        s = spare(V)
    V_max = crossing(spare, low, V)
    return dict(out, ok=True, V_max=V_max, limited=plane.thrust(V_max, h)['limited'])


def level_curve(plane, h, n=41):
    '''
    dict(V, CL, D, L_D, P_need (shaft power; nan where the thrust is out of reach), T, P (at full
    power), limits (speed_limits), V_LD, LD (the best L/D), V_P, P_min (the least shaft power),
    h). The speeds run from the stall to a little above the highest speed.
    '''
    limits = speed_limits(plane, h)
    V_s = limits['V_stall']
    V = np.linspace(V_s, 1.08 * limits['V_max'] if limits['ok'] else 3.0 * V_s, n)
    D = np.array([plane.drag(v, h) for v in V])
    rho = plane.rho(h)
    CL = plane.W / (0.5 * rho * V ** 2 * plane.S)
    out = dict(V=V, CL=CL, D=D, L_D=plane.W / D, limits=limits, h=h, V_P=np.nan, P_min=np.nan)
    out['V_LD'], out['LD'] = best_near(V, plane.W / D)
    if plane.propulsion is None:
        return dict(out, T=None, P=None, P_need=None)
    full = [plane.thrust(v, h) for v in V]
    out.update(T=np.array([f['T'] for f in full]), P=np.array([f['P'] for f in full]),
               P_need=np.array([plane.propulsion.needed(d, v, rho) for d, v in zip(D, V)]))
    if np.count_nonzero(np.isfinite(out['P_need'])) >= 3:
        x, y = best_near(V, np.where(np.isfinite(out['P_need']), -out['P_need'], np.nan))
        out['V_P'], out['P_min'] = x, -y
    return out

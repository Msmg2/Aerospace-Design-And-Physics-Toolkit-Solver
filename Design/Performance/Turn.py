'''
Level turns at full power and constant speed.

load_factor(plane, V, h)   the load factor n the aircraft can hold: by the thrust (the drag of
                           the lift n W equals the thrust) and by the stall (CL_max)
turn_curve(plane, h)       over the speed, with the fastest and the tightest turn
(plane: Airplane). The strength of the structure is not a limit here.

    radius = V^2 / (g sqrt(n^2 - 1)),   turn rate = g sqrt(n^2 - 1) / V
'''
import numpy as np

from Performance.Airplane import G
from Performance.LevelFlight import speed_limits


def load_factor(plane, V, h):
    '''dict(n, n_thrust, n_stall, by ('thrust' or 'stall'), radius [m], rate [deg/s], bank [deg])'''
    qS = 0.5 * plane.rho(h) * V ** 2 * plane.S
    n_stall = plane.CL_max(h) * qS / plane.W
    CL = plane.lift_at_drag(plane.thrust(V, h)['T'], V, h)
    n_thrust = CL * qS / plane.W if np.isfinite(CL) else np.nan
    n = min(n_thrust, n_stall) if np.isfinite(n_thrust) else np.nan
    # (lift_at_drag stops at the stall, so an equal value means the stall)
    by = 'stall' if np.isfinite(n) and n >= n_stall * (1.0 - 1e-9) else 'thrust'
    root = np.sqrt(n ** 2 - 1.0) if n >= 1.0 else np.nan
    return dict(n=float(n), n_thrust=float(n_thrust), n_stall=float(n_stall), by=by,
                radius=float(V ** 2 / (G * root)) if root > 0 else np.inf if root == 0 else np.nan,
                rate=float(np.degrees(G * root / V)), bank=float(np.degrees(np.arccos(1.0 / n))) if n >= 1.0 else np.nan)


def turn_curve(plane, h, n=49):
    '''
    dict(V, n, n_stall, radius, rate (arrays), tightest, fastest = the indices of the smallest radius
    and of the largest turn rate (None without any), h) between the speeds of level flight
    '''
    limits = speed_limits(plane, h)
    if not limits['ok']:
        return dict(ok=False, reason=limits['reason'], h=h)
    V = np.linspace(limits['V_min'], limits['V_max'], n)
    found = [load_factor(plane, v, h) for v in V]
    out = {k: np.array([f[k] for f in found]) for k in ('n', 'n_stall', 'radius', 'rate')}
    turns = np.isfinite(out['radius']) & np.isfinite(out['rate'])
    return dict(out, ok=True, V=V, h=h, by=[f['by'] for f in found],
                tightest=int(np.argmin(np.where(turns, out['radius'], np.inf))) if turns.any() else None,
                fastest=int(np.argmax(np.where(turns, out['rate'], -np.inf))) if turns.any() else None)

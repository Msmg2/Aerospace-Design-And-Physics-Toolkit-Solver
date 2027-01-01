'''
What every requirement needs of a design, over the wing loading.

Conditions(plane, perf, size)   the drag and the thrust of an Airplane as arrays: the drag
                                terms by the drag rule, the thrust left at a speed and altitude
curve(cond, key, WS)            T/W and P/W a requirement needs over the wing loadings WS
limit(cond, key)                the largest wing loading a speed or landing requirement allows

A curve is dict(TW, TW_static, PW, V, h):
    TW          thrust / weight at the speed and altitude of the requirement
    TW_static   the same as static thrust at sea level: TW divided by the share of its
                static thrust the design's propeller still has there
    PW          shaft power / weight [W/N] at the requirement's condition: TW times the
                power per thrust of the design's propeller, or V / (typed efficiency)
    V, h        the speeds [m/s] (nan: a different one on each axis) and the altitude [m]
inf: that wing loading cannot do it (stalled, or beyond the propeller's reach).

The mass stays that of the design, and the drag polar that of the present wing's size (a
chord with another Reynolds number is not looked at). plane: Airplane; perf, size: Main.PERFORMANCE and
Main.SIZING settings.
'''
import numpy as np

from Performance.Airplane import KNOT
from Performance.Climb import SLOWEST
from Performance.TakeOff import FLY, LIFT_OFF
from SizingChart import Curves as CV

RATIOS = SLOWEST * 1.03 ** np.arange(0, 45)       # climb speeds looked at, x the stall speed (up to 4)


class Conditions:
    def __init__(self, plane, perf, size):
        self.plane, self.perf, self.size = plane, perf, size
        self.prop = plane.propulsion
        self.static = self.prop.static() if self.prop else np.nan

    # --- drag ---------------------------------------------------------------------------
    def terms(self, V, h, config='clean', CL=None):
        '''
        dict(CD0, k, f_W) at the speeds V (any shape): the arguments of the Curves formulas. With the lift
        coefficients CL, CD0 also holds what the polar has more than its parabola there.
        '''
        V = np.asarray(V, dtype=float)
        x = np.log(np.maximum(V, 1.0)) / np.log(KNOT)
        i = np.arange(int(np.floor(np.nanmin(x))), int(np.ceil(np.nanmax(x))) + 1)
        fits = [self.plane.parabola(KNOT ** j, h, config) for j in i]
        CD0, k, f = (np.interp(x, i, [p[key] for p in fits]) for key in ('CD0', 'k', 'f_other'))
        if CL is not None and not self.plane.parabolic(config):
            CD0 = CD0 + self.plane.CD(CL, V, h) - (CD0 + k * CL ** 2)
        if self.size['drag_rule'] == 'constant':
            return dict(CD0=CD0, k=k, f_W=0.0)
        return dict(CD0=CD0 - f / self.plane.S, k=k, f_W=f / self.plane.W)

    def rolling_lift(self, V, h, config):
        return self.plane.ground(V, h, config, self.perf['CL_ground'])[0]

    # --- thrust -------------------------------------------------------------------------
    def available(self, V, h):
        '''(thrust, shaft power) of the design at full power at the speeds V (any shape)'''
        V = np.asarray(V, dtype=float)
        if not self.prop:
            return np.full(V.shape, np.nan), np.full(V.shape, np.nan)
        grid, T, P = self.prop.table(float(np.nanmax(V)), self.plane.rho(h))
        return np.interp(V, grid, T), np.interp(V, grid, P)

    def convert(self, TW, V, h):
        '''(TW_static, PW) of the thrust / weight TW at V and h'''
        T, P = self.available(V, h)
        V = np.asarray(V, dtype=float)
        with np.errstate(divide='ignore', invalid='ignore'):
            static = np.where(T > 0, TW * self.static / T, np.inf) if self.prop else np.full(np.shape(TW), np.nan)
            if self.size['eta_prop'] is not None:
                PW = TW * V / float(self.size['eta_prop'])
            else:
                PW = np.where(T > 0, TW * P / T, np.inf) if self.prop else np.full(np.shape(TW), np.nan)
        return static, PW


def _level(cond, WS, V, h, n=1.0, rate=0.0, share=1.0):
    '''level flight, turn or climb at one speed'''
    q = 0.5 * cond.plane.rho(h) * V ** 2
    if rate < V:
        CL = n * np.sqrt(1.0 - (rate / V) ** 2) * WS / q
        TW = CV.thrust_level(WS, q, n=n, sin_gamma=rate / V, **cond.terms(np.full(WS.shape, V), h, CL=CL)) / share
    else:
        TW = np.full(WS.shape, np.inf)
    TW = np.where(n * WS <= q * cond.plane.CL_max(h) * (1.0 + 1e-9), TW, np.inf)
    static, PW = cond.convert(TW, V, h)
    return dict(TW=TW, TW_static=static, PW=PW, V=np.full(WS.shape, float(V)), h=h)


def _least(y):
    '''the smallest value along the last axis, by the parabola through it and its neighbours; and where'''
    i = np.argmin(y, axis=-1)
    j = np.clip(i, 1, y.shape[-1] - 2)
    a, b, c = (np.take_along_axis(y, (j + d)[..., None], -1)[..., 0] for d in (-1, 0, 1))
    with np.errstate(divide='ignore', invalid='ignore'):
        bend = a - 2.0 * b + c
        d = 0.5 * (a - c) / bend
        fine = np.isfinite(d) & (bend > 0) & (np.abs(d) <= 1.0) & (i == j)
        low = np.where(fine, b - 0.125 * (a - c) ** 2 / bend, np.take_along_axis(y, i[..., None], -1)[..., 0])
    return low, np.where(fine, j + d, i)


def _climb(cond, WS, rate, h):
    '''a climb at the speed that needs the least of what is asked for (thrust, static thrust or power)'''
    rho = cond.plane.rho(h)
    V_S = np.sqrt(2.0 * WS / (rho * cond.plane.CL_max(h)))
    V = V_S[:, None] * RATIOS
    q = 0.5 * rho * V ** 2
    s = np.minimum(rate / V, 1.0)
    CL = np.sqrt(1.0 - s ** 2) * WS[:, None] / q
    TW = np.where(s < 1.0, CV.thrust_level(WS[:, None], q, sin_gamma=s, **cond.terms(V, h, CL=CL)), np.inf)
    static, PW = cond.convert(TW, V, h)
    out = {}
    for key, y in (('TW', TW), ('TW_static', static), ('PW', PW)):
        out[key], at = _least(y)
        out['V_' + key] = V_S * np.interp(at, np.arange(RATIOS.size), RATIOS)
    return dict(out, V=np.full(WS.shape, np.nan), h=h)


def _take_off(cond, WS, s, kind):
    p, perf, h = cond.plane, cond.perf, float(cond.perf['h_runway'])
    rho, CL_max, mu = p.rho(h), p.CL_max(h, 'take-off'), float(perf['mu_roll'])
    V_S = np.sqrt(2.0 * WS / (rho * CL_max))
    V_mean = LIFT_OFF * V_S / np.sqrt(2.0)
    CL = cond.rolling_lift(LIFT_OFF * p.stall_speed(h, 'take-off') / np.sqrt(2.0), h, 'take-off')
    t = cond.terms(V_mean, h, 'take-off')
    if kind == 'ground':
        CD = t['CD0'] + t['f_W'] * WS + t['k'] * CL ** 2
        TW = CV.thrust_run(WS, s - LIFT_OFF * V_S * float(perf['t_rotate']), rho, CL_max, CL, CD, mu)
    else:
        ratio = 1.0
        if cond.prop:
            T_run, T_fly = cond.available(V_mean, h)[0], cond.available(FLY * V_S, h)[0]
            ratio = np.where(T_run > 0, T_fly / np.where(T_run > 0, T_run, 1.0), 0.0)
        extra = cond.terms(FLY * V_S, h, 'take-off', np.full(WS.shape, CL_max / FLY ** 2))
        TW = CV.thrust_total(WS, s, air=extra, rho=rho, CL_max=CL_max, CL=CL, mu=mu, h_obst=float(perf['h_obst']),
                             t_rotate=float(perf['t_rotate']), ratio=ratio, **t)
    static, PW = cond.convert(TW, V_mean, h)
    return dict(TW=TW, TW_static=static, PW=PW, V=V_mean, h=h)


def curve(cond, key, WS):
    '''see the module notes'''
    s, WS = cond.size, np.asarray(WS, dtype=float)
    if key == 'V_cruise':
        return _level(cond, WS, float(s['V_cruise']), float(s['h_cruise']), share=float(s['share_cruise']))
    if key == 'V_max':
        return _level(cond, WS, float(s['V_max']), float(s['h_max']))
    if key == 'n_turn':
        V = s['V_turn'] if s['V_turn'] is not None else s['V_cruise']
        return _level(cond, WS, float(V), float(s['h_turn']), n=float(s['n_turn']))
    if key == 'roc':
        if s['V_roc'] is not None:
            return _level(cond, WS, float(s['V_roc']), float(s['h_roc']), rate=float(s['roc']))
        return _climb(cond, WS, float(s['roc']), float(s['h_roc']))
    if key == 'ceiling':
        return _climb(cond, WS, float(cond.perf['roc_service']), float(s['ceiling']))
    if key == 's_to':
        return _take_off(cond, WS, float(s['s_to']), s['to_kind'])
    raise KeyError(key)


def landing_distance(cond, WS):
    '''(ground, total) landing distances at the wing loading WS'''
    p, perf, h = cond.plane, cond.perf, float(cond.perf['h_runway'])
    rho, CL_max = p.rho(h), p.CL_max(h, 'landing')
    V = CV.TOUCH * np.sqrt(2.0 * WS / (rho * CL_max)) / np.sqrt(2.0)
    CL = cond.rolling_lift(CV.TOUCH * p.stall_speed(h, 'landing') / np.sqrt(2.0), h, 'landing')
    push = float(perf['idle']) * p.thrust(0.0, h)['T'] / p.W if perf['idle'] else 0.0
    return CV.landing_total(WS, rho, CL_max, CL, float(perf['mu_brake']), float(perf['h_obst']), float(perf['V_app']),
                            np.radians(float(perf['gamma_app'])), float(perf['t_free']), push=push, **cond.terms(V, h, 'landing'))


def limit(cond, key):
    '''the largest wing loading [N/m^2]; ValueError when no wing is large enough'''
    s, h = cond.size, float(cond.perf['h_runway'])
    if key == 'V_stall':
        return CV.wing_loading_stall(float(s['V_stall']), cond.plane.rho(h), cond.plane.CL_max(h, 'landing'))
    part = 0 if s['ldg_kind'] == 'ground' else 1
    WS = CV.wing_loading_landing(float(s['s_ldg']), lambda x: float(landing_distance(cond, x)[part]), lo=1.0, hi=2e4, steps=60)
    if not WS > 0:
        low = float(landing_distance(cond, 1.0)[part])
        raise ValueError('Sizing: no wing is large enough for a landing distance of %g m (the approach alone takes %.0f m)'
                         % (s['s_ldg'], low))
    return WS

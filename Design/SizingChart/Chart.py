'''
The T/W (or P/W) against W/S chart: a curve for every requirement, the design point the
program suggests, and the point the user chose.

sizing_chart(plane, perf, size, lift)   everything for the GUI, the log and the CSV

    allowed      above every curve, and left of the stall speed and landing lines
    suggested    the lowest allowed point of the axis shown; on a tie the lowest wing loading
    chosen       the user's point; what is left blank is that of the suggestion or, at a
                 typed W/S, the lowest allowed value there
The curves are worked out for the mass of the design as it is. Only the shape of the wing
may be another one (plane is then built with it; see WingShape.py).
'''
import numpy as np

from SizingChart.Needs import Conditions, curve, limit
from SizingChart.Requirements import REQUIREMENTS, SPEED_LIMITS, active, check

SHOWN = {('TW', 'static'): 'TW_static', ('TW', 'own'): 'TW', ('PW', 'static'): 'PW', ('PW', 'own'): 'PW'}


def _have(cond, need, W, column):
    '''what the design itself gives at the condition of a requirement, in the numbers of the column'''
    if not cond.prop:
        return np.nan
    if column == 'TW_static':
        return cond.static / W
    V = need['V_' + column] if 'V_' + column in need else need['V']
    T, P = cond.available(V, need['h'])
    return float(np.atleast_1d(P if column == 'PW' else T)[0]) / W


def sizing_chart(plane, perf, size, lift=None, n=161):
    '''
    plane: Airplane;  perf, size: Main.PERFORMANCE and Main.SIZING settings;  lift: None, or
    dict(T = largest hover thrust of all lift rotors together [N], count)

    Returns dict(ok, reason, column, axis, WS (array), curves {key: Needs.curve}, limits {key: W/S},
    WS_limit (inf: none), envelope (array), design, suggested, chosen (points, or None), rows
    (one per requirement at the chosen point), hover (or None), warnings).
    A point is dict(WS, value (axis shown; the design's own is nan unless the axis is the static
    T/W), S [m^2], span [m], by = the requirement that sets it, needs {key: on the axis shown},
    TW, PW = the lowest allowed there on both axes (T/W static, with propellers)). The design's
    has 'has' too: what it gives at the condition of every curve.
    '''
    check(size)
    cond, W = Conditions(plane, perf, size), plane.W
    column = SHOWN[size['axis'], size['basis']]
    if cond.prop is None and column == 'TW_static':
        column = 'TW'
    keys, warnings = active(size), []
    limits = {k: limit(cond, k) for k in SPEED_LIMITS if k in keys}
    WS_limit = min(limits.values(), default=np.inf)
    flying = [k for k in keys if k not in SPEED_LIMITS and k != 'TW_hover']
    WS_0 = W / plane.S
    chosen = size['WS']
    lo = size['WS_min'] or 0.2 * min([WS_0, WS_limit] + ([chosen] if chosen else []))
    hi = size['WS_max'] or max(1.8 * WS_0, 1.25 * max([w for w in limits.values() if w < 4.0 * WS_0], default=0.0),
                               1.25 * (chosen or 0.0))
    if not hi > lo:
        raise ValueError('Sizing: the W/S range of the chart is empty (%.1f to %.1f N/m^2)' % (lo, hi))
    grid = np.linspace(lo, hi, n)
    WS = np.unique(np.concatenate([grid, [w for w in list(limits.values()) + [WS_0, chosen] if w and lo <= w <= hi]]))
    curves = {k: curve(cond, k, WS) for k in flying}

    def highest(which):
        return np.max([c[which] for c in curves.values()], axis=0) if curves else np.full(WS.shape, np.nan)
    envelope = highest(column)
    out = dict(ok=True, reason='', column=column, axis=size['axis'], WS=WS, curves=curves, limits=limits, WS_limit=WS_limit,
               envelope=envelope, warnings=warnings, W=W, static=cond.static, keys=keys)

    def point(ws, value=None, exact=True):
        '''the point at the wing loading ws (value None: the lowest allowed one there)'''
        found = {k: curve(cond, k, np.array([ws])) for k in flying}
        TW = {k: float(c['TW_static' if cond.prop else 'TW'][0]) for k, c in found.items()}
        PW = {k: float(c['PW'][0]) for k, c in found.items()}
        now = {k: float(c[column][0]) for k, c in found.items()}
        by = max(now, key=now.get) if now else None
        value = value if value is not None else now[by] if now else None
        return dict(WS=ws, value=value, by=by, S=W / ws, span=float(np.sqrt(plane.AR * W / ws)), needs=now, found=found,
                    TW=max(TW.values(), default=np.nan), PW=max(PW.values(), default=np.nan))

    # the design as it is
    now = point(WS_0)
    now['has'] = {k: _have(cond, c, W, column) for k, c in now['found'].items()}
    now['value'] = cond.static / W if column == 'TW_static' else np.nan    # (else it differs from curve to curve)
    out['design'] = now

    # the suggestion
    allowed = WS <= WS_limit * (1.0 + 1e-12)
    value = np.where(allowed & np.isfinite(envelope), envelope, np.inf)
    if not flying:
        out['suggested'] = None
        if np.isfinite(WS_limit):
            out['suggested'] = dict(point(WS_limit), by=min(limits, key=limits.get))
        out['reason'] = 'Give a requirement that needs thrust (a speed, a climb, a turn or a take-off) for a curve'
    elif not np.any(np.isfinite(value)):
        out.update(ok=False, suggested=None, reason='no wing loading between %.0f and %.0f N/m^2 meets every requirement' % (lo, hi))
    else:
        i = int(np.argmax(value <= np.min(value) * (1.0 + 1e-9)))
        a, b = WS[max(i - 1, 0)], min(WS[min(i + 1, WS.size - 1)], WS_limit)
        out['suggested'] = point(_lowest(cond, flying, column, a, b, WS[i]))
        if i == 0 or (i == WS.size - 1):
            warnings.append('the suggested point lies at the edge of the chart (W/S %.1f N/m^2): widen the range' % WS[i])

    # the user's point
    typed = size['TW'] if size['axis'] == 'TW' else size['PW']
    if chosen is not None or typed is not None:
        ws = chosen if chosen is not None else out['suggested']['WS'] if out['suggested'] else WS_0
        out['chosen'] = point(float(ws), None if typed is None else float(typed))
    else:
        out['chosen'] = None
    at = out['chosen'] or out['suggested']
    out['rows'] = _rows(size, limits, at, now, WS_0, cond.static / W) if at else []
    out['hover'] = None
    if size['TW_hover'] is not None:
        need = float(size['TW_hover']) * W
        out['hover'] = dict(need=need, TW=float(size['TW_hover']), has=None if lift is None else lift['T'] / W,
                            T_has=None if lift is None else lift['T'], count=0 if lift is None else lift['count'],
                            ok=lift is not None and lift['T'] >= need * (1.0 - 1e-9))
        if lift is None:
            warnings.append('hover T/W: the design has no lift rotors')
    return out


def _lowest(cond, flying, column, a, b, start):
    '''the wing loading of the lowest envelope between a and b, by the golden section (start: the best known)'''
    def f(ws):
        return max(float(curve(cond, k, np.array([ws]))[column][0]) for k in flying)
    r, lo, hi = 0.5 * (np.sqrt(5.0) - 1.0), a, b
    if not hi > lo:
        return float(start)
    x1, x2 = hi - r * (hi - lo), lo + r * (hi - lo)
    f1, f2 = f(x1), f(x2)
    for _ in range(18):
        if f1 <= f2:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - r * (hi - lo)
            f1 = f(x1)
        else:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + r * (hi - lo)
            f2 = f(x2)
    x, y = (x1, f1) if f1 <= f2 else (x2, f2)
    return float(x if y < f(start) * (1.0 - 1e-9) else start)


def _rows(size, limits, at, now, WS_0, TW_0):
    '''
    [dict(key, name, unit, typed, kind, need, met, margin, has, met_now)] of the requirements at the
    point at. met_now: the design as it is meets it (its thrust is enough, whatever axis is shown).
    '''
    rows, tol = [], 1.0 + 1e-6
    for key in REQUIREMENTS:
        if key not in limits and key not in at['needs']:
            continue
        name, unit, _ = REQUIREMENTS[key]
        row = dict(key=key, name=name, unit=unit, typed=float(size[key]))
        if key in limits:
            row.update(kind='WS', need=limits[key], met=at['WS'] <= limits[key] * tol, met_now=WS_0 <= limits[key] * tol,
                       margin=limits[key] / at['WS'] - 1.0, has=WS_0)
        else:
            need, has = at['needs'][key], now['has'][key]
            row.update(kind='value', need=need, met=bool(np.isfinite(need) and at['value'] * tol >= need),
                       met_now=bool(TW_0 * tol >= now['found'][key]['TW_static'][0]),
                       margin=at['value'] / need - 1.0 if np.isfinite(need) else -1.0, has=has, need_now=now['needs'][key])
        rows.append(row)
    return rows

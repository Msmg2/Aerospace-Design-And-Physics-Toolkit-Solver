'''
Section coefficients of an airfoil (simple or tabulated) at any angle of
attack and Reynolds number. The wing methods and the rotor code read airfoil
data only through this file.

SectionCoefficients  Cl, Cd, Cm at any alpha (rotor blades in reverse flow
                     see up to 180 deg)
SectionDrag          profile drag at a given cl (attached flow)
LiftSlope, _section  the linear properties a0, alpha_L0, Cm0, Cl_max
Tabulated airfoils only:
  _re_weights, _re_blend  interpolation between the polars in log(Re)
  _table_fit              the fitted line (AirfoilModels._polar_fit) at Re
  _polar_eval             one polar at any angle: past an end without a
                          stall the attached flow is continued first
                          (AirfoilModels._extensions)
  _beyond                 past the stall: Viterna-Corrigan, flat plate in
                          reverse flow (NEEDS VALIDATION)
  ExtensionNote           the log note of a solver that used angles where
                          a table without a stall at that end is continued
CD_FLAT                   drag coefficient of a section square to the flow

Part of the Aerodynamics folder; overview in Aerodynamics.py, section 3.
'''
import warnings
import numpy as np

from Airfoil.AirfoilModels import Airfoil


CD_FLAT = 2.0                # drag coefficient of a section square to the flow


def _re_weights(airfoil, Re, size):
    '''
    Polar index i0 and weight w of every element for the interpolation in
    log(Re) between the polars i0 and i0 + 1 (w = 0 with a single polar).
    '''
    n = len(airfoil['polars'])
    if Re is None:
        return np.full(size, n - 1), np.zeros(size)           # the highest Reynolds number
    Re = np.broadcast_to(np.asarray(Re, dtype=float), (size,)) if np.ndim(Re) == 0 else np.ravel(Re)
    if n == 1:
        return np.zeros(size, dtype=int), np.zeros(size)
    pos = np.interp(np.log(np.maximum(Re, 1.0)), np.log(airfoil['Re']), np.arange(n))
    i0 = np.minimum(pos.astype(int), n - 2)
    return i0, pos - i0


def _re_blend(airfoil, Re, size, evaluate):
    '''SUM over the polars of weight * evaluate(polar, mask): rows of values per element'''
    if size == 0:                                 # nothing to evaluate: empty rows
        rows = np.atleast_2d(evaluate(airfoil['polars'][0], np.zeros(0, dtype=bool))).shape[0]
        return np.zeros((rows, 0))
    i0, w = _re_weights(airfoil, Re, size)
    out = None
    for k, polar in enumerate(airfoil['polars']):
        lower, upper = i0 == k, (i0 + 1 == k) & (w > 0.0)
        mask = lower | upper
        if not np.any(mask):
            continue
        values = np.atleast_2d(evaluate(polar, mask))
        if out is None:
            out = np.zeros((values.shape[0], size))
        out[:, mask] += np.where(lower[mask], 1.0 - w[mask], w[mask]) * values
    return out


def _table_fit(airfoil, Re):
    '''a0, aL0 [rad], Cm0, Cl_max of a tabulated airfoil at Re (scalar, array or None)'''
    size = int(np.size(Re)) if Re is not None else 1
    keys = ('a0', 'aL0', 'Cm0', 'Cl_max')
    out = _re_blend(airfoil, Re, size,
                    lambda p, m: np.array([[p['fit'][k]] * int(np.sum(m)) for k in keys]))
    if Re is None or np.ndim(Re) == 0:
        return tuple(float(v[0]) for v in out)
    return tuple(v.reshape(np.shape(Re)) for v in out)


def _beyond(a, a_s, cl_s, cd_s, cd_floor):         # NEEDS VALIDATION
    '''
    Cl, Cd at angles a [rad] beyond the stall point a_s (a_s < a <= pi):
    the last tabulated angle of an end that stalls in the table, or the
    estimated stall of an end continued along its lift line; cl_s, cd_s are
    the values there. Viterna-Corrigan up to 90 deg
        Cd = B1 sin^2 a + B2 cos a,   Cl = B1/2 sin 2a + A2 cos^2 a / sin a
    with B1 = CD_FLAT and B2, A2 from continuity at a_s; flat plate in
    reverse flow. A stall point below 2 deg on this side is joined to the
    flat plate by a straight line over the next 45 deg instead.
    '''
    cl = np.sin(2.0 * a)
    cd = np.maximum(cd_floor, CD_FLAT * np.sin(a) ** 2)
    if np.deg2rad(2.0) <= a_s < np.deg2rad(88.0):
        m = a <= 0.5 * np.pi
        B2 = (cd_s - CD_FLAT * np.sin(a_s) ** 2) / np.cos(a_s)
        A2 = (cl_s - 0.5 * CD_FLAT * np.sin(2.0 * a_s)) * np.sin(a_s) / np.cos(a_s) ** 2
        cl[m] = 0.5 * CD_FLAT * np.sin(2.0 * a[m]) + A2 * np.cos(a[m]) ** 2 / np.sin(a[m])
        cd[m] = np.maximum(CD_FLAT * np.sin(a[m]) ** 2 + B2 * np.cos(a[m]), cd_floor)
    elif a_s < np.deg2rad(2.0):
        a_e = a_s + 0.25 * np.pi
        m = a < a_e
        t = (a[m] - a_s) / (a_e - a_s)
        cl[m] = cl_s + t * (np.sin(2.0 * a_e) - cl_s)
        cd[m] = cd_s + t * (max(cd_floor, CD_FLAT * np.sin(a_e) ** 2) - cd_s)
    return cl, cd


def _polar_eval(polar, a):
    '''
    Cl, Cd, Cm of one polar at the angles a [rad] within [-pi, pi] (1D
    array). Past an end of the table: if the polar has no stall there, the
    attached flow is continued first (fit 'ext_low' / 'ext_high', see
    AirfoilModels._extensions) up to its estimated stall; past the stall
    _beyond. Cm keeps its value at the end of the table.
    '''
    al, fit = polar['alpha'], polar['fit']
    Cl, Cd, Cm = (np.interp(a, al, polar[k]) for k in ('Cl', 'Cd', 'Cm'))
    floor = fit['Cd_min']
    for end, side, key in ((-1, 1.0, 'ext_high'), (0, -1.0, 'ext_low')):
        past = side * (a - al[end]) > 0.0
        if not np.any(past):
            continue
        a_s, cl_s, cd_s = al[end], polar['Cl'][end], polar['Cd'][end]
        ext = fit.get(key)
        if ext is not None:                       # attached flow, up to the estimated stall
            near = past & (side * (a - ext['a_x']) <= 0.0)
            if np.any(near):
                Cl[near] = cl_s + ext['slope'] * (a[near] - a_s)
                Cd[near] = np.maximum(cd_s + np.polyval(ext['drag'], a[near])
                                      - np.polyval(ext['drag'], a_s), floor)
            past = past & ~near
            a_s, cl_s, cd_s = ext['a_x'], ext['cl_x'], ext['cd_x']
        if np.any(past):                          # low end: mirror image, -a beyond -a_s
            cl, Cd[past] = _beyond(side * a[past], side * a_s, side * cl_s, cd_s, floor)
            Cl[past] = side * cl
    return Cl, Cd, Cm


def ExtensionNote(airfoil, alpha, Re=None, where=''):
    '''
    The log note of a solver (a warning, one per end of the table): when
    the section angles alpha [rad] (any shape; Re as for SectionCoefficients)
    fall where a polar table that has no stall at that end is continued
    along its fitted lift line (_polar_eval), Cl and Cd there are an
    estimate. Nothing for a simple airfoil, or for angles past an end that
    stalls in the table (the post-stall model is meant for those).
    where : text put in front of the note (e.g. 'Rotor: ')
    '''
    if airfoil is None or airfoil.get('kind') != 'table':
        return
    a = np.angle(np.exp(1j * np.asarray(alpha, dtype=float)))
    if Re is not None:
        a, Re = np.broadcast_arrays(a, np.asarray(Re, dtype=float))
        Re = Re.ravel()
    a = a.ravel()
    if a.size == 0:
        return
    i0, w = _re_weights(airfoil, Re, a.size)
    for end, key, word in ((0, 'ext_low', 'down'), (-1, 'ext_high', 'up')):
        used, ends, reynolds = [], [], []
        for k, polar in enumerate(airfoil['polars']):
            ext = polar['fit'].get(key)
            if ext is None:
                continue
            a_e = polar['alpha'][end]
            zone = (a < a_e) & (a >= ext['a_x']) if end == 0 else (a > a_e) & (a <= ext['a_x'])
            hit = zone & ((i0 == k) | ((i0 + 1 == k) & (w > 0.0)))
            if np.any(hit):
                used.append(a[hit])
                ends.append('%.1f' % np.degrees(a_e))
                reynolds.append('%.0f' % polar['Re'])
        if used:
            used = np.degrees(np.concatenate(used))
            reach = np.floor(used.min()) if end == 0 else np.ceil(used.max())
            warnings.warn('%sairfoil "%s": its polar table ends at %s deg (Re = %s) without a '
                          'stall, and angles of attack %s to %.0f deg were used; there Cl and Cd '
                          'are continued along the fitted lift line and the drag trend of the '
                          'table, an estimate. A table that covers these angles is better.'
                          % (where, airfoil.get('name', ''), ' / '.join(ends), ' / '.join(reynolds),
                             word, reach))


def _section(airfoil, Re):
    '''
    Linear section properties used by every wing method:
        a0 [1/rad], alpha_L0 [rad], Cm0, Cl_max
    For a tabulated airfoil they come from the straight line fitted to each
    polar (AirfoilTable), interpolated at the Reynolds number Re (a scalar,
    an array, or None for the polar with the highest Reynolds number).
    '''
    if airfoil is None:
        airfoil = Airfoil()
    if airfoil['kind'] == 'simple':
        return (airfoil['a0'], np.deg2rad(airfoil['alpha_L0']),
                airfoil['Cm0'], airfoil['Cl_max'])
    if airfoil['kind'] == 'table':
        return _table_fit(airfoil, Re)
    raise ValueError('unknown airfoil kind %r' % airfoil.get('kind'))


def LiftSlope(airfoil, Re=None):
    '''Section lift slope a0 [1/rad] (of the fitted line for a tabulated airfoil, at Re).'''
    return _section(airfoil, Re)[0]


def SectionDrag(airfoil, cl, Re=None):
    '''
    Profile drag coefficient of a section that carries the lift coefficient
    cl in attached flow (cl and Re: arrays that broadcast, Re may be None).

    * tabulated airfoil: Cd of the polar at that cl, on its attached branch
      (between the negative and the positive stall; beyond them the stall
      value is kept), interpolated in log(Re)
    * simple airfoil: Cd0 + Cd1 a + Cd2 a^2 at the angle a = alpha_L0 + cl / a0
    '''
    if airfoil is None:
        airfoil = Airfoil()
    if airfoil['kind'] != 'table':
        a = np.deg2rad(airfoil['alpha_L0']) + np.asarray(cl, dtype=float) / airfoil['a0']
        return np.minimum(airfoil.get('Cd0', 0.01) + airfoil.get('Cd1', 0.0) * a
                          + airfoil.get('Cd2', 0.5) * a ** 2, CD_FLAT)
    if Re is None:
        cl = np.asarray(cl, dtype=float)
    else:
        cl, Re = np.broadcast_arrays(np.asarray(cl, dtype=float), np.asarray(Re, dtype=float))
    flat = cl.ravel()
    out = _re_blend(airfoil, None if Re is None else Re.ravel(), flat.size,
                    lambda p, m: np.interp(flat[m], p['fit']['cl_branch'], p['fit']['cd_branch']))
    return out[0].reshape(cl.shape)


def SectionCoefficients(airfoil, alpha, Re=None):
    '''
    Section Cl, Cd, Cm at the angles of attack alpha [rad] (any array shape,
    any angle: reverse flow on a rotor blade gives |alpha| up to pi).

    Simple airfoil model (Re is not used):
    * |alpha| <= 45 deg: linear lift a0 (alpha - alpha_L0), clipped to
      +-Cl_max (flat after stall); Cd = Cd0 + Cd1 alpha + Cd2 alpha^2,
      at most 2
    * |alpha| > 45 deg: flat plate, Cl = sin(2 alpha), Cd = max(Cd0, 2 sin^2 alpha)
    * Cm = Cm0
    Tabulated airfoil: the polars interpolated in alpha and in log(Re) (Re:
    an array that broadcasts with alpha, or None), continued outside the
    tabulated angles as described in AirfoilTable.
    '''
    if airfoil is None:
        airfoil = Airfoil()
    if airfoil['kind'] == 'table':
        alpha = np.angle(np.exp(1j * np.asarray(alpha, dtype=float)))
        if Re is not None:
            alpha, Re = np.broadcast_arrays(alpha, np.asarray(Re, dtype=float))
        flat = alpha.ravel()
        out = _re_blend(airfoil, None if Re is None else Re.ravel(), flat.size,
                        lambda p, m: np.array(_polar_eval(p, flat[m])))
        return tuple(v.reshape(alpha.shape) for v in out)
    alpha = np.angle(np.exp(1j * np.asarray(alpha, dtype=float)))   # wrap to [-pi, pi]
    attached = np.abs(alpha) <= 0.25 * np.pi
    Cl_lin = airfoil['a0'] * (alpha - np.deg2rad(airfoil['alpha_L0']))
    Cl = np.where(attached, np.clip(Cl_lin, -airfoil['Cl_max'], airfoil['Cl_max']),
                  np.sin(2.0 * alpha))
    Cd_poly = airfoil.get('Cd0', 0.01) + airfoil.get('Cd1', 0.0) * alpha \
        + airfoil.get('Cd2', 0.5) * alpha ** 2
    Cd = np.where(attached, np.minimum(Cd_poly, 2.0),
                  np.maximum(airfoil.get('Cd0', 0.01), 2.0 * np.sin(alpha) ** 2))
    Cm = np.full_like(alpha, airfoil['Cm0'])
    return Cl, Cd, Cm

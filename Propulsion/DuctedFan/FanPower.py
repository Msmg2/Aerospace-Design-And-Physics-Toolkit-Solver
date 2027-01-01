'''
A fan of a design at full throttle, at the rpm that gives a thrust, and the drag of the outside
of its duct (Stage 2 of Docs/EDF_Integration_Plan.md).

    full(fan, V, rho, a=None)              one fan at full throttle: its own rpm, or the lower rpm
                                           at which its shaft power reaches P_max
    trim(fan, T, V, rho, a=None)           one fan at the rpm that gives the thrust T
    rpm_for(fan, key, value, V, rho, a)    the rpm at which the thrust or the shaft power has a value
                                           (no upper limit)
    at_power(fan, P, V, rho, a, cap=True)  one fan at the shaft power P, at most full throttle
                                           (results redesign, phase 2)
    duct_area(fan, V, rho, mu, a)          drag area D/q of the outside of one duct
    FanMap(groups, rho0, a=None)           the fans of a design for the performance, with the
                                           interface of PropellerMap (full, power, groups, V)

Fixed pitch: the rpm is the throttle; the typed rpm is the highest. At a fixed rpm and flight
speed, phi and psi do not depend on the air density, so the thrust and the power go with rho.
Several fan groups share a thrust in proportion to their full thrust (FanMap.power).
The rpm is found by Brent's method (_brent, the algorithm of scipy.optimize.brentq, written out
here: ADAPTS does not use SciPy, and its executables leave it out).
'''
import numpy as np

from DuctedFan.FanGroup import point, size, blade_of
from DuctedFan import FanLine as FL


def _brent(f, a, b, xtol, rtol=4.0 * np.finfo(float).eps, maxiter=100):
    '''
    Root of f between a and b, where f changes sign, to xtol + rtol |x|: Brent's method (inverse
    quadratic interpolation and secant steps, kept inside the bracket by bisection), step by step
    as scipy.optimize.brentq does it. Raises ValueError when f has the same sign at both ends or
    after maxiter steps.
    '''
    xpre, xcur = float(a), float(b)
    fpre, fcur = f(xpre), f(xcur)
    if fpre * fcur > 0.0:
        raise ValueError('_brent: f has the same sign at both ends of the bracket')
    if fpre == 0.0:
        return xpre
    if fcur == 0.0:
        return xcur
    xblk = fblk = spre = scur = 0.0
    for _ in range(maxiter):
        if fpre != 0.0 and fcur != 0.0 and (fpre < 0.0) != (fcur < 0.0):
            xblk, fblk = xpre, fpre               # the other end of the bracket
            spre = scur = xcur - xpre
        if abs(fblk) < abs(fcur):                 # the best point is xcur
            xpre, xcur, xblk = xcur, xblk, xcur
            fpre, fcur, fblk = fcur, fblk, fcur
        delta = 0.5 * (xtol + rtol * abs(xcur))
        sbis = 0.5 * (xblk - xcur)
        if fcur == 0.0 or abs(sbis) < delta:
            return xcur
        if abs(spre) > delta and abs(fcur) < abs(fpre):
            if xpre == xblk:                      # secant
                stry = -fcur * (xcur - xpre) / (fcur - fpre)
            else:                                 # inverse quadratic interpolation
                dpre = (fpre - fcur) / (xpre - xcur)
                dblk = (fblk - fcur) / (xblk - xcur)
                stry = -fcur * (fblk * dblk - fpre * dpre) / (dblk * dpre * (fblk - fpre))
            if 2.0 * abs(stry) < min(abs(spre), 3.0 * abs(sbis) - delta):
                spre, scur = scur, stry           # the step is good
            else:
                spre = scur = sbis                # bisection
        else:
            spre = scur = sbis
        xpre, fpre = xcur, fcur
        xcur += scur if abs(scur) > delta else (delta if sbis > 0.0 else -delta)
        fcur = f(xcur)
    raise ValueError('_brent: no root to the tolerance after %d steps' % maxiter)


def _rpm_at_zero_thrust(fan, V):
    '''rpm at which the fan gives no thrust at the speed V (0 at rest)'''
    if V <= 0.0:
        return 0.0
    b = blade_of(fan)
    j0 = FL.zero_thrust_j(b['t'], b['eta_f'], fan['K'], fan['eps'])
    return 0.0 if not np.isfinite(j0) else V / (j0 * size(fan)['r_m']) * 30.0 / np.pi


def full(fan, V, rho, a=None):
    '''
    One fan at full throttle at the speed V along its axis: EDF point at its own rpm, or, when its
    shaft power there passes fan['P_max'], at the rpm where the shaft power is P_max. Adds
    limited (True: P_max sets it). The thrust is 0 when even the slowest rpm that gives thrust needs
    more than P_max.
    '''
    top = point(fan, V, rho, a)
    P_max = fan.get('P_max')
    if P_max is None or top['Ps'] <= P_max:
        return dict(top, limited=False)
    n0 = max(_rpm_at_zero_thrust(fan, V), 1e-6 * fan['rpm'])
    if point(fan, V, rho, a, rpm=n0)['Ps'] >= P_max:
        return dict(point(fan, V, rho, a, rpm=n0), T=0.0, limited=True)
    n = _brent(lambda r: point(fan, V, rho, a, rpm=r)['Ps'] - P_max, n0, fan['rpm'], xtol=1e-10 * fan['rpm'])
    return dict(point(fan, V, rho, a, rpm=n), limited=True)


def trim(fan, T, V, rho, a=None):
    '''
    One fan at the rpm that gives the thrust T [N] at the speed V along its axis: the EDF point there.
    Raises ValueError when T is more than the fan gives at full throttle.
    '''
    top = full(fan, V, rho, a)
    if T > top['T'] * (1.0 + 1e-9):
        raise ValueError('the fan cannot make %.1f N (at most %.1f N at %.0f rpm%s)'
                         % (T, top['T'], top['rpm'], ', its largest shaft power' if top['limited'] else ''))
    if T >= top['T']:
        return top
    n0 = max(_rpm_at_zero_thrust(fan, V), 1e-6 * fan['rpm'])
    n = _brent(lambda r: point(fan, V, rho, a, rpm=r)['T'] - T, n0, top['rpm'], xtol=1e-10 * fan['rpm'])
    return point(fan, V, rho, a, rpm=n)


def rpm_for(fan, key, value, V, rho, a=None):
    '''
    The rpm at which the fan's point(...)[key] (key 'T' or 'Ps', both rising with the rpm) equals value at the speed V,
    with no upper limit: from the rpm of no thrust up, the top of the bracket doubled from the typed rpm until it holds
    the value. Raises ValueError when value is below the one at the rpm of no thrust (the fan is too fast for it).
    '''
    n0 = max(_rpm_at_zero_thrust(fan, V), 1e-6 * fan['rpm'])

    def f(r):
        return point(fan, V, rho, a, rpm=r)[key] - value
    if f(n0) >= 0.0:
        raise ValueError('at %.1f m/s the fan needs %.1f %s even to give no thrust'
                         % (V, point(fan, V, rho, a, rpm=n0)[key], 'W' if key == 'Ps' else 'N'))
    top = max(float(fan['rpm']), 2.0 * n0)
    for _ in range(60):
        if f(top) >= 0.0:
            break
        top *= 2.0
    else:
        raise ValueError('no rpm gives %s = %g' % (key, value))
    return _brent(f, n0, top, xtol=1e-10 * fan['rpm'])


def at_power(fan, P, V, rho, a=None, cap=True):
    '''
    One fan at the shaft power P [W] at the speed V along its axis: the EDF point at the rpm where its shaft power is P
    (rpm_for), with over = True when that rpm is above full throttle (the typed rpm, or the rpm where the shaft power
    reaches P_max: then P > P_max). cap=True: at most full throttle (the point of full, with over); cap=False: the
    point at P anyway. Raises ValueError when P is less than the fan needs to give no thrust at V (too fast for P).
    '''
    top = full(fan, V, rho, a)
    n = rpm_for(fan, 'Ps', P, V, rho, a)
    over = n > top['rpm'] * (1.0 + 1e-9)
    if over and cap:
        return dict(top, over=True)
    return dict(point(fan, V, rho, a, rpm=n), over=bool(over), limited=bool(top['limited']))


def duct_area(fan, V, rho, mu, a):
    '''
    Drag area D/q [m^2] of the outside of one duct: fan['f_duct'] when given, else the skin friction
    of a smooth nacelle (Raymer's component build-up):
        f = Cf FF S_wet,  S_wet = pi D L,  FF = 1 + 0.35 / (L / D),
        Cf = 0.455 / (log10(Re)^2.58 (1 + 0.144 M^2)^0.65),  Re = rho V L / mu,  M = V / a
    with the tip diameter D and the duct length L (0 when L = 0). V below 1 m/s is taken as 1 m/s.
    '''
    if fan.get('f_duct') is not None:
        return float(fan['f_duct'])
    L, D = fan['L'], fan['D']
    if L <= 0.0:
        return 0.0
    V = max(V, 1.0)
    Re = rho * V * L / mu
    Cf = 0.455 / (np.log10(Re) ** 2.58 * (1.0 + 0.144 * (V / a) ** 2) ** 0.65)
    return float(Cf * (1.0 + 0.35 * D / L) * np.pi * D * L)


class FanMap:
    '''
    The fans of a design for the performance (Design/Performance/Thrust.py Propulsion), with the
    interface of PropellerMap. groups: [dict(name, count, fan)]; rho0: the density when none is given.
    '''

    def __init__(self, groups, rho0, a=None):
        self.groups, self.rho0, self.a = list(groups), float(rho0), a
        self.count = sum(g['count'] for g in self.groups)
        top = 0.0
        for g in self.groups:
            b = blade_of(g['fan'])
            j0 = FL.zero_thrust_j(b['t'], b['eta_f'], g['fan']['K'], g['fan']['eps'])
            U = g['fan']['rpm'] * np.pi / 30.0 * size(g['fan'])['r_m']
            top = max(top, j0 * U if np.isfinite(j0) else 2.0 * U)
        # (Propulsion takes V[-3] as the first speed without thrust)
        self.V = np.append(np.linspace(0.0, top, 61), [top + 1.0, top + 2.0])

    def _fan(self, g, limits):
        P = (limits or {}).get(g['name'], g['fan'].get('P_max'))
        return dict(g['fan'], P_max=P)

    def full(self, V, limits=None, rho=None):
        '''(thrust [N], shaft power [W], limited) of all fans at full throttle'''
        rho = self.rho0 if rho is None else rho
        T = P = 0.0
        limited = False
        for g in self.groups:
            r = full(self._fan(g, limits), V, rho, self.a)
            limited = limited or r['limited']
            if r['T'] > 0.0:
                T, P = T + g['count'] * r['T'], P + g['count'] * r['Ps']
        return float(T), float(P), limited

    def power(self, T, V, rho=None, limits=None):
        '''
        shaft power [W] of all fans at the total thrust T [N], every group at the same share of its
        full thrust; nan when the fans cannot give T
        '''
        if T <= 1e-9:
            return 0.0
        rho = self.rho0 if rho is None else rho
        fans = [self._fan(g, limits) for g in self.groups]
        tops = [max(full(f, V, rho, self.a)['T'], 0.0) for f in fans]
        total = sum(g['count'] * t for g, t in zip(self.groups, tops))
        if T > total * (1.0 + 1e-9) or total <= 0.0:
            return float('nan')
        share = min(T / total, 1.0)
        return float(sum(g['count'] * trim(f, share * t, V, rho, self.a)['Ps']
                         for g, f, t in zip(self.groups, fans, tops) if t > 0.0))

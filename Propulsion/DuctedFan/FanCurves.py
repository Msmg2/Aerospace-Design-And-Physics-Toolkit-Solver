'''
The curves of one fan of a design for the Ducted fans tab (phase 2 of Docs/Results_Redesign_Plan.md), after the Fan
Plotter of the EDF course: over the flight speed at full throttle, at several battery powers and at several thrusts;
at rest over the rpm; the tip Mach number over the rpm. All per fan, along its axis.

    full_curve(fan, V, rho, a)                   full throttle at every speed of V (FanPower.full)
    power_curves(fan, powers, V, rho, a, eta)    one curve per battery power P [W]: the shaft power is eta P
    thrust_curves(fan, thrusts, V, rho, a)       one curve per thrust [N]: the rpm and the shaft power it needs
    static(fan, rho, a, n)                       at rest, the rpm from 0 to the typed rpm
    tip_mach(fan, a, n)                          the tip Mach number over the rpm, and the rpm where it is 0.7
    duct_drag(fan, V, rho, mu, a)                drag of the outside of one duct at every speed [N]
    nice(x)                                      x rounded to two significant digits
    default_powers(fan, rho, a, eta)             25, 50, 75 % (rounded) and 100 % of the battery power at full
                                                 throttle at rest
    default_thrusts(fan, rho, a)                 25, 50 and 75 % of the thrust at full throttle at rest
    curves(fan, V_op, rho, mu, a, eta, ...)      all of them, for Main.run_fans

A battery power P gives the shaft power eta P (eta: the motor and ESC efficiencies of the mission; the power of the
avionics is not in it). Where the rpm for a power or a thrust is above full throttle (the typed rpm, or the shaft power
above P_max), the point is still worked out, with over = True: the tab draws it dashed. Where a power is too small
to give thrust at a speed (the fan would have to windmill), its values are NaN, with none = True.
At rest phi and psi do not depend on the rpm (the throttle line has no V / U), so T goes with rpm^2, P_s with rpm^3
and the figures of merit FM_e and FM_o are the same at every rpm.
'''
import numpy as np

from DuctedFan.FanGroup import point, size, sweep
from DuctedFan.FanPower import full, rpm_for, at_power, duct_area

M_TIP = 0.7                                       # above it compressibility, which the model leaves out, matters
KEYS = ('rpm', 'T', 'Ps', 'Ve', 'phi', 'psi', 'eta')


def nice(x):
    '''See the module notes.'''
    if not np.isfinite(x) or x <= 0.0:
        return float(x)
    return float('%.2g' % x)


def full_curve(fan, V, rho, a=None):
    '''dict(V, T, Ps, rpm, Ve, phi, psi, limited (bool array)) at full throttle; T is 0 where it gives none'''
    pts = [full(fan, v, rho, a) for v in V]
    out = {k: np.array([p[k] for p in pts], dtype=float) for k in ('T', 'Ps', 'rpm', 'Ve', 'phi', 'psi')}
    return dict(out, V=np.asarray(V, dtype=float), limited=np.array([p['limited'] for p in pts]))


def _empty(n):
    return {k: np.full(n, np.nan) for k in KEYS}


def power_curves(fan, powers, V, rho, a=None, eta=1.0):
    '''
    [dict(P battery [W], P_shaft [W], rpm, T, Ps, Ve, phi, psi, eta (T V / Ps), overall (T V / P), over, none)] over the
    speeds V, one per battery power of powers
    '''
    out = []
    for P in powers:
        cols, over, none = _empty(len(V)), np.zeros(len(V), bool), np.zeros(len(V), bool)
        for i, v in enumerate(V):
            try:
                p = at_power(fan, eta * P, v, rho, a, cap=False)
            except ValueError:
                none[i] = True
                continue
            for k in KEYS:
                cols[k][i] = p[k]
            over[i] = p['over']
        cols['T'] = np.where(cols['T'] < 0.0, 0.0, cols['T'])
        out.append(dict(cols, P=float(P), P_shaft=float(eta * P), over=over, none=none,
                        overall=cols['T'] * np.asarray(V, dtype=float) / P))
    return out


def thrust_curves(fan, thrusts, V, rho, a=None):
    '''[dict(T [N], rpm, Ps, phi, psi, over)] over the speeds V, one per thrust of thrusts'''
    out = []
    for T in thrusts:
        rpm, Ps, phi, psi, over = (np.full(len(V), np.nan) for _ in range(5))
        over = np.zeros(len(V), bool)
        for i, v in enumerate(V):
            try:
                n = rpm_for(fan, 'T', T, v, rho, a)
            except ValueError:
                continue
            p = point(fan, v, rho, a, rpm=n)
            rpm[i], Ps[i], phi[i], psi[i] = n, p['Ps'], p['phi'], p['psi']
            over[i] = n > full(fan, v, rho, a)['rpm'] * (1.0 + 1e-9)
        out.append(dict(T=float(T), rpm=rpm, Ps=Ps, phi=phi, psi=psi, over=over))
    return out


def static(fan, rho, a=None, n=41):
    '''
    dict(rpm, T, Ps, FMe, FMo, M_tip arrays from 0 to the typed rpm; rpm_full, T_full: full throttle at rest; limited)
    at rest; at 0 rpm T and Ps are 0 and the figures of merit NaN
    '''
    rpm = np.linspace(0.0, float(fan['rpm']), int(n))
    T, Ps, FMe, FMo = (np.zeros(len(rpm)) for _ in range(4))
    FMe[0] = FMo[0] = np.nan
    for i, r in enumerate(rpm[1:], 1):
        p = point(fan, 0.0, rho, a, rpm=r)
        T[i], Ps[i], FMe[i], FMo[i] = p['T'], p['Ps'], p['FMe'], p['FMo']
    top = full(fan, 0.0, rho, a)
    tip = rpm * np.pi / 30.0 * size(fan)['R_tip']
    return dict(rpm=rpm, T=T, Ps=Ps, FMe=FMe, FMo=FMo, M_tip=tip / a if a else np.full(len(rpm), np.nan),
                rpm_full=float(top['rpm']), T_full=float(top['T']), limited=bool(top['limited']))


def tip_mach(fan, a, n=41):
    '''dict(rpm, M, rpm_limit (where M = M_TIP)) from 0 rpm to 1.25 x the typed rpm, or a little past rpm_limit'''
    R = size(fan)['R_tip']
    limit = M_TIP * a / (R * np.pi / 30.0)
    top = max(1.25 * fan['rpm'], 1.08 * limit) if limit < 2.0 * fan['rpm'] else 1.25 * fan['rpm']
    rpm = np.linspace(0.0, top, int(n))
    return dict(rpm=rpm, M=rpm * np.pi / 30.0 * R / a, rpm_limit=float(limit))


def duct_drag(fan, V, rho, mu, a):
    '''See the module notes.'''
    return np.array([0.5 * rho * v ** 2 * duct_area(fan, v, rho, mu, a) for v in V])


def default_powers(fan, rho, a, eta):
    '''See the module notes. [W]; the last is that of full throttle at rest, not rounded (so that it is not above it)'''
    top = full(fan, 0.0, rho, a)['Ps'] / eta
    return [nice(f * top) for f in (0.25, 0.5, 0.75)] + [float(top)]


def default_thrusts(fan, rho, a):
    '''See the module notes. [N]'''
    top = full(fan, 0.0, rho, a)['T']
    return [nice(f * top) for f in (0.25, 0.5, 0.75)]


def curves(fan, V_op, rho, mu, a, eta, powers=None, thrusts=None, V_max=None, P_point=None, n=41):
    '''
    Every curve of the tab for one fan: dict(V (0 to V_max), V_max, eta, full, powers, thrusts, duct, static, tip,
    point, along). powers: battery powers per fan [W] (None: default_powers); thrusts: per fan [N] (None:
    default_thrusts); V_max: the last speed (None: where the thrust at the typed rpm falls to zero); P_point: the
    battery power of the fan line and the triangles (None: the fan at its own rpm, as Main.run_fans has it): then point
    is the fan at P_point at the speed V_op (at most full throttle) and along its points over V (power_curves).
    '''
    if V_max is None:
        V_max = sweep(fan, rho, a, n=3)['V_zero']
    V = np.linspace(0.0, float(V_max), int(n))
    powers = default_powers(fan, rho, a, eta) if powers is None else sorted(float(p) for p in powers)
    thrusts = default_thrusts(fan, rho, a) if thrusts is None else sorted(float(t) for t in thrusts)
    out = dict(V=V, V_max=float(V_max), eta=float(eta), full=full_curve(fan, V, rho, a),
               powers=power_curves(fan, powers, V, rho, a, eta), thrusts=thrust_curves(fan, thrusts, V, rho, a),
               duct=duct_drag(fan, V, rho, mu, a), static=static(fan, rho, a, n), tip=tip_mach(fan, a, n),
               P_point=None if P_point is None else float(P_point), point=None, along=None)
    if P_point is not None:
        try:
            out['point'] = at_power(fan, eta * P_point, V_op, rho, a)
        except ValueError:
            out['point'] = None
        out['along'] = power_curves(fan, [P_point], V, rho, a, eta)[0]
    return out

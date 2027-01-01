'''
One ducted fan group of a design (a dict of aircraft['fans'], see Main.py):
its size, its blade, its operating point at a flight speed, and its curves.

    size(fan)                            A, Ae, R_tip, r_m from D, hub and eps
    check(fan, name)                     ValueError for values no fan can have
    blade_of(fan)                        FanLine.blade of its point at rest
    point(fan, V, rho, a=None, rpm=None) BasicEDF at the operating point
    sweep(fan, rho, a=None, rpm=None, n) the points from rest to zero thrust
    lines(fan, js, rpm=None, n)          the fan line and throttle lines (plot)

The keys of a fan used here: D tip diameter [m], hub hub-to-tip ratio, eps exit
area / annulus area, K duct loss, rpm, phi and psi at rest at that rpm; check also
looks at the optional P_max (largest shaft power [W]) and f_duct (duct drag area
[m^2]), None when not given. The flow through the fan is along its axis (V is the
speed along the axis).
'''
import numpy as np

from DuctedFan.OneD import BasicEDF
from DuctedFan import FanLine as FL

KEYS = ('D', 'hub', 'eps', 'L', 'K', 'rpm', 'phi', 'psi', 'mass')


def size(fan):
    '''dict(A, Ae, R_tip, r_m) [m^2, m]: the annulus between hub and tip, the exit, the radii'''
    R = 0.5 * fan['D']
    h = fan['hub']
    A = np.pi * R ** 2 * (1.0 - h ** 2)
    return dict(A=A, Ae=fan['eps'] * A, R_tip=R, r_m=R * np.sqrt(0.5 * (1.0 + h ** 2)))


def check(fan, name='fan'):
    '''Raises ValueError (naming the fan group) for a value no fan can have.'''
    for key, label in (('D', 'tip diameter'), ('eps', 'exit area / fan area'), ('rpm', 'rotor speed'),
                       ('phi', 'phi at rest'), ('psi', 'psi at rest')):
        if not fan[key] > 0.0:
            raise ValueError('fan %s: the %s must be positive' % (name, label))
    if not 0.0 <= fan['hub'] < 1.0:
        raise ValueError('fan %s: the hub-to-tip ratio must be at least 0 and below 1' % name)
    for key, label in (('L', 'duct length'), ('K', 'duct loss K'), ('mass', 'mass of one fan unit')):
        if fan[key] < 0.0:
            raise ValueError('fan %s: the %s must not be negative' % (name, label))
    if fan.get('P_max') is not None and not fan['P_max'] > 0.0:
        raise ValueError('fan %s: the maximum shaft power must be positive (or blank)' % name)
    if fan.get('f_duct') is not None and fan['f_duct'] < 0.0:
        raise ValueError('fan %s: the duct drag area must not be negative (or blank)' % name)
    try:
        FL.blade(fan['phi'], fan['psi'], fan['K'], fan['eps'])
    except ValueError as err:
        raise ValueError('fan %s: %s' % (name, err)) from None


def blade_of(fan):
    '''the blade (tan beta2, beta2, eta_f, kappa) from phi and psi at rest'''
    return FL.blade(fan['phi'], fan['psi'], fan['K'], fan['eps'])


def _speed(fan, rpm):
    n = float(fan['rpm'] if rpm is None else rpm)
    return n, n * np.pi / 30.0 * size(fan)['r_m']


def point(fan, V, rho, a=None, rpm=None):
    '''
    The fan at the flight speed V [m/s] (along its axis), air density rho and
    rotor speed rpm (None = its own): phi and psi where its fan line meets the
    throttle line, then BasicEDF. Returns the dict of BasicEDF with also rpm, V,
    rho, beta2 (of the blade) [deg], tip_speed [m/s] and M_tip (with the speed
    of sound a [m/s]; nan without it).
    '''
    n, U = _speed(fan, rpm)
    s, b = size(fan), blade_of(fan)
    phi, psi = FL.operating_point(V / U, b['t'], b['eta_f'], fan['K'], fan['eps'])
    r = BasicEDF(fan['K'], s['A'], s['Ae'], n, V, fan['hub'], phi, psi, rho)
    tip = n * np.pi / 30.0 * s['R_tip']
    r.update(rpm=n, V=float(V), rho=float(rho), beta2=b['beta2'], tip_speed=tip,
             M_tip=tip / a if a else np.nan)
    return r


def sweep(fan, rho, a=None, rpm=None, n=41):
    '''
    The fan from rest to the speed where its thrust is zero (V_e = V), n points.
    Returns dict(V, V_zero, and the arrays T, Ps, eta, delta, phi, psi, Ve, j,
    mdot, T_duct, T_rotor); delta is nan where the thrust is zero.
    '''
    rpm_n, U = _speed(fan, rpm)
    b = blade_of(fan)
    j0 = FL.zero_thrust_j(b['t'], b['eta_f'], fan['K'], fan['eps'])
    V0 = j0 * U if np.isfinite(j0) else 2.0 * U
    V = np.linspace(0.0, V0, int(n))
    pts = [point(fan, v, rho, a, rpm_n) for v in V]
    out = {k: np.array([p[k] for p in pts]) for k in ('T', 'Ps', 'eta', 'delta', 'phi', 'psi', 'Ve', 'j', 'mdot',
                                                       'T_duct', 'T_rotor')}
    out['delta'] = np.where(out['T'] > 1e-6 * out['T'][0], out['delta'], np.nan)
    return dict(out, V=V, V_zero=float(V0))


def lines(fan, js, rpm=None, n=60):
    '''
    For the plot of the operating point: the fan line psi(phi) and the throttle
    line phi(psi) at every j of js. Returns dict(phi, psi_fan, psi, throttle=[phi
    arrays]) over psi from 0 to the loading at rest.
    '''
    b = blade_of(fan)
    phi = np.linspace(0.0, 1.25 * max(fan['phi'], 1e-6), n)
    psi = np.linspace(0.0, 1.0, n)
    return dict(phi=phi, psi_fan=1.0 - phi * b['t'], psi=psi,
                throttle=[FL.throttle_phi(psi, j, b['eta_f'], fan['K'], fan['eps']) for j in js])

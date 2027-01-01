'''
A propeller or a lift rotor made stronger or weaker.

With all blade proportions kept, a rotor whose radius is f_R times and whose speed of rotation is f_W
times as large gives, at the flight speed f_R f_W V, by similarity
    thrust T x f_R^4 f_W^2,   shaft power P x f_R^5 f_W^3,   torque Q x f_R^5 f_W^2
(exact without effects of the Reynolds and Mach number). The two rules for a thrust k times as large:
    'radius'  f_R = sqrt(k), f_W = 1 / sqrt(k): the same tip speed; thrust and power go with the disc area
    'rpm'     f_R = 1, f_W = sqrt(k): the same diameter

factors(rule, k)              (f_R, f_W)
Similar(f_R, f_W)             the factors .T, .P, .Q, .V
resized(rot, f, s, P_rated)   a copy of a rotor group (Main.py's format) with another size and mass
ScaledMap(base, f)            the PropellerMap of propellers changed by the factors f
thrust_to(prop, V, rho, top)   the largest thrust of the propellers at collectives up to top [deg]
thrust_factor(prop, demands, rule)
                              the smallest k with which the propellers (Propulsion) give every demand
room(ac)                      how many times larger the lift rotors may get before their discs touch each
                              other, the fuselage or the hub of the frame
'''
import copy

import numpy as np

import Geometry as GEO
from Resizing.Moves import lift_groups
from TransitionAnalysis.PropellerMap import THETAS, PropellerMap

LARGEST = 6.0                     # factors on the radius or the speed looked at (and 1 / LARGEST)


class Similar:
    '''the factors of a rotor f_R times as large, turning f_W times as fast'''

    def __init__(self, f_R=1.0, f_W=1.0):
        self.f_R, self.f_W = float(f_R), float(f_W)
        self.T, self.P, self.Q = f_R ** 4 * f_W ** 2, f_R ** 5 * f_W ** 3, f_R ** 5 * f_W ** 2
        self.V = f_R * f_W


def factors(rule, k):
    root = float(np.sqrt(k))
    return (root, 1.0 / root) if rule == 'radius' else (1.0, root)


def resized(rot, f, s, P_rated=None):
    '''
    f: Similar;  s: Main.RESIZE settings (rotor_mass, W_per_kg);  P_rated: largest shaft power of one rotor [W], for
    the mass rule 'specific'. A typed P_max and a typed highest rpm go with the rotor.
    '''
    new = copy.copy(rot)
    for key in ('R', 'rcut', 'c'):
        new[key] = float(rot[key] * f.f_R)
    new['rpm'] = float(rot['rpm'] * f.f_W)
    if rot['rpm_max'] is not None:
        new['rpm_max'] = float(rot['rpm_max'] * f.f_W)
    if rot['P_max'] is not None:
        new['P_max'] = float(rot['P_max'] * f.P)
    rule = s['rotor_mass']
    if rule == 'specific':
        P = P_rated if P_rated is not None else new['P_max']
        new['mass'] = float(rot['mass'] if P is None else P / float(s['W_per_kg']))
    else:
        new['mass'] = float(rot['mass'] * {'power': f.P, 'torque': f.Q, 'keep': 1.0}[rule])
    return new


class ScaledMap(PropellerMap):
    '''See the module notes. base: PropellerMap;  f: Similar (the same for every propeller)'''

    def __init__(self, base, f):
        self.base, self.f = base, f
        self.groups, self.count, self.rho0 = base.groups, base.count, base.rho0
        self.V = base.V * f.V

    def _rows(self, V):
        return [(T * self.f.T, P * self.f.P) for T, P in self.base._rows(V / self.f.V)]


def thrust_to(prop, V, rho, top=None):
    '''prop: Performance.Propulsion;  top: None = as Propulsion.full'''
    full = prop.full(V, rho)['T']
    if top is None or full <= 0:
        return full
    k, T = prop.map._k(rho), 0.0
    for g, (T_row, P_row) in zip(prop.map.groups, prop.map._rows(V)):
        if THETAS[int(np.nanargmax(T_row))] > top:
            T += g['count'] * k * max(prop.map._at(T_row, top), 0.0)
        else:
            T += g['count'] * k * float(np.nanmax(T_row))
    return min(full, T)


def thrust_factor(prop, demands, rule):
    '''
    prop: Performance.Propulsion of the present propellers;  demands: [dict(T [N], V [m/s], rho [kg/m^3], top [deg] =
    largest collective, or None)]. Raises ValueError when no size gives them.
    '''
    if not demands:
        return None

    def short(k):
        '''the largest of (thrust needed / thrust given)'''
        f = Similar(*factors(rule, k))
        given = [thrust_to(prop, d['V'] / f.V, d['rho'], d['top']) * f.T for d in demands]
        return max(d['T'] / T if T > 0 else np.inf for d, T in zip(demands, given))
    if rule == 'radius':
        k = short(1.0)
        if not np.isfinite(k):
            fast = max(d['V'] for d in demands)
            raise ValueError('the propellers give no thrust at %.0f m/s at this speed of rotation, whatever their diameter' % fast)
        return float(k)
    lo, hi = 1.0 / LARGEST ** 2, LARGEST ** 2
    if short(hi) > 1.0:
        raise ValueError('no speed of rotation up to %g times the present one gives the thrust that is needed' % LARGEST)
    for _ in range(50):
        mid = np.sqrt(lo * hi)
        lo, hi = (lo, mid) if short(mid) <= 1.0 else (mid, hi)
        if hi / lo < 1.0 + 1e-7:
            break
    return float(hi)


def room(ac):
    '''the largest factor on the radius of the lift rotors [-] and what they would touch ('' and inf: nothing)'''
    T, discs = GEO.transforms(ac), []
    for n in lift_groups(ac):
        r = ac['rotors'][n]
        discs += [(np.asarray(hub), float(r['R'])) for hub, _ in GEO.rotor_hubs(r, T[n])]
    best, what = np.inf, ''
    for i, (a, Ra) in enumerate(discs):
        for b, Rb in discs[i + 1:]:
            d, high = float(np.hypot(*(a - b)[:2])), abs(float(a[2] - b[2]))
            if d < 0.2 * min(Ra, Rb) or high > 0.5 * min(Ra, Rb):      # (one above the other: coaxial, or in another plane)
                continue
            if d / (Ra + Rb) < best:
                best, what = d / (Ra + Rb), 'each other'
        if ac['design'] == 'multicopter':
            d = float(np.hypot(*(a - T['body']['t'])[:2])) - 0.5 * float(ac['frame']['hub_d'])
            name = 'the hub of the frame'
        else:
            nose, tail = GEO.body_axis(ac['fuselage'], T['body'])[:, 0]
            if not nose - Ra < a[0] < tail + Ra:
                continue
            d, name = abs(float(a[1] - T['body']['t'][1])) - 0.5 * float(ac['fuselage']['D']), 'the fuselage'
        if d > 0 and d / Ra < best:
            best, what = d / Ra, name
    return best, what

'''
The battery for a mission, and the mission for a range or an endurance.

battery_mass(E, P, battery, C_max)   (mass [kg], 'energy' or 'power'): the battery that lands at the reserve and
                                     whose peak power stays below the largest C-rate
STRETCHED                            which segments are stretched for a target
stretch_factor(res, kind, target)    how many times longer they become
stretched(segments, kind, f)         the segments with f times the distance or time

A range counts the whole flight, transitions and climb included, and stretches every cruise segment by
the same factor; an endurance counts the whole flight and stretches the loiter. The speeds and the
power of the segments do not depend on how long they last, so one factor is exact.
'''

STRETCHED = {'range': ('cruise',), 'endurance': ('loiter',), 'mission': ('cruise', 'loiter')}


def battery_mass(E, P, e_spec, reserve, C_max=None):
    '''E: energy used [Wh];  P: largest electrical power [W];  e_spec [Wh/kg];  reserve: charge left at landing (0 to 1)'''
    energy = E / (1.0 - reserve) / e_spec
    power = 0.0 if C_max is None else P / C_max / e_spec
    return (float(energy), 'energy') if energy >= power else (float(power), 'power')


def shares(res, kind):
    '''dict(E, x, t: [of the other segments, of the stretched ones]) of a FlyMission result [Wh, m, s]'''
    out = {key: [0.0, 0.0] for key in 'Ext'}
    for seg in res['segments']:
        i = 1 if seg['kind'] in STRETCHED[kind] else 0
        out['E'][i] += seg['E']
        out['x'][i] += seg['x1'] - seg['x0']
        out['t'][i] += seg['t1'] - seg['t0']
    return out


def stretch_factor(res, kind, target):
    '''res: MissionPlanner.FlyMission result;  target: whole range [km] or endurance [min]'''
    parts = shares(res, kind)
    (fixed, long), goal, unit = (parts['x'], 1000.0 * target, 'km') if kind == 'range' else (parts['t'], 60.0 * target, 'min')
    name, scale = ('cruise', 1000.0) if kind == 'range' else ('loiter', 60.0)
    if not long > 0:
        raise ValueError('Resizing: the mission has no %s segment that could be stretched for the %s' % (name, kind))
    if goal <= fixed:
        raise ValueError('Resizing: the other segments of the mission alone take %.2f %s, more than the %s of %g %s'
                         % (fixed / scale, unit, kind, target, unit))
    return float((goal - fixed) / long)


def stretched(segments, kind, f):
    out = []
    for seg in segments:
        seg = dict(seg)
        if seg['kind'] in STRETCHED[kind]:
            for key in ('dist', 'time'):
                if seg.get(key) is not None:
                    seg[key] = float(seg[key] * f)
        out.append(seg)
    return out

'''
Flying qualities of the modes: MIL-F-8785C levels as Nelson gives them.

    Level 1  clearly adequate for the mission flight phase
    Level 2  adequate, with more pilot workload or less mission effectiveness
    Level 3  controllable safely, but the workload is excessive or the
             mission effectiveness inadequate
    (level 4 here: below Level 3)

Classes (Nelson Table 4.7) and flight phase categories (Table 4.8): CLASSES,
CATEGORIES. The requirements:
    phugoid        Table 4.10: Level 1 zeta > 0.04, Level 2 zeta > 0,
                   Level 3 time to double > 55 s (all classes)
    short period   Table 4.10: zeta within Categories A and C: 0.35-1.30,
                   0.25-2.00, at least 0.15; Category B: 0.30-2.0, 0.20-2.0,
                   at least 0.15. (Nelson gives the frequency only as the
                   thumbprint chart, Fig. 4.15, so it is not rated.)
    spiral         Table 5.4: minimum time to double (a stable spiral meets it)
    roll           Table 5.5: maximum roll time constant
    Dutch roll     Table 5.6: minimum zeta, zeta omega_n and omega_n; the
                   governing damping is the larger of zeta_min and
                   (zeta omega_n)_min / omega_n

rate(mode, cls, cat) -> dict(level, text): the rating of one named mode
(Modes.name_longitudinal / name_lateral names; other modes are not rated)

Overview in AircraftStability.py.
'''
import numpy as np

CLASSES = {'I': 'Class I: small, light (light utility, primary trainer, light observation)',
           'II-L': 'Class II, land-based: medium weight, low-to-medium manoeuvrability',
           'II-C': 'Class II, carrier-based: medium weight, low-to-medium manoeuvrability',
           'III': 'Class III: large, heavy, low-to-medium manoeuvrability',
           'IV': 'Class IV: high manoeuvrability (fighter, attack)'}
CATEGORIES = {'A': 'A: rapid manoeuvring, precision tracking (non-terminal)',
              'B': 'B: climb, cruise, loiter, descent (non-terminal, gradual)',
              'C': 'C: take-off, approach, landing (terminal)'}
# short forms for the drop-down lists of the GUI (the long ones go in the help and the log)
CLASS_LABELS = {'I': 'I: small, light', 'II-L': 'II-L: medium, land-based', 'II-C': 'II-C: medium, carrier',
                'III': 'III: large, heavy', 'IV': 'IV: highly manoeuvrable'}
CATEGORY_LABELS = {'A': 'A: rapid manoeuvring', 'B': 'B: cruise, climb, loiter', 'C': 'C: take-off, landing'}
WORSE = 4                                   # below Level 3

# Table 4.10, short period zeta (min, max) per level
SHORT_PERIOD = {'AC': [(0.35, 1.30), (0.25, 2.00), (0.15, np.inf)],
                'B': [(0.30, 2.00), (0.20, 2.00), (0.15, np.inf)]}


def _group(cls):
    return 'I-IV' if cls in ('I', 'IV') else 'II-III'


def spiral_minimum(cls, cat):
    '''Table 5.4: minimum time to double [s] for Levels 1, 2, 3'''
    if _group(cls) == 'I-IV' and cat == 'A':
        return (12.0, 12.0, 4.0)
    return (20.0, 12.0, 4.0)


def roll_maximum(cls, cat):
    '''Table 5.5: maximum roll time constant [s] for Levels 1, 2, 3'''
    if cat == 'B' or _group(cls) == 'II-III':
        return (1.4, 3.0, 10.0)
    return (1.0, 1.4, 10.0)


def dutch_roll_minimum(cls, cat):
    '''Table 5.6: (zeta, zeta omega_n, omega_n) minimum for Levels 1, 2, 3'''
    if cat == 'A':
        l1 = (0.19, 0.35, 1.0) if cls in ('I', 'IV') else (0.19, 0.35, 0.4)
    elif cat == 'B':
        l1 = (0.08, 0.15, 0.4)
    else:
        l1 = (0.08, 0.15, 1.0) if cls in ('I', 'II-C', 'IV') else (0.08, 0.15, 0.4)
    return (l1, (0.02, 0.05, 0.4), (0.02, 0.0, 0.4))


def _level(ok):
    '''the first level whose test passes (ok: tests for Levels 1, 2, 3)'''
    for k, passed in enumerate(ok, 1):
        if passed:
            return k
    return WORSE


def rate(mode, cls='I', cat='B'):
    '''dict(level (1, 2, 3 or 4 = below Level 3; None: no requirement), text) for a named mode'''
    name = mode['name']
    zeta, sigma, wn = mode['zeta'], mode['sigma'], mode['omega_n']
    t2 = mode['t_double']
    if name == 'phugoid':
        lvl = _level([zeta > 0.04, zeta > 0.0, sigma <= 0 or t2 > 55.0])
        return dict(level=lvl, text='ζ = %.3f (Level 1 > 0.04, Level 2 > 0, Level 3 time to double > 55 s)' % zeta)
    if name in ('speed subsidence', 'speed divergence'):
        lvl = _level([sigma < 0, sigma < 0, sigma <= 0 or t2 > 55.0])
        return dict(level=lvl, text='phugoid split into real roots: %s' % (
            'stable' if sigma < 0 else 'time to double %.1f s (Level 3 > 55 s)' % t2))
    if name == 'short period':
        lims = SHORT_PERIOD['B' if cat == 'B' else 'AC']
        lvl = _level([lo <= zeta <= hi for lo, hi in lims])
        return dict(level=lvl, text='ζ = %.3f (Category %s: Level 1 %.2f to %.2f, Level 2 %.2f to %.2f, Level 3 '
                                    'at least %.2f)' % (zeta, cat, lims[0][0], lims[0][1], lims[1][0], lims[1][1],
                                                        lims[2][0]))
    if name in ('pitch subsidence', 'pitch divergence'):
        return dict(level=WORSE if sigma > 0 else None,
                    text='short period split into real roots: %s' % (
                        'pitch divergence, time to double %.2f s' % t2 if sigma > 0 else 'stable'))
    if name == 'spiral':
        mins = spiral_minimum(cls, cat)
        lvl = 1 if sigma <= 0 else _level([t2 >= m for m in mins])
        return dict(level=lvl, text=('stable' if sigma <= 0 else 'time to double %.1f s' % t2) +
                    ' (minimum time to double: Level 1 %g s, Level 2 %g s, Level 3 %g s)' % mins)
    if name == 'roll':
        maxs = roll_maximum(cls, cat)
        tau = mode['tau']
        lvl = WORSE if sigma >= 0 else _level([tau <= m for m in maxs])
        return dict(level=lvl, text='τ = %s (maximum: Level 1 %g s, Level 2 %g s, Level 3 %g s)'
                    % ('%.3f s' % tau if sigma < 0 else 'unstable', *maxs))
    if name == 'Dutch roll':
        req = dutch_roll_minimum(cls, cat)
        ok = [zeta >= max(z, zw / wn if wn > 0 else np.inf) and zeta * wn >= zw and wn >= w for z, zw, w in req]
        return dict(level=_level(ok), text='ζ = %.3f, ζωn = %.3f rad/s, ωn = %.3f rad/s (Level 1 minimum %g, %g, %g)'
                    % (zeta, zeta * wn, wn, *req[0]))
    return dict(level=None, text='no MIL-F-8785C requirement for this mode')


def level_text(level):
    return {None: '—', 1: 'Level 1', 2: 'Level 2', 3: 'Level 3', WORSE: 'below Level 3'}[level]

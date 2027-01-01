'''
Flying qualities in hover: the ADS-33 limits as Padfield gives them
(Helicopter Flight Dynamics, 2nd ed.).

    pitch and roll oscillations   Fig. 2.39 (= Fig. 6.45), rotary wing, fully
        attended flight, read off the figure:
          Level 1  zeta >= 0.35, or omega_n <= 0.5 rad/s with zeta >= -0.2
          Level 2  not growing, or omega_d <= 1.0 rad/s with a growth rate of
                   at most 0.14 1/s
          Level 3  anything else
        The figure is for the pitch axis; it is used for roll as well.
    heave   Table 6.4: the time constant of the height rate, Level 1 at most
        5 s; Level 2 no limit (the time delay of the table is zero here)
    climb   Table 6.5: the height rate 1.5 s after full thrust, at least 0.81,
        0.28 and 0.20 m/s for Levels 1, 2 and 3
Real pitch and roll roots, and yaw, have no limit here.

These limits come from flight tests of piloted helicopters of several tonnes.
A small aircraft moves faster (its frequencies are higher), and an autopilot
flies it, so on one they are a comparison, not a requirement.

rate_hover(mode) -> dict(level, text)
climb_rating(Zw, excess) -> dict(rate (m/s after 1.5 s), level, text)

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import G
from DynamicAnalysis.FlyingQualities import WORSE

ZETA_1, OMEGA_1, ZETA_1_SLOW = 0.35, 0.5, -0.2
OMEGA_2, SIGMA_2 = 1.0, 0.14
HEAVE_T1 = 5.0
CLIMB = (0.81, 0.28, 0.20)
CLIMB_TIME = 1.5


def rate_hover(mode):
    '''the level (1, 2, 3, WORSE = below Level 3, None = no limit) of one named hover mode, and why'''
    sigma, zeta = mode['sigma'], mode['zeta']
    if mode['pair'] and mode['family'] in ('pitch', 'roll'):
        if zeta >= ZETA_1 or (mode['omega_n'] <= OMEGA_1 and zeta >= ZETA_1_SLOW):
            level = 1
        elif sigma <= 0 or (mode['omega_d'] <= OMEGA_2 and sigma <= SIGMA_2):
            level = 2
        else:
            level = 3
        return dict(level=level, text='ζ = %.3f, ωn = %.3g rad/s (Level 1: ζ ≥ 0.35, or ωn ≤ 0.5 with ζ ≥ -0.2; '
                                      'Level 2: not growing, or ωd ≤ 1 growing at most at 0.14 1/s)'
                                      % (zeta, mode['omega_n']))
    if mode['family'] == 'heave' and not mode['pair']:
        if sigma >= 0:
            return dict(level=WORSE, text='the vertical speed grows by itself')
        return dict(level=1 if mode['tau'] <= HEAVE_T1 else 2,
                    text='time constant %.3g s (Level 1: at most 5 s)' % mode['tau'])
    return dict(level=None, text='no ADS-33 limit used for this mode')


def climb_rating(Zw, excess):
    '''
    The height rate after CLIMB_TIME of full thrust, for the heave damping Zw
    [1/s] and excess = (largest total thrust - hover thrust) / hover thrust.
    '''
    if not np.isfinite(excess):
        return dict(rate=float('nan'), level=None, text='largest thrust not known (no highest rpm given)')
    k = -Zw
    grow = (1.0 - np.exp(-k * CLIMB_TIME)) / k if abs(k) > 1e-9 else CLIMB_TIME
    v = float(excess * G * grow)
    level = next((i for i, lim in enumerate(CLIMB, 1) if v >= lim), WORSE)
    return dict(rate=v, level=level, text='%.2f m/s 1.5 s after full thrust (at least 0.81, 0.28, 0.20 m/s for '
                                          'Levels 1, 2, 3)' % v)

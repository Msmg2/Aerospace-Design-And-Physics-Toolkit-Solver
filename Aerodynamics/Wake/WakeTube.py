'''
The wake tube, for interactions with the airframe.

WakePath      path of the tip vortex at any wake age (no truncation)
InWake        which points lie inside the wake tube
TubeVelocity  the induced velocity in the tube (momentum theory)

Overview in Aerodynamics.py, section 6.
'''
import numpy as np

from Wake.PrescribedWake import _path


# ------------------------------------------------------------------------------
# Wake tube (airframe interactions)
# ------------------------------------------------------------------------------
def WakePath(wake, age):
    '''(r/R, z/R, xc/R) of the tip vortex at any wake age [rad] (no truncation).'''
    return _path(wake['params'], age)


def InWake(wake, points, max_age=2000.0, step=0.02):
    '''
    Which points (P, 3) [m, hub frame] lie inside the wake tube. The tube at
    the depth of a point is the circle traced by the tip vortex there: centre
    (xc, 0), radius r. Points above the wake start are outside.

    Returns (inside (P,) bool, age at that depth [rad], tube radius / R)
    '''
    p = np.asarray(points, dtype=float).reshape(-1, 3) / wake['R']
    age = np.arange(0.0, max_age, step)
    r, z, xc = WakePath(wake, age)
    zm = np.minimum.accumulate(z)                 # deepest point reached so far
    i = np.searchsorted(-zm, -p[:, 2])            # first age that deep
    found = (p[:, 2] < 0.0) & (i < len(age))
    i = np.minimum(i, len(age) - 1)
    inside = found & ((p[:, 0] - xc[i]) ** 2 + p[:, 1] ** 2 <= r[i] ** 2)
    return inside, np.where(found, age[i], np.nan), np.where(found, r[i], np.nan)


def TubeVelocity(wake, age):
    '''
    Induced velocity in the wake tube [m/s] at the depth s = -z/R that the
    tip vortex reaches at the wake age age [rad] (InWake gives it for a
    point): the speed of momentum theory on the axis of a uniformly loaded
    actuator disk,
        w = lam_i W R (1 + s / sqrt(1 + s^2))
    lam_i W R at the disk, 2 lam_i W R far below it, in hover, climb (a
    propeller) and forward flight alike. For the momentum helix this is
    exactly continuity on the whole flow through the tube, (lam_fs + lam_i)
    / (r/R)^2 - lam_fs; the radius of the fitted wakes (Landgrebe,
    Kocurek-Tangler) does not follow from continuity, so the momentum speed
    is used for them too. The freestream part is not included.
    '''
    s = np.maximum(-np.asarray(WakePath(wake, age)[1], dtype=float), 0.0)
    return wake['lam_i'] * wake['WR'] * (1.0 + s / np.sqrt(1.0 + s ** 2))

'''
Axes, unit vectors and the conversions of the stability code.

Aircraft frame (all geometry): x aft, y right, z up, origin at the nose tip.
Nelson's body axes: x forward, y right, z down. The two differ by a half turn
about y, so to_nelson() converts both ways (and keeps cross products right).
Stability axes: Nelson's body axes turned about y by the trim angle of attack
(x along the trim velocity).

Overview in AircraftStability.py.
'''
import numpy as np

G = 9.80665
MIRROR = np.array([1.0, -1.0, 1.0])          # mirror image about the centre plane (y -> -y)
EX, EY, EZ = np.eye(3)


def unit(v):
    '''v divided by its length'''
    v = np.asarray(v, dtype=float)
    return v / np.linalg.norm(v)


def cross(a, b):
    '''cross product of two 3-vectors (np.cross is much slower for one pair)'''
    return np.array([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])


def to_nelson(v):
    '''aircraft frame <-> Nelson body axes (a half turn about y)'''
    return np.array([-v[0], v[1], -v[2]])


def stability_rotation(alpha):
    '''matrix from Nelson body axes to stability axes (a turn by alpha [rad] about y)'''
    c, s = np.cos(alpha), np.sin(alpha)
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


def axial_mirror(v):
    '''mirror image of an axial vector (a couple, a rotation axis) about the centre plane'''
    return -np.asarray(v, dtype=float) * MIRROR

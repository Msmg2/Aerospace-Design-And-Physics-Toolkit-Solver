'''
Which way every lift rotor turns.

+1 is counter-clockwise seen from above (against the thrust axis), -1
clockwise. The torque of the rotor's drag turns the airframe the other way.

spin_directions(positions, typed, tol)
    Automatic directions, with the typed ones kept:
      * rotors stacked on one axis (coaxial) turn opposite ways, the upper one
        as its place in the ring asks
      * the places (one per axis) are ordered clockwise seen from above,
        starting at the nose, about the middle of the rotors; the first turns
        counter-clockwise and the directions alternate from there
    With an odd number of places two neighbours turn the same way.

Overview in AircraftStability.py.
'''
import numpy as np

CCW, CW = 1, -1
SPIN_LABELS = {CCW: 'CCW', CW: 'CW'}


def spin_directions(positions, typed=None, tol=0.05):
    '''
    positions : hub positions (n, 3) [m], aircraft frame (x aft, y right, z up)
    typed     : per rotor +1, -1 or None (automatic); None = all automatic
    tol       : hubs closer than this in plan view [m] share one axis
    Returns (spins (n,) of +1 / -1, automatic (n,) bool).
    '''
    P = np.asarray(positions, dtype=float).reshape(-1, 3)
    n = len(P)
    typed = [None] * n if typed is None else list(typed)
    if len(typed) != n:
        raise ValueError('Spin directions: %d given for %d rotors' % (len(typed), n))
    places = []                                   # [[rotor indices, upper first]]
    for i in range(n):
        for place in places:
            if np.hypot(*(P[i, :2] - P[place[0], :2])) < tol:
                place.append(i)
                break
        else:
            places.append([i])
    for place in places:
        place.sort(key=lambda i: -P[i, 2])
    middle = np.mean([P[p[0], :2] for p in places], axis=0) if places else np.zeros(2)

    def azimuth(place):                           # from the nose, clockwise seen from above
        dx, dy = P[place[0], :2] - middle
        return round(float(np.degrees(np.arctan2(dy, -dx)) % 360.0), 6) % 360.0
    spins = np.zeros(n, dtype=int)
    for k, place in enumerate(sorted(places, key=azimuth)):
        for level, i in enumerate(place):
            spins[i] = CCW if (k + level) % 2 == 0 else CW
    auto = np.array([t is None for t in typed], dtype=bool)
    for i, t in enumerate(typed):
        if t is not None:
            if t not in (CCW, CW):
                raise ValueError('Spin directions: use +1 (counter-clockwise), -1 (clockwise) or None')
            spins[i] = int(t)
    return spins, auto

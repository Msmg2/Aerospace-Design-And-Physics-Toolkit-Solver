'''
International Standard Atmosphere.

ISA(h) gives T, p, rho, mu and a at the altitude h [m], 0 to 20000 m. The wing
code uses it (SurfaceAero, BodyDrag), and the rest of ADAPTS reaches it as
Aerodynamics.ISA.

Part of the Aerodynamics folder; the map is in Aerodynamics.py, section 1.
'''
import numpy as np


# ------------------------------------------------------------------------------
# Atmosphere
# ------------------------------------------------------------------------------
def ISA(h):
    '''
    International Standard Atmosphere, troposphere and lower stratosphere
    (0 <= h <= 20000 m, geopotential altitude).

    Returns
    -------
    T [K], p [Pa], rho [kg/m^3], mu [Pa s] (Sutherland), a [m/s]
    '''
    if not (0.0 <= h <= 20000.0):
        raise ValueError('ISA: altitude must be between 0 and 20000 m')
    g0, R, gamma = 9.80665, 287.05287, 1.4
    if h <= 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** (g0 / (0.0065 * R))
    else:
        T = 216.65
        p = 22632.06 * np.exp(-g0 * (h - 11000.0) / (R * T))
    rho = p / (R * T)
    mu = 1.458e-6 * T ** 1.5 / (T + 110.4)
    a = np.sqrt(gamma * R * T)
    return T, p, rho, mu, a

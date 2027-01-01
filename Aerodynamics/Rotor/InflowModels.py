'''
Inflow models of the simulator mode. Uniform (Glauert) and Drees are only a
few lines each and are written inline in Simulation.py.

INFLOW_MODELS       model key -> name shown to the user (register a new
                    inflow model here and in Simulation)
ManglerSquire       Fourier coefficients of Mangler and Squire's downwash
ManglerSquireShape  the inflow over the disk from those coefficients
ManglerSquireLoadType  the blend of their load types I and III that best
                    matches a blade's radial loading
MS_HARMONICS        highest harmonic kept in that series
PittPeters          static Pitt-Peters inflow (mean value and gradients)

Overview in Aerodynamics.py, section 5.
'''
import numpy as np

from MomentumCode import ForwardInflow
from Common.Numerics import _trapz


# ------------------------------------------------------------------------------
# Simulator mode (edgewise forward flight)     (WHAT IS THE SOURCE OF THIS)
# ------------------------------------------------------------------------------
INFLOW_MODELS = {'uniform': 'Uniform (Glauert)', 'drees': 'Drees (linear)',
                 'pitt_peters': 'Pitt-Peters (linear, with hub moments)',
                 'mangler_squire': 'Mangler-Squire (lightly loaded disk)'}
MS_HARMONICS = 20            # highest harmonic kept in the Mangler-Squire series


def ManglerSquire(x, chi, n_max=MS_HARMONICS, type_I=0.0):
    '''
    Fourier coefficients c_n(x) of Mangler and Squire's downwash at the disk
    (K. W. Mangler and H. B. Squire, "The Induced Velocity Field of a Rotor",
    ARC R&M 2642, 1950, eqs 9 to 15): an actuator disk with an axially
    symmetric load in lightly loaded flight (induced velocity small against
    the flight speed)
        v_i = 4 lam_0 [ c_0 / 2 + SUM_n c_n(x, chi) cos(n phi) ]
    with lam_0 the mean induced inflow (CT / (2 mu) in fast edgewise flight)
    and phi the azimuth from the UPWIND edge of the disk, phi = psi - 180 deg
    (ManglerSquireShape does that turn). Their load type III (zero at the
    centre and at the tip, 15/8 x^2 sqrt(1 - x^2)) is used; type_I is the
    share of the elliptic load type I (3/4 sqrt(1 - x^2)) mixed in. The
    solution is linear in the load, so a blend of the two loads has the
    same blend of downwash; Simulation fits the blend to the blade's own
    loading (ManglerSquireLoadType).

    x   : radial stations r / R
    chi : wake skew angle [rad], 0 = axial flow, pi/2 = edgewise; the report
          writes the disk incidence i = pi/2 - chi, and
          sqrt((1 - sin i) / (1 + sin i)) = tan(chi / 2)
    Returns c : array (n_max + 1, len(x)). The disk mean of c_0 / 2 is 1/4,
    so the mean of v_i is lam_0. The series converges slowly at the rim in
    edgewise flight (the report says so too); n_max = 20 is plenty inboard.
    '''
    x = np.atleast_1d(np.asarray(x, dtype=float))
    nu = np.sqrt(np.clip(1.0 - x ** 2, 0.0, 1.0))
    t = np.tan(0.5 * min(max(float(chi), 0.0), 0.5 * np.pi))
    edge = (1.0 - nu) / (1.0 + nu)
    c3 = np.zeros((int(n_max) + 1, x.size))
    c1 = np.zeros_like(c3)
    c3[0] = 15.0 / 8.0 * nu * (1.0 - nu ** 2)
    c1[0] = 0.75 * nu
    if n_max >= 1:
        c3[1] = -15.0 * np.pi / 256.0 * (5.0 - 9.0 * nu ** 2) * np.sqrt(1.0 - nu ** 2) * t
        c1[1] = -3.0 * np.pi / 16.0 * np.sqrt(1.0 - nu ** 2) * t
    if n_max >= 3:
        c3[3] = 45.0 * np.pi / 256.0 * (1.0 - nu ** 2) ** 1.5 * t ** 3
    for n in range(2, int(n_max) + 1, 2):
        sign = (-1.0) ** ((n - 2) // 2)
        fade = edge ** (0.5 * n) * t ** n
        c3[n] = sign * 15.0 / 8.0 * ((n + nu) / (n ** 2 - 1.0) * (9.0 * nu ** 2 + n ** 2 - 6.0)
                                     / (n ** 2 - 9.0) + 3.0 * nu / (n ** 2 - 9.0)) * fade
        c1[n] = sign * 0.75 * (n + nu) / (n ** 2 - 1.0) * fade
    return (1.0 - type_I) * c3 + type_I * c1


def ManglerSquireLoadType(x, load):
    '''
    Share of Mangler and Squire's load type I in the blend of their load
    types I and III that best matches a rotor's radial loading: a least
    squares fit over the disk area of the thrust per unit disk area by
        a3 (15/4) x^2 sqrt(1 - x^2) + a1 (3/2) sqrt(1 - x^2)
    (type III and type I, each with a disk mean of 1), type_I = a1 / (a1 + a3)
    clipped to 0 .. 1. Inside the root cutout the load is zero.

    x    : radial stations r / R of the blade (ascending)
    load : azimuth-mean thrust per unit radius at those stations (any scale)
    Returns type_I for ManglerSquire; 0 (type III) for a rotor without
    positive thrust.
    '''
    x = np.asarray(x, dtype=float)
    nu = np.sqrt(np.clip(1.0 - x ** 2, 0.0, 1.0))
    S3, S1 = 3.75 * x ** 2 * nu, 1.5 * nu
    # INT S_i S_j x dx over the whole disk (0 to 1), closed form
    gram = np.array([[75.0 / 128.0, 15.0 / 32.0], [15.0 / 32.0, 9.0 / 16.0]])
    # the load per unit area is load / x, so INT S_i (load / x) x dx = INT S_i load dx
    a3, a1 = np.linalg.solve(gram, [_trapz(S3 * load, x), _trapz(S1 * load, x)])
    if a3 + a1 <= 0.0:
        return 0.0
    return float(np.clip(a1 / (a3 + a1), 0.0, 1.0))


def ManglerSquireShape(c, psi):
    '''
    Induced inflow / its disk mean from the coefficients c of ManglerSquire
    at the azimuth psi [rad] (a scalar or an array), with psi = 0 AFT as in
    the rest of this module: cos(n phi) = (-1)^n cos(n psi).
    Returns an array (len(x),) for a scalar psi, else (psi.size, len(x)).
    '''
    k = np.arange(1, c.shape[0])
    ps = np.atleast_1d(np.asarray(psi, dtype=float)).reshape(-1, 1)
    out = 4.0 * (0.5 * c[0] + (np.cos(ps * k) * (-1.0) ** k) @ c[1:])
    return out[0] if np.ndim(psi) == 0 else out


def PittPeters(CT, Cl, Cm, mu, lam_fs, v0):
    '''
    Static Pitt-Peters inflow (the gain matrix L of the dynamic inflow model
    in the form of Peters for total thrust; R. T. N. Chen, "A Survey of
    Nonuniform Inflow Models for Rotorcraft Flight Dynamics and Control
    Applications", NASA TM 102219, 1989, eqs 13 and 14):
        v_i = v0 + x (vc cos psi + vs sin psi)
        v0 = CT / (2 vT)                    + 15 pi / (64 vm) tan(chi/2) Cm
        vs =                                - 4 / (vm (1 + cos chi)) Cl
        vc = 15 pi / (64 vT) tan(chi/2) CT  - 4 cos chi / (vm (1 + cos chi)) Cm
    with vT = sqrt(mu^2 + lam^2), vm = (mu^2 + lam (lam + v0)) / vT,
    lam = lam_fs + v0 and chi = atan(mu / lam) the wake skew angle. Cl, Cm:
    AERODYNAMIC roll and pitch moment coefficients of the disk (roll positive
    advancing side down, pitch positive nose up). With thrust only the
    gradient is vc / v0 = 15 pi / 32 tan(chi / 2).

    v0 : the current mean induced inflow (the equations are implicit in it)
    Returns (v0, vs, vc); the thrust part of v0 is Glauert's formula, solved
    by MomentumCode.ForwardInflow.
    '''
    lam = lam_fs + v0
    vT = np.sqrt(mu ** 2 + lam ** 2)
    if vT < 1e-9:
        return 0.0, 0.0, 0.0
    vm = max((mu ** 2 + lam * (lam + v0)) / vT, 1e-6)
    chi = np.arctan2(mu, abs(lam))
    t = np.tan(0.5 * chi)
    g = 15.0 * np.pi / 64.0 * t
    return (ForwardInflow(CT, mu, lam_fs) - lam_fs + g / vm * Cm,
            -4.0 / (vm * (1.0 + np.cos(chi))) * Cl,
            g / vT * CT - 4.0 * np.cos(chi) / (vm * (1.0 + np.cos(chi))) * Cm)

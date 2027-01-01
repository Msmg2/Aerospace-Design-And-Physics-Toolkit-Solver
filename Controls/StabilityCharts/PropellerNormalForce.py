'''
Normal force of a propeller at an angle to the flow (Gudmundsson, General
Aviation Aircraft Design, Section 24.2.11, after Ribner and Seckel). The
normal force per radian of crossflow angle is
    q A_P (d C_N / d alpha) f(T)
with A_P the disc area; it acts in the disc plane, along the crossflow.

propeller_side_force_factor    SFF from the blade chords (eq. 24-112)
propeller_normal_force_slope   d C_N / d alpha at zero thrust (eqs. 24-114, 24-115)
propeller_thrust_factor        f(T), the correction for thrust (eq. 24-116)

Overview in AircraftStability.py.
'''
import numpy as np


def propeller_side_force_factor(c03, c06, c09, D):
    '''SFF = 525 [(c/D) at 0.3 R + (c/D) at 0.6 R] + 270 (c/D) at 0.9 R (eq. 24-112).'''
    return 525.0 * (c03 / D + c06 / D) + 270.0 * c09 / D


def propeller_normal_force_slope(J, SFF, blades):
    '''
    d C_N / d alpha of a propeller at zero thrust, per rad, based on its
    disc area (eqs. 24-114, 24-115 for narrow, SFF 81, and wide, SFF 132,
    blades of a three-bladed propeller; linear in SFF between them and held
    outside; J held within 0 to 5; scaled by blades / 3).
    '''
    J = float(np.clip(J, 0.0, 5.0))
    narrow = (-0.7053 + 545.7 * J - 140.6 * J ** 2 + 20.47 * J ** 3 - 1.302 * J ** 4) / 10000.0
    wide = (1.773 + 93.83 * J - 33.69 * J ** 2 + 6.392 * J ** 3 - 0.4696 * J ** 4) / 1000.0
    f = float(np.clip((SFF - 81.0) / (132.0 - 81.0), 0.0, 1.0))
    return max((1.0 - f) * narrow + f * wide, 0.0) * blades / 3.0


def propeller_thrust_factor(T, rho, V, D):
    '''
    f(T) = 0.03392 Ct^3 - 0.2228 Ct^2 + 0.7546 Ct + 1.012 with
    Ct = T / (rho V^2 D^2) (eq. 24-116; Ct held within -0.25 to 2.4).
    '''
    Ct = float(np.clip(T / (rho * V ** 2 * D ** 2), -0.25, 2.4))
    return 0.03392 * Ct ** 3 - 0.2228 * Ct ** 2 + 0.7546 * Ct + 1.012

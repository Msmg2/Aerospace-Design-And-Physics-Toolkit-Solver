'''
Empirical lateral-directional terms of the fuselage and the bodies.

body_yaw_moment          Cn_beta of a body, Raymer eq. 16.50 (used instead
                         of Nelson's wing-body nomogram, Fig. 2.29, which
                         cannot be read reliably from the scan)
wing_position_dihedral   Delta Cl_beta of a high or low wing, DATCOM 5.2.2.1
                         as quoted by Roskam (not in the books of Books/Past,
                         so not checked against a page here)

Overview in AircraftStability.py.
'''
import numpy as np


def body_yaw_moment(volume, S, b, depth_over_width=1.0):
    '''
    Cn_beta of a body (per rad), Raymer eq. 16.50:
        Cn_beta = -1.3 Vol / (S b) (D / W)
    destabilising (negative). volume [m^3]; S, b: reference area and span.
    '''
    return -1.3 * volume / (S * b) * depth_over_width


def wing_position_dihedral(AR, z_w, D, b):
    '''
    Delta Cl_beta (per rad) of the wing's height on the fuselage:
        Delta Cl_beta = 1.2 sqrt(AR) (z_w / b) (2 D / b)
    z_w = height of the wing root quarter chord BELOW the fuselage axis [m]
    (a low wing, z_w > 0, is destabilising; a high wing stabilising);
    D = fuselage diameter [m]; AR and b of the wing.
    '''
    return 1.2 * np.sqrt(AR) * (z_w / b) * (2.0 * D / b)

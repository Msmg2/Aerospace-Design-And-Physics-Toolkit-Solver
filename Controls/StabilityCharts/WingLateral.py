'''
Lateral terms of the main wing (Nelson Table 3.4 and Section 2.9).

dihedral_effect      Cl_beta / Gamma, Nelson Fig. 3.11
aileron_yaw_factor   K of Cn_da = K CL Cl_da, Nelson Fig. 3.12
roll_damping         Cl_p by strip theory with the wing lift slope
yaw_damping_profile  Cn_r of the wing's profile drag by strip theory
aileron_power        Cl_da = 2 CL_a tau / (S b) INT c y dy, Nelson eq. 2.96

The two charts were measured in pixels on the printed pages at 300 dots per
inch: a reading error of about 0.5 %.

Nelson's Table 3.4 has a factor 2 in the yaw of the ailerons, Cn_da = 2 K CL
Cl_da. It is left out here: the K of his Fig. 3.12 already is the whole ratio
Cn / (CL Cl) that lifting-line theory gives for both ailerons together
(Pearson, NACA Technical Note 589, 1937, eq. 41 and Table IX; 3 / (pi AR) for
an elliptical wing).

Overview in AircraftStability.py.
'''
import numpy as np

from Common.Numerics import _trapz

# Nelson Fig. 3.11: Cl_beta / Gamma [per deg^2] against AR, for three tapers
DIHEDRAL_AR = (0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0)
DIHEDRAL_TAPER = (0.0, 0.5, 1.0)
DIHEDRAL = -1e-6 * np.array([[0.0, 51.0, 88.0, 113.0, 137.0, 157.0, 174.0, 185.0, 186.0],      # taper 0
                             [0.0, 51.0, 94.0, 129.0, 161.0, 187.0, 210.0, 229.0, 242.0],      # taper 0.5
                             [0.0, 51.0, 96.0, 134.0, 169.0, 197.0, 223.0, 244.0, 259.0]])     # taper 1

# Nelson Fig. 3.12 (wing taper 0.5): K against the aileron's inboard edge as a
# fraction of the semispan, for AR 4, 6 and 8. The printed curves end at 0.92, 0.87
# and 0.91: the values at 1.0, and that of AR 6 at 0.9, carry them on.
K_ETA = (0.0, 0.25, 0.50, 0.60, 0.75, 0.85, 0.90, 1.00)
K_AR = (4.0, 6.0, 8.0)
K_TABLE = np.array([[-0.239, -0.240, -0.245, -0.248, -0.257, -0.267, -0.275, -0.300],       # AR 4
                    [-0.1655, -0.167, -0.173, -0.177, -0.188, -0.205, -0.220, -0.240],      # AR 6
                    [-0.1205, -0.121, -0.126, -0.129, -0.139, -0.152, -0.164, -0.200]])     # AR 8


def dihedral_effect(AR, taper):
    '''
    Cl_beta / Gamma of a straight wing, per rad of sideslip per rad of
    dihedral (Nelson Fig. 3.11, read in per deg^2; the chart ends at AR 8:
    the AR 8 value is held beyond it).
    '''
    a = float(np.clip(AR, 0.0, 8.0))
    t = float(np.clip(taper, 0.0, 1.0))
    col = np.array([np.interp(a, DIHEDRAL_AR, row) for row in DIHEDRAL])
    return float(np.interp(t, DIHEDRAL_TAPER, col)) * np.degrees(1.0) ** 2


def aileron_yaw_factor(AR, eta_inboard):
    '''K of Cn_da = K CL Cl_da (Nelson Fig. 3.12, for a wing of taper 0.5; AR held within 4 to 8).'''
    e = float(np.clip(eta_inboard, 0.0, 1.0))
    col = np.array([np.interp(e, K_ETA, row) for row in K_TABLE])
    return float(np.interp(float(np.clip(AR, 4.0, 8.0)), K_AR, col))


def chord_moment(y, c, y0, y1, power):
    '''INT_y0^y1 c(y) y^power dy for a chord piecewise linear between the stations y [m]'''
    yy = np.linspace(y0, y1, 401)
    return float(_trapz(np.interp(yy, y, c) * yy ** power, yy))


def roll_damping(CL_alpha, y, c, S, b):
    '''
    Cl_p of a wing by strip theory with the wing's lift slope (Nelson
    Table 3.4):  Cl_p = -4 CL_alpha / (S b^2) INT_0^(b/2) c y^2 dy, which is
    -(CL_alpha / 12)(1 + 3 taper) / (1 + taper) for a straight taper.
    y, c: the chord at the stations of one side, root first [m].
    '''
    return -4.0 * CL_alpha / (S * b ** 2) * chord_moment(y, c, 0.0, y[-1], 2)


def yaw_damping_profile(CD0, y, c, S, b):
    '''
    Cn_r of a wing from its profile drag by strip theory (-CD0 / 3 for a
    rectangular wing):  Cn_r = -8 CD0 / (S b^2) INT_0^(b/2) c y^2 dy.
    '''
    return -8.0 * CD0 / (S * b ** 2) * chord_moment(y, c, 0.0, y[-1], 2)


def aileron_power(CL_alpha, tau, y, c, y0, y1, S, b):
    '''Cl_da = 2 CL_alpha tau / (S b) INT_y0^y1 c y dy (Nelson eq. 2.96), both ailerons.'''
    return 2.0 * CL_alpha * tau / (S * b) * chord_moment(y, c, y0, y1, 1)

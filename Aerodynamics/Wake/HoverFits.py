'''
Hover tip vortex geometry fitted to experiments: radial contraction and axial
descent against wake age.

LandgrebeHover       Landgrebe's fit
KocurekTanglerHover  Kocurek and Tangler's fit (with the blade number in it)

PrescribedWake.py scales them for climb and forward flight.
Overview in Aerodynamics.py, section 6.
'''
import numpy as np


# ------------------------------------------------------------------------------
# Prescribed tip vortex path
# ------------------------------------------------------------------------------
def LandgrebeHover(age, CT, sigma, twist, N):
    '''
    Landgrebe's hover tip vortex geometry (fit to experiments):
        r/R = A + (1 - A) exp(-lam age),  A = 0.78,  lam = 0.145 + 27 CT
        z/R = k1 age                                    age <= 2 pi / N
            = k1 2 pi / N + k2 (age - 2 pi / N)         age >  2 pi / N
        k1 = -0.25 (CT / sigma + 0.001 twist)
        k2 = -(1.41 + 0.0141 twist) sqrt(CT / 2)
    twist = total linear twist [deg] (negative = washout). The vortex descends
    slowly until the next blade passes over it, then faster.

    Returns (r/R, z/R) arrays like age
    '''
    age = np.asarray(age, dtype=float)
    A, lam = 0.78, 0.145 + 27.0 * CT
    r = A + (1.0 - A) * np.exp(-lam * age)
    k1 = -0.25 * (CT / sigma + 0.001 * twist)
    k2 = -(1.41 + 0.0141 * twist) * np.sqrt(CT / 2.0)
    a_b = 2.0 * np.pi / int(N)
    z = np.where(age <= a_b, k1 * age, k1 * a_b + k2 * (age - a_b))
    return r, z


def KocurekTanglerHover(age, CT, sigma, twist, N):
    '''
    Kocurek and Tangler's hover tip vortex geometry ("A Prescribed Wake
    Lifting Surface Hover Performance Analysis", J. AHS 22(1), 1977), a fit
    to more rotors than Landgrebe's, with the blade number in it and no
    solidity:
        r/R = A + (1 - A) exp(-lam age),  A = 0.78,  lam = 4 sqrt(CT)
        z/R = k1 age                                    age <= 2 pi / N
            = k1 2 pi / N + k2 (age - 2 pi / N)         age >  2 pi / N
        k1 = B + C CT^m / N^n
        k2 = -sqrt(CT - CT0),  CT0 = N^n (-B / C)^(1/m)
        B = -0.000729 twist,  C = -2.3 + 0.206 twist
        m = 1 - 0.25 exp(0.040 twist),  n = 0.5 - 0.0172 twist
    twist = total linear twist [deg] (negative = washout); sigma is not used
    (it is an argument so that the two fits are called alike).

    Returns (r/R, z/R) arrays like age
    '''
    age = np.asarray(age, dtype=float)
    A, lam = 0.78, 4.0 * np.sqrt(CT)
    r = A + (1.0 - A) * np.exp(-lam * age)
    B, C = -0.000729 * twist, -2.3 + 0.206 * twist
    m, n = 1.0 - 0.25 * np.exp(0.040 * twist), 0.5 - 0.0172 * twist
    Nn = float(int(N)) ** n
    k1 = B + C * CT ** m / Nn
    CT0 = Nn * max(-B / C, 0.0) ** (1.0 / m) if C != 0 else 0.0
    k2 = -np.sqrt(max(CT - CT0, 0.0))
    a_b = 2.0 * np.pi / int(N)
    z = np.where(age <= a_b, k1 * age, k1 * a_b + k2 * (age - a_b))
    return r, z

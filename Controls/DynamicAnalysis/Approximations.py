'''
Nelson's approximations of the modes, to set beside the exact roots (Nelson
Tables 4.3 and 5.3). Every function takes the dimensional derivatives
(StateSpace.dimensional) or the entries of the state matrix and returns the
approximate roots as a list of complex numbers.

phugoid         lambda^2 - X_u lambda - Z_u g / u0 = 0 (eq. 4.65):
                omega_n = sqrt(-Z_u g / u0), zeta = -X_u / (2 omega_n) (4.67, 4.68)
lanchester      omega_n = sqrt(2) g / u0, zeta = 1 / (sqrt(2) L/D) (4.69, 4.70)
short_period    lambda^2 - (M_q + M_alphadot + Z_alpha/u0) lambda
                         + M_q Z_alpha / u0 - M_alpha = 0 (eq. 4.78, 4.80, 4.81)
roll            lambda = L_p (eq. 5.44; the p-p entry of the lateral A, so the
                product of inertia is included)
spiral          lambda = (L_beta N_r - L_r N_beta) / L_beta (eq. 5.41)
dutch_roll      lambda^2 - (Y_beta + u0 N_r) / u0 lambda
                         + (Y_beta N_r - N_beta Y_r + u0 N_beta) / u0 = 0 (eq. 5.46)

approximations(d, A_lat, u0, g, L_over_D) -> {mode name: dict(roots, formula)}

Overview in AircraftStability.py.
'''
import numpy as np


def _quadratic(b, c):
    '''roots of lambda^2 + b lambda + c = 0, the upper half-plane member first'''
    r = np.roots([1.0, b, c]).astype(complex)
    return sorted(r, key=lambda z: (-z.imag, z.real))


def phugoid(d, u0, g):
    return _quadratic(-d['X_u'], -d['Z_u'] * g / u0)


def lanchester(u0, g, L_over_D):
    wn = np.sqrt(2.0) * g / u0
    zeta = 1.0 / (np.sqrt(2.0) * L_over_D) if L_over_D > 0 else 0.0
    return _quadratic(2.0 * zeta * wn, wn ** 2)


def short_period(d, u0):
    b = -(d['M_q'] + d['M_alphadot'] + d['Z_alpha'] / u0)
    return _quadratic(b, d['M_q'] * d['Z_alpha'] / u0 - d['M_alpha'])


def roll(A_lat):
    return [complex(A_lat[1, 1])]


def spiral(A_lat):
    Lb, Lr, Nb, Nr = A_lat[1, 0], A_lat[1, 2], A_lat[2, 0], A_lat[2, 2]
    return [complex((Lb * Nr - Lr * Nb) / Lb)] if Lb != 0 else []


def dutch_roll(d, u0):
    b = -(d['Y_beta'] + u0 * d['N_r']) / u0
    c = (d['Y_beta'] * d['N_r'] - d['N_beta'] * d['Y_r'] + u0 * d['N_beta']) / u0
    return _quadratic(b, c)


def approximations(d, A_lat, u0, g, L_over_D):
    '''{mode name: dict(roots, formula)} for the five classic modes (and Lanchester's phugoid).'''
    return {'phugoid': dict(roots=phugoid(d, u0, g), formula='Nelson eq. 4.67, 4.68'),
            'phugoid (Lanchester)': dict(roots=lanchester(u0, g, L_over_D), formula='Nelson eq. 4.69, 4.70'),
            'short period': dict(roots=short_period(d, u0), formula='Nelson eq. 4.80, 4.81'),
            'roll': dict(roots=roll(A_lat), formula='Nelson eq. 5.44'),
            'spiral': dict(roots=spiral(A_lat), formula='Nelson eq. 5.41'),
            'Dutch roll': dict(roots=dutch_roll(d, u0), formula='Nelson eq. 5.47, 5.48')}

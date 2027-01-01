'''
A fixed-pitch fan away from its design point: the fan line of its blade meets
the throttle line of its duct (course part 3, edf_theory.operating_point).

    blade(phi, psi, K, eps)              the blade and the efficiency from the point at rest
    operating_point(j, t, eta_f, K, eps) phi and psi at j = V / U
    throttle_phi(psi, j, eta_f, K, eps)  phi the duct needs at the loading psi (for plots)
    zero_thrust_j(t, eta_f, K, eps)      V / U at which the jet is no faster than the flight

The two lines (derivation in Docs/EDF_Integration_Plan.md):
    fan line       psi = 1 - phi tan(beta2)          (the flow leaves the blade at beta2)
    throttle line  2 eta_f psi = phi^2 (1/eps^2 + K) - j^2
eta_f and beta2 stay as they are at the design point: no stall, no change of loss
or deviation with the operating point.
'''
import numpy as np


def blade(phi, psi, K, eps):
    '''
    The blade of a fan known at rest by phi and psi.

    Returns dict(t = tan(beta2), beta2 [deg], eta_f, kappa):
        tan(beta2) = (1 - psi) / phi                 (fan line through the point)
        eta_f      = kappa phi^2 / (2 psi eps^2)     (throttle line at j = 0)
    Raises ValueError for phi, psi or eps that are not positive, K < 0, or an
    eta_f outside (0, 1] (no fan has that phi and psi).
    '''
    if phi <= 0.0 or psi <= 0.0 or eps <= 0.0:
        raise ValueError('phi = %g, psi = %g and eps = %g must be positive' % (phi, psi, eps))
    if K < 0.0:
        raise ValueError('duct loss K = %g must not be negative' % K)
    kappa = 1.0 + K * eps ** 2
    eta_f = kappa * phi ** 2 / (2.0 * psi * eps ** 2)
    if not 0.0 < eta_f <= 1.0:
        raise ValueError('phi = %.4g and psi = %.4g at rest give eta_f = %.4g; it must lie in (0, 1]: '
                         'raise psi or lower phi' % (phi, psi, eta_f))
    t = (1.0 - psi) / phi
    return dict(t=t, beta2=float(np.degrees(np.arctan(t))), eta_f=eta_f, kappa=kappa)


def operating_point(j, t, eta_f, K, eps):
    '''
    (phi, psi) where the fan line meets the throttle line at j = V / U:
        a phi^2 + 2 eta_f t phi - (2 eta_f + j^2) = 0,   a = 1/eps^2 + K
    the positive root, and psi = 1 - phi t.
    '''
    a = 1.0 / eps ** 2 + K
    phi = (-eta_f * t + np.sqrt((eta_f * t) ** 2 + a * (2.0 * eta_f + j ** 2))) / a
    return phi, 1.0 - phi * t


def throttle_phi(psi, j, eta_f, K, eps):
    '''phi on the throttle line at the loading psi (nan where 2 eta_f psi + j^2 < 0)'''
    a = 1.0 / eps ** 2 + K
    q = (2.0 * eta_f * np.asarray(psi, dtype=float) + j ** 2) / a
    return np.sqrt(np.where(q >= 0.0, q, np.nan))


def zero_thrust_j(t, eta_f, K, eps):
    '''
    V / U at which V_e = V (no thrust). There phi = eps j; put into the throttle
    line with the fan line:
        K eps^2 j^2 + 2 eta_f t eps j - 2 eta_f = 0
    The positive root; inf when there is none (K = 0 and a blade with t <= 0).
    '''
    if K * eps ** 2 > 0.0:
        b = eta_f * t * eps
        return (-b + np.sqrt(b * b + 2.0 * eta_f * K * eps ** 2)) / (K * eps ** 2)
    return 1.0 / (t * eps) if t > 0.0 else np.inf

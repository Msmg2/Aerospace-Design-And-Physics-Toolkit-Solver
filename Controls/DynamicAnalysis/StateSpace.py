'''
The linear state-space models of a fixed-wing aircraft (Nelson Chapters 4 and
5), built from the stability derivatives of StaticAnalysis.

    longitudinal  x = [du (m/s), dw (m/s), dq (rad/s), dtheta (rad)],
                  controls [d delta_e (rad), dT (N, the propellers' thrust)]
    lateral       x = [dbeta (rad), dp (rad/s), dr (rad/s), dphi (rad)],
                  controls [d delta_a (rad), d delta_r (rad)]

Stability axes of the trim (x along the trim velocity), so in level flight the
pitch angle of the axes theta0 = gamma0 = 0.

Dimensional derivatives (Nelson Tables 4.2 and 5.1), Q = trim dynamic pressure,
m = mass, u0 = trim speed, inertias in stability axes:
    X_u = CX_u Q S / (m u0)    X_w = CX_alpha Q S / (m u0)   X_q = CX_q (c/2u0) Q S / m
    Z_u = CZ_u Q S / (m u0)    Z_w = CZ_alpha Q S / (m u0)   Z_wdot = CZ_alphadot (c/2u0) Q S / (m u0)
    Z_q = CZ_q (c/2u0) Q S / m
    M_u = Cm_u Q S c / (u0 Iy) M_w = Cm_alpha Q S c / (u0 Iy) M_wdot = Cm_alphadot (c/2u0) Q S c / (u0 Iy)
    M_q = Cm_q (c/2u0) Q S c / Iy
    X_de, Z_de = CX_de, CZ_de Q S / m      M_de = Cm_de Q S c / Iy
    Y_beta = CY_beta Q S / m   Y_p, Y_r = CY_p, CY_r (b/2u0) Q S / m
    L_beta = Cl_beta Q S b / Ix   L_p, L_r = Cl_p, Cl_r (b/2u0) Q S b / Ix   (N: Cn, Iz)
    Y_da, L_da, N_da (and _dr) as Y_beta, L_beta, N_beta
(CX_u and CZ_u of StaticAnalysis hold Nelson's -2 CD0 and -2 CL0 terms and the
thrust's change with speed.) The thrust control derivatives come from the
model directly: X_T, Z_T [1/kg] and M_T [1/(kg m)] per newton of thrust.

The longitudinal equations are Nelson's eq. 4.50 kept whole -- Nelson drops
Z_wdot and Z_q in eq. 4.51 (small for a large aircraft, not for a light one):
    du/dt            = X_u u + X_w w + X_q q - g cos(theta0) theta + X_d d
    (1 - Z_wdot) dw/dt = Z_u u + Z_w w + (u0 + Z_q) q - g sin(theta0) theta + Z_d d
    dq/dt            = M_u u + M_w w + M_wdot dw/dt + M_q q + M_d d
    dtheta/dt        = q
With Z_wdot = Z_q = X_q = 0 this is Nelson's eq. 4.53.
The lateral equations are Nelson's eq. 5.27 to 5.29 with the product of inertia
Ixz: the starred derivatives L* = L / (1 - Ixz^2 / (Ix Iz)) (and N*) give
    dbeta/dt = (Y_beta beta + Y_p p + Y_r r + Y_d d) / u0 - r + g cos(theta0) phi / u0
    dp/dt    = (L*_x + Ixz/Ix N*_x) x  for x = beta, p, r and the controls
    dr/dt    = (N*_x + Ixz/Iz L*_x) x
    dphi/dt  = p + r tan(theta0)
which is Nelson's eq. 5.35 when Ixz = 0.

stability_inertia(Ix, Iy, Iz, Ixz, alpha)   body axes -> stability axes
dimensional(der, Q, S, c, b, m, u0, I)       the dimensional derivatives
longitudinal_matrices(d, u0, g)              A (4x4), B (4x2)
lateral_matrices(d, u0, g, I)                A (4x4), B (4x2)

Overview in AircraftStability.py.
'''
import numpy as np

LONG_STATES = ('u', 'w', 'q', 'theta')
LONG_CONTROLS = ('de', 'T')
LAT_STATES = ('beta', 'p', 'r', 'phi')
LAT_CONTROLS = ('da', 'dr')
STATE_LABELS = {'u': 'Δu [m/s]', 'w': 'Δw [m/s]', 'q': 'Δq [rad/s]', 'theta': 'Δθ [rad]', 'beta': 'Δβ [rad]',
                'p': 'Δp [rad/s]', 'r': 'Δr [rad/s]', 'phi': 'Δφ [rad]'}


def stability_inertia(Ix, Iy, Iz, Ixz, alpha):
    '''
    Moments of inertia in the stability axes of a trim at the angle of attack
    alpha [rad] from Nelson's body axes (Ixz = SUM m x z, no minus sign):
        Ix_s  = Ix cos^2 a + Iz sin^2 a - Ixz sin 2a
        Iz_s  = Ix sin^2 a + Iz cos^2 a + Ixz sin 2a
        Ixz_s = (Ix - Iz) / 2 sin 2a + Ixz cos 2a
    Returns dict(Ix, Iy, Iz, Ixz).
    '''
    c, s, s2, c2 = np.cos(alpha), np.sin(alpha), np.sin(2 * alpha), np.cos(2 * alpha)
    return dict(Ix=float(Ix * c ** 2 + Iz * s ** 2 - Ixz * s2), Iy=float(Iy),
                Iz=float(Ix * s ** 2 + Iz * c ** 2 + Ixz * s2), Ixz=float(0.5 * (Ix - Iz) * s2 + Ixz * c2))


def dimensional(der, Q, S, c, b, m, u0, I, thrust=None):
    '''
    The dimensional derivatives (see the module notes) from the stability
    derivatives der = {name: value per rad} (StaticAnalysis.Derivatives names;
    a missing one counts 0), the trim dynamic pressure Q [Pa], the reference
    area S [m^2], chord c and span b [m], mass m [kg], speed u0 [m/s] and the
    stability-axis inertias I = dict(Ix, Iy, Iz, Ixz) [kg m^2]. thrust =
    dict(X, Z, M): the force [N] and pitching moment [N m] per newton of thrust
    (stability axes; Z down). Returns {name: value} in SI units.
    '''
    g = lambda k: float(der.get(k, 0.0))
    QS, QSc, QSb = Q * S, Q * S * c, Q * S * b
    kc, kb = c / (2.0 * u0), b / (2.0 * u0)
    Iy, Ix, Iz = I['Iy'], I['Ix'], I['Iz']
    d = dict(
        X_u=g('CX_u') * QS / (m * u0), X_w=g('CX_alpha') * QS / (m * u0), X_q=g('CX_q') * kc * QS / m,
        X_de=g('CX_de') * QS / m,
        Z_u=g('CZ_u') * QS / (m * u0), Z_w=g('CZ_alpha') * QS / (m * u0),
        Z_wdot=g('CZ_alphadot') * kc * QS / (m * u0), Z_q=g('CZ_q') * kc * QS / m, Z_de=g('CZ_de') * QS / m,
        M_u=g('Cm_u') * QSc / (u0 * Iy), M_w=g('Cm_alpha') * QSc / (u0 * Iy),
        M_wdot=g('Cm_alphadot') * kc * QSc / (u0 * Iy), M_q=g('Cm_q') * kc * QSc / Iy, M_de=g('Cm_de') * QSc / Iy,
        Y_beta=g('CY_beta') * QS / m, Y_p=g('CY_p') * kb * QS / m, Y_r=g('CY_r') * kb * QS / m,
        Y_da=g('CY_da') * QS / m, Y_dr=g('CY_dr') * QS / m,
        L_beta=g('Cl_beta') * QSb / Ix, L_p=g('Cl_p') * kb * QSb / Ix, L_r=g('Cl_r') * kb * QSb / Ix,
        L_da=g('Cl_da') * QSb / Ix, L_dr=g('Cl_dr') * QSb / Ix,
        N_beta=g('Cn_beta') * QSb / Iz, N_p=g('Cn_p') * kb * QSb / Iz, N_r=g('Cn_r') * kb * QSb / Iz,
        N_da=g('Cn_da') * QSb / Iz, N_dr=g('Cn_dr') * QSb / Iz)
    th = thrust or {}
    d.update(X_T=float(th.get('X', 0.0)) / m, Z_T=float(th.get('Z', 0.0)) / m, M_T=float(th.get('M', 0.0)) / Iy)
    # the alpha forms (Nelson Table 4.2)
    d.update(Z_alpha=u0 * d['Z_w'], M_alpha=u0 * d['M_w'], M_alphadot=u0 * d['M_wdot'])
    return d


def longitudinal_matrices(d, u0, g, theta0=0.0):
    '''A (4x4) and B (4x2) of the longitudinal equations (Nelson eq. 4.50, kept whole), states LONG_STATES.'''
    k = 1.0 / (1.0 - d['Z_wdot'])
    zu, zw, zq, zth = d['Z_u'] * k, d['Z_w'] * k, (u0 + d['Z_q']) * k, -g * np.sin(theta0) * k
    zde, zT = d['Z_de'] * k, d['Z_T'] * k
    Mwd = d['M_wdot']
    A = np.array([[d['X_u'], d['X_w'], d['X_q'], -g * np.cos(theta0)],
                  [zu, zw, zq, zth],
                  [d['M_u'] + Mwd * zu, d['M_w'] + Mwd * zw, d['M_q'] + Mwd * zq, Mwd * zth],
                  [0.0, 0.0, 1.0, 0.0]])
    B = np.array([[d['X_de'], d['X_T']],
                  [zde, zT],
                  [d['M_de'] + Mwd * zde, d['M_T'] + Mwd * zT],
                  [0.0, 0.0]])
    return A, B


def lateral_matrices(d, u0, g, I, theta0=0.0):
    '''A (4x4) and B (4x2) of the lateral equations (Nelson eq. 5.27 to 5.29), states LAT_STATES.'''
    Ix, Iz, Ixz = I['Ix'], I['Iz'], I['Ixz']
    k = 1.0 / (1.0 - Ixz ** 2 / (Ix * Iz))

    def p_row(x):
        return k * (d['L_' + x] + Ixz / Ix * d['N_' + x])

    def r_row(x):
        return k * (d['N_' + x] + Ixz / Iz * d['L_' + x])
    A = np.array([[d['Y_beta'] / u0, d['Y_p'] / u0, d['Y_r'] / u0 - 1.0, g * np.cos(theta0) / u0],
                  [p_row('beta'), p_row('p'), p_row('r'), 0.0],
                  [r_row('beta'), r_row('p'), r_row('r'), 0.0],
                  [0.0, 1.0, np.tan(theta0), 0.0]])
    B = np.array([[d['Y_da'] / u0, d['Y_dr'] / u0],
                  [p_row('da'), p_row('dr')],
                  [r_row('da'), r_row('dr')],
                  [0.0, 0.0]])
    return A, B

'''
Nonlinear lifting line (method 'nonlinear_ll'): the lifting line of
LiftingLine.py, but with the section lift curve of the airfoil
(SectionLookup.SectionCoefficients) instead of a straight line. It is solved
by Newton's method at every angle of attack, so sections stall. Straight
wings only, like the linear lifting line.

_nonlinear_lifting_line  CL, CDi and the spanwise cl at every alpha
_curve_peak              CL_max and the stall angle of a CL(alpha) curve

SurfaceAero (WingAero.py) calls both for method='nonlinear_ll'.
Overview in Aerodynamics.py, section 4.
'''
import warnings
import numpy as np

from Airfoil.AirfoilModels import Airfoil
from Airfoil.SectionLookup import _section, SectionCoefficients


# ------------------------------------------------------------------------------
# Wing methods
#
# Every method returns the same "linear solution" dict:
#   CL0, CLa          CL = CL0 + CLa * alpha            (alpha in rad)
#   CDi_coef          CDi = c0 + c1 * alpha + c2 * alpha^2
#   e                 span efficiency CLa^2 / (pi AR c2)
#   x_ac, Cm_ac       aerodynamic centre from root LE [m], Cm about it (ref MAC)
#   y, c              spanwise stations on the right half [m] and local chord
#   cl0, cla          local cl = cl0 + cla * alpha at those stations
# ------------------------------------------------------------------------------
def _nonlinear_lifting_line(p, alphas, airfoil=None, M=0.0, Re=None, n=40, max_iter=60, tol=1e-9):
    '''
    Nonlinear lifting line (p = Planform(...); straight lifting line, sweep
    and dihedral are ignored like in _lifting_line). The monoplane equation
    of _lifting_line, on the same stations, with the section lift curve of
    the airfoil instead of a straight line, so that sections can stall:
        4 b / c(y) SUM A_k sin(k theta) = Cl_M(alpha + eps(y) - alpha_i(y))
        alpha_i(y) = SUM k A_k sin(k theta) / sin(theta)      (k odd: symmetric load)
    Cl is the section model of SectionCoefficients: a simple airfoil is
    straight up to Cl_max and flat after it; a polar table gives its own drop
    past the stall, at the Reynolds number of every station. Compressibility
    (Prandtl-Glauert) scales the lift slope only:
        Cl_M(a) = Cl(alpha_L0 + (a - alpha_L0) / beta),  beta = sqrt(1 - M^2)
    so the slope grows by 1 / beta while Cl_max stays, reached at a smaller
    angle (as the linear methods keep Cl_max for the critical section).

    Solved by Newton's method with a line search at every alpha [rad], in
    increasing order, each one starting from the solution at the previous
    angle. Past the stall the equations can have more than one solution: the
    one reached from the lower angles is kept (no hysteresis is modelled).
    With a straight-line airfoil it gives exactly the linear lifting line.

    Returns dict: CL, CDi, converged, iterations (arrays like alphas), y [m]
    and c [m] of the stations (root -> tip), cl, alpha_eff [rad] and
    alpha_2d [rad] (the angle at which the section data is read, alpha_L0 +
    (alpha_eff - alpha_L0) / beta) (n_alpha, n_y)
    '''
    if airfoil is None:
        airfoil = Airfoil()
    if np.any(p['x_le'] != 0.0) or np.any(p['z'] != 0.0):
        warnings.warn('Nonlinear lifting line: sweep and dihedral are ignored by the lifting '
                      'line; use method="vlm" or "semi_empirical" for them')
    alphas = np.atleast_1d(np.asarray(alphas, dtype=float))
    beta = np.sqrt(1.0 - M ** 2)
    b, AR = p['b'], p['AR']
    k = np.arange(1, int(n) + 1)
    theta = k * np.pi / (2.0 * n)                 # (0, pi/2], pi/2 is the root
    y = 0.5 * b * np.cos(theta)
    c = np.interp(y, p['y'], p['c'])
    eps = np.interp(y, p['y'], p['twist'])
    nn = 2 * k - 1
    S = np.sin(np.outer(theta, nn))
    Q = S * nn[None, :] / np.sin(theta)[:, None]  # induced angle:  alpha_i = Q @ A
    P = 4.0 * b / c[:, None] * S                  # section lift:   cl = P @ A
    Re_y = Re * c / p['MAC'] if (Re is not None and airfoil.get('kind') == 'table') else None
    aL0_y = _section(airfoil, Re_y if Re_y is not None else Re)[1]   # zero-lift angle of every station

    def section_angle(a_eff):
        # Prandtl-Glauert on the lift slope only: the section data is read at
        # this angle, so Cl_max does not grow with Mach
        return aL0_y + (a_eff - aL0_y) / beta

    def lift(a_eff):
        return SectionCoefficients(airfoil, section_angle(a_eff), Re_y)[0]

    # starting point: the linear lifting line with the section lift slope
    a0, aL0, _, _ = _section(airfoil, Re)
    mu = a0 / beta * c / (4.0 * b)
    mat = S * (1.0 + np.outer(mu / np.sin(theta), nn))
    A_a, A_0 = np.linalg.solve(mat, mu), np.linalg.solve(mat, mu * (eps - aL0))

    order = np.argsort(y)                         # root -> tip
    m = alphas.size
    CL, CDi = np.zeros(m), np.zeros(m)
    cl, a_eff_out, a_2d_out = np.zeros((m, n)), np.zeros((m, n)), np.zeros((m, n))
    converged, iterations = np.zeros(m, dtype=bool), np.zeros(m, dtype=int)
    h = 1e-5

    def residual(al, A):
        return P @ A - lift(al + eps - Q @ A)

    def newton(al, A, budget):
        '''(A, converged, iterations): Newton with a line search on |R|'''
        for it in range(budget):
            a_eff = al + eps - Q @ A
            R = P @ A - lift(a_eff)
            if np.max(np.abs(R)) < tol:
                return A, True, it + 1
            err = np.sqrt(np.sum(R ** 2))
            slope = (lift(a_eff + h) - lift(a_eff - h)) / (2.0 * h)
            J = P + slope[:, None] * Q
            try:
                step = np.linalg.solve(J, R)
            except np.linalg.LinAlgError:
                step = np.linalg.lstsq(J, R, rcond=None)[0]
            t = 1.0
            while True:                           # line search: the residual must drop
                A_try = A - t * step
                if np.sqrt(np.sum(residual(al, A_try) ** 2)) < err or t < 1.0 / 1024.0:
                    break
                t *= 0.5
            A = A_try
        return A, bool(np.max(np.abs(residual(al, A))) < 1e3 * tol), budget

    A, a_prev, deep = None, None, False
    small = min(int(max_iter), 15)
    for i in np.argsort(alphas):
        al = alphas[i]
        start = A_0 + A_a * al if A is None else A
        A_new, ok, used = newton(al, start, min(small, 6) if deep else int(max_iter))
        if not ok and A is not None and not deep:
            # past the stall the branch can fold: approach in smaller steps,
            # then try fresh starting points (linear and partly stalled loads)
            A_sub = A
            for f in (0.25, 0.5, 0.75, 1.0):
                A_sub, ok, u = newton(a_prev + f * (al - a_prev), A_sub, small)
                used += u
            for guess in ([] if ok else [A_0 + A_a * al, 0.5 * (A_0 + A_a * al)]):
                A_sub, ok, u = newton(al, guess, small)
                used += u
                if ok:
                    break
            if ok or np.sum(residual(al, A_sub) ** 2) < np.sum(residual(al, A_new) ** 2):
                A_new = A_sub
            # deep in the stall there may be no solution near the last one; the
            # remaining (higher) angles only get a short attempt and are flagged
            deep = not ok
        A, a_prev = A_new, al
        converged[i], iterations[i] = ok, used
        CL[i] = np.pi * AR * A[0]
        CDi[i] = np.pi * AR * np.sum(nn * A ** 2)
        cl[i] = (P @ A)[order]
        a_eff_out[i] = (al + eps - Q @ A)[order]
        a_2d_out[i] = section_angle(al + eps - Q @ A)[order]
    return dict(CL=CL, CDi=CDi, converged=converged, iterations=iterations,
                y=y[order], c=c[order], cl=cl, alpha_eff=a_eff_out, alpha_2d=a_2d_out)


def _curve_peak(alpha, CL):
    '''
    Highest lift of a CL(alpha) curve [rad] and the angle where it is reached:
    a parabola through a clear peak and its neighbours, or for a plateau (or
    a curve still rising at the end of the range) the first angle where CL
    comes within 0.5 % of its highest value. Returns (CL_max, alpha_stall,
    peak_found).
    '''
    alpha, CL = np.asarray(alpha, dtype=float), np.asarray(CL, dtype=float)
    i = int(np.argmax(CL))
    if 0 < i < CL.size - 1 and CL[i] > CL[i - 1] + 1e-9 and CL[i] > CL[i + 1] + 1e-9:
        cf = np.polyfit(alpha[i - 1:i + 2], CL[i - 1:i + 2], 2)
        if cf[0] < 0:
            a_s = float(np.clip(-cf[1] / (2.0 * cf[0]), alpha[i - 1], alpha[i + 1]))
            return float(np.polyval(cf, a_s)), a_s, True
        return float(CL[i]), float(alpha[i]), True
    top = CL[i]
    j = int(np.argmax(CL >= top - 0.005 * abs(top)))
    return float(top), float(alpha[j]), bool(i < CL.size - 1)

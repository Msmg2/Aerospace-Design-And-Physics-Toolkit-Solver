'''
A second route to the modes, to check ADAPTS's (Controls/DynamicAnalysis) at 1 %.

flight_roots(model, static, mass, inertia)
        the eight roots from the full equations of motion of a rigid body in body axes, with the
        forces and moments of ADAPTS's stability model (StaticAnalysis.Loads), linearised by
        differences about the trim. ADAPTS itself goes another way: derivatives without dimensions, then
        dimensional ones, inertias turned into the stability axes, and two matrices
body_roots(folder, case, V, theta, mass, inertia)
        the four lateral roots from a stability run of VSPAERO, straight from its forces and moments in
        body axes with the inertias in body axes. The other way: AircraftRun.py turns the derivatives
        into the stability axes, and ADAPTS makes the modes
compare(ours, second)
        [(root of ADAPTS, root of the second route, difference)], every root with the nearest one

The roots of an aircraft do not depend on the axes. Both routes have to give the same.

Overview in VSPValidation.py.
'''
import numpy as np

import AdaptsAircraft                                      # noqa: F401  (puts the folders of ADAPTS on the path)
import AircraftStability as STB
import AircraftRun as RUN

G = STB.G
FLIP = np.array([-1.0, 1.0, -1.0])                         # aircraft frame (x aft, z up) to Nelson's body axes


def _rates(x, xdot_alpha, model, static, mass, I):
    '''time derivatives of (u, v, w, p, q, r, phi, theta), body axes; xdot_alpha: the rate of the angle of attack'''
    u, v, w, p, q, r, phi, theta = x
    tr, V = static['trim'], float(np.sqrt(u * u + v * v + w * w))
    F, M = STB.loads(model, static['cg'], dict(STB.STATE0, V=V, alpha=np.arctan2(w, u), beta=np.arcsin(v / V), p=p, q=q, r=r, alphadot=xdot_alpha, de=tr['de'], T=tr['T'],
                                               alpha_ref=tr['alpha'], V_ref=static['V']))
    X, Y, Z = F * FLIP
    L, Mm, N = M * FLIP
    Ix, Iy, Iz, Ixz = (I[k] for k in ('Ixx', 'Iyy', 'Izz', 'Ixz'))
    du = X / mass - G * np.sin(theta) - q * w + r * v
    dv = Y / mass + G * np.cos(theta) * np.sin(phi) - r * u + p * w
    dw = Z / mass + G * np.cos(theta) * np.cos(phi) - p * v + q * u
    a = L - q * r * (Iz - Iy) + Ixz * p * q                # Ix dp - Ixz dr
    b = N - p * q * (Iy - Ix) - Ixz * q * r                # Iz dr - Ixz dp
    D = Ix * Iz - Ixz ** 2
    dq = (Mm - r * p * (Ix - Iz) - Ixz * (p * p - r * r)) / Iy
    return np.array([du, dv, dw, (Iz * a + Ixz * b) / D, dq, (Ixz * a + Ix * b) / D, p + np.tan(theta) * (q * np.sin(phi) + r * np.cos(phi)), q * np.cos(phi) - r * np.sin(phi)])


def flight_roots(model, static, mass, inertia):
    '''static: from StaticAnalysis.static_analysis, level flight.'''
    V, alpha = static['V'], static['trim']['alpha']
    x0 = np.array([V * np.cos(alpha), 0.0, V * np.sin(alpha), 0.0, 0.0, 0.0, 0.0, alpha])
    f = lambda x, adot=0.0: _rates(x, adot, model, static, mass, inertia)      # noqa: E731
    steps = np.array([1e-3, 1e-3, 1e-3, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4])
    J = np.column_stack([(f(x0 + h * e) - f(x0 - h * e)) / (2.0 * h) for h, e in zip(steps, np.eye(8))])
    # the lag of the downwash depends on the rate of the angle of attack, itself one of the unknowns
    lag = (f(x0, 1e-3) - f(x0, -1e-3)) / 2e-3
    row = np.zeros(8)
    row[0], row[2] = -x0[2] / V ** 2, x0[0] / V ** 2
    return np.linalg.eigvals(np.linalg.solve(np.eye(8) - np.outer(lag, row), J)), f(x0)


def body_roots(folder, case, V, rho, S, b, mass, I):
    '''The four lateral roots in level flight (pitch angle = angle of attack), without friction.'''
    rows = RUN.history(folder)
    base = rows[0]
    span = base['Bref_']
    steps = dict(beta=('Beta_', RUN.STEP_ANGLE), p=('Roll__Rate', RUN.STEP_RATE * span / 2.0 / RUN.VINF), r=('Yaw___Rate', RUN.STEP_RATE * span / 2.0 / RUN.VINF))
    Q, a = 0.5 * rho * V * V, np.radians(case['alpha'])
    d = {}
    for v, (key, h) in steps.items():
        moved = [r for r in rows[1:] if abs(r[key] - base[key]) > 1e-9][0]
        # Nelson's signs: VSPAERO's rolling and yawing moments are the other way round
        side = 'CFiwy' if v == 'beta' else 'CFiy'
        d[v] = [Q * S * (moved[side] - base[side]) / h, -Q * S * b * (moved['CMix'] - base['CMix']) / h, -Q * S * b * (moved['CMiz'] - base['CMiz']) / h]
    k = b / (2.0 * V)
    Y, L, N = (np.array([d['beta'][i] / V, d['p'][i] * k, d['r'][i] * k]) for i in range(3))      # per v, p, r
    Ix, Iz, Ixz = I['Ixx'], I['Izz'], I['Ixz']
    D = Ix * Iz - Ixz ** 2
    A = np.zeros((4, 4))                                   # v, p, r, phi
    A[0, :3] = Y / mass + np.array([0.0, V * np.sin(a), -V * np.cos(a)])
    A[0, 3] = G * np.cos(a)
    A[1, :3], A[2, :3] = (Iz * L + Ixz * N) / D, (Ixz * L + Ix * N) / D
    A[3] = [0.0, 1.0, np.tan(a), 0.0]
    return np.linalg.eigvals(A)


def compare(ours, second):
    '''Each root of ADAPTS (upper half plane) with the nearest of the second route; the difference is relative to the size of the root.'''
    out, left = [], [z for z in np.asarray(second, dtype=complex) if z.imag >= -1e-9]
    for z in sorted((z for z in np.asarray(ours, dtype=complex) if z.imag >= -1e-9), key=lambda z: -abs(z)):
        n = min(left, key=lambda t: abs(t - z))
        left.remove(n)
        out.append((complex(z), complex(n), float(abs(n - z) / abs(z))))
    return out

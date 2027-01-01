'''
Trim of the stability model in level flight.

trim(model, cg, W, V)         angle of attack, elevator angle and thrust that
                              give lift = weight, thrust = drag and no
                              pitching moment (Newton's method, numerical
                              Jacobian); without an elevator the pitching
                              moment is left over
natural_trim(model, cg, tr)   without an elevator: where Cm = 0, its CL and
                              the speed it needs
aero_coefficients(...)        CL, CD (thrust left out) and Cm at a state
has_elevator, control_limit   what the model's controls are

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import G
from StaticAnalysis.Loads import loads, aero_force


def has_elevator(model):
    return any(p['control'] and p['control']['kind'] == 'elevator' for p in model['panels'])


def control_limit(model, kind):
    '''smallest maximum deflection [deg] of the controls of a kind ('elevator', 'rudder', 'ailerons'), or None'''
    if kind == 'ailerons':
        lims = [w['lateral']['aileron']['d_max'] for w in model['wings'] if 'aileron' in w['lateral']]
    else:
        lims = [p['control']['d_max'] for p in model['panels'] if p['control'] and p['control']['kind'] == kind]
    return min(lims) if lims else None


def wind_axes(alpha):
    '''lift and flight-path directions (aircraft frame) for the air at the angle alpha [rad]'''
    return np.array([-np.sin(alpha), 0.0, np.cos(alpha)]), np.array([-np.cos(alpha), 0.0, -np.sin(alpha)])


def aero_coefficients(model, cg, st):
    '''
    CL and CD (the aerodynamic forces and the propellers' normal force; the
    thrust left out) and Cm about cg (everything, thrust in) at a state, on
    the dynamic pressure of the state's speed.
    '''
    ref = model['ref']
    F, M, parts = loads(model, cg, st, parts=True)
    q = 0.5 * ref['rho'] * st['V'] ** 2
    lift, path = wind_axes(st['alpha'])
    Fa = sum((aero_force(model, k, f) for k, (f, _) in parts.items()), np.zeros(3))
    return (float(Fa @ lift / (q * ref['S'])), float(-(Fa @ path) / (q * ref['S'])),
            float(M[1] / (q * ref['S'] * ref['c'])))


def trim(model, cg, W, V, alpha0=None, n=1.0):
    '''
    Level flight at the speed V [m/s] with the weight W [N] and the CG cg [m]:
    the angle of attack, elevator angle and total thrust that give lift = W,
    thrust = drag along the flight path and no pitching moment. Without an
    elevator the pitching moment is left over (Cm). alpha0: a starting guess.
    n: load factor of a steady pull-up (lift = n W, pitch rate g (n - 1) / V).

    Returns dict(alpha, de [rad], T [N], CL, CD, Cm (left over), converged,
    elevator (bool), V, W, q, n).
    '''
    ref = model['ref']
    q = 0.5 * ref['rho'] * V ** 2
    S, c = ref['S'], ref['c']
    elev = has_elevator(model)
    W0 = max(model['wings'], key=lambda w: w['S'])
    if alpha0 is None:
        a_est = sum(w['a'] * w['S'] for w in model['wings']) / S
        alpha0 = n * W / (q * S) / max(a_est, 0.1) + W0['alpha0'] - W0['incidence']
    x = np.array([alpha0, 0.0, 0.03 * q * S])     # alpha, de, T
    active = [0, 1, 2] if elev else [0, 2]
    scale = np.array([q * S, q * S, q * S * c])
    steps = np.array([1e-6, 1e-6, 1e-6 * q * S])
    rate = G * (n - 1.0) / V                      # pitch rate of the pull-up [rad/s]

    def resid(x):
        st = dict(V=V, alpha=x[0], de=x[1], T=x[2], alpha_ref=x[0], V_ref=V, q=rate)
        F, M = loads(model, cg, st)
        lift, path = wind_axes(x[0])
        r = np.array([F @ lift - n * W, F @ path, M[1]]) / scale
        return r if elev else r[:2]

    converged = False
    for _ in range(40):
        r = resid(x)
        if np.max(np.abs(r)) < 1e-11:
            converged = True
            break
        J = np.zeros((len(active), len(active)))
        for j, i in enumerate(active):
            d = np.zeros(3)
            d[i] = steps[i]
            J[:, j] = (resid(x + d) - resid(x - d)) / (2.0 * steps[i])
        try:
            dx = np.linalg.solve(J, -r)
        except np.linalg.LinAlgError:
            break
        step = np.zeros(3)
        step[active] = dx
        step[0] = np.clip(step[0], -0.15, 0.15)
        step[1] = np.clip(step[1], -0.3, 0.3)
        x = x + step
    CL, CD, Cm = aero_coefficients(model, cg, dict(V=V, alpha=x[0], de=x[1], T=x[2], alpha_ref=x[0], V_ref=V,
                                                   q=rate))
    return dict(alpha=float(x[0]), de=float(x[1]), T=float(x[2]), CL=CL, CD=CD, Cm=Cm, converged=converged,
                elevator=elev, V=float(V), W=float(W), q=float(q), n=float(n))


def natural_trim(model, cg, tr):
    '''
    Without an elevator: the angle of attack [rad] where Cm = 0 (thrust as in
    the trim tr), its CL, and the speed [m/s] at which that CL carries the
    weight (None when the CL is not positive). None when Cm does not change
    with alpha.
    '''
    ref = model['ref']
    st = dict(V=tr['V'], de=0.0, T=tr['T'], alpha_ref=tr['alpha'], V_ref=tr['V'])

    def cm(a):
        return aero_coefficients(model, cg, dict(st, alpha=a))[2]
    a = tr['alpha']
    for _ in range(30):
        h = 1e-6
        slope = (cm(a + h) - cm(a - h)) / (2.0 * h)
        if abs(slope) < 1e-12:
            return None
        step = float(np.clip(-cm(a) / slope, -0.1, 0.1))
        a += step
        if abs(step) < 1e-10:
            break
    CL = aero_coefficients(model, cg, dict(st, alpha=a))[0]
    V = float(np.sqrt(2.0 * tr['W'] / (ref['rho'] * ref['S'] * CL))) if CL > 0 else None
    return dict(alpha=float(a), CL=float(CL), V=V)
